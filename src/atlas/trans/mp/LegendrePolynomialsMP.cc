/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor
 * does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/LegendrePolynomialsMP.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "eckit/utils/SafeCasts.h"

namespace atlas {
namespace trans::mp {

namespace {

size_t idxmn(size_t trc, size_t jm, size_t jn) {
    return (2 * trc + 3 - jm) * jm / 2 + jn - jm;
}

size_t idxzfn(size_t trc, size_t jn, size_t jk) {
    return jk + (trc + 1) * jn;
}

}  // namespace

//-----------------------------------------------------------------------------

LegendrePolynomialsWorkspace::LegendrePolynomialsWorkspace(int _trc):
    trc(_trc),
    zfn((trc + 1) * (trc + 1), 0.),
    recur((trc + 2) * (trc + 1) / 2),
    vsin((trc + 1) * batch),
    vcos((trc + 1) * batch) {
    // Compute coefficients for Taylor series in Belousov (19) and (21)
    // Belousov, Swarztrauber use zfn[0]=std::sqrt(2.)
    // IFS normalisation chosen to be 0.5*Integral(Pnm**2) = 1
    zfn[idxzfn(trc, 0, 0)] = 2.;
    for (int jn = 1; jn <= trc; ++jn) {
        double zfnn = zfn[idxzfn(trc, 0, 0)];
        for (int jgl = 1; jgl <= jn; ++jgl) {
            zfnn *= std::sqrt(1. - 0.25 / (jgl * jgl));
        }
        const int iodd           = jn % 2;
        zfn[idxzfn(trc, jn, jn)] = zfnn;
        for (int jgl = 2; jgl <= jn - iodd; jgl += 2) {
            double zfjn = ((jgl - 1.) * (2. * jn - jgl + 2.));  // new factor numerator
            double zfjd = (jgl * (2. * jn - jgl + 1.));         // new factor denominator

            zfn[idxzfn(trc, jn, jn - jgl)] = zfn[idxzfn(trc, jn, jn - jgl + 2)] * zfjn / zfjd;
        }
    }

    // General recurrence (Belousov, equation 17): coefficients depend on (m, n) only, so they are computed once
    // instead of for every latitude (where their divisions and square roots dominated the cost)
    for (int jm = 2; jm < trc; ++jm) {
        for (int jn = jm + 1; jn <= trc; ++jn) {
            double cn = ((2. * jn + 1.) * (jn + jm - 3.) * (jn + jm - 1.));  // numerator of c in Belousov
            double cd = ((2. * jn - 3.) * (jn + jm - 2.) * (jn + jm));       // denominator of c in Belousov
            double dn = ((2. * jn + 1.) * (jn - jm + 1.) * (jn + jm - 1.));  // numerator of d in Belousov
            double dd = ((2. * jn - 1.) * (jn + jm - 2.) * (jn + jm));       // denominator of d in Belousov
            double en = ((2. * jn + 1.) * (jn - jm));                        // numerator of e in Belousov
            double ed = ((2. * jn - 1.) * (jn + jm));                        // denominator of e in Belousov

            recur[idxmn(trc, jm, jn)] = {std::sqrt(cn / cd), std::sqrt(dn / dd), std::sqrt(en / ed)};
        }
    }
}

namespace {

// Legendre polynomials at B latitudes at once, legpol[idx * B + b] for latitude b: each latitude's recurrence along n
// is a serial dependency chain (latency-bound), while different latitudes are independent, so innermost loops over
// latitudes vectorise. Each latitude goes through exactly the operations of the one-latitude computation.
template <int B>
void compute_legendre_polynomials_lats(const double lats[], double legpol[], LegendrePolynomialsWorkspace& w) {
    static_assert(B > 0 && B <= LegendrePolynomialsWorkspace::batch);
    const int trc     = w.trc;
    const double* zfn = w.zfn.data();
    auto idx          = [trc](int jm, int jn) { return idxmn(trc, jm, jn) * B; };
    auto zfn_idx      = [trc](int jn, int jk) { return idxzfn(trc, jn, jk); };
    double* vsin      = w.vsin.data();  // [j * B + b]
    double* vcos      = w.vcos.data();

    // --------------------
    // 1. First two columns
    // --------------------
    double zdlx[B];
    double zdlsita[B];
    double zdl1sita[B];
    for (int b = 0; b < B; ++b) {
        double zdlx1      = (M_PI_2 - lats[b]);                 // theta
        zdlx[b]           = std::cos(zdlx1);                    // cos(theta)
        volatile double s = std::sqrt(1. - zdlx[b] * zdlx[b]);  // sin(theta) (this is how trans library does it)
        zdlsita[b]        = s;

        legpol[idx(0, 0) + b] = 1.;
        for (int j = 1; j <= trc; j++) {
            vsin[j * B + b] = std::sin(j * zdlx1);
            vcos[j * B + b] = std::cos(j * zdlx1);
        }

        // less than 1 meter from the pole: the pole, where 1 / sin(theta) is not used; optimisers evaluate the division
        // regardless, so it divides by 1 there (volatile: not simplified back to sin(theta)), else a division by zero
        // under floating-point trapping
        const bool pole         = std::abs(zdlsita[b]) <= std::sqrt(std::numeric_limits<double>::epsilon());
        volatile double divisor = pole ? 1. : zdlsita[b];
        zdl1sita[b]             = pole ? 0. : 1. / divisor;
        if (pole) {
            zdlx[b]    = 1.;
            zdlsita[b] = 0.;
        }
    }

    // ordinary Legendre polynomials from series expansion, even N (only even k) and odd N (only odd k)
    // ---------------------------------------------------------------------------------------------
    for (int jn = 1; jn <= trc; ++jn) {
        const bool even = jn % 2 == 0;
        double zdlk[B];
        double zdlldn[B];
        double zdsq = 1. / std::sqrt(jn * (jn + 1.));
        for (int b = 0; b < B; ++b) {
            zdlk[b]   = even ? 0.5 * zfn[zfn_idx(jn, 0)] : 0.;
            zdlldn[b] = 0.0;
        }
        for (int jk = even ? 2 : 1; jk <= jn; jk += 2) {
            for (int b = 0; b < B; ++b) {
                // normalised ordinary Legendre polynomial == \overbar{P_n}^0
                zdlk[b] = zdlk[b] + zfn[zfn_idx(jn, jk)] * vcos[jk * B + b];
                // normalised associated Legendre polynomial == \overbar{P_n}^1
                zdlldn[b] = zdlldn[b] + zdsq * zfn[zfn_idx(jn, jk)] * jk * vsin[jk * B + b];
            }
        }
        for (int b = 0; b < B; ++b) {
            legpol[idx(0, jn) + b] = zdlk[b];
            legpol[idx(1, jn) + b] = zdlldn[b];
        }
    }

    // --------------------------------------------------------------
    // 2. Diagonal (the terms 0,0 and 1,1 have already been computed)
    //    Belousov, equation (23)
    // --------------------------------------------------------------
    for (int jn = 2; jn <= trc; ++jn) {
        double sq = std::sqrt((2. * jn + 1.) / (2. * jn));
        for (int b = 0; b < B; ++b) {
            double& p = legpol[idx(jn, jn) + b];
            p         = legpol[idx(jn - 1, jn - 1) + b] * zdlsita[b] * sq;
            if (std::abs(p) < zdl1sita[b] * std::numeric_limits<double>::min()) {
                p = 0.0;
            }
        }
    }

    // ---------------------------------------------
    // 3. General recurrence (Belousov, equation 17)
    // ---------------------------------------------
    // P(m, n) depends on P(m - 2, n - 2), P(m - 2, n - 1) and P(m, n - 1): traversing m then n satisfies these, and
    // reads/writes memory contiguously (the opposite order strides across the triangle at every step)
    for (int jm = 2; jm < trc; ++jm) {
        const auto* r  = w.recur.data() + idxmn(trc, jm, jm + 1);
        const auto* p2 = legpol + idx(jm - 2, jm - 1);  // P(m - 2, n - 2), from n = m + 1
        auto* p        = legpol + idx(jm, jm + 1);
        for (int jn = jm + 1; jn <= trc; ++jn, ++r, p2 += B, p += B) {
            for (int b = 0; b < B; ++b) {
                p[b] = r->c * p2[b] - r->d * p2[B + b] * zdlx[b] + r->e * p[b - B] * zdlx[b];
            }
        }
    }
}

}  // namespace

void compute_legendre_polynomials_lat(const double lat, double legpol[], LegendrePolynomialsWorkspace& w) {
    compute_legendre_polynomials_lats<1>(&lat, legpol, w);
}


template <typename Value>
void compute_legendre_polynomials(
    const int truncation,           // truncation (in)
    const int nlats,                // number of latitudes
    const double lats[],            // latitudes in radians (in)
    Value leg_sym[],                // values of associated Legendre functions, symmetric part
    Value leg_asym[],               // values of associated Legendre functions, asymmetric part
    const size_t leg_start_sym[],   // start indices for different zonal wave numbers, symmetric part
    const size_t leg_start_asym[])  // start indices for different zonal wave numbers, asymmetric part
{
    constexpr int B = LegendrePolynomialsWorkspace::batch;
    const size_t trc = eckit::into_unsigned(truncation);
    const size_t nl  = eckit::into_unsigned(nlats);
    std::vector<double> legpol((trc + 2) * (trc + 1) / 2 * B);
    LegendrePolynomialsWorkspace w{truncation};

    // Loop over batches of latitudes (the last one padded with its last latitude)
    for (size_t jlat0 = 0; jlat0 < nl; jlat0 += B) {
        const size_t nb = std::min(size_t(B), nl - jlat0);
        double batch_lats[B];
        for (size_t b = 0; b < size_t(B); ++b) {
            batch_lats[b] = lats[jlat0 + std::min(b, nb - 1)];
        }
        compute_legendre_polynomials_lats<B>(batch_lats, legpol.data(), w);

        // split polynomials into symmetric and antisymmetric parts (even and odd n - m), per zonal wavenumber m a
        // column-major matrix of (n, latitude), with n in descending order.
        // The choice of descending order (as the IFS trans library) is because it should be more accurate (higher
        // wavenumbers have smaller contributions); the inverse Legendre transform splits the spectral data accordingly.
        for (size_t b = 0; b < nb; ++b) {
            const size_t jlat = jlat0 + b;
            for (size_t jm = 0; jm <= trc; jm++) {
                const size_t nsym  = (trc - jm + 2) / 2;  // number of even n - m
                const size_t nasym = (trc - jm + 1) / 2;  // number of odd n - m

                Value* sym  = leg_sym + leg_start_sym[jm] + nsym * jlat;
                Value* asym = leg_asym + leg_start_asym[jm] + nasym * jlat;
                for (size_t jn = trc + 1; jn-- > jm;) {
                    ((jn - jm) % 2 == 0 ? *sym++ : *asym++) = static_cast<Value>(legpol[idxmn(trc, jm, jn) * B + b]);
                }
            }
        }
    }
}

template void compute_legendre_polynomials<double>(const int, const int, const double[], double[], double[],
                                                   const size_t[], const size_t[]);
template void compute_legendre_polynomials<float>(const int, const int, const double[], float[], float[],
                                                  const size_t[], const size_t[]);


// --------------------------------------------------------------------------------------------------------------------

}  // namespace trans::mp
}  // namespace atlas
