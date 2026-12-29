/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMPVorDiv.h"

#include <cmath>

#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/Exception.h"
#include "atlas/util/Earth.h"

namespace atlas::trans::mp {

using namespace detail;

// --------------------------------------------------------------------------------------------------------------------
// Winds: u / cos(lat), v / cos(lat) are transformed (to truncation_ + 1) as scalars, then (from_UV)
//   vor_n^m = (i m V_n^m - n e_(n+1)^m U_(n+1)^m + (n + 1) e_n^m U_(n-1)^m) / a
//   div_n^m = (i m U_n^m + n e_(n+1)^m V_(n+1)^m - (n + 1) e_n^m V_(n-1)^m) / a
// (from (1 - mu^2) dP_n^m/dmu = -n e_(n+1)^m P_(n+1)^m + (n + 1) e_n^m P_(n-1)^m, integrating by parts): exact for
// band-limited winds, as each combination integrates a polynomial.
// --------------------------------------------------------------------------------------------------------------------

// (as VorDivToUVLocal, eq. 2.12, 2.13 and 2.2, 2.3 in [Temperton 1991])
TransMP::VorDiv::VorDiv(const int truncation): truncation_(truncation) {
    const int Tuv   = truncation_ + 1;
    const double ra = util::Earth::radius();
    epsilon_.reserve(eckit::into_unsigned(Tuv + 1) * eckit::into_unsigned(Tuv + 6) / 2);
    for (int jm = 0; jm <= Tuv; ++jm) {
        for (int jn = jm; jn <= Tuv + 2; ++jn) {
            epsilon_.push_back(std::sqrt((jn * jn - jm * jm) / (4. * jn * jn - 1.)));
        }
    }
    epsilon_[0] = 0.;

    laplacian_inverse_.assign(eckit::into_unsigned(Tuv + 3), 0.);
    for (int jn = 1; jn <= Tuv + 2; ++jn) {
        laplacian_inverse_[jn] = -ra * ra / (jn * (jn + 1.));
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Spectral U = u cos(lat), V = v cos(lat) from vorticity and divergence of one pair (Temperton 1991, eq. 2.12 and
// 2.13), with the coefficients formed as in VorDivToUVLocal (so with identical results), but reading the input
// directly (up to truncation_, any stride) instead of zero-extended copies, without per-wavenumber workspaces.
// U and V are up to truncation_ + 1: one more total wavenumber than vorticity/divergence.
template <typename SpValue, typename UVValue>
void TransMP::VorDiv::to_UV(const SpectralField<SpValue>& vorticity, const SpectralField<SpValue>& divergence,
                           UVValue U[], UVValue V[]) const {
    const int T       = vorticity.truncation;  // input
    const int Tuv     = truncation_ + 1;       // output
    const double* eps = epsilon_.data();
    const double* lap = laplacian_inverse_.data();
    ATLAS_ASSERT(divergence.truncation == T && T < Tuv);

    // input coefficient (m, n, real/imaginary), zero outside the stored range
    auto in = [T](const SpectralField<SpValue>& f, int m, int n, int imag) {
        return m <= n && n <= T ? static_cast<double>(f[2 * spectral_index(T, m, n) + size_t(imag)]) : 0.;
    };

    const double za_r = 1. / util::Earth::radius();

    // (zonal wavenumbers are independent, each writing its own coefficients: shared between threads, dealt out in
    // turn as the Legendre transforms)
    atlas_omp_pragma(omp parallel for schedule(static, 1))
    for (int m = 0; m <= Tuv; m++) {
        const double* eps_m = eps + (2 * Tuv - m + 5) * m / 2;  // indexed by n (from n = m)
        auto epsilon        = [eps_m, m](int n) { return n < m ? 0. : eps_m[n]; };
        auto laplacian_inv  = [lap](int n) { return n < 0 ? 0. : lap[n]; };

        for (int n = m; n <= Tuv; n++) {
            const double psiM1 = double(n - 1) * epsilon(n) * laplacian_inv(n - 1);
            const double psiP1 = double(n + 2) * epsilon(n + 1) * laplacian_inv(n + 1);
            const size_t k     = 2 * spectral_index(Tuv, m, n);

            if (m == 0) {
                U[k] = static_cast<UVValue>((+psiM1 * in(vorticity, m, n - 1, 0) - psiP1 * in(vorticity, m, n + 1, 0)) *
                                            za_r);
                V[k] = static_cast<UVValue>(
                    (-psiM1 * in(divergence, m, n - 1, 0) + psiP1 * in(divergence, m, n + 1, 0)) * za_r);
                U[k + 1] = 0;
                V[k + 1] = 0;
                continue;
            }

            const double chiIm = m * laplacian_inv(n);
            U[k]     = static_cast<UVValue>((-chiIm * in(divergence, m, n, 1) + psiM1 * in(vorticity, m, n - 1, 0) -
                                             psiP1 * in(vorticity, m, n + 1, 0)) *
                                            za_r);
            U[k + 1] = static_cast<UVValue>((+chiIm * in(divergence, m, n, 0) + psiM1 * in(vorticity, m, n - 1, 1) -
                                             psiP1 * in(vorticity, m, n + 1, 1)) *
                                            za_r);
            V[k]     = static_cast<UVValue>((-chiIm * in(vorticity, m, n, 1) - psiM1 * in(divergence, m, n - 1, 0) +
                                             psiP1 * in(divergence, m, n + 1, 0)) *
                                            za_r);
            V[k + 1] = static_cast<UVValue>((+chiIm * in(vorticity, m, n, 0) - psiM1 * in(divergence, m, n - 1, 1) +
                                             psiP1 * in(divergence, m, n + 1, 1)) *
                                            za_r);
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

template <typename SpValue>
void TransMP::VorDiv::from_UV(const SpValue Uc[], const SpValue Vc[], const SpectralOutput<SpValue>& vorticity,
                           const SpectralOutput<SpValue>& divergence) const {
    const int T       = vorticity.truncation;
    const int Tuv     = truncation_ + 1;
    const double* eps = epsilon_.data();
    ATLAS_ASSERT(divergence.truncation == T && T < Tuv);

    auto in = [Tuv](const SpValue* f, int m, int n, int imag) {
        return m <= n && n <= Tuv ? static_cast<double>(f[2 * spectral_index(Tuv, m, n) + size_t(imag)]) : 0.;
    };

    const double za_r = 1. / util::Earth::radius();

    atlas_omp_pragma(omp parallel for schedule(static, 1))
    for (int m = 0; m <= T; m++) {
        const double* eps_m = eps + (2 * Tuv - m + 5) * m / 2;  // indexed by n (from n = m)
        auto epsilon        = [eps_m, m](int n) { return n < m ? 0. : eps_m[n]; };
        for (int n = m; n <= T; n++) {
            const double ep = double(n) * epsilon(n + 1);
            const double em = double(n + 1) * epsilon(n);
            const size_t k  = 2 * spectral_index(T, m, n);
            const double vr = (-m * in(Vc, m, n, 1) - ep * in(Uc, m, n + 1, 0) + em * in(Uc, m, n - 1, 0)) * za_r;
            const double vi = (+m * in(Vc, m, n, 0) - ep * in(Uc, m, n + 1, 1) + em * in(Uc, m, n - 1, 1)) * za_r;
            const double dr = (-m * in(Uc, m, n, 1) + ep * in(Vc, m, n + 1, 0) - em * in(Vc, m, n - 1, 0)) * za_r;
            const double di = (+m * in(Uc, m, n, 0) + ep * in(Vc, m, n + 1, 1) - em * in(Vc, m, n - 1, 1)) * za_r;
            vorticity[k]      = static_cast<SpValue>(vr);
            vorticity[k + 1]  = static_cast<SpValue>(m == 0 ? 0. : vi);
            divergence[k]     = static_cast<SpValue>(dr);
            divergence[k + 1] = static_cast<SpValue>(m == 0 ? 0. : di);
        }
    }
}

// term by term
template <typename SpValue>
void TransMP::VorDiv::to_UV_adjoint(const SpValue U[], const SpValue V[], const SpectralOutput<SpValue>& vorticity,
                                   const SpectralOutput<SpValue>& divergence) const {
    const int T       = vorticity.truncation;
    const int Tuv     = truncation_ + 1;
    const double* eps = epsilon_.data();
    const double* lap = laplacian_inverse_.data();
    ATLAS_ASSERT(divergence.truncation == T && T < Tuv);

    std::vector<double> vor(2 * legendre_size(eckit::into_unsigned(T)), 0.);
    std::vector<double> div(vor.size(), 0.);
    auto add = [T](std::vector<double>& f, int m, int n, int imag, double value) {
        if (m <= n && n <= T) {
            f[2 * spectral_index(T, m, n) + size_t(imag)] += value;
        }
    };

    const double za_r = 1. / util::Earth::radius();

    // (the sums of a zonal wavenumber are of its own coefficients only)
    atlas_omp_pragma(omp parallel for schedule(static, 1))
    for (int m = 0; m <= T; m++) {
        const double* eps_m = eps + (2 * Tuv - m + 5) * m / 2;
        auto epsilon        = [eps_m, m](int n) { return n < m ? 0. : eps_m[n]; };
        auto laplacian_inv  = [lap](int n) { return n < 0 ? 0. : lap[n]; };
        for (int n = m; n <= Tuv; n++) {
            const double psiM1 = double(n - 1) * epsilon(n) * laplacian_inv(n - 1);
            const double psiP1 = double(n + 2) * epsilon(n + 1) * laplacian_inv(n + 1);
            const size_t k     = 2 * spectral_index(Tuv, m, n);
            const double ur    = static_cast<double>(U[k]) * za_r;
            const double vr    = static_cast<double>(V[k]) * za_r;
            add(vor, m, n - 1, 0, psiM1 * ur);
            add(vor, m, n + 1, 0, -psiP1 * ur);
            add(div, m, n - 1, 0, -psiM1 * vr);
            add(div, m, n + 1, 0, psiP1 * vr);
            if (m == 0) {
                continue;
            }
            const double ui    = static_cast<double>(U[k + 1]) * za_r;
            const double vi    = static_cast<double>(V[k + 1]) * za_r;
            const double chiIm = m * laplacian_inv(n);
            add(div, m, n, 1, -chiIm * ur);
            add(div, m, n, 0, chiIm * ui);
            add(vor, m, n - 1, 1, psiM1 * ui);
            add(vor, m, n + 1, 1, -psiP1 * ui);
            add(vor, m, n, 1, -chiIm * vr);
            add(vor, m, n, 0, chiIm * vi);
            add(div, m, n - 1, 1, -psiM1 * vi);
            add(div, m, n + 1, 1, psiP1 * vi);
        }
    }
    for (size_t i = 0; i < vor.size(); ++i) {
        vorticity[i]  = static_cast<SpValue>(vor[i]);
        divergence[i] = static_cast<SpValue>(div[i]);
    }
}

template void TransMP::VorDiv::to_UV<double, double>(const SpectralField<double>&, const SpectralField<double>&,
                                                     double[], double[]) const;
template void TransMP::VorDiv::to_UV_adjoint<double>(const double[], const double[], const SpectralOutput<double>&,
                                                     const SpectralOutput<double>&) const;
template void TransMP::VorDiv::from_UV<double>(const double[], const double[], const SpectralOutput<double>&,
                                               const SpectralOutput<double>&) const;

}  // namespace atlas::trans::mp
