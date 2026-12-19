/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#pragma once

// Tools for the tests of the "mp" spectral transforms: spectral layout, random spectra, differences, the transforms
// through the Trans interface, and the associated Legendre polynomials and spherical harmonics of the formulation, from
// their definitions (independent of any backend).
//
// Conventions (as the IFS and atlas "local"):
// - associated Legendre polynomials P(m, n)(x), x = sin(latitude), normalised so that 1/2 of the integral of P(m, n)^2
//   over [-1, 1] is 1, without the Condon-Shortley phase:
//     P(m, n) = sqrt((2n + 1) (n - m)! / (n + m)!) (1 - x^2)^(m/2) d^m/dx^m P_n(x), P_n the Legendre polynomial
// - real fields of spectral coefficients (a, b)(m, n), m = 0 .. T, n = m .. T:
//     f(lon, lat) = sum_m sum_n c_m P(m, n)(sin(lat)) (a cos(m lon) - b sin(m lon)), c_0 = 1, c_m = 2 for m > 0
// - spectral data: for m, then n, the real and imaginary parts, fields fastest
// - winds from vorticity and divergence (streamfunction psi, velocity potential chi, on the sphere of radius a):
//     u = -1/a d(psi)/d(lat) + 1/(a cos(lat)) d(chi)/d(lon),  v = 1/(a cos(lat)) d(psi)/d(lon) + 1/a d(chi)/d(lat),
//     vorticity = laplacian(psi), divergence = laplacian(chi), laplacian(Y(m, n)) = -n (n + 1) / a^2 Y(m, n)

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "atlas/grid/Grid.h"
#include "atlas/runtime/Exception.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/mp/SimdMP.h"

namespace atlas {
namespace test {

// -- spectral data --

inline size_t nb_spectral(int T, int nb_fields) {
    return size_t(T + 1) * size_t(T + 2) * size_t(nb_fields);
}

inline size_t spectral_index(int T, int m, int n, int imag, int jfld, int nb_fields) {
    const size_t k = size_t((2 * T + 3 - m) * m / 2 + (n - m));
    return size_t(jfld) + size_t(nb_fields) * (size_t(imag) + 2 * k);
}

// random coefficients decaying as 1/(n + 1) (as atmospheric fields roughly); m = 0 real; m = T zero (the inverse
// transforms ignore it, as "local"); n = 0 zero if requested (vorticity, divergence)
inline std::vector<double> random_spectra(int T, int nb_fields, unsigned seed = 1, bool zero_n0 = false) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1., 1.);
    std::vector<double> sp(nb_spectral(T, nb_fields), 0.);
    for (int m = 0; m < T; ++m) {
        for (int n = std::max(m, zero_n0 ? 1 : 0); n <= T; ++n) {
            for (int imag = 0; imag < (m == 0 ? 1 : 2); ++imag) {
                for (int f = 0; f < nb_fields; ++f) {
                    sp[spectral_index(T, m, n, imag, f, nb_fields)] = dist(gen) / double(n + 1);
                }
            }
        }
    }
    return sp;
}

// -- instruction sets --

// those of this CPU, from the scalar reference to the most capable (names as ATLAS_TRANS_MP_SIMD takes)
inline std::vector<std::string> instruction_sets() {
    using trans::mp::InstructionSet;
    std::vector<std::string> names;
    const std::vector<InstructionSet> all{InstructionSet::scalar, InstructionSet::baseline, InstructionSet::avx2};
    for (const auto isa : all) {
        if (isa <= trans::mp::detected_instruction_set()) {
            names.push_back(trans::mp::to_string(isa));
        }
    }
    return names;
}

// The instruction set of the transforms created in a scope (they choose the CPU's best, unless the environment says)
class InstructionSetScope {
public:
    explicit InstructionSetScope(const std::string& name) { ::setenv("ATLAS_TRANS_MP_SIMD", name.c_str(), 1); }
    ~InstructionSetScope() { ::unsetenv("ATLAS_TRANS_MP_SIMD"); }

    InstructionSetScope(const InstructionSetScope&)            = delete;
    InstructionSetScope& operator=(const InstructionSetScope&) = delete;
};

// -- differences --

inline double max_abs(const std::vector<double>& v) {
    double r = 0.;
    for (auto x : v) {
        r = std::max(r, std::abs(x));
    }
    return r;
}

// maximum difference relative to the reference maximum amplitude (pointwise relative differences are meaningless near
// the zeros of a field)
inline double max_relative_difference(const std::vector<double>& a, const std::vector<double>& ref) {
    ATLAS_ASSERT(a.size() == ref.size());
    double d = 0.;
    for (size_t i = 0; i < a.size(); ++i) {
        ATLAS_ASSERT(std::isfinite(a[i]));
        d = std::max(d, std::abs(a[i] - ref[i]));
    }
    return d / std::max(max_abs(ref), std::numeric_limits<double>::min());
}

// -- transforms (Trans interface, fields interleaved) --

inline std::vector<double> invtrans(const trans::Trans& trans, const std::vector<double>& sp, int nb_fields) {
    std::vector<double> gp(size_t(trans.grid().size()) * size_t(nb_fields));
    trans.invtrans(nb_fields, sp.data(), gp.data());
    return gp;
}

// winds: u of each pair, then v of each pair (fields one after the other)
inline std::vector<double> invtrans_winds(const trans::Trans& trans, const std::vector<double>& vor,
                                          const std::vector<double>& div, int nb_pairs) {
    std::vector<double> gp(2 * size_t(trans.grid().size()) * size_t(nb_pairs));
    trans.invtrans(nb_pairs, vor.data(), div.data(), gp.data());
    return gp;
}

inline std::vector<double> dirtrans(const trans::Trans& trans, const std::vector<double>& gp, int nb_fields) {
    std::vector<double> sp(nb_spectral(trans.truncation(), nb_fields));
    trans.dirtrans(nb_fields, gp.data(), sp.data());
    return sp;
}

// vorticity and divergence of winds (laid out as by invtrans_winds)
inline std::pair<std::vector<double>, std::vector<double>> dirtrans_winds(const trans::Trans& trans,
                                                                          const std::vector<double>& gp,
                                                                          int nb_pairs) {
    std::vector<double> vor(nb_spectral(trans.truncation(), nb_pairs));
    std::vector<double> div(vor.size());
    trans.dirtrans(nb_pairs, gp.data(), vor.data(), div.data());
    return {vor, div};
}

// -- the formulation --

// P(m, n)(sin(lat)) from its definition (the derivatives of the Legendre polynomial's explicit sum, in extended
// precision where available, and (1 - x^2)^(m/2) = cos(lat)^m, accurate near the poles): accurate for low degrees
// (cancellation grows with n; n <= 10: 1e-13)
inline double legendre_polynomial(int m, int n, double lat) {
    ATLAS_ASSERT(0 <= m && m <= n);
    using Real = long double;
    auto factorial = [](int k) {
        Real f = 1;
        for (int i = 2; i <= k; ++i) {
            f *= i;
        }
        return f;
    };
    auto binomial = [&](int a, int b) { return factorial(a) / (factorial(b) * factorial(a - b)); };
    // d^m/dx^m P_n(x), P_n(x) = 2^-n sum_k (-1)^k C(n, k) C(2n - 2k, n) x^(n - 2k)
    const double x = std::sin(lat);
    Real d         = 0;
    for (int k = 0; 2 * k <= n; ++k) {
        const int p = n - 2 * k;
        if (p >= m) {
            d += (k % 2 == 0 ? 1 : -1) * binomial(n, k) * binomial(2 * n - 2 * k, n) * factorial(p) / factorial(p - m) *
                 std::pow(Real(x), p - m);
        }
    }
    d /= std::pow(Real(2), n);
    const Real norm = std::sqrt(Real(2 * n + 1) * factorial(n - m) / factorial(n + m));
    return double(norm * std::pow(Real(std::cos(lat)), m) * d);
}

// the field of the single spectral coefficient (m, n), real (imag = 0) or imaginary part, at (lon, lat) in radians
inline double spherical_harmonic(int m, int n, int imag, double lon, double lat) {
    const double c = m == 0 ? 1. : 2.;
    return c * legendre_polynomial(m, n, lat) * (imag == 0 ? std::cos(m * lon) : -std::sin(m * lon));
}

}  // namespace test
}  // namespace atlas
