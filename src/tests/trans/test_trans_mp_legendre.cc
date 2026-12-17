/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// The associated Legendre polynomials of the "mp" spectral transforms (IFS normalisation, see TransMPTestTools.h),
// from both of their generators: the three-term recurrence along n (LegendreOnTheFly, on the fly and for the tables by
// default) and Belousov's method (compute_legendre_polynomials_lat, the tables of "local"), against their mathematical
// properties:
// - closed forms (the definition, low degrees), and values at the pole and the equator
// - Unsoeld's theorem (the addition theorem at coincident points): sum over m of the squares, at any latitude
// - orthonormality under Gaussian quadrature (exact for the products of two polynomials of degree <= T)
// - both generators alike at high truncation, where P(m, m) is below the fp64 range near the poles
// and, for every instruction set of the kernels (the scalar reference, and the vector ones of the CPU, see SimdMP.h):
// the polynomials of LegendreOnTheFly as the scalar reference's, its products (inverse and direct, any numbers of
// rows and latitudes, any blocking) as the products of its polynomials, and the products with tables
// (LegendreProductsMP) as the scalar implementation's

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "atlas/grid/detail/spacing/gaussian/Latitudes.h"
#include "atlas/trans/mp/LegendreOnTheFlyMP.h"
#include "atlas/trans/mp/LegendrePolynomialsMP.h"
#include "atlas/trans/mp/LegendreProductsMP.h"

#include "tests/AtlasTestEnvironment.h"
#include "tests/trans/TransMPTestTools.h"

namespace atlas {
namespace test {

//-----------------------------------------------------------------------------

using trans::mp::InstructionSet;
using trans::mp::LegendreOnTheFly;

// index of P(m, n), 0 <= m <= n <= T, as the spectral coefficients
size_t index(int T, int m, int n) {
    return size_t((2 * T + 3 - m) * m / 2 + (n - m));
}

size_t num_polynomials(int T) {
    return size_t(T + 1) * size_t(T + 2) / 2;
}

// all polynomials (by index) at each latitude (radians, northern hemisphere)
using Polynomials = std::vector<std::vector<double>>;

Polynomials belousov(int T, const std::vector<double>& lats) {
    trans::mp::LegendrePolynomialsWorkspace workspace(T);
    Polynomials p(lats.size(), std::vector<double>(num_polynomials(T)));
    for (size_t j = 0; j < lats.size(); ++j) {
        trans::mp::compute_legendre_polynomials_lat(lats[j], p[j].data(), workspace);
    }
    return p;
}

Polynomials recurrence(int T, const std::vector<double>& lats) {
    const int nl = int(lats.size());
    const LegendreOnTheFly otf(T, nl, lats.data(), {});
    Polynomials p(lats.size(), std::vector<double>(num_polynomials(T)));
    for (int m = 0; m <= T; ++m) {
        const size_t nsym  = size_t(T - m + 2) / 2;  // even n - m, descending n
        const size_t nasym = size_t(T - m + 1) / 2;  // odd n - m
        std::vector<double> sym(nsym * size_t(nl));
        std::vector<double> asym(nasym * size_t(nl));
        otf.columns(m, 0, nl, sym.data(), asym.data());
        for (int j = 0; j < nl; ++j) {
            for (int n = m; n <= T; ++n) {
                const auto i = size_t(n - m);
                p[j][index(T, m, n)] =
                    i % 2 == 0 ? sym[nsym * size_t(j) + nsym - 1 - i / 2] : asym[nasym * size_t(j) + nasym - 1 - i / 2];
            }
        }
    }
    return p;
}

struct Generator {
    std::string name;
    std::function<Polynomials(int, const std::vector<double>&)> polynomials;
    bool poles;  // at the poles (Belousov's divides by zero within ~1 m of them, an fp exception: only away from them)
};

const std::vector<Generator> generators{{"recurrence", recurrence, true}, {"Belousov", belousov, false}};

double radians(double degrees) {
    return degrees * M_PI / 180.;
}

// Gaussian latitudes (radians) and quadrature weights (summing to 1 over the sphere) of the northern hemisphere
std::pair<std::vector<double>, std::vector<double>> gaussian_hemisphere(int N) {
    std::vector<double> lat(2 * size_t(N));
    std::vector<double> w(2 * size_t(N));
    grid::spacing::gaussian::gaussian_quadrature_npole_spole(N, lat.data(), w.data());
    double sum = 0.;
    for (double x : w) {
        sum += x;
    }
    std::vector<double> lats(N);
    std::vector<double> weights(N);
    for (int j = 0; j < N; ++j) {
        lats[j]    = radians(lat[j]);
        weights[j] = w[j] / sum;
    }
    return {lats, weights};
}

//-----------------------------------------------------------------------------

CASE("Legendre polynomials: closed forms (the definition), degrees up to 10, pole to equator") {
    const int T = 10;
    for (const auto& g : generators) {
        std::vector<double> lats;
        const std::vector<double> degrees{90., 89.9999999, 89.999, 89.9, 85., 70., 45., 30., 10., 1., 0.};
        for (double deg : degrees) {
            if (deg < 89.99999 || g.poles) {
                lats.push_back(radians(deg));
            }
        }
        const auto p = g.polynomials(T, lats);
        double worst = 0.;
        for (size_t j = 0; j < lats.size(); ++j) {
            for (int m = 0; m <= T; ++m) {
                for (int n = m; n <= T; ++n) {
                    worst = std::max(worst, std::abs(p[j][index(T, m, n)] - legendre_polynomial(m, n, lats[j])));
                }
            }
        }
        Log::info() << g.name << ": max abs difference " << worst << std::endl;
        EXPECT(worst < 1.e-12);  // either's rounding, |P| <= sqrt(2n + 1) < 5 (1e-13)
    }
}

CASE("Legendre polynomials: at the pole sqrt(2n + 1) (m = 0) or zero; at the equator zero for odd n - m") {
    const int T = 511;
    for (const auto& g : generators) {
        const auto p   = g.polynomials(T, {0., radians(g.poles ? 90. : 0.)});
        double pole    = 0.;
        double equator = 0.;
        for (int m = 0; m <= T; ++m) {
            for (int n = m; n <= T; ++n) {
                const double expected = m == 0 ? std::sqrt(2. * n + 1.) : 0.;
                if (g.poles) {
                    pole = std::max(pole, std::abs(p[1][index(T, m, n)] - expected) / std::sqrt(2. * n + 1.));
                }
                if ((n - m) % 2 == 1) {
                    equator = std::max(equator, std::abs(p[0][index(T, m, n)]));
                }
            }
        }
        Log::info() << g.name << " T" << T << ": pole " << pole << " (relative), equator (odd n - m) " << equator
                    << std::endl;
        EXPECT(pole < 1.e-12);     // the recurrence's rounding, ~n u
        EXPECT(equator < 1.e-12);  // the equator as represented (x ~ 1e-16, times |dP/dx| ~ n^1.5)
    }
}

CASE("Legendre polynomials: Unsoeld's theorem, sum over m of (2 - delta(m, 0)) P(m, n)^2 = 2n + 1, any latitude") {
    // the addition theorem at coincident points: every m of every n at once, independently of any quadrature
    const int T = 1279;
    std::vector<double> lats;
    const std::vector<double> degrees{89.95, 89.5, 88., 85., 80., 70., 60., 45., 30., 15., 5., 0.};
    for (double deg : degrees) {
        lats.push_back(radians(deg));
    }
    for (const auto& g : generators) {
        const auto p = g.polynomials(T, lats);
        double worst = 0.;
        for (size_t j = 0; j < lats.size(); ++j) {
            for (int n = 0; n <= T; ++n) {
                double s = 0.;
                for (int m = 0; m <= n; ++m) {
                    const double x = p[j][index(T, m, n)];
                    s += (m == 0 ? 1. : 2.) * x * x;
                }
                worst = std::max(worst, std::abs(s - (2. * n + 1.)) / (2. * n + 1.));
            }
        }
        Log::info() << g.name << " T" << T << ": max relative difference " << worst << std::endl;
        EXPECT(worst < 1.e-11);  // the recurrence: ~n u near the poles (Belousov's: ~u)
    }
}

CASE("Legendre polynomials: orthonormal under Gaussian quadrature, every m, n, n'") {
    // 1/2 integral over [-1, 1] of P(m, n) P(m, n') = delta(n, n'), exact by the quadrature of N = (T + 1) / 2
    // latitudes per hemisphere for degrees n + n' <= 2T; the southern hemisphere by parity (products of odd n - n'
    // vanish, of even n - n' twice the northern)
    const int T            = 255;
    const auto hemisphere  = gaussian_hemisphere((T + 1) / 2);
    const auto& lats       = hemisphere.first;
    const auto& w          = hemisphere.second;
    for (const auto& g : generators) {
        const auto p = g.polynomials(T, lats);
        double worst = 0.;
        for (int m = 0; m <= T; ++m) {
            for (int n = m; n <= T; ++n) {
                for (int n2 = n; n2 <= T; n2 += 2) {
                    double s = 0.;
                    for (size_t j = 0; j < lats.size(); ++j) {
                        s += w[j] * p[j][index(T, m, n)] * p[j][index(T, m, n2)];
                    }
                    worst = std::max(worst, std::abs(2. * s - (n == n2 ? 1. : 0.)));
                }
            }
        }
        Log::info() << g.name << " T" << T << ": max |G - I| " << worst << std::endl;
        EXPECT(worst < 1.e-12);  // the products' and the quadrature's rounding (2e-14, either)
    }
}

CASE("Legendre polynomials: both generators alike at high truncation (P(m, m) below the fp64 range near the poles)") {
    // every 16th Gaussian latitude of T2047 from the pole: P(m, m) < 2^-900 near the poles for high m, where the
    // recurrence starts scaled
    const int T     = 2047;
    const auto lats = gaussian_hemisphere((T + 1) / 2).first;
    std::vector<double> some;
    for (size_t j = 0; j < lats.size(); j += 16) {
        some.push_back(lats[j]);
    }
    const auto a = recurrence(T, some);
    const auto b = belousov(T, some);
    double worst = 0.;
    double pmax  = 0.;
    for (size_t j = 0; j < some.size(); ++j) {
        for (size_t k = 0; k < num_polynomials(T); ++k) {
            worst = std::max(worst, std::abs(a[j][k] - b[j][k]));
            pmax  = std::max(pmax, std::abs(b[j][k]));
        }
    }
    Log::info() << "T" << T << ": max abs difference " << worst << " (max |P| " << pmax << ")" << std::endl;
    EXPECT(worst < 1.e-11 * pmax);  // the recurrence's rounding near the poles (~n u; Belousov's ~u)
}

//-----------------------------------------------------------------------------

// products of LegendreOnTheFly against the products of its polynomials (columns), in fp64: inverse C = A P (rows by
// latitudes), direct C = A P^T (rows by n), symmetric and antisymmetric parts, for latitudes lat0 .. lat0 + nb - 1
template <typename Value>
void check_products(const LegendreOnTheFly& otf, int m, int lat0, int nb, int nrows, double tolerance,
                    double& worst) {
    const int T        = otf.truncation();
    const size_t nsym  = size_t(T - m + 2) / 2;
    const size_t nasym = size_t(T - m + 1) / 2;
    const auto ld      = size_t(nrows);
    std::vector<double> psym(nsym * size_t(nb));
    std::vector<double> pasym(nasym * size_t(nb));
    otf.columns(m, lat0, nb, psym.data(), pasym.data());

    std::mt19937 gen(unsigned(1000 * m + nrows));
    std::uniform_real_distribution<double> dist(-1., 1.);
    auto random = [&](size_t n) {
        std::vector<Value> v(n);
        for (auto& x : v) {
            x = static_cast<Value>(dist(gen));
        }
        return v;
    };
    std::vector<double> work(otf.workspace_size(nrows));

    // inverse: spectra (rows by n) to Fourier coefficients (rows by latitudes)
    {
        const auto As = random(ld * nsym);
        const auto Aa = random(ld * nasym);
        std::vector<Value> Cs(ld * size_t(nb));
        std::vector<Value> Ca(ld * size_t(nb));
        otf.multiply(m, lat0, nb, nrows, As.data(), Aa.data(), Cs.data(), Ca.data(), work.data());
        for (int c = 0; c < nb; ++c) {
            for (size_t r = 0; r < ld; ++r) {
                double rs = 0., ra = 0., scale = 0.;
                for (size_t l = 0; l < nsym; ++l) {
                    rs += double(As[r + ld * l]) * psym[nsym * size_t(c) + l];
                    scale += std::abs(psym[nsym * size_t(c) + l]);
                }
                for (size_t l = 0; l < nasym; ++l) {
                    ra += double(Aa[r + ld * l]) * pasym[nasym * size_t(c) + l];
                    scale += std::abs(pasym[nasym * size_t(c) + l]);
                }
                const double d = std::max(std::abs(double(Cs[r + ld * size_t(c)]) - rs),
                                          std::abs(double(Ca[r + ld * size_t(c)]) - ra));
                worst          = std::max(worst, d / std::max(scale, 1.));
            }
        }
    }

    // direct: Fourier coefficients (rows by latitudes) to spectra (rows by n)
    {
        const auto As = random(ld * size_t(nb));
        const auto Aa = random(ld * size_t(nb));
        std::vector<Value> Cs(ld * nsym);
        std::vector<Value> Ca(ld * nasym);
        otf.multiply_transposed(m, lat0, nb, nrows, As.data(), Aa.data(), Cs.data(), Ca.data(), work.data());
        auto check = [&](const std::vector<Value>& A, const std::vector<Value>& C, const std::vector<double>& P,
                         size_t nn) {
            for (size_t l = 0; l < nn; ++l) {
                for (size_t r = 0; r < ld; ++r) {
                    double ref = 0., scale = 0.;
                    for (int c = 0; c < nb; ++c) {
                        ref += double(A[r + ld * size_t(c)]) * P[nn * size_t(c) + l];
                        scale += std::abs(P[nn * size_t(c) + l]);
                    }
                    worst = std::max(worst, std::abs(double(C[r + ld * l]) - ref) / std::max(scale, 1.));
                }
            }
        };
        check(As, Cs, psym, nsym);
        check(Aa, Ca, pasym, nasym);
    }
    EXPECT(worst < tolerance);
}

CASE("LegendreOnTheFly: polynomials of every instruction set as the scalar reference's") {
    const int T     = 255;
    const auto lats = gaussian_hemisphere((T + 1) / 2).first;
    const int nl    = int(lats.size());
    const LegendreOnTheFly reference(T, nl, lats.data(), {4, 0, InstructionSet::scalar});
    for (const auto& simd : instruction_sets()) {
        const LegendreOnTheFly otf(T, nl, lats.data(), {4, 0, trans::mp::instruction_set(simd)});
        double worst = 0.;
        for (int m = 0; m <= T; ++m) {
            const size_t nsym  = size_t(T - m + 2) / 2;
            const size_t nasym = size_t(T - m + 1) / 2;
            std::vector<double> rs(nsym * size_t(nl)), ra(nasym * size_t(nl)), s(rs.size()), a(ra.size());
            reference.columns(m, 0, nl, rs.data(), ra.data());
            otf.columns(m, 0, nl, s.data(), a.data());
            for (size_t i = 0; i < s.size(); ++i) {
                worst = std::max(worst, std::abs(s[i] - rs[i]));
            }
            for (size_t i = 0; i < a.size(); ++i) {
                worst = std::max(worst, std::abs(a[i] - ra[i]));
            }
        }
        // the instruction sets round differently (FMA contraction or not), within the recurrence's own rounding:
        // ~n u near the poles (x86-64: scalar and baseline without FMA, avx2 with: T255 1e-12, |P| < 23)
        const double bound = 10. * T * std::numeric_limits<double>::epsilon() * 23.;
        Log::info() << simd << ": max abs difference " << worst << " (bound " << bound << ")" << std::endl;
        EXPECT(worst < bound);
    }
}

// the blockings of the fused products of an instruction set (the scalar implementation has none)
std::vector<std::pair<int, int>> blockings(const std::string& simd) {
    if (simd == "scalar") {
        return {{4, 0}};
    }
    std::vector<std::pair<int, int>> b;
    const std::vector<int> rows_list{1, 2, 3, 4};
    for (int rows : rows_list) {
        const std::vector<int> nvs{0, 1, 2, 4};
        for (int nv : nvs) {
            b.emplace_back(rows, nv);
        }
    }
    return b;
}

CASE("LegendreOnTheFly: products as the products of its polynomials, any rows, latitudes, blocking, instruction set") {
    // T255 at Gaussian latitudes (P(m, m) scaled near the poles for m > ~140); numbers of rows and latitudes not
    // multiples of any blocking, from the pole or not
    const int T     = 255;
    const auto lats = gaussian_hemisphere((T + 1) / 2).first;
    const int nl    = int(lats.size());
    for (const auto& simd : instruction_sets()) {
        for (const auto& blocking : blockings(simd)) {
            const int rows = blocking.first;
            const int nv   = blocking.second;
            const LegendreOnTheFly otf(T, nl, lats.data(), {rows, nv, trans::mp::instruction_set(simd)});
            double worst64 = 0.;
            double worst32 = 0.;
            const std::vector<int> ms{0, 1, 17, 150, 254, 255};
            const std::vector<std::pair<int, int>> bands{{0, nl}, {0, 1}, {3, 13}, {5, 37}};  // (first, number)
            for (int m : ms) {
                for (const auto& band : bands) {
                    const int lat0 = band.first;
                    const int nb   = band.second;
                    const std::vector<int> nrows_list{1, 2, 3, 5, 8, 11, 40};
                    for (int nrows : nrows_list) {
                        // the sums' order (fp64: 3e-16), the working precision's rounding (fp32: 6e-8)
                        check_products<double>(otf, m, lat0, nb, nrows, 1.e-14, worst64);
                        check_products<float>(otf, m, lat0, nb, nrows, 1.e-6, worst32);
                    }
                }
            }
            Log::info() << simd << ", blocking rows " << rows << ", nv " << nv << ": max relative difference "
                        << worst64 << " (fp64), " << worst32 << " (fp32)" << std::endl;
        }
    }
}

CASE("LegendreOnTheFly: tiles as columns (transposed), fp64 and fp32, every instruction set") {
    const int T     = 255;
    const auto lats = gaussian_hemisphere((T + 1) / 2).first;
    const int nl    = int(lats.size());
    for (const auto& simd : instruction_sets()) {
        const LegendreOnTheFly otf(T, nl, lats.data(), {4, 0, trans::mp::instruction_set(simd)});
        const std::vector<int> ms{0, 3, 150, 255};
        const std::vector<std::pair<int, int>> bands{{0, nl}, {7, 21}};  // (first, number)
        for (int m : ms) {
            for (const auto& band : bands) {
                const int lat0 = band.first;
                const int nb   = band.second;
                const size_t nsym  = size_t(T - m + 2) / 2;
                const size_t nasym = size_t(T - m + 1) / 2;
                const size_t ld    = size_t(nb + 15) / 16 * 16;
                std::vector<double> csym(nsym * size_t(nb)), casym(nasym * size_t(nb));
                otf.columns(m, lat0, nb, csym.data(), casym.data());
                std::vector<double> tsym(nsym * ld), tasym(nasym * ld);
                otf.tile(m, lat0, nb, ld, tsym.data(), tasym.data());
                std::vector<float> fsym(nsym * ld), fasym(nasym * ld);
                otf.tile(m, lat0, nb, ld, fsym.data(), fasym.data());
                bool same = true;
                for (int c = 0; c < nb; ++c) {
                    for (size_t l = 0; l < nsym; ++l) {
                        same = same && tsym[l * ld + size_t(c)] == csym[nsym * size_t(c) + l] &&
                               fsym[l * ld + size_t(c)] == float(csym[nsym * size_t(c) + l]);
                    }
                    for (size_t l = 0; l < nasym; ++l) {
                        same = same && tasym[l * ld + size_t(c)] == casym[nasym * size_t(c) + l] &&
                               fasym[l * ld + size_t(c)] == float(casym[nasym * size_t(c) + l]);
                    }
                }
                EXPECT(same);
            }
        }
    }
}

//-----------------------------------------------------------------------------

// products with tables (random polynomials): every instruction set as the scalar implementation, any rows (in
// passes of the kernels' rows, the remainder of any size), numbers of polynomials and latitudes not multiples of the
// vectors, fp64, fp32 and fp32 polynomials with fp64 sums (direct)
template <typename Value, typename Acc>
double table_products_difference(InstructionSet isa, int m, size_t k, int n) {
    std::mt19937 gen(unsigned(m * 1000 + int(k)));
    std::uniform_real_distribution<double> dist(-1., 1.);
    auto random = [&](size_t size, auto value) {
        std::vector<decltype(value)> v(size);
        for (auto& x : v) {
            x = static_cast<decltype(value)>(dist(gen));
        }
        return v;
    };
    const auto B = random(k * size_t(n), Value(0));
    double worst = 0.;
    auto compare = [&](const auto& c, const auto& ref, double scale) {
        for (size_t i = 0; i < c.size(); ++i) {
            worst = std::max(worst, std::abs(double(c[i]) - double(ref[i])) / scale);
        }
    };
    if constexpr (std::is_same_v<Value, Acc>) {  // inverse: C (m x n) = A (m x k) B
        const auto A = random(size_t(m) * k, Value(0));
        std::vector<Value> C(size_t(m) * size_t(n)), R(C.size()), work(size_t(m) * k);
        trans::mp::legendre_product(isa, A.data(), B.data(), C.data(), m, k, n, work.data());
        trans::mp::legendre_product(InstructionSet::scalar, A.data(), B.data(), R.data(), m, k, n, work.data());
        compare(C, R, double(k));
    }
    {  // direct: C (m x k) = A (m x n) B^T
        const auto A = random(size_t(m) * size_t(n), Acc(0));
        std::vector<Acc> C(size_t(m) * k), R(C.size()), work(size_t(m) * k);
        trans::mp::legendre_product_transposed(isa, A.data(), B.data(), C.data(), m, k, n, work.data());
        trans::mp::legendre_product_transposed(InstructionSet::scalar, A.data(), B.data(), R.data(), m, k, n,
                                               work.data());
        compare(C, R, double(n));
    }
    return worst;
}

CASE("Legendre products with tables: every instruction set as the scalar implementation") {
    for (const auto& simd : instruction_sets()) {
        const auto isa = trans::mp::instruction_set(simd);
        double fp64    = 0.;
        double fp32    = 0.;
        double mixed   = 0.;
        const std::vector<int> ms{1, 2, 3, 5, 8, 9, 16, 19};
        const std::vector<std::pair<size_t, int>> sizes{{1, 1}, {37, 23}, {128, 64}, {255, 130}};
        for (int m : ms) {
            for (const auto& size : sizes) {
                const size_t k = size.first;
                const int n    = size.second;
                fp64  = std::max(fp64, table_products_difference<double, double>(isa, m, k, n));
                fp32  = std::max(fp32, table_products_difference<float, float>(isa, m, k, n));
                mixed = std::max(mixed, table_products_difference<float, double>(isa, m, k, n));
            }
        }
        Log::info() << simd << ": max relative difference " << fp64 << " (fp64), " << fp32 << " (fp32), " << mixed
                    << " (fp32 polynomials, fp64 sums)" << std::endl;
        EXPECT(fp64 < 1.e-15);   // the sums' order (4e-17)
        EXPECT(fp32 < 1.e-6);    // (2e-8)
        EXPECT(mixed < 1.e-15);  // (fp64 sums: 0)
    }
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas

int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
