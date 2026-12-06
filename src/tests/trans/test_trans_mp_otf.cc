/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// On-the-fly Legendre polynomials of the "mp" spectral transforms (sandbox, "legendre": "on-the-fly") against the
// tables of an independent computation (Belousov's, "legendre_tables": "belousov"): polynomials (single coefficients),
// inverse and direct transforms (round-off), round trips; and against tables computed by the same recurrence
// ("legendre_tables": "recurrence", the default): the same polynomials

#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "atlas/grid.h"
#include "atlas/grid/detail/spacing/gaussian/Latitudes.h"
#include "atlas/option.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/mp/LegendreOnTheFlyMP.h"
#include "atlas/trans/mp/LegendrePolynomialsMP.h"

#include "tests/AtlasTestEnvironment.h"

namespace atlas {
namespace test {

//-----------------------------------------------------------------------------

using trans::Trans;

size_t nb_spectral(int T, int nb_fields) {
    return size_t(T + 1) * size_t(T + 2) * size_t(nb_fields);
}

size_t spectral_index(int T, int m, int n, int imag, int jfld, int nb_fields) {
    const size_t k = size_t((2 * T + 3 - m) * m / 2 + (n - m));
    return size_t(jfld) + size_t(nb_fields) * (size_t(imag) + 2 * k);
}

std::vector<double> random_spectra(int T, int nb_fields, unsigned seed = 1, bool zero_n0 = false) {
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

double max_relative_difference(const std::vector<double>& a, const std::vector<double>& ref) {
    ATLAS_ASSERT(a.size() == ref.size());
    double d = 0.;
    double r = 0.;
    for (size_t i = 0; i < a.size(); ++i) {
        ATLAS_ASSERT(std::isfinite(a[i]));
        d = std::max(d, std::abs(a[i] - ref[i]));
        r = std::max(r, std::abs(ref[i]));
    }
    return d / std::max(r, std::numeric_limits<double>::min());
}

util::Config mp(const std::string& legendre, const std::string& precision = "fp64",
                const std::string& polar_cutoff = "auto", const std::string& tables = "belousov") {
    util::Config config = option::type("mp");
    config.set("legendre", legendre);
    config.set("legendre_tables", tables);
    config.set("precision", precision);
    config.set("polar_cutoff", polar_cutoff);
    return config;
}

std::vector<double> invtrans(const Trans& trans, const std::vector<double>& sp, int nb_fields) {
    std::vector<double> gp(size_t(trans.grid().size()) * size_t(nb_fields));
    trans.invtrans(nb_fields, sp.data(), gp.data());
    return gp;
}

std::vector<double> invtrans_wind(const Trans& trans, const std::vector<double>& vo, const std::vector<double>& d,
                                  int nb_fields) {
    std::vector<double> gp(size_t(trans.grid().size()) * size_t(2 * nb_fields));
    trans.invtrans(nb_fields, vo.data(), d.data(), gp.data());
    return gp;
}

std::vector<double> dirtrans(const Trans& trans, const std::vector<double>& gp, int nb_fields) {
    std::vector<double> sp(nb_spectral(trans.truncation(), nb_fields));
    trans.dirtrans(nb_fields, gp.data(), sp.data());
    return sp;
}

//-----------------------------------------------------------------------------

CASE("mp on-the-fly: polynomials (single coefficients) as the tables, polar cutoff on and off") {
    const int T = 255;
    for (const std::string grid : {"F128", "O128"}) {
        for (const std::string cutoff : {"auto", "off"}) {
            Trans table(Grid(grid), T, mp("table", "fp64", cutoff));
            Trans otf(Grid(grid), T, mp("on-the-fly", "fp64", cutoff));
            double worst = 0.;
            for (int m : {0, 1, 2, 7, 64, 127, 200, 250, 254}) {
                for (int n : {m, m + 1, (m + T) / 2, T}) {
                    std::vector<double> sp(nb_spectral(T, 1), 0.);
                    sp[spectral_index(T, m, n, 0, 0, 1)] = 1.;
                    worst = std::max(worst, max_relative_difference(invtrans(otf, sp, 1), invtrans(table, sp, 1)));
                }
            }
            Log::info() << grid << " T" << T << " polar_cutoff " << cutoff << ": max relative difference " << worst
                        << std::endl;
            EXPECT(worst < 2.e-12);  // Belousov's rounding (on the fly: T1279, 4e-11 of exact at most)
        }
    }
}

CASE("mp on-the-fly: polynomials as the tables computed by the same recurrence") {
    const int T = 255;
    for (const std::string precision : {"fp64", "fp32"}) {
        Trans table(Grid("O128"), T, mp("table", precision, "auto", "recurrence"));
        Trans otf(Grid("O128"), T, mp("on-the-fly", precision));
        double worst = 0.;
        for (int m : {0, 1, 7, 127, 254}) {
            for (int n : {m, m + 1, (m + T) / 2, T}) {
                std::vector<double> sp(nb_spectral(T, 1), 0.);
                sp[spectral_index(T, m, n, 0, 0, 1)] = 1.;
                worst = std::max(worst, max_relative_difference(invtrans(otf, sp, 1), invtrans(table, sp, 1)));
            }
        }
        Log::info() << "O128 T" << T << " " << precision << ": max relative difference " << worst << std::endl;
        EXPECT(worst < (precision == "fp64" ? 1.e-14 : 1.e-6));  // the products' rounding only
    }
}

CASE("mp on-the-fly: inverse transforms as the tables (scalars and winds, global and cropped, fp64/fp32)") {
    const int T = 159;
    for (const std::string precision : {"fp64", "fp32"}) {
        const double tolerance = precision == "fp64" ? 2.e-12 : 1.e-5;
        for (const std::string grid : {"F80", "O80", "N80"}) {
            for (bool cropped : {false, true}) {
                const Domain domain = cropped ? Domain(RectangularDomain({-25., 45.}, {30., 75.})) : Grid(grid).domain();
                Trans table(Grid(grid), domain, T, mp("table", precision));
                Trans otf(Grid(grid), domain, T, mp("on-the-fly", precision));
                for (int nb_fields : {1, 4, 9}) {  // 2, 8 and 18 rows: kernel and (with BLAS) GEMM
                    auto sp = random_spectra(T, nb_fields);
                    EXPECT(max_relative_difference(invtrans(otf, sp, nb_fields), invtrans(table, sp, nb_fields)) <
                           tolerance);
                }
                auto vo = random_spectra(T, 2, 2, true);
                auto d  = random_spectra(T, 2, 3, true);
                EXPECT(max_relative_difference(invtrans_wind(otf, vo, d, 2), invtrans_wind(table, vo, d, 2)) <
                       tolerance);
            }
        }
    }
}

CASE("mp on-the-fly: direct transforms as the tables, and exact round trips (regular Gaussian grid)") {
    const int T = 159;
    for (const std::string precision : {"fp64", "fp32"}) {
        const double tolerance = precision == "fp64" ? 1.e-12 : 1.e-5;
        for (const std::string grid : {"F80", "O80"}) {
            Trans table(Grid(grid), T, mp("table", precision));
            Trans otf(Grid(grid), T, mp("on-the-fly", precision));
            for (int nb_fields : {1, 4, 9}) {
                auto sp = random_spectra(T, nb_fields);
                auto gp = invtrans(table, sp, nb_fields);
                EXPECT(max_relative_difference(dirtrans(otf, gp, nb_fields), dirtrans(table, gp, nb_fields)) <
                       tolerance);
                if (grid == "F80") {
                    // spectral -> grid -> spectral, on the fly both ways
                    EXPECT(max_relative_difference(dirtrans(otf, invtrans(otf, sp, nb_fields), nb_fields), sp) <
                           tolerance);
                }
            }
        }
    }
}

CASE("mp on-the-fly: high truncation, P(m, m) below the fp64 range near the poles (polar cutoff off)") {
    const int T = 1279;
    Trans table(Grid("F640"), T, mp("table", "fp64", "off"));
    Trans otf(Grid("F640"), T, mp("on-the-fly", "fp64", "off"));
    auto sp = random_spectra(T, 1);
    const double d = max_relative_difference(invtrans(otf, sp, 1), invtrans(table, sp, 1));
    Log::info() << "F640 T" << T << ": max relative difference " << d << std::endl;
    EXPECT(d < 1.e-11);
}

CASE("mp on-the-fly: polynomials against Belousov's, every (m, n), high truncation (P(m, m) scaled near the poles)") {
    // LegendreOnTheFly directly (columns at single latitudes: the vector code, lanes padded), against
    // compute_legendre_polynomials_lat, at every 16th Gaussian latitude of T2047 (from the pole)
    const int T = 2047, trc = T + 1, N = (T + 1) / 2;
    std::vector<double> lat(2 * size_t(N));
    grid::spacing::gaussian::gaussian_latitudes_npole_spole(N, lat.data());
    std::vector<double> lats(N);
    for (int j = 0; j < N; ++j) {
        lats[j] = std::min(lat[j], 89.9999999) * M_PI / 180.;
    }
    const trans::mp::LegendreOnTheFly otf(trc, N, lats.data(), {});
    trans::mp::LegendrePolynomialsWorkspace workspace(trc);
    std::vector<double> belousov(size_t(trc + 2) * size_t(trc + 1) / 2);
    std::vector<double> sym(trc + 2);
    std::vector<double> asym(trc + 2);
    double worst = 0.;
    double pmax  = 0.;
    for (int j = 0; j < N; j += 16) {
        trans::mp::compute_legendre_polynomials_lat(lats[j], belousov.data(), workspace);
        for (int m = 0; m <= trc; ++m) {
            otf.columns(m, j, 1, sym.data(), asym.data());
            const size_t nsym  = size_t(trc - m + 2) / 2;
            const size_t nasym = size_t(trc - m + 1) / 2;
            for (int n = m; n <= trc; ++n) {
                const auto i   = size_t(n - m);
                const double p = i % 2 == 0 ? sym[nsym - 1 - i / 2] : asym[nasym - 1 - i / 2];
                const double b = belousov[size_t((2 * trc + 3 - m) * m / 2) + i];
                worst          = std::max(worst, std::abs(p - b));
                pmax           = std::max(pmax, std::abs(b));
            }
        }
    }
    Log::info() << "T" << T << ": max abs difference " << worst << " (max |P| " << pmax << ")" << std::endl;
    EXPECT(worst < 1.e-11 * pmax);  // Belousov's rounding near the poles (T1999: 2e-10 at |P| 33)
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas

int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
