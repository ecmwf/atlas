/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// The Legendre polynomials of the "mp" spectral transforms in their configurations, which give the same transforms:
// on the fly ("legendre": "on-the-fly", the default without a Legendre cache), or tables ("legendre": "table", the
// default with one) computed by the recurrence of LegendreOnTheFly ("legendre_tables": "recurrence", the default) or by
// Belousov's method ("belousov", as "local"). (The polynomials themselves, and the transforms against their
// formulation in every configuration: test_trans_mp_legendre.cc, test_trans_mp_formulation.cc)

#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "atlas/grid.h"
#include "atlas/option.h"
#include "atlas/trans/LegendreCacheCreator.h"
#include "atlas/trans/Trans.h"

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
                const std::string& polar_cutoff = "auto", const std::string& tables = "recurrence") {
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

// the inverse transforms of single coefficients (m, n) by two configurations: max difference relative to the field
double single_coefficients_difference(const Trans& a, const Trans& b, const std::vector<int>& ms) {
    const int T  = a.truncation();
    double worst = 0.;
    for (int m : ms) {
        for (int n : {m, m + 1, (m + T) / 2, T}) {
            std::vector<double> sp(nb_spectral(T, 1), 0.);
            sp[spectral_index(T, m, std::min(n, T), 0, 0, 1)] = 1.;
            worst = std::max(worst, max_relative_difference(invtrans(a, sp, 1), invtrans(b, sp, 1)));
        }
    }
    return worst;
}

CASE("tables computed by the recurrence and by Belousov's method: the same polynomials (polar cutoff on and off)") {
    const int T = 255;
    for (const std::string grid : {"F128", "O128"}) {
        for (const std::string cutoff : {"auto", "off"}) {
            const Trans recurrence(Grid(grid), T, mp("table", "fp64", cutoff, "recurrence"));
            const Trans belousov(Grid(grid), T, mp("table", "fp64", cutoff, "belousov"));
            const double d = single_coefficients_difference(recurrence, belousov, {0, 1, 2, 7, 64, 127, 200, 254});
            Log::info() << grid << " T" << T << " polar_cutoff " << cutoff << ": " << d << std::endl;
            EXPECT(d < 5.e-12);  // the recurrence's rounding, ~n u near the poles (T255 4e-13, icpx 3e-12; Belousov ~u)
        }
    }
}

CASE("on the fly and tables computed by the same recurrence: the same polynomials") {
    const int T = 255;
    for (const std::string precision : {"fp64", "fp32"}) {
        const Trans table(Grid("O128"), T, mp("table", precision, "auto", "recurrence"));
        const Trans otf(Grid("O128"), T, mp("on-the-fly", precision));
        const double d = single_coefficients_difference(otf, table, {0, 1, 7, 127, 254});
        Log::info() << "O128 T" << T << " " << precision << ": " << d << std::endl;
        EXPECT(d < (precision == "fp64" ? 1.e-14 : 1.e-6));  // the products' rounding only (fp64: 0)
    }
}

CASE("on the fly as Belousov's tables: inverse transforms (scalars and winds, global and cropped, few and many fields)") {
    const int T = 159;
    for (const std::string precision : {"fp64", "fp32"}) {
        const double tolerance = precision == "fp64" ? 2.e-12 : 1.e-5;  // the working precision's rounding
        for (const std::string grid : {"F80", "O80", "N80"}) {
            for (bool cropped : {false, true}) {
                const Domain domain = cropped ? Domain(RectangularDomain({-25., 45.}, {30., 75.})) : Grid(grid).domain();
                const Trans table(Grid(grid), domain, T, mp("table", precision, "auto", "belousov"));
                const Trans otf(Grid(grid), domain, T, mp("on-the-fly", precision));
                for (int nb_fields : {1, 4, 9}) {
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

CASE("on the fly as Belousov's tables: direct transforms") {
    const int T = 159;
    for (const std::string precision : {"fp64", "fp32"}) {
        const double tolerance = precision == "fp64" ? 1.e-12 : 1.e-5;  // the working precision's rounding
        for (const std::string grid : {"F80", "O80"}) {
            const Trans table(Grid(grid), T, mp("table", precision, "auto", "belousov"));
            const Trans otf(Grid(grid), T, mp("on-the-fly", precision));
            for (int nb_fields : {1, 4, 9}) {
                auto gp = invtrans(table, random_spectra(T, nb_fields), nb_fields);
                EXPECT(max_relative_difference(dirtrans(otf, gp, nb_fields), dirtrans(table, gp, nb_fields)) <
                       tolerance);
            }
        }
    }
}

CASE("all alike at high truncation (T1279, polar cutoff off: P(m, m) below the fp64 range near the poles)") {
    const int T = 1279;
    const Trans otf(Grid("F640"), T, mp("on-the-fly", "fp64", "off"));
    const Trans belousov(Grid("F640"), T, mp("table", "fp64", "off", "belousov"));
    auto sp        = random_spectra(T, 1);
    const double d = max_relative_difference(invtrans(otf, sp, 1), invtrans(belousov, sp, 1));
    Log::info() << "F640 T" << T << ": " << d << std::endl;
    EXPECT(d < 1.e-11);  // the recurrence's rounding (6e-14)
}

CASE("defaults: on the fly, unless given a Legendre cache (tables from it)") {
    // a cache in the other working precision: rejected by tables, ignored on the fly
    const int T = 31;
    Grid grid("O32");
    trans::LegendreCacheCreator creator(grid, T, mp("table", "fp32"));
    const trans::Cache fp32_cache = creator.create();
    util::Config fp64            = option::type("mp");
    EXPECT_THROWS(Trans(fp32_cache, grid, T, fp64));  // tables, by default with a cache
    EXPECT_NO_THROW(Trans(fp32_cache, grid, T, fp64 | util::Config("legendre", "on-the-fly")));
    EXPECT_NO_THROW(Trans(grid, T, fp64));  // on the fly, by default
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas

int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
