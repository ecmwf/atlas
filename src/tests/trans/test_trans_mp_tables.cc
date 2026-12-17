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
#include <string>
#include <vector>

#include "atlas/grid.h"
#include "atlas/option.h"
#include "atlas/trans/LegendreCacheCreator.h"
#include "atlas/trans/Trans.h"

#include "tests/AtlasTestEnvironment.h"
#include "tests/trans/TransMPTestTools.h"

namespace atlas {
namespace test {

//-----------------------------------------------------------------------------

using trans::Trans;

util::Config mp(const std::string& legendre, const std::string& precision = "fp64",
                const std::string& polar_cutoff = "auto", const std::string& tables = "recurrence") {
    util::Config config = option::type("mp");
    config.set("legendre", legendre);
    config.set("legendre_tables", tables);
    config.set("precision", precision);
    config.set("polar_cutoff", polar_cutoff);
    return config;
}

//-----------------------------------------------------------------------------

// the inverse transforms of single coefficients (m, n) by two configurations: max difference relative to the field
double single_coefficients_difference(const Trans& a, const Trans& b, const std::vector<int>& ms) {
    const int T  = a.truncation();
    double worst = 0.;
    for (int m : ms) {
        const std::vector<int> ns{m, m + 1, (m + T) / 2, T};
        for (int n : ns) {
            std::vector<double> sp(nb_spectral(T, 1), 0.);
            sp[spectral_index(T, m, std::min(n, T), 0, 0, 1)] = 1.;
            worst = std::max(worst, max_relative_difference(invtrans(a, sp, 1), invtrans(b, sp, 1)));
        }
    }
    return worst;
}

CASE("tables computed by the recurrence and by Belousov's method: the same polynomials (polar cutoff on and off)") {
    const int T = 255;
    const std::vector<std::string> grids{"F128", "O128"};
    for (const std::string& grid : grids) {
        const std::vector<std::string> cutoffs{"auto", "off"};
        for (const std::string& cutoff : cutoffs) {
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
    const std::vector<std::string> precisions{"fp64", "fp32"};
    for (const std::string& precision : precisions) {
        const Trans table(Grid("O128"), T, mp("table", precision, "auto", "recurrence"));
        const Trans otf(Grid("O128"), T, mp("on-the-fly", precision));
        const double d = single_coefficients_difference(otf, table, {0, 1, 7, 127, 254});
        Log::info() << "O128 T" << T << " " << precision << ": " << d << std::endl;
        EXPECT(d < (precision == "fp64" ? 1.e-14 : 1.e-6));  // the products' rounding only (fp64: 0)
    }
}

CASE("on the fly as Belousov's tables: inverse transforms (scalars and winds, global and cropped, few and many fields)") {
    const int T = 159;
    const std::vector<std::string> precisions{"fp64", "fp32"};
    for (const std::string& precision : precisions) {
        const double tolerance = precision == "fp64" ? 2.e-12 : 1.e-5;  // the working precision's rounding
        const std::vector<std::string> grids{"F80", "O80", "N80"};
        for (const std::string& grid : grids) {
            const std::vector<bool> crops{false, true};
            for (bool cropped : crops) {
                const Domain domain = cropped ? Domain(RectangularDomain({-25., 45.}, {30., 75.})) : Grid(grid).domain();
                const Trans table(Grid(grid), domain, T, mp("table", precision, "auto", "belousov"));
                const Trans otf(Grid(grid), domain, T, mp("on-the-fly", precision));
                const std::vector<int> nb_fields_list{1, 4, 9};
                for (int nb_fields : nb_fields_list) {
                    auto sp = random_spectra(T, nb_fields);
                    EXPECT(max_relative_difference(invtrans(otf, sp, nb_fields), invtrans(table, sp, nb_fields)) <
                           tolerance);
                }
                auto vo = random_spectra(T, 2, 2, true);
                auto d  = random_spectra(T, 2, 3, true);
                EXPECT(max_relative_difference(invtrans_winds(otf, vo, d, 2), invtrans_winds(table, vo, d, 2)) <
                       tolerance);
            }
        }
    }
}

CASE("on the fly as Belousov's tables: direct transforms") {
    const int T = 159;
    const std::vector<std::string> precisions{"fp64", "fp32"};
    for (const std::string& precision : precisions) {
        const double tolerance = precision == "fp64" ? 1.e-12 : 1.e-5;  // the working precision's rounding
        const std::vector<std::string> grids{"F80", "O80"};
        for (const std::string& grid : grids) {
            const Trans table(Grid(grid), T, mp("table", precision, "auto", "belousov"));
            const Trans otf(Grid(grid), T, mp("on-the-fly", precision));
            const std::vector<int> nb_fields_list{1, 4, 9};
            for (int nb_fields : nb_fields_list) {
                auto gp = invtrans(table, random_spectra(T, nb_fields), nb_fields);
                EXPECT(max_relative_difference(dirtrans(otf, gp, nb_fields), dirtrans(table, gp, nb_fields)) <
                       tolerance);
            }
        }
    }
}

CASE("matrix multiplications by the kernel and by BLAS alike, tables and on the fly, inverse and direct") {
    if (not ATLAS_HAVE_BLAS) {
        return;
    }
    const int T = 31;
    const std::vector<std::string> legendres{"table", "on-the-fly"};
    for (const std::string& legendre : legendres) {
        const std::vector<std::string> precisions{"fp64", "fp32"};
        for (const std::string& precision : precisions) {
            const double tolerance = precision == "fp64" ? 1.e-12 : 1.e-4;
            const auto config      = mp(legendre, precision) | util::Config("dirtrans_accumulation", "working");
            const Trans kernel(Grid("O32"), T, config | util::Config("matrix_multiply", "builtin-kernel"));
            const Trans blas(Grid("O32"), T, config | util::Config("matrix_multiply", "blas"));
            const std::vector<int> nb_fields_list{1, 4};
            for (int nb_fields : nb_fields_list) {
                auto sp = random_spectra(T, nb_fields);
                auto gp = invtrans(kernel, sp, nb_fields);
                EXPECT(max_relative_difference(invtrans(blas, sp, nb_fields), gp) < tolerance);
                EXPECT(max_relative_difference(dirtrans(blas, gp, nb_fields), dirtrans(kernel, gp, nb_fields)) <
                       tolerance);
            }
        }
    }
}

CASE("tables: least squares direct transforms of a cropped grid fit the area, as on the fly") {
    const int T = 31;
    const RectangularDomain area({-20., 70.}, {10., 70.});
    auto sp = random_spectra(T, 1);
    const std::vector<std::string> legendres{"table", "on-the-fly"};
    for (const std::string& legendre : legendres) {
        const std::vector<std::string> precisions{"fp64", "fp32"};
        for (const std::string& precision : precisions) {
            const Trans trans(Grid("O48"), area, T,
                              mp(legendre, precision) | util::Config("regional_dirtrans", "least_squares"));
            auto gp = invtrans(trans, sp, 1);
            EXPECT(max_relative_difference(invtrans(trans, dirtrans(trans, gp, 1), 1), gp) < 1.e-2);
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
