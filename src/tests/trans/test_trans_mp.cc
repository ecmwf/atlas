/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// Correctness of the "mp" spectral transforms backend:
// - against analytic spherical harmonics (independent of any backend)
// - against the "local" backend it derives from, for the grid types and paths "local" supports
// - fp32 working precision against fp64, within single-precision tolerance
// - "mp" Legendre caches have the layout of "local" ones, in the working precision, with zero padding

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "atlas/grid.h"
#include "atlas/library/defines.h"
#include "atlas/option.h"
#include "atlas/trans/LegendreCacheCreator.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/mp/TransMP.h"
#include "atlas/trans/mp/TransMPCache.h"
#include "atlas/util/Constants.h"
#include "atlas/util/Earth.h"

#include "tests/AtlasTestEnvironment.h"
#include "tests/trans/TransMPTestTools.h"

namespace atlas {
namespace test {

//-----------------------------------------------------------------------------

using trans::Cache;
using trans::LegendreCacheCreator;
using trans::Trans;
using trans::mp::CacheContents;

// (random_spectra: m = T zero, for the comparisons with "local", which ignores m = T of scalars transformed without
// winds; "mp" transforms every m <= T, see test_trans_mp_formulation.cc)

util::Config mp(const std::string& precision = "fp64") {
    util::Config config = option::type("mp");
    config.set("legendre_precision", precision);
    return config;
}

// Single-precision tolerance: float epsilon (~6e-8), amplified by summation over O(T) Legendre terms and the FFT
constexpr double fp32_tolerance = 2.e-5;
constexpr double fp64_tolerance = 1.e-12;

//-----------------------------------------------------------------------------

CASE("analytic spherical harmonics") {
    // IFS normalisation (integral of P_n^m squared over [-1, 1] is 2), with real fields
    //   f = sum_m sum_n P_n^m(sin(lat)) (a_mn cos(m lon) - b_mn sin(m lon)) * (m > 0 ? 2 : 1)
    struct Harmonic {
        int m;
        int n;
        int imag;
        double (*f)(double lon, double lat);
    };
    const std::vector<Harmonic> harmonics{
        {0, 0, 0, [](double, double) { return 1.; }},
        {0, 1, 0, [](double, double lat) { return std::sqrt(3.) * std::sin(lat); }},
        {1, 1, 0, [](double lon, double lat) { return 2. * std::sqrt(1.5) * std::cos(lat) * std::cos(lon); }},
        {1, 2, 1,
         [](double lon, double lat) { return -2. * std::sqrt(7.5) * std::sin(lat) * std::cos(lat) * std::sin(lon); }},
        {0, 2, 0, [](double, double lat) { return std::sqrt(5.) * (1.5 * std::sin(lat) * std::sin(lat) - 0.5); }},
    };

    const int T = 21;
    const std::vector<std::string> gridnames{"O24", "F24", "N24", "L48x25"};
    for (const std::string& gridname : gridnames) {
        const std::vector<std::string> precisions{"fp64", "fp32"};
        for (const std::string& precision : precisions) {
            Grid grid(gridname);
            Trans trans(grid, T, mp(precision));
            // grids with pole latitudes: "local" (and "mp") move these to 89.9999999 deg, O(1e-9) away
            const double tolerance = precision == "fp64" ? 1.e-8 : fp32_tolerance;

            for (const auto& h : harmonics) {
                std::vector<double> sp(nb_spectral(T, 1), 0.);
                sp[spectral_index(T, h.m, h.n, h.imag, 0, 1)] = 1.;
                auto gp                                       = invtrans(trans, sp, 1);

                std::vector<double> ref;
                ref.reserve(gp.size());
                for (auto p : grid.lonlat()) {
                    ref.push_back(h.f(p.lon() * util::Constants::degreesToRadians(),
                                      p.lat() * util::Constants::degreesToRadians()));
                }
                const double err = max_relative_difference(gp, ref);
                Log::info() << gridname << " " << precision << " (m=" << h.m << ",n=" << h.n
                            << (h.imag ? ",imag" : ",real") << "): " << err << std::endl;
                EXPECT(err < tolerance);
            }
        }
    }
}

//-----------------------------------------------------------------------------

CASE("mp matches local (fp64), global and regional grids") {
    struct Case {
        std::string grid;
        int T;
        Domain domain;
    };
    const std::vector<Case> cases{
        {"O32", 31, Domain()},
        {"F32", 31, Domain()},
        {"N32", 31, Domain()},
        {"L64x33", 31, Domain()},
        // (not S64x32: "local" samples its rows from longitude 0, see test_trans_mp_formulation)
        {"O32", 31, RectangularDomain({-10., 40.}, {20., 60.})},
        {"F32", 31, RectangularDomain({-10., 40.}, {-30., 10.})},
        {"O64", 63, ZonalBandDomain({-20., 30.})},
        {"O64", 31, Domain()},  // truncation lower than grid resolution
        {"O32", 47, Domain()},  // rows' wavenumbers cut "quadratic" (truncation from 2/3 of the latitudes)
        {"O32", 95, Domain()},  // above the rows' longest Fourier series (wavenumbers on no row)
    };
    for (const auto& c : cases) {
        const std::vector<int> nb_fields_list{1, 3};
        for (int nb_fields : nb_fields_list) {
            // regional grids as crop of a global grid, as MIR does
            Grid global(c.grid);
            Domain domain = c.domain ? c.domain : global.domain();
            Trans local(global, domain, c.T, option::type("local"));
            Trans mp_fp64(global, domain, c.T, mp("fp64"));
            const Grid& grid = local.grid();

            auto sp      = random_spectra(c.T, nb_fields);
            auto gp_ref  = invtrans(local, sp, nb_fields);
            auto gp_fp64 = invtrans(mp_fp64, sp, nb_fields);

            const double err = max_relative_difference(gp_fp64, gp_ref);
            Log::info() << c.grid << " " << grid.domain() << " T" << c.T << " nb_fields=" << nb_fields << ": fp64 "
                        << err << std::endl;
            EXPECT(err < fp64_tolerance);
        }
    }
}

//-----------------------------------------------------------------------------

CASE("mp matches local, regional grids not nested in a global grid") {
    // regular regional grids: Fourier transform by matrix multiplication (no FFT); northern, then southern and across
    // the equator at a truncation whose high zonal wavenumbers are negligible towards the poles (the last latitudes
    // of both, and the first of the latter)
    struct Case {
        StructuredGrid grid;
        int T;
    };
    const std::vector<Case> cases{
        {StructuredGrid(grid::LinearSpacing({-10., 40.}, 51), grid::LinearSpacing({60., 20.}, 41)), 31},
        {StructuredGrid(grid::LinearSpacing({-10., 40.}, 8), grid::LinearSpacing({-5., -85.}, 33)), 127},
        {StructuredGrid(grid::LinearSpacing({-10., 40.}, 8), grid::LinearSpacing({85., -85.}, 35)), 127},
    };
    const std::vector<std::string> precisions{"fp64", "fp32"};
    const std::vector<int> numbers_of_fields{1, 3};
    for (const auto& c : cases) {
        Trans local(c.grid, c.T, option::type("local"));
        for (const auto& precision : precisions) {
            Trans trans(c.grid, c.T, mp(precision));
            const double tolerance = precision == "fp64" ? fp64_tolerance : fp32_tolerance;
            for (int nb_fields : numbers_of_fields) {
                auto sp = random_spectra(c.T, nb_fields);
                EXPECT(max_relative_difference(invtrans(trans, sp, nb_fields), invtrans(local, sp, nb_fields)) <
                       tolerance);
            }
            auto vor = random_spectra(c.T, 2, 1);
            auto div = random_spectra(c.T, 2, 2);
            EXPECT(max_relative_difference(invtrans_winds(trans, vor, div, 2), invtrans_winds(local, vor, div, 2)) <
                   tolerance);
        }
    }
}

//-----------------------------------------------------------------------------

CASE("mp fp32 matches fp64 within single-precision tolerance") {
    const std::vector<std::string> gridnames{"O32", "F32", "N32", "L64x33"};
    for (const std::string& gridname : gridnames) {
        const std::vector<int> nb_fields_list{1, 3};
        for (int nb_fields : nb_fields_list) {
            const int T = 31;
            Grid grid(gridname);
            Trans fp64(grid, T, mp("fp64"));
            Trans fp32(grid, T, mp("fp32"));

            auto sp     = random_spectra(T, nb_fields);
            auto gp_ref = invtrans(fp64, sp, nb_fields);
            auto gp     = invtrans(fp32, sp, nb_fields);

            const double err = max_relative_difference(gp, gp_ref);
            Log::info() << gridname << " T" << T << " nb_fields=" << nb_fields << ": fp32 " << err << std::endl;
            EXPECT(err < fp32_tolerance);
        }
    }
}

//-----------------------------------------------------------------------------

CASE("mp fp32 at a higher truncation: single precision with one field (kernels) and with many (BLAS)") {
    // (few fields are multiplied by kernels that compute in fp64, many by BLAS in fp32: errors differ, and grow with
    // the truncation)
    const int T = 639;
    const Grid grid("O320");
    const Trans fp64(grid, T, mp("fp64"));
    const Trans fp32(grid, T, mp("fp32"));
    const std::vector<int> nb_fields_list{1, 8};
    for (const int nb_fields : nb_fields_list) {
        const auto sp    = random_spectra(T, nb_fields);
        const double err = max_relative_difference(invtrans(fp32, sp, nb_fields), invtrans(fp64, sp, nb_fields));
        Log::info() << "O320 T" << T << " nb_fields=" << nb_fields << ": fp32 " << err << std::endl;
        EXPECT(err < 1.e-6);
    }
}

//-----------------------------------------------------------------------------

CASE("mp separate fields (one pointer per field) match interleaved fields") {
    const int T         = 31;
    const int nb_fields = 3;
    std::vector<PointXY> points;
    Grid structured("O16");
    for (auto p : structured.xy()) {
        points.push_back(p);
    }

    const std::vector<Grid> grids{Grid("O32"), Grid("L64x33"), Grid(UnstructuredGrid(points))};
    for (const Grid& grid : grids) {
        const std::vector<std::string> precisions{"fp64", "fp32"};
        for (const std::string& precision : precisions) {
            Trans trans(grid, T, mp(precision));
            auto* impl = dynamic_cast<const trans::mp::TransMP*>(trans.get());
            EXPECT(impl != nullptr);

            auto sp          = random_spectra(T, nb_fields);
            auto ref         = invtrans(trans, sp, nb_fields);
            const size_t nsp = nb_spectral(T, 1);
            const size_t ngp = size_t(grid.size());

            // separate fields
            std::vector<std::vector<double>> sp64(nb_fields, std::vector<double>(nsp));
            std::vector<std::vector<double>> gp64(nb_fields, std::vector<double>(ngp));
            std::vector<const double*> sp64p;
            std::vector<double*> gp64p;
            for (int f = 0; f < nb_fields; ++f) {
                for (size_t i = 0; i < nsp; ++i) {
                    sp64[f][i] = sp[f + nb_fields * i];
                }
                sp64p.push_back(sp64[f].data());
                gp64p.push_back(gp64[f].data());
            }
            impl->invtrans(nb_fields, sp64p.data(), gp64p.data());

            std::vector<double> gp64_all;
            for (int f = 0; f < nb_fields; ++f) {
                gp64_all.insert(gp64_all.end(), gp64[f].begin(), gp64[f].end());
            }
            EXPECT(gp64_all == ref);  // same operations, so identical
        }
    }
}

//-----------------------------------------------------------------------------

CASE("analytic winds: solid-body rotation about an equatorial axis, including the poles") {
    // rotation Omega x (x towards lat = 0, lon = 0), Omega = 1 / a: vorticity 2 cos(lat) cos(lon) / a (m = n = 1),
    // no divergence; u = -sin(lat) cos(lon), v = sin(lon), with u, v finite at the poles (only from m = 1)
    const int T    = 21;
    const double a = util::Earth::radius();
    const std::vector<Grid> grids{Grid("L64x33"), Grid("O24"), Grid("F24"),
                                  UnstructuredGrid(std::vector<PointXY>{{0., 90.}, {90., 90.}, {180., -90.}, {30., 45.}})};
    for (const auto& grid : grids) {
        const std::string gridname = grid.name();
        const std::vector<std::string> precisions{"fp64", "fp32"};
        for (const std::string& precision : precisions) {
            std::vector<double> vor(nb_spectral(T, 1), 0.);
            std::vector<double> div(nb_spectral(T, 1), 0.);
            vor[spectral_index(T, 1, 1, 0, 0, 1)] = 2. / (a * 2. * std::sqrt(1.5));  // f = 2 c P_1^1 cos(lon)

            auto gp = invtrans_winds(Trans(grid, T, mp(precision)), vor, div, 1);
            std::vector<double> ref;
            for (auto p : grid.lonlat()) {
                ref.push_back(-std::sin(p.lat() * util::Constants::degreesToRadians()) *
                              std::cos(p.lon() * util::Constants::degreesToRadians()));
            }
            for (auto p : grid.lonlat()) {
                ref.push_back(std::sin(p.lon() * util::Constants::degreesToRadians()));
            }
            const double err = max_relative_difference(gp, ref);
            Log::info() << gridname << " " << precision << " solid-body rotation winds: " << err << std::endl;
            EXPECT(err < (precision == "fp64" ? 1.e-12 : fp32_tolerance));
        }
    }
}

//-----------------------------------------------------------------------------

CASE("mp matches local, vorticity/divergence to wind") {
    const std::vector<std::string> gridnames{"O32", "F32", "L64x33"};
    for (const std::string& gridname : gridnames) {  // (not S64x32, as above)
        const int T         = 31;
        const int nb_fields = 4;
        Grid grid(gridname);
        auto vor = random_spectra(T, nb_fields, 1);
        auto div = random_spectra(T, nb_fields, 2);

        // L64x33 has pole rows, where "local" winds are U/cos(lat) at 89.9999999 deg, carrying rounding errors
        // amplified ~6e8 (~1e-7 in fp64); mp uses the limit at the pole instead
        const bool poles = gridname == "L64x33";
        auto ref         = invtrans_winds(Trans(grid, T, option::type("local")), vor, div, nb_fields);
        auto gp          = invtrans_winds(Trans(grid, T, mp("fp64")), vor, div, nb_fields);
        Log::info() << gridname << " vordiv fp64: " << max_relative_difference(gp, ref) << std::endl;
        EXPECT(max_relative_difference(gp, ref) < (poles ? 1.e-6 : fp64_tolerance));

        auto gp32 = invtrans_winds(Trans(grid, T, mp("fp32")), vor, div, nb_fields);
        Log::info() << gridname << " vordiv fp32: " << max_relative_difference(gp32, ref) << std::endl;
        EXPECT(max_relative_difference(gp32, ref) < fp32_tolerance);
    }
}

//-----------------------------------------------------------------------------

CASE("mp winds: pairs and scalars together, interleaved or separate fields") {
    const int T         = 31;
    const int nb_vordiv = 3;
    const int nb_scalar = 2;
    const std::vector<std::string> gridnames{"O32", "F32"};
    for (const std::string& gridname : gridnames) {
        const std::vector<std::string> precisions{"fp64", "fp32"};
        for (const std::string& precision : precisions) {
            Grid grid(gridname);
            Trans trans(grid, T, mp(precision));
            auto* impl = dynamic_cast<const trans::mp::TransMP*>(trans.get());
            EXPECT(impl != nullptr);

            auto vor = random_spectra(T, nb_vordiv, 1);
            auto div = random_spectra(T, nb_vordiv, 2);
            auto sp  = random_spectra(T, nb_scalar, 3);

            // reference: winds and scalars in separate calls
            auto ref_uv = invtrans_winds(trans, vor, div, nb_vordiv);
            auto ref_sp = invtrans(trans, sp, nb_scalar);
            std::vector<double> ref(ref_uv);
            ref.insert(ref.end(), ref_sp.begin(), ref_sp.end());

            // together, interleaved
            const size_t ngp = size_t(grid.size());
            std::vector<double> gp((2 * nb_vordiv + nb_scalar) * ngp);
            trans.invtrans(nb_scalar, sp.data(), nb_vordiv, vor.data(), div.data(), gp.data());
            // different numbers of fields per call can change the order of operations (GEMM blocking)
            const double tolerance = precision == "fp64" ? fp64_tolerance : fp32_tolerance;
            EXPECT(max_relative_difference(gp, ref) < tolerance);

            // together, separate fields
            const size_t nsp = nb_spectral(T, 1);
            auto split       = [nsp](const std::vector<double>& in, int n) {
                std::vector<std::vector<double>> out(n, std::vector<double>(nsp));
                for (int f = 0; f < n; ++f) {
                    for (size_t i = 0; i < nsp; ++i) {
                        out[f][i] = in[f + n * i];
                    }
                }
                return out;
            };
            auto pointers = [](const std::vector<std::vector<double>>& v) {
                std::vector<const double*> p;
                for (const auto& x : v) {
                    p.push_back(x.data());
                }
                return p;
            };
            auto vor_sep = split(vor, nb_vordiv);
            auto div_sep = split(div, nb_vordiv);
            auto sp_sep  = split(sp, nb_scalar);
            std::vector<std::vector<double>> gp_sep(2 * nb_vordiv + nb_scalar, std::vector<double>(ngp));
            std::vector<double*> gp_ptr;
            for (auto& x : gp_sep) {
                gp_ptr.push_back(x.data());
            }
            impl->invtrans(nb_scalar, pointers(sp_sep).data(), nb_vordiv, pointers(vor_sep).data(),
                           pointers(div_sep).data(), gp_ptr.data());
            std::vector<double> gp_all;
            for (auto& x : gp_sep) {
                gp_all.insert(gp_all.end(), x.begin(), x.end());
            }
            EXPECT(gp_all == gp);  // same fields per call as interleaved, so identical
        }
    }
}

//-----------------------------------------------------------------------------

CASE("mp matches local, unstructured grid") {
    const int T = 15;
    std::vector<PointXY> points;
    Grid structured("O16");
    for (auto p : structured.xy()) {
        points.push_back(p);
    }
    Grid grid = UnstructuredGrid(points);

    // (local's precomputed variant omits m = T, so the reference is not precomputed)
    auto sp  = random_spectra(T, 2);
    auto vor = random_spectra(T, 1, 2);
    auto div = random_spectra(T, 1, 3);
    Trans local(grid, T, option::type("local"));
    auto ref    = invtrans(local, sp, 2);
    auto ref_uv = invtrans_winds(local, vor, div, 1);
    const std::vector<bool> precomputes{false, true};
    for (bool precompute : precomputes) {
        Trans trans(grid, T, mp("fp64") | util::Config("precompute", precompute));
        EXPECT(max_relative_difference(invtrans(trans, sp, 2), ref) < fp64_tolerance);
        EXPECT(max_relative_difference(invtrans_winds(trans, vor, div, 1), ref_uv) < fp64_tolerance);
    }
}

//-----------------------------------------------------------------------------

CASE("mp Legendre cache: in the working precision, layout of local, padding zero") {
    // tables per zonal wavenumber block, as values and padding
    auto split = [](const void* tables, size_t tables_bytes, auto value, int T, size_t nlats) {
        using Value = decltype(value);
        std::vector<double> values, padding;
        auto* data = static_cast<const Value*>(tables);
        size_t pos = 0;
        const std::vector<bool> symmetries{true, false};
        for (bool symmetric : symmetries) {
            for (int jm = 0; jm <= T + 1; ++jm) {
                const size_t n = size_t(symmetric ? (T + 1 - jm + 2) / 2 : (T + 1 - jm + 1) / 2) * nlats;
                values.insert(values.end(), data + pos, data + pos + n);
                padding.insert(padding.end(), data + pos + n, data + pos + (n + 7) / 8 * 8);
                pos += (n + 7) / 8 * 8;
            }
        }
        EXPECT(pos * sizeof(Value) == tables_bytes);
        return std::make_pair(values, padding);
    };
    auto bytes = [](const Cache& cache) {
        auto* begin = static_cast<const char*>(cache.legendre().data());
        return std::vector<char>(begin, begin + cache.legendre().size());
    };

    const std::vector<std::string> gridnames{"O32", "F32"};
    for (const std::string& gridname : gridnames) {
        const int T = 31;
        Grid grid(gridname);
        const size_t nlats = size_t(StructuredGrid(grid).ny() + 1) / 2;

        const util::Config table("legendre", "table");
        LegendreCacheCreator mp_creator(grid, T, mp("fp64") | table);
        LegendreCacheCreator mp32_creator(grid, T, mp("fp32") | table);
        LegendreCacheCreator local_creator(grid, T, option::type("local"));
        EXPECT(mp_creator.supported());
        EXPECT(mp_creator.uid() != local_creator.uid());
        EXPECT(mp_creator.uid() != mp32_creator.uid());

        Cache mp_cache    = mp_creator.create();
        Cache mp32_cache  = mp32_creator.create();
        Cache local_cache = local_creator.create();
        const size_t tables_bytes = CacheContents(mp_cache.legendre()).tables_bytes;
        EXPECT(tables_bytes == local_cache.legendre().size());
        EXPECT(2 * CacheContents(mp32_cache.legendre()).tables_bytes == tables_bytes);

        // layout of local: values agree to rounding; padding zero (in local uninitialised); caches reproducible
        // (the cache of local is its tables, and nothing else)
        const CacheContents mp_tables(mp_cache.legendre());
        const CacheContents mp32_tables(mp32_cache.legendre());
        const auto mp_split   = split(mp_tables.tables, mp_tables.tables_bytes, double(), T, nlats);
        const auto mp32_split = split(mp32_tables.tables, mp32_tables.tables_bytes, float(), T, nlats);
        const auto local_values =
            split(local_cache.legendre().data(), local_cache.legendre().size(), double(), T, nlats).first;
        const auto& mp_values    = mp_split.first;
        const auto& mp_padding   = mp_split.second;
        const auto& mp32_values  = mp32_split.first;
        const auto& mp32_padding = mp32_split.second;
        double d = 0.;
        double d32 = 0.;
        for (size_t i = 0; i < mp_values.size(); ++i) {
            d   = std::max(d, std::abs(mp_values[i] - local_values[i]));
            d32 = std::max(d32, std::abs(mp32_values[i] - local_values[i]));
        }
        Log::info() << gridname << " cache max difference: " << d << " (fp64), " << d32 << " (fp32)" << std::endl;
        EXPECT(d < 1.e-12);
        EXPECT(d32 < 1.e-6);
        EXPECT(std::all_of(mp_padding.begin(), mp_padding.end(), [](double x) { return x == 0.; }));
        EXPECT(std::all_of(mp32_padding.begin(), mp32_padding.end(), [](double x) { return x == 0.; }));
        EXPECT(bytes(mp_creator.create()) == bytes(mp_cache));
        EXPECT(bytes(mp32_creator.create()) == bytes(mp32_cache));

        // caches serve their precision only
        auto sp  = random_spectra(T, 1);
        auto ref = invtrans(Trans(grid, T, mp("fp64")), sp, 1);
        EXPECT(max_relative_difference(invtrans(Trans(mp_cache, grid, T, mp("fp64")), sp, 1), ref) < fp64_tolerance);
        EXPECT(max_relative_difference(invtrans(Trans(mp32_cache, grid, T, mp("fp32")), sp, 1), ref) < fp32_tolerance);
        EXPECT_THROWS(Trans(mp32_cache, grid, T, mp("fp64")));
        EXPECT_THROWS(Trans(mp_cache, grid, T, mp("fp32")));
    }
}

//-----------------------------------------------------------------------------

CASE("mp Legendre matrix multiplications: kernel or BLAS GEMM, other choices rejected") {
    const int T = 31;
    Grid grid("O32");
    const std::vector<int> nb_fields_list{1, 3, 6};
    for (int nb_fields : nb_fields_list) {
        auto sp  = random_spectra(T, nb_fields);
        auto ref = invtrans(Trans(grid, T, option::type("local")), sp, nb_fields);
        std::vector<std::string> fp64{"auto", "builtin-kernel"};
        std::vector<std::string> fp32{"auto", "builtin-kernel"};
        if (ATLAS_HAVE_BLAS) {
            fp64.emplace_back("blas");
            fp32.emplace_back("blas");
        }
        for (const auto& mm : fp64) {
            auto gp = invtrans(Trans(grid, T, mp("fp64") | util::Config("matrix_multiply", mm)), sp, nb_fields);
            EXPECT(max_relative_difference(gp, ref) < fp64_tolerance);
        }
        for (const auto& mm : fp32) {
            auto gp = invtrans(Trans(grid, T, mp("fp32") | util::Config("matrix_multiply", mm)), sp, nb_fields);
            EXPECT(max_relative_difference(gp, ref) < fp32_tolerance);
        }
    }
    const std::vector<std::string> backends{"generic", "lapack"};
    for (const std::string& mm : backends) {  // eckit dense backends (as "local")
        EXPECT_THROWS(Trans(grid, T, mp("fp64") | util::Config("matrix_multiply", mm)));
    }
}

//-----------------------------------------------------------------------------

CASE("mp matches local: reduced (also of asymmetric pl), regular and regional grids, scalars and winds, fp64/fp32") {
    // a reduced grid whose pl is not symmetric about the equator
    const StructuredGrid o16(Grid("O16"));
    std::vector<long> pl(o16.nx().begin(), o16.nx().end());
    pl[pl.size() - 3] += 4;
    pl[pl.size() - 5] -= 4;
    struct Case {
        Grid grid;
        int T;
        Domain domain;
    };
    const std::vector<Case> cases{
        {Grid("O32"), 31, Domain()},
        {Grid("F32"), 31, Domain()},
        {ReducedGaussianGrid(pl), 15, Domain()},
        {Grid("O32"), 31, RectangularDomain({-10., 40.}, {20., 60.})},
        {Grid("F32"), 31, RectangularDomain({-10., 40.}, {-30., 10.})},
    };
    for (const auto& c : cases) {
        const Domain domain = c.domain ? c.domain : c.grid.domain();
        const std::vector<int> nb_fields_list{1, 3};
        for (int nb_fields : nb_fields_list) {
            auto sp  = random_spectra(c.T, nb_fields);
            auto vor = random_spectra(c.T, nb_fields, 2);
            auto div = random_spectra(c.T, nb_fields, 3);
            Trans local(c.grid, domain, c.T, option::type("local"));
            Trans fp64(c.grid, domain, c.T, mp("fp64"));
            Trans fp32(c.grid, domain, c.T, mp("fp32"));
            auto ref    = invtrans(local, sp, nb_fields);
            auto ref_uv = invtrans_winds(local, vor, div, nb_fields);
            EXPECT(max_relative_difference(invtrans(fp64, sp, nb_fields), ref) < fp64_tolerance);
            EXPECT(max_relative_difference(invtrans_winds(fp64, vor, div, nb_fields), ref_uv) < fp64_tolerance);
            EXPECT(max_relative_difference(invtrans(fp32, sp, nb_fields), ref) < fp32_tolerance);
            EXPECT(max_relative_difference(invtrans_winds(fp32, vor, div, nb_fields), ref_uv) < fp32_tolerance);
        }
    }
}

//-----------------------------------------------------------------------------

CASE("one pointer per field: as interleaved fields, by default (local) and in place (mp)") {
    const int T = 31;
    Grid grid("O32");
    const size_t nb_sp = nb_spectral(T, 1);
    const size_t nb_gp = size_t(grid.size());

    // fields held separately, from interleaved spectra
    auto split = [&](const std::vector<double>& sp, int nb_fields) {
        std::vector<std::vector<double>> fields(nb_fields, std::vector<double>(nb_sp));
        for (int f = 0; f < nb_fields; ++f) {
            for (size_t i = 0; i < nb_sp; ++i) {
                fields[f][i] = sp[i * size_t(nb_fields) + size_t(f)];
            }
        }
        return fields;
    };
    auto pointers = [](const std::vector<std::vector<double>>& fields) {
        std::vector<const double*> p;
        for (auto& f : fields) {
            p.push_back(f.data());
        }
        return p;
    };
    auto concatenate = [](const std::vector<std::vector<double>>& fields) {
        std::vector<double> v;
        for (auto& f : fields) {
            v.insert(v.end(), f.begin(), f.end());
        }
        return v;
    };

    const int nb_scalar = 3;
    const int nb_vordiv = 2;
    auto sc            = random_spectra(T, nb_scalar, 1);
    auto vo            = random_spectra(T, nb_vordiv, 2);
    auto di            = random_spectra(T, nb_vordiv, 3);

    for (const auto& config : std::vector<util::Config>{option::type("local"), mp("fp64")}) {
        Trans trans(grid, T, config);

        // scalars
        {
            auto ref    = invtrans(trans, sc, nb_scalar);
            auto fields = split(sc, nb_scalar);
            std::vector<std::vector<double>> gp(nb_scalar, std::vector<double>(nb_gp));
            std::vector<double*> gp_ptr;
            for (auto& g : gp) {
                gp_ptr.push_back(g.data());
            }
            trans.invtrans(nb_scalar, pointers(fields).data(), gp_ptr.data(), option::global());
            EXPECT(max_relative_difference(concatenate(gp), ref) < fp64_tolerance);

            // grid-point fields contiguous in memory (written in place by default)
            std::vector<double> contiguous(nb_gp * nb_scalar);
            for (int f = 0; f < nb_scalar; ++f) {
                gp_ptr[f] = contiguous.data() + size_t(f) * nb_gp;
            }
            trans.invtrans(nb_scalar, pointers(fields).data(), gp_ptr.data(), option::global());
            EXPECT(max_relative_difference(contiguous, ref) < fp64_tolerance);
        }

        // vorticity/divergence pairs and scalars: u of each pair, then v of each pair, then the scalars
        {
            std::vector<double> ref(nb_gp * size_t(2 * nb_vordiv + nb_scalar));
            trans.invtrans(nb_scalar, sc.data(), nb_vordiv, vo.data(), di.data(), ref.data());

            auto sc_fields = split(sc, nb_scalar);
            auto vo_fields = split(vo, nb_vordiv);
            auto di_fields = split(di, nb_vordiv);
            std::vector<std::vector<double>> gp(2 * nb_vordiv + nb_scalar, std::vector<double>(nb_gp));
            std::vector<double*> gp_ptr;
            for (auto& g : gp) {
                gp_ptr.push_back(g.data());
            }
            trans.invtrans(nb_scalar, pointers(sc_fields).data(), nb_vordiv, pointers(vo_fields).data(),
                           pointers(di_fields).data(), gp_ptr.data(), option::global());
            EXPECT(max_relative_difference(concatenate(gp), ref) < fp64_tolerance);
        }
    }
}

//-----------------------------------------------------------------------------

CASE("mp polar_cutoff: auto, off, or a threshold") {
    const int T = 31;
    Grid grid("F32");
    auto sp  = random_spectra(T, 2);
    auto ref = invtrans(Trans(grid, T, option::type("local")), sp, 2);
    for (const auto& cutoff : std::vector<util::Config>{util::Config("polar_cutoff", "auto"),
                                                        util::Config("polar_cutoff", "off"),
                                                        util::Config("polar_cutoff", 0.),
                                                        util::Config("polar_cutoff", "1e-30")}) {
        EXPECT(max_relative_difference(invtrans(Trans(grid, T, mp("fp64") | cutoff), sp, 2), ref) < fp64_tolerance);
    }

    // a threshold above every polynomial: nothing left to transform, either way, but the mean (added back by the
    // direct transform to the (0, 0) coefficients)
    const Trans nothing(grid, T, mp("fp64") | util::Config("polar_cutoff", 1.e30));
    EXPECT(max_abs(invtrans(nothing, sp, 2)) == 0.);
    auto sp_nothing = dirtrans(nothing, ref, 2);
    for (int f = 0; f < 2; ++f) {
        sp_nothing[spectral_index(T, 0, 0, 0, f, 2)] = 0.;
    }
    EXPECT(max_abs(sp_nothing) == 0.);
}

//-----------------------------------------------------------------------------

CASE("mp spectral function space, from construction (serial, as local)") {
    const int T = 31;
    Trans trans(Grid("O32"), T, mp("fp64"));
    EXPECT(size_t(trans.spectral().nb_spectral_coefficients_global()) == nb_spectral(T, 1));
}

//-----------------------------------------------------------------------------

CASE("mp rejects unsupported configurations") {
    Grid grid("O16");
    EXPECT_THROWS(Trans(grid, 15, mp("fp16")));
    EXPECT_THROWS(Trans(grid, 15, mp("double")));
    EXPECT_THROWS(Trans(grid, 15, mp("fp32") | util::Config("matrix_multiply", "generic")));  // fp64-only backends
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("polar_cutoff", "on")));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("polar_cutoff", -1.e-3)));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("polar_cutoff", "1e-20x")));
    if (not ATLAS_HAVE_BLAS) {
        EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("matrix_multiply", "blas")));
    }
    {
        const InstructionSetScope unknown("sse2");  // (instruction sets: see SimdMP.h)
        EXPECT_THROWS(Trans(grid, 15, mp("fp64")));
    }
    if (trans::mp::detected_instruction_set() < trans::mp::InstructionSet::avx2) {
        const InstructionSetScope not_on_this_cpu("avx2");
        EXPECT_THROWS(Trans(grid, 15, mp("fp64")));
    }

    EXPECT_THROWS(Trans(grid, 0, mp("fp64")));  // truncation 0

    // options of unknown values
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("fft", "FFT2")));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("fft_precision", "fp16")));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("fft", "OFF") | util::Config("fft_precision", "fp32")));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("legendre", "matrix")));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("fill_width", 0.)));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("least_squares_lambda", -1.)));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("least_squares_tolerance", -1.)));
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("least_squares_max_iterations", -1)));

    // reduced regional grids, unless cropped from a global grid by the transform
    EXPECT_THROWS(Trans(Grid(grid, RectangularDomain({0., 90.}, {0., 45.})), 15, mp("fp64")));

    // reduced grids need an FFT; Legendre caches of unstructured grids; direct transforms of unstructured grids
    const Grid unstructured = UnstructuredGrid(std::vector<PointXY>{{0., 0.}, {90., 45.}});
    EXPECT_THROWS(invtrans(Trans(grid, 15, mp("fp64") | util::Config("fft", "OFF")), random_spectra(15, 1), 1));
    EXPECT_THROWS(Trans(unstructured, 15, mp("fp64") | util::Config("write_legendre", "unstructured.legendre")));
    std::vector<double> gp(2), sp(nb_spectral(15, 1));
    EXPECT_THROWS(Trans(unstructured, 15, mp("fp64")).dirtrans(1, gp.data(), sp.data()));

    // a Legendre cache written over an existing file (of tables: on the fly there is nothing to write)
    const eckit::PathName existing("test_trans_mp_existing.legendre");
    existing.touch();
    EXPECT_THROWS(Trans(grid, 15, mp("fp64") | util::Config("legendre", "table") | option::write_legendre(existing)));
    existing.unlink();
}

//-----------------------------------------------------------------------------

CASE("mp Legendre cache creator: Gaussian grids without projection, size of the working precision") {
    const int T = 31;
    const util::Config table("legendre", "table");  // (caches hold tables only if the transform uses them)
    LegendreCacheCreator fp64(Grid("O32"), T, mp("fp64") | table);
    LegendreCacheCreator fp32(Grid("O32"), T, mp("fp32") | table);
    EXPECT(fp64.supported());
    const size_t trailer = sizeof(trans::mp::CacheTrailer);  // (after the tables, see test_trans_mp_cache.cc)
    EXPECT(fp64.estimate() - trailer == 2 * (fp32.estimate() - trailer));
    EXPECT(LegendreCacheCreator(Grid("O32"), 3999, mp() | table).estimate() ==
           size_t(3999) * 3999 * 3999 / 2 * 8 + trailer);

    // identifiers of what changes the tables
    EXPECT(fp64.uid() != fp32.uid());

    EXPECT_NOT(LegendreCacheCreator(UnstructuredGrid(std::vector<PointXY>{{0., 0.}, {90., 45.}}), T, mp()).supported());
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas

int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
