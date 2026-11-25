/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// Direct transforms of the "mp" spectral transforms backend, and the adjoint of its inverse transforms:
// - spectral -> grid -> spectral round trips (exact on regular Gaussian grids), scalars and winds, fp64/fp32
// - fields held separately (one pointer per field) as interleaved fields; matrix multiplications alike
// - fp32: products accumulated in fp64 or fp32, mean removed or not
// - the adjoint (dot-product test), global and cropped grids
// - cropped grids: "fill" and "least_squares"

#include <algorithm>
#include <cmath>
#include <random>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/grid.h"
#include "atlas/library/defines.h"
#include "atlas/option.h"
#include "atlas/trans/Trans.h"
#include "atlas/util/Earth.h"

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

// Random coefficients decaying like 1/(n+1); m = 0 real; m = T zero (ignored by the inverse transforms, as "local");
// n = 0 zero if requested (vorticity/divergence)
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

double max_abs(const std::vector<double>& v) {
    double r = 0.;
    for (auto x : v) {
        r = std::max(r, std::abs(x));
    }
    return r;
}

double max_relative_difference(const std::vector<double>& a, const std::vector<double>& ref) {
    ATLAS_ASSERT(a.size() == ref.size());
    double d = 0.;
    for (size_t i = 0; i < a.size(); ++i) {
        ATLAS_ASSERT(std::isfinite(a[i]));
        d = std::max(d, std::abs(a[i] - ref[i]));
    }
    return d / std::max(max_abs(ref), std::numeric_limits<double>::min());
}

double dot(const std::vector<double>& a, const std::vector<double>& b) {
    ATLAS_ASSERT(a.size() == b.size());
    double s = 0.;
    for (size_t i = 0; i < a.size(); ++i) {
        s += a[i] * b[i];
    }
    return s;
}

util::Config mp(const std::string& precision = "fp64") {
    util::Config config = option::type("mp");
    config.set("precision", precision);
    return config;
}

std::vector<double> invtrans(const Trans& trans, const std::vector<double>& sp, int nb_fields) {
    std::vector<double> gp(size_t(trans.grid().size()) * size_t(nb_fields));
    trans.invtrans(nb_fields, sp.data(), gp.data());
    return gp;
}

std::vector<double> dirtrans(const Trans& trans, const std::vector<double>& gp, int nb_fields) {
    std::vector<double> sp(nb_spectral(trans.truncation(), nb_fields));
    trans.dirtrans(nb_fields, gp.data(), sp.data());
    return sp;
}

constexpr double fp64_tolerance = 1.e-12;
constexpr double fp32_tolerance = 1.e-5;

//-----------------------------------------------------------------------------

CASE("mp dirtrans: spectral -> grid -> spectral, regular Gaussian grid (exact), fp64/fp32") {
    const int T = 31;
    for (const std::string grid : {"F32", "F48"}) {
        for (const std::string precision : {"fp64", "fp32"}) {
            for (int nb_fields : {1, 3, 8}) {
                Trans trans(Grid(grid), T, mp(precision));
                auto sp  = random_spectra(T, nb_fields);
                auto sp2 = dirtrans(trans, invtrans(trans, sp, nb_fields), nb_fields);
                const double err = max_relative_difference(sp2, sp);
                Log::info() << grid << " T" << T << " " << precision << " nb_fields=" << nb_fields << ": " << err
                            << std::endl;
                EXPECT(err < (precision == "fp64" ? fp64_tolerance : fp32_tolerance));
            }
        }
    }
}

CASE("mp dirtrans: spectral -> grid -> spectral, reduced Gaussian grid") {
    // exact up to the reduced rows' wavenumbers (as the inverse transform truncates there): T lower than the grid's
    for (const auto& [grid, T, tolerance] : std::vector<std::tuple<std::string, int, double>>{
             {"O32", 15, 1.e-9}, {"O32", 31, 1.e-3}, {"O64", 31, 1.e-9}}) {
        Trans trans(Grid(grid), T, mp("fp64"));
        auto sp          = random_spectra(T, 2);
        auto sp2         = dirtrans(trans, invtrans(trans, sp, 2), 2);
        const double err = max_relative_difference(sp2, sp);
        Log::info() << grid << " T" << T << ": " << err << std::endl;
        EXPECT(err < tolerance);
    }
}

CASE("mp dirtrans: FFTW and pocketfft alike") {
    std::vector<std::string> ffts;
    if (ATLAS_HAVE_FFTW) {
        ffts.emplace_back("FFTW");
    }
    if (ATLAS_HAVE_POCKETFFT) {
        ffts.emplace_back("pocketfft");
    }
    for (const auto& fft : ffts) {
        for (const std::string grid : {"F32", "O32"}) {
            Trans trans(Grid(grid), 15, mp("fp64") | util::Config("fft", fft));
            auto sp          = random_spectra(15, 2);
            auto sp2         = dirtrans(trans, invtrans(trans, sp, 2), 2);
            const double err = max_relative_difference(sp2, sp);
            Log::info() << fft << " " << grid << ": " << err << std::endl;
            EXPECT(err < fp64_tolerance);
        }
    }
}

CASE("mp dirtrans: winds, vorticity/divergence -> u, v -> vorticity/divergence") {
    const int T = 31;
    for (const std::string precision : {"fp64", "fp32"}) {
        for (int nb_pairs : {1, 2}) {
            Trans trans(Grid("F32"), T, mp(precision));
            auto vor = random_spectra(T, nb_pairs, 1, true);
            auto div = random_spectra(T, nb_pairs, 2, true);
            for (auto& v : vor) {
                v *= 1.e-5;
            }
            for (auto& v : div) {
                v *= 1.e-5;
            }
            std::vector<double> gp(2 * size_t(trans.grid().size()) * size_t(nb_pairs));
            trans.invtrans(nb_pairs, vor.data(), div.data(), gp.data());

            std::vector<double> vor2(vor.size()), div2(div.size());
            trans.dirtrans(nb_pairs, gp.data(), vor2.data(), div2.data());
            const double err = std::max(max_relative_difference(vor2, vor), max_relative_difference(div2, div));
            Log::info() << "winds " << precision << " nb_pairs=" << nb_pairs << ": " << err << std::endl;
            // (winds: errors relative to the largest coefficient, amplified by a / n from vorticity/divergence to u, v)
            EXPECT(err < (precision == "fp64" ? 1.e-11 : fp32_tolerance));
        }
    }
}

CASE("mp dirtrans: fields held separately, as interleaved fields; matrix multiplications alike") {
    const int T     = 31;
    const int nb_sc = 3;
    const int nb_vd = 2;
    const size_t N  = size_t(Grid("O32").size());
    std::vector<std::string> multiplications{"auto", "builtin-kernel"};
    if (ATLAS_HAVE_BLAS) {
        multiplications.emplace_back("blas");
    }
    multiplications.emplace_back("generic");  // eckit dense backend (fp64)

    // u, v of each pair then scalars, from the inverse transform
    Trans reference(Grid("O32"), T, mp("fp64"));
    auto sc = random_spectra(T, nb_sc, 3);
    auto vo = random_spectra(T, nb_vd, 4, true);
    auto di = random_spectra(T, nb_vd, 5, true);
    std::vector<double> gp((2 * nb_vd + nb_sc) * N);
    reference.invtrans(nb_sc, sc.data(), nb_vd, vo.data(), di.data(), gp.data());

    std::vector<double> sc_ref(sc.size()), vo_ref(vo.size()), di_ref(di.size());
    reference.dirtrans(nb_vd, gp.data(), vo_ref.data(), di_ref.data());
    reference.dirtrans(nb_sc, gp.data() + 2 * nb_vd * N, sc_ref.data());

    for (const auto& mm : multiplications) {
        Trans trans(Grid("O32"), T, mp("fp64") | util::Config("matrix_multiply", mm));
        const size_t nsp = nb_spectral(T, 1);
        std::vector<std::vector<double>> sc_sep(nb_sc, std::vector<double>(nsp)), vo_sep(nb_vd, std::vector<double>(nsp)),
            di_sep(nb_vd, std::vector<double>(nsp));
        std::vector<const double*> gp_ptrs;
        std::vector<double*> sc_ptrs, vo_ptrs, di_ptrs;
        for (int f = 0; f < 2 * nb_vd + nb_sc; ++f) {
            gp_ptrs.push_back(gp.data() + size_t(f) * N);
        }
        for (auto& v : sc_sep) {
            sc_ptrs.push_back(v.data());
        }
        for (int i = 0; i < nb_vd; ++i) {
            vo_ptrs.push_back(vo_sep[i].data());
            di_ptrs.push_back(di_sep[i].data());
        }
        trans.dirtrans(nb_sc, nb_vd, gp_ptrs.data(), sc_ptrs.data(), vo_ptrs.data(), di_ptrs.data());

        double err = 0.;
        auto compare = [&](const std::vector<std::vector<double>>& sep, const std::vector<double>& ref, int nb) {
            for (int f = 0; f < nb; ++f) {
                std::vector<double> one(nsp);
                for (size_t i = 0; i < nsp; ++i) {
                    one[i] = ref[i * size_t(nb) + size_t(f)];
                }
                err = std::max(err, max_relative_difference(sep[f], one));
            }
        };
        compare(sc_sep, sc_ref, nb_sc);
        compare(vo_sep, vo_ref, nb_vd);
        compare(di_sep, di_ref, nb_vd);
        Log::info() << "separate, matrix_multiply=" << mm << ": " << err << std::endl;
        EXPECT(err < fp64_tolerance);
    }
}

CASE("mp dirtrans fp32: products accumulated in fp64 or fp32, mean removed or not") {
    // a field with a large mean and steeply decaying coefficients (as temperature): its smallest coefficients are
    // where fp32 errors show
    const int T = 63;
    Trans reference(Grid("F64"), T, mp("fp64"));
    auto sp = random_spectra(T, 1);
    for (int m = 0; m <= T; ++m) {
        for (int n = m; n <= T; ++n) {
            for (int imag = 0; imag < 2; ++imag) {
                sp[spectral_index(T, m, n, imag, 0, 1)] /= double(n + 1) * double(n + 1);
            }
        }
    }
    sp[0] = 280.;
    auto gp     = invtrans(reference, sp, 1);
    auto sp_ref = dirtrans(reference, gp, 1);

    // error of the tail (n > T / 2), relative to the tail's amplitude
    auto tail_error = [&](const std::vector<double>& s) {
        double err = 0., amp = 0.;
        for (int m = 0; m <= T; ++m) {
            for (int n = std::max(m, T / 2 + 1); n <= T; ++n) {
                for (int imag = 0; imag < 2; ++imag) {
                    const size_t i = spectral_index(T, m, n, imag, 0, 1);
                    err            = std::max(err, std::abs(s[i] - sp_ref[i]));
                    amp            = std::max(amp, std::abs(sp_ref[i]));
                }
            }
        }
        return err / amp;
    };

    std::map<std::string, double> errors;
    for (const std::string accumulation : {"fp64", "working"}) {
        for (bool remove_mean : {true, false}) {
            Trans trans(Grid("F64"), T,
                        mp("fp32") | util::Config("dirtrans_accumulation", accumulation) |
                            util::Config("dirtrans_remove_mean", remove_mean));
            const std::string name = accumulation + (remove_mean ? ", mean removed" : ", mean kept");
            errors[name]           = tail_error(dirtrans(trans, gp, 1));
            Log::info() << "fp32 accumulation " << name << ": tail error " << errors[name] << std::endl;
        }
    }
    EXPECT(errors["fp64, mean removed"] <= errors["working, mean kept"]);
    EXPECT(errors["fp64, mean removed"] < 1.e-2);
}

CASE("mp invtrans_adj: the adjoint of invtrans (dot products), global and cropped grids, scalars and winds") {
    const int T = 31;
    struct Case {
        std::string grid;
        Domain domain;
    };
    for (const auto& c : std::vector<Case>{{"F32", Domain()},
                                           {"O32", Domain()},
                                           {"O32", RectangularDomain({-10., 40.}, {20., 60.})},
                                           {"F32", RectangularDomain({-10., 40.}, {-30., 10.})}}) {
        for (const std::string precision : {"fp64", "fp32"}) {
            Grid global(c.grid);
            Trans trans(global, c.domain ? c.domain : global.domain(), T, mp(precision));
            const size_t N = size_t(trans.grid().size());

            std::mt19937 gen(7);
            std::uniform_real_distribution<double> dist(-1., 1.);
            std::vector<double> g(3 * N);
            for (auto& v : g) {
                v = dist(gen);
            }

            // scalars: <A s, g> = <s, A^T g>
            auto s = random_spectra(T, 1);
            std::vector<double> As(N), ATg(s.size());
            trans.invtrans(1, s.data(), As.data());
            trans.invtrans_adj(1, g.data(), ATg.data());
            const double lhs = dot(As, std::vector<double>(g.begin(), g.begin() + N));
            const double rhs = dot(s, ATg);

            // winds: <A (vor, div), (u, v)> = <(vor, div), A^T (u, v)>
            auto vo = random_spectra(T, 1, 3, true);
            auto di = random_spectra(T, 1, 4, true);
            std::vector<double> Auv(2 * N), vo_adj(vo.size()), di_adj(di.size());
            trans.invtrans(1, vo.data(), di.data(), Auv.data());
            trans.invtrans_adj(1, g.data() + N, vo_adj.data(), di_adj.data());
            const double lhs_w = dot(Auv, std::vector<double>(g.begin() + N, g.end()));
            const double rhs_w = dot(vo, vo_adj) + dot(di, di_adj);

            const double err   = std::abs(lhs - rhs) / std::abs(lhs);
            const double err_w = std::abs(lhs_w - rhs_w) / std::abs(lhs_w);
            Log::info() << c.grid << " " << trans.grid().domain() << " " << precision << ": scalars " << err
                        << ", winds " << err_w << std::endl;
            const double tolerance = precision == "fp64" ? 1.e-12 : 1.e-5;
            EXPECT(err < tolerance);
            EXPECT(err_w < tolerance);
        }
    }
}

CASE("mp dirtrans, cropped grids: fill and least_squares") {
    const int T = 31;
    Grid global("O48");
    const RectangularDomain area({-20., 70.}, {10., 70.});

    // a band-limited global field (and winds), and its values on the area
    Trans trans_global(global, T, mp("fp64"));
    auto sp  = random_spectra(T, 1);
    auto vo  = random_spectra(T, 1, 3, true);
    auto di  = random_spectra(T, 1, 4, true);
    for (auto& v : vo) {
        v *= 1.e-5;
    }
    for (auto& v : di) {
        v *= 1.e-5;
    }

    struct Setting {
        std::string method;
        double lambda;
        int iterations;
    };
    double err_fill = 0.;
    for (const auto& [method, lambda, iterations] :
         std::vector<Setting>{{"fill", 1.e-6, 100}, {"least_squares", 1.e-6, 100}, {"least_squares", 1.e-6, 400}}) {
        Trans trans(global, area, T,
                    mp("fp64") | util::Config("regional_dirtrans", method) |
                        util::Config("least_squares_lambda", lambda) |
                        util::Config("least_squares_max_iterations", iterations));
        const size_t N = size_t(trans.grid().size());
        std::vector<double> gp(3 * N);  // u, v, scalar
        trans.invtrans(1, sp.data(), 1, vo.data(), di.data(), gp.data());

        std::vector<double> sp2(sp.size()), vo2(vo.size()), di2(di.size());
        const double* gp_ptrs[] = {gp.data(), gp.data() + N, gp.data() + 2 * N};
        double* sc_ptrs[]       = {sp2.data()};
        double* vo_ptrs[]       = {vo2.data()};
        double* di_ptrs[]       = {di2.data()};
        trans.dirtrans(1, 1, gp_ptrs, sc_ptrs, vo_ptrs, di_ptrs);

        // the area through the inverse transform of the coefficients found
        std::vector<double> gp2(3 * N);
        trans.invtrans(1, sp2.data(), 1, vo2.data(), di2.data(), gp2.data());
        auto part = [N](const std::vector<double>& v, int f) {
            return std::vector<double>(v.begin() + size_t(f) * N, v.begin() + size_t(f + 1) * N);
        };
        const double err_scalar = max_relative_difference(part(gp2, 2), part(gp, 2));
        const double err_wind   = std::max(max_relative_difference(part(gp2, 0), part(gp, 0)),
                                           max_relative_difference(part(gp2, 1), part(gp, 1)));
        Log::info() << method << " lambda=" << lambda << " iterations=" << iterations << ": area reproduced within " << err_scalar << " (scalar), " << err_wind << " (winds)"
                    << std::endl;
        // fill: approximate (the extended field is not band-limited); least_squares: the area's fit converges with
        // the iterations
        if (method == "fill") {
            err_fill = err_scalar;
            EXPECT(err_scalar < 0.5);
        }
        else {
            const double tolerance = iterations > 100 ? 2.e-3 : 1.e-2;
            EXPECT(err_scalar < tolerance && err_scalar < err_fill / 10.);
            EXPECT(err_wind < tolerance);
        }
    }

    // a scalar with a large mean (as temperatures in K): fitted as well, relative to its variations
    Trans trans(global, area, T, mp("fp64") | util::Config("regional_dirtrans", "least_squares"));
    const size_t N = size_t(trans.grid().size());
    std::vector<double> gp(N), sp2(sp.size()), gp2(N);
    trans.invtrans(1, sp.data(), gp.data());
    auto fit = [&](double mean) {
        std::vector<double> gp_mean(gp);
        for (auto& v : gp_mean) {
            v += mean;
        }
        trans.dirtrans(1, gp_mean.data(), sp2.data());
        trans.invtrans(1, sp2.data(), gp2.data());
        for (auto& v : gp2) {
            v -= mean;
        }
        return max_relative_difference(gp2, gp);
    };
    const double err_0    = fit(0.);
    const double err_mean = fit(1000. * max_abs(gp));
    Log::info() << "least_squares, mean 0: area reproduced within " << err_0 << ", large mean: " << err_mean
                << std::endl;
    EXPECT(err_mean < 2. * err_0);
}

CASE("mp dirtrans, missing values (NaN): least_squares fits the other points") {
    const int T = 31;
    Grid global("O48");
    auto sp = random_spectra(T, 1);
    auto vo = random_spectra(T, 1, 3, true);
    auto di = random_spectra(T, 1, 4, true);
    for (auto& v : vo) {
        v *= 1.e-5;
    }
    for (auto& v : di) {
        v *= 1.e-5;
    }

    for (bool cropped : {false, true}) {
        auto config = mp("fp64") | util::Config("missing_values", "least_squares");
        if (cropped) {
            config.set("regional_dirtrans", "least_squares");
        }
        Trans trans = cropped ? Trans(global, RectangularDomain({-20., 70.}, {10., 70.}), T, config)
                              : Trans(global, T, config);
        const size_t N = size_t(trans.grid().size());
        std::vector<double> gp(3 * N);  // u, v, scalar
        trans.invtrans(1, sp.data(), 1, vo.data(), di.data(), gp.data());

        // missing: a band of points (of the scalar, and of u only: missing in the pair)
        const double nan = std::numeric_limits<double>::quiet_NaN();
        std::vector<double> gp_missing(gp);
        std::vector<bool> missing(N, false);
        for (size_t i = N / 3; i < N / 3 + N / 20; ++i) {
            gp_missing[i] = gp_missing[2 * N + i] = nan;
            missing[i]                            = true;
        }

        std::vector<double> sp2(sp.size()), vo2(vo.size()), di2(di.size());
        const double* gp_ptrs[] = {gp_missing.data(), gp_missing.data() + N, gp_missing.data() + 2 * N};
        double* sc_ptrs[]       = {sp2.data()};
        double* vo_ptrs[]       = {vo2.data()};
        double* di_ptrs[]       = {di2.data()};
        trans.dirtrans(1, 1, gp_ptrs, sc_ptrs, vo_ptrs, di_ptrs);

        // the points that are not missing, through the inverse transform of the coefficients found
        std::vector<double> gp2(3 * N);
        trans.invtrans(1, sp2.data(), 1, vo2.data(), di2.data(), gp2.data());
        auto part = [&](const std::vector<double>& v, int f) {
            std::vector<double> p;
            for (size_t i = 0; i < N; ++i) {
                if (not missing[i]) {
                    p.push_back(v[size_t(f) * N + i]);
                }
            }
            return p;
        };
        const double err_scalar = max_relative_difference(part(gp2, 2), part(gp, 2));
        const double err_wind   = std::max(max_relative_difference(part(gp2, 0), part(gp, 0)),
                                           max_relative_difference(part(gp2, 1), part(gp, 1)));
        Log::info() << (cropped ? "cropped" : "global") << ", missing values: other points reproduced within "
                    << err_scalar << " (scalar), " << err_wind << " (winds)" << std::endl;
        EXPECT(err_scalar < 1.e-2);
        EXPECT(err_wind < 1.e-2);
    }

    // cropped grids: only with regional_dirtrans least_squares
    Trans fill(global, RectangularDomain({-20., 70.}, {10., 70.}), T,
               mp("fp64") | util::Config("missing_values", "least_squares") |
                   util::Config("regional_dirtrans", "fill"));
    std::vector<double> gp(size_t(fill.grid().size()), 1.), sp2(nb_spectral(T, 1));
    gp[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROWS(fill.dirtrans(1, gp.data(), sp2.data()));
    EXPECT_THROWS(Trans(global, T, mp("fp64") | util::Config("missing_values", "zero")));
}

CASE("mp dirtrans rejects what it cannot transform") {
    const int T = 15;
    Grid global("O16");
    std::vector<double> gp(size_t(global.size())), sp(nb_spectral(T, 1));

    // cropped grids need regional_dirtrans
    Trans cropped(global, RectangularDomain({0., 90.}, {0., 60.}), T, mp("fp64"));
    std::vector<double> gp_area(size_t(cropped.grid().size()));
    EXPECT_THROWS(cropped.dirtrans(1, gp_area.data(), sp.data()));
    EXPECT_THROWS(Trans(global, T, mp("fp64") | util::Config("regional_dirtrans", "extrapolate")));

    // Gaussian grids only
    Trans regular_ll(Grid("L32x17"), T, mp("fp64"));
    std::vector<double> gp_ll(size_t(regular_ll.grid().size()));
    EXPECT_THROWS(regular_ll.dirtrans(1, gp_ll.data(), sp.data()));

    EXPECT_THROWS(Trans(global, T, mp("fp32") | util::Config("dirtrans_accumulation", "fp16")));

    // missing values (NaN)
    Trans trans(global, T, mp("fp64"));
    gp[gp.size() / 2] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROWS(trans.dirtrans(1, gp.data(), sp.data()));
}

//-----------------------------------------------------------------------------

CASE("mp dirtrans: Field versions as the array versions") {
    const int T     = 31;
    const int nb_lv = 3;
    Trans trans(Grid("O32"), T, mp("fp64"));
    const idx_t N    = trans.grid().size();
    const size_t nsp = nb_spectral(T, 1);
    auto values      = [](const Field& f) {
        // copied into a sized vector, not by the range constructor (gcc 14 -O2: -Wfree-nonheap-object false positive)
        std::vector<double> v(size_t(f.size()));
        std::copy_n(f.array().data<double>(), v.size(), v.data());
        return v;
    };

    // scalars: a field, a field set
    auto gp_ref = invtrans(trans, random_spectra(T, 1), 1);
    auto sp_ref = dirtrans(trans, gp_ref, 1);
    Field gp("gp", array::make_datatype<double>(), array::make_shape(N));
    Field sp("sp", array::make_datatype<double>(), array::make_shape(nsp));
    std::copy(gp_ref.begin(), gp_ref.end(), gp.array().data<double>());
    trans.dirtrans(gp, sp);
    EXPECT(values(sp) == sp_ref);

    FieldSet gps, sps;
    gps.add(gp);
    sps.add(Field("sp2", array::make_datatype<double>(), array::make_shape(nsp)));
    trans.dirtrans(gps, sps);
    EXPECT(values(sps[0]) == sp_ref);

    // winds, one level: (2, points) and (points, 2); the array version takes u, then v
    auto vo = random_spectra(T, 1, 2, true);
    auto di = random_spectra(T, 1, 3, true);
    std::vector<double> uv(2 * size_t(N)), vo_ref(nsp), di_ref(nsp);
    trans.invtrans(1, vo.data(), di.data(), uv.data());
    trans.dirtrans(1, uv.data(), vo_ref.data(), di_ref.data());
    Field spvor("vor", array::make_datatype<double>(), array::make_shape(nsp));
    Field spdiv("div", array::make_datatype<double>(), array::make_shape(nsp));
    Field wind_cp("wind", array::make_datatype<double>(), array::make_shape(2, N));
    Field wind_pc("wind", array::make_datatype<double>(), array::make_shape(N, 2));
    auto cp = array::make_view<double, 2>(wind_cp);
    auto pc = array::make_view<double, 2>(wind_pc);
    for (idx_t i = 0; i < N; ++i) {
        for (idx_t c = 0; c < 2; ++c) {
            cp(c, i) = pc(i, c) = uv[size_t(c * N + i)];
        }
    }
    for (auto* wind : {&wind_cp, &wind_pc}) {
        trans.dirtrans_wind2vordiv(*wind, spvor, spdiv);
        EXPECT(values(spvor) == vo_ref);
        EXPECT(values(spdiv) == di_ref);
    }

    // winds, levels: spectra (coefficients, levels), wind (points, levels, 2), as invtrans_vordiv2wind's
    Field spvor_lv("vor", array::make_datatype<double>(), array::make_shape(nsp, nb_lv));
    Field spdiv_lv("div", array::make_datatype<double>(), array::make_shape(nsp, nb_lv));
    Field wind_lv("wind", array::make_datatype<double>(), array::make_shape(N, nb_lv, 2));
    vo = random_spectra(T, nb_lv, 4, true);
    di = random_spectra(T, nb_lv, 5, true);
    std::copy(vo.begin(), vo.end(), spvor_lv.array().data<double>());
    std::copy(di.begin(), di.end(), spdiv_lv.array().data<double>());
    trans.invtrans_vordiv2wind(spvor_lv, spdiv_lv, wind_lv);
    trans.dirtrans_wind2vordiv(wind_lv, spvor_lv, spdiv_lv);

    std::vector<double> uv_lv(2 * size_t(nb_lv) * size_t(N));
    vo_ref.resize(nsp * nb_lv);
    di_ref.resize(nsp * nb_lv);
    trans.invtrans(nb_lv, vo.data(), di.data(), uv_lv.data());
    trans.dirtrans(nb_lv, uv_lv.data(), vo_ref.data(), di_ref.data());
    EXPECT(values(spvor_lv) == vo_ref);
    EXPECT(values(spdiv_lv) == di_ref);
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas

int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
