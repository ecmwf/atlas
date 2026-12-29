/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// Benchmark of the direct spectral transforms (grid-point to spectral) of the "mp" backend:
// - fields held separately (one pointer per field, as MIR holds them), from the inverse transform of random spectra
// - the direct transform of all the fields in one call, against one call per field (scalar, or wind pair), and
//   against the inverse transform of all the fields in one call (same transform object)
// - global grids: the round trip error (spectral -> grid -> spectral); cropped grids (--area, with
//   --regional_dirtrans fill or least_squares): the area's misfit through the inverse transform
// - the first direct transform (setup: Gaussian weights; cropped grids: the global transform, fill geometry) is timed
//   separately, then the minimum over iterations
// Each case prints a single "RESULT key=value ..." line, for scripting.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <random>
#include <sstream>
#include <cstdlib>
#include <string>
#include <vector>

#include "atlas/grid.h"
#include "atlas/option.h"
#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/AtlasTool.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/LegendreCacheCreator.h"
#include "atlas/trans/Trans.h"

using namespace atlas;

namespace {

using clock_type = std::chrono::steady_clock;

double seconds_since(clock_type::time_point start) {
    return std::chrono::duration<double>(clock_type::now() - start).count();
}

// one field: amplitude decaying like 1/(n+1), m = 0 real, m = T zero (ignored by the inverse transform), and for
// vorticity/divergence n = 0 zero (as well)
std::vector<double> random_spectra(int T, unsigned seed, double scale, bool vordiv) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1., 1.);
    std::vector<double> sp(size_t(T + 1) * size_t(T + 2), 0.);
    size_t k = 0;
    for (int m = 0; m <= T; ++m) {
        for (int n = m; n <= T; ++n, k += 2) {
            if (m < T && (n > 0 || not vordiv)) {
                sp[k]     = scale * dist(gen) / double(n + 1);
                sp[k + 1] = m == 0 ? 0. : scale * dist(gen) / double(n + 1);
            }
        }
    }
    return sp;
}

double max_relative_difference(const std::vector<std::vector<double>>& a, const std::vector<std::vector<double>>& ref) {
    double d = 0., r = 0.;
    for (size_t f = 0; f < a.size(); ++f) {
        for (size_t i = 0; i < a[f].size(); ++i) {
            d = std::max(d, std::abs(a[f][i] - ref[f][i]));
            r = std::max(r, std::abs(ref[f][i]));
        }
    }
    return d / (r > 0. ? r : 1.);
}

}  // namespace

class Tool : public AtlasTool {
    int execute(const Args& args) override;
    std::string briefDescription() override { return "Benchmark of direct spectral transforms (mp)"; }
    std::string usage() override { return name() + " --grid=O1280 --truncation=1279 [OPTION]... [--help]"; }

public:
    Tool(int argc, char** argv): AtlasTool(argc, argv) {
        add_option(new SimpleOption<std::string>("grid", "grid name (default O32)"));
        add_option(new SimpleOption<long>("truncation", "spectral truncation (default 31)"));
        add_option(new SimpleOption<std::string>("legendre_precision", "fp64 or fp32 (default fp64)"));
        add_option(new SimpleOption<std::string>("matrix_multiply", "Legendre products (default auto)"));
        add_option(new SimpleOption<std::string>("fields-list", "numbers of scalar fields, comma-separated"));
        add_option(new SimpleOption<std::string>("vordiv-list", "numbers of wind pairs, comma-separated"));
        add_option(new SimpleOption<long>("num-threads", "threads of OpenMP (default: OMP_NUM_THREADS)"));
        add_option(new SimpleOption<long>("niter", "number of timed iterations (default 3)"));
        add_option(new SimpleOption<std::string>("fft", "FFT backend, e.g. fftw-estimate or fftw-measure (default: mp's)"));
        add_option(new SimpleOption<std::string>("fft_precision", "precision of mp's FFTs: fp64 or fp32 (default fp64)"));
        add_option(new SimpleOption<std::string>("area", "cropped to North/West/South/East (default: global)"));
        add_option(new SimpleOption<std::string>("regional_dirtrans", "cropped grids: fill or least_squares"));
        add_option(new SimpleOption<long>("least_squares_max_iterations", "least_squares iterations (default 100)"));
        add_option(new SimpleOption<bool>("single", "also one call per field (default true)"));
        add_option(new SimpleOption<bool>("trace-report", "print the timings report (default false)"));
    }
};

int Tool::execute(const Args& args) {
    const std::string gridname  = args.getString("grid", "O32");
    const int T                 = int(args.getLong("truncation", 31));
    const std::string precision = args.getString("legendre_precision", "fp64");
    const std::string mm        = args.getString("matrix_multiply", "");
    const std::string regional  = args.getString("regional_dirtrans", "");
    const std::string fft       = args.getString("fft", "");
    const std::string fft_precision = args.getString("fft_precision", "fp64");
    const int niter             = int(args.getLong("niter", 3));

    if (long num_threads = 0; args.get("num-threads", num_threads) && num_threads > 0) {
        atlas_omp_set_num_threads(int(num_threads));
    }
    const bool single           = args.getBool("single", true);
    const long ls_iterations    = args.getLong("least_squares_max_iterations", 100);

    std::vector<std::pair<int, int>> cases;  // (scalars, wind pairs)
    auto counts = [&](const std::string& option) {
        std::vector<int> list;
        std::stringstream ss(args.getString(option, ""));
        for (std::string item; std::getline(ss, item, ',');) {
            list.push_back(std::stoi(item));
        }
        return list;
    };
    for (int n : counts("fields-list")) {
        cases.emplace_back(n, 0);
    }
    for (int n : counts("vordiv-list")) {
        cases.emplace_back(0, n);
    }
    if (cases.empty()) {
        cases.emplace_back(1, 0);
    }

    Grid global(gridname);
    Domain domain          = global.domain();
    const std::string area = args.getString("area", "");
    if (not area.empty()) {
        double n = 0, w = 0, s = 0, e = 0;
        ATLAS_ASSERT(std::sscanf(area.c_str(), "%lf/%lf/%lf/%lf", &n, &w, &s, &e) == 4, "--area=N/W/S/E");
        domain = RectangularDomain({w, e}, {s, n});
        ATLAS_ASSERT(not regional.empty(), "--area needs --regional_dirtrans");
    }

    util::Config config = option::type("mp");
    config.set("legendre_precision", precision);
    if (not mm.empty()) {
        config.set("matrix_multiply", mm);
    }
    if (not fft.empty()) {
        config.set("fft", fft);
    }
    config.set("fft_precision", fft_precision);
    if (not regional.empty()) {
        config.set("regional_dirtrans", regional);
        config.set("least_squares_max_iterations", ls_iterations);
    }

    auto start = clock_type::now();
    trans::Cache cache;
    // a Legendre cache (of tables) if tables are to be used (the default: on the fly)
    const char* legendre = std::getenv("ATLAS_TRANS_MP_LEGENDRE");
    if (legendre != nullptr && std::string(legendre) == "table") {
        ATLAS_TRACE_SCOPE("Legendre cache") {
            cache = trans::LegendreCacheCreator(global, T, config).create();
        }
    }
    trans::Trans trans(cache, global, domain, T, config);
    const double setup_s = seconds_since(start);
    const size_t N       = size_t(trans.grid().size());
    Log::info() << "setup: " << setup_s << " s, points " << N << std::endl;

    double first_s = -1.;  // the first direct transform (its setup)

    for (const auto& c : cases) {
        const int nb_scalar = c.first;
        const int nb_vordiv = c.second;
        const int nb_sp     = 2 * nb_vordiv + nb_scalar;  // spectral fields: vorticity, divergence, scalars
        ATLAS_TRACE("case fields=" + std::to_string(nb_scalar) + " vordiv=" + std::to_string(nb_vordiv));

        // spectra (vorticity of each pair, divergence of each pair, scalars), grid points (u, v of each pair, scalars)
        std::vector<std::vector<double>> sp(static_cast<size_t>(nb_sp)), sp2(static_cast<size_t>(nb_sp));
        for (int f = 0; f < nb_sp; ++f) {
            sp[f]  = random_spectra(T, unsigned(f + 1), f < 2 * nb_vordiv ? 1.e-5 : 1., f < 2 * nb_vordiv);
            sp2[f] = std::vector<double>(sp[f].size());
        }
        std::vector<std::vector<double>> gp(static_cast<size_t>(nb_sp), std::vector<double>(N));
        std::vector<const double*> sc_in, vo_in, di_in, gp_in;
        std::vector<double*> sc_out, vo_out, di_out, gp_out;
        for (int i = 0; i < nb_vordiv; ++i) {
            vo_in.push_back(sp[i].data());
            di_in.push_back(sp[nb_vordiv + i].data());
            vo_out.push_back(sp2[i].data());
            di_out.push_back(sp2[nb_vordiv + i].data());
        }
        for (int i = 0; i < nb_scalar; ++i) {
            sc_in.push_back(sp[2 * nb_vordiv + i].data());
            sc_out.push_back(sp2[2 * nb_vordiv + i].data());
        }
        for (auto& g : gp) {
            gp_in.push_back(g.data());
            gp_out.push_back(g.data());
        }

        auto invtrans = [&] {
            trans.invtrans(nb_scalar, sc_in.data(), nb_vordiv, vo_in.data(), di_in.data(), gp_out.data());
        };
        auto dirtrans = [&] {
            trans.dirtrans(nb_scalar, nb_vordiv, gp_in.data(), sc_out.data(), vo_out.data(), di_out.data());
        };
        // one call per field: each wind pair (u, v), each scalar
        auto dirtrans_single = [&] {
            for (int i = 0; i < nb_vordiv; ++i) {
                const double* g[] = {gp_in[i], gp_in[nb_vordiv + i]};
                trans.dirtrans(0, 1, g, nullptr, &vo_out[i], &di_out[i]);
            }
            for (int i = 0; i < nb_scalar; ++i) {
                trans.dirtrans(1, 0, &gp_in[2 * nb_vordiv + i], &sc_out[i], nullptr, nullptr);
            }
        };
        auto time = [&](auto&& f, const std::string& label) {
            double best = 1.e30;
            for (int i = 0; i < niter; ++i) {
                ATLAS_TRACE(label);
                auto t0 = clock_type::now();
                f();
                best = std::min(best, seconds_since(t0));
            }
            Log::info() << label << ": " << best << " s" << std::endl;
            return best;
        };

        invtrans();  // warm-up, and the grid points
        if (first_s < 0.) {
            auto t0 = clock_type::now();
            dirtrans();
            first_s = seconds_since(t0);
            Log::info() << "first dirtrans (setup): " << first_s << " s" << std::endl;
        }
        else {
            dirtrans();  // warm-up
        }
        const double inv_s = time(invtrans, "invtrans");
        const double dir_s = time(dirtrans, "dirtrans");

        // accuracy: global, the round trip; cropped, the area through the inverse transform
        double err = 0.;
        if (area.empty()) {
            err = std::max(max_relative_difference(std::vector<std::vector<double>>(sp2.begin(), sp2.begin() + 2 * nb_vordiv),
                                                    std::vector<std::vector<double>>(sp.begin(), sp.begin() + 2 * nb_vordiv)),
                           max_relative_difference(std::vector<std::vector<double>>(sp2.begin() + 2 * nb_vordiv, sp2.end()),
                                                   std::vector<std::vector<double>>(sp.begin() + 2 * nb_vordiv, sp.end())));
        }
        else {
            std::vector<std::vector<double>> gp2(static_cast<size_t>(nb_sp), std::vector<double>(N));
            std::vector<const double*> s_in, v_in, d_in;
            std::vector<double*> g_out;
            for (int i = 0; i < nb_vordiv; ++i) {
                v_in.push_back(sp2[i].data());
                d_in.push_back(sp2[nb_vordiv + i].data());
            }
            for (int i = 0; i < nb_scalar; ++i) {
                s_in.push_back(sp2[2 * nb_vordiv + i].data());
            }
            for (auto& g : gp2) {
                g_out.push_back(g.data());
            }
            trans.invtrans(nb_scalar, s_in.data(), nb_vordiv, v_in.data(), d_in.data(), g_out.data());
            err = max_relative_difference(gp2, gp);
        }

        const double single_s = single ? (dirtrans_single(), time(dirtrans_single, "dirtrans one call per field")) : -1.;

        Log::info() << std::setprecision(6) << "RESULT grid=" << gridname << (area.empty() ? "" : "[" + area + "]")
                    << " T=" << T << " num_threads=" << atlas_omp_get_max_threads() << " legendre_precision=" << precision
                    << " matrix_multiply=" << (mm.empty() ? "auto" : mm)
                    << " regional_dirtrans=" << (regional.empty() ? "none" : regional)
                    << " fft=" << (fft.empty() ? "default" : fft) << " fft_precision=" << fft_precision
                    << " ls_iterations=" << (regional == "least_squares" ? ls_iterations : 0) << " fields=" << nb_scalar
                    << " vordiv=" << nb_vordiv << " points=" << N << " setup_s=" << setup_s << " first_s=" << first_s
                    << " invtrans_s=" << inv_s << " dirtrans_s=" << dir_s << " dirtrans_single_s=" << single_s
                    << " dir_over_inv=" << dir_s / inv_s
                    << " batched_speedup=" << (single_s > 0. ? single_s / dir_s : -1.) << " err=" << err << std::endl;
    }

    if (args.getBool("trace-report", false)) {
        Log::info() << Trace::report() << std::endl;
    }
    return success();
}

int main(int argc, char** argv) {
    Tool tool(argc, argv);
    return tool.start();
}
