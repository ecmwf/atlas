/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// Benchmark of inverse spectral transforms (spectral to grid-point), for the "local" and "mp" backends:
// - Legendre coefficients are precomputed into an in-memory cache (in the working precision), timed separately from
//   the transform setup; the reference transform is set up once too, both kept for all cases (peak memory: both
//   backends' coefficients)
// - the inverse transform is timed over a number of iterations, after one warm-up
// - a reference transform ("local" fp64 by default, the production baseline) is timed the same way, for the speedup,
//   and accuracy is reported against it, relative to the reference maximum amplitude
// - with --layout=separate, scalar fields are held in separate arrays (as MIR does): the transform is timed including
//   the client copies (interlacing spectra, splitting grid-point fields, as MIR does), or with --pointers through the
//   "mp" interface taking one pointer per field; the reference always includes the client copies
// - with --fields-list/--vordiv-list, the numbers of fields (pairs) of each case share these setups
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

#include "eckit/log/Bytes.h"

#include "atlas/grid.h"
#include "atlas/option.h"
#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/AtlasTool.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/LegendreCacheCreator.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/mp/TransMP.h"

using namespace atlas;

namespace {

using clock_type = std::chrono::steady_clock;

double seconds_since(clock_type::time_point start) {
    return std::chrono::duration<double>(clock_type::now() - start).count();
}

// Random coefficients with amplitude decaying like 1/(n+1), roughly like atmospheric fields; m = 0 is real.
// Layout: for m = 0..T, n = m..T, [real, imaginary], fields fastest
bool white_spectra = false;  // amplitude independent of n (stress), instead of decaying like 1/(n+1)

std::vector<double> random_spectra(int T, int nb_fields, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1., 1.);
    std::vector<double> sp;
    sp.reserve(size_t(T + 1) * size_t(T + 2) * size_t(nb_fields));
    for (int m = 0; m <= T; ++m) {
        for (int n = m; n <= T; ++n) {
            for (int imag = 0; imag < 2; ++imag) {
                for (int f = 0; f < nb_fields; ++f) {
                    sp.push_back((m == 0 && imag == 1) ? 0. : dist(gen) / (white_spectra ? 1. : double(n + 1)));
                }
            }
        }
    }
    return sp;
}

std::string fft_backend;   // empty: the atlas default
std::string mp_fft;        // "mp" only; empty: fft_backend
std::string fft_precision = "fp64";  // "mp" only

util::Config trans_config(const std::string& backend, const std::string& precision, const std::string& matrix_multiply,
                          const std::string& polar_cutoff = "") {
    util::Config config = option::type(backend);
    if (not fft_backend.empty()) {
        config.set("fft", fft_backend);
    }
    if (backend == "mp") {
        config.set("legendre_precision", precision);
        if (not mp_fft.empty()) {
            config.set("fft", mp_fft);
        }
        config.set("fft_precision", fft_precision);
        if (not polar_cutoff.empty()) {
            config.set("polar_cutoff", polar_cutoff);
        }
    }
    if (not matrix_multiply.empty()) {
        config.set("matrix_multiply", matrix_multiply);
    }
    return config;
}

}  // namespace

class Tool : public AtlasTool {
    int execute(const Args& args) override;
    std::string briefDescription() override { return "Benchmark of inverse spectral transforms (local, mp)"; }
    std::string usage() override { return name() + " --grid=O1280 --truncation=1279 [OPTION]... [--help]"; }

public:
    Tool(int argc, char** argv): AtlasTool(argc, argv) {
        add_option(new SimpleOption<std::string>("grid", "grid name (default O32)"));
        add_option(new SimpleOption<long>("truncation", "spectral truncation (default 31)"));
        add_option(new SimpleOption<std::string>("backend", "backend: local or mp (default mp)"));
        add_option(new SimpleOption<std::string>("legendre_precision", "mp: fp64 or fp32 (default fp64)"));
        add_option(new SimpleOption<std::string>("reference",
                                                 "reference backend for timing and accuracy: local, mp "
                                                 "or none (default local; the reference is always fp64)"));
        add_option(new SimpleOption<std::string>("matrix_multiply",
                                                 "mp Legendre products: auto (default), kernel, blas, or an eckit "
                                                 "dense backend (fp64)"));
        add_option(new SimpleOption<long>("fields", "number of scalar fields (default 1, or 0 with --vordiv)"));
        add_option(new SimpleOption<long>("vordiv",
                                          "number of vorticity/divergence pairs, transformed to winds "
                                          "u/v (default 0)"));
        add_option(new SimpleOption<std::string>("fields-list",
                                                 "numbers of scalar fields, comma-separated, one result each, sharing "
                                                 "the setup (instead of --fields)"));
        add_option(new SimpleOption<std::string>("vordiv-list",
                                                 "numbers of vorticity/divergence pairs, comma-separated, as "
                                                 "--fields-list (after it)"));
        add_option(new SimpleOption<long>("num-threads", "threads of OpenMP (default: OMP_NUM_THREADS)"));
        add_option(new SimpleOption<long>("niter", "number of timed iterations (default 5)"));
        add_option(new SimpleOption<std::string>("polar_cutoff",
                                                 "mp polar latitudes cut: auto (default), off, or the threshold"));
        add_option(new SimpleOption<bool>("white", "random spectra of amplitude independent of n (default: 1/(n+1))"));
        add_option(new SimpleOption<std::string>("fft", "FFT backend, FFTW or pocketfft, also for the reference "
                                                        "(default: atlas default)"));
        add_option(new SimpleOption<std::string>("fft_precision", "precision of mp's FFTs: fp64 or fp32 (default fp64)"));
        add_option(new SimpleOption<std::string>("mp_fft", "FFT backend of mp only, e.g. fftw-measure (default: --fft)"));
        add_option(new SimpleOption<std::string>("area",
                                                 "regional transform to the grid cropped to North/West/South/East "
                                                 "(default: global)"));
        add_option(new SimpleOption<std::string>("layout", "scalar fields interleaved (default) or separate"));
        add_option(new SimpleOption<bool>("pointers",
                                          "separate fields: one pointer per field (mp only, default "
                                          "false: client interlaces/splits, as MIR)"));
        add_option(new SimpleOption<bool>("trace-report", "print the timings report (default false)"));
    }
};

int Tool::execute(const Args& args) {
    const std::string gridname  = args.getString("grid", "O32");
    const int T                 = int(args.getLong("truncation", 31));
    const std::string backend   = args.getString("backend", "mp");
    const std::string precision = args.getString("legendre_precision", "fp64");
    const std::string reference = args.getString("reference", "local");
    const std::string mm        = args.getString("matrix_multiply", "");
    const int niter             = int(args.getLong("niter", 5));

    if (long num_threads = 0; args.get("num-threads", num_threads) && num_threads > 0) {
        atlas_omp_set_num_threads(int(num_threads));
    }
    const bool separate         = args.getString("layout", "interleaved") == "separate";
    const bool pointers         = args.getBool("pointers", false);
    ATLAS_ASSERT(not pointers || (separate && backend == "mp"), "--pointers requires --layout=separate and mp");

    // (scalar fields, vorticity/divergence pairs) of each result
    std::vector<std::pair<int, int>> cases;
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
        const int nb_vordiv = int(args.getLong("vordiv", 0));
        cases.emplace_back(int(args.getLong("fields", nb_vordiv > 0 ? 0 : 1)), nb_vordiv);
    }

    Grid global(gridname);
    Domain domain          = global.domain();
    const std::string area = args.getString("area", "");
    if (not area.empty()) {
        double n = 0, w = 0, s = 0, e = 0;
        ATLAS_ASSERT(std::sscanf(area.c_str(), "%lf/%lf/%lf/%lf", &n, &w, &s, &e) == 4, "--area=N/W/S/E");
        domain = RectangularDomain({w, e}, {s, n});
    }
    Grid grid(global, domain);  // the output grid (points of the global grid in the domain)
    const auto cutoff     = args.getString("polar_cutoff", "");
    white_spectra       = args.getBool("white", false);
    fft_backend         = args.getString("fft", "");
    mp_fft              = args.getString("mp_fft", "");
    fft_precision       = args.getString("fft_precision", "fp64");
    const auto config   = trans_config(backend, precision, mm, cutoff);

    auto start = clock_type::now();
    trans::Cache cache;
    // a Legendre cache (of tables) for "local", and for "mp" if it is to use tables (its default: on the fly)
    const char* legendre = std::getenv("ATLAS_TRANS_MP_LEGENDRE");
    if (backend != "mp" || (legendre != nullptr && std::string(legendre) == "table")) {
        ATLAS_TRACE_SCOPE("Legendre cache") {
            cache = trans::LegendreCacheCreator(global, T, config).create();
        }
    }
    const double cache_s = seconds_since(start);
    Log::info() << "Legendre cache: " << cache_s << " s, "
                << eckit::Bytes(double(cache ? cache.legendre().size() : 0)) << std::endl;

    start = clock_type::now();
    trans::Trans trans;
    ATLAS_TRACE_SCOPE("setup") {
        trans = trans::Trans(cache, global, domain, T, config);
    }
    const double setup_s = seconds_since(start);
    Log::info() << "setup: " << setup_s << " s" << std::endl;

    // the reference is set up once for all cases, and kept alongside (memory: both backends' coefficients)
    trans::Trans ref_trans;
    if (reference != "none") {
        ref_trans = trans::Trans(global, domain, T, trans_config(reference, "fp64", "") |
                                                         util::Config("fft_precision", "fp64"));
    }

    for (const auto& c : cases) {
        const int nb_scalar = c.first;
        const int nb_vordiv = c.second;
        // the trace report breaks each case down separately (the same sections, nested in their case)
        ATLAS_TRACE("case fields=" + std::to_string(nb_scalar) + " vordiv=" + std::to_string(nb_vordiv));
        ATLAS_ASSERT(not separate || nb_vordiv == 0, "--layout=separate is for scalar fields only");
        ATLAS_ASSERT(nb_scalar >= 0 && nb_vordiv >= 0 && nb_scalar + nb_vordiv > 0);
        const auto sp  = random_spectra(T, nb_scalar, 1);
        const auto vor = random_spectra(T, nb_vordiv, 2);
        const auto div = random_spectra(T, nb_vordiv, 3);

        // grid-point fields: u, v (for each vorticity/divergence pair), then scalars
        std::vector<double> gp(size_t(grid.size()) * size_t(2 * nb_vordiv + nb_scalar));
        // separate fields (as MIR holds them): spectra and grid-point values one array per field
        const size_t nb_sp = sp.size() / std::max(nb_scalar, 1);
        std::vector<std::vector<double>> sp_sep(separate ? nb_scalar : 0, std::vector<double>(nb_sp));
        std::vector<std::vector<double>> gp_sep(separate ? nb_scalar : 0, std::vector<double>(grid.size()));
        std::vector<const double*> sp_ptr;
        std::vector<double*> gp_ptr;
        for (int f = 0; f < int(sp_sep.size()); ++f) {
            for (size_t i = 0; i < nb_sp; ++i) {
                sp_sep[f][i] = sp[f + size_t(nb_scalar) * i];
            }
            sp_ptr.push_back(sp_sep[f].data());
            gp_ptr.push_back(gp_sep[f].data());
        }
        std::vector<double> sp_work(separate ? sp.size() : 0);  // client copies, as MIR

        auto invtrans = [&](const trans::Trans& t, std::vector<double>& out, bool use_pointers) {
            if (separate) {
                if (use_pointers) {
                    dynamic_cast<const trans::mp::TransMP&>(*t.get()).invtrans(nb_scalar, sp_ptr.data(),
                                                                                gp_ptr.data());
                }
                else {
                    for (int f = 0; f < nb_scalar; ++f) {
                        for (size_t i = 0; i < nb_sp; ++i) {
                            sp_work[f + size_t(nb_scalar) * i] = sp_sep[f][i];
                        }
                    }
                    t.invtrans(nb_scalar, sp_work.data(), out.data());
                    for (int f = 0; f < nb_scalar; ++f) {
                        std::copy(out.begin() + f * gp_sep[f].size(), out.begin() + (f + 1) * gp_sep[f].size(),
                                  gp_sep[f].begin());
                    }
                }
            }
            else if (nb_vordiv > 0) {
                t.invtrans(nb_scalar, sp.data(), nb_vordiv, vor.data(), div.data(), out.data());
            }
            else {
                t.invtrans(nb_scalar, sp.data(), out.data());
            }
        };

        // minimum and median over the timed iterations, after one warm-up
        auto time_invtrans = [&](const trans::Trans& t, std::vector<double>& out, const std::string& label,
                                 bool use_pointers) {
            ATLAS_TRACE_SCOPE("warm-up " + label) {
                invtrans(t, out, use_pointers);
            }
            std::vector<double> times;
            for (int i = 0; i < niter; ++i) {
                ATLAS_TRACE("invtrans " + label);
                auto start = clock_type::now();
                invtrans(t, out, use_pointers);
                times.push_back(seconds_since(start));
                Log::info() << "invtrans " << label << "[" << i << "]: " << times.back() << " s" << std::endl;
            }
            std::sort(times.begin(), times.end());
            return std::make_pair(times.front(), times[times.size() / 2]);
        };

        const auto times             = time_invtrans(trans, gp, backend, pointers);
        const double t_min           = times.first;
        const double t_median        = times.second;
        for (int f = 0; f < int(gp_sep.size()); ++f) {  // separate fields, gathered for the comparison
            std::copy(gp_sep[f].begin(), gp_sep[f].end(), gp.begin() + f * gp_sep[f].size());
        }

        double ref_min = -1.;
        double err_max = -1.;
        double err_rms = -1.;
        if (reference != "none") {
            std::vector<double> ref(gp.size());
            ref_min = time_invtrans(ref_trans, ref, "reference", false).first;

            double dmax = 0., rmax = 0., d2 = 0., r2 = 0.;
            for (size_t i = 0; i < gp.size(); ++i) {
                const double d = gp[i] - ref[i];
                dmax           = std::max(dmax, std::abs(d));
                rmax           = std::max(rmax, std::abs(ref[i]));
                d2 += d * d;
                r2 += ref[i] * ref[i];
            }
            err_max = dmax / rmax;
            err_rms = std::sqrt(d2 / r2);
            Log::info() << "error against " << reference << " (fp64): max " << err_max << ", rms " << err_rms
                        << " (relative to reference max/rms)" << std::endl;
        }

        Log::info() << std::setprecision(6) << "RESULT grid=" << gridname << (area.empty() ? "" : "[" + area + "]")
                    << " T=" << T << " num_threads=" << atlas_omp_get_max_threads() << " backend=" << backend
                    << " legendre_precision=" << (backend == "mp" ? precision : "fp64")
                    << " matrix_multiply=" << (mm.empty() ? "default" : mm)
                    << " polar_cutoff=" << (cutoff.empty() ? "auto" : cutoff)
                    << " mp_fft=" << (mp_fft.empty() ? "default" : mp_fft) << " fft_precision=" << fft_precision
                    << " fields=" << nb_scalar << " vordiv=" << nb_vordiv
                    << " layout=" << (separate ? (pointers ? "pointers" : "separate") : "interleaved")
                    << " points=" << grid.size() << " cache_s=" << cache_s << " setup_s=" << setup_s
                    << " invtrans_min_s=" << t_min << " invtrans_median_s=" << t_median << " reference=" << reference
                    << " reference_min_s=" << ref_min << " speedup=" << (ref_min > 0 ? ref_min / t_min : -1.)
                    << " err_max=" << err_max << " err_rms=" << err_rms << std::endl;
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
