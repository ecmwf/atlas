/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// Benchmark of inverse spectral transforms as MIR's post-processing runs them: one process per request, of many
// fields, each transformed by a transform of its own, set up from the Legendre cache the process holds in memory
// (see mir/action/transform/ShToGridded.cc):
// - the cache file is created if it does not exist (the cost of the first process ever: Legendre tables if
//   "legendre" is "table", FFTW wisdom if "fft" is "fftw-measure"), then loaded (every process)
// - for each of --fields scalars, then each of --vordiv vorticity/divergence pairs (to u/v): a transform is set up
//   from the cache, and transforms once; both are timed
// A single "RESULT key=value ..." line is printed, for scripting.

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "eckit/filesystem/PathName.h"

#include "atlas/grid.h"
#include "atlas/linalg/fft/FFTWMeasure.h"
#include "atlas/option.h"
#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/AtlasTool.h"
#include "atlas/runtime/Log.h"
#include "atlas/trans/LegendreCacheCreator.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/mp/TransMPCache.h"

using namespace atlas;

namespace {

using clock_type = std::chrono::steady_clock;

double seconds_since(clock_type::time_point start) {
    return std::chrono::duration<double>(clock_type::now() - start).count();
}

// Random coefficients with amplitude decaying like 1/(n+1), roughly like atmospheric fields; m = 0 is real
std::vector<double> random_spectra(int T, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1., 1.);
    std::vector<double> sp;
    sp.reserve(size_t(T + 1) * size_t(T + 2));
    for (int m = 0; m <= T; ++m) {
        for (int n = m; n <= T; ++n) {
            for (int imag = 0; imag < 2; ++imag) {
                sp.push_back((m == 0 && imag == 1) || n == 0 ? 0. : dist(gen) / double(n + 1));
            }
        }
    }
    return sp;
}

struct Times {
    std::vector<double> values;

    double total() const { return std::accumulate(values.begin(), values.end(), 0.); }
    double mean() const { return values.empty() ? 0. : total() / double(values.size()); }
    double min() const { return values.empty() ? 0. : *std::min_element(values.begin(), values.end()); }
};

}  // namespace

class Tool : public AtlasTool {
    int execute(const Args& args) override;
    std::string briefDescription() override {
        return "Benchmark of inverse spectral transforms (mp), a transform set up from the cache per field (as MIR)";
    }
    std::string usage() override { return name() + " --grid=O1280 --truncation=1279 --cache=<file> [OPTION]..."; }

public:
    Tool(int argc, char** argv): AtlasTool(argc, argv) {
        add_option(new SimpleOption<std::string>("grid", "grid name (default O32)"));
        add_option(new SimpleOption<long>("truncation", "spectral truncation (default 31)"));
        add_option(new SimpleOption<std::string>("backend", "backend: mp (default) or local"));
        add_option(new SimpleOption<std::string>("legendre_precision", "mp: fp64 or fp32 (default fp64)"));
        add_option(new SimpleOption<std::string>("fft", "mp FFT backend, e.g. fftw-estimate or fftw-measure (default: mp's)"));
        add_option(new SimpleOption<std::string>("fft_precision", "precision of mp's FFTs: fp64 or fp32 (default fp64)"));
        add_option(new SimpleOption<std::string>("legendre", "mp polynomials: on-the-fly or table (default: mp's)"));
        add_option(new SimpleOption<std::string>("cache", "the Legendre cache file, created if it does not exist "
                                                          "(default: <uid>.legendre)"));
        add_option(new SimpleOption<long>("num-threads", "threads of OpenMP (default: OMP_NUM_THREADS)"));
        add_option(new SimpleOption<long>("fields", "number of scalar fields (default 70)"));
        add_option(new SimpleOption<long>("vordiv", "number of vorticity/divergence pairs, to u/v (default 15)"));
        add_option(new SimpleOption<std::string>("area", "the grid cropped to North/West/South/East (default: global)"));
    }
};

int Tool::execute(const Args& args) {
    const std::string gridname  = args.getString("grid", "O32");
    const int T                 = int(args.getLong("truncation", 31));
    const std::string backend   = args.getString("backend", "mp");
    const std::string precision = args.getString("legendre_precision", "fp64");
    const std::string fft       = args.getString("fft", "");
    const std::string fft_precision = args.getString("fft_precision", "fp64");
    const std::string legendre  = args.getString("legendre", "");
    const int nb_scalar         = int(args.getLong("fields", 70));

    if (long num_threads = 0; args.get("num-threads", num_threads) && num_threads > 0) {
        atlas_omp_set_num_threads(int(num_threads));
    }
    const int nb_vordiv         = int(args.getLong("vordiv", 15));

    util::Config config = option::type(backend);
    if (backend == "mp") {
        config.set("legendre_precision", precision);
        if (not fft.empty()) {
            config.set("fft", fft);
        }
        config.set("fft_precision", fft_precision);
        if (not legendre.empty()) {
            config.set("legendre", legendre);
        }
    }

    Grid global(gridname);
    Domain domain          = global.domain();
    const std::string area = args.getString("area", "");
    if (not area.empty()) {
        double n = 0, w = 0, s = 0, e = 0;
        ATLAS_ASSERT(std::sscanf(area.c_str(), "%lf/%lf/%lf/%lf", &n, &w, &s, &e) == 4, "--area=N/W/S/E");
        domain = RectangularDomain({w, e}, {s, n});
    }

    const auto process = clock_type::now();

    // the first process creates the cache; every process loads it (no cache if there is nothing to cache)
    const trans::LegendreCacheCreator creator(global, T, config);
    const eckit::PathName path(args.getString("cache", creator.uid() + ".legendre"));
    const bool cacheable = creator.cacheable();
    double create_s      = 0.;
    if (cacheable && not path.exists()) {
        const auto start = clock_type::now();
        creator.create(path);
        create_s = seconds_since(start);
        Log::info() << "cache created: " << create_s << " s" << std::endl;
    }

    auto start = clock_type::now();
    const trans::Cache cache = cacheable ? trans::Cache(trans::LegendreCache(path)) : trans::Cache();
    const double load_s      = seconds_since(start);
    const trans::mp::CacheContents contents(cache.legendre());
    Log::info() << "cache loaded: " << load_s << " s, " << cache.legendre().size() << " bytes (tables "
                << contents.tables_bytes << ", FFTW wisdom " << contents.wisdom_bytes << ")" << std::endl;

    // each field: a transform of its own, from the cache
    const auto sp  = random_spectra(T, 1);
    const auto vor = random_spectra(T, 2);
    const auto div = random_spectra(T, 3);
    std::vector<double> gp;
    Times setup, scalars, winds;
    double checksum = 0.;
    for (int f = 0; f < nb_scalar + nb_vordiv; ++f) {
        start = clock_type::now();
        const trans::Trans trans(cache, global, domain, T, config);
        setup.values.push_back(seconds_since(start));

        const bool wind = f >= nb_scalar;
        gp.resize(size_t(trans.grid().size()) * (wind ? 2 : 1));
        start = clock_type::now();
        if (wind) {
            trans.invtrans(1, vor.data(), div.data(), gp.data());
            winds.values.push_back(seconds_since(start));
        }
        else {
            trans.invtrans(1, sp.data(), gp.data());
            scalars.values.push_back(seconds_since(start));
        }
        checksum += gp[gp.size() / 2];
    }
    const double first_setup_s = setup.values.empty() ? 0. : setup.values.front();
    if (not setup.values.empty()) {
        setup.values.erase(setup.values.begin());
    }

    const auto planned = linalg::FFTWMeasure::planned();
    Log::info() << std::setprecision(6) << "RESULT grid=" << gridname << (area.empty() ? "" : "[" + area + "]")
                << " T=" << T << " num_threads=" << atlas_omp_get_max_threads() << " backend=" << backend
                << " legendre_precision=" << (backend == "mp" ? precision : "fp64")
                << " fft=" << (fft.empty() ? "default" : fft) << " fft_precision=" << fft_precision
                << " legendre=" << (legendre.empty() ? "default" : legendre) << " fields=" << nb_scalar
                << " vordiv=" << nb_vordiv << " cache_create_s=" << create_s << " cache_load_s=" << load_s
                << " cache_bytes=" << cache.legendre().size() << " tables_bytes=" << contents.tables_bytes
                << " wisdom_bytes=" << contents.wisdom_bytes << " setup_first_s=" << first_setup_s
                << " setup_mean_s=" << setup.mean() << " setup_min_s=" << setup.min()
                << " scalar_mean_s=" << scalars.mean() << " scalar_min_s=" << scalars.min()
                << " vordiv_mean_s=" << winds.mean() << " vordiv_min_s=" << winds.min()
                << " fields_total_s=" << first_setup_s + setup.total() + scalars.total() + winds.total()
                << " process_s=" << seconds_since(process) << " plans_measured=" << planned.measured
                << " plans_from_wisdom=" << planned.from_wisdom << " checksum=" << checksum << std::endl;

    return success();
}

int main(int argc, char** argv) {
    Tool tool(argc, argv);
    return tool.start();
}
