/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMPLegendre.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <list>
#include <mutex>
#include <tuple>
#include <utility>

#include "eckit/filesystem/PathName.h"
#include "eckit/log/Bytes.h"

#include "atlas/library/defines.h"
#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"

namespace atlas::trans::mp {

using namespace detail;

namespace {

// The tables of a cache, one after the other
struct ReadCache {
    explicit ReadCache(const void* cache): begin(static_cast<const char*>(cache)) {}

    template <typename T>
    const T* read(size_t size) {
        const T* v = reinterpret_cast<const T*>(begin + pos);
        ATLAS_ASSERT_MSG(reinterpret_cast<std::uintptr_t>(v) % alignof(T) == 0, "TransMP: Legendre cache not aligned");
        pos += size * sizeof(T);
        return v;
    }

    const char* begin;
    size_t pos{0};
};

// What the last few transforms set up, kept by the process for those that follow: a client setting up a transform
// for each field (as MIR) sets up the same again and again, which for a field's transform is a third of its time.
// The few last are kept, so that the memory held is bounded
template <typename Key, typename Value>
class Recent {
public:
    // The value of a key, made if it is not kept (one at a time: others wait for it instead of making their own)
    template <typename Make>
    Value get(const Key& key, Make make) {
        std::lock_guard lock(mutex_);

        for (auto it = kept_.begin(); it != kept_.end(); ++it) {
            if (it->first == key) {
                kept_.splice(kept_.begin(), kept_, it);
                return it->second;
            }
        }

        kept_.emplace_front(key, make());
        if (kept_.size() > capacity) {
            kept_.pop_back();
        }
        return kept_.front().second;
    }

private:
    static constexpr size_t capacity = 4;

    std::list<std::pair<Key, Value>> kept_;
    std::mutex mutex_;
};

// The recurrence of the polynomials on the fly: of a truncation, latitudes and blocking (never changed once made,
// so shared by transforms and threads)
std::shared_ptr<const LegendreOnTheFly> shared_recurrence(const int truncation, const std::vector<double>& latitudes,
                                                          const LegendreOnTheFly::Options& options) {
    using Key = std::tuple<int, std::vector<double>, int, int, InstructionSet>;
    static auto* recent = new Recent<Key, std::shared_ptr<const LegendreOnTheFly>>;  // (never destroyed)

    return recent->get(Key(truncation, latitudes, options.rows, options.nv, options.instruction_set), [&] {
        ATLAS_TRACE("Legendre on-the-fly precomputations");
        return std::make_shared<const LegendreOnTheFly>(truncation, int(latitudes.size()), latitudes.data(), options);
    });
}

// a tuning number from the environment (ATLAS_TRANS_MP_OTF_<NAME>, see TransMP)
int tuning(const char* env, const int value) {
    const char* e = std::getenv(env);
    return e != nullptr && *e != '\0' ? std::atoi(e) : value;
}


}  // namespace

// --------------------------------------------------------------------------------------------------------------------

TransMP::Legendre::Options TransMP::Legendre::options(const eckit::Configuration& config,
                                                      const bool cache_tables) {
    Options options;

    // "auto" (default), "builtin-kernel" or "blas"
    const auto given = config.getString("matrix_multiply", "auto");
    const auto mm    = given.empty() ? "auto" : given;
    if (mm != "auto" && mm != "builtin-kernel" && mm != "blas") {
        ATLAS_THROW_EXCEPTION("TransMP: matrix_multiply \"" << mm << "\" not supported: auto, builtin-kernel or blas");
    }
    if (mm == "blas" && not ATLAS_HAVE_BLAS) {
        ATLAS_THROW_EXCEPTION("TransMP: matrix_multiply \"blas\" requires atlas with BLAS");
    }
    options.matrix_multiply = mm == "auto"             ? MatrixMultiply::automatic
                              : mm == "builtin-kernel" ? MatrixMultiply::builtin_kernel
                                                       : MatrixMultiply::blas;

    options.write        = config.getString("write_legendre", "");
    options.export_cache = config.getBool("export_legendre", false);

    // on the fly, unless given a cache with tables
    const auto legendre = option(config, "legendre", "ATLAS_TRANS_MP_LEGENDRE", cache_tables ? "table" : "on-the-fly");
    if (legendre != "table" && legendre != "on-the-fly") {
        ATLAS_THROW_EXCEPTION("TransMP: legendre \"" << legendre << "\" not supported: table or on-the-fly");
    }
    options.on_the_fly = legendre == "on-the-fly";

    // Tuning of the products on the fly, from the environment (defaults measured on AMD Rome at T1279):
    // - fused with the generation of the polynomials, in registers: rows in blocks of _OTF_BLOCK (4) by 4 x _OTF_NV
    //   latitudes (4 with AVX2, otherwise 4 for one row and 2 for more);
    // - from _OTF_BLAS rows (18: more than 8 fields), tiles of _OTF_TILE latitudes (32) multiplied by BLAS GEMM.
    //   Up to 8 fields the fused products are as fast as dgemm or faster on one thread, and faster on several (BLAS
    //   called from many threads scales less, OpenBLAS much less). sgemm is faster from 4 to 8 fields on one thread
    //   (1.1x to 1.4x), which "matrix_multiply" "blas" gives; fewer fields are faster fused in either precision
    options.otf_blas_rows       = tuning("ATLAS_TRANS_MP_OTF_BLAS", options.otf_blas_rows);
    options.otf_tile            = std::max(1, tuning("ATLAS_TRANS_MP_OTF_TILE", options.otf_tile));
    options.otf.rows            = tuning("ATLAS_TRANS_MP_OTF_BLOCK", options.otf.rows);
    options.otf.nv              = tuning("ATLAS_TRANS_MP_OTF_NV", options.otf.nv);

    // (the CPU's best, unless the environment asks for another: tests of every instruction set)
    const char* simd            = std::getenv("ATLAS_TRANS_MP_SIMD");
    options.otf.instruction_set = mp::instruction_set(simd != nullptr && *simd != '\0' ? simd : "auto");

    // "auto" (default), "off", or the threshold (also as a string)
    auto invalid = [](const std::string& value) {
        ATLAS_THROW_EXCEPTION("TransMP: polar_cutoff \"" << value << "\" is not auto, off or a number >= 0");
    };
    if (not config.has("polar_cutoff")) {
        options.polar_cutoff = -1.;
    }
    else if (config.isString("polar_cutoff")) {
        const auto value = config.getString("polar_cutoff");
        if (value == "auto" || value == "off") {
            options.polar_cutoff = value == "auto" ? -1. : 0.;
        }
        else {
            char* end            = nullptr;
            options.polar_cutoff = std::strtod(value.c_str(), &end);
            if (value.empty() || *end != '\0' || not(options.polar_cutoff >= 0.)) {
                invalid(value);
            }
        }
    }
    else {
        options.polar_cutoff = config.getDouble("polar_cutoff");
        if (not(options.polar_cutoff >= 0.)) {
            invalid(std::to_string(options.polar_cutoff));
        }
    }

    return options;
}

// --------------------------------------------------------------------------------------------------------------------

// The polynomials' source in the working precision, then the latitudes where they are negligible. The cache asked for
// is written or exported here, with or without tables
TransMP::Legendre::Legendre(const Geometry& geometry, const int truncation, const Precision precision,
                            const CacheContents& cache, const Options& options):
    geometry_(geometry),
    truncation_(truncation),
    precision_(precision),
    nlat0_(geometry.nlat0),
    on_the_fly_(options.on_the_fly) {
    if (precision_ == Precision::fp32) {
        setup(fp32_, cache, options);
    }
    else {
        setup(fp64_, cache, options);
    }
    cut_negligible_latitudes(options.polar_cutoff);
}

template <typename Value>
void TransMP::Legendre::setup(Polynomials<Value>& polynomials, const CacheContents& cache, const Options& options) {
    if (not options.on_the_fly) {
        setup_tables(polynomials, cache, options);
        return;
    }


    ATLAS_ASSERT(geometry_.latitudes.size() == eckit::into_unsigned(geometry_.nlatsLeg));
    const auto recurrence = shared_recurrence(truncation_ + 1, geometry_.latitudes, options.otf);
    Log::debug() << "TransMP: Legendre on-the-fly, fused (blocks of " << options.otf.rows << " rows), BLAS from "
                 << options.otf_blas_rows << " rows (tiles of " << options.otf_tile << " latitudes), coefficients "
                 << eckit::Bytes(double(recurrence->footprint())) << std::endl;
    polynomials.source =
        legendre_on_the_fly<Value>(recurrence, options.matrix_multiply, options.otf_blas_rows, options.otf_tile);
    cache_wisdom_only(cache, options);
}

// Without tables a cache is the wisdom, if any: with nothing to cache, none is made (no file, nothing exported: see
// LegendreCacheCreatorMP::cacheable). A transform given a cache makes none either: as with tables, which are cached
// where they are computed
void TransMP::Legendre::cache_wisdom_only(const CacheContents& cache, const Options& options) {
    if (options.wisdom.empty() || cache.given) {
        return;
    }

    if (options.export_cache) {
        exported_ = LegendreCache(cache_size(CacheTables(), options.wisdom));
        write_cache_end(const_cast<void*>(exported_.legendre().data()), CacheTables(), options.wisdom);
    }

    if (not options.write.empty()) {
        CacheFile file(options.write);
        file.end(CacheTables(), options.wisdom);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Tables: those of a cache in the working precision, or computed (same layout in both) into a cache to export or to
// keep here, and written to a file if asked
template <typename Value>
void TransMP::Legendre::setup_tables(Polynomials<Value>& polynomials, const CacheContents& cache,
                                     const Options& options) {
    const LegendreTablesLayout layout(truncation_ + 1, geometry_.nlatsLeg);
    const CacheTables tables_of{sizeof(Value) * (layout.size_sym + layout.size_asym), layout.truncation, layout.nlats,
                                int(sizeof(Value))};
    const Value* sym   = nullptr;
    const Value* asym  = nullptr;

    if (cache.tables != nullptr) {
        const CacheTables& given = cache.tables_of;
        if (given.bytes != tables_of.bytes || given.truncation != tables_of.truncation ||
            given.nlats != tables_of.nlats || given.value_bytes != tables_of.value_bytes) {
            ATLAS_THROW_EXCEPTION("TransMP: the tables of the Legendre cache given (truncation "
                                  << given.truncation - 1 << ", " << given.nlats << " latitudes, fp"
                                  << 8 * given.value_bytes << ") are not those of the transform (truncation "
                                  << truncation_ << ", " << tables_of.nlats << " latitudes, fp"
                                  << 8 * tables_of.value_bytes << ")");
        }
        ReadCache legendre(cache.tables);
        sym  = legendre.read<Value>(layout.size_sym);
        asym = legendre.read<Value>(layout.size_asym);
    }
    else {
        Value* computed_sym  = nullptr;
        Value* computed_asym = nullptr;
        if (options.export_cache) {
            // (the tables computed in the cache to export, which holds them)
            const size_t size = cache_size(tables_of, options.wisdom);
            Log::debug() << "TransMP: allocating LegendreCache: " << eckit::Bytes(size) << std::endl;
            exported_ = LegendreCache(size);
            write_cache_end(const_cast<void*>(exported_.legendre().data()), tables_of, options.wisdom);

            ReadCache legendre(exported_.legendre().data());
            computed_sym  = const_cast<Value*>(legendre.read<Value>(layout.size_sym));
            computed_asym = const_cast<Value*>(legendre.read<Value>(layout.size_asym));
        }
        else {
            polynomials.sym_held  = allocate_aligned<Value>(layout.size_sym, "Legendre coeffs symmetric");
            polynomials.asym_held = allocate_aligned<Value>(layout.size_asym, "Legendre coeffs asymmetric");
            computed_sym          = polynomials.sym_held.get();
            computed_asym         = polynomials.asym_held.get();
        }

        ATLAS_TRACE_SCOPE("Legendre precomputations (structured)") {
            const LegendreOnTheFly recurrence(truncation_ + 1, geometry_.nlatsLeg, geometry_.latitudes.data(),
                                              options.otf);
            compute_legendre_tables(layout, recurrence, computed_sym, computed_asym);
        }

        if (not options.write.empty()) {
            ATLAS_TRACE("Write LegendreCache to file");
            Log::debug() << "Writing Legendre cache file ..." << std::endl;
            Log::debug() << "    path: " << options.write << std::endl;
            CacheFile file(options.write);
            file.tables(computed_sym, layout.size_sym * sizeof(Value));
            file.tables(computed_asym, layout.size_asym * sizeof(Value));
            file.end(tables_of, options.wisdom);
            Log::debug() << "    size: " << eckit::Bytes(file.size()) << std::endl;
        }

        sym  = computed_sym;
        asym = computed_asym;
    }

    polynomials.source = legendre_tables(layout, sym, asym, options.matrix_multiply, options.otf.instruction_set);
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::Legendre::polynomials(const int m, const idx_t lat, double sym[], double asym[]) const {
    if (precision_ == Precision::fp32) {
        fp32_.source->polynomials(m, int(lat), sym, asym);
    }
    else {
        fp64_.source->polynomials(m, int(lat), sym, asym);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Latitudes where the Legendre polynomials of wavenumber m are all negligible are skipped (raising nlat0_, the first
// latitude used, from the pole). Polynomials of high m vanish towards the poles, so at high truncation a large part of
// the matrices is negligible (on regular grids especially: on reduced grids nlat0_ already skips most of it).
// Negligible means, by default, below both:
// - the noise floor of the polynomials themselves: where their true values vanish, the (fp64) recurrence leaves
//   rounding noise, measured ~T u64 (5e-14 at T639, 1e-13 at T1279), so 10 (T + 1) u64 is above it and skipping
//   there removes noise rather than signal
// - u / K, with u the unit roundoff of the working precision and K the number of total wavenumbers of m: the skipped
//   contributions then sum to at most u * max_n |c_mn|, for any data (the bound that matters in fp32)
// A given cutoff (> 0) replaces this with an absolute threshold, 0 disables skipping. Only whole latitudes from the
// pole side are skipped (up to the first non-negligible one): found by bisection if the latitudes are ordered from a
// pole towards the equator (the polynomials of m grow away from the pole, up to the first non-negligible latitude),
// otherwise in turn from the first (regional grids not nested in a global one, whose rows cross the equator or head
// for the south pole)
void TransMP::Legendre::cut_negligible_latitudes(const double cutoff) {
    if (cutoff == 0.) {
        return;
    }

    // (the same for every transform of these polynomials and rows: found once)
    using Key = std::tuple<bool, Precision, double, int, std::vector<double>, std::vector<idx_t>, idx_t>;
    static auto* recent = new Recent<Key, std::vector<idx_t>>;  // (never destroyed)

    nlat0_ = recent->get(Key(on_the_fly_, precision_, cutoff, truncation_, geometry_.latitudes, nlat0_,
                             geometry_.nlatsLegReduced),
                         [&] { return first_latitudes(cutoff); });
}

std::vector<idx_t> TransMP::Legendre::first_latitudes(const double cutoff) const {
    ATLAS_TRACE("Legendre negligible latitudes");
    std::vector<idx_t> nlat0 = nlat0_;

    const double u = precision_ == Precision::fp32 ? std::numeric_limits<float>::epsilon() / 2.
                                                   : std::numeric_limits<double>::epsilon() / 2.;
    const double noise   = 10. * (truncation_ + 1) * std::numeric_limits<double>::epsilon() / 2.;
    const bool from_pole = std::is_sorted(geometry_.latitudes.begin(), geometry_.latitudes.end(),
                                          [](double a, double b) { return std::abs(a) > std::abs(b); });
    std::vector<double> sym(num_n(truncation_ + 1, 0, true));
    std::vector<double> asym(num_n(truncation_ + 1, 0, false));
    size_t total   = 0;
    size_t skipped = 0;
    for (int jm = 0; jm <= truncation_; jm++) {
        const size_t nsym      = num_n(truncation_ + 1, jm, true);
        const size_t nasym     = num_n(truncation_ + 1, jm, false);
        const double threshold = cutoff > 0. ? cutoff : std::max(noise, u / double(nsym + nasym));
        auto negligible        = [&](idx_t jlat) {
            polynomials(jm, jlat, sym.data(), asym.data());
            auto below = [threshold](const double* p, size_t n) {
                return std::all_of(p, p + n, [threshold](double x) { return std::abs(x) < threshold; });
            };
            return below(sym.data(), nsym) && below(asym.data(), nasym);
        };

        const idx_t first = nlat0[jm];
        idx_t lo          = first;
        idx_t hi          = geometry_.nlatsLegReduced;
        if (from_pole) {
            while (lo < hi) {
                const idx_t mid = lo + (hi - lo) / 2;
                if (negligible(mid)) {
                    lo = mid + 1;
                }
                else {
                    hi = mid;
                }
            }
        }
        else {
            while (lo < hi && negligible(lo)) {
                ++lo;
            }
        }
        nlat0[jm] = lo;

        total += eckit::into_unsigned(std::max<idx_t>(geometry_.nlatsLegReduced - first, 0)) * (nsym + nasym);
        skipped += eckit::into_unsigned(lo - first) * (nsym + nasym);
    }
    Log::debug() << "TransMP: Legendre polynomials below " << (cutoff > 0. ? std::to_string(cutoff) : "default")
                 << " threshold skipped: " << (total ? 100. * double(skipped) / double(total) : 0.) << "%" << std::endl;

    return nlat0;
}

// --------------------------------------------------------------------------------------------------------------------

// Inverse Legendre transform, per zonal wavenumber m: the Fourier coefficients at the latitudes of one hemisphere are
// the product of the spectral coefficients with the Legendre polynomials. These are split in their parts symmetric
// and antisymmetric about the equator (even and odd n - m), so that both hemispheres follow from one product each:
// north = sym + asym, south = sym - asym.
//
// Spectral data is converted to the working precision (Value) while being split; each m is split, multiplied and
// merged in turn (keeping its products in cache).

template <typename Value, typename SpValue>
void TransMP::Legendre::inverse(const int nlats, const std::vector<SpectralField<SpValue>>& spectra,
                                Value scl_fourier[]) const {
    const int nb_fields = int(spectra.size());

    const size_t nrows_max = 2 * spectra.size();
    ATLAS_TRACE(std::string("Inverse Legendre Transform (matrix_multiply=") +
                source<Value>().products(int(nrows_max))->matrix_multiply() + ")");

    // per m: hemisphere latitudes (closest to the equator) where m is not negligible (reduced grid truncation),
    // numbers of symmetric/antisymmetric total wavenumbers (nasym >= 1 as m <= truncation_), and of rows (real and
    // imaginary parts per field, m = 0 is real)
    auto nsym_m  = [this](int jm) { return num_n(truncation_ + 1, jm, true); };
    auto nasym_m = [this](int jm) { return num_n(truncation_ + 1, jm, false); };
    auto nrows_m = [nb_fields](int jm) { return nb_fields * (jm > 0 ? 2 : 1); };

    // split, in descending n as the Legendre polynomials (see compute_legendre_polynomials); coefficients beyond the
    // data truncation are zero (each field stored up to its own truncation). Every m <= truncation is transformed (the
    // formulation, as the IFS; "local" ignores m = truncation of scalars transformed without winds, not with them)
    auto split = [&](int jm, Value* sym, Value* asym) {
        const int n_imag = jm > 0 ? 2 : 1;
        for (int jn = truncation_ + 1; jn >= jm; jn--) {
            Value*& out = (jn - jm) % 2 == 0 ? sym : asym;
            for (int imag = 0; imag < n_imag; imag++) {
                for (const auto& field : spectra) {
                    const int T = field.truncation;
                    *out++ = jn > T || jm > T
                                 ? Value(0)
                                 : static_cast<Value>(field[2 * spectral_index(T, jm, jn) + size_t(imag)]);
                }
            }
        }
    };

    // merge hemispheres: hemisphere latitude jlat (from the pole) is product column nlats_m - nlatsH + jlat, if any.
    // All entries for this m are written (zero if negligible, or the imaginary part for m = 0)
    auto merge = [&](int jm, const Value* fourier_sym, const Value* fourier_asym) {
        const int n_imag   = jm > 0 ? 2 : 1;
        const int nrows    = nrows_m(jm);
        const int nlats_jm = nlats_m(jm);
        auto hemisphere    = [&](int nlatsH, Value sign, auto&& jlat_out) {
            for (int jlat = 0; jlat < nlatsH; jlat++) {
                const int col = nlats_jm - nlatsH + jlat;
                for (int jfld = 0; jfld < nb_fields; jfld++) {
                    for (int imag = 0; imag < 2; imag++) {
                        const size_t k = size_t(jfld + nb_fields * imag) + size_t(nrows) * size_t(col);
                        scl_fourier[fourier_index(jfld, imag, jlat_out(jlat), jm, nb_fields, nlats)] =
                            col >= 0 && imag < n_imag ? fourier_sym[k] + sign * fourier_asym[k] : Value(0);
                    }
                }
            }
        };
        hemisphere(geometry_.nlatsNH, Value(1), [](int jlat) { return jlat; });
        hemisphere(geometry_.nlatsSH, Value(-1), [nlats](int jlat) { return nlats - jlat - 1; });
    };

    // workspace for all m: m = 0 has the most total wavenumbers and latitudes, and two rows per field at most
    int nlats_max = 0;
    for (int jm = 0; jm <= truncation_; jm++) {
        nlats_max = std::max<int>(nlats_max, nlats_m(jm));
    }

    // Zonal wavenumbers are independent, each writing its own Fourier coefficients: shared between threads, each
    // with its products and workspace. They are dealt out in turn (thread 0 takes m = 0, N, 2N, ...), as the work of
    // m falls steadily from m = 0 to the truncation: every thread then has as much, and always the same
    atlas_omp_parallel {
        const auto products = source<Value>().products(int(nrows_max));

        PooledBuffer<Value> spectra_sym(nrows_max * nsym_m(0));
        PooledBuffer<Value> spectra_asym(nrows_max * nasym_m(0));
        PooledBuffer<Value> fourier_sym(nrows_max * size_t(nlats_max));
        PooledBuffer<Value> fourier_asym(nrows_max * size_t(nlats_max));

        atlas_omp_pragma(omp for schedule(static, 1))
        for (int jm = 0; jm <= truncation_; jm++) {
            if (const int n = nlats_m(jm); n > 0) {
                split(jm, spectra_sym.data(), spectra_asym.data());
                products->inverse(jm, nlat0_[jm], n, nrows_m(jm), spectra_sym.data(), spectra_asym.data(),
                                  fourier_sym.data(), fourier_asym.data());
            }
            merge(jm, fourier_sym.data(), fourier_asym.data());
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Direct (and adjoint) Legendre transform, per zonal wavenumber m: the hemispheres' Fourier coefficients combined
// (symmetric: north + south, antisymmetric: north - south; direct: weighted), multiplied by the transposed
// polynomials, and written to each field's coefficients (the reverse of the inverse transform's split)
template <typename Value, typename SpValue>
void TransMP::Legendre::direct(const int nlats, const Value scl_fourier[],
                               const std::vector<SpectralOutput<SpValue>>& spectra, const Direction direction) const {
    const int nb_fields   = int(spectra.size());
    const bool direct     = direction == Direction::direct;
    const double* weights = direct ? geometry_.gaussian_weights().data() : nullptr;

    const size_t nrows_max = 2 * spectra.size();
    ATLAS_TRACE(std::string(direct ? "Direct" : "Adjoint") + " Legendre Transform (matrix_multiply=" +
                source<Value>().products(int(nrows_max))->matrix_multiply() + ")");

    auto nsym_m           = [this](int jm) { return num_n(truncation_ + 1, jm, true); };
    auto nasym_m          = [this](int jm) { return num_n(truncation_ + 1, jm, false); };
    auto nrows_m          = [nb_fields](int jm) { return nb_fields * (jm > 0 ? 2 : 1); };

    // coefficients not written below (beyond the transformed wavenumbers) are zero
    for (const auto& field : spectra) {
        for (size_t i = 0, n = 2 * legendre_size(eckit::into_unsigned(field.truncation)); i < n; ++i) {
            field[i] = SpValue(0);
        }
    }

    // hemispheres combined: hemisphere latitude jlat (from the pole) is product column nlats_m - nlatsH + jlat, if
    // any; its Legendre latitude (that column from the first non-negligible one) gives its weight
    auto combine = [&](int jm, Value* fourier_sym, Value* fourier_asym) {
        const int n_imag   = jm > 0 ? 2 : 1;
        const int nrows    = nrows_m(jm);
        const int nlats_jm = nlats_m(jm);
        std::fill(fourier_sym, fourier_sym + size_t(nrows) * size_t(nlats_jm), Value(0));
        std::fill(fourier_asym, fourier_asym + size_t(nrows) * size_t(nlats_jm), Value(0));
        auto hemisphere = [&](int nlatsH, Value sign, auto&& jlat_in) {
            for (int jlat = 0; jlat < nlatsH; jlat++) {
                const int col = nlats_jm - nlatsH + jlat;
                if (col < 0) {
                    continue;
                }
                const Value w = direct ? static_cast<Value>(weights[col + nlat0_[jm]]) : Value(1);
                for (int jfld = 0; jfld < nb_fields; jfld++) {
                    for (int imag = 0; imag < n_imag; imag++) {
                        const size_t k = size_t(jfld + nb_fields * imag) + size_t(nrows) * size_t(col);
                        const Value f =
                            w * scl_fourier[fourier_index(jfld, imag, jlat_in(jlat), jm, nb_fields, nlats)];
                        fourier_sym[k] += f;
                        fourier_asym[k] += sign * f;
                    }
                }
            }
        };
        hemisphere(geometry_.nlatsNH, Value(1), [](int jlat) { return jlat; });
        hemisphere(geometry_.nlatsSH, Value(-1), [nlats](int jlat) { return nlats - jlat - 1; });
    };

    // the products' columns, in descending n (as the polynomials), to each field (up to its own truncation)
    auto scatter = [&](int jm, const Value* sym, const Value* asym) {
        const int n_imag = jm > 0 ? 2 : 1;
        const int nrows  = nrows_m(jm);
        for (int jn = truncation_ + 1; jn >= jm; jn--) {
            const Value*& col = (jn - jm) % 2 == 0 ? sym : asym;
            for (int imag = 0; imag < n_imag; imag++) {
                for (int jfld = 0; jfld < nb_fields; jfld++) {
                    const auto& field = spectra[jfld];
                    const int T       = field.truncation;
                    if (jn <= T && jm <= T) {
                        field[2 * spectral_index(T, jm, jn) + size_t(imag)] =
                            static_cast<SpValue>(col[jfld + nb_fields * imag]);
                    }
                }
            }
            col += nrows;
        }
    };

    int nlats_max = 0;
    for (int jm = 0; jm <= truncation_; jm++) {
        nlats_max = std::max<int>(nlats_max, nlats_m(jm));
    }

    // (shared between threads as the inverse transform: each zonal wavenumber writes its own spectral coefficients)
    atlas_omp_parallel {
        const auto products = source<Value>().products(int(nrows_max));

        PooledBuffer<Value> fourier_sym(nrows_max * size_t(nlats_max));
        PooledBuffer<Value> fourier_asym(nrows_max * size_t(nlats_max));
        PooledBuffer<Value> spectra_sym(nrows_max * nsym_m(0));
        PooledBuffer<Value> spectra_asym(nrows_max * nasym_m(0));

        atlas_omp_pragma(omp for schedule(static, 1))
        for (int jm = 0; jm <= truncation_; jm++) {
            if (const int n = nlats_m(jm); n > 0) {
                combine(jm, fourier_sym.data(), fourier_asym.data());
                products->direct(jm, nlat0_[jm], n, nrows_m(jm), fourier_sym.data(), fourier_asym.data(),
                                 spectra_sym.data(), spectra_asym.data());
                scatter(jm, spectra_sym.data(), spectra_asym.data());
            }
        }
    }
}

template void TransMP::Legendre::inverse<double, double>(int, const std::vector<SpectralField<double>>&,
                                                         double[]) const;
template void TransMP::Legendre::inverse<float, double>(int, const std::vector<SpectralField<double>>&, float[]) const;
template void TransMP::Legendre::direct<double, double>(int, const double[],
                                                        const std::vector<SpectralOutput<double>>&, Direction) const;
template void TransMP::Legendre::direct<float, double>(int, const float[], const std::vector<SpectralOutput<double>>&,
                                                       Direction) const;

}  // namespace atlas::trans::mp
