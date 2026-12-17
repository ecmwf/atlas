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

#include "eckit/filesystem/PathName.h"
#include "eckit/log/Bytes.h"

#include "atlas/library/defines.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/mp/LegendrePolynomialsMP.h"
#include "atlas/trans/mp/LegendreProductsMP.h"

#if ATLAS_HAVE_BLAS
extern "C" {
void dgemm_(const char* transa, const char* transb, const int* m, const int* n, const int* k, const double* alpha,
            const double* A, const int* lda, const double* B, const int* ldb, const double* beta, double* C,
            const int* ldc);
void sgemm_(const char* transa, const char* transb, const int* m, const int* n, const int* k, const float* alpha,
            const float* A, const int* lda, const float* B, const int* ldb, const float* beta, float* C,
            const int* ldc);
}
#endif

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

// each zonal wavenumber's block of a table starts at a multiple of 8 values
size_t add_padding(size_t n) {
    return (n + 7) / 8 * 8;
}

// a tuning number from the environment (ATLAS_TRANS_MP_OTF_<NAME>, see TransMP)
int tuning(const char* env, const int value) {
    const char* e = std::getenv(env);
    return e != nullptr && *e != '\0' ? std::atoi(e) : value;
}

#if ATLAS_HAVE_BLAS
// BLAS GEMM, C (m x n) = A op(B) + beta C with A not transposed, in fp64 or fp32 (leading dimensions at least 1, as
// BLAS requires of empty matrices too)
void gemm(const char transb, const int m, const int n, const int k, const double* A, const int lda,
                 const double* B, const int ldb, const double beta, double* C, const int ldc) {
    const char transa  = 'N';
    const double alpha = 1;
    dgemm_(&transa, &transb, &m, &n, &k, &alpha, A, &lda, B, &ldb, &beta, C, &ldc);
}

void gemm(const char transb, const int m, const int n, const int k, const float* A, const int lda,
                 const float* B, const int ldb, const float beta, float* C, const int ldc) {
    const char transa = 'N';
    const float alpha = 1;
    sgemm_(&transa, &transb, &m, &n, &k, &alpha, A, &lda, B, &ldb, &beta, C, &ldc);
}

// C (m x n) = A (m x k) B, B (k x n), column-major
template <typename Value>
void blas_gemm(const Value* A, const Value* B, Value* C, int m, size_t k, int n) {
    gemm('N', m, n, int(k), A, m, B, std::max(int(k), 1), Value(0), C, m);
}

// C (m x k) = A (m x n) B^T, B (k x n), column-major
template <typename Value>
void blas_gemm_t(const Value* A, const Value* B, Value* C, int m, size_t k, int n) {
    gemm('T', m, int(k), n, A, std::max(m, 1), B, std::max(int(k), 1), Value(0), C, std::max(m, 1));
}

// C (m x n) = A (m x k) B, B^T given (n x k, leading dimension ldb), column-major
template <typename Value>
void blas_gemm_bt(const Value* A, const Value* Bt, Value* C, int m, size_t k, int n, size_t ldb) {
    gemm('T', m, n, int(k), A, m, Bt, int(std::max<size_t>(ldb, 1)), Value(0), C, m);
}

// C (m x k) = A (m x n) B^T (+ C if accumulate), B^T given (n x k, leading dimension ldb), column-major
template <typename Value>
void blas_gemm_nn(const Value* A, const Value* Bt, Value* C, int m, size_t k, int n, size_t ldb, bool accumulate) {
    gemm('N', m, int(k), n, A, m, Bt, int(std::max<size_t>(ldb, 1)), Value(accumulate ? 1 : 0), C, m);
}
#endif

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

    const auto tables = option(config, "legendre_tables", "ATLAS_TRANS_MP_LEGENDRE_TABLES", "recurrence");
    if (tables != "recurrence" && tables != "belousov") {
        ATLAS_THROW_EXCEPTION("TransMP: legendre_tables \"" << tables << "\" not supported: recurrence or belousov");
    }
    options.tables_recurrence = tables == "recurrence";

    options.write        = config.getString("write_legendre", "");
    options.export_cache = config.getBool("export_legendre", false);

    // on the fly, unless given a cache with tables
    const auto legendre = option(config, "legendre", "ATLAS_TRANS_MP_LEGENDRE", cache_tables ? "table" : "on-the-fly");
    if (legendre != "table" && legendre != "on-the-fly") {
        ATLAS_THROW_EXCEPTION("TransMP: legendre \"" << legendre << "\" not supported: table or on-the-fly");
    }
    options.on_the_fly = legendre == "on-the-fly";

    options.otf_blas_rows       = tuning("ATLAS_TRANS_MP_OTF_BLAS", options.otf_blas_rows);
    options.otf_tile            = std::max(1, tuning("ATLAS_TRANS_MP_OTF_TILE", options.otf_tile));
    options.otf.rows            = tuning("ATLAS_TRANS_MP_OTF_BLOCK", options.otf.rows);
    options.otf.nv              = tuning("ATLAS_TRANS_MP_OTF_NV", options.otf.nv);
    options.otf.instruction_set = mp::instruction_set(option(config, "simd", "ATLAS_TRANS_MP_SIMD", "auto"));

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

// Polynomials on the fly, or tables in the working precision; then the latitudes where they are negligible. The cache
// asked for is written or exported here, with or without tables
TransMP::Legendre::Legendre(const Geometry& geometry, const int truncation, const Precision precision,
                            const CacheContents& cache, const Options& options):
    geometry_(geometry),
    truncation_(truncation),
    precision_(precision),
    matrix_multiply_(options.matrix_multiply),
    instruction_set_(options.otf.instruction_set),
    otf_blas_rows_(options.otf_blas_rows),
    otf_tile_(options.otf_tile),
    nlat0_(geometry.nlat0) {
    const bool fp32 = precision_ == Precision::fp32;

    if (options.on_the_fly) {
        ATLAS_TRACE("Legendre on-the-fly precomputations");
        otf_ = std::make_unique<LegendreOnTheFly>(truncation_ + 1, geometry_.nlatsLeg, geometry_.latitudes.data(),
                                                  options.otf);
        Log::debug() << "TransMP: Legendre on-the-fly, fused (blocks of " << options.otf.rows << " rows), BLAS from "
                     << otf_blas_rows_ << " rows (tiles of " << otf_tile_ << " latitudes), coefficients "
                     << eckit::Bytes(double(otf_->footprint())) << std::endl;

        cut_negligible_latitudes_on_the_fly(options.polar_cutoff, fp32 ? std::numeric_limits<float>::epsilon() / 2.
                                                                       : std::numeric_limits<double>::epsilon() / 2.);

        // Without tables a cache is the wisdom, if any: with nothing to cache, none is made (no file, nothing
        // exported: see LegendreCacheCreatorMP::cacheable). A transform given a cache makes none either: as with
        // tables, which are cached where they are computed
        const bool cached = not options.wisdom.empty() && not cache.given;
        if (options.export_cache && cached) {
            exported_ = LegendreCache(cache_size(0, options.wisdom));
            write_cache_end(const_cast<void*>(exported_.legendre().data()), 0, options.wisdom);
        }
        if (not options.write.empty() && cached) {
            CacheFile file(options.write);
            file.end(options.wisdom);
        }
    }
    else if (fp32) {
        setup_tables(fp32_, cache, options);
        cut_negligible_latitudes(fp32_, options.polar_cutoff);
    }
    else {
        setup_tables(fp64_, cache, options);
        cut_negligible_latitudes(fp64_, options.polar_cutoff);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Tables: those of a cache in the working precision or computed (same layout in both), into a cache to export or to
// keep here, and written to a file if asked
template <typename Value>
void TransMP::Legendre::setup_tables(Tables<Value>& tables, const CacheContents& cache, const Options& options) {
    const double* lats    = geometry_.latitudes.data();
    const size_t nlatsLeg = eckit::into_unsigned(geometry_.nlatsLeg);
    size_t size_sym       = 0;
    size_t size_asym      = 0;
    sym_begin_.assign(1, 0);
    asym_begin_.assign(1, 0);
    for (int jm = 0; jm <= truncation_ + 1; jm++) {
        size_sym += add_padding(num_n(truncation_ + 1, jm, /*symmetric*/ true) * nlatsLeg);
        size_asym += add_padding(num_n(truncation_ + 1, jm, /*antisymmetric*/ false) * nlatsLeg);
        sym_begin_.push_back(size_sym);
        asym_begin_.push_back(size_asym);
    }
    const size_t bytes = sizeof(Value) * (size_sym + size_asym);

    if (cache.tables != nullptr) {
        ATLAS_ASSERT_MSG(cache.tables_bytes == bytes,
                         "TransMP: Legendre cache does not match grid/truncation/precision");
        ReadCache legendre(cache.tables);
        tables.sym  = legendre.read<Value>(size_sym);
        tables.asym = legendre.read<Value>(size_asym);
        return;
    }

    Value* sym  = nullptr;
    Value* asym = nullptr;
    if (options.export_cache) {
        const size_t size = cache_size(bytes, options.wisdom);
        Log::debug() << "TransMP: allocating LegendreCache: " << eckit::Bytes(size) << std::endl;
        exported_ = LegendreCache(size);
        write_cache_end(const_cast<void*>(exported_.legendre().data()), bytes, options.wisdom);

        // (the cache allocated here, to fill)
        ReadCache legendre(exported_.legendre().data());
        sym  = const_cast<Value*>(legendre.read<Value>(size_sym));
        asym = const_cast<Value*>(legendre.read<Value>(size_asym));
    }
    else {
        tables.sym_held  = allocate_aligned<Value>(size_sym, "Legendre coeffs symmetric");
        tables.asym_held = allocate_aligned<Value>(size_asym, "Legendre coeffs asymmetric");
        sym              = tables.sym_held.get();
        asym             = tables.asym_held.get();
    }
    tables.sym  = sym;
    tables.asym = asym;

    ATLAS_TRACE_SCOPE("Legendre precomputations (structured)") {
        if (options.tables_recurrence) {
            // by the on-the-fly recurrence (see LegendreOnTheFly: more accurate, and faster)
            const LegendreOnTheFly recurrence(truncation_ + 1, geometry_.nlatsLeg, lats, options.otf);
            for (int jm = 0; jm <= truncation_ + 1; jm++) {
                recurrence.columns(jm, 0, geometry_.nlatsLeg, sym + sym_begin_[jm], asym + asym_begin_[jm]);
            }
        }
        else {
            compute_legendre_polynomials(truncation_ + 1, geometry_.nlatsLeg, lats, sym, asym, sym_begin_.data(),
                                         asym_begin_.data());
        }

        // padding (aligning each zonal wavenumber's block) zero, so that caches are reproducible
        auto zero_padding = [&](Value* leg, const std::vector<size_t>& begin, bool symmetric) {
            for (int jm = 0; jm <= truncation_ + 1; jm++) {
                const size_t n = num_n(truncation_ + 1, jm, symmetric) * nlatsLeg;
                std::fill(leg + begin[jm] + n, leg + begin[jm + 1], Value(0));
            }
        };
        zero_padding(sym, sym_begin_, true);
        zero_padding(asym, asym_begin_, false);
    }
    if (not options.write.empty()) {
        ATLAS_TRACE("Write LegendreCache to file");
        Log::debug() << "Writing Legendre cache file ..." << std::endl;
        Log::debug() << "    path: " << options.write << std::endl;
        CacheFile file(options.write);
        file.tables(sym, size_sym * sizeof(Value));
        file.tables(asym, size_asym * sizeof(Value));
        file.end(options.wisdom);
        Log::debug() << "    size: " << eckit::Bytes(file.size()) << std::endl;
    }
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::Legendre::polynomials(const int m, const idx_t lat, double sym[], double asym[]) const {
    if (otf_) {
        otf_->columns(m, lat, 1, sym, asym);
        return;
    }
    const size_t nsym  = num_n(truncation_ + 1, m, true);
    const size_t nasym = num_n(truncation_ + 1, m, false);
    auto copy          = [&](const auto& tables) {
        std::copy_n(tables.sym + sym_begin_[m] + eckit::into_unsigned(lat) * nsym, nsym, sym);
        std::copy_n(tables.asym + asym_begin_[m] + eckit::into_unsigned(lat) * nasym, nasym, asym);
    };
    if (precision_ == Precision::fp32) {
        copy(fp32_);
    }
    else {
        copy(fp64_);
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
// pole side are skipped (up to the first non-negligible one).
template <typename Value>
void TransMP::Legendre::cut_negligible_latitudes(const Tables<Value>& tables, const double cutoff) {
    if (cutoff == 0.) {
        return;
    }
    ATLAS_TRACE("Legendre negligible latitudes");
    const double u     = std::numeric_limits<Value>::epsilon() / 2.;
    const double noise = 10. * (truncation_ + 1) * std::numeric_limits<double>::epsilon() / 2.;
    size_t total       = 0;
    size_t skipped     = 0;
    for (int jm = 0; jm <= truncation_; jm++) {
        const size_t nsym      = num_n(truncation_ + 1, jm, true);
        const size_t nasym     = num_n(truncation_ + 1, jm, false);
        const double threshold = cutoff > 0. ? cutoff : std::max(noise, u / double(nsym + nasym));

        auto negligible = [&](idx_t jlat) {
            auto below = [threshold](const Value* p, size_t n) {
                return std::all_of(p, p + n, [threshold](Value x) { return std::abs(double(x)) < threshold; });
            };
            const size_t lat = eckit::into_unsigned(jlat);
            return below(tables.sym + sym_begin_[jm] + lat * nsym, nsym) &&
                   below(tables.asym + asym_begin_[jm] + lat * nasym, nasym);
        };

        const idx_t first = nlat0_[jm];
        while (nlat0_[jm] < geometry_.nlatsLegReduced && negligible(nlat0_[jm])) {
            nlat0_[jm]++;
        }
        total += eckit::into_unsigned(std::max<idx_t>(geometry_.nlatsLegReduced - first, 0)) * (nsym + nasym);
        skipped += eckit::into_unsigned(nlat0_[jm] - first) * (nsym + nasym);
    }
    Log::debug() << "TransMP: Legendre polynomials below " << (cutoff > 0. ? std::to_string(cutoff) : "default")
                 << " threshold skipped: " << (total ? 100. * double(skipped) / double(total) : 0.) << "%" << std::endl;
}

// --------------------------------------------------------------------------------------------------------------------

// as cut_negligible_latitudes, on the fly: the first non-negligible latitude per m, by bisection if the latitudes
// are ordered from a pole towards the equator (the polynomials of m grow away from the pole, up to the first
// non-negligible latitude), otherwise in turn from the first (as the tables: regional grids not nested in a global
// one, whose rows cross the equator or head for the south pole)
void TransMP::Legendre::cut_negligible_latitudes_on_the_fly(const double cutoff, const double u) {
    if (cutoff == 0.) {
        return;
    }
    ATLAS_TRACE("Legendre negligible latitudes (on-the-fly)");
    const double noise = 10. * (truncation_ + 1) * std::numeric_limits<double>::epsilon() / 2.;
    const bool from_pole = std::is_sorted(geometry_.latitudes.begin(), geometry_.latitudes.end(),
                                          [](double a, double b) { return std::abs(a) > std::abs(b); });
    std::vector<double> sym(num_n(truncation_ + 1, 0, true));
    std::vector<double> asym(num_n(truncation_ + 1, 0, false));
    for (int jm = 0; jm <= truncation_; jm++) {
        const size_t nsym      = num_n(truncation_ + 1, jm, true);
        const size_t nasym     = num_n(truncation_ + 1, jm, false);
        const double threshold = cutoff > 0. ? cutoff : std::max(noise, u / double(nsym + nasym));
        auto negligible        = [&](idx_t jlat) {
            otf_->columns(jm, int(jlat), 1, sym.data(), asym.data());
            auto below = [threshold](const double* p, size_t n) {
                return std::all_of(p, p + n, [threshold](double x) { return std::abs(x) < threshold; });
            };
            return below(sym.data(), nsym) && below(asym.data(), nasym);
        };
        idx_t lo = nlat0_[jm];
        idx_t hi = geometry_.nlatsLegReduced;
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
        nlat0_[jm] = lo;
    }
}

// the Legendre products with tables by the built-in kernel, as matrix_multiply asks, or automatically for few rows
// (memory-bound), BLAS GEMM for more (compute-bound); without BLAS the kernel (AVX2, 64 rows: 1.2x BLAS, the eckit
// dense backends 1.0-2.8x)
bool TransMP::Legendre::builtin_kernel(const int nb_fields) const {
    return matrix_multiply_ == MatrixMultiply::builtin_kernel || not ATLAS_HAVE_BLAS ||
           (matrix_multiply_ == MatrixMultiply::automatic &&
            2 * nb_fields <= legendre_product_rows_max(instruction_set_));
}

// the Legendre products on the fly multiplied by BLAS (in tiles of latitudes), rather than fused (fp64 products), as
// matrix_multiply asks, or automatically from otf_blas_rows_ rows if BLAS multiplies in fp64, half as many in fp32
// (twice the rate; AMD Rome, T1279: BLAS 1.1x fused at 8 and 12 rows)
bool TransMP::Legendre::on_the_fly_blas(const int nrows, const bool fp32) const {
    switch (matrix_multiply_) {
        case MatrixMultiply::blas:
            return true;  // (available, as checked at construction)
        case MatrixMultiply::builtin_kernel:
            return false;
        default:
            return ATLAS_HAVE_BLAS && nrows >= (fp32 ? otf_blas_rows_ / 2 : otf_blas_rows_);
    }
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

    const bool kernel      = builtin_kernel(nb_fields);
    const std::string gemm = kernel ? "builtin-kernel" : "blas";
    Log::debug() << "TransMP: inverse Legendre products with \"" << gemm << "\" using " << nlats_m(0)
                 << " latitudes out of " << geometry_.nlatsGlobal / 2 << std::endl;
    ATLAS_TRACE("Inverse Legendre Transform (matrix_multiply=" + gemm + ")");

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

    // Legendre polynomials (total wavenumbers by latitudes) of m, from its first non-negligible latitude
    auto polynomials_sym  = [this](int jm) { return sym_begin_[jm] + nlat0_[jm] * num_n(truncation_ + 1, jm, true); };
    auto polynomials_asym = [this](int jm) { return asym_begin_[jm] + nlat0_[jm] * num_n(truncation_ + 1, jm, false); };

    // workspace for all m: m = 0 has the most total wavenumbers and latitudes, and two rows per field at most
    int nlats_max = 0;
    for (int jm = 0; jm <= truncation_; jm++) {
        nlats_max = std::max<int>(nlats_max, nlats_m(jm));
    }
    const size_t nrows_max = 2 * spectra.size();
    PooledBuffer<Value> spectra_sym(nrows_max * nsym_m(0));
    PooledBuffer<Value> spectra_asym(nrows_max * nasym_m(0));
    PooledBuffer<Value> fourier_sym(nrows_max * size_t(nlats_max));
    PooledBuffer<Value> fourier_asym(nrows_max * size_t(nlats_max));
    PooledBuffer<Value> spectra_transposed(kernel ? nrows_max * nsym_m(0) : 0);

    auto legendre_gemm = [&](const Value* A, const Value* B, Value* C, int m, size_t k, int n) {
        if (kernel) {
            legendre_product(instruction_set_, A, B, C, m, k, n, spectra_transposed.data());
            return;
        }
#if ATLAS_HAVE_BLAS
        blas_gemm(A, B, C, m, k, n);
#endif
    };

    // on the fly: the polynomials generated as multiplied, fused (few rows), or in tiles of latitudes multiplied by
    // BLAS (many rows)
    const bool otf_blas = otf_ && on_the_fly_blas(int(nrows_max), std::is_same_v<Value, float>);
    const int tile      = otf_tile_;
    const size_t ldt    = LegendreOnTheFly::tile_leading_dimension(tile);
    PooledBuffer<Value> tile_sym(otf_blas ? ldt * nsym_m(0) : 0);
    PooledBuffer<Value> tile_asym(otf_blas ? ldt * nasym_m(0) : 0);
    PooledBuffer<double> otf_work(otf_ && not otf_blas ? otf_->workspace_size(int(nrows_max)) : 0);

    for (int jm = 0; jm <= truncation_; jm++) {
        if (const int n = nlats_m(jm); n > 0) {
            split(jm, spectra_sym.data(), spectra_asym.data());
            const int nrows = nrows_m(jm);
            if (not otf_) {
                // Fourier coefficients (rows) at latitudes (columns), from the spectra (rows) at total wavenumbers
                // (columns) times the Legendre polynomials (total wavenumbers by latitudes)
                legendre_gemm(spectra_sym.data(), tables<Value>().sym + polynomials_sym(jm), fourier_sym.data(),
                              nrows, nsym_m(jm), n);
                legendre_gemm(spectra_asym.data(), tables<Value>().asym + polynomials_asym(jm), fourier_asym.data(),
                              nrows, nasym_m(jm), n);
            }
            else if (not otf_blas) {
                otf_->multiply(jm, nlat0_[jm], n, nrows, spectra_sym.data(), spectra_asym.data(), fourier_sym.data(),
                               fourier_asym.data(), otf_work.data());
            }
#if ATLAS_HAVE_BLAS
            else {
                for (int c0 = 0; c0 < n; c0 += tile) {
                    const int nb = std::min(tile, n - c0);
                    otf_->tile(jm, nlat0_[jm] + c0, nb, ldt, tile_sym.data(), tile_asym.data());
                    blas_gemm_bt(spectra_sym.data(), tile_sym.data(), fourier_sym.data() + size_t(nrows) * size_t(c0),
                                 nrows, nsym_m(jm), nb, ldt);
                    blas_gemm_bt(spectra_asym.data(), tile_asym.data(),
                                 fourier_asym.data() + size_t(nrows) * size_t(c0), nrows, nasym_m(jm), nb, ldt);
                }
            }
#endif
        }
        merge(jm, fourier_sym.data(), fourier_asym.data());
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Direct (and adjoint) Legendre transform, per zonal wavenumber m: the hemispheres' Fourier coefficients combined
// (symmetric: north + south, antisymmetric: north - south; direct: weighted), multiplied by the transposed
// polynomials, and written to each field's coefficients (the reverse of the inverse transform's split)
template <typename Value, typename Acc, typename SpValue>
void TransMP::Legendre::direct(const int nlats, const Acc scl_fourier[],
                               const std::vector<SpectralOutput<SpValue>>& spectra, const Direction direction) const {
    const int nb_fields   = int(spectra.size());
    const bool direct     = direction == Direction::direct;
    const double* weights = direct ? geometry_.gaussian_weights().data() : nullptr;

    const bool kernel      = builtin_kernel(nb_fields);
    const std::string gemm = kernel ? "builtin-kernel" : "blas";
    ATLAS_TRACE(std::string(direct ? "Direct" : "Adjoint") + " Legendre Transform (matrix_multiply=" + gemm + ")");

    auto nsym_m           = [this](int jm) { return num_n(truncation_ + 1, jm, true); };
    auto nasym_m          = [this](int jm) { return num_n(truncation_ + 1, jm, false); };
    auto nrows_m          = [nb_fields](int jm) { return nb_fields * (jm > 0 ? 2 : 1); };
    auto polynomials_sym  = [this](int jm) { return sym_begin_[jm] + nlat0_[jm] * num_n(truncation_ + 1, jm, true); };
    auto polynomials_asym = [this](int jm) { return asym_begin_[jm] + nlat0_[jm] * num_n(truncation_ + 1, jm, false); };

    // coefficients not written below (beyond the transformed wavenumbers) are zero
    for (const auto& field : spectra) {
        for (size_t i = 0, n = 2 * legendre_size(eckit::into_unsigned(field.truncation)); i < n; ++i) {
            field[i] = SpValue(0);
        }
    }

    // hemispheres combined: hemisphere latitude jlat (from the pole) is product column nlats_m - nlatsH + jlat, if
    // any; its Legendre latitude (that column from the first non-negligible one) gives its weight
    auto combine = [&](int jm, Acc* fourier_sym, Acc* fourier_asym) {
        const int n_imag   = jm > 0 ? 2 : 1;
        const int nrows    = nrows_m(jm);
        const int nlats_jm = nlats_m(jm);
        std::fill(fourier_sym, fourier_sym + size_t(nrows) * size_t(nlats_jm), Acc(0));
        std::fill(fourier_asym, fourier_asym + size_t(nrows) * size_t(nlats_jm), Acc(0));
        auto hemisphere = [&](int nlatsH, Acc sign, auto&& jlat_in) {
            for (int jlat = 0; jlat < nlatsH; jlat++) {
                const int col = nlats_jm - nlatsH + jlat;
                if (col < 0) {
                    continue;
                }
                const Acc w = direct ? static_cast<Acc>(weights[col + nlat0_[jm]]) : Acc(1);
                for (int jfld = 0; jfld < nb_fields; jfld++) {
                    for (int imag = 0; imag < n_imag; imag++) {
                        const size_t k = size_t(jfld + nb_fields * imag) + size_t(nrows) * size_t(col);
                        const Acc f    = w * scl_fourier[fourier_index(jfld, imag, jlat_in(jlat), jm, nb_fields, nlats)];
                        fourier_sym[k] += f;
                        fourier_asym[k] += sign * f;
                    }
                }
            }
        };
        hemisphere(geometry_.nlatsNH, Acc(1), [](int jlat) { return jlat; });
        hemisphere(geometry_.nlatsSH, Acc(-1), [nlats](int jlat) { return nlats - jlat - 1; });
    };

    // the products' columns, in descending n (as the polynomials), to each field (up to its own truncation)
    auto scatter = [&](int jm, const Acc* sym, const Acc* asym) {
        const int n_imag = jm > 0 ? 2 : 1;
        const int nrows  = nrows_m(jm);
        for (int jn = truncation_ + 1; jn >= jm; jn--) {
            const Acc*& col = (jn - jm) % 2 == 0 ? sym : asym;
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
    const size_t nrows_max = 2 * spectra.size();
    PooledBuffer<Acc> fourier_sym(nrows_max * size_t(nlats_max));
    PooledBuffer<Acc> fourier_asym(nrows_max * size_t(nlats_max));
    PooledBuffer<Acc> spectra_sym(nrows_max * nsym_m(0));
    PooledBuffer<Acc> spectra_asym(nrows_max * nasym_m(0));
    PooledBuffer<Acc> spectra_transposed(kernel ? nrows_max * nsym_m(0) : 0);
    // the polynomials converted (BLAS from an fp32 table, fp64 accumulation)
    const bool convert = not kernel && not std::is_same_v<Value, Acc>;
    PooledBuffer<Acc> polynomials(convert && not otf_ ? nsym_m(0) * size_t(nlats_max) : 0);

    // on the fly: the polynomials generated as multiplied, fused (few rows), or in tiles of latitudes (in Acc)
    // multiplied by BLAS, accumulated over tiles (many rows)
    const bool otf_blas = otf_ && on_the_fly_blas(int(nrows_max), std::is_same_v<Acc, float>);
    const int tile      = otf_tile_;
    const size_t ldt    = LegendreOnTheFly::tile_leading_dimension(tile);
    PooledBuffer<Acc> tile_sym(otf_blas ? ldt * nsym_m(0) : 0);
    PooledBuffer<Acc> tile_asym(otf_blas ? ldt * nasym_m(0) : 0);
    PooledBuffer<double> otf_work(otf_ && not otf_blas ? otf_->workspace_size(int(nrows_max)) : 0);

    auto legendre_gemm_t = [&](const Acc* A, const Value* B, Acc* C, int m, size_t k, int n) {
        if (kernel) {
            legendre_product_transposed(instruction_set_, A, B, C, m, k, n, spectra_transposed.data());
            return;
        }
#if ATLAS_HAVE_BLAS
        if constexpr (std::is_same_v<Value, Acc>) {
            blas_gemm_t(A, B, C, m, k, n);
        }
        else {
            std::copy(B, B + k * size_t(n), polynomials.data());
            blas_gemm_t(A, polynomials.data(), C, m, k, n);
        }
#endif
    };

    for (int jm = 0; jm <= truncation_; jm++) {
        if (const int n = nlats_m(jm); n > 0) {
            combine(jm, fourier_sym.data(), fourier_asym.data());
            const int nrows = nrows_m(jm);
            if (not otf_) {
                legendre_gemm_t(fourier_sym.data(), tables<Value>().sym + polynomials_sym(jm), spectra_sym.data(),
                                nrows, nsym_m(jm), n);
                legendre_gemm_t(fourier_asym.data(), tables<Value>().asym + polynomials_asym(jm),
                                spectra_asym.data(), nrows, nasym_m(jm), n);
            }
            else if (not otf_blas) {
                otf_->multiply_transposed(jm, nlat0_[jm], n, nrows, fourier_sym.data(), fourier_asym.data(),
                                          spectra_sym.data(), spectra_asym.data(), otf_work.data());
            }
#if ATLAS_HAVE_BLAS
            else {
                for (int c0 = 0; c0 < n; c0 += tile) {
                    const int nb = std::min(tile, n - c0);
                    otf_->tile(jm, nlat0_[jm] + c0, nb, ldt, tile_sym.data(), tile_asym.data());
                    blas_gemm_nn(fourier_sym.data() + size_t(nrows) * size_t(c0), tile_sym.data(), spectra_sym.data(),
                                 nrows, nsym_m(jm), nb, ldt, c0 > 0);
                    blas_gemm_nn(fourier_asym.data() + size_t(nrows) * size_t(c0), tile_asym.data(),
                                 spectra_asym.data(), nrows, nasym_m(jm), nb, ldt, c0 > 0);
                }
            }
#endif
            scatter(jm, spectra_sym.data(), spectra_asym.data());
        }
    }
}

template void TransMP::Legendre::inverse<double, double>(int, const std::vector<SpectralField<double>>&,
                                                         double[]) const;
template void TransMP::Legendre::inverse<float, double>(int, const std::vector<SpectralField<double>>&, float[]) const;
template void TransMP::Legendre::direct<double, double, double>(int, const double[],
                                                                const std::vector<SpectralOutput<double>>&,
                                                                Direction) const;
template void TransMP::Legendre::direct<float, double, double>(int, const double[],
                                                               const std::vector<SpectralOutput<double>>&,
                                                               Direction) const;
template void TransMP::Legendre::direct<float, float, double>(int, const float[],
                                                              const std::vector<SpectralOutput<double>>&,
                                                              Direction) const;

}  // namespace atlas::trans::mp
