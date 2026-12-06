/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMP.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <numeric>
#include <type_traits>

#include "eckit/io/DataHandle.h"
#include "eckit/log/Bytes.h"
#include "eckit/types/FloatCompare.h"

#include "pluto/pluto.h"

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/grid/Iterator.h"
#include "atlas/grid/StructuredGrid.h"
#include "atlas/grid/detail/spacing/gaussian/Latitudes.h"
#include "atlas/library.h"
#include "atlas/linalg/dense.h"
#include "atlas/linalg/fft.h"
#include "atlas/option.h"
#include "atlas/parallel/mpi/mpi.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/VorDivToUV.h"
#include "atlas/trans/detail/TransFactory.h"
#include "atlas/trans/local/VorDivToUVLocal.h"
#include "atlas/trans/mp/LegendreOnTheFlyMP.h"
#include "atlas/trans/mp/LegendrePolynomialsMP.h"
#include "atlas/trans/mp/VectorsMP.h"
#include "atlas/util/Constants.h"
#include "atlas/util/Earth.h"

#include "atlas/library/defines.h"
#if ATLAS_HAVE_FFTW
#include "fftw3.h"
#endif

#if ATLAS_TRANS_MP_VECTORS && defined(__x86_64__)
#include <immintrin.h>
#endif

// move latitudes at the poles to the following latitude:
// (otherwise we would divide by zero when computing u,v from U,V)
static constexpr double latPole = 89.9999999;
// (latPole=89.9999999 seems to produce the best accuracy. Moving it further away
//  or closer to the pole both increase the errors!)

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

namespace atlas {
namespace trans::mp {

namespace {
static TransBuilderGrid<TransMP> builder("mp", "mp");

// Spectral vorticity/divergence to U/V is shared with "local" (cheap, O(T^2)), registered under "mp" so that clients
// selecting a backend by name (e.g. MIR) find it
static VorDivToUVBuilder<VorDivToUVLocal> vordiv_to_uv_builder("mp");

template <typename Value>
class PooledBuffer {
public:
    explicit PooledBuffer(const std::size_t size):
        size_(size), allocator_(pluto::host_pool_resource()), data_(nullptr) {
        if (size_) {
            data_ = allocator_.allocate(size_);
        }
    }

    ~PooledBuffer() {
        if (data_) {
            allocator_.deallocate(data_, size_);
        }
    }

    PooledBuffer(const PooledBuffer&)            = delete;
    PooledBuffer& operator=(const PooledBuffer&) = delete;

    Value* data() { return data_; }
    Value& operator[](const std::size_t index) { return data_[index]; }

private:
    std::size_t size_;
    pluto::allocator<Value> allocator_;
    Value* data_{nullptr};
};
}  // namespace

namespace {
class TransParameters {
public:
    TransParameters(const eckit::Configuration& config): config_(config) {}
    ~TransParameters() = default;

    std::string write_legendre() const { return config_.getString("write_legendre", ""); }

    std::string write_fft() const { return config_.getString("write_fft", ""); }

    bool export_legendre() const { return config_.getBool("export_legendre", false); }

    int warning() const { return config_.getInt("warning", 1); }

    std::string fft() const {
        static const std::set<std::string> supported = {"OFF", "FFTW", "pocketfft"};
        std::string defaultLinalgFFTBackend          = atlas::Library::instance().linalgFFTBackend();
        if (defaultLinalgFFTBackend.empty()) {
            defaultLinalgFFTBackend = "FFTW";
        }
        std::string value = config_.getString("fft", defaultLinalgFFTBackend);
        if (supported.find(value) == supported.end()) {
            ATLAS_THROW_EXCEPTION("FFT backend \"" << value << "\" is not one of the supported : OFF, FFTW, pocketfft");
        }
        if (not ATLAS_HAVE_FFTW && value == "FFTW") {
            value = "pocketfft";
        }
        return value;
    }

    // "auto" (default), "builtin-kernel" or "blas"
    std::string matrix_multiply() const {
        const auto value = config_.getString("matrix_multiply", "auto");
        return value.empty() ? "auto" : value;
    }

    // Winds on pole rows: "analytical" (the limit of U/cos(lat) at the pole) or "shifted" (U/cos(lat) at 89.9999999
    // deg, as "local")
    bool pole_winds_analytical() const {
        const auto value = config_.getString("pole_winds", "analytical");
        if (value != "analytical" && value != "shifted") {
            ATLAS_THROW_EXCEPTION("TransMP: pole_winds \"" << value
                                                           << "\" is not one of the supported: analytical, shifted");
        }
        return value == "analytical";
    }

    // Polar latitudes skipped where the Legendre polynomials are negligible: "auto" (default), "off", or the threshold
    // (also as a string); returns < 0 for "auto" (see cut_negligible_latitudes), 0 for "off"
    double polar_cutoff() const {
        auto invalid = [](const std::string& value) {
            ATLAS_THROW_EXCEPTION("TransMP: polar_cutoff \"" << value << "\" is not auto, off or a number >= 0");
        };
        if (not config_.has("polar_cutoff")) {
            return -1.;
        }
        if (config_.isString("polar_cutoff")) {
            const auto value = config_.getString("polar_cutoff");
            if (value == "auto" || value == "off") {
                return value == "auto" ? -1. : 0.;
            }
            char* end           = nullptr;
            const double number = std::strtod(value.c_str(), &end);
            if (value.empty() || *end != '\0' || not(number >= 0.)) {
                invalid(value);
            }
            return number;
        }
        const double value = config_.getDouble("polar_cutoff");
        if (not(value >= 0.)) {
            invalid(std::to_string(value));
        }
        return value;
    }

    TransMP::Precision precision() const {
        const auto value = config_.getString("precision", "fp64");
        if (value == "fp64") {
            return TransMP::Precision::fp64;
        }
        if (value == "fp32") {
            return TransMP::Precision::fp32;
        }
        ATLAS_THROW_EXCEPTION("TransMP: precision \"" << value << "\" is not one of the supported: fp64, fp32");
    }

    // Direct transforms in fp32: products accumulated in fp64 ("fp64", default) or in the working precision
    bool dirtrans_accumulation_fp64() const {
        const auto value = config_.getString("dirtrans_accumulation", "fp64");
        if (value != "fp64" && value != "working") {
            ATLAS_THROW_EXCEPTION("TransMP: dirtrans_accumulation \""
                                  << value << "\" is not one of the supported: fp64, working");
        }
        return value == "fp64";
    }

    bool dirtrans_remove_mean() const { return config_.getBool("dirtrans_remove_mean", true); }

    // Direct transforms of cropped grids: "" (none, refused), "fill" or "least_squares"
    std::string regional_dirtrans() const {
        const auto value = config_.getString("regional_dirtrans", "");
        if (not value.empty() && value != "fill" && value != "least_squares") {
            ATLAS_THROW_EXCEPTION("TransMP: regional_dirtrans \"" << value
                                                                  << "\" is not one of the supported: fill, least_squares");
        }
        return value;
    }

    double fill_width(int truncation) const {
        const double value = config_.getDouble("fill_width", 720. / std::max(truncation, 1));
        if (not(value > 0.)) {
            ATLAS_THROW_EXCEPTION("TransMP: fill_width " << value << " is not > 0 (degrees)");
        }
        return value;
    }

    double least_squares_lambda() const {
        const double value = config_.getDouble("least_squares_lambda", 1.e-6);
        if (not(value >= 0.)) {
            ATLAS_THROW_EXCEPTION("TransMP: least_squares_lambda " << value << " is not >= 0");
        }
        return value;
    }

    double least_squares_tolerance() const { return config_.getDouble("least_squares_tolerance", 1.e-6); }

    int least_squares_max_iterations() const { return config_.getInt("least_squares_max_iterations", 100); }

    // Direct transforms of fields with missing values (NaN): "throw" (default) or "least_squares"
    bool missing_values_least_squares() const {
        const auto value = config_.getString("missing_values", "throw");
        if (value != "throw" && value != "least_squares") {
            ATLAS_THROW_EXCEPTION("TransMP: missing_values \"" << value
                                                                << "\" is not one of the supported: throw, least_squares");
        }
        return value == "least_squares";
    }

private:
    const eckit::Configuration& config_;
};

struct ReadCache {
    ReadCache(const void* cache) {
        begin = reinterpret_cast<const char*>(cache);
        pos   = 0;
    }
    template <typename T>
    T* read(size_t size) {
        const T* v = reinterpret_cast<const T*>(begin + pos);
        pos += size * sizeof(T);
        return const_cast<T*>(v);
    }

    const char* begin;
    size_t pos;
};

struct WriteCache {
    WriteCache(const eckit::PathName& file_path): dh_(file_path.fileHandle(/*overwrite = */ true)) {
        if (file_path.exists()) {
            std::stringstream err;
            err << "Cannot open cache file " << file_path << " for writing as it already exists. Remove first.";
            throw_Exception(err.str(), Here());
        }
        dh_->openForWrite(0);
        pos = 0;
    }
    ~WriteCache() { dh_->close(); }
    template <typename T>
    void write(const T* v, long size) {
        dh_->write(v, size * sizeof(T));
        pos += size * sizeof(T);
    }

    std::unique_ptr<eckit::DataHandle> dh_;
    size_t pos;
};

}  // namespace

// --------------------------------------------------------------------------------------------------------------------
// Helper functions
// --------------------------------------------------------------------------------------------------------------------
namespace {  // anonymous

size_t legendre_size(const size_t truncation) {
    return (truncation + 2) * (truncation + 1) / 2;
}

size_t num_n(const int truncation, const int m, const bool symmetric) {
    int len = (truncation - m + (symmetric ? 2 : 1)) / 2;
    ATLAS_ASSERT(len >= 0);
    return size_t(len);
}


[[noreturn]] void throw_AllocationFailed(size_t bytes, const eckit::CodeLocation& loc) {
    std::stringstream ss;
    ss << "AllocationFailed: Could not allocate " << eckit::Bytes(bytes);
    throw_Exception(ss.str(), loc);
}


template <typename T>
void alloc_aligned(T*& ptr, size_t n) {
    const size_t alignment = 256;
    size_t bytes           = sizeof(T) * n;
    int err                = posix_memalign((void**)&ptr, alignment, bytes);
    if (err) {
        throw_AllocationFailed(bytes, Here());
    }
}

template <typename T>
void free_aligned(T*& ptr) {
    free(ptr);
    ptr = nullptr;
}

template <typename T>
void alloc_aligned(T*& ptr, size_t n, const char* msg) {
    ATLAS_ASSERT(msg);
    Log::debug() << "TransMP: allocating '" << msg << "': " << eckit::Bytes(sizeof(T) * n) << std::endl;
    alloc_aligned(ptr, n);
}

template <typename T>
void free_aligned(T*& ptr, const char* msg) {
    ATLAS_ASSERT(msg);
    Log::debug() << "TransMP: deallocating '" << msg << "'" << std::endl;
    free_aligned(ptr);
}


size_t add_padding(size_t n) {
    return size_t(std::ceil(n / 8.)) * 8;
}

// C = A B, column-major A (m x k), B (k x n) and C (m x n): GEMM of the eckit dense backend (fp64, the DFT)
void matrix_multiply(const double* A, const double* B, double* C, int m, size_t k, int n,
                     const linalg::dense::Backend& backend) {
    linalg::Matrix a(const_cast<double*>(A), m, k);
    linalg::Matrix b(const_cast<double*>(B), k, n);
    linalg::Matrix c(C, m, n);
    linalg::matrix_multiply(a, b, c, backend);
}

#if ATLAS_HAVE_BLAS
void blas_gemm(const double* A, const double* B, double* C, int m, size_t k, int n) {
    const char trans   = 'N';
    const double alpha = 1;
    const double beta  = 0;
    const int ik       = int(k);
    const int ldb      = std::max(ik, 1);
    dgemm_(&trans, &trans, &m, &n, &ik, &alpha, A, &m, B, &ldb, &beta, C, &m);
}

void blas_gemm(const float* A, const float* B, float* C, int m, size_t k, int n) {
    const char trans  = 'N';
    const float alpha = 1;
    const float beta  = 0;
    const int ik      = int(k);
    const int ldb     = std::max(ik, 1);
    sgemm_(&trans, &trans, &m, &n, &ik, &alpha, A, &m, B, &ldb, &beta, C, &m);
}
#endif

// (legendre_kernel for any number of rows, and without vector extensions)
// - A is transposed (to At, m x k scratch) so that both operands of each dot product are contiguous
// - two columns of B are streamed per pass over At, for more independent memory streams
// - dot products accumulate in independent lanes (64 bytes of partial sums), which compilers vectorise without
//   reassociating floating-point sums (so results do not depend on compiler flags)
template <typename Value>
void legendre_kernel_generic(const Value* A, const Value* B, Value* C, int m, size_t k, int n, Value* At) {
    for (int r = 0; r < m; ++r) {
        for (size_t l = 0; l < k; ++l) {
            At[l + k * size_t(r)] = A[size_t(r) + size_t(m) * l];
        }
    }

    static constexpr size_t lanes = 64 / sizeof(Value);
    auto dot2                     = [k](const Value* a, const Value* b0, const Value* b1, Value& c0, Value& c1) {
        Value s0[lanes] = {};
        Value s1[lanes] = {};
        size_t l        = 0;
        for (; l + lanes <= k; l += lanes) {
            for (size_t v = 0; v < lanes; ++v) {
                s0[v] += a[l + v] * b0[l + v];
                s1[v] += a[l + v] * b1[l + v];
            }
        }
        Value t0 = 0;
        Value t1 = 0;
        for (size_t v = 0; v < lanes; ++v) {
            t0 += s0[v];
            t1 += s1[v];
        }
        for (; l < k; ++l) {
            t0 += a[l] * b0[l];
            t1 += a[l] * b1[l];
        }
        c0 = t0;
        c1 = t1;
    };

    for (int j = 0; j < n; j += 2) {
        const Value* b0 = B + k * size_t(j);
        const bool pair = j + 1 < n;
        for (int r = 0; r < m; ++r) {
            Value c1;
            dot2(At + k * size_t(r), b0, pair ? b0 + k : b0, C[size_t(r) + size_t(m) * size_t(j)],
                 pair ? C[size_t(r) + size_t(m) * size_t(j + 1)] : c1);
        }
    }
}

#if ATLAS_TRANS_MP_VECTORS
// explicitly vectorised kernels (see VectorsMP.h), rather than auto-vectorised: gcc -O2 leaves the loops above largely
// scalar (half the bandwidth on x86), -O3 vectorises them across the wrong loop (a quarter)

// R rows of A (leading dimension ld) by NC columns of B per pass over k: each polynomial is loaded once for all rows,
// into R x NC vector accumulators; the next NC columns are prefetched, as columns are short streams (k values) the
// hardware prefetchers barely pick up. Always inlined: compiled for the instruction set of its caller (see below)
template <int R, int NC, typename Value>
inline __attribute__((always_inline)) void legendre_kernel_rows(const Value* A, const Value* B, Value* C,
                                                                          size_t k, int n, Value* At, int ld = R) {
    using V         = typename VectorOf<Value>::type;
    constexpr int W = int(sizeof(V) / sizeof(Value));
    auto load        = [](const Value* p) {
        V v;
        std::memcpy(&v, p, sizeof(V));
        return v;
    };
    for (int r = 0; r < R; ++r) {
        for (size_t l = 0; l < k; ++l) {
            At[l + k * size_t(r)] = A[size_t(r) + size_t(ld) * l];
        }
    }
    int j = 0;
    for (; j + NC <= n; j += NC) {
        const Value* b = B + k * size_t(j);
        V acc[R][NC];
        ATLAS_TRANS_MP_UNROLL
        for (int r = 0; r < R; ++r) {
            ATLAS_TRANS_MP_UNROLL
            for (int c = 0; c < NC; ++c) {
                acc[r][c] = V{};
            }
        }
        size_t l = 0;
        for (; l + W <= k; l += W) {
            V a[R];
            ATLAS_TRANS_MP_UNROLL
            for (int r = 0; r < R; ++r) {
                a[r] = load(At + k * size_t(r) + l);
            }
            ATLAS_TRANS_MP_UNROLL
            for (int c = 0; c < NC; ++c) {
                const Value* bc = b + k * size_t(c) + l;
                __builtin_prefetch(bc + k * size_t(NC));
                const V bv = load(bc);
                ATLAS_TRANS_MP_UNROLL
                for (int r = 0; r < R; ++r) {
                    acc[r][c] += a[r] * bv;
                }
            }
        }
        for (int c = 0; c < NC; ++c) {
            for (int r = 0; r < R; ++r) {
                Value t = 0;
                for (int w = 0; w < W; ++w) {
                    t += acc[r][c][w];
                }
                for (size_t ll = l; ll < k; ++ll) {
                    t += At[k * size_t(r) + ll] * b[k * size_t(c) + ll];
                }
                C[size_t(r) + size_t(ld) * size_t(j + c)] = t;
            }
        }
    }
    for (; j < n; ++j) {
        const Value* b = B + k * size_t(j);
        for (int r = 0; r < R; ++r) {
            Value t = 0;
            for (size_t l = 0; l < k; ++l) {
                t += At[k * size_t(r) + l] * b[l];
            }
            C[size_t(r) + size_t(ld) * size_t(j)] = t;
        }
    }
}

// the default instantiation: baseline instruction set (x86-64: SSE2, 16 registers: 4 columns), or arm64 (NEON)
template <int R, typename Value>
void legendre_kernel_default(const Value* A, const Value* B, Value* C, size_t k, int n, Value* At) {
#if defined(__x86_64__)
    legendre_kernel_rows<R, 4>(A, B, C, k, n, At);
#else
    legendre_kernel_rows<R, 8>(A, B, C, k, n, At);
#endif
}

#if defined(__x86_64__)
// compiled for AVX2/FMA whatever the build's flags (the x86-64 baseline is SSE2), used where the CPU has them: on AMD
// Rome (one core, T1279) 94% of the read bandwidth in fp64 for one field, 2.4x the generic kernel (SSE2: 1.5x); for
// up to 16 rows (8 fields, in 8-row blocks) as fast as BLAS GEMM or faster (OpenBLAS, T1279: 4 rows 1.6-2.9x, 8 rows
// 1.3-1.6x, 16 rows 1.0-1.2x; 32 rows 1.0-1.12x slower). Fewer columns per pass for more rows, the R x NC
// accumulators within the 16 vector registers
template <int R, typename Value>
__attribute__((target("avx2,fma"))) void legendre_kernel_avx2(const Value* A, const Value* B, Value* C,
                                                                        size_t k, int n, Value* At, int ld = R) {
    legendre_kernel_rows<R, (R <= 2 ? 8 : R <= 4 ? 2 : 1)>(A, B, C, k, n, At, ld);
}

#endif
#endif

// the most rows (2 per field) for which the kernel is as fast as GEMM or faster, at the resolutions in use (up to
// T1279; AVX2: two 8-row blocks)
int legendre_kernel_rows_max() {
#if ATLAS_TRANS_MP_VECTORS && defined(__x86_64__)
    if (cpu_has_avx2_fma()) {
        return 16;
    }
#endif
    return 2;
}

// C = A B for the Legendre transform, with column-major A (m x k), B (k x n) and C (m x n), where A has few rows
// (real and imaginary parts per field) and B, the Legendre polynomials, is large: the product is memory-bound on
// streaming B, a shape general-purpose GEMMs are not tuned for. Few rows have an explicitly vectorised kernel (up to
// 8 with AVX2/FMA, otherwise a single field: one or two rows), other numbers of rows the generic one
template <typename Value>
void legendre_kernel(const Value* A, const Value* B, Value* C, int m, size_t k, int n, Value* At) {
#if ATLAS_TRANS_MP_VECTORS
#if defined(__x86_64__)
    if (cpu_has_avx2_fma()) {
        // more than 8 rows in blocks of 8 (each a pass over B), the remaining rows in one block
        int r0 = 0;
        for (; m - r0 > 8; r0 += 8) {
            legendre_kernel_avx2<8>(A + r0, B, C + r0, k, n, At, m);
        }
        switch (m - r0) {
            case 1:
                return legendre_kernel_avx2<1>(A + r0, B, C + r0, k, n, At, m);
            case 2:
                return legendre_kernel_avx2<2>(A + r0, B, C + r0, k, n, At, m);
            case 3:
                return legendre_kernel_avx2<3>(A + r0, B, C + r0, k, n, At, m);
            case 4:
                return legendre_kernel_avx2<4>(A + r0, B, C + r0, k, n, At, m);
            case 5:
                return legendre_kernel_avx2<5>(A + r0, B, C + r0, k, n, At, m);
            case 6:
                return legendre_kernel_avx2<6>(A + r0, B, C + r0, k, n, At, m);
            case 7:
                return legendre_kernel_avx2<7>(A + r0, B, C + r0, k, n, At, m);
            case 8:
                return legendre_kernel_avx2<8>(A + r0, B, C + r0, k, n, At, m);
        }
    }
#endif
    if (m == 2) {
        return legendre_kernel_default<2>(A, B, C, k, n, At);
    }
    if (m == 1) {
        return legendre_kernel_default<1>(A, B, C, k, n, At);
    }
#endif
    legendre_kernel_generic(A, B, C, m, k, n, At);
}

// -- direct transforms (and the adjoint of the inverse ones): C = A B^T --
//
// The direct Legendre transform multiplies the (weighted) Fourier coefficients, rows by latitudes, by the transposed
// Legendre polynomials: C (m x k) = A (m x n) B^T, with column-major A, B (k x n, the polynomials as for
// legendre_kernel) and C. As the inverse product, it is memory-bound on streaming B for few rows. Products are
// accumulated in Acc: the working precision, or fp64 from an fp32 table (fp32 polynomials, fp64 Fourier coefficients
// and sums: the polynomials' bandwidth halved, without fp32 sums)

// (any number of rows, without vector extensions) per latitude, the polynomials times each row, accumulated in Ct
// (m x k, along the polynomials), then transposed
template <typename Value, typename Acc>
void legendre_kernel_t_generic(const Acc* A, const Value* B, Acc* C, int m, size_t k, int n, Acc* Ct) {
    std::fill(Ct, Ct + size_t(m) * k, Acc(0));
    for (int j = 0; j < n; ++j) {
        const Value* b = B + k * size_t(j);
        for (int r = 0; r < m; ++r) {
            const Acc a = A[size_t(r) + size_t(m) * size_t(j)];
            Acc* c      = Ct + k * size_t(r);
            for (size_t l = 0; l < k; ++l) {
                c[l] += a * static_cast<Acc>(b[l]);
            }
        }
    }
    for (int r = 0; r < m; ++r) {
        for (size_t l = 0; l < k; ++l) {
            C[size_t(r) + size_t(m) * l] = Ct[k * size_t(r) + l];
        }
    }
}

#if ATLAS_TRANS_MP_VECTORS
// W values of the polynomials as a vector of Acc (converted from fp32 to fp64 if the table is fp32); written through
// a reference (a 32-byte vector returned changes the ABI without AVX)
template <typename Value, typename Acc>
inline __attribute__((always_inline)) void load_as(const Value* p, typename VectorOf<Acc>::type& v) {
    using V = typename VectorOf<Acc>::type;
    if constexpr (std::is_same_v<Value, Acc>) {
        std::memcpy(&v, p, sizeof(V));
    }
    else {
        static_assert(std::is_same_v<Value, float> && std::is_same_v<Acc, double>);
        Float4 h;
        std::memcpy(&h, p, sizeof(Float4));
        v = __builtin_convertvector(h, V);
    }
}


// Per tile of J latitudes (J contiguous streams of polynomials, as the inverse kernel's columns, the next tile
// prefetched), the R x J values of A (leading dimension ld) held, and per block of NLV vectors along the polynomials:
// the R x NLV partial sums loaded from Ct (R x k), J polynomial vectors each multiplied by the R rows, stored back.
// R x NLV is 8 (independent accumulators: FMA latency hidden). Always inlined: compiled for the instruction set of
// its caller
template <int R, int NLV, int J, typename Value, typename Acc>
inline __attribute__((always_inline)) void legendre_kernel_t_rows(const Acc* A, const Value* B, Acc* C, size_t k,
                                                                  int n, Acc* Ct, int ld = R) {
    using V            = typename VectorOf<Acc>::type;
    constexpr int W    = int(sizeof(V) / sizeof(Acc));
    constexpr size_t L = size_t(NLV) * size_t(W);
    std::fill(Ct, Ct + size_t(R) * k, Acc(0));

    auto pass = [&](int j0, auto tile) {
        constexpr int Jt = decltype(tile)::value;
        const Value* b[Jt];
        Acc a[R][Jt];
        ATLAS_TRANS_MP_UNROLL
        for (int c = 0; c < Jt; ++c) {
            b[c] = B + k * size_t(j0 + c);
            ATLAS_TRANS_MP_UNROLL
            for (int r = 0; r < R; ++r) {
                a[r][c] = A[size_t(r) + size_t(ld) * size_t(j0 + c)];
            }
        }
        size_t l = 0;
        for (; l + L <= k; l += L) {
            V acc[R][NLV];
            ATLAS_TRANS_MP_UNROLL
            for (int r = 0; r < R; ++r) {
                ATLAS_TRANS_MP_UNROLL
                for (int q = 0; q < NLV; ++q) {
                    std::memcpy(&acc[r][q], Ct + k * size_t(r) + l + size_t(q * W), sizeof(V));
                }
            }
            ATLAS_TRANS_MP_UNROLL
            for (int c = 0; c < Jt; ++c) {
                __builtin_prefetch(b[c] + size_t(Jt) * k + l);
                ATLAS_TRANS_MP_UNROLL
                for (int q = 0; q < NLV; ++q) {
                    V bv;
                    load_as<Value, Acc>(b[c] + l + size_t(q * W), bv);
                    ATLAS_TRANS_MP_UNROLL
                    for (int r = 0; r < R; ++r) {
                        acc[r][q] += a[r][c] * bv;
                    }
                }
            }
            ATLAS_TRANS_MP_UNROLL
            for (int r = 0; r < R; ++r) {
                ATLAS_TRANS_MP_UNROLL
                for (int q = 0; q < NLV; ++q) {
                    std::memcpy(Ct + k * size_t(r) + l + size_t(q * W), &acc[r][q], sizeof(V));
                }
            }
        }
        for (; l < k; ++l) {
            for (int r = 0; r < R; ++r) {
                Acc t = Ct[k * size_t(r) + l];
                for (int c = 0; c < Jt; ++c) {
                    t += a[r][c] * static_cast<Acc>(b[c][l]);
                }
                Ct[k * size_t(r) + l] = t;
            }
        }
    };
    int j0 = 0;
    for (; j0 + J <= n; j0 += J) {
        pass(j0, std::integral_constant<int, J>{});
    }
    for (; j0 < n; ++j0) {
        pass(j0, std::integral_constant<int, 1>{});
    }

    for (int r = 0; r < R; ++r) {
        for (size_t l = 0; l < k; ++l) {
            C[size_t(r) + size_t(ld) * l] = Ct[k * size_t(r) + l];
        }
    }
}

template <int R, typename Value, typename Acc>
void legendre_kernel_t_default(const Acc* A, const Value* B, Acc* C, size_t k, int n, Acc* Ct) {
    legendre_kernel_t_rows<R, (R <= 1 ? 4 : 2), 4>(A, B, C, k, n, Ct);
}

#if defined(__x86_64__)
// fp32 polynomials and fp64 sums: as legendre_kernel_t_rows, with intrinsics, as gcc lowers the vector extensions'
// conversion (__builtin_convertvector, 4 x fp32 to 4 x fp64) to 128-bit halves and inserts instead of one vcvtps2pd:
// with few rows, slower than fp64 itself (AMD Rome, T1279, one field: 1.7 s against 0.56 s)
template <int R, int NLV, int Jt>
__attribute__((target("avx2,fma"))) inline __attribute__((always_inline)) void legendre_kernel_t_mixed_pass(
    const double* A, const float* B, size_t k, int j0, double* Ct, int ld) {
    constexpr size_t L = size_t(NLV) * 4;
    const float* b[Jt];
    double a[R][Jt];
    ATLAS_TRANS_MP_UNROLL
    for (int c = 0; c < Jt; ++c) {
        b[c] = B + k * size_t(j0 + c);
        ATLAS_TRANS_MP_UNROLL
        for (int r = 0; r < R; ++r) {
            a[r][c] = A[size_t(r) + size_t(ld) * size_t(j0 + c)];
        }
    }
    size_t l = 0;
    for (; l + L <= k; l += L) {
        __m256d acc[R][NLV];
        ATLAS_TRANS_MP_UNROLL
        for (int r = 0; r < R; ++r) {
            ATLAS_TRANS_MP_UNROLL
            for (int q = 0; q < NLV; ++q) {
                acc[r][q] = _mm256_loadu_pd(Ct + k * size_t(r) + l + size_t(4 * q));
            }
        }
        ATLAS_TRANS_MP_UNROLL
        for (int c = 0; c < Jt; ++c) {
            __builtin_prefetch(b[c] + size_t(Jt) * k + l);
            ATLAS_TRANS_MP_UNROLL
            for (int q = 0; q < NLV; ++q) {
                const __m256d bv = _mm256_cvtps_pd(_mm_loadu_ps(b[c] + l + size_t(4 * q)));
                ATLAS_TRANS_MP_UNROLL
                for (int r = 0; r < R; ++r) {
                    acc[r][q] = _mm256_fmadd_pd(_mm256_set1_pd(a[r][c]), bv, acc[r][q]);
                }
            }
        }
        ATLAS_TRANS_MP_UNROLL
        for (int r = 0; r < R; ++r) {
            ATLAS_TRANS_MP_UNROLL
            for (int q = 0; q < NLV; ++q) {
                _mm256_storeu_pd(Ct + k * size_t(r) + l + size_t(4 * q), acc[r][q]);
            }
        }
    }
    for (; l < k; ++l) {
        for (int r = 0; r < R; ++r) {
            double t = Ct[k * size_t(r) + l];
            for (int c = 0; c < Jt; ++c) {
                t += a[r][c] * double(b[c][l]);
            }
            Ct[k * size_t(r) + l] = t;
        }
    }
}

template <int R>
__attribute__((target("avx2,fma"))) void legendre_kernel_t_avx2_mixed(const double* A, const float* B, double* C,
                                                                       size_t k, int n, double* Ct, int ld) {
    constexpr int NLV = R <= 1 ? 8 : R <= 2 ? 4 : R <= 4 ? 2 : 1;
    constexpr int J   = 4;
    std::fill(Ct, Ct + size_t(R) * k, 0.);
    int j0 = 0;
    for (; j0 + J <= n; j0 += J) {
        legendre_kernel_t_mixed_pass<R, NLV, J>(A, B, k, j0, Ct, ld);
    }
    for (; j0 < n; ++j0) {
        legendre_kernel_t_mixed_pass<R, NLV, 1>(A, B, k, j0, Ct, ld);
    }
    for (int r = 0; r < R; ++r) {
        for (size_t l = 0; l < k; ++l) {
            C[size_t(r) + size_t(ld) * l] = Ct[k * size_t(r) + l];
        }
    }
}

template <int R, typename Value, typename Acc>
__attribute__((target("avx2,fma"))) void legendre_kernel_t_avx2(const Acc* A, const Value* B, Acc* C, size_t k,
                                                                 int n, Acc* Ct, int ld = R) {
    if constexpr (std::is_same_v<Value, float> && std::is_same_v<Acc, double>) {
        legendre_kernel_t_avx2_mixed<R>(A, B, C, k, n, Ct, ld);
    }
    else {
        legendre_kernel_t_rows<R, (R <= 1 ? 8 : R <= 2 ? 4 : R <= 4 ? 2 : 1), 4>(A, B, C, k, n, Ct, ld);
    }
}
#endif
#endif

// C = A B^T (see above), dispatched as legendre_kernel: the explicitly vectorised kernel for the rows it has
template <typename Value, typename Acc>
void legendre_kernel_t(const Acc* A, const Value* B, Acc* C, int m, size_t k, int n, Acc* Ct) {
#if ATLAS_TRANS_MP_VECTORS
#if defined(__x86_64__)
    if (cpu_has_avx2_fma()) {
        // more than 8 rows in blocks of 8 (each a pass over B), the remaining rows in one block
        int r0 = 0;
        for (; m - r0 > 8; r0 += 8) {
            legendre_kernel_t_avx2<8>(A + r0, B, C + r0, k, n, Ct, m);
        }
        switch (m - r0) {
            case 1:
                return legendre_kernel_t_avx2<1>(A + r0, B, C + r0, k, n, Ct, m);
            case 2:
                return legendre_kernel_t_avx2<2>(A + r0, B, C + r0, k, n, Ct, m);
            case 3:
                return legendre_kernel_t_avx2<3>(A + r0, B, C + r0, k, n, Ct, m);
            case 4:
                return legendre_kernel_t_avx2<4>(A + r0, B, C + r0, k, n, Ct, m);
            case 5:
                return legendre_kernel_t_avx2<5>(A + r0, B, C + r0, k, n, Ct, m);
            case 6:
                return legendre_kernel_t_avx2<6>(A + r0, B, C + r0, k, n, Ct, m);
            case 7:
                return legendre_kernel_t_avx2<7>(A + r0, B, C + r0, k, n, Ct, m);
            case 8:
                return legendre_kernel_t_avx2<8>(A + r0, B, C + r0, k, n, Ct, m);
        }
    }
#endif
    if (m == 2) {
        return legendre_kernel_t_default<2>(A, B, C, k, n, Ct);
    }
    if (m == 1) {
        return legendre_kernel_t_default<1>(A, B, C, k, n, Ct);
    }
#endif
    legendre_kernel_t_generic(A, B, C, m, k, n, Ct);
}

#if ATLAS_HAVE_BLAS
// C (m x k) = A (m x n) B^T, B (k x n), column-major
void blas_gemm_t(const double* A, const double* B, double* C, int m, size_t k, int n) {
    const char transa  = 'N';
    const char transb  = 'T';
    const double alpha = 1;
    const double beta  = 0;
    const int ik       = int(k);
    const int lda      = std::max(m, 1);
    const int ldb      = std::max(ik, 1);
    dgemm_(&transa, &transb, &m, &ik, &n, &alpha, A, &lda, B, &ldb, &beta, C, &lda);
}

void blas_gemm_t(const float* A, const float* B, float* C, int m, size_t k, int n) {
    const char transa = 'N';
    const char transb = 'T';
    const float alpha = 1;
    const float beta  = 0;
    const int ik      = int(k);
    const int lda     = std::max(m, 1);
    const int ldb     = std::max(ik, 1);
    sgemm_(&transa, &transb, &m, &ik, &n, &alpha, A, &lda, B, &ldb, &beta, C, &lda);
}
#endif

#if ATLAS_HAVE_BLAS
// C (m x n) = A (m x k) B, B^T given (n x k, leading dimension ldb), column-major
void blas_gemm_bt(const double* A, const double* Bt, double* C, int m, size_t k, int n, size_t ldb) {
    const char transa  = 'N';
    const char transb  = 'T';
    const double alpha = 1;
    const double beta  = 0;
    const int ik       = int(k);
    const int ildb     = int(std::max<size_t>(ldb, 1));
    dgemm_(&transa, &transb, &m, &n, &ik, &alpha, A, &m, Bt, &ildb, &beta, C, &m);
}

void blas_gemm_bt(const float* A, const float* Bt, float* C, int m, size_t k, int n, size_t ldb) {
    const char transa = 'N';
    const char transb = 'T';
    const float alpha = 1;
    const float beta  = 0;
    const int ik      = int(k);
    const int ildb    = int(std::max<size_t>(ldb, 1));
    sgemm_(&transa, &transb, &m, &n, &ik, &alpha, A, &m, Bt, &ildb, &beta, C, &m);
}

// C (m x k) = A (m x n) B^T (+ C if accumulate), B^T given (n x k, leading dimension ldb), column-major
void blas_gemm_nn(const double* A, const double* Bt, double* C, int m, size_t k, int n, size_t ldb, bool accumulate) {
    const char trans   = 'N';
    const double alpha = 1;
    const double beta  = accumulate ? 1 : 0;
    const int ik       = int(k);
    const int ildb     = int(std::max<size_t>(ldb, 1));
    dgemm_(&trans, &trans, &m, &ik, &n, &alpha, A, &m, Bt, &ildb, &beta, C, &m);
}

void blas_gemm_nn(const float* A, const float* Bt, float* C, int m, size_t k, int n, size_t ldb, bool accumulate) {
    const char trans  = 'N';
    const float alpha = 1;
    const float beta  = accumulate ? 1 : 0;
    const int ik      = int(k);
    const int ildb    = int(std::max<size_t>(ldb, 1));
    sgemm_(&trans, &trans, &m, &ik, &n, &alpha, A, &m, Bt, &ildb, &beta, C, &m);
}
#endif

// Fourier coefficients of one latitude (real/imaginary pairs, for m = 0..truncation, stride_m apart), as input to a
// complex-to-real FFT of n points: wavenumbers above the truncation (up to the Nyquist wavenumber) are zero
template <typename Value>
void fourier_coefficients(const Value scl_fourier_lat[], const size_t stride_m, const int n, const int truncation,
                          std::complex<double> in[]) {
    const int num_complex = n / 2 + 1;
    const int ncopy       = std::min(num_complex, truncation + 1);
    for (int jm = 0; jm < ncopy; jm++) {
        const Value* f = scl_fourier_lat + stride_m * size_t(jm);
        in[jm]         = {static_cast<double>(f[0]), static_cast<double>(f[1])};
    }
    std::fill(in + ncopy, in + num_complex, std::complex<double>{0., 0.});
}

}  // namespace

int fourier_truncation(const int truncation,   // truncation
                       const int nx,           // number of longitudes
                       const int /*nxmax*/,    // maximum nx
                       const int ndgl,         // number of latitudes
                       const double lat,       // latitude in radian
                       const bool fullgrid) {  // regular grid
    int trc     = truncation;
    int trclin  = ndgl - 1;
    int trcquad = ndgl * 2 / 3 - 1;
    if (truncation >= trclin || fullgrid) {
        // linear
        trc = (nx - 1) / 2;
    }
    else if (truncation >= trcquad) {
        // quadratic
        double weight = 3 * (trclin - truncation) / ndgl;
        double sqcos  = std::pow(std::cos(lat), 2);

        trc = static_cast<int>((nx - 1) / (2 + weight * sqcos));
    }
    else {
        // cubic
        double sqcos = std::pow(std::cos(lat), 2);

        trc = static_cast<int>((nx - 1) / (2 + sqcos) - 1);
    }
    trc = std::min(truncation, trc);
    return trc;
}

// --------------------------------------------------------------------------------------------------------------------
// Class TransMP
// --------------------------------------------------------------------------------------------------------------------

bool TransMP::warning(const eckit::Configuration& config) const {
    int warning = warning_;
    config.get("warning", warning);
    return (warning > 0 && grid_.size() >= warning);
}

TransMP::TransMP(const Cache& cache, const Grid& grid, const Domain& domain, const long truncation,
                 const eckit::Configuration& config):
    spectral_(static_cast<int>(truncation), util::Config("backend", "local")),
    grid_(grid, domain),
    precompute_(config.getBool("precompute", false)),
    truncation_(static_cast<int>(truncation)),
    cache_(cache),
    legendre_cache_(cache.legendre().data()),
    legendre_cachesize_(cache.legendre().size()),
    fft_cache_(cache.fft().data()),
    fft_cachesize_(cache.fft().size()),
    precision_(TransParameters{config}.precision()),
    pole_winds_analytical_(TransParameters{config}.pole_winds_analytical()),
    fft_backend_(TransParameters{config}.fft()),
    warning_(TransParameters{config}.warning()),
    config_(config),
    dirtrans_accumulation_fp64_(TransParameters{config}.dirtrans_accumulation_fp64()),
    dirtrans_remove_mean_(TransParameters{config}.dirtrans_remove_mean()),
    fill_width_(TransParameters{config}.fill_width(int(truncation))),
    least_squares_lambda_(TransParameters{config}.least_squares_lambda()),
    least_squares_tolerance_(TransParameters{config}.least_squares_tolerance()),
    least_squares_max_iterations_(TransParameters{config}.least_squares_max_iterations()),
    missing_values_least_squares_(TransParameters{config}.missing_values_least_squares()) {
    ATLAS_TRACE("TransMP constructor");
    {
        const auto value   = TransParameters{config}.regional_dirtrans();
        regional_dirtrans_ = value == "fill"            ? RegionalDirtrans::fill
                             : value == "least_squares" ? RegionalDirtrans::least_squares
                                                        : RegionalDirtrans::none;
    }

    // vorticity/divergence to U/V (as VorDivToUVLocal, eq. 2.12, 2.13 and 2.2, 2.3 in [Temperton 1991])
    {
        const int Tuv   = truncation_ + 1;
        const double ra = util::Earth::radius();
        vordiv_epsilon_.reserve(size_t(Tuv + 1) * size_t(Tuv + 6) / 2);
        for (int jm = 0; jm <= Tuv; ++jm) {
            for (int jn = jm; jn <= Tuv + 2; ++jn) {
                vordiv_epsilon_.push_back(std::sqrt((jn * jn - jm * jm) / (4. * jn * jn - 1.)));
            }
        }
        vordiv_epsilon_[0] = 0.;

        vordiv_laplacian_inverse_.assign(size_t(Tuv + 3), 0.);
        for (int jn = 1; jn <= Tuv + 2; ++jn) {
            vordiv_laplacian_inverse_[jn] = -ra * ra / (jn * (jn + 1.));
        }
    }

    {
        const auto mm    = TransParameters{config}.matrix_multiply();
        if (mm != "auto" && mm != "builtin-kernel" && mm != "blas") {
            ATLAS_THROW_EXCEPTION("TransMP: matrix_multiply \"" << mm
                                                                << "\" not supported: auto, builtin-kernel or blas");
        }
        matrix_multiply_ = mm == "auto"             ? MatrixMultiply::automatic
                           : mm == "builtin-kernel" ? MatrixMultiply::builtin_kernel
                                                    : MatrixMultiply::blas;
        if (matrix_multiply_ == MatrixMultiply::blas && not ATLAS_HAVE_BLAS) {
            ATLAS_THROW_EXCEPTION("TransMP: matrix_multiply \"blas\" requires atlas with BLAS");
        }
    }

    {
        // (sandbox: the environment sets the defaults, to run tests and benchmarks)
        auto option = [&config](const std::string& key, const char* env, const std::string& value) {
            const char* e = std::getenv(env);
            return config.getString(key, e != nullptr ? e : value);
        };
        auto number = [](const char* env, int value) {
            const char* e = std::getenv(env);
            return e != nullptr ? std::atoi(e) : value;
        };
        const auto legendre = option("legendre", "ATLAS_TRANS_MP_LEGENDRE", "table");
        if (legendre != "table" && legendre != "on-the-fly") {
            ATLAS_THROW_EXCEPTION("TransMP: legendre \"" << legendre << "\" not supported: table or on-the-fly");
        }
        const auto tables = option("legendre_tables", "ATLAS_TRANS_MP_LEGENDRE_TABLES", "recurrence");
        if (tables != "recurrence" && tables != "belousov") {
            ATLAS_THROW_EXCEPTION("TransMP: legendre_tables \"" << tables
                                                                << "\" not supported: recurrence or belousov");
        }
        legendre_tables_recurrence_ = tables == "recurrence";
        // (Legendre caches are of tables)
        legendre_otf_ = legendre == "on-the-fly" && not TransParameters(config).export_legendre() &&
                        TransParameters(config).write_legendre().empty();
        otf_blas_rows_      = number("ATLAS_TRANS_MP_OTF_BLAS", otf_blas_rows_);
        otf_tile_           = std::max(1, number("ATLAS_TRANS_MP_OTF_TILE", otf_tile_));
        otf_blocking_.rows  = number("ATLAS_TRANS_MP_OTF_BLOCK", otf_blocking_.rows);
        otf_blocking_.nv    = number("ATLAS_TRANS_MP_OTF_NV", otf_blocking_.nv);
    }

    if (mpi::size() > 1) {
        ATLAS_THROW_EXCEPTION("TransMP is not implemented for more than 1 MPI task.");
    }

    idx_t nlats    = 0;
    idx_t nlonsMax = 0;
    idx_t neqtr    = 0;
    useFFT_        = (fft_backend_ != "OFF");
    if (useFFT_) {
        if (fft_backend_ == "FFTW") {
            fft_.reset(new linalg::FFTW());
        }
        else if (fft_backend_ == "pocketfft") {
            fft_.reset(new linalg::pocketfft());
        }
        else {
            ATLAS_THROW_EXCEPTION("Unrecognised FFT configuration");
        }
    }
    nlatsNH_          = 0;
    nlatsSH_          = 0;
    nlatsLeg_         = 0;
    nlatsLegDomain_   = 0;
    nlatsLegReduced_  = 0;
    bool useGlobalLeg = true;
    bool no_nest      = false;

    if (StructuredGrid(grid_) && not grid_.projection()) {
        StructuredGrid g(grid_);
        nlats    = g.ny();
        nlonsMax = g.nxmax();

        // check location of domain relative to the equator:
        for (idx_t j = 0; j < nlats; ++j) {
            // assumptions: latitudes in g.y(j) are monotone and decreasing
            // no assumption on whether we have 0, 1 or 2 latitudes at the equator
            double lat = g.y(j);
            (eckit::types::is_approximately_equal(lat, 0.) ? neqtr : (lat < 0 ? nlatsSH_ : nlatsNH_))++;
        }
        if (neqtr > 0) {
            nlatsNH_++;
            nlatsSH_++;
        }
        if (nlatsNH_ >= nlatsSH_) {
            nlatsLegDomain_ = nlatsNH_;
        }
        else {
            nlatsLegDomain_ = nlatsSH_;
        }

        gridGlobal_ = grid;
        if (not gridGlobal_.domain().global()) {
            // The grid is not a nest of a global grid
            if (RegularGrid(grid_)) {
                no_nest         = true;
                useFFT_         = false;
                fft_backend_    = "OFF";
                nlatsNH_        = nlats;
                nlatsSH_        = 0;
                nlatsLegDomain_ = nlatsNH_;
                gridGlobal_     = grid_;
                useGlobalLeg    = false;
            }
            else {  // non-nested reduced grids are not supported
                std::ostringstream log;
                log << "Transforms to non-regular regional grids is not supported, unless it defined as a cropping of "
                       "a global grid."
                    << std::endl;
                log << "    Input grid: " << grid.spec() << std::endl;
                log << "    Applied domain: " << domain << std::endl;
                log << "    Regional grid after Domain applied (the output grid): " << grid_.spec() << std::endl;
                throw_NotImplemented(log.str(), Here());
            }
        }

        StructuredGrid gs_global(gridGlobal_);
        ATLAS_ASSERT(gs_global);  // assert structured grid
        StructuredGrid gsLeg = (useGlobalLeg ? gs_global : g);
        nlonsMaxGlobal_      = gs_global.nxmax();
        jlonMin_.resize(1);
        jlonMin_[0]  = 0;
        jlatMin_     = 0;
        nlatsGlobal_ = gs_global.ny();
        if (grid_.domain().global()) {
            Log::debug() << "Global grid with " << nlats << " latitudes." << std::endl;
        }
        else {
            Log::debug() << "Grid has " << nlats << " latitudes. Global grid has " << nlatsGlobal_ << std::endl;
        }
        if (useGlobalLeg) {
            nlatsLeg_ = (nlatsGlobal_ + 1) / 2;
        }
        else {
            nlatsLeg_        = nlatsLegDomain_;
            nlatsLegReduced_ = nlatsLeg_;
        }
        for (int jlat = 0; jlat < nlatsGlobal_; jlat++) {
            if (gs_global.y(jlat) > g.y(0)) {
                jlatMin_++;
            }
        }
        int jlatMinLeg = jlatMin_;  // first latitude of the Legendre polynomials (hemisphere) in the domain
        if (nlatsNH_ < nlatsSH_) {
            jlatMinLeg += nlatsNH_ - nlatsSH_;
        }
        if (jlatMin_ >= (nlatsGlobal_ + 1) / 2) {
            jlatMinLeg -= 2 * (jlatMin_ - (nlatsGlobal_ + 1) / 2);
            if (nlatsGlobal_ % 2 == 1) {
                jlatMinLeg--;
            }
        }
        if (useGlobalLeg) {
            nlatsLegReduced_ = jlatMinLeg + nlatsLegDomain_;
        }

        // reduce truncation towards the pole for reduced meshes:
        nlat0_.resize(truncation_ + 1);
        if (no_nest) {
            for (int j = 0; j <= truncation_; j++) {
                nlat0_[j] = 0;
            }
        }
        else {
            int nmen0 = -1;
            for (int jlat = 0; jlat < nlatsGlobal_ / 2; jlat++) {
                double lat = gs_global.y(jlat) * util::Constants::degreesToRadians();
                int nmen   = fourier_truncation(truncation_, gs_global.nx(jlat), gs_global.nxmax(), nlatsGlobal_, lat,
                                                RegularGrid(gs_global));
                nmen       = std::max(nmen0, nmen);
                int ndgluj = nlatsLeg_ - std::min(nlatsLeg_, nlatsLeg_ + jlatMinLeg - jlat);
                if (useGlobalLeg) {
                    ndgluj = std::max(jlatMinLeg, jlat);
                }
                for (int j = nmen0 + 1; j <= nmen; j++) {
                    nlat0_[j] = ndgluj;
                }
                nmen0 = nmen;
            }
            for (int j = nmen0 + 1; j <= truncation_; j++) {
                nlat0_[j] = nlatsLeg_;
            }
        }

        // compute longitudinal location of domain within global grid for using FFT:
        auto wrapAngle = [&](double angle) {
            double result = std::fmod(angle, 360.);
            if (result < 0.) {
                result += 360.;
            }
            return result;
        };
        // longitudinal location of the domain within the global grid, for the FFTs of cropped grids
        if (useFFT_) {
            if (RegularGrid(gridGlobal_)) {
                const double lonmin = wrapAngle(g.x(0, 0));
                for (idx_t jlon = 0; jlon < nlonsMaxGlobal_; ++jlon) {
                    if (gs_global.x(jlon, 0) < lonmin) {
                        jlonMin_[0]++;
                    }
                }
            }
            else {
                nlonsGlobal_.resize(nlats);
                jlonMin_.resize(nlats);
                for (idx_t jlat = 0; jlat < nlats; jlat++) {
                    const double lonmin = wrapAngle(g.x(0, jlat));
                    nlonsGlobal_[jlat]  = gs_global.nx(jlat + jlatMin_);
                    jlonMin_[jlat]      = 0;
                    for (idx_t jlon = 0; jlon < nlonsGlobal_[jlat]; ++jlon) {
                        if (gs_global.x(jlon, jlat + jlatMin_) < lonmin) {
                            jlonMin_[jlat]++;
                        }
                    }
                }
            }
        }

        // latitudes of the Legendre polynomials (pole rows moved to latPole), longitudes of the DFT without FFT
        PooledBuffer<double> lats(nlatsLeg_);
        PooledBuffer<double> lons(nlonsMax);
        const bool north = nlatsNH_ >= nlatsSH_ || useGlobalLeg;
        for (idx_t j = 0; j < nlatsLeg_; ++j) {
            const double lat = north ? gsLeg.y(j) : -gsLeg.y(nlats - 1 - j);
            lats[j]          = std::clamp(lat, -latPole, latPole) * util::Constants::degreesToRadians();
        }
        for (idx_t j = 0; j < nlonsMax; ++j) {
            lons[j] = g.x(j, 0) * util::Constants::degreesToRadians();
        }


        Log::debug() << "TransMP set up with:\n"
                     << " - grid: " << grid.name() << '\n'
                     << " - truncation: " << truncation << '\n';
        if (not domain.global()) {
            Log::debug() << " - domain: " << domain << '\n';
        }
        if (GlobalDomain(domain)) {
            if (GlobalDomain(domain).west() != 0.) {
                Log::debug() << " - global domain with modified west: " << GlobalDomain(domain).west() << '\n';
            }
        }
        Log::debug() << " - fft: " << fft_backend_ << '\n'
                     << " - matrix_multiply: " << TransParameters{config}.matrix_multiply() << '\n'
                     << " - legendre_cache: " << std::boolalpha << bool(legendre_cache_) << '\n'
                     << " - legendre: " << (legendre_otf_ ? "on-the-fly" : "table") << std::endl;


        // precomputations for Legendre polynomials:
        {
            const auto nlatsLeg = size_t(nlatsLeg_);
            size_t size_sym     = 0;
            size_t size_asym    = 0;
            legendre_sym_begin_.resize(truncation_ + 3);
            legendre_asym_begin_.resize(truncation_ + 3);
            legendre_sym_begin_[0]  = 0;
            legendre_asym_begin_[0] = 0;
            for (idx_t jm = 0; jm <= truncation_ + 1; jm++) {
                size_sym += add_padding(num_n(truncation_ + 1, jm, /*symmetric*/ true) * nlatsLeg);
                size_asym += add_padding(num_n(truncation_ + 1, jm, /*antisymmetric*/ false) * nlatsLeg);
                legendre_sym_begin_[jm + 1]  = size_sym;
                legendre_asym_begin_[jm + 1] = size_asym;
            }

            // Tables in the working precision: computed, or read from a cache in that precision (same layout in both)
            const size_t size           = size_sym + size_asym;
            const std::string file_path = TransParameters(config).write_legendre();
            const bool export_legendre  = TransParameters(config).export_legendre();

            if (legendre_otf_) {
                ATLAS_TRACE("Legendre on-the-fly precomputations");
                otf_ = std::make_unique<LegendreOnTheFly>(truncation_ + 1, nlatsLeg_, lats.data(), otf_blocking_);
                Log::debug() << "TransMP: Legendre on-the-fly, fused (blocks of " << otf_blocking_.rows
                             << " rows), BLAS from " << otf_blas_rows_ << " rows (tiles of " << otf_tile_
                             << " latitudes), coefficients " << eckit::Bytes(double(otf_->footprint())) << std::endl;
            }
            else if (legendre_cache_) {
                const bool fp32 = precision_ == Precision::fp32;
                ATLAS_ASSERT_MSG(legendre_cachesize_ == (fp32 ? sizeof(float) : sizeof(double)) * size,
                                 "TransMP: Legendre cache does not match grid/truncation/precision");

                ReadCache legendre(legendre_cache_);
                if (fp32) {
                    legendre_sym_fp32_  = legendre.read<float>(size_sym);
                    legendre_asym_fp32_ = legendre.read<float>(size_asym);
                }
                else {
                    legendre_sym_  = legendre.read<double>(size_sym);
                    legendre_asym_ = legendre.read<double>(size_asym);
                }
                ATLAS_ASSERT(legendre.pos == legendre_cachesize_);
                // TODO: check this is all aligned...
            }
            else {
                auto setup = [&](auto*& sym, auto*& asym, bool& owned) {
                    using Value = std::remove_pointer_t<std::remove_reference_t<decltype(sym)>>;
                    if (export_legendre) {
                        ATLAS_ASSERT(not cache_.legendre());

                        size_t bytes = sizeof(Value) * size;
                        Log::debug() << "TransMP: allocating LegendreCache: " << eckit::Bytes(bytes) << std::endl;
                        export_legendre_ = LegendreCache(bytes);

                        legendre_cachesize_ = export_legendre_.legendre().size();
                        legendre_cache_     = export_legendre_.legendre().data();
                        ReadCache legendre(legendre_cache_);
                        sym  = legendre.read<Value>(size_sym);
                        asym = legendre.read<Value>(size_asym);
                    }
                    else {
                        alloc_aligned(sym, size_sym, "Legendre coeffs symmetric");
                        alloc_aligned(asym, size_asym, "Legendre coeffs asymmetric");
                        owned = true;
                    }

                    ATLAS_TRACE_SCOPE("Legendre precomputations (structured)") {
                        if (legendre_tables_recurrence_) {
                            // by the on-the-fly recurrence (see LegendreOnTheFly: more accurate, and faster)
                            const LegendreOnTheFly recurrence(truncation_ + 1, nlatsLeg_, lats.data(), {});
                            for (int jm = 0; jm <= truncation_ + 1; jm++) {
                                recurrence.columns(jm, 0, nlatsLeg_, sym + legendre_sym_begin_[jm],
                                                   asym + legendre_asym_begin_[jm]);
                            }
                        }
                        else {
                            compute_legendre_polynomials(truncation_ + 1, nlatsLeg_, lats.data(), sym, asym,
                                                         legendre_sym_begin_.data(), legendre_asym_begin_.data());
                        }

                        // padding (aligning each zonal wavenumber's block) zero, so that caches are reproducible
                        auto zero_padding = [&](Value* leg, const std::vector<size_t>& begin, bool symmetric) {
                            for (int jm = 0; jm <= truncation_ + 1; jm++) {
                                const size_t n = num_n(truncation_ + 1, jm, symmetric) * nlatsLeg;
                                std::fill(leg + begin[jm] + n, leg + begin[jm + 1], Value(0));
                            }
                        };
                        zero_padding(sym, legendre_sym_begin_, true);
                        zero_padding(asym, legendre_asym_begin_, false);
                    }
                    if (file_path.size()) {
                        ATLAS_TRACE("Write LegendreCache to file");
                        Log::debug() << "Writing Legendre cache file ..." << std::endl;
                        Log::debug() << "    path: " << file_path << std::endl;
                        WriteCache legendre(file_path);
                        legendre.write(sym, size_sym);
                        legendre.write(asym, size_asym);
                        Log::debug() << "    size: " << eckit::Bytes(legendre.pos) << std::endl;
                    }
                };

                if (precision_ == Precision::fp32) {
                    setup(legendre_sym_fp32_, legendre_asym_fp32_, own_legendre_fp32_);
                }
                else {
                    setup(legendre_sym_, legendre_asym_, own_legendre_);
                }
            }

            if (legendre_otf_) {
                const double u = precision_ == Precision::fp32 ? std::numeric_limits<float>::epsilon() / 2.
                                                               : std::numeric_limits<double>::epsilon() / 2.;
                otf_cut_negligible_latitudes(TransParameters(config).polar_cutoff(), u);
            }
            else if (precision_ == Precision::fp32) {
                cut_negligible_latitudes(legendre_sym_fp32_, legendre_asym_fp32_,
                                         TransParameters(config).polar_cutoff());
            }
            else {
                cut_negligible_latitudes(legendre_sym_, legendre_asym_, TransParameters(config).polar_cutoff());
            }
        }

        // precomputations for Fourier transformations:
        if (useFFT_) {
            ATLAS_TRACE("Fourier precomputations (" + fft_->type() + ")");
            // plans are for any arrays aligned as these (pooled, as those of each transform, which then reuse them)
            int num_complex = (nlonsMaxGlobal_ / 2) + 1;
            int howmany     = RegularGrid(gridGlobal_) ? nlats : 1;
            PooledBuffer<std::complex<double>> in(size_t(howmany) * size_t(num_complex));
            PooledBuffer<double> out(size_t(howmany) * size_t(nlonsMaxGlobal_));

#if ATLAS_HAVE_FFTW
            if (fft_cache_) {
                Log::debug() << "Import FFTW wisdom from cache" << std::endl;
                fftw_import_wisdom_from_string(static_cast<const char*>(fft_cache_));
            }
#endif

            if (RegularGrid(gridGlobal_)) {
                fft_->plan_inverse_c2r_many(nlats, nlonsMaxGlobal_, in.data(), out.data());
            }
            else {
                for (int j = 0; j < nlatsLegDomain_; j++) {
                    int nlonsGlobalj = gs_global.nx(jlatMinLeg + j);
                    fft_->plan_inverse_c2r(nlonsGlobalj, in.data(), out.data());
                }
            }

#if ATLAS_HAVE_FFTW
            std::string file_path = TransParameters(config).write_fft();
            if (file_path.size()) {
                Log::debug() << "Write FFTW wisdom to file " << file_path << std::endl;
                FILE* file_fftw = fopen(file_path.c_str(), "wb");
                fftw_export_wisdom_to_file(file_fftw);
                fclose(file_fftw);
            }
#endif
        }
        else {  // not using FFT
            Log::warning()
                << "WARNING: Spectral transform results may contain aliasing errors. This will be addressed soon."
                << std::endl;

            alloc_aligned(fourier_, 2 * (truncation_ + 1) * nlonsMax, "Fourier coeffs");
            {
                ATLAS_TRACE("Fourier precomputations (NoFFT)");
                int idx = 0;
                for (int jm = 0; jm < truncation_ + 1; jm++) {
                    double factor = 1.;
                    if (jm > 0) {
                        factor = 2.;
                    }
                    for (int jlon = 0; jlon < nlonsMax; jlon++) {
                        fourier_[idx++] = +std::cos(jm * lons[jlon]) * factor;  // real part
                    }
                    for (int jlon = 0; jlon < nlonsMax; jlon++) {
                        fourier_[idx++] = -std::sin(jm * lons[jlon]) * factor;  // imaginary part
                    }
                }
            }
        }
    }
    else {
        // unstructured grid: polynomials per point, precomputed (here) or computed in turn (see invtrans_unstructured)
        if (precompute_) {
            ATLAS_TRACE("Legendre precomputations (unstructured)");
            const size_t size = legendre_size(truncation_ + 1);
            const size_t npts = size_t(grid_.size());
            if (warning()) {
                Log::warning() << "WARNING: Precomputations for spectral transforms could take a long time as there's "
                                  "no structure to take advantage of!!!"
                               << std::endl
                               << "The precomputed values consume at least " << eckit::Bytes(sizeof(double) * size * npts)
                               << " (" << eckit::Bytes(sizeof(double) * size) << " for each of " << npts
                               << " grid points )" << std::endl
                               << "Furthermore, results may contain aliasing errors." << std::endl;
            }
            unstructured_legendre_.resize(size * npts);
            LegendrePolynomialsWorkspace workspace(truncation_ + 1);
            size_t ip = 0;
            for (const PointLonLat p : grid_.lonlat()) {
                compute_legendre_polynomials_lat(p.lat() * util::Constants::degreesToRadians(),
                                                 unstructured_legendre_.data() + size * ip++, workspace);
            }
        }
        if (TransParameters(config).write_legendre().size()) {
            throw_NotImplemented(
                "Caching for unstructured grids or structured grids with projections not yet implemented", Here());
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

TransMP::TransMP(const Grid& grid, const long truncation, const eckit::Configuration& config):
    TransMP(Cache(), grid, grid.domain(), truncation, config) {}

TransMP::TransMP(const Grid& grid, const Domain& domain, const long truncation, const eckit::Configuration& config):
    TransMP(Cache(), grid, domain, truncation, config) {}

TransMP::TransMP(const Cache& cache, const Grid& grid, const long truncation, const eckit::Configuration& config):
    TransMP(cache, grid, grid.domain(), truncation, config) {}

// --------------------------------------------------------------------------------------------------------------------

TransMP::~TransMP() {
    if (StructuredGrid(grid_) && not grid_.projection()) {
        if (own_legendre_) {
            free_aligned(legendre_sym_, "symmetric");
            free_aligned(legendre_asym_, "asymmetric");
        }
        if (own_legendre_fp32_) {
            free_aligned(legendre_sym_fp32_, "symmetric (fp32)");
            free_aligned(legendre_asym_fp32_, "asymmetric (fp32)");
        }
        if (not useFFT_) {
            free_aligned(fourier_, "Fourier coeffs.");
        }
    }
    else {
    }
}

// --------------------------------------------------------------------------------------------------------------------

const functionspace::Spectral& TransMP::spectral() const {
    return spectral_;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans(const Field& spfield, Field& gpfield, const eckit::Configuration& config) const {
    // VERY PRELIMINARY IMPLEMENTATION WITHOUT ANY GUARANTEES
    int nb_scalar_fields = 1;
    ATLAS_ASSERT(spfield.rank() == 1, "Only rank-1 fields supported at the moment");
    ATLAS_ASSERT(gpfield.rank() == 1, "Only rank-1 fields supported at the moment");
    const auto scalar_spectra = array::make_view<double, 1>(spfield);
    auto gp_fields            = array::make_view<double, 1>(gpfield);

    if (gp_fields.shape(0) < grid().size()) {
        // Hopefully the halo (if present) is appended
        ATLAS_DEBUG_VAR(gp_fields.shape(0));
        ATLAS_DEBUG_VAR(grid().size());
        ATLAS_ASSERT(gp_fields.shape(0) < grid().size());
    }

    invtrans(nb_scalar_fields, scalar_spectra.data(), gp_fields.data(), config);
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans(const FieldSet& spfields, FieldSet& gpfields, const eckit::Configuration& config) const {
    // VERY PRELIMINARY IMPLEMENTATION WITHOUT ANY GUARANTEES
    ATLAS_ASSERT(spfields.size() == gpfields.size());
    for (idx_t f = 0; f < spfields.size(); ++f) {
        invtrans(spfields[f], gpfields[f], config);
    }
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_grad(const Field& /*spfield*/, Field& /*gradfield*/, const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_grad(const FieldSet& /*spfields*/, FieldSet& /*gradfields*/, const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

static void gp_transpose(const int nb_size, const int nb_fields, const double gp_tmp[], double gp_fields[]) {
    for (int jgp = 0; jgp < nb_size; jgp++) {
        for (int jfld = 0; jfld < nb_fields; jfld++) {
            gp_fields[jfld * nb_size + jgp] = gp_tmp[jgp * nb_fields + jfld];
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_vordiv2wind(const Field& spvor, const Field& spdiv, Field& gpwind,
                                   const eckit::Configuration& config) const {
    // VERY PRELIMINARY IMPLEMENTATION WITHOUT ANY GUARANTEES
    ATLAS_ASSERT(spvor.rank() == spdiv.rank(), "Vorticity and divergence ranks must match");
    ATLAS_ASSERT(spvor.shape() == spdiv.shape(), "Vorticity and divergence shapes must match");
    ATLAS_ASSERT(spvor.rank() == 1 || spvor.rank() == 2, "Only rank-1 and rank-2 spectral fields are supported");

    if (spvor.rank() == 2) {
        // Rank-2 spectral fields require a rank-3 wind field
        // The wind has dimensions (grid points, levels, 2) -- (2 for u and v)
        // The spectral fields have dimensions (levels, spectral coefficients)

        // The function invtrans expects:
        // - vorticity_spectra and divergence_spectra to be of size (levels * spectral coefficients)
        // - wind to be of layout (2, levels, grid points)
        // Therefore, we need to transpose the wind data after the inverse transform

        const int nb_vordiv_fields = static_cast<int>(spvor.shape(1));

        ATLAS_ASSERT(gpwind.rank() == 3, "Rank-2 spectral fields require a rank-3 wind field");
        ATLAS_ASSERT(gpwind.shape(0) == grid().size(), "Wind horizontal dimension must match the grid size");
        ATLAS_ASSERT(gpwind.shape(1) == nb_vordiv_fields, "Wind levels must match the spectral fields");
        ATLAS_ASSERT(gpwind.shape(2) == 2, "Wind field must have two components");

        const auto vorticity_spectra    = array::make_view<double, 2>(spvor);
        const auto divergence_spectra   = array::make_view<double, 2>(spdiv);
        auto gp_fields                  = array::make_view<double, 3>(gpwind);
        const size_t spectral_data_size = 2 * legendre_size(truncation_) * nb_vordiv_fields;
        ATLAS_ASSERT(vorticity_spectra.size() == spectral_data_size);
        ATLAS_ASSERT(divergence_spectra.size() == spectral_data_size);

        // The wind data is transposed compared to what invtrans is expecting,
        // so we need to allocate a temporary array to hold the transformed wind data
        const idx_t nb_grid_points                    = grid().size();
        const idx_t transformed_wind_stride_component = nb_vordiv_fields * nb_grid_points;
        const idx_t transformed_wind_stride_level     = nb_grid_points;
        PooledBuffer<double> transformed_wind_data(2 * nb_vordiv_fields * nb_grid_points);
        auto transformed_wind = [&transformed_wind_stride_component, &transformed_wind_stride_level,
                                 &transformed_wind_data](idx_t component, idx_t level, idx_t point) {
            return transformed_wind_data[component * transformed_wind_stride_component +
                                         level * transformed_wind_stride_level + point];
        };

        // Perform the inverse transform to get the wind data in the temporary array
        invtrans(nb_vordiv_fields, vorticity_spectra.data(), divergence_spectra.data(), transformed_wind_data.data(),
                 config);

        // Transpose the temporary transformed wind data into the gp_fields array
        for (idx_t point = 0; point < nb_grid_points; ++point) {
            for (idx_t level = 0; level < nb_vordiv_fields; ++level) {
                gp_fields(point, level, 0) = transformed_wind(0, level, point);
                gp_fields(point, level, 1) = transformed_wind(1, level, point);
            }
        }
        return;
    }

    int nb_vordiv_fields          = 1;
    const auto vorticity_spectra  = array::make_view<double, 1>(spvor);
    const auto divergence_spectra = array::make_view<double, 1>(spdiv);
    auto gp_fields                = array::make_view<double, 2>(gpwind);

    size_t spectral_data_size = 2 * legendre_size(truncation_) * nb_vordiv_fields;
    ATLAS_ASSERT(vorticity_spectra.size() == spectral_data_size);
    ATLAS_ASSERT(divergence_spectra.size() == spectral_data_size);

    if (gp_fields.shape(1) == grid().size() && gp_fields.shape(0) == 2) {
        invtrans(nb_vordiv_fields, vorticity_spectra.data(), divergence_spectra.data(), gp_fields.data(), config);
    }
    else if (gp_fields.shape(0) == grid().size() && gp_fields.shape(1) == 2) {
        array::ArrayT<double> gpwind_t(gp_fields.shape(1), gp_fields.shape(0));
        auto gp_fields_t = array::make_view<double, 2>(gpwind_t);
        invtrans(nb_vordiv_fields, vorticity_spectra.data(), divergence_spectra.data(), gp_fields_t.data(), config);
        gp_transpose(grid().size(), 2, gp_fields_t.data(), gp_fields.data());
    }
    else {
        ATLAS_NOTIMPLEMENTED;
    }
}

void TransMP::invtrans_adj(const Field& gpfield, Field& spfield, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_adj(const FieldSet& gpfields, FieldSet& spfields, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_grad_adj(const Field& /*gradfield*/, Field& /*spfield*/, const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_grad_adj(const FieldSet& /*gradfields*/, FieldSet& /*spfields*/,
                                const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_vordiv2wind_adj(const Field& gpwind, Field& spvor, Field& spdiv,
                                       const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans(const int nb_scalar_fields, const double scalar_spectra[], double gp_fields[],
                       const eckit::Configuration&) const {
    invtrans_fields(interleaved(scalar_spectra, nb_scalar_fields, truncation_), {}, {},
                    contiguous(gp_fields, nb_scalar_fields).data());
}

void TransMP::invtrans(const int nb_vordiv_fields, const double vorticity_spectra[], const double divergence_spectra[],
                       double gp_fields[], const eckit::Configuration& config) const {
    invtrans(0, nullptr, nb_vordiv_fields, vorticity_spectra, divergence_spectra, gp_fields, config);
}

void TransMP::invtrans(const int nb_scalar_fields, const double scalar_spectra[], const int nb_vordiv_fields,
                       const double vorticity_spectra[], const double divergence_spectra[], double gp_fields[],
                       const eckit::Configuration&) const {
    invtrans_fields(interleaved(scalar_spectra, nb_scalar_fields, truncation_),
                    interleaved(vorticity_spectra, nb_vordiv_fields, truncation_),
                    interleaved(divergence_spectra, nb_vordiv_fields, truncation_),
                    contiguous(gp_fields, 2 * nb_vordiv_fields + nb_scalar_fields).data());
}

void TransMP::invtrans(const int nb_scalar_fields, const double* const scalar_spectra[], double* const gp_fields[],
                       const eckit::Configuration&) const {
    invtrans_fields(separate(scalar_spectra, nb_scalar_fields, truncation_), {}, {}, gp_fields);
}

void TransMP::invtrans(const int nb_scalar_fields, const double* const scalar_spectra[], const int nb_vordiv_fields,
                       const double* const vorticity_spectra[], const double* const divergence_spectra[],
                       double* const gp_fields[], const eckit::Configuration&) const {
    invtrans_fields(separate(scalar_spectra, nb_scalar_fields, truncation_),
                    separate(vorticity_spectra, nb_vordiv_fields, truncation_),
                    separate(divergence_spectra, nb_vordiv_fields, truncation_), gp_fields);
}

// --------------------------------------------------------------------------------------------------------------------

template <typename T>
std::vector<TransMP::SpectralField<T>> TransMP::interleaved(const T spectra[], int nb_fields, int truncation) {
    std::vector<SpectralField<T>> fields;
    for (int jfld = 0; jfld < nb_fields; jfld++) {
        fields.push_back({spectra + jfld, size_t(nb_fields), truncation});
    }
    return fields;
}

template <typename T>
std::vector<TransMP::SpectralField<T>> TransMP::separate(const T* const spectra[], int nb_fields, int truncation) {
    std::vector<SpectralField<T>> fields;
    for (int jfld = 0; jfld < nb_fields; jfld++) {
        fields.push_back({spectra[jfld], 1, truncation});
    }
    return fields;
}

// grid-point fields one after the other in one array (the IFS-style API)
template <typename T>
std::vector<T*> TransMP::contiguous(T gp_fields[], int nb_fields) const {
    std::vector<T*> fields;
    for (int jfld = 0; jfld < nb_fields; jfld++) {
        fields.push_back(gp_fields + size_t(jfld) * size_t(grid_.size()));
    }
    return fields;
}

// --------------------------------------------------------------------------------------------------------------------

template <typename IOValue>
void TransMP::invtrans_structured_dispatch(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                                           IOValue* const gp_fields[]) const {
    if (precision_ == Precision::fp32) {
        invtrans_structured<float>(spectra, nb_wind_fields, gp_fields);
    }
    else {
        invtrans_structured<double>(spectra, nb_wind_fields, gp_fields);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// U, V of each pair (one array per field, up to truncation_ + 1) then scalars (as given, up to truncation_), in one
// transform, without copying the scalars or merging any fields
template <typename IOValue>
void TransMP::invtrans_fields(const std::vector<SpectralField<IOValue>>& scalars,
                              const std::vector<SpectralField<IOValue>>& vorticity,
                              const std::vector<SpectralField<IOValue>>& divergence,
                              IOValue* const gp_fields[]) const {
    ATLAS_ASSERT(vorticity.size() == divergence.size());
    const int nb_vordiv = int(vorticity.size());
    if (scalars.empty() && nb_vordiv == 0) {
        return;
    }
    ATLAS_TRACE("TransMP::invtrans");

    const size_t size_uv = 2 * legendre_size(truncation_ + 1);
    PooledBuffer<IOValue> UV(2 * size_t(nb_vordiv) * size_uv);  // U of each pair, then V of each pair
    std::vector<SpectralField<IOValue>> fields;
    if (nb_vordiv > 0) {
        ATLAS_TRACE("vordiv to UV");
        for (int i = 0; i < nb_vordiv; i++) {
            vordiv_to_UV(vorticity[i], divergence[i], UV.data() + size_uv * size_t(i),
                         UV.data() + size_uv * size_t(nb_vordiv + i));
        }
        for (int i = 0; i < 2 * nb_vordiv; i++) {
            fields.push_back({UV.data() + size_uv * size_t(i), 1, truncation_ + 1});
        }
    }
    fields.insert(fields.end(), scalars.begin(), scalars.end());

    if (StructuredGrid(grid_) && not grid_.projection()) {
        invtrans_structured_dispatch(fields, 2 * nb_vordiv, gp_fields);
    }
    else {
        invtrans_unstructured(fields, 2 * nb_vordiv, gp_fields);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Spectral U = u cos(lat), V = v cos(lat) from vorticity and divergence of one pair (Temperton 1991, eq. 2.12 and
// 2.13), with the coefficients formed as in VorDivToUVLocal (so with identical results), but reading the input
// directly (up to truncation_, any stride) instead of zero-extended copies, without per-wavenumber workspaces.
// U and V are up to truncation_ + 1: one more total wavenumber than vorticity/divergence.
template <typename SpValue, typename UVValue>
void TransMP::vordiv_to_UV(const SpectralField<SpValue>& vorticity, const SpectralField<SpValue>& divergence,
                           UVValue U[], UVValue V[]) const {
    const int T       = vorticity.truncation;  // input
    const int Tuv     = truncation_ + 1;       // output
    const double* eps = vordiv_epsilon_.data();
    const double* lap = vordiv_laplacian_inverse_.data();
    ATLAS_ASSERT(divergence.truncation == T && T < Tuv);

    // input coefficient (m, n, real/imaginary), zero outside the stored range
    auto in = [T](const SpectralField<SpValue>& f, int m, int n, int imag) {
        return m <= n && n <= T
                   ? static_cast<double>(f[2 * (size_t((2 * T + 3 - m) * m / 2) + size_t(n - m)) + size_t(imag)])
                   : 0.;
    };

    const double za_r = 1. / util::Earth::radius();
    for (int m = 0; m <= Tuv; m++) {
        const double* eps_m = eps + (2 * Tuv - m + 5) * m / 2;  // indexed by n (from n = m)
        auto epsilon        = [eps_m, m](int n) { return n < m ? 0. : eps_m[n]; };
        auto laplacian_inv  = [lap](int n) { return n < 0 ? 0. : lap[n]; };
        const size_t first  = 2 * size_t((2 * Tuv + 3 - m) * m / 2);

        for (int n = m; n <= Tuv; n++) {
            const double psiM1 = double(n - 1) * epsilon(n) * laplacian_inv(n - 1);
            const double psiP1 = double(n + 2) * epsilon(n + 1) * laplacian_inv(n + 1);
            const size_t k     = first + 2 * size_t(n - m);

            if (m == 0) {
                U[k] = static_cast<UVValue>((+psiM1 * in(vorticity, m, n - 1, 0) - psiP1 * in(vorticity, m, n + 1, 0)) *
                                            za_r);
                V[k] = static_cast<UVValue>(
                    (-psiM1 * in(divergence, m, n - 1, 0) + psiP1 * in(divergence, m, n + 1, 0)) * za_r);
                U[k + 1] = 0;
                V[k + 1] = 0;
                continue;
            }

            const double chiIm = m * laplacian_inv(n);
            U[k]     = static_cast<UVValue>((-chiIm * in(divergence, m, n, 1) + psiM1 * in(vorticity, m, n - 1, 0) -
                                             psiP1 * in(vorticity, m, n + 1, 0)) *
                                            za_r);
            U[k + 1] = static_cast<UVValue>((+chiIm * in(divergence, m, n, 0) + psiM1 * in(vorticity, m, n - 1, 1) -
                                             psiP1 * in(vorticity, m, n + 1, 1)) *
                                            za_r);
            V[k]     = static_cast<UVValue>((-chiIm * in(vorticity, m, n, 1) - psiM1 * in(divergence, m, n - 1, 0) +
                                             psiP1 * in(divergence, m, n + 1, 0)) *
                                            za_r);
            V[k + 1] = static_cast<UVValue>((+chiIm * in(vorticity, m, n, 0) - psiM1 * in(divergence, m, n - 1, 1) +
                                             psiP1 * in(divergence, m, n + 1, 1)) *
                                            za_r);
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

template <>
const double* TransMP::legendre_sym<double>() const {
    return legendre_sym_;
}

template <>
const double* TransMP::legendre_asym<double>() const {
    return legendre_asym_;
}

template <>
const float* TransMP::legendre_sym<float>() const {
    return legendre_sym_fp32_;
}

template <>
const float* TransMP::legendre_asym<float>() const {
    return legendre_asym_fp32_;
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
void TransMP::cut_negligible_latitudes(const Value* sym, const Value* asym, const double cutoff) {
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
            return below(sym + legendre_sym_begin_[jm] + size_t(jlat) * nsym, nsym) &&
                   below(asym + legendre_asym_begin_[jm] + size_t(jlat) * nasym, nasym);
        };

        const idx_t first = nlat0_[jm];
        while (nlat0_[jm] < nlatsLegReduced_ && negligible(nlat0_[jm])) {
            nlat0_[jm]++;
        }
        total += size_t(std::max<idx_t>(nlatsLegReduced_ - first, 0)) * (nsym + nasym);
        skipped += size_t(nlat0_[jm] - first) * (nsym + nasym);
    }
    Log::debug() << "TransMP: Legendre polynomials below " << (cutoff > 0. ? std::to_string(cutoff) : "default")
                 << " threshold skipped: " << (total ? 100. * double(skipped) / double(total) : 0.) << "%" << std::endl;
}

// --------------------------------------------------------------------------------------------------------------------

// as cut_negligible_latitudes, on the fly: the first non-negligible latitude per m found by bisection (the
// polynomials of m grow away from the pole, up to the first non-negligible latitude)
void TransMP::otf_cut_negligible_latitudes(const double cutoff, const double u) {
    if (cutoff == 0.) {
        return;
    }
    ATLAS_TRACE("Legendre negligible latitudes (on-the-fly)");
    const double noise = 10. * (truncation_ + 1) * std::numeric_limits<double>::epsilon() / 2.;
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
        idx_t hi = nlatsLegReduced_;
        while (lo < hi) {
            const idx_t mid = lo + (hi - lo) / 2;
            if (negligible(mid)) {
                lo = mid + 1;
            }
            else {
                hi = mid;
            }
        }
        nlat0_[jm] = lo;
    }
}

// the Legendre products on the fly multiplied by BLAS (in tiles of latitudes), rather than fused (fp64 products): from
// otf_blas_rows_ rows if BLAS multiplies in fp64, half as many in fp32 (twice the rate; AMD Rome, T1279: BLAS 1.1x
// fused at 8 and 12 rows)
bool TransMP::otf_blas(const int nrows, const bool fp32) const {
    return ATLAS_HAVE_BLAS && nrows >= (fp32 ? otf_blas_rows_ / 2 : otf_blas_rows_);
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
void TransMP::invtrans_legendre(const int nlats, const std::vector<SpectralField<SpValue>>& spectra,
                                Value scl_fourier[]) const {
    const int nb_fields = int(spectra.size());

    // the kernel for products of few rows (memory-bound), BLAS GEMM for more (compute-bound); without BLAS the kernel
    // (AVX2, 64 rows: 1.2x BLAS, the eckit dense backends 1.0-2.8x)
    const bool kernel = matrix_multiply_ == MatrixMultiply::builtin_kernel || not ATLAS_HAVE_BLAS ||
                        (matrix_multiply_ == MatrixMultiply::automatic && 2 * nb_fields <= legendre_kernel_rows_max());
    const std::string gemm = kernel ? "builtin-kernel" : "blas";
    Log::debug() << "TransMP::invtrans_legendre: Legendre products with \"" << gemm << "\" using "
                 << nlatsLegReduced_ - nlat0_[0] << " latitudes out of " << nlatsGlobal_ / 2 << std::endl;
    ATLAS_TRACE("Inverse Legendre Transform (matrix_multiply=" + gemm + ")");

    // per m: hemisphere latitudes (closest to the equator) where m is not negligible (reduced grid truncation),
    // numbers of symmetric/antisymmetric total wavenumbers (nasym >= 1 as m <= truncation_), and of rows (real and
    // imaginary parts per field, m = 0 is real)
    auto nlats_m = [this](int jm) { return nlatsLegReduced_ - nlat0_[jm]; };
    auto nsym_m  = [this](int jm) { return num_n(truncation_ + 1, jm, true); };
    auto nasym_m = [this](int jm) { return num_n(truncation_ + 1, jm, false); };
    auto nrows_m = [nb_fields](int jm) { return nb_fields * (jm > 0 ? 2 : 1); };

    // split, in descending n as the Legendre polynomials (see compute_legendre_polynomials); as "local", the
    // coefficients are zero beyond the data truncation, and for m = truncation
    // (each field stored up to its own truncation)
    auto split = [&](int jm, Value* sym, Value* asym) {
        const int n_imag = jm > 0 ? 2 : 1;
        for (int jn = truncation_ + 1; jn >= jm; jn--) {
            Value*& out = (jn - jm) % 2 == 0 ? sym : asym;
            for (int imag = 0; imag < n_imag; imag++) {
                for (const auto& field : spectra) {
                    const int T = field.truncation;
                    *out++ = jn > T || jm >= T
                                 ? Value(0)
                                 : static_cast<Value>(
                                       field[2 * (size_t((2 * T + 3 - jm) * jm / 2) + size_t(jn - jm)) + size_t(imag)]);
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
                        scl_fourier[posMethod(jfld, imag, jlat_out(jlat), jm, nb_fields, nlats)] =
                            col >= 0 && imag < n_imag ? fourier_sym[k] + sign * fourier_asym[k] : Value(0);
                    }
                }
            }
        };
        hemisphere(nlatsNH_, Value(1), [](int jlat) { return jlat; });
        hemisphere(nlatsSH_, Value(-1), [nlats](int jlat) { return nlats - jlat - 1; });
    };

    // Legendre polynomials (total wavenumbers by latitudes) of m, from its first non-negligible latitude
    auto polynomials_sym = [this](int jm) {
        return legendre_sym_begin_[jm] + nlat0_[jm] * num_n(truncation_ + 1, jm, true);
    };
    auto polynomials_asym = [this](int jm) {
        return legendre_asym_begin_[jm] + nlat0_[jm] * num_n(truncation_ + 1, jm, false);
    };

    // workspace for all m: m = 0 has the most total wavenumbers and latitudes, and two rows per field at most
    int nlats_max = 0;
    for (int jm = 0; jm <= truncation_; jm++) {
        nlats_max = std::max<int>(nlats_max, nlats_m(jm));
    }
    const size_t nrows_max = 2 * size_t(nb_fields);
    PooledBuffer<Value> spectra_sym(nrows_max * nsym_m(0));
    PooledBuffer<Value> spectra_asym(nrows_max * nasym_m(0));
    PooledBuffer<Value> fourier_sym(nrows_max * size_t(nlats_max));
    PooledBuffer<Value> fourier_asym(nrows_max * size_t(nlats_max));
    PooledBuffer<Value> spectra_transposed(kernel ? nrows_max * nsym_m(0) : 0);

    auto legendre_gemm = [&](const Value* A, const Value* B, Value* C, int m, size_t k, int n) {
        if (kernel) {
            legendre_kernel(A, B, C, m, k, n, spectra_transposed.data());
            return;
        }
#if ATLAS_HAVE_BLAS
        blas_gemm(A, B, C, m, k, n);
#endif
    };

    // on the fly: the polynomials generated as multiplied, fused (few rows), or in tiles of latitudes multiplied by
    // BLAS (many rows)
    const bool otf_blas = legendre_otf_ && this->otf_blas(int(nrows_max), std::is_same_v<Value, float>);
    const int tile      = otf_tile_;
    const size_t ldt    = size_t(tile + 15) / 16 * 16;
    PooledBuffer<Value> tile_sym(otf_blas ? ldt * nsym_m(0) : 0);
    PooledBuffer<Value> tile_asym(otf_blas ? ldt * nasym_m(0) : 0);
    PooledBuffer<double> otf_work(legendre_otf_ && not otf_blas ? otf_->workspace_size(int(nrows_max)) : 0);

    for (int jm = 0; jm <= truncation_; jm++) {
        if (const int n = nlats_m(jm); n > 0 && legendre_otf_) {
            split(jm, spectra_sym.data(), spectra_asym.data());
            const int nrows = nrows_m(jm);
            if (not otf_blas) {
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
        else if (n > 0) {
            split(jm, spectra_sym.data(), spectra_asym.data());

            // Fourier coefficients (rows) at latitudes (columns), from the spectra (rows) at total wavenumbers
            // (columns) times the Legendre polynomials (total wavenumbers by latitudes)
            legendre_gemm(spectra_sym.data(), legendre_sym<Value>() + polynomials_sym(jm), fourier_sym.data(),
                          nrows_m(jm), nsym_m(jm), n);
            legendre_gemm(spectra_asym.data(), legendre_asym<Value>() + polynomials_asym(jm), fourier_asym.data(),
                          nrows_m(jm), nasym_m(jm), n);
        }
        merge(jm, fourier_sym.data(), fourier_asym.data());
    }
}

// --------------------------------------------------------------------------------------------------------------------

template <typename Value, typename GpValue>
void TransMP::invtrans_fourier_regular(const int nlats, const int nlons, const int nb_fields, const Value scl_fourier[],
                                       GpValue* const gp_fields[]) const {
    if (useFFT_) {
        ATLAS_TRACE("Inverse Fourier Transform (" + fft_->type() + ", RegularGrid)");
        // scratch per call (pooled), so concurrent transforms do not share it
        const int num_complex = (nlonsMaxGlobal_ / 2) + 1;
        PooledBuffer<std::complex<double>> in(size_t(nlats) * size_t(num_complex));
        PooledBuffer<double> out(size_t(nlats) * size_t(nlonsMaxGlobal_));
        for (int jfld = 0; jfld < nb_fields; jfld++) {
            for (int jlat = 0; jlat < nlats; jlat++) {
                fourier_coefficients(scl_fourier + posMethod(jfld, 0, jlat, 0, nb_fields, nlats),
                                     posMethod(0, 0, 0, 1, nb_fields, nlats), nlonsMaxGlobal_, truncation_,
                                     in.data() + size_t(jlat) * size_t(num_complex));
            }
            fft_->inverse_c2r_many(nlats, nlonsMaxGlobal_, in.data(), out.data());

            // global longitudes from jlonMin_, wrapping around
            GpValue* gp = gp_fields[jfld];
            for (int jlat = 0; jlat < nlats; jlat++) {
                const double* row = out.data() + size_t(nlonsMaxGlobal_) * size_t(jlat);
                for (int jlon = 0, j = jlonMin_[0]; jlon < nlons; jlon++, j++) {
                    *gp++ = static_cast<GpValue>(row[j < nlonsMaxGlobal_ ? j : j - nlonsMaxGlobal_]);
                }
            }
        }
    }
    else {
        ATLAS_TRACE("Inverse Fourier Transform (NoFFT)");
        // The DFT matrix fourier_ is fp64 (regional grids, not performance-critical): products in fp64 of the
        // Fourier coefficients (rows: real/imaginary of m = 0..truncation; columns: latitudes then fields), fields
        // contiguous, then copied to the fields
        const size_t nrows      = size_t(truncation_ + 1) * 2;
        const size_t size_field = size_t(nlons) * size_t(nlats);
        PooledBuffer<double> scl_fourier_fp64(nrows * size_t(nb_fields) * size_t(nlats));
        PooledBuffer<double> gp_fp64(size_field * size_t(nb_fields));
        for (int jfld = 0, col = 0; jfld < nb_fields; jfld++) {
            for (int jlat = 0; jlat < nlats; jlat++, col++) {
                for (int jm = 0; jm <= truncation_; jm++) {
                    for (int imag = 0; imag < 2; imag++) {
                        scl_fourier_fp64[size_t(imag + 2 * jm) + nrows * size_t(col)] =
                            scl_fourier[posMethod(jfld, imag, jlat, jm, nb_fields, nlats)];
                    }
                }
            }
        }

        matrix_multiply(fourier_, scl_fourier_fp64.data(), gp_fp64.data(), nlons, (truncation_ + 1) * 2,
                        nb_fields * nlats, linalg::dense::Backend{});

        for (int jfld = 0; jfld < nb_fields; jfld++) {
            const double* gp = gp_fp64.data() + size_field * size_t(jfld);
            std::copy(gp, gp + size_field, gp_fields[jfld]);
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Reduced grids: one FFT per field and latitude, their inputs gathered for a block of consecutive latitudes and all
// fields at a time: per m, the latitudes of a block are contiguous (per field), so the coefficients (m-slowest, as the
// Legendre transform writes them) are read in runs of block x 16 bytes rather than 16 bytes 2 x nlats x nb_fields
// apart (each its own cache line and page: on x86 that gather took over the FFTs for many fields); the block's FFT
// inputs, rows per latitude and field, are written sequentially in m, and stay in cache for the FFTs that follow
template <typename Value, typename GpValue>
void TransMP::invtrans_fourier_reduced(const int nlats, const StructuredGrid& g, const int nb_fields,
                                       const Value scl_fourier[], GpValue* const gp_fields[]) const {
    if (not useFFT_) {
        throw_NotImplemented("Using dgemm in Fourier transform for reduced grids is extremely slow.", Here());
    }
    ATLAS_TRACE("Inverse Fourier Transform (" + fft_->type() + ", ReducedGrid)");

    std::vector<size_t> offset(size_t(nlats) + 1, 0);  // of each latitude in the grid-point fields
    int num_complex_max = 0;
    for (int jlat = 0; jlat < nlats; ++jlat) {
        offset[jlat + 1] = offset[jlat] + size_t(g.nx(jlat));
        num_complex_max  = std::max(num_complex_max, int(nlonsGlobal_[jlat]) / 2 + 1);
    }

    // rows of 64-byte multiples (all aligned as the arrays the FFTs were planned with); blocks of up to ~4 MiB
    using Complex     = std::complex<double>;
    const size_t row  = (size_t(num_complex_max) + 3) / 4 * 4;
    const int block   = std::clamp(int((size_t(4) << 20) / (size_t(nb_fields) * row * sizeof(Complex))), 1, 16);
    const size_t step = posMethod(0, 0, 0, 1, nb_fields, nlats);  // between consecutive m
    PooledBuffer<Complex> in(size_t(block) * size_t(nb_fields) * row);  // scratch per call (pooled)
    PooledBuffer<double> out(nlonsMaxGlobal_);

    for (int jlat0 = 0; jlat0 < nlats; jlat0 += block) {
        const int nb = std::min(block, nlats - jlat0);
        auto row_of  = [&](int l, int jfld) { return in.data() + (size_t(l) * size_t(nb_fields) + size_t(jfld)) * row; };

        // gather: per m, the block's latitudes (contiguous) of each field; coefficients beyond a latitude's FFT size
        // (n / 2 + 1, near the poles) are not used, those up to it beyond the truncation are zero
        int ncopy_max = 0;
        for (int l = 0; l < nb; ++l) {
            ncopy_max = std::max(ncopy_max, std::min(int(nlonsGlobal_[jlat0 + l]) / 2 + 1, truncation_ + 1));
        }
        for (int jm = 0; jm < ncopy_max; ++jm) {
            for (int jfld = 0; jfld < nb_fields; ++jfld) {
                const Value* f = scl_fourier + posMethod(jfld, 0, jlat0, 0, nb_fields, nlats) + step * size_t(jm);
                for (int l = 0; l < nb; ++l) {
                    row_of(l, jfld)[jm] = {static_cast<double>(f[2 * l]), static_cast<double>(f[2 * l + 1])};
                }
            }
        }

        for (int l = 0; l < nb; ++l) {
            const int jlat        = jlat0 + l;
            const int n           = nlonsGlobal_[jlat];
            const int num_complex = n / 2 + 1;
            const int ncopy       = std::min(num_complex, truncation_ + 1);
            const int nx          = g.nx(jlat);
            for (int jfld = 0; jfld < nb_fields; ++jfld) {
                Complex* coeffs = row_of(l, jfld);
                std::fill(coeffs + ncopy, coeffs + num_complex, Complex{0., 0.});
                fft_->inverse_c2r(n, coeffs, out.data());

                // global longitudes from jlonMin_, wrapping around
                GpValue* gp = gp_fields[jfld] + offset[jlat];
                for (int jlon = 0, j = jlonMin_[jlat]; jlon < nx; jlon++, j++) {
                    gp[jlon] = static_cast<GpValue>(out[j < n ? j : j - n]);
                }
            }
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

template <typename Value, typename IOValue>
void TransMP::invtrans_structured(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                                  IOValue* const gp_fields[]) const {
    const int nb_fields = int(spectra.size());
    ATLAS_TRACE("invtrans_uv structured");
    StructuredGrid g(grid_);
    const int nlats = g.ny();
    const int nlons = g.nxmax();

    // Fourier coefficients, fully written by the Legendre transform
    PooledBuffer<Value> scl_fourier(size_t(nb_fields) * 2 * size_t(nlats) * size_t(truncation_ + 1));

    invtrans_legendre(nlats, spectra, scl_fourier.data());

    if (RegularGrid(gridGlobal_)) {
        invtrans_fourier_regular(nlats, nlons, nb_fields, scl_fourier.data(), gp_fields);
    }
    else {
        invtrans_fourier_reduced(nlats, g, nb_fields, scl_fourier.data(), gp_fields);
    }

    // u, v from U = u cos(lat), V = v cos(lat)
    if (nb_wind_fields > 0) {
        ATLAS_TRACE("compute u,v from U,V");
        std::vector<IOValue> coslatinvs(nlats);
        for (idx_t j = 0; j < nlats; ++j) {
            const double lat = std::clamp(g.y(j), -latPole, latPole);
            coslatinvs[j]    = static_cast<IOValue>(1. / std::cos(lat * util::Constants::degreesToRadians()));
        }
        for (idx_t jfld = 0; jfld < nb_wind_fields; jfld++) {
            IOValue* gp = gp_fields[jfld];
            for (idx_t jlat = 0; jlat < nlats; jlat++) {
                for (idx_t jlon = 0, nx = g.nx(jlat); jlon < nx; jlon++) {
                    *gp++ *= coslatinvs[jlat];
                }
            }
        }

        // Pole rows (unless pole_winds is "shifted"): the limit of U/cos(lat) (U vanishes there) instead of the division
        // at latPole, which amplifies the rounding errors of U by 1/cos(latPole) ~ 6e8 (meaningless winds in fp32).
        // Only m = 1 contributes to the limit: P_n^1(sin(lat)) / cos(lat) -> L_n = sqrt((2n + 1) n (n + 1)) / 2 at the
        // north pole, (-1)^(n + 1) L_n at the south pole, so with the Fourier convention of the transform
        // u = 2 (A_r cos(lon) - A_i sin(lon)), A = sum_n U_n^1 L_n: a sum of T terms, in the working precision. The
        // values differ along the row as the local east/north directions turn with longitude.
        size_t offset = 0;
        for (idx_t jlat = 0; jlat < nlats && pole_winds_analytical_; offset += size_t(g.nx(jlat)), jlat++) {
            const double y = g.y(jlat);
            if (std::abs(y) != 90.) {
                continue;
            }
            for (idx_t jfld = 0; jfld < nb_wind_fields; jfld++) {
                const auto& field = spectra[jfld];
                const int T       = field.truncation;
                Value a_r         = 0;
                Value a_i         = 0;
                for (int n = 1; n <= T; n++) {
                    const double sign = y < 0. && n % 2 == 0 ? -1. : 1.;
                    const auto L      = static_cast<Value>(sign * std::sqrt((2. * n + 1.) * n * (n + 1.)) / 2.);
                    const size_t k    = 2 * size_t(T + 1 + n - 1);  // (m = 1, n), real part
                    a_r += static_cast<Value>(field[k]) * L;
                    a_i += static_cast<Value>(field[k + 1]) * L;
                }
                IOValue* gp = gp_fields[jfld] + offset;
                for (idx_t jlon = 0, nx = g.nx(jlat); jlon < nx; jlon++) {
                    const double lon = g.x(jlon, jlat) * util::Constants::degreesToRadians();
                    gp[jlon] = static_cast<IOValue>(2 * (a_r * Value(std::cos(lon)) - a_i * Value(std::sin(lon))));
                }
            }
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Unstructured grids (as "local"): per point, the Legendre polynomials at its latitude (precomputed, or computed in
// turn), the Fourier coefficients of each field and their sum at its longitude, in fp64; winds are U, V / cos(lat)
template <typename IOValue>
void TransMP::invtrans_unstructured(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                                    IOValue* const gp_fields[]) const {
    ATLAS_TRACE("invtrans_unstructured");
    if (not precompute_ && warning()) {
        Log::warning() << "WARNING: Spectral transforms could take a long time (unstructured grid approach). Results "
                          "may contain aliasing errors."
                       << std::endl;
    }

    const int trc     = truncation_ + 1;  // of the polynomials
    const size_t size = legendre_size(trc);
    LegendrePolynomialsWorkspace workspace(trc);
    std::vector<double> legendre(precompute_ ? 0 : size);
    std::vector<double> cos_m(size_t(trc + 1));
    std::vector<double> sin_m(size_t(trc + 1));

    size_t ip = 0;
    for (const PointLonLat p : grid_.lonlat()) {
        const double lon = p.lon() * util::Constants::degreesToRadians();
        const double lat = p.lat() * util::Constants::degreesToRadians();
        const double* P  = precompute_ ? unstructured_legendre_.data() + size * ip : legendre.data();
        if (not precompute_) {
            compute_legendre_polynomials_lat(lat, legendre.data(), workspace);
        }
        for (int m = 0; m <= trc; m++) {
            cos_m[m] = std::cos(m * lon);
            sin_m[m] = std::sin(m * lon);
        }

        for (size_t jfld = 0; jfld < spectra.size(); jfld++) {
            const auto& field = spectra[jfld];
            const int T       = field.truncation;
            double value      = 0.;
            for (int m = 0; m <= T; m++) {
                const double* Pm = P + size_t((2 * trc + 3 - m) * m / 2) - size_t(m);  // indexed by n
                const size_t k0  = size_t((2 * T + 3 - m) * m / 2) - size_t(m);     // of (m, n) in the field
                double re        = 0.;
                double im        = 0.;
                for (int n = m; n <= T; n++) {
                    re += static_cast<double>(field[2 * (k0 + size_t(n))]) * Pm[n];
                    im += static_cast<double>(field[2 * (k0 + size_t(n)) + 1]) * Pm[n];
                }
                value += m == 0 ? re : 2. * (re * cos_m[m] - im * sin_m[m]);
            }
            gp_fields[jfld][ip] = static_cast<IOValue>(int(jfld) < nb_wind_fields ? value / std::cos(lat) : value);
        }
        ++ip;
    }
}

// --------------------------------------------------------------------------------------------------------------------

// the Field versions of dirtrans: as invtrans', over the array versions (rank-1 fields; halo points, if any, appended)
void TransMP::dirtrans(const Field& gpfield, Field& spfield, const eckit::Configuration& config) const {
    ATLAS_ASSERT(gpfield.rank() == 1, "Only rank-1 fields supported at the moment");
    ATLAS_ASSERT(spfield.rank() == 1, "Only rank-1 fields supported at the moment");
    const auto gp_field = array::make_view<double, 1>(gpfield);
    auto scalar_spectra = array::make_view<double, 1>(spfield);
    ATLAS_ASSERT(gp_field.shape(0) >= grid().size());
    ATLAS_ASSERT(size_t(scalar_spectra.size()) == 2 * legendre_size(truncation_));
    dirtrans(1, gp_field.data(), scalar_spectra.data(), config);
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans(const FieldSet& gpfields, FieldSet& spfields, const eckit::Configuration& config) const {
    ATLAS_ASSERT(spfields.size() == gpfields.size());
    for (idx_t f = 0; f < gpfields.size(); ++f) {
        dirtrans(gpfields[f], spfields[f], config);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// as invtrans_vordiv2wind: rank-1 spectra and wind (2, points) or (points, 2), or rank-2 spectra (coefficients,
// levels) and wind (points, levels, 2); the array version takes winds (component, level, point)
void TransMP::dirtrans_wind2vordiv(const Field& gpwind, Field& spvor, Field& spdiv,
                                   const eckit::Configuration& config) const {
    ATLAS_ASSERT(spvor.rank() == spdiv.rank(), "Vorticity and divergence ranks must match");
    ATLAS_ASSERT(spvor.shape() == spdiv.shape(), "Vorticity and divergence shapes must match");
    ATLAS_ASSERT(spvor.rank() == 1 || spvor.rank() == 2, "Only rank-1 and rank-2 spectral fields are supported");
    const int nb_vordiv_fields = spvor.rank() == 2 ? static_cast<int>(spvor.shape(1)) : 1;
    const idx_t nb_grid_points = grid().size();
    ATLAS_ASSERT(size_t(spvor.size()) == 2 * legendre_size(truncation_) * size_t(nb_vordiv_fields));
    double* vorticity_spectra  = spvor.array().data<double>();
    double* divergence_spectra = spdiv.array().data<double>();

    const size_t wind_size = 2 * size_t(nb_vordiv_fields) * size_t(nb_grid_points);
    PooledBuffer<double> wind(wind_size);
    if (spvor.rank() == 2) {
        ATLAS_ASSERT(gpwind.rank() == 3, "Rank-2 spectral fields require a rank-3 wind field");
        ATLAS_ASSERT(gpwind.shape(0) == nb_grid_points, "Wind horizontal dimension must match the grid size");
        ATLAS_ASSERT(gpwind.shape(1) == nb_vordiv_fields, "Wind levels must match the spectral fields");
        ATLAS_ASSERT(gpwind.shape(2) == 2, "Wind field must have two components");
        const auto gp = array::make_view<double, 3>(gpwind);
        for (idx_t point = 0; point < nb_grid_points; ++point) {
            for (idx_t level = 0; level < nb_vordiv_fields; ++level) {
                for (idx_t c = 0; c < 2; ++c) {
                    wind[size_t((c * nb_vordiv_fields + level) * nb_grid_points + point)] = gp(point, level, c);
                }
            }
        }
    }
    else {
        ATLAS_ASSERT(gpwind.rank() == 2, "Rank-1 spectral fields require a rank-2 wind field");
        const auto gp = array::make_view<double, 2>(gpwind);
        if (gp.shape(0) == 2 && gp.shape(1) == nb_grid_points) {
            std::copy(gp.data(), gp.data() + wind_size, wind.data());
        }
        else if (gp.shape(0) == nb_grid_points && gp.shape(1) == 2) {
            for (idx_t point = 0; point < nb_grid_points; ++point) {
                wind[size_t(point)]                  = gp(point, 0);
                wind[size_t(nb_grid_points + point)] = gp(point, 1);
            }
        }
        else {
            ATLAS_NOTIMPLEMENTED;
        }
    }
    dirtrans(nb_vordiv_fields, wind.data(), vorticity_spectra, divergence_spectra, config);
}


void TransMP::dirtrans_adj(const Field& spfield, Field& gpfield, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

void TransMP::dirtrans_adj(const FieldSet& spfields, FieldSet& gpfields, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

void TransMP::dirtrans_wind2vordiv_adj(const Field& spvor, const Field& spdiv, Field& gpwind,
                                       const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}


// --------------------------------------------------------------------------------------------------------------------

// --------------------------------------------------------------------------------------------------------------------
// Direct transforms, and the adjoint of the inverse transforms
//
// Direct (Gaussian quadrature, global grids): per latitude, the forward FFT (the Fourier coefficients F_m = X_m / n of
// the inverse's convention f = F_0 + 2 Re sum_m F_m e^(i m lon)); per zonal wavenumber m, the coefficients
//   s_n^m = sum_lat w_lat P_n^m(lat) F_m(lat)
// with the Gaussian weights w (sum 1, as the polynomials' normalisation: 0.5 * integral(P^2) = 1), both hemispheres
// from one product each: symmetric polynomials with w (F_north + F_south), antisymmetric with w (F_north - F_south).
// Adjoint (global or cropped grids): the transpose of each step of invtrans, in reverse: the grid points (zero
// elsewhere on the global latitudes) to the Fourier coefficients (forward FFT, 2 X_m for 0 < m < n / 2), and the
// same products without the weights.
// Winds: u / cos(lat), v / cos(lat) are transformed (to truncation_ + 1) as scalars, then (UV_to_vordiv)
//   vor_n^m = (i m V_n^m - n e_(n+1)^m U_(n+1)^m + (n + 1) e_n^m U_(n-1)^m) / a
//   div_n^m = (i m U_n^m + n e_(n+1)^m V_(n+1)^m - (n + 1) e_n^m V_(n-1)^m) / a
// (from (1 - mu^2) dP_n^m/dmu = -n e_(n+1)^m P_(n+1)^m + (n + 1) e_n^m P_(n-1)^m, integrating by parts): exact for
// band-limited winds, as each combination integrates a polynomial.
// --------------------------------------------------------------------------------------------------------------------

template <typename T>
std::vector<TransMP::SpectralOutput<T>> TransMP::interleaved_output(T spectra[], int nb_fields, int truncation) {
    std::vector<SpectralOutput<T>> fields;
    for (int jfld = 0; jfld < nb_fields; jfld++) {
        fields.push_back({spectra + jfld, size_t(nb_fields), truncation});
    }
    return fields;
}

template <typename T>
std::vector<TransMP::SpectralOutput<T>> TransMP::separate_output(T* const spectra[], int nb_fields, int truncation) {
    std::vector<SpectralOutput<T>> fields;
    for (int jfld = 0; jfld < nb_fields; jfld++) {
        fields.push_back({spectra[jfld], 1, truncation});
    }
    return fields;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans(const int nb_scalar_fields, const double* const gp_fields[], double* const scalar_spectra[],
                       const eckit::Configuration&) const {
    dirtrans_fields(nb_scalar_fields, 0, gp_fields, separate_output(scalar_spectra, nb_scalar_fields, truncation_), {},
                    {}, Direction::direct);
}

void TransMP::dirtrans(const int nb_scalar_fields, const int nb_vordiv_fields, const double* const gp_fields[],
                       double* const scalar_spectra[], double* const vorticity_spectra[],
                       double* const divergence_spectra[], const eckit::Configuration&) const {
    dirtrans_fields(nb_scalar_fields, nb_vordiv_fields, gp_fields,
                    separate_output(scalar_spectra, nb_scalar_fields, truncation_),
                    separate_output(vorticity_spectra, nb_vordiv_fields, truncation_),
                    separate_output(divergence_spectra, nb_vordiv_fields, truncation_), Direction::direct);
}

void TransMP::dirtrans(const int nb_fields, const double scalar_fields[], double scalar_spectra[],
                       const eckit::Configuration&) const {
    dirtrans_fields(nb_fields, 0, contiguous(scalar_fields, nb_fields).data(),
                    interleaved_output(scalar_spectra, nb_fields, truncation_), {}, {}, Direction::direct);
}

void TransMP::dirtrans(const int nb_fields, const double wind_fields[], double vorticity_spectra[],
                       double divergence_spectra[], const eckit::Configuration&) const {
    dirtrans_fields(0, nb_fields, contiguous(wind_fields, 2 * nb_fields).data(), {},
                    interleaved_output(vorticity_spectra, nb_fields, truncation_),
                    interleaved_output(divergence_spectra, nb_fields, truncation_), Direction::direct);
}

void TransMP::invtrans_adj(const int nb_scalar_fields, const double gp_fields[], double scalar_spectra[],
                           const eckit::Configuration&) const {
    dirtrans_fields(nb_scalar_fields, 0, contiguous(gp_fields, nb_scalar_fields).data(),
                    interleaved_output(scalar_spectra, nb_scalar_fields, truncation_), {}, {}, Direction::adjoint);
}

void TransMP::invtrans_adj(const int nb_vordiv_fields, const double gp_fields[], double vorticity_spectra[],
                           double divergence_spectra[], const eckit::Configuration&) const {
    dirtrans_fields(0, nb_vordiv_fields, contiguous(gp_fields, 2 * nb_vordiv_fields).data(), {},
                    interleaved_output(vorticity_spectra, nb_vordiv_fields, truncation_),
                    interleaved_output(divergence_spectra, nb_vordiv_fields, truncation_), Direction::adjoint);
}

void TransMP::invtrans_adj(const int nb_scalar_fields, const double gp_fields[], const int nb_vordiv_fields,
                           double vorticity_spectra[], double divergence_spectra[], double scalar_spectra[],
                           const eckit::Configuration&) const {
    dirtrans_fields(nb_scalar_fields, nb_vordiv_fields,
                    contiguous(gp_fields, 2 * nb_vordiv_fields + nb_scalar_fields).data(),
                    interleaved_output(scalar_spectra, nb_scalar_fields, truncation_),
                    interleaved_output(vorticity_spectra, nb_vordiv_fields, truncation_),
                    interleaved_output(divergence_spectra, nb_vordiv_fields, truncation_), Direction::adjoint);
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans_setup() const {
    std::call_once(dirtrans_once_, [this] {
        ATLAS_TRACE("TransMP: direct transforms setup");
        if (not(StructuredGrid(grid_) && not grid_.projection() && useFFT_ && gridGlobal_.domain().global())) {
            throw_NotImplemented(
                "TransMP: direct (and adjoint) transforms need a Gaussian grid, global or cropped from a global one, "
                "and an FFT",
                Here());
        }

        // Gaussian quadrature weights of the hemisphere latitudes (from the pole), normalised to sum 1/2
        StructuredGrid gs(gridGlobal_);
        const idx_t N = gs.ny() / 2;
        std::vector<double> lats(static_cast<size_t>(N));
        std::vector<double> weights(static_cast<size_t>(N));
        bool gaussian = gs.ny() == 2 * N && N == nlatsLeg_;
        if (gaussian) {
            grid::spacing::gaussian::gaussian_quadrature_npole_equator(size_t(N), lats.data(), weights.data());
            for (idx_t j = 0; j < N && gaussian; ++j) {
                gaussian = std::abs(lats[j] - gs.y(j)) < 1.e-9 && std::abs(lats[j] + gs.y(gs.ny() - 1 - j)) < 1.e-9;
            }
        }
        if (not gaussian) {
            throw_NotImplemented("TransMP: direct (and adjoint) transforms need the latitudes of a Gaussian grid",
                                 Here());
        }
        const double sum = std::accumulate(weights.begin(), weights.end(), 0.);
        for (auto& w : weights) {
            w /= 2. * sum;
        }
        gaussian_weights_ = std::move(weights);
    });
}

const TransMP& TransMP::global_transform() const {
    std::call_once(global_once_, [this] {
        ATLAS_TRACE("TransMP: global transform (regional_dirtrans)");
        util::Config config(config_);
        config.set("write_legendre", "");
        config.set("write_fft", "");
        config.set("export_legendre", false);
        global_.reset(new TransMP(gridGlobal_, truncation_, config));
    });
    return *global_;
}

// --------------------------------------------------------------------------------------------------------------------

template <typename IOValue>
void TransMP::dirtrans_fields(const int nb_scalar_fields, const int nb_vordiv_fields, const IOValue* const gp_fields[],
                              const std::vector<SpectralOutput<IOValue>>& scalars,
                              const std::vector<SpectralOutput<IOValue>>& vorticity,
                              const std::vector<SpectralOutput<IOValue>>& divergence,
                              const Direction direction) const {
    ATLAS_ASSERT(int(scalars.size()) == nb_scalar_fields);
    ATLAS_ASSERT(int(vorticity.size()) == nb_vordiv_fields && int(divergence.size()) == nb_vordiv_fields);
    if (nb_scalar_fields == 0 && nb_vordiv_fields == 0) {
        return;
    }
    dirtrans_setup();

    // missing values (NaN) have no spectral representation (one would spread to every coefficient): refused, or
    // the other points fitted
    if (direction == Direction::direct) {
        const size_t N = size_t(grid_.size());
        for (int f = 0; f < 2 * nb_vordiv_fields + nb_scalar_fields; ++f) {
            const IOValue* g = gp_fields[f];
            if (std::any_of(g, g + N, [](IOValue v) { return std::isnan(v); })) {
                if (not missing_values_least_squares_) {
                    ATLAS_THROW_EXCEPTION("TransMP: dirtrans input field "
                                          << f << " has missing values (NaN), see option missing_values");
                }
                if (not grid_.domain().global() && regional_dirtrans_ != RegionalDirtrans::least_squares) {
                    ATLAS_THROW_EXCEPTION(
                        "TransMP: missing values (NaN) on a cropped grid need regional_dirtrans least_squares");
                }
                return dirtrans_least_squares(nb_scalar_fields, nb_vordiv_fields, gp_fields, scalars, vorticity,
                                              divergence, true);
            }
        }
    }

    if (direction == Direction::direct && not grid_.domain().global()) {
        switch (regional_dirtrans_) {
            case RegionalDirtrans::fill:
                return dirtrans_fill(nb_scalar_fields, nb_vordiv_fields, gp_fields, scalars, vorticity, divergence);
            case RegionalDirtrans::least_squares:
                return dirtrans_least_squares(nb_scalar_fields, nb_vordiv_fields, gp_fields, scalars, vorticity,
                                              divergence);
            default:
                ATLAS_THROW_EXCEPTION(
                    "TransMP: the direct transform of a cropped grid needs regional_dirtrans (fill or least_squares): "
                    "regional fields have no unique spherical harmonics");
        }
    }
    ATLAS_TRACE(direction == Direction::direct ? "TransMP::dirtrans" : "TransMP::invtrans_adj");

    // u, v of each pair to the spectra of u / cos(lat), v / cos(lat), then vorticity/divergence; scalars in place
    const int nb_vordiv  = nb_vordiv_fields;
    const size_t size_uv = 2 * legendre_size(truncation_ + 1);
    PooledBuffer<IOValue> UV(2 * size_t(nb_vordiv) * size_uv);  // of each pair's u, then of each pair's v
    std::vector<SpectralOutput<IOValue>> fields;
    for (int i = 0; i < 2 * nb_vordiv; i++) {
        fields.push_back({UV.data() + size_uv * size_t(i), 1, truncation_ + 1});
    }
    fields.insert(fields.end(), scalars.begin(), scalars.end());

    dirtrans_structured_dispatch(gp_fields, 2 * nb_vordiv, fields, direction);

    if (nb_vordiv > 0) {
        ATLAS_TRACE(direction == Direction::direct ? "UV to vordiv" : "vordiv to UV (adjoint)");
        for (int i = 0; i < nb_vordiv; i++) {
            const IOValue* U = UV.data() + size_uv * size_t(i);
            const IOValue* V = UV.data() + size_uv * size_t(nb_vordiv + i);
            if (direction == Direction::direct) {
                UV_to_vordiv(U, V, vorticity[i], divergence[i]);
            }
            else {
                vordiv_to_UV_adjoint(U, V, vorticity[i], divergence[i]);
            }
        }
    }
}

template <typename IOValue>
void TransMP::dirtrans_structured_dispatch(const IOValue* const gp_fields[], const int nb_wind_fields,
                                           const std::vector<SpectralOutput<IOValue>>& spectra,
                                           const Direction direction) const {
    if (precision_ == Precision::fp32) {
        if (dirtrans_accumulation_fp64_) {
            dirtrans_structured<float, double>(gp_fields, nb_wind_fields, spectra, direction);
        }
        else {
            dirtrans_structured<float, float>(gp_fields, nb_wind_fields, spectra, direction);
        }
    }
    else {
        dirtrans_structured<double, double>(gp_fields, nb_wind_fields, spectra, direction);
    }
}

template <typename Value, typename Acc, typename IOValue>
void TransMP::dirtrans_structured(const IOValue* const gp_fields[], const int nb_wind_fields,
                                  const std::vector<SpectralOutput<IOValue>>& spectra,
                                  const Direction direction) const {
    const int nb_fields = int(spectra.size());
    StructuredGrid g(grid_);
    const int nlats   = g.ny();
    const bool direct = direction == Direction::direct;

    // (direct) the mean of each field, in fp64: removed before the transform, added to its (0, 0) coefficient after
    std::vector<double> means(size_t(nb_fields), 0.);
    if (direct && dirtrans_remove_mean_) {
        ATLAS_TRACE("mean");
        for (int jfld = 0; jfld < nb_fields; jfld++) {
            const IOValue* gp = gp_fields[jfld];
            double mean       = 0.;
            for (int jlat = 0; jlat < nlats; jlat++) {
                const double scale =
                    jfld < nb_wind_fields ? 1. / std::cos(g.y(jlat) * util::Constants::degreesToRadians()) : 1.;
                double sum = 0.;
                for (idx_t jlon = 0, nx = g.nx(jlat); jlon < nx; jlon++) {
                    sum += static_cast<double>(*gp++);
                }
                mean += gaussian_weights_[jlat < nlats / 2 ? jlat : nlats - 1 - jlat] * scale * sum / double(g.nx(jlat));
            }
            means[jfld] = mean;
        }
    }

    // Fourier coefficients (zero beyond each latitude's wavenumbers)
    const size_t size = size_t(nb_fields) * 2 * size_t(nlats) * size_t(truncation_ + 1);
    PooledBuffer<Acc> scl_fourier(size);
    std::fill(scl_fourier.data(), scl_fourier.data() + size, Acc(0));

    dirtrans_fourier(nlats, g, nb_fields, nb_wind_fields, gp_fields, means, scl_fourier.data(), direction);
    dirtrans_legendre<Value>(nlats, scl_fourier.data(), spectra, direction);

    for (int jfld = 0; jfld < nb_fields && direct && dirtrans_remove_mean_; jfld++) {
        spectra[jfld][0] = static_cast<IOValue>(static_cast<double>(spectra[jfld][0]) + means[jfld]);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Grid points (u, v divided by cos(lat)) to Fourier coefficients, per latitude: placed in its global row (from
// jlonMin_, wrapping around; zero elsewhere on cropped grids), forward FFT, scaled (direct: 1 / n; adjoint: the
// transpose of the inverse FFT's real part, 2 for 0 < m < n / 2), up to the truncation and the latitude's n / 2.
// Reduced grids: the FFTs of a block of latitudes and all fields, scattered per m in runs of the block's latitudes (as
// invtrans_fourier_reduced gathers them)
template <typename Acc, typename GpValue>
void TransMP::dirtrans_fourier(const int nlats, const StructuredGrid& g, const int nb_fields, const int nb_wind_fields,
                               const GpValue* const gp_fields[], const std::vector<double>& means, Acc scl_fourier[],
                               const Direction direction) const {
    ATLAS_TRACE("Direct Fourier Transform (" + fft_->type() + ")");
    using Complex     = std::complex<double>;
    const bool direct = direction == Direction::direct;

    std::vector<double> coslatinvs(static_cast<size_t>(nlats));
    for (int jlat = 0; jlat < nlats; jlat++) {
        coslatinvs[jlat] = 1. / std::cos(g.y(jlat) * util::Constants::degreesToRadians());
    }

    // one row: the field's values at a latitude in its global row, less its mean
    auto place = [&](double* row, int n, int jlat, int jfld, const GpValue* gp) {
        const idx_t nx     = g.nx(jlat);
        const double scale = jfld < nb_wind_fields ? coslatinvs[jlat] : 1.;
        if (nx < n) {
            std::fill(row, row + n, 0.);
        }
        const idx_t j0 = jlonMin_[RegularGrid(gridGlobal_) ? 0 : jlat];
        for (idx_t jlon = 0, j = j0; jlon < nx; jlon++, j++) {
            row[j < n ? j : j - n] = static_cast<double>(gp[jlon]) * scale - means[jfld];
        }
    };

    // the coefficient of wavenumber m (imaginary part zero for m = 0 and n / 2, as the inverse FFT ignores it)
    auto store = [direct](Acc* dst, const Complex& c, int jm, int n) {
        const bool real   = jm == 0 || 2 * jm == n;
        const double scl  = direct ? 1. / double(n) : (real ? 1. : 2.);
        dst[0]            = static_cast<Acc>(c.real() * scl);
        dst[1]            = real ? Acc(0) : static_cast<Acc>(c.imag() * scl);
    };

    if (RegularGrid(gridGlobal_)) {
        const int n           = nlonsMaxGlobal_;
        const int num_complex = n / 2 + 1;
        const int ncopy       = std::min(num_complex, truncation_ + 1);
        PooledBuffer<double> in(size_t(nlats) * size_t(n));
        PooledBuffer<Complex> out(size_t(nlats) * size_t(num_complex));
        for (int jfld = 0; jfld < nb_fields; jfld++) {
            const GpValue* gp = gp_fields[jfld];
            for (int jlat = 0; jlat < nlats; gp += g.nx(jlat), jlat++) {
                place(in.data() + size_t(n) * size_t(jlat), n, jlat, jfld, gp);
            }
            fft_->forward_r2c_many(nlats, n, in.data(), out.data());
            for (int jm = 0; jm < ncopy; jm++) {
                for (int jlat = 0; jlat < nlats; jlat++) {
                    store(scl_fourier + posMethod(jfld, 0, jlat, jm, nb_fields, nlats),
                          out[size_t(num_complex) * size_t(jlat) + size_t(jm)], jm, n);
                }
            }
        }
        return;
    }

    std::vector<size_t> offset(size_t(nlats) + 1, 0);  // of each latitude in the grid-point fields
    int num_complex_max = 0;
    for (int jlat = 0; jlat < nlats; ++jlat) {
        offset[jlat + 1] = offset[jlat] + size_t(g.nx(jlat));
        num_complex_max  = std::max(num_complex_max, int(nlonsGlobal_[jlat]) / 2 + 1);
    }
    const size_t row  = (size_t(num_complex_max) + 3) / 4 * 4;
    const int block   = std::clamp(int((size_t(4) << 20) / (size_t(nb_fields) * row * sizeof(Complex))), 1, 16);
    const size_t step = posMethod(0, 0, 0, 1, nb_fields, nlats);  // between consecutive m
    PooledBuffer<Complex> out(size_t(block) * size_t(nb_fields) * row);  // scratch per call (pooled)
    PooledBuffer<double> in(nlonsMaxGlobal_);

    for (int jlat0 = 0; jlat0 < nlats; jlat0 += block) {
        const int nb = std::min(block, nlats - jlat0);
        auto row_of  = [&](int l, int jfld) { return out.data() + (size_t(l) * size_t(nb_fields) + size_t(jfld)) * row; };

        int ncopy_max = 0;
        for (int l = 0; l < nb; ++l) {
            const int jlat = jlat0 + l;
            const int n    = nlonsGlobal_[jlat];
            ncopy_max      = std::max(ncopy_max, std::min(n / 2 + 1, truncation_ + 1));
            for (int jfld = 0; jfld < nb_fields; ++jfld) {
                place(in.data(), n, jlat, jfld, gp_fields[jfld] + offset[jlat]);
                fft_->forward_r2c(n, in.data(), row_of(l, jfld));
            }
        }

        // scatter: per m, the block's latitudes (contiguous) of each field
        for (int jm = 0; jm < ncopy_max; ++jm) {
            for (int jfld = 0; jfld < nb_fields; ++jfld) {
                Acc* f = scl_fourier + posMethod(jfld, 0, jlat0, 0, nb_fields, nlats) + step * size_t(jm);
                for (int l = 0; l < nb; ++l) {
                    const int n = nlonsGlobal_[jlat0 + l];
                    if (jm < std::min(n / 2 + 1, truncation_ + 1)) {
                        store(f + 2 * l, row_of(l, jfld)[jm], jm, n);
                    }
                }
            }
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Direct (and adjoint) Legendre transform, per zonal wavenumber m: the hemispheres' Fourier coefficients combined
// (symmetric: north + south, antisymmetric: north - south; direct: weighted), multiplied by the transposed
// polynomials, and written to each field's coefficients (the inverse of invtrans_legendre's split; the adjoint of
// the inverse transform leaves the coefficients it ignores, m = truncation of scalars, zero)
template <typename Value, typename Acc, typename SpValue>
void TransMP::dirtrans_legendre(const int nlats, const Acc scl_fourier[],
                                const std::vector<SpectralOutput<SpValue>>& spectra, const Direction direction) const {
    const int nb_fields = int(spectra.size());
    const bool direct   = direction == Direction::direct;

    // the matrix multiplications, as invtrans_legendre's
    const bool kernel = matrix_multiply_ == MatrixMultiply::builtin_kernel || not ATLAS_HAVE_BLAS ||
                        (matrix_multiply_ == MatrixMultiply::automatic && 2 * nb_fields <= legendre_kernel_rows_max());
    const std::string gemm = kernel ? "builtin-kernel" : "blas";
    ATLAS_TRACE(std::string(direct ? "Direct" : "Adjoint") + " Legendre Transform (matrix_multiply=" + gemm + ")");

    auto nlats_m = [this](int jm) { return nlatsLegReduced_ - nlat0_[jm]; };
    auto nsym_m  = [this](int jm) { return num_n(truncation_ + 1, jm, true); };
    auto nasym_m = [this](int jm) { return num_n(truncation_ + 1, jm, false); };
    auto nrows_m = [nb_fields](int jm) { return nb_fields * (jm > 0 ? 2 : 1); };
    auto polynomials_sym = [this](int jm) {
        return legendre_sym_begin_[jm] + nlat0_[jm] * num_n(truncation_ + 1, jm, true);
    };
    auto polynomials_asym = [this](int jm) {
        return legendre_asym_begin_[jm] + nlat0_[jm] * num_n(truncation_ + 1, jm, false);
    };

    // coefficients not written below (beyond the transformed wavenumbers) are zero
    for (const auto& field : spectra) {
        for (size_t i = 0, n = 2 * legendre_size(size_t(field.truncation)); i < n; ++i) {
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
                const Acc w = direct ? static_cast<Acc>(gaussian_weights_[col + nlat0_[jm]]) : Acc(1);
                for (int jfld = 0; jfld < nb_fields; jfld++) {
                    for (int imag = 0; imag < n_imag; imag++) {
                        const size_t k = size_t(jfld + nb_fields * imag) + size_t(nrows) * size_t(col);
                        const Acc f    = w * scl_fourier[posMethod(jfld, imag, jlat_in(jlat), jm, nb_fields, nlats)];
                        fourier_sym[k] += f;
                        fourier_asym[k] += sign * f;
                    }
                }
            }
        };
        hemisphere(nlatsNH_, Acc(1), [](int jlat) { return jlat; });
        hemisphere(nlatsSH_, Acc(-1), [nlats](int jlat) { return nlats - jlat - 1; });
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
                    if (jn <= T && (direct ? jm <= T : jm < T)) {
                        field[2 * (size_t((2 * T + 3 - jm) * jm / 2) + size_t(jn - jm)) + size_t(imag)] =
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
    const size_t nrows_max = 2 * size_t(nb_fields);
    PooledBuffer<Acc> fourier_sym(nrows_max * size_t(nlats_max));
    PooledBuffer<Acc> fourier_asym(nrows_max * size_t(nlats_max));
    PooledBuffer<Acc> spectra_sym(nrows_max * nsym_m(0));
    PooledBuffer<Acc> spectra_asym(nrows_max * nasym_m(0));
    PooledBuffer<Acc> spectra_transposed(kernel ? nrows_max * nsym_m(0) : 0);
    // the polynomials converted (BLAS from an fp32 table, fp64 accumulation)
    const bool convert = not kernel && not std::is_same_v<Value, Acc>;
    PooledBuffer<Acc> polynomials(convert && not legendre_otf_ ? nsym_m(0) * size_t(nlats_max) : 0);

    // on the fly: the polynomials generated as multiplied, fused (few rows), or in tiles of latitudes (in Acc)
    // multiplied by BLAS, accumulated over tiles (many rows)
    const bool otf_blas = legendre_otf_ && this->otf_blas(int(nrows_max), std::is_same_v<Acc, float>);
    const int tile      = otf_tile_;
    const size_t ldt    = size_t(tile + 15) / 16 * 16;
    PooledBuffer<Acc> tile_sym(otf_blas ? ldt * nsym_m(0) : 0);
    PooledBuffer<Acc> tile_asym(otf_blas ? ldt * nasym_m(0) : 0);
    PooledBuffer<double> otf_work(legendre_otf_ && not otf_blas ? otf_->workspace_size(int(nrows_max)) : 0);

    auto legendre_gemm_t = [&](const Acc* A, const Value* B, Acc* C, int m, size_t k, int n) {
        if (kernel) {
            legendre_kernel_t(A, B, C, m, k, n, spectra_transposed.data());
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
        if (const int n = nlats_m(jm); n > 0 && legendre_otf_) {
            combine(jm, fourier_sym.data(), fourier_asym.data());
            const int nrows = nrows_m(jm);
            if (not otf_blas) {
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
        else if (n > 0) {
            combine(jm, fourier_sym.data(), fourier_asym.data());
            legendre_gemm_t(fourier_sym.data(), legendre_sym<Value>() + polynomials_sym(jm), spectra_sym.data(),
                            nrows_m(jm), nsym_m(jm), n);
            legendre_gemm_t(fourier_asym.data(), legendre_asym<Value>() + polynomials_asym(jm), spectra_asym.data(),
                            nrows_m(jm), nasym_m(jm), n);
            scatter(jm, spectra_sym.data(), spectra_asym.data());
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

template <typename SpValue>
void TransMP::UV_to_vordiv(const SpValue Uc[], const SpValue Vc[], const SpectralOutput<SpValue>& vorticity,
                           const SpectralOutput<SpValue>& divergence) const {
    const int T       = vorticity.truncation;
    const int Tuv     = truncation_ + 1;
    const double* eps = vordiv_epsilon_.data();
    ATLAS_ASSERT(divergence.truncation == T && T < Tuv);

    auto in = [Tuv](const SpValue* f, int m, int n, int imag) {
        return m <= n && n <= Tuv ? static_cast<double>(f[2 * (size_t((2 * Tuv + 3 - m) * m / 2) + size_t(n - m)) +
                                                          size_t(imag)])
                                  : 0.;
    };

    const double za_r = 1. / util::Earth::radius();
    for (int m = 0; m <= T; m++) {
        const double* eps_m = eps + (2 * Tuv - m + 5) * m / 2;  // indexed by n (from n = m)
        auto epsilon        = [eps_m, m](int n) { return n < m ? 0. : eps_m[n]; };
        const size_t first  = 2 * size_t((2 * T + 3 - m) * m / 2);
        for (int n = m; n <= T; n++) {
            const double ep = double(n) * epsilon(n + 1);
            const double em = double(n + 1) * epsilon(n);
            const size_t k  = first + 2 * size_t(n - m);
            const double vr = (-m * in(Vc, m, n, 1) - ep * in(Uc, m, n + 1, 0) + em * in(Uc, m, n - 1, 0)) * za_r;
            const double vi = (+m * in(Vc, m, n, 0) - ep * in(Uc, m, n + 1, 1) + em * in(Uc, m, n - 1, 1)) * za_r;
            const double dr = (-m * in(Uc, m, n, 1) + ep * in(Vc, m, n + 1, 0) - em * in(Vc, m, n - 1, 0)) * za_r;
            const double di = (+m * in(Uc, m, n, 0) + ep * in(Vc, m, n + 1, 1) - em * in(Vc, m, n - 1, 1)) * za_r;
            vorticity[k]      = static_cast<SpValue>(vr);
            vorticity[k + 1]  = static_cast<SpValue>(m == 0 ? 0. : vi);
            divergence[k]     = static_cast<SpValue>(dr);
            divergence[k + 1] = static_cast<SpValue>(m == 0 ? 0. : di);
        }
    }
}

// the transpose of vordiv_to_UV, term by term
template <typename SpValue>
void TransMP::vordiv_to_UV_adjoint(const SpValue U[], const SpValue V[], const SpectralOutput<SpValue>& vorticity,
                                   const SpectralOutput<SpValue>& divergence) const {
    const int T       = vorticity.truncation;
    const int Tuv     = truncation_ + 1;
    const double* eps = vordiv_epsilon_.data();
    const double* lap = vordiv_laplacian_inverse_.data();
    ATLAS_ASSERT(divergence.truncation == T && T < Tuv);

    std::vector<double> vor(2 * legendre_size(size_t(T)), 0.);
    std::vector<double> div(2 * legendre_size(size_t(T)), 0.);
    auto add = [T](std::vector<double>& f, int m, int n, int imag, double value) {
        if (m <= n && n <= T) {
            f[2 * (size_t((2 * T + 3 - m) * m / 2) + size_t(n - m)) + size_t(imag)] += value;
        }
    };

    const double za_r = 1. / util::Earth::radius();
    for (int m = 0; m <= T; m++) {
        const double* eps_m = eps + (2 * Tuv - m + 5) * m / 2;
        auto epsilon        = [eps_m, m](int n) { return n < m ? 0. : eps_m[n]; };
        auto laplacian_inv  = [lap](int n) { return n < 0 ? 0. : lap[n]; };
        const size_t first  = 2 * size_t((2 * Tuv + 3 - m) * m / 2);
        for (int n = m; n <= Tuv; n++) {
            const double psiM1 = double(n - 1) * epsilon(n) * laplacian_inv(n - 1);
            const double psiP1 = double(n + 2) * epsilon(n + 1) * laplacian_inv(n + 1);
            const size_t k     = first + 2 * size_t(n - m);
            const double ur    = static_cast<double>(U[k]) * za_r;
            const double vr    = static_cast<double>(V[k]) * za_r;
            add(vor, m, n - 1, 0, psiM1 * ur);
            add(vor, m, n + 1, 0, -psiP1 * ur);
            add(div, m, n - 1, 0, -psiM1 * vr);
            add(div, m, n + 1, 0, psiP1 * vr);
            if (m == 0) {
                continue;
            }
            const double ui    = static_cast<double>(U[k + 1]) * za_r;
            const double vi    = static_cast<double>(V[k + 1]) * za_r;
            const double chiIm = m * laplacian_inv(n);
            add(div, m, n, 1, -chiIm * ur);
            add(div, m, n, 0, chiIm * ui);
            add(vor, m, n - 1, 1, psiM1 * ui);
            add(vor, m, n + 1, 1, -psiP1 * ui);
            add(vor, m, n, 1, -chiIm * vr);
            add(vor, m, n, 0, chiIm * vi);
            add(div, m, n - 1, 1, -psiM1 * vi);
            add(div, m, n + 1, 1, psiP1 * vi);
        }
    }
    for (size_t i = 0; i < vor.size(); ++i) {
        vorticity[i]  = static_cast<SpValue>(vor[i]);
        divergence[i] = static_cast<SpValue>(div[i]);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Cropped grids, "fill": the fields on the global grid (area points as given, the others from the nearest point of
// the area, tapered to the area mean, winds to zero), transformed by the global transform. The area of a cropped
// structured grid is its rows (consecutive global latitudes) by a longitude window per row, and the rows of both
// grids have uniform spacing, so per global row (index arithmetic, no search):
// - its points within the window of the area row nearest in latitude: that row's point nearest in longitude, tapered
//   by the latitude distance only (one taper per row)
// - its points beyond either end of the window (the flanks): that end's point, tapered by the (haversine) distance,
//   in steps of the row spacing, up to fill_width_
// - the others, and rows farther than fill_width_ in latitude: the mean
// (not the geodesic nearest point near the corners, which a smooth extension does not need)
template <typename IOValue>
void TransMP::dirtrans_fill(const int nb_scalar_fields, const int nb_vordiv_fields, const IOValue* const gp_fields[],
                            const std::vector<SpectralOutput<IOValue>>& scalars,
                            const std::vector<SpectralOutput<IOValue>>& vorticity,
                            const std::vector<SpectralOutput<IOValue>>& divergence) const {
    ATLAS_TRACE("TransMP::dirtrans (regional_dirtrans fill)");
    const TransMP& global = global_transform();
    StructuredGrid g(grid_);
    StructuredGrid gs(gridGlobal_);
    const idx_t ny    = g.ny();
    const idx_t nyG   = gs.ny();
    const double d2r  = util::Constants::degreesToRadians();
    const double w    = fill_width_ * d2r;
    const double s2w  = std::sin(w / 2.) * std::sin(w / 2.);
    const int nb_wind = 2 * nb_vordiv_fields;
    const int nb      = nb_wind + nb_scalar_fields;

    std::vector<size_t> offset(static_cast<size_t>(ny) + 1, 0);  // of each area row in the area fields
    for (idx_t j = 0; j < ny; ++j) {
        offset[j + 1] = offset[j] + size_t(g.nx(j));
    }
    std::vector<size_t> offsetG(static_cast<size_t>(nyG) + 1, 0);  // of each global row
    for (idx_t j = 0; j < nyG; ++j) {
        offsetG[j + 1] = offsetG[j] + size_t(gs.nx(j));
    }

    // area means of the scalars, each point weighted by its share of the sphere (the Gaussian weight of its latitude
    // over the global row's points), in fp64
    std::vector<double> means(static_cast<size_t>(nb), 0.);
    double total = 0.;
    for (idx_t jr = 0; jr < ny; ++jr) {
        const idx_t jg  = jr + jlatMin_;
        const double wr = gaussian_weights_[jg < nyG / 2 ? jg : nyG - 1 - jg] / double(gs.nx(jg));
        total += wr * double(g.nx(jr));
        for (int f = nb_wind; f < nb; ++f) {
            double sum = 0.;
            for (size_t i = offset[jr]; i < offset[jr + 1]; ++i) {
                sum += static_cast<double>(gp_fields[f][i]);
            }
            means[f] += wr * sum;
        }
    }
    for (auto& m : means) {
        m /= total;
    }

    PooledBuffer<IOValue> filled(offsetG.back() * size_t(nb));
    std::vector<IOValue*> out(static_cast<size_t>(nb));
    std::vector<const IOValue*> fields(static_cast<size_t>(nb));
    for (int f = 0; f < nb; ++f) {
        out[f]    = filled.data() + offsetG.back() * size_t(f);
        fields[f] = out[f];
    }
    auto mean = [&](size_t i0, size_t i1) {
        for (int f = 0; f < nb; ++f) {
            std::fill(out[f] + i0, out[f] + i1, static_cast<IOValue>(means[f]));
        }
    };

    auto taper = [&](double s2) {  // of the haversine sin^2(d/2)
        const double angle = 2. * std::asin(std::min(1., std::sqrt(s2)));
        return angle < w ? 0.5 * (1. + std::cos(M_PI * angle / w)) : 0.;
    };
    auto set = [&](size_t ig, size_t ip, double t) {
        for (int f = 0; f < nb; ++f) {
            out[f][ig] = static_cast<IOValue>(means[f] + t * (static_cast<double>(gp_fields[f][ip]) - means[f]));
        }
    };

    for (idx_t jg = 0; jg < nyG; ++jg) {
        const size_t og = offsetG[jg];
        mean(og, offsetG[jg + 1]);
        const idx_t jr     = std::clamp<idx_t>(jg - jlatMin_, 0, ny - 1);  // the area row nearest in latitude
        const double sn    = std::sin((gs.y(jg) - g.y(jr)) * d2r / 2.);
        const double s2lat = sn * sn;
        if (s2lat >= s2w) {
            continue;
        }
        const double c   = std::cos(gs.y(jg) * d2r) * std::cos(g.y(jr) * d2r);
        const idx_t nxg  = gs.nx(jg);
        const double dxg = 360. / double(nxg);
        const idx_t nxr  = g.nx(jr);
        const double x0r = g.x(0, jr);
        const double dxr = nxr > 1 ? g.x(1, jr) - x0r : 360.;
        const double span = double(nxr - 1) * dxr;
        const size_t ir0  = offset[jr];
        const double t_in = taper(s2lat);

        // the first global point at or after the window start (circular), at delta (degrees) from it
        double base = std::fmod(gs.x(0, jg) - x0r, 360.);
        base        = base < 0. ? base + 360. : base;  // window start to the row's first point
        idx_t is    = base > 0. ? idx_t(std::ceil((360. - base) / dxg - 1.e-9)) % nxg : 0;
        double delta = std::fmod(base + double(is) * dxg, 360.);
        delta        = delta > 360. - 1.e-9 ? 0. : delta;
        auto global_index = [&](long i) { return og + size_t(((i % nxg) + nxg) % nxg); };

        if (span + dxr >= 360. - 1.e-9) {  // (a whole row)
            for (idx_t j = 0; j < nxg; ++j) {
                const long ir = std::lround((delta + double(j) * dxg) / dxr) % nxr;
                set(global_index(is + j), ir0 + size_t(ir), t_in);
            }
            continue;
        }

        const idx_t n_in = delta <= span ? idx_t(std::floor((span - delta) / dxg + 1.e-9)) + 1 : 0;
        for (idx_t j = 0; j < n_in; ++j) {
            const idx_t ir = std::clamp<idx_t>(idx_t(std::lround((delta + double(j) * dxg) / dxr)), 0, nxr - 1);
            set(global_index(is + j), ir0 + size_t(ir), t_in);
        }
        // flanks: beyond the window's end (right) and before its start (left), until fill_width_ or they meet
        const double right0 = delta + double(n_in) * dxg - span;  // first right point, from the end
        const double left0  = dxg - delta;                         // first left point, from the start
        auto flank = [&](double d0, idx_t nmax, auto&& index, size_t ip) {  // points set
            idx_t k = 0;
            for (double t; k < nmax && (t = taper(s2lat + c * std::pow(std::sin((d0 + double(k) * dxg) * d2r / 2.), 2))) > 0.;
                 ++k) {
                set(index(k), ip, t);
            }
            return k;
        };
        const idx_t nright = flank(right0, nxg - n_in, [&](idx_t k) { return global_index(is + n_in + k); },
                                   ir0 + size_t(nxr - 1));
        flank(left0, nxg - n_in - nright, [&](idx_t k) { return global_index(is - 1 - k); }, ir0);
    }
    global.dirtrans_fields(nb_scalar_fields, nb_vordiv_fields, fields.data(), scalars, vorticity, divergence,
                           Direction::direct);
}

// Cropped grids, "least_squares": per scalar field and per vorticity/divergence pair, conjugate gradients on the
// normal equations (A^T A + lambda N L^T L) s = A^T g, from the "fill" coefficients; A is this (cropped) transform's
// invtrans and A^T its adjoint. All the fields are transformed together, each with its own step lengths.
// Preconditioned by the diagonal of the normal equations (Jacobi): of A^T A for scalars, from the polynomials at the
// area's latitudes and the sums of cos^2, sin^2 (m lon) over its longitudes (closed form); for winds, scaled as from
// stream function/velocity potential (a^2 / (n (n + 1))). Area coefficients' norms differ by orders of magnitude
// (wavenumbers barely present in the area), which slows plain conjugate gradients
template <typename IOValue>
void TransMP::dirtrans_least_squares(const int nb_scalar_fields, const int nb_vordiv_fields,
                                     const IOValue* const gp_fields[],
                                     const std::vector<SpectralOutput<IOValue>>& scalars,
                                     const std::vector<SpectralOutput<IOValue>>& vorticity,
                                     const std::vector<SpectralOutput<IOValue>>& divergence, bool mask) const {
    ATLAS_TRACE(mask ? "TransMP::dirtrans (missing_values least_squares)"
                     : "TransMP::dirtrans (regional_dirtrans least_squares)");
    const int T            = truncation_;
    const int nb_vordiv    = nb_vordiv_fields;
    const int nb_fields    = 2 * nb_vordiv + nb_scalar_fields;  // spectral (vorticity, divergence, scalars)
    const int nb_problems  = nb_vordiv + nb_scalar_fields;
    const size_t nsp       = 2 * legendre_size(size_t(T));
    const size_t ngp       = size_t(grid_.size());
    auto problem_of        = [nb_vordiv](int jfld) { return jfld < 2 * nb_vordiv ? jfld % nb_vordiv : jfld - nb_vordiv; };

    // spectral vectors (fp64): vorticity of each pair, divergence of each pair, scalars
    auto outputs = [&](double* v) {
        std::vector<SpectralOutput<double>> vor, div, sc;
        for (int i = 0; i < nb_vordiv; ++i) {
            vor.push_back({v + nsp * size_t(i), 1, T});
            div.push_back({v + nsp * size_t(nb_vordiv + i), 1, T});
        }
        for (int i = 0; i < nb_scalar_fields; ++i) {
            sc.push_back({v + nsp * size_t(2 * nb_vordiv + i), 1, T});
        }
        return std::make_tuple(sc, vor, div);
    };
    auto inputs = [&](const double* v) {
        std::vector<SpectralField<double>> vor, div, sc;
        for (int i = 0; i < nb_vordiv; ++i) {
            vor.push_back({v + nsp * size_t(i), 1, T});
            div.push_back({v + nsp * size_t(nb_vordiv + i), 1, T});
        }
        for (int i = 0; i < nb_scalar_fields; ++i) {
            sc.push_back({v + nsp * size_t(2 * nb_vordiv + i), 1, T});
        }
        return std::make_tuple(sc, vor, div);
    };

    // regularisation per coefficient: lambda N (1 + (n (n + 1) / (T (T + 1)))^2), N the number of points of the
    // global grid (A^T A is about N times the area's concentration operator, eigenvalues in [0, 1]: lambda bounds its
    // condition number, as coefficients barely present in the area are held by the regularisation only); winds scaled
    // by a^2 / (n (n + 1)) (as their stream function/velocity potential)
    const double a2 = util::Earth::radius() * util::Earth::radius();
    const double TT = double(T) * double(T + 1);
    std::vector<double> regularisation(nsp), regularisation_wind(nsp);
    for (int m = 0; m <= T; m++) {
        for (int n = m; n <= T; n++) {
            const size_t k  = 2 * (size_t((2 * T + 3 - m) * m / 2) + size_t(n - m));
            const double nn = double(n) * double(n + 1);
            const double r  = least_squares_lambda_ * double(gridGlobal_.size()) * (1. + (nn / TT) * (nn / TT));
            regularisation[k] = regularisation[k + 1] = r;
            regularisation_wind[k] = regularisation_wind[k + 1] = r * a2 / std::max(nn, 1.);  // (n = 0: r = 0)
        }
    }

    // diagonal of A^T A (scalars): per (m, n), sum over the area's latitudes of P_n^m(lat)^2 c^2 (sum over its
    // longitudes of cos^2 (real part), sin^2 (imaginary part) of m lon), c = 1 for m = 0 and 2 otherwise
    std::vector<double> diagonal(nsp, 0.), diagonal_wind(nsp, 0.);
    {
        StructuredGrid g(grid_);
        const int nlats = int(g.ny());
        // on the fly: the polynomials of (m, L), generated once for its n
        std::vector<double> otf_sym(legendre_otf_ ? num_n(truncation_ + 1, 0, true) : 0);
        std::vector<double> otf_asym(legendre_otf_ ? num_n(truncation_ + 1, 0, false) : 0);
        int otf_m = -1;
        int otf_L = -1;
        auto table      = [this](int jm, bool symmetric) {
            return precision_ == Precision::fp32
                       ? static_cast<const void*>((symmetric ? legendre_sym_fp32_ : legendre_asym_fp32_) +
                                                  (symmetric ? legendre_sym_begin_ : legendre_asym_begin_)[jm])
                       : static_cast<const void*>((symmetric ? legendre_sym_ : legendre_asym_) +
                                                  (symmetric ? legendre_sym_begin_ : legendre_asym_begin_)[jm]);
        };
        auto polynomial = [&](int jm, int jn, int L) {  // P_n^m at Legendre latitude L (tables: descending n)
            const bool symmetric = (jn - jm) % 2 == 0;
            const size_t nn      = num_n(truncation_ + 1, jm, symmetric);
            if (legendre_otf_) {
                if (jm != otf_m || L != otf_L) {
                    otf_->columns(jm, L, 1, otf_sym.data(), otf_asym.data());
                    otf_m = jm;
                    otf_L = L;
                }
                return (symmetric ? otf_sym : otf_asym)[size_t((truncation_ + 1 - jn) / 2)];
            }
            const size_t i       = size_t(L) * nn + size_t((truncation_ + 1 - jn) / 2);
            const void* t        = table(jm, symmetric);
            return precision_ == Precision::fp32 ? double(static_cast<const float*>(t)[i])
                                                 : static_cast<const double*>(t)[i];
        };
        for (int jlat = 0; jlat < nlats; ++jlat) {
            // its Legendre latitude (as invtrans_legendre's merge)
            const bool north = jlat < nlatsNH_;
            const int L = north ? nlatsLegReduced_ - nlatsNH_ + jlat : nlatsLegReduced_ - nlatsSH_ + (nlats - 1 - jlat);
            const idx_t nx    = g.nx(jlat);
            const double lon0 = g.x(0, jlat) * util::Constants::degreesToRadians();
            const double dlon = nx > 1 ? (g.x(1, jlat) - g.x(0, jlat)) * util::Constants::degreesToRadians() : 0.;
            for (int m = 0; m <= T; m++) {
                // sum of cos(2 m lon) over the latitude's longitudes (Dirichlet kernel)
                const double t0 = 2. * m * lon0;
                const double dt = 2. * m * dlon;
                const double sh = std::sin(dt / 2.);
                const double S  = std::abs(sh) < 1.e-12 ? double(nx) * std::cos(t0)
                                                        : std::sin(double(nx) * dt / 2.) / sh *
                                                             std::cos(t0 + double(nx - 1) * dt / 2.);
                const double c2 = m == 0 ? 1. : 4.;
                for (int n = m; n <= T; n++) {
                    const double P2 = L >= 0 ? polynomial(m, n, L) * polynomial(m, n, L) : 0.;
                    const size_t k  = 2 * (size_t((2 * T + 3 - m) * m / 2) + size_t(n - m));
                    diagonal[k] += P2 * c2 * (double(nx) + S) / 2.;
                    diagonal[k + 1] += m == 0 ? 0. : P2 * c2 * (double(nx) - S) / 2.;
                }
            }
        }
        for (int m = 0; m <= T; m++) {
            for (int n = m; n <= T; n++) {
                const size_t k  = 2 * (size_t((2 * T + 3 - m) * m / 2) + size_t(n - m));
                const double nn = std::max(double(n) * double(n + 1), 1.);
                for (size_t i = k; i < k + 2; ++i) {
                    if (m == T) {
                        diagonal[i] = 0.;  // (scalars: ignored by invtrans)
                    }
                    diagonal_wind[i] = diagonal[i] * a2 / nn + regularisation_wind[i];
                    diagonal[i] += regularisation[i];
                    diagonal[i]      = diagonal[i] > 0. ? diagonal[i] : 1.;
                    diagonal_wind[i] = diagonal_wind[i] > 0. ? diagonal_wind[i] : 1.;
                }
            }
        }
    }
    auto precondition = [&](const std::vector<double>& r, std::vector<double>& z) {
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            const auto& d = jfld < 2 * nb_vordiv ? diagonal_wind : diagonal;
            for (size_t i = 0; i < nsp; ++i) {
                z[nsp * size_t(jfld) + i] = r[nsp * size_t(jfld) + i] / d[i];
            }
        }
    };

    PooledBuffer<double> gp(ngp * size_t(nb_fields));
    std::vector<double*> gp_ptrs(static_cast<size_t>(nb_fields));
    for (int jfld = 0; jfld < nb_fields; ++jfld) {
        gp_ptrs[jfld] = gp.data() + ngp * size_t(jfld);
    }
    const std::vector<const double*> gp_cptrs(gp_ptrs.begin(), gp_ptrs.end());

    auto adjoint = [&](double* out) {
        auto [sc, vor, div] = outputs(out);
        dirtrans_fields(nb_scalar_fields, nb_vordiv, gp_cptrs.data(), sc, vor, div, Direction::adjoint);
    };
    // missing points (mask): of each scalar, of each wind pair (u or v), not fitted (A: invtrans, then zeroed there)
    std::vector<std::vector<size_t>> missing(static_cast<size_t>(nb_fields));
    if (mask) {
        for (int i = 0; i < nb_vordiv; ++i) {
            const IOValue* u = gp_fields[i];
            const IOValue* v = gp_fields[nb_vordiv + i];
            for (size_t j = 0; j < ngp; ++j) {
                if (std::isnan(u[j]) || std::isnan(v[j])) {
                    missing[i].push_back(j);
                }
            }
            missing[nb_vordiv + i] = missing[i];
        }
        for (int jfld = 2 * nb_vordiv; jfld < nb_fields; ++jfld) {
            const IOValue* g = gp_fields[jfld];
            for (size_t j = 0; j < ngp; ++j) {
                if (std::isnan(g[j])) {
                    missing[jfld].push_back(j);
                }
            }
        }
    }
    auto zero_missing = [&] {
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            for (size_t j : missing[jfld]) {
                gp_ptrs[jfld][j] = 0.;
            }
        }
    };

    auto normal = [&](const double* v, double* out) {  // (A^T A + regularisation) v
        auto [sc, vor, div] = inputs(v);
        invtrans_fields(sc, vor, div, gp_ptrs.data());
        zero_missing();
        adjoint(out);
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            const auto& reg = jfld < 2 * nb_vordiv ? regularisation_wind : regularisation;
            for (size_t i = 0; i < nsp; ++i) {
                out[nsp * size_t(jfld) + i] += reg[i] * v[nsp * size_t(jfld) + i];
            }
        }
    };
    auto dot = [&](const std::vector<double>& x, const std::vector<double>& y) {  // per problem
        std::vector<double> d(size_t(nb_problems), 0.);
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            double s = 0.;
            for (size_t i = nsp * size_t(jfld), e = i + nsp; i < e; ++i) {
                s += x[i] * y[i];
            }
            d[problem_of(jfld)] += s;
        }
        return d;
    };

    // right-hand side A^T g (the grid points in fp64)
    const size_t size = nsp * size_t(nb_fields);
    std::vector<double> b(size), x(size), r(size), z(size), p(size), q(size);
    for (int jfld = 0; jfld < nb_fields; ++jfld) {
        std::transform(gp_fields[jfld], gp_fields[jfld] + ngp, gp_ptrs[jfld],
                       [](IOValue v) { return static_cast<double>(v); });
    }

    // scalars: their mean (of the points not missing) removed, added to the (0, 0) coefficient after; regularised
    // with it, the fit would rather hold the mean over the area only, an edge ringing into the area
    std::vector<double> means(static_cast<size_t>(nb_fields), 0.);
    for (int jfld = 2 * nb_vordiv; jfld < nb_fields; ++jfld) {
        double* g    = gp_ptrs[jfld];
        double sum   = 0.;
        size_t count = 0;
        for (size_t j = 0; j < ngp; ++j) {
            if (not std::isnan(g[j])) {
                sum += g[j];
                ++count;
            }
        }
        means[jfld] = count > 0 ? sum / double(count) : 0.;
        std::for_each(g, g + ngp, [&](double& v) { v -= means[jfld]; });
    }
    zero_missing();
    adjoint(b.data());

    // start: "fill" (cropped grids) or the direct transform (global), from the grid points still in gp, the missing
    // ones set to their field's mean (of the points not missing; winds: zero)
    for (int jfld = 2 * nb_vordiv; jfld < nb_fields && mask; ++jfld) {
        const size_t n = ngp - missing[jfld].size();
        const double s = std::accumulate(gp_ptrs[jfld], gp_ptrs[jfld] + ngp, 0.);  // (missing points are zero)
        for (size_t j : missing[jfld]) {
            gp_ptrs[jfld][j] = n > 0 ? s / double(n) : 0.;
        }
    }
    {
        auto [sc, vor, div] = outputs(x.data());
        if (grid_.domain().global()) {
            dirtrans_fields(nb_scalar_fields, nb_vordiv, gp_cptrs.data(), sc, vor, div, Direction::direct);
        }
        else {
            dirtrans_fill(nb_scalar_fields, nb_vordiv, gp_cptrs.data(), sc, vor, div);
        }
    }
    normal(x.data(), q.data());
    for (size_t i = 0; i < size; ++i) {
        r[i] = b[i] - q[i];
    }
    precondition(r, z);
    p                        = z;
    std::vector<double> rz   = dot(r, z);
    std::vector<double> rr   = dot(r, r);
    std::vector<double> bb   = dot(b, b);
    std::vector<bool> active(static_cast<size_t>(nb_problems));
    auto converged = [&](int i) { return rr[i] <= least_squares_tolerance_ * least_squares_tolerance_ * bb[i]; };
    for (int i = 0; i < nb_problems; ++i) {
        active[i] = not converged(i);
    }

    int iterations = 0;
    for (; iterations < least_squares_max_iterations_ && std::count(active.begin(), active.end(), true) > 0;
         ++iterations) {
        normal(p.data(), q.data());
        const std::vector<double> pq = dot(p, q);
        std::vector<double> alpha(size_t(nb_problems), 0.);
        for (int i = 0; i < nb_problems; ++i) {
            alpha[i] = active[i] && pq[i] > 0. ? rz[i] / (pq[i] > 0. ? pq[i] : 1.) : 0.;  // (no division by 0)
        }
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            const double a = alpha[problem_of(jfld)];
            for (size_t i = nsp * size_t(jfld), e = i + nsp; i < e; ++i) {
                x[i] += a * p[i];
                r[i] -= a * q[i];
            }
        }
        precondition(r, z);
        rr                               = dot(r, r);
        const std::vector<double> rz_new = dot(r, z);
        std::vector<double> beta(size_t(nb_problems), 0.);
        for (int i = 0; i < nb_problems; ++i) {
            beta[i]   = active[i] && rz[i] > 0. ? rz_new[i] / (rz[i] > 0. ? rz[i] : 1.) : 0.;
            rz[i]     = rz_new[i];
            active[i] = active[i] && pq[i] > 0. && not converged(i);
        }
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            const int i    = problem_of(jfld);
            const double c = beta[i];
            for (size_t j = nsp * size_t(jfld), e = j + nsp; j < e; ++j) {
                p[j] = active[i] ? z[j] + c * p[j] : 0.;
            }
        }
    }
    double worst = 0.;
    for (int i = 0; i < nb_problems; ++i) {
        worst = std::max(worst, bb[i] > 0. ? std::sqrt(rr[i] / (bb[i] > 0. ? bb[i] : 1.)) : 0.);
    }
    Log::debug() << "TransMP::dirtrans least_squares: " << iterations << " iterations, relative residual " << worst
                 << std::endl;

    for (int i = 0; i < nb_vordiv; ++i) {
        for (size_t k = 0; k < nsp; ++k) {
            vorticity[i][k]  = static_cast<IOValue>(x[nsp * size_t(i) + k]);
            divergence[i][k] = static_cast<IOValue>(x[nsp * size_t(nb_vordiv + i) + k]);
        }
    }
    for (int i = 0; i < nb_scalar_fields; ++i) {
        x[nsp * size_t(2 * nb_vordiv + i)] += means[size_t(2 * nb_vordiv + i)];
        for (size_t k = 0; k < nsp; ++k) {
            scalars[i][k] = static_cast<IOValue>(x[nsp * size_t(2 * nb_vordiv + i) + k]);
        }
    }
}

}  // namespace trans::mp
}  // namespace atlas
