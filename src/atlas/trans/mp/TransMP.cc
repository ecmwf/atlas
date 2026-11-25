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
#include <type_traits>

#include "eckit/io/DataHandle.h"
#include "eckit/log/Bytes.h"
#include "eckit/types/FloatCompare.h"

#include "pluto/pluto.h"

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/grid/Iterator.h"
#include "atlas/grid/StructuredGrid.h"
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
#include "atlas/trans/mp/LegendrePolynomialsMP.h"
#include "atlas/util/Constants.h"
#include "atlas/util/Earth.h"

#include "atlas/library/defines.h"
#if ATLAS_HAVE_FFTW
#include "fftw3.h"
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

    // "auto" (default), "builtin-kernel", "blas", or an eckit dense backend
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

// C = A B, column-major A (m x k), B (k x n) and C (m x n): GEMM of an eckit dense backend (fp64), or of BLAS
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

#if defined(__GNUC__) || defined(__clang__)
// 32-byte vectors (GCC/Clang vector extensions: two SSE2 registers on baseline x86-64, AVX2 in the instantiation
// compiled for it, two NEON registers on arm64), explicit rather than auto-vectorised: gcc -O2 leaves the loops above
// largely scalar (half the bandwidth on x86), -O3 vectorises them across the wrong loop (a quarter)
template <typename Value>
struct VectorOf;  // (gcc ignores vector_size on a dependent type: one specialisation per type)
template <>
struct VectorOf<double> {
    typedef double type __attribute__((vector_size(32)));
};
template <>
struct VectorOf<float> {
    typedef float type __attribute__((vector_size(32)));
};

#if defined(__clang__)
#define ATLAS_TRANS_MP_UNROLL _Pragma("unroll")
#else
#define ATLAS_TRANS_MP_UNROLL _Pragma("GCC unroll 16")
#endif

// R rows (all of A) by NC columns of B per pass over k: each polynomial is loaded once for all rows, into R x NC
// vector accumulators; the next NC columns are prefetched, as columns are short streams (k values) the hardware
// prefetchers barely pick up. Always inlined: compiled for the instruction set of its caller (see below)
template <int R, int NC, typename Value>
inline __attribute__((always_inline)) void legendre_kernel_rows(const Value* A, const Value* B, Value* C,
                                                                          size_t k, int n, Value* At) {
    using V         = typename VectorOf<Value>::type;
    constexpr int W = int(sizeof(V) / sizeof(Value));
    auto load        = [](const Value* p) {
        V v;
        std::memcpy(&v, p, sizeof(V));
        return v;
    };
    for (int r = 0; r < R; ++r) {
        for (size_t l = 0; l < k; ++l) {
            At[l + k * size_t(r)] = A[size_t(r) + size_t(R) * l];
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
                C[size_t(r) + size_t(R) * size_t(j + c)] = t;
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
            C[size_t(r) + size_t(R) * size_t(j)] = t;
        }
    }
}
#undef ATLAS_TRANS_MP_UNROLL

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
// up to 8 rows (4 fields) faster than BLAS GEMM (OpenBLAS: 4 rows 1.9x, 8 rows 1.4x; 16 rows slower). Fewer columns
// per pass for more rows, the R x NC accumulators within the 16 vector registers
template <int R, typename Value>
__attribute__((target("avx2,fma"))) void legendre_kernel_avx2(const Value* A, const Value* B, Value* C,
                                                                        size_t k, int n, Value* At) {
    legendre_kernel_rows<R, (R <= 2 ? 8 : R <= 4 ? 2 : 1)>(A, B, C, k, n, At);
}

bool cpu_has_avx2_fma() {
    static const bool has = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    return has;
}
#endif
#endif

// the most rows (2 per field) for which the kernel is faster than GEMM
int legendre_kernel_rows_max() {
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    if (cpu_has_avx2_fma()) {
        return 8;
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
#if defined(__GNUC__) || defined(__clang__)
#if defined(__x86_64__)
    if (cpu_has_avx2_fma()) {
        switch (m) {
            case 1:
                return legendre_kernel_avx2<1>(A, B, C, k, n, At);
            case 2:
                return legendre_kernel_avx2<2>(A, B, C, k, n, At);
            case 3:
                return legendre_kernel_avx2<3>(A, B, C, k, n, At);
            case 4:
                return legendre_kernel_avx2<4>(A, B, C, k, n, At);
            case 5:
                return legendre_kernel_avx2<5>(A, B, C, k, n, At);
            case 6:
                return legendre_kernel_avx2<6>(A, B, C, k, n, At);
            case 7:
                return legendre_kernel_avx2<7>(A, B, C, k, n, At);
            case 8:
                return legendre_kernel_avx2<8>(A, B, C, k, n, At);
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
    warning_(TransParameters{config}.warning()) {
    ATLAS_TRACE("TransMP constructor");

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
        matrix_multiply_ = mm == "auto"             ? MatrixMultiply::automatic
                           : mm == "builtin-kernel" ? MatrixMultiply::builtin_kernel
                           : mm == "blas"           ? MatrixMultiply::blas
                                                    : MatrixMultiply::dense;
        if (matrix_multiply_ == MatrixMultiply::dense) {
            linalg_backend_ = mm;
            if (precision_ == Precision::fp32) {
                ATLAS_THROW_EXCEPTION("TransMP: matrix_multiply \""
                                      << mm << "\" (an eckit dense backend) is fp64 only, precision fp32 supports: "
                                      << "auto, kernel, blas");
            }
        }
        if (matrix_multiply_ == MatrixMultiply::blas && not ATLAS_HAVE_BLAS) {
            ATLAS_THROW_EXCEPTION("TransMP: matrix_multiply \"blas\" requires atlas with BLAS");
        }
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
                     << " - legendre_cache: " << std::boolalpha << bool(legendre_cache_) << std::endl;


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

            if (legendre_cache_) {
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
                        compute_legendre_polynomials(truncation_ + 1, nlatsLeg_, lats.data(), sym, asym,
                                                     legendre_sym_begin_.data(), legendre_asym_begin_.data());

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

            if (precision_ == Precision::fp32) {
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

    // the kernel for products of few rows (memory-bound), GEMM for more (compute-bound): BLAS, or the eckit dense
    // backend (fp64); fp32 without BLAS has the kernel only
    const bool kernel = matrix_multiply_ == MatrixMultiply::builtin_kernel ||
                        (matrix_multiply_ == MatrixMultiply::automatic &&
                         (2 * nb_fields <= legendre_kernel_rows_max() ||
                          (std::is_same_v<Value, float> && not ATLAS_HAVE_BLAS)));
    const bool dense  = not kernel && (matrix_multiply_ == MatrixMultiply::dense || not ATLAS_HAVE_BLAS);
    ATLAS_ASSERT(kernel || dense || ATLAS_HAVE_BLAS);
    const std::string gemm = kernel ? "builtin-kernel" : dense ? "eckit " + linalg_backend_ : "blas";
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
    const linalg::dense::Backend backend{linalg_backend_};

    auto legendre_gemm = [&](const Value* A, const Value* B, Value* C, int m, size_t k, int n) {
        if (kernel) {
            legendre_kernel(A, B, C, m, k, n, spectra_transposed.data());
            return;
        }
        if constexpr (std::is_same_v<Value, double>) {
            if (dense) {
                matrix_multiply(A, B, C, m, k, n, backend);
                return;
            }
        }
#if ATLAS_HAVE_BLAS
        blas_gemm(A, B, C, m, k, n);
#endif
    };

    for (int jm = 0; jm <= truncation_; jm++) {
        if (const int n = nlats_m(jm); n > 0) {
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
                        nb_fields * nlats, linalg::dense::Backend{linalg_backend_});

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

void TransMP::invtrans_adj(const int nb_scalar_fields, const double gp_fields[], double scalar_spectra[],
                           const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

void TransMP::invtrans_adj(const int nb_vordiv_fields, const double gp_fields[], double vorticity_spectra[],
                           double divergence_spectra[], const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

void TransMP::invtrans_adj(const int nb_scalar_fields, const double gp_fields[], const int nb_vordiv_fields,
                           double vorticity_spectra[], double divergence_spectra[], double scalar_spectra[],
                           const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans(const Field& gpfield, Field& spfield, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans(const FieldSet& gpfields, FieldSet& spfields, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans_wind2vordiv(const Field& gpwind, Field& spvor, Field& spdiv,
                                   const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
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

void TransMP::dirtrans(const int nb_fields, const double scalar_fields[], double scalar_spectra[],
                       const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans(const int nb_fields, const double wind_fields[], double vorticity_spectra[],
                       double divergence_spectra[], const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

// --------------------------------------------------------------------------------------------------------------------

}  // namespace trans::mp
}  // namespace atlas
