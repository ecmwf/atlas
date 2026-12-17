/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// legendre-cpu: the single-field inverse Legendre products of trans "mp" (C = A B: A rows x k spectra, B k x n
// polynomials, k-fastest per latitude column), kernel variants against each other and BLAS GEMM, on one core.
//
// Shapes as in "mp" for T and a grid of n latitudes per hemisphere (per m: the symmetric and antisymmetric parts),
// without the latitude cut. The polynomials (gigabytes at T1279) stream from memory once per transform: the figure of
// merit is their read bandwidth, against that of a plain streaming read (bandwidth.c).
//
// usage: legendre-cpu <T> <latitudes per hemisphere> [<rows> [<niter>]]   (rows: 2 per field)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <type_traits>
#include <vector>

extern "C" {
void dgemm_(const char*, const char*, const int*, const int*, const int*, const double*, const double*, const int*,
            const double*, const int*, const double*, double*, const int*);
void sgemm_(const char*, const char*, const int*, const int*, const int*, const float*, const float*, const int*,
            const float*, const int*, const float*, float*, const int*);
}

namespace {

double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// --- the current kernel of TransMP (matrix_multiply_streaming): a row at a time, two columns per pass

template <typename Value>
void current(const Value* A, const Value* B, Value* C, int m, size_t k, int n, Value* At) {
    for (int r = 0; r < m; ++r) {
        for (size_t l = 0; l < k; ++l) {
            At[l + k * size_t(r)] = A[size_t(r) + size_t(m) * l];
        }
    }
    static constexpr size_t lanes = 64 / sizeof(Value);
    auto dot2 = [k](const Value* a, const Value* b0, const Value* b1, Value& c0, Value& c1) {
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

// --- blocked: R rows (all of them, R = m) by NC columns per pass over k, L lanes of partial sums per dot product:
// each polynomial is loaded once for all rows, R x NC x L / (vector width) independent accumulators

template <int R, int NC, int L, typename Value>
void blocked(const Value* A, const Value* B, Value* C, int m, size_t k, int n, Value* At) {
    for (int r = 0; r < R; ++r) {
        for (size_t l = 0; l < k; ++l) {
            At[l + k * size_t(r)] = A[size_t(r) + size_t(m) * l];
        }
    }
    int j = 0;
    for (; j + NC <= n; j += NC) {
        const Value* b = B + k * size_t(j);
        Value s[R][NC][L] = {};
        size_t l = 0;
        for (; l + L <= k; l += L) {
            for (int c = 0; c < NC; ++c) {
                for (int r = 0; r < R; ++r) {
                    for (int v = 0; v < L; ++v) {
                        s[r][c][v] += At[k * r + l + v] * b[k * c + l + v];
                    }
                }
            }
        }
        for (int c = 0; c < NC; ++c) {
            for (int r = 0; r < R; ++r) {
                Value t = 0;
                for (int v = 0; v < L; ++v) {
                    t += s[r][c][v];
                }
                for (size_t ll = l; ll < k; ++ll) {
                    t += At[k * r + ll] * b[k * c + ll];
                }
                C[size_t(r) + size_t(m) * size_t(j + c)] = t;
            }
        }
    }
    for (; j < n; ++j) {  // remaining columns
        const Value* b = B + k * size_t(j);
        for (int r = 0; r < R; ++r) {
            Value t = 0;
            for (size_t l = 0; l < k; ++l) {
                t += At[k * r + l] * b[l];
            }
            C[size_t(r) + size_t(m) * size_t(j)] = t;
        }
    }
}

// --- simd: as blocked, with explicit vectors (GCC/Clang vector extensions: AVX2/FMA on x86-64-v3, NEON on arm64)
// instead of relying on auto-vectorisation; U vectors of k per step (unrolled), R x NC x U vector accumulators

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
template <typename Value>
using Vector = typename VectorOf<Value>::type;

#if defined(__clang__)
#define ATLAS_UNROLL _Pragma("unroll")
#elif defined(__GNUC__)
#define ATLAS_UNROLL _Pragma("GCC unroll 16")
#else
#define ATLAS_UNROLL
#endif

// P: prefetch the next block of NC columns (one cache line per column and step), the columns being short streams
// (always inlined: compiled for the instruction set of its caller, see simd_avx2)
template <int R, int NC, int U, bool P, typename Value>
inline __attribute__((always_inline)) void simd(const Value* A, const Value* B, Value* C, int m, size_t k, int n, Value* At) {
    using V         = Vector<Value>;
    constexpr int W = int(sizeof(V) / sizeof(Value));
    auto load       = [](const Value* p) {
        V v;
        std::memcpy(&v, p, sizeof(V));
        return v;
    };
    for (int r = 0; r < R; ++r) {
        for (size_t l = 0; l < k; ++l) {
            At[l + k * size_t(r)] = A[size_t(r) + size_t(m) * l];
        }
    }
    int j = 0;
    for (; j + NC <= n; j += NC) {
        const Value* b = B + k * size_t(j);
        V acc[U][R][NC];
        ATLAS_UNROLL
        for (int u = 0; u < U; ++u) {
            ATLAS_UNROLL
            for (int r = 0; r < R; ++r) {
                ATLAS_UNROLL
                for (int c = 0; c < NC; ++c) {
                    acc[u][r][c] = V{};
                }
            }
        }
        size_t l = 0;
        for (; l + size_t(U * W) <= k; l += size_t(U * W)) {
            ATLAS_UNROLL
            for (int u = 0; u < U; ++u) {
                V a[R];
                ATLAS_UNROLL
                for (int r = 0; r < R; ++r) {
                    a[r] = load(At + k * size_t(r) + l + size_t(u * W));
                }
                ATLAS_UNROLL
                for (int c = 0; c < NC; ++c) {
                    const Value* bc = b + k * size_t(c) + l + size_t(u * W);
                    if constexpr (P) {
                        __builtin_prefetch(bc + k * size_t(NC));
                    }
                    const V bv = load(bc);
                    ATLAS_UNROLL
                    for (int r = 0; r < R; ++r) {
                        acc[u][r][c] += a[r] * bv;
                    }
                }
            }
        }
        for (int c = 0; c < NC; ++c) {
            for (int r = 0; r < R; ++r) {
                Value t = 0;
                for (int u = 0; u < U; ++u) {
                    for (int w = 0; w < W; ++w) {
                        t += acc[u][r][c][w];
                    }
                }
                for (size_t ll = l; ll < k; ++ll) {
                    t += At[k * size_t(r) + ll] * b[k * size_t(c) + ll];
                }
                C[size_t(r) + size_t(m) * size_t(j + c)] = t;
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
            C[size_t(r) + size_t(m) * size_t(j)] = t;
        }
    }
}

#if defined(__x86_64__)
// simd compiled for AVX2/FMA whatever the compiler flags (the build's baseline is x86-64: SSE2), for CPUs that have it
template <int R, int NC, int U, bool P, typename Value>
__attribute__((target("avx2,fma"))) void simd_avx2(const Value* A, const Value* B, Value* C, int m, size_t k, int n,
                                                   Value* At) {
    simd<R, NC, U, P, Value>(A, B, C, m, k, n, At);
}
#endif

template <typename Value>
void gemm(const Value* A, const Value* B, Value* C, int m, size_t k, int n, Value*) {
    const char t     = 'N';
    const Value one  = 1;
    const Value zero = 0;
    const int ik     = int(k);
    const int lda    = std::max(m, 1);
    const int ldb    = std::max(ik, 1);
    if constexpr (std::is_same_v<Value, double>) {
        dgemm_(&t, &t, &m, &n, &ik, &one, A, &lda, B, &ldb, &zero, C, &m);
    }
    else {
        sgemm_(&t, &t, &m, &n, &ik, &one, A, &lda, B, &ldb, &zero, C, &m);
    }
}

template <typename Value>
void run(int T, int lats, int rows, int niter) {
    // per m: symmetric then antisymmetric part, k x lats (k-fastest), as the "mp" tables
    std::vector<size_t> ks;
    size_t size_B = 0;
    for (int jm = 0; jm <= T; ++jm) {
        const int n = T + 1 - jm;
        const std::vector<int> halves{(n + 1) / 2, n / 2};  // symmetric, antisymmetric
        for (int k : halves) {
            ks.push_back(size_t(k));
            size_B += size_t(k) * lats;
        }
    }
    std::vector<Value> B(size_B);
    for (size_t i = 0; i < size_B; ++i) {
        B[i] = Value(1) / Value(1 + (i % 1013));
    }
    const size_t kmax = ks.front();
    std::vector<Value> A(size_t(rows) * kmax);
    for (size_t i = 0; i < A.size(); ++i) {
        A[i] = Value(std::sin(0.001 * double(i)));
    }
    std::vector<Value> At(size_t(rows) * kmax);
    std::vector<Value> C(size_t(rows) * lats);
    std::vector<Value> C_ref(C.size() * ks.size());

    using Kernel = void (*)(const Value*, const Value*, Value*, int, size_t, int, Value*);
    struct Variant {
        const char* name;
        Kernel kernel;
    };
    constexpr int L1 = 32 / sizeof(Value);  // one AVX2 vector
    constexpr int L2 = 64 / sizeof(Value);  // two
    std::vector<Variant> variants{{"current", current<Value>}, {"gemm", gemm<Value>}};
    if (rows == 2) {
        variants.push_back({"blocked-2x2-L1", blocked<2, 2, L1, Value>});
        variants.push_back({"blocked-2x2-L2", blocked<2, 2, L2, Value>});
        variants.push_back({"blocked-2x4-L1", blocked<2, 4, L1, Value>});
        variants.push_back({"blocked-2x4-L2", blocked<2, 4, L2, Value>});
        variants.push_back({"blocked-2x8-L1", blocked<2, 8, L1, Value>});
        variants.push_back({"simd-2x4", simd<2, 4, 1, false, Value>});
        variants.push_back({"simd-2x6", simd<2, 6, 1, false, Value>});
        variants.push_back({"simd-2x8", simd<2, 8, 1, false, Value>});
        variants.push_back({"simd-2x4-prefetch", simd<2, 4, 1, true, Value>});
        variants.push_back({"simd-2x6-prefetch", simd<2, 6, 1, true, Value>});
        variants.push_back({"simd-2x8-prefetch", simd<2, 8, 1, true, Value>});
        variants.push_back({"simd-2x4-U2-prefetch", simd<2, 4, 2, true, Value>});
#if defined(__x86_64__)
        if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) {
            variants.push_back({"simd-2x8-prefetch-avx2", simd_avx2<2, 8, 1, true, Value>});
            variants.push_back({"simd-2x4-prefetch-avx2", simd_avx2<2, 4, 1, true, Value>});
        }
#endif
    }
    if (rows == 4 || rows == 8 || rows == 16) {
        // several fields (wind pairs: U and V, 4 rows each): fewer columns per pass, as accumulators are R x NC
#if defined(__x86_64__)
        if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) {
            if (rows == 4) {
                variants.push_back({"simd-4x2-prefetch-avx2", simd_avx2<4, 2, 1, true, Value>});
                variants.push_back({"simd-4x3-prefetch-avx2", simd_avx2<4, 3, 1, true, Value>});
                variants.push_back({"simd-4x4-prefetch-avx2", simd_avx2<4, 4, 1, true, Value>});
            }
            if (rows == 8) {
                variants.push_back({"simd-8x1-prefetch-avx2", simd_avx2<8, 1, 1, true, Value>});
                variants.push_back({"simd-8x2-prefetch-avx2", simd_avx2<8, 2, 1, true, Value>});
            }
            if (rows == 16) {
                variants.push_back({"simd-16x1-prefetch-avx2", simd_avx2<16, 1, 1, true, Value>});
            }
        }
#endif
    }

    for (const auto& v : variants) {
        double best = 1e300;
        double err  = 0;
        for (int it = 0; it <= niter; ++it) {
            const double t0 = now();
            size_t b        = 0;
            size_t c        = 0;
            for (size_t k : ks) {
                v.kernel(A.data(), B.data() + b, C.data(), rows, k, lats, At.data());
                b += k * lats;
                if (it == 0) {  // results of the first variant are the reference
                    if (std::strcmp(v.name, "current") == 0) {
                        std::copy(C.begin(), C.end(), C_ref.begin() + c);
                    }
                    else {
                        for (size_t i = 0; i < C.size(); ++i) {
                            const double ref = double(C_ref[c + i]);
                            err = std::max(err, std::abs(double(C[i]) - ref) / std::max(1e-30, std::abs(ref)));
                        }
                    }
                }
                c += C.size();
            }
            if (it > 0) {
                best = std::min(best, now() - t0);
            }
        }
        std::printf("RESULT T=%d lats=%d rows=%d precision=%s variant=%s s=%.4f table_gbs=%.1f gflops=%.1f "
                    "max_relerr_vs_current=%.1e\n",
                    T, lats, rows, sizeof(Value) == 8 ? "fp64" : "fp32", v.name, best,
                    double(size_B) * sizeof(Value) / best * 1e-9, 2. * rows * double(size_B) / best * 1e-9, err);
        std::fflush(stdout);
    }
}

}  // namespace

int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s <T> <latitudes per hemisphere> [<rows> [<niter>]]\n", argv[0]);
        return 1;
    }
    const int T     = std::atoi(argv[1]);
    const int lats  = std::atoi(argv[2]);
    const int rows  = argc > 3 ? std::atoi(argv[3]) : 2;
    const int niter = argc > 4 ? std::atoi(argv[4]) : 5;
    run<double>(T, lats, rows, niter);
    run<float>(T, lats, rows, niter);
    return 0;
}
