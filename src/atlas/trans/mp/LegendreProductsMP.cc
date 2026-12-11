/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/LegendreProductsMP.h"

#include <algorithm>
#include <cstring>
#include <type_traits>

#if ATLAS_TRANS_MP_VECTORS && defined(__x86_64__)
#include <immintrin.h>
#endif

namespace atlas {
namespace trans::mp {

namespace {

// -- scalar implementations (any rows; the reference) --

// inverse: A transposed (to At, m x k) so that both operands of each dot product are contiguous; two columns of B
// streamed per pass over At (more independent memory streams); dot products accumulated in independent lanes (64 bytes
// of partial sums), which compilers vectorise without reassociating sums (results independent of compiler flags)
template <typename Value>
void product_scalar(const Value* A, const Value* B, Value* C, int m, size_t k, int n, Value* At) {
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

// direct: per latitude, the polynomials times each row, accumulated in Ct (m x k, along the polynomials), then
// transposed
template <typename Value, typename Acc>
void product_transposed_scalar(const Acc* A, const Value* B, Acc* C, int m, size_t k, int n, Acc* Ct) {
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
// -- vector kernels (see SimdMP.h): explicitly vectorised rather than auto-vectorised (gcc -O2 leaves the scalar
// loops largely scalar, half the bandwidth on x86; -O3 vectorises them across the wrong loop, a quarter) --

// f(std::integral_constant<int, R>) for R = 1 .. 8
template <typename F>
void with_rows(const int R, F&& f) {
    switch (R) {
        case 1:
            return f(std::integral_constant<int, 1>{});
        case 2:
            return f(std::integral_constant<int, 2>{});
        case 3:
            return f(std::integral_constant<int, 3>{});
        case 4:
            return f(std::integral_constant<int, 4>{});
        case 5:
            return f(std::integral_constant<int, 5>{});
        case 6:
            return f(std::integral_constant<int, 6>{});
        case 7:
            return f(std::integral_constant<int, 7>{});
        default:
            return f(std::integral_constant<int, 8>{});
    }
}

// rows per pass over the polynomials of the vector kernels (more rows: several passes), 0 for the scalar
// implementation. AVX2/FMA (AMD Rome, one core, T1279): 94% of the read bandwidth in fp64 for one field, 2.4x the
// scalar implementation (baseline SSE2: 1.5x, so only for one field); up to 16 rows (two passes) as fast as BLAS GEMM or
// faster (OpenBLAS: 4 rows 1.6-2.9x, 8 rows 1.3-1.6x, 16 rows 1.0-1.2x; 32 rows 1.0-1.12x slower)
int rows_per_pass(const InstructionSet isa, const int m) {
    switch (isa) {
        case InstructionSet::avx2:
            return 8;
        case InstructionSet::baseline:
            return m <= 2 ? m : 0;
        default:
            return 0;
    }
}

// inverse: R rows of A (leading dimension ld) by NC columns of B per pass over k: each polynomial loaded once for all
// rows, into R x NC vector accumulators (within the vector registers: 16 on x86-64, 32 on arm64); the next NC columns
// prefetched (columns are short streams, k values, the hardware prefetchers barely pick up)
template <int R, typename Value>
struct Product {
    template <InstructionSet I>
    static constexpr int columns() {
#if defined(__x86_64__)
        return I == InstructionSet::avx2 ? (R <= 2 ? 8 : R <= 4 ? 2 : 1) : 4;
#else
        return 8;
#endif
    }

    template <InstructionSet I>
    static ATLAS_TRANS_MP_INLINE void run(InstructionSetTag<I>, const Value* A, const Value* B, Value* C, size_t k,
                                          int n, Value* At, int ld) {
        constexpr int NC = columns<I>();
        using V          = typename VectorOf<Value>::type;
        constexpr int W  = int(sizeof(V) / sizeof(Value));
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
                    std::memcpy(&a[r], At + k * size_t(r) + l, sizeof(V));
                }
                ATLAS_TRANS_MP_UNROLL
                for (int c = 0; c < NC; ++c) {
                    const Value* bc = b + k * size_t(c) + l;
                    __builtin_prefetch(bc + k * size_t(NC));
                    V bv;
                    std::memcpy(&bv, bc, sizeof(V));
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
};

// W values of the polynomials as a vector of Acc (converted from fp32 if the polynomials are fp32); written through a
// reference (a 32-byte vector returned changes the ABI without AVX)
template <typename Value, typename Acc>
ATLAS_TRANS_MP_INLINE void load_as(const Value* p, typename VectorOf<Acc>::type& v) {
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

#if defined(__x86_64__)
// AVX2 specialisation, fp32 polynomials and fp64 sums: as ProductTransposed with intrinsics, as gcc (13) lowers the
// vector extensions' conversion (4 x fp32 to 4 x fp64) to 128-bit halves and an insert instead of one vcvtps2pd: with
// few rows, slower than fp64 itself (AMD Rome, T1279, one field: 1.7 s against 0.56 s)
template <int R, int NLV, int Jt>
ATLAS_TRANS_MP_TARGET_AVX2 ATLAS_TRANS_MP_INLINE void product_transposed_mixed_pass_avx2(const double* A,
                                                                                          const float* B, size_t k,
                                                                                          int j0, double* Ct, int ld) {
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

template <int R, int NLV, int J>
ATLAS_TRANS_MP_TARGET_AVX2 void product_transposed_mixed_avx2(const double* A, const float* B, double* C, size_t k,
                                                               int n, double* Ct, int ld) {
    std::fill(Ct, Ct + size_t(R) * k, 0.);
    int j0 = 0;
    for (; j0 + J <= n; j0 += J) {
        product_transposed_mixed_pass_avx2<R, NLV, J>(A, B, k, j0, Ct, ld);
    }
    for (; j0 < n; ++j0) {
        product_transposed_mixed_pass_avx2<R, NLV, 1>(A, B, k, j0, Ct, ld);
    }
    for (int r = 0; r < R; ++r) {
        for (size_t l = 0; l < k; ++l) {
            C[size_t(r) + size_t(ld) * l] = Ct[k * size_t(r) + l];
        }
    }
}
#endif

// direct: per tile of J latitudes (J contiguous streams of polynomials, as the inverse kernel's columns, the next tile
// prefetched), the R x J values of A (leading dimension ld) held, and per block of NLV vectors along the polynomials:
// the R x NLV partial sums loaded from Ct (R x k), J polynomial vectors each multiplied by the R rows, stored back.
// R x NLV is 8 or 16 (independent accumulators: FMA latency hidden)
template <int R, typename Value, typename Acc>
struct ProductTransposed {
    static constexpr int J = 4;

    template <InstructionSet I>
    static constexpr int vectors() {
        return I == InstructionSet::avx2 ? (R <= 1 ? 8 : R <= 2 ? 4 : R <= 4 ? 2 : 1) : (R <= 1 ? 4 : 2);
    }

    template <InstructionSet I>
    static ATLAS_TRANS_MP_INLINE void run(InstructionSetTag<I>, const Acc* A, const Value* B, Acc* C, size_t k,
                                          int n, Acc* Ct, int ld) {
        constexpr int NLV = vectors<I>();
#if defined(__x86_64__)
        if constexpr (I == InstructionSet::avx2 && std::is_same_v<Value, float> && std::is_same_v<Acc, double>) {
            return product_transposed_mixed_avx2<R, NLV, J>(A, B, C, k, n, Ct, ld);
        }
#endif
        using V            = typename VectorOf<Acc>::type;
        constexpr int W    = int(sizeof(V) / sizeof(Acc));
        constexpr size_t L = size_t(NLV) * size_t(W);
        std::fill(Ct, Ct + size_t(R) * k, Acc(0));

        auto pass = [&](int j0, auto tile) __attribute__((always_inline)) {
            constexpr int Jt = decltype(tile)::value;
            const Value* b[Jt];
            Acc a[R][Jt];
            Broadcast<I, Acc> av[R][Jt]{};  // (see SimdMP.h)
            ATLAS_TRANS_MP_UNROLL
            for (int c = 0; c < Jt; ++c) {
                b[c] = B + k * size_t(j0 + c);
                ATLAS_TRANS_MP_UNROLL
                for (int r = 0; r < R; ++r) {
                    a[r][c]  = A[size_t(r) + size_t(ld) * size_t(j0 + c)];
                    broadcast<I>(a[r][c], av[r][c]);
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
                            acc[r][q] += av[r][c] * bv;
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
};
#endif

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

template <typename Value>
void legendre_product(const InstructionSet isa, const Value* A, const Value* B, Value* C, int m, size_t k, int n,
                      Value* work) {
#if ATLAS_TRANS_MP_VECTORS
    if (const int pass = rows_per_pass(isa, m); pass > 0) {
        for (int r0 = 0; r0 < m; r0 += pass) {
            with_rows(std::min(pass, m - r0), [&](auto rows) {
                dispatch<Product<decltype(rows)::value, Value>>(isa, A + r0, B, C + r0, k, n, work, m);
            });
        }
        return;
    }
#endif
    product_scalar(A, B, C, m, k, n, work);
}

template <typename Value, typename Acc>
void legendre_product_transposed(const InstructionSet isa, const Acc* A, const Value* B, Acc* C, int m, size_t k,
                                 int n, Acc* work) {
#if ATLAS_TRANS_MP_VECTORS
    if (const int pass = rows_per_pass(isa, m); pass > 0) {
        for (int r0 = 0; r0 < m; r0 += pass) {
            with_rows(std::min(pass, m - r0), [&](auto rows) {
                dispatch<ProductTransposed<decltype(rows)::value, Value, Acc>>(isa, A + r0, B, C + r0, k, n, work, m);
            });
        }
        return;
    }
#endif
    product_transposed_scalar(A, B, C, m, k, n, work);
}

int legendre_product_rows_max(const InstructionSet isa) {
    return isa == InstructionSet::avx2 ? 16 : 2;
}

template void legendre_product(InstructionSet, const double*, const double*, double*, int, size_t, int, double*);
template void legendre_product(InstructionSet, const float*, const float*, float*, int, size_t, int, float*);
template void legendre_product_transposed(InstructionSet, const double*, const double*, double*, int, size_t, int,
                                          double*);
template void legendre_product_transposed(InstructionSet, const float*, const float*, float*, int, size_t, int,
                                          float*);
template void legendre_product_transposed(InstructionSet, const double*, const float*, double*, int, size_t, int,
                                          double*);

}  // namespace trans::mp
}  // namespace atlas
