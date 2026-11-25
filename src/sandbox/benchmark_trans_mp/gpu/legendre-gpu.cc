/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// legendre-gpu: the inverse Legendre products of trans "mp" on a GPU, OpenACC loops against cuBLAS, with the
// polynomials resident on the device, to choose how a GPU backend computes them.
//
// Per zonal wavenumber m, for the symmetric and antisymmetric parts: C (rows x lats) = A (rows x k) P (k x lats), with
// rows = 2 fields (real, imaginary), k = number of total wavenumbers of that parity, lats = latitudes of a hemisphere;
// sizes as in "mp" for T and an octahedral/full grid, without the latitude cut (an upper bound on the work).
//
// Variants (all on the same polynomials table, whose values are irrelevant to the timing):
//   cublas-N  one GEMM per product, table k-fastest (the "mp" CPU layout)
//   cublas-T  one GEMM per product, table latitude-fastest (B transposed)
//   acc       OpenACC: a gang per m, vector over latitudes (coalesced, latitude-fastest table), rows in registers
// Transfers (A to the device, C to the host, pageable memory) are timed separately: they do not depend on the variant.
//
// usage: legendre-gpu <T> <latitudes per hemisphere> [<niter>]    (e.g. 1279 1280: T1279 to O1280)

#include <openacc.h>

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#define CHECK_CUBLAS(x)                                                         \
    if ((x) != CUBLAS_STATUS_SUCCESS) {                                         \
        std::fprintf(stderr, "cuBLAS error %d at line %d\n", int(x), __LINE__); \
        std::exit(1);                                                           \
    }

namespace {

struct Product {
    size_t p;  // offset in the polynomials table
    size_t a;  // offset in A (rows x k)
    size_t c;  // offset in C (rows x lats)
    int k;
};

double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

template <typename T>
struct Traits;

template <>
struct Traits<double> {
    static constexpr const char* name = "fp64";
    static cublasStatus_t gemm(cublasHandle_t h, cublasOperation_t ta, cublasOperation_t tb, int m, int n, int k,
                               const double* alpha, const double* A, int lda, const double* B, int ldb,
                               const double* beta, double* C, int ldc) {
        return cublasDgemm(h, ta, tb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
    }
};

template <>
struct Traits<float> {
    static constexpr const char* name = "fp32";
    static cublasStatus_t gemm(cublasHandle_t h, cublasOperation_t ta, cublasOperation_t tb, int m, int n, int k,
                               const float* alpha, const float* A, int lda, const float* B, int ldb, const float* beta,
                               float* C, int ldc) {
        return cublasSgemm(h, ta, tb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
    }
};

// C = A P (device pointers), with P latitude-fastest (lats x k), rows (= NR) accumulated in registers
template <int NR, typename T>
void acc_products(const std::vector<Product>& products, const T* A, const T* P, T* C, int lats) {
    const Product* prod = products.data();
    const int nprod     = int(products.size());
#pragma acc parallel loop gang deviceptr(A, P, C) copyin(prod[0 : nprod]) vector_length(128)
    for (int jp = 0; jp < nprod; ++jp) {
        const size_t p = prod[jp].p;
        const size_t a = prod[jp].a;
        const size_t c = prod[jp].c;
        const int k    = prod[jp].k;
#pragma acc loop vector
        for (int jlat = 0; jlat < lats; ++jlat) {
            T sum[NR];
#pragma unroll
            for (int r = 0; r < NR; ++r) {
                sum[r] = 0;
            }
            for (int jk = 0; jk < k; ++jk) {
                const T pk = P[p + size_t(jlat) + size_t(lats) * jk];
#pragma unroll
                for (int r = 0; r < NR; ++r) {
                    sum[r] += A[a + r + size_t(NR) * jk] * pk;
                }
            }
#pragma unroll
            for (int r = 0; r < NR; ++r) {
                C[c + r + size_t(NR) * jlat] = sum[r];
            }
        }
    }
}

template <typename T>
void acc_dispatch(int rows, const std::vector<Product>& products, const T* A, const T* P, T* C, int lats) {
    switch (rows) {
        case 2:
            return acc_products<2>(products, A, P, C, lats);
        case 4:
            return acc_products<4>(products, A, P, C, lats);
        case 8:
            return acc_products<8>(products, A, P, C, lats);
        case 16:
            return acc_products<16>(products, A, P, C, lats);
        case 32:
            return acc_products<32>(products, A, P, C, lats);
    }
    std::fprintf(stderr, "acc: unsupported number of rows %d\n", rows);
    std::exit(1);
}

template <typename T>
void run(int truncation, int lats, int niter, cublasHandle_t handle, cudaStream_t stream) {
    // polynomials table: per m, the symmetric then antisymmetric part (k x lats each)
    std::vector<int> ks;
    size_t size_P = 0;
    for (int jm = 0; jm <= truncation; ++jm) {
        const int n = truncation + 1 - jm;  // total wavenumbers n = m..T
        for (int k : {(n + 1) / 2, n / 2}) {
            ks.push_back(k);
            size_P += size_t(k) * lats;
        }
    }

    T* P = static_cast<T*>(acc_malloc(size_P * sizeof(T)));
#pragma acc parallel loop deviceptr(P)
    for (size_t i = 0; i < size_P; ++i) {
        P[i] = T(1) / T(1 + (i % 1013));
    }

    double flops_per_row = 0;
    for (int k : ks) {
        flops_per_row += 2. * k * lats;
    }

    for (int fields : {1, 2, 4, 8, 16}) {
        const int rows = 2 * fields;
        std::vector<Product> products;
        size_t size_A = 0;
        size_t size_C = 0;
        size_t p      = 0;
        for (int k : ks) {
            products.push_back({p, size_A, size_C, k});
            p += size_t(k) * lats;
            size_A += size_t(rows) * k;
            size_C += size_t(rows) * lats;
        }

        std::vector<T> A(size_A);
        std::vector<T> C(size_C);
        std::vector<T> C_ref(size_C);
        for (size_t i = 0; i < size_A; ++i) {
            A[i] = T(std::sin(0.001 * double(i)));
        }
        T* a = A.data();
        T* c = C.data();

        // (data directives in lambdas crash nvc++ 26.1: the runtime API instead)
        T* d_A = static_cast<T*>(acc_copyin(a, size_A * sizeof(T)));
        T* d_C = static_cast<T*>(acc_create(c, size_C * sizeof(T)));

        auto timed = [&](auto&& f) {
            double best = 1e300;
            for (int it = 0; it <= niter; ++it) {  // the first is a warm-up
                cudaStreamSynchronize(stream);
                const double t0 = now();
                f();
                cudaStreamSynchronize(stream);
                acc_wait_all();
                if (it > 0) {
                    best = std::min(best, now() - t0);
                }
            }
            return best;
        };

        const T one  = 1;
        const T zero = 0;
        auto cublas  = [&](bool latitude_fastest) {
            for (const auto& pr : products) {
                if (latitude_fastest) {
                    CHECK_CUBLAS(Traits<T>::gemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, rows, lats, pr.k, &one,
                                                 d_A + pr.a, rows, P + pr.p, lats, &zero, d_C + pr.c, rows));
                }
                else {
                    CHECK_CUBLAS(Traits<T>::gemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rows, lats, pr.k, &one,
                                                 d_A + pr.a, rows, P + pr.p, std::max(pr.k, 1), &zero, d_C + pr.c,
                                                 rows));  // (k = 0, m = T antisymmetric: C = 0, ldb >= 1)
                }
            }
        };

        const double t_n = timed([&] { cublas(false); });
        const double t_t = timed([&] { cublas(true); });
        acc_update_self(c, size_C * sizeof(T));
        C_ref = C;
        const double t_acc = timed([&] { acc_dispatch(rows, products, d_A, P, d_C, lats); });
        acc_update_self(c, size_C * sizeof(T));

        double err = 0;
        double ref = 0;
        for (size_t i = 0; i < size_C; ++i) {
            err = std::max(err, std::abs(double(C[i]) - double(C_ref[i])));
            ref = std::max(ref, std::abs(double(C_ref[i])));
        }

        const double t_h2d = timed([&] { acc_update_device(a, size_A * sizeof(T)); });
        const double t_d2h = timed([&] { acc_update_self(c, size_C * sizeof(T)); });

        const double flops = flops_per_row * rows;
        for (auto [name, t] : {std::pair{"cublas-N", t_n}, std::pair{"cublas-T", t_t}, std::pair{"acc", t_acc}}) {
            std::printf(
                "RESULT T=%d lats=%d precision=%s fields=%d variant=%s products_s=%g gflops=%.1f "
                "table_gbs=%.1f h2d_s=%g d2h_s=%g h2d_bytes=%zu d2h_bytes=%zu acc_vs_cublasT_relerr=%g\n",
                truncation, lats, Traits<T>::name, fields, name, t, flops / t * 1e-9,
                double(size_P) * sizeof(T) / t * 1e-9, t_h2d, t_d2h, size_A * sizeof(T), size_C * sizeof(T),
                err / ref);
        }
        std::fflush(stdout);

        acc_delete(a, size_A * sizeof(T));
        acc_delete(c, size_C * sizeof(T));
    }

    acc_free(P);
}

}  // namespace

int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s <T> <latitudes per hemisphere> [<niter>]\n", argv[0]);
        return 1;
    }
    const int truncation = std::atoi(argv[1]);
    const int lats       = std::atoi(argv[2]);
    const int niter      = argc > 3 ? std::atoi(argv[3]) : 10;

    cublasHandle_t handle;
    CHECK_CUBLAS(cublasCreate(&handle));
    auto stream = static_cast<cudaStream_t>(acc_get_cuda_stream(acc_async_sync));
    CHECK_CUBLAS(cublasSetStream(handle, stream));

    run<double>(truncation, lats, niter, handle, stream);
    run<float>(truncation, lats, niter, handle, stream);

    cublasDestroy(handle);
    return 0;
}
