/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/LegendreSourceMP.h"

#include <algorithm>
#include <type_traits>
#include <utility>

#include "atlas/library/defines.h"
#include "atlas/trans/mp/LegendreProductsMP.h"
#include "atlas/trans/mp/TransMPDetail.h"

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

using detail::num_n;
using detail::PooledBuffer;

namespace {

#if ATLAS_HAVE_BLAS
// BLAS GEMM, C (m x n) = A op(B) + beta C with A not transposed, in fp64 or fp32 (leading dimensions at least 1, as
// BLAS requires of empty matrices too)
void gemm(const char transb, const int m, const int n, const int k, const double* A, const int lda, const double* B,
          const int ldb, const double beta, double* C, const int ldc) {
    const char transa  = 'N';
    const double alpha = 1;
    dgemm_(&transa, &transb, &m, &n, &k, &alpha, A, &lda, B, &ldb, &beta, C, &ldc);
}

void gemm(const char transb, const int m, const int n, const int k, const float* A, const int lda, const float* B,
          const int ldb, const float beta, float* C, const int ldc) {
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

// each zonal wavenumber's block of a table starts at a multiple of 8 values
size_t add_padding(size_t n) {
    return (n + 7) / 8 * 8;
}

// --------------------------------------------------------------------------------------------------------------------

template <typename Value>
class Tables final : public LegendreSource<Value> {
public:
    Tables(const LegendreTablesLayout& layout, const Value sym[], const Value asym[], MatrixMultiply matrix_multiply,
           InstructionSet instruction_set):
        layout_(layout),
        sym_(sym),
        asym_(asym),
        matrix_multiply_(matrix_multiply),
        instruction_set_(instruction_set) {}

    std::unique_ptr<typename LegendreSource<Value>::Products> products(int nrows_max) const override {
        return std::make_unique<Products>(*this, nrows_max);
    }

    void polynomials(int m, int lat, double sym[], double asym[]) const override {
        std::copy_n(sym_ + layout_.sym(m, lat), layout_.nsym(m), sym);
        std::copy_n(asym_ + layout_.asym(m, lat), layout_.nasym(m), asym);
    }

private:
    // The products are memory-bound on streaming the polynomials for few rows, where the built-in kernels are faster
    // than a general-purpose GEMM, and compute-bound for more; without BLAS, the kernels
    bool builtin_kernel(int nrows_max) const {
        return matrix_multiply_ == MatrixMultiply::builtin_kernel || not ATLAS_HAVE_BLAS ||
               (matrix_multiply_ == MatrixMultiply::automatic &&
                nrows_max <= legendre_product_rows_max(instruction_set_));
    }

    class Products final : public LegendreSource<Value>::Products {
    public:
        Products(const Tables& tables, int nrows_max):
            tables_(tables),
            kernel_(tables.builtin_kernel(nrows_max)),
            transposed_(kernel_ ? size_t(nrows_max) * tables.layout_.nsym(0) : 0) {}

        const char* matrix_multiply() const override { return kernel_ ? "builtin-kernel" : "blas"; }

        void inverse(int m, int lat0, int nlats, int nrows, const Value spectra_sym[], const Value spectra_asym[],
                     Value fourier_sym[], Value fourier_asym[]) override {
            const auto& layout = tables_.layout_;
            multiply(spectra_sym, tables_.sym_ + layout.sym(m, lat0), fourier_sym, nrows, layout.nsym(m), nlats);
            multiply(spectra_asym, tables_.asym_ + layout.asym(m, lat0), fourier_asym, nrows, layout.nasym(m), nlats);
        }

        void direct(int m, int lat0, int nlats, int nrows, const Value fourier_sym[], const Value fourier_asym[],
                    Value spectra_sym[], Value spectra_asym[]) override {
            const auto& layout = tables_.layout_;
            multiply_transposed(fourier_sym, tables_.sym_ + layout.sym(m, lat0), spectra_sym, nrows, layout.nsym(m),
                                nlats);
            multiply_transposed(fourier_asym, tables_.asym_ + layout.asym(m, lat0), spectra_asym, nrows,
                                layout.nasym(m), nlats);
        }

    private:
        // C (m x n) = A (m x k) B, with B the k polynomials at n latitudes
        void multiply(const Value* A, const Value* B, Value* C, int m, size_t k, int n) {
            if (kernel_) {
                legendre_product(tables_.instruction_set_, A, B, C, m, k, n, transposed_.data());
                return;
            }
#if ATLAS_HAVE_BLAS
            blas_gemm(A, B, C, m, k, n);
#endif
        }

        // C (m x k) = A (m x n) B^T
        void multiply_transposed(const Value* A, const Value* B, Value* C, int m, size_t k, int n) {
            if (kernel_) {
                legendre_product_transposed(tables_.instruction_set_, A, B, C, m, k, n, transposed_.data());
                return;
            }
#if ATLAS_HAVE_BLAS
            blas_gemm_t(A, B, C, m, k, n);
#endif
        }

        const Tables& tables_;
        const bool kernel_;
        PooledBuffer<Value> transposed_;  // (the kernels' workspace)
    };

    const LegendreTablesLayout layout_;
    const Value* const sym_;
    const Value* const asym_;
    const MatrixMultiply matrix_multiply_;
    const InstructionSet instruction_set_;
};

// --------------------------------------------------------------------------------------------------------------------

template <typename Value>
class OnTheFly final : public LegendreSource<Value> {
public:
    OnTheFly(std::shared_ptr<const LegendreOnTheFly> recurrence, MatrixMultiply matrix_multiply, int blas_rows,
             int tile):
        recurrence_(std::move(recurrence)),
        matrix_multiply_(matrix_multiply),
        blas_rows_(blas_rows),
        tile_(tile) {}

    std::unique_ptr<typename LegendreSource<Value>::Products> products(int nrows_max) const override {
        return std::make_unique<Products>(*this, nrows_max);
    }

    void polynomials(int m, int lat, double sym[], double asym[]) const override {
        recurrence_->columns(m, lat, 1, sym, asym);
    }

private:
    // Generating the polynomials fused with their products is fastest for few rows; for more, tiles of them
    // multiplied by BLAS are: from blas_rows_ rows in fp64, half as many in fp32, where BLAS multiplies at twice the
    // rate (AMD Rome, T1279: BLAS 1.1x fused at 8 and 12 rows)
    bool blas(int nrows_max) const {
        switch (matrix_multiply_) {
            case MatrixMultiply::blas:
                return true;  // (available, as the options are validated)
            case MatrixMultiply::builtin_kernel:
                return false;
            default:
                return ATLAS_HAVE_BLAS && nrows_max >= (std::is_same_v<Value, float> ? blas_rows_ / 2 : blas_rows_);
        }
    }

    class Products final : public LegendreSource<Value>::Products {
    public:
        Products(const OnTheFly& source, int nrows_max):
            recurrence_(*source.recurrence_),
            blas_(source.blas(nrows_max)),
            tile_(source.tile_),
            ld_(LegendreOnTheFly::tile_leading_dimension(tile_)),
            nsym_(num_n(recurrence_.truncation(), 0, true)),
            tile_sym_(blas_ ? ld_ * nsym_ : 0),
            tile_asym_(blas_ ? ld_ * nsym_ : 0),
            work_(blas_ ? 0 : recurrence_.workspace_size(nrows_max)) {}

        const char* matrix_multiply() const override { return blas_ ? "blas" : "builtin-kernel"; }

        void inverse(int m, int lat0, int nlats, int nrows, const Value spectra_sym[], const Value spectra_asym[],
                     Value fourier_sym[], Value fourier_asym[]) override {
            if (not blas_) {
                recurrence_.multiply(m, lat0, nlats, nrows, spectra_sym, spectra_asym, fourier_sym, fourier_asym,
                                     work_.data());
                return;
            }
#if ATLAS_HAVE_BLAS
            const size_t nsym  = num_n(recurrence_.truncation(), m, true);
            const size_t nasym = num_n(recurrence_.truncation(), m, false);
            for (int c0 = 0; c0 < nlats; c0 += tile_) {
                const int nb       = std::min(tile_, nlats - c0);
                const size_t first = size_t(nrows) * size_t(c0);
                recurrence_.tile(m, lat0 + c0, nb, ld_, tile_sym_.data(), tile_asym_.data());
                blas_gemm_bt(spectra_sym, tile_sym_.data(), fourier_sym + first, nrows, nsym, nb, ld_);
                blas_gemm_bt(spectra_asym, tile_asym_.data(), fourier_asym + first, nrows, nasym, nb, ld_);
            }
#endif
        }

        void direct(int m, int lat0, int nlats, int nrows, const Value fourier_sym[], const Value fourier_asym[],
                    Value spectra_sym[], Value spectra_asym[]) override {
            if (not blas_) {
                recurrence_.multiply_transposed(m, lat0, nlats, nrows, fourier_sym, fourier_asym, spectra_sym,
                                                spectra_asym, work_.data());
                return;
            }
#if ATLAS_HAVE_BLAS
            // (accumulated over the tiles)
            const size_t nsym  = num_n(recurrence_.truncation(), m, true);
            const size_t nasym = num_n(recurrence_.truncation(), m, false);
            for (int c0 = 0; c0 < nlats; c0 += tile_) {
                const int nb       = std::min(tile_, nlats - c0);
                const size_t first = size_t(nrows) * size_t(c0);
                recurrence_.tile(m, lat0 + c0, nb, ld_, tile_sym_.data(), tile_asym_.data());
                blas_gemm_nn(fourier_sym + first, tile_sym_.data(), spectra_sym, nrows, nsym, nb, ld_, c0 > 0);
                blas_gemm_nn(fourier_asym + first, tile_asym_.data(), spectra_asym, nrows, nasym, nb, ld_, c0 > 0);
            }
#endif
        }

    private:
        const LegendreOnTheFly& recurrence_;
        const bool blas_;
        const int tile_;
        const size_t ld_;    // the tiles' leading dimension
        const size_t nsym_;  // the most polynomials of a zonal wavenumber (m = 0, symmetric)
        PooledBuffer<Value> tile_sym_;
        PooledBuffer<Value> tile_asym_;
        PooledBuffer<double> work_;  // (the fused products' workspace)
    };

    const std::shared_ptr<const LegendreOnTheFly> recurrence_;
    const MatrixMultiply matrix_multiply_;
    const int blas_rows_;
    const int tile_;
};

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

LegendreTablesLayout::LegendreTablesLayout(const int truncation, const int nlats):
    truncation(truncation), nlats(nlats), sym_begin(1, 0), asym_begin(1, 0), size_sym(0), size_asym(0) {
    for (int m = 0; m <= truncation; m++) {
        size_sym += add_padding(nsym(m) * size_t(nlats));
        size_asym += add_padding(nasym(m) * size_t(nlats));
        sym_begin.push_back(size_sym);
        asym_begin.push_back(size_asym);
    }
}

size_t LegendreTablesLayout::nsym(const int m) const {
    return num_n(truncation, m, true);
}

size_t LegendreTablesLayout::nasym(const int m) const {
    return num_n(truncation, m, false);
}

template <typename Value>
void compute_legendre_tables(const LegendreTablesLayout& layout, const LegendreOnTheFly& recurrence, Value sym[],
                             Value asym[]) {
    for (int m = 0; m <= layout.truncation; m++) {
        recurrence.columns(m, 0, layout.nlats, sym + layout.sym_begin[size_t(m)], asym + layout.asym_begin[size_t(m)]);
        std::fill(sym + layout.sym(m, layout.nlats), sym + layout.sym_begin[size_t(m) + 1], Value(0));
        std::fill(asym + layout.asym(m, layout.nlats), asym + layout.asym_begin[size_t(m) + 1], Value(0));
    }
}

template <typename Value>
std::unique_ptr<LegendreSource<Value>> legendre_tables(const LegendreTablesLayout& layout, const Value sym[],
                                                       const Value asym[], const MatrixMultiply matrix_multiply,
                                                       const InstructionSet instruction_set) {
    return std::make_unique<Tables<Value>>(layout, sym, asym, matrix_multiply, instruction_set);
}

template <typename Value>
std::unique_ptr<LegendreSource<Value>> legendre_on_the_fly(std::shared_ptr<const LegendreOnTheFly> recurrence,
                                                           const MatrixMultiply matrix_multiply, const int blas_rows,
                                                           const int tile) {
    return std::make_unique<OnTheFly<Value>>(std::move(recurrence), matrix_multiply, blas_rows, tile);
}

#define ATLAS_TRANS_MP_LEGENDRE_SOURCE(Value)                                                                          \
    template void compute_legendre_tables(const LegendreTablesLayout&, const LegendreOnTheFly&, Value[], Value[]);     \
    template std::unique_ptr<LegendreSource<Value>> legendre_tables(const LegendreTablesLayout&, const Value[],        \
                                                                    const Value[], MatrixMultiply, InstructionSet);    \
    template std::unique_ptr<LegendreSource<Value>> legendre_on_the_fly(std::shared_ptr<const LegendreOnTheFly>,       \
                                                                        MatrixMultiply, int, int)

ATLAS_TRANS_MP_LEGENDRE_SOURCE(double);
ATLAS_TRANS_MP_LEGENDRE_SOURCE(float);

}  // namespace atlas::trans::mp
