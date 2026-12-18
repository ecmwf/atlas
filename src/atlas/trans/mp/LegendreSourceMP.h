/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include "atlas/trans/mp/LegendreOnTheFlyMP.h"
#include "atlas/trans/mp/SimdMP.h"

namespace atlas::trans::mp {

/// How the Legendre products are multiplied
enum class MatrixMultiply
{
    automatic,       // the built-in kernels for few rows, BLAS GEMM otherwise
    builtin_kernel,  // the built-in kernels
    blas             // BLAS GEMM
};

/// Where the Legendre polynomials of a hemisphere's latitudes come from, in the working precision Value, and their
/// products with the rows (real and imaginary parts of fields) of a transform, one zonal wavenumber m at a time.
///
/// There are two, of different numerics: tables of the polynomials (computed once, or from a Legendre cache), and
/// the polynomials generated on the fly as they are multiplied (no memory nor cache for them). They give the same
/// transforms to rounding.
///
/// Layouts, per m: the polynomials split in their parts symmetric and antisymmetric about the equator (even and odd
/// n - m), each in descending n; spectra and Fourier coefficients column-major, of leading dimension the rows.
template <typename Value>
class LegendreSource {
public:
    /// The products of one transform, with their workspace
    class Products {
    public:
        virtual ~Products() = default;

        /// Which matrix multiplication these are by ("builtin-kernel" or "blas")
        virtual const char* matrix_multiply() const = 0;

        /// Inverse: the Fourier coefficients (nrows by nlats latitudes from lat0) = spectra (nrows by n) x polynomials
        virtual void inverse(int m, int lat0, int nlats, int nrows, const Value spectra_sym[],
                             const Value spectra_asym[], Value fourier_sym[], Value fourier_asym[]) = 0;

        /// Direct (and the adjoint of the inverse): spectra (nrows by n) = Fourier coefficients (nrows by nlats
        /// latitudes from lat0) x polynomials transposed
        virtual void direct(int m, int lat0, int nlats, int nrows, const Value fourier_sym[],
                            const Value fourier_asym[], Value spectra_sym[], Value spectra_asym[]) = 0;
    };

    virtual ~LegendreSource() = default;

    /// @param nrows_max the most rows of the transform's products (two per field)
    virtual std::unique_ptr<Products> products(int nrows_max) const = 0;

    /// The polynomials of m at a latitude, symmetric and antisymmetric
    virtual void polynomials(int m, int lat, double sym[], double asym[]) const = 0;
};

/// Tables of the polynomials (of a truncation, at a number of latitudes): the symmetric and the antisymmetric ones,
/// each per zonal wavenumber a block of latitudes by polynomials, starting at a multiple of 8 values
struct LegendreTablesLayout {
    LegendreTablesLayout(int truncation, int nlats);

    size_t nsym(int m) const;
    size_t nasym(int m) const;
    size_t sym(int m, int lat) const { return sym_begin[size_t(m)] + size_t(lat) * nsym(m); }
    size_t asym(int m, int lat) const { return asym_begin[size_t(m)] + size_t(lat) * nasym(m); }

    int truncation;
    int nlats;
    std::vector<size_t> sym_begin;  // of each zonal wavenumber, and the size at the end
    std::vector<size_t> asym_begin;
    size_t size_sym;
    size_t size_asym;
};

/// The tables computed (by the recurrence of the polynomials on the fly: the same polynomials either way), with
/// their padding zero, so that caches are reproducible
template <typename Value>
void compute_legendre_tables(const LegendreTablesLayout&, const LegendreOnTheFly&, Value sym[], Value asym[]);

/// Tables (which must outlive this), multiplied by the built-in kernels (few rows: memory-bound) or BLAS GEMM
template <typename Value>
std::unique_ptr<LegendreSource<Value>> legendre_tables(const LegendreTablesLayout&, const Value sym[],
                                                       const Value asym[], MatrixMultiply, InstructionSet);

/// Polynomials on the fly, fused with the products (few rows) or in tiles of latitudes multiplied by BLAS GEMM
/// @param blas_rows the fewest rows multiplied by BLAS in fp64 (half as many in fp32), if automatic
/// @param tile latitudes per tile
template <typename Value>
std::unique_ptr<LegendreSource<Value>> legendre_on_the_fly(std::shared_ptr<const LegendreOnTheFly>, MatrixMultiply,
                                                           int blas_rows, int tile);

}  // namespace atlas::trans::mp
