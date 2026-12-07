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

#include "atlas/trans/mp/SimdMP.h"

namespace atlas {
namespace trans::mp {

// The Legendre products with tables of the polynomials, for few rows (real and imaginary parts of fields), where they
// are memory-bound on streaming the polynomials (a shape general-purpose GEMMs are not tuned for): explicitly
// vectorised kernels for the rows they are fast for (legendre_product_rows_max), a scalar implementation otherwise
// (any rows, and InstructionSet::scalar). Column-major matrices; the polynomials B (k x n): per latitude (column),
// the k polynomials of a zonal wavenumber.

/// inverse: C (m x n) = A (m x k) B; work: m k values
template <typename Value>
void legendre_product(InstructionSet, const Value* A, const Value* B, Value* C, int m, size_t k, int n, Value* work);

/// direct (and the adjoint of the inverse): C (m x k) = A (m x n) B^T, accumulated in Acc (the working precision, or
/// fp64 from fp32 polynomials); work: m k values
template <typename Value, typename Acc>
void legendre_product_transposed(InstructionSet, const Acc* A, const Value* B, Acc* C, int m, size_t k, int n,
                                 Acc* work);

/// the most rows for which the products are as fast as BLAS GEMM or faster (at the resolutions in use, up to T1279)
int legendre_product_rows_max(InstructionSet);

}  // namespace trans::mp
}  // namespace atlas
