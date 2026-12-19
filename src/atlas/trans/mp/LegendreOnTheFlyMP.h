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
#include <vector>

#include "atlas/trans/mp/SimdMP.h"

namespace atlas {
namespace trans::mp {

/// @class LegendreOnTheFly
///
/// The associated Legendre polynomials P(m, n) (IFS normalisation) of a truncation at a set of latitudes, generated on
/// the fly by the three-term recurrence along n, instead of tables: as tables (or tiles) of the polynomials, or fused
/// with the Legendre products (generated in registers as multiplied, never stored).
///
/// The recurrence P(m, n) = a(m, n) x P(m, n - 1) - b(m, n) P(m, n - 2), x = cos(colatitude), is run as
///   Q(m, n) = c(m, n) Q(m, n - 1) - Q(m, n - 2),  c(m, n) = alpha(m, n) - alpha(m, n) u,  P(m, n) = W(m, n) Q(m, n)
/// with u = 1 - x = 2 sin^2(colatitude / 2), W(m, n) = b(m, n) W(m, n - 2) (W(m, m) = W(m, m + 1) = 1) and
/// alpha(m, n) = a(m, n) W(m, n - 1) / W(m, n): two operations per step (one FMA on the critical path), where the
/// recurrence of P takes three. W is latitude-independent and of order one (0.14 to 1.13 up to T7999): it is applied
/// to the spectra (inverse products) or to the results (direct products), not to the polynomials.
///
/// Accuracy: alpha and W are computed in double-double arithmetic from their exact rational squares, so each is
/// rounded once; c is rounded per n and latitude independently (x rounded once, as 1 - u, would shift the latitude
/// coherently for all n, an error growing as n^2 near the poles). Against an extended precision recurrence at the same
/// latitudes (T1279, all m, n and latitudes): max abs error 4e-11, rms 5e-14 (as P with fp64 coefficients:
/// 4e-10, 3e-13). P(m, m) at each latitude is computed in double-double too, from sin^2(colatitude) = u (2 - u).
/// The recurrence's rounding grows as ~n u near the poles for low m (T1279: 2e-12 relative), where Belousov's method
/// (compute_legendre_polynomials) is accurate to ~u; the transforms' results are alike to their own rounding.
///
/// P(m, m) can be below the fp64 range at high m near the poles: it is then kept scaled by 2^(900 e), and rescaled as
/// the recurrence grows; values while e > 0 (below 2^-900) are zero. Latitudes are generated in groups (vector lanes,
/// on the instruction set of SimdMP.h; latitude by latitude with InstructionSet::scalar).
///
/// Layouts, per zonal wavenumber m: polynomials split into symmetric (even n - m) and antisymmetric (odd n - m)
/// parts, each in descending n, as the "mp" tables; spectra and Fourier coefficients with rows (real and imaginary
/// parts of fields) contiguous, leading dimension the number of rows.
class LegendreOnTheFly {
public:
    /// fused products' blocking: rows per block (1 to 4), latitudes per block in vectors of 4 (1, 2 or 4; 0: by the
    /// number of rows and the instruction set); the instruction set of the kernels (default: the CPU's best)
    struct Options {
        int rows                      = 4;
        int nv                        = 0;
        InstructionSet instruction_set = detected_instruction_set();
    };

    /// @param truncation the polynomials' truncation
    /// @param nlats number of latitudes
    /// @param lats latitudes (radians) of the northern hemisphere (the southern follow by parity: P(m, n)(-x) =
    ///             (-1)^(n - m) P(m, n)(x)); u = 1 - x keeps its relative accuracy towards the pole
    LegendreOnTheFly(int truncation, int nlats, const double lats[], const Options&);

    int truncation() const { return trc_; }

    /// memory held (bytes)
    size_t footprint() const;

    /// polynomials of m at latitudes lat0 .. lat0 + nb - 1, as tables: per latitude the symmetric (antisymmetric)
    /// polynomials, nsym (nasym) values
    template <typename Value>
    void columns(int m, int lat0, int nb, Value sym[], Value asym[]) const;

    /// the least distance between the n of a tile of nb latitudes (whole groups of latitudes are written)
    static size_t tile_leading_dimension(int nb) { return size_t(nb + tile_group - 1) / tile_group * tile_group; }

    /// polynomials of m at latitudes lat0 .. lat0 + nb - 1, as a tile: per n (symmetric, antisymmetric) the latitudes
    /// contiguous, ld apart (ld >= tile_leading_dimension(nb))
    template <typename Value>
    void tile(int m, int lat0, int nb, size_t ld, Value sym[], Value asym[]) const;

    /// workspace (values) of multiply and multiply_transposed
    size_t workspace_size(int nrows) const;

    /// inverse products, fused: Fourier coefficients C (nrows by latitudes lat0 .. lat0 + nb - 1) = spectra A (nrows
    /// by n) x the polynomials of m
    template <typename Value>
    void multiply(int m, int lat0, int nb, int nrows, const Value Asym[], const Value Aasym[], Value Csym[],
                  Value Casym[], double work[]) const;

    /// direct products, fused: spectra C (nrows by n) = Fourier coefficients A (nrows by latitudes lat0 .. lat0 + nb -
    /// 1) x the polynomials of m transposed (accumulated in fp64)
    template <typename Acc>
    void multiply_transposed(int m, int lat0, int nb, int nrows, const Acc Asym[], const Acc Aasym[], Acc Csym[],
                             Acc Casym[], double work[]) const;

private:
    static constexpr int tile_group = 16;  // latitudes generated together for tables and tiles (4 vectors of 4)

    struct Wavenumber;  // the coefficients of m from a latitude
    Wavenumber wavenumber(int m, int lat0) const;

    int trc_;
    int nlats_;
    Options options_;
    std::vector<double> u_;      // u = 1 - x, per latitude
    std::vector<double> alpha_;  // alpha(m, n), indexed as the spectral coefficients (from n = m)
    std::vector<double> w_;      // W(m, n), as alpha
    std::vector<double> pmm_;    // P(m, m) 2^(900 e), per m, latitude
    std::vector<int> pmm_exp_;   // e > 0 where P(m, m) is below 2^-900
};

}  // namespace trans::mp
}  // namespace atlas
