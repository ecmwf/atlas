/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#pragma once

// Internal to the "mp" backend (TransMP*.cc)

#include <cstddef>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

#include "atlas/library/config.h"
#include "atlas/trans/Cache.h"
#include "atlas/trans/mp/LegendreOnTheFlyMP.h"
#include "atlas/trans/mp/SimdMP.h"
#include "atlas/trans/mp/TransMP.h"
#include "atlas/trans/mp/TransMPCache.h"
#include "atlas/trans/mp/TransMPDetail.h"
#include "atlas/trans/mp/TransMPGeometry.h"

namespace atlas::trans::mp {

/// The Legendre polynomials of a structured grid's latitudes, in the working precision: tables (computed, or read
/// from a Legendre cache) or generated on the fly (see LegendreOnTheFly); and the Legendre transforms, between
/// spectral coefficients and the Fourier coefficients of each latitude
class TransMP::Legendre {
public:
    enum class MatrixMultiply
    {
        automatic,       // built-in kernel for few rows, BLAS GEMM otherwise
        builtin_kernel,  // built-in kernel
        blas             // BLAS GEMM
    };

    struct Options {
        bool on_the_fly;
        bool tables_recurrence;  // tables computed by the recurrence of LegendreOnTheFly (or Belousov's)
        MatrixMultiply matrix_multiply;
        double polar_cutoff;         // < 0: automatic, 0: off (see cut_negligible_latitudes)
        std::string write;           // the cache (the tables if any, and wisdom), to this file
        bool export_cache;           // the cache, in memory (see exported)
        std::string wisdom;          // FFT wisdom to cache (see TransMPCache.h)
        LegendreOnTheFly::Options otf;  // fused products, and the instruction set of all kernels
        int otf_blas_rows{16};       // the fewest rows multiplied by BLAS in fp64 (if available)
        int otf_tile{32};            // latitudes per tile (BLAS)
    };

    /// The options of a configuration (see TransMP), validated
    /// @param cache_tables if the transform is given a cache with tables
    static Options options(const eckit::Configuration&, bool cache_tables);

    /// @param cache whose tables to use (if any), which must outlive this
    Legendre(const Geometry&, int truncation, Precision, const CacheContents& cache, const Options&);

    /// Inverse Legendre transform, in the working precision Value: the Fourier coefficients (laid out by fourier_index)
    /// at the nlats rows of the grid, from spectral coefficients
    template <typename Value, typename SpValue>
    void inverse(int nlats, const std::vector<detail::SpectralField<SpValue>>& spectra, Value scl_fourier[]) const;

    /// Direct Legendre transform (Gaussian quadrature), or the adjoint of the inverse: with polynomials in the working
    /// precision Value, accumulated in Acc
    template <typename Value, typename Acc, typename SpValue>
    void direct(int nlats, const Acc scl_fourier[], const std::vector<detail::SpectralOutput<SpValue>>& spectra,
                Direction) const;

    /// Polynomials of a zonal wavenumber at one of their latitudes, as the tables: symmetric and antisymmetric, each
    /// in descending n
    void polynomials(int m, idx_t lat, double sym[], double asym[]) const;

    bool on_the_fly() const { return bool(otf_); }

    /// The cache, if asked to export it
    const Cache& exported() const { return exported_; }

private:
    // Tables (the symmetric and antisymmetric polynomials): in a Legendre cache, or held here
    template <typename Value>
    struct Tables {
        const Value* sym{nullptr};
        const Value* asym{nullptr};
        detail::AlignedArray<Value> sym_held;
        detail::AlignedArray<Value> asym_held;
    };

    template <typename Value>
    const Tables<Value>& tables() const {
        if constexpr (std::is_same_v<Value, float>) {
            return fp32_;
        }
        else {
            return fp64_;
        }
    }

    template <typename Value>
    void setup_tables(Tables<Value>&, const CacheContents& cache, const Options&);

    template <typename Value>
    void cut_negligible_latitudes(const Tables<Value>&, double cutoff);

    void cut_negligible_latitudes_on_the_fly(double cutoff, double u);

    // the Legendre products: with tables by the built-in kernel (or BLAS), on the fly by BLAS (or fused)
    bool builtin_kernel(int nb_fields) const;
    bool on_the_fly_blas(int nrows, bool fp32) const;

    // latitudes of the polynomials used for a zonal wavenumber (those nearest the equator)
    int nlats_m(int jm) const { return geometry_.nlatsLegReduced - nlat0_[jm]; }

    const Geometry& geometry_;
    const int truncation_;
    const Precision precision_;
    const MatrixMultiply matrix_multiply_;
    const InstructionSet instruction_set_;  // of the kernels (see SimdMP.h)
    const int otf_blas_rows_;
    const int otf_tile_;

    // Per zonal wavenumber, the first latitude used (see Geometry), after those whose polynomials are negligible
    std::vector<idx_t> nlat0_;

    Tables<double> fp64_;  // if the working precision is fp64
    Tables<float> fp32_;   // if the working precision is fp32
    std::vector<size_t> sym_begin_;  // of each zonal wavenumber in the tables
    std::vector<size_t> asym_begin_;
    std::unique_ptr<LegendreOnTheFly> otf_;  // instead of tables
    Cache exported_;
};

}  // namespace atlas::trans::mp
