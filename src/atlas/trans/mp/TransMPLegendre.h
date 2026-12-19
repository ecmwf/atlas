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
#include "atlas/trans/mp/LegendreSourceMP.h"
#include "atlas/trans/mp/SimdMP.h"
#include "atlas/trans/mp/TransMP.h"
#include "atlas/trans/mp/TransMPCache.h"
#include "atlas/trans/mp/TransMPDetail.h"
#include "atlas/trans/mp/TransMPGeometry.h"

namespace atlas::trans::mp {

/// The Legendre transforms of a structured grid, between spectral coefficients and the Fourier coefficients of each
/// latitude, in the working precision.
///
/// Per zonal wavenumber m the transform is a product with the Legendre polynomials of one hemisphere's latitudes,
/// which a LegendreSource provides (tables, computed or of a Legendre cache; or on the fly). Here are what the two
/// have in common: the split of spectra in their parts symmetric and antisymmetric about the equator, so that both
/// hemispheres follow from one product each; the latitudes skipped where the polynomials of m are negligible; and
/// the Legendre cache, read, written or exported.
class TransMP::Legendre {
public:
    using MatrixMultiply = mp::MatrixMultiply;

    struct Options {
        bool on_the_fly;
        MatrixMultiply matrix_multiply;
        double polar_cutoff;         // < 0: automatic, 0: off (see cut_negligible_latitudes)
        std::string write;           // the cache (the tables if any, and wisdom), to this file
        bool export_cache;           // the cache, in memory (see exported)
        std::string wisdom;          // FFT wisdom to cache (see TransMPCache.h)
        LegendreOnTheFly::Options otf;  // fused products, and the instruction set of all kernels
        int otf_blas_rows{18};       // the fewest rows multiplied by BLAS (if available): more than 8 fields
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

    /// Direct Legendre transform (Gaussian quadrature), or the adjoint of the inverse, in the working precision Value
    template <typename Value, typename SpValue>
    void direct(int nlats, const Value scl_fourier[], const std::vector<detail::SpectralOutput<SpValue>>& spectra,
                Direction) const;

    /// Polynomials of a zonal wavenumber at one of their latitudes, as the tables: symmetric and antisymmetric, each
    /// in descending n
    void polynomials(int m, idx_t lat, double sym[], double asym[]) const;

    bool on_the_fly() const { return on_the_fly_; }

    /// The cache, if asked to export it
    const Cache& exported() const { return exported_; }

private:
    // The source of the polynomials in the working precision, and its tables if held here (not in a Legendre cache)
    template <typename Value>
    struct Polynomials {
        std::unique_ptr<LegendreSource<Value>> source;
        detail::AlignedArray<Value> sym_held;
        detail::AlignedArray<Value> asym_held;
    };

    template <typename Value>
    const LegendreSource<Value>& source() const {
        if constexpr (std::is_same_v<Value, float>) {
            return *fp32_.source;
        }
        else {
            return *fp64_.source;
        }
    }

    template <typename Value>
    void setup(Polynomials<Value>&, const CacheContents& cache, const Options&);

    template <typename Value>
    void setup_tables(Polynomials<Value>&, const CacheContents& cache, const Options&);

    void cache_wisdom_only(const CacheContents& cache, const Options&);

    void cut_negligible_latitudes(double cutoff);

    // The first latitude used per zonal wavenumber, after those whose polynomials are negligible
    std::vector<idx_t> first_latitudes(double cutoff) const;

    // latitudes of the polynomials used for a zonal wavenumber (those nearest the equator)
    int nlats_m(int jm) const { return geometry_.nlatsLegReduced - nlat0_[jm]; }

    const Geometry& geometry_;
    const int truncation_;
    const Precision precision_;

    // Per zonal wavenumber, the first latitude used (see Geometry), after those whose polynomials are negligible
    std::vector<idx_t> nlat0_;

    Polynomials<double> fp64_;  // if the working precision is fp64
    Polynomials<float> fp32_;   // if the working precision is fp32
    bool on_the_fly_;
    Cache exported_;
};

}  // namespace atlas::trans::mp
