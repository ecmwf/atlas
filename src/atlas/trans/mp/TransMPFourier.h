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

#include <memory>
#include <string>
#include <vector>

#include "atlas/grid/StructuredGrid.h"
#include "atlas/library/config.h"
#include "atlas/linalg/fft.h"
#include "atlas/trans/mp/TransMP.h"
#include "atlas/trans/mp/TransMPDetail.h"

namespace atlas::trans::mp {

/// The Fourier transforms of a structured grid's rows, between the Fourier coefficients of each latitude and grid
/// points, in fp64 or fp32 ("fft_precision"): FFTs of the rows of the global grid (regular grids: all rows of a field at once), of which the
/// grid's rows are a window; without FFT (regular grids only, inverse only), by the matrix of the Fourier transform
class TransMP::Fourier {
public:
    /// The FFT of a configuration ("fft", see TransMP): "OFF", or the name of a backend of the build (see
    /// linalg/fft/Backend.h)
    static std::string backend_name(const eckit::Configuration&);

    /// The FFT of a configuration; none if "OFF"
    static std::unique_ptr<linalg::FFT> backend(const eckit::Configuration&);

    /// If the FFTs are in single precision ("fft_precision")
    static bool fp32(const eckit::Configuration&);

    /// If the FFT of a configuration has wisdom of its plans (as "fftw-measure"), which its cache then holds
    static bool has_wisdom(const eckit::Configuration&);

    /// @param fft not used on grids not nested in a global grid
    /// @param wisdom of the FFT's plans (of a cache, if any), for the FFTs that have it
    Fourier(const Grid&, const Geometry&, int truncation, std::unique_ptr<linalg::FFT> fft, bool fp32,
            const char* wisdom);

    /// "OFF" without FFT
    const std::string& backend() const;

    /// The FFT's wisdom of its plans, to cache (none if it has none)
    std::string wisdom() const;

    bool fft() const { return bool(fft_); }

    /// Fourier coefficients (laid out by fourier_index) to grid points
    template <typename Value, typename GpValue>
    void inverse(int nb_fields, const Value scl_fourier[], GpValue* const gp_fields[]) const;

    /// Grid points (the first nb_wind_fields fields divided by cos(latitude), each field less its mean) to Fourier
    /// coefficients (direct), or the adjoint of the inverse
    template <typename Acc, typename GpValue>
    void direct(int nb_fields, int nb_wind_fields, const GpValue* const gp_fields[], const std::vector<double>& means,
                Acc scl_fourier[], Direction) const;

private:
    template <typename Real>
    void plan(const StructuredGrid& gs_global, const Geometry&, bool forward);

    // (Real: the FFTs' precision)
    template <typename Real, typename Value, typename GpValue>
    void inverse_fft(int nb_fields, const Value scl_fourier[], GpValue* const gp_fields[]) const;

    template <typename Value, typename GpValue>
    void inverse_dft(int nb_fields, const Value scl_fourier[], GpValue* const gp_fields[]) const;

    template <typename Real, typename Acc, typename GpValue>
    void direct_fft(int nb_fields, int nb_wind_fields, const GpValue* const gp_fields[],
                    const std::vector<double>& means, Acc scl_fourier[], Direction) const;

    template <typename Real, typename Value, typename GpValue>
    void inverse_regular(int nb_fields, const Value scl_fourier[], GpValue* const gp_fields[]) const;

    template <typename Real, typename Value, typename GpValue>
    void inverse_reduced(int nb_fields, const Value scl_fourier[], GpValue* const gp_fields[]) const;

    const StructuredGrid grid_;
    const bool regular_;  // the global grid
    const int truncation_;
    std::unique_ptr<linalg::FFT> fft_;
    const bool fp32_;  // FFTs in single precision
    detail::AlignedArray<double> dft_;  // without FFT: the matrix of the Fourier transform

    // The grid's rows in those of the global grid (regular grids: as the first row)
    int nlonsMaxGlobal_;
    std::vector<idx_t> nlonsGlobal_;  // (reduced grids)
    std::vector<idx_t> jlonMin_;      // the global row's point of each row's first
    std::vector<double> lon0_;        // the global rows' first longitudes (radian) if any is not 0 (FFTs sample from 0)
};

}  // namespace atlas::trans::mp
