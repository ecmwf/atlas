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
/// points.
///
/// There are two, of different numerics: FFTs (in fp64 or fp32, "fft_precision") of the rows of the global grid, of
/// which the grid's rows are a window (regular grids: all rows of a field at once); and, for regular grids without
/// FFT (regional grids not nested in a global grid, whose rows FFTs cannot sample; or "fft": "OFF"), the product
/// with the matrix of the Fourier transform at the grid's longitudes, in fp64 and inverse only.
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

    /// Fourier coefficients (laid out by fourier_index, in the working precision of the Legendre transforms) to
    /// grid points
    void inverse(int nb_fields, const double scl_fourier[], double* const gp_fields[]) const;
    void inverse(int nb_fields, const float scl_fourier[], double* const gp_fields[]) const;

    /// Grid points (the first nb_wind_fields fields divided by cos(latitude), each field less its mean) to Fourier
    /// coefficients (direct), or the adjoint of the inverse
    void direct(int nb_fields, int nb_wind_fields, const double* const gp_fields[], const std::vector<double>& means,
                double scl_fourier[], Direction) const;
    void direct(int nb_fields, int nb_wind_fields, const double* const gp_fields[], const std::vector<double>& means,
                float scl_fourier[], Direction) const;

    ~Fourier();

private:
    class Transforms;  // of a grid, by one of:
    template <typename Real>
    class FFTs;    // (Real: the precision of the FFTs)
    class Matrix;  // (without FFT)

    const std::unique_ptr<linalg::FFT> fft_;
    std::unique_ptr<Transforms> transforms_;
};

}  // namespace atlas::trans::mp
