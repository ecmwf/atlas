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

#include <memory>
#include <vector>

#include "atlas/functionspace/Spectral.h"
#include "atlas/grid/Grid.h"
#include "atlas/grid/StructuredGrid.h"
#include "atlas/trans/detail/TransImpl.h"

namespace atlas {
namespace trans::mp {

namespace detail {
template <typename T>
struct SpectralField;
template <typename T>
struct SpectralOutput;
template <typename Field>
struct SpectralFields;
}  // namespace detail

//-----------------------------------------------------------------------------

/// Spherical harmonics transforms ("mp"), made for speed on one task: inverse transforms to any grid, and direct
/// transforms (and the adjoint of the inverse ones, for arrays) from Gaussian grids, global or cropped.
///
/// How it is put together. Structured grids (global, or regional as a crop of a global grid) are transformed by
/// parts, each of one concern:
/// - Geometry: where the grid's rows are among the latitudes of the Legendre polynomials;
/// - Legendre: spectral coefficients to and from the Fourier coefficients of each latitude, with polynomials from
///   tables or generated on the fly (LegendreSource);
/// - Fourier: Fourier coefficients to and from grid points, by FFTs or, without, by a matrix;
/// - VorDiv: vorticity and divergence to and from the spectral winds;
/// - Regional: direct transforms of cropped grids and of fields with missing values.
/// Unstructured grids (Unstructured) are transformed point by point, in fp64: slow, and for few points.
///
/// Precision. Input and output arrays are fp64. Two options choose what is computed in between, independently:
/// - "legendre_precision": "fp64" (default) or "fp32", of the Legendre transforms: polynomials (and their caches),
///   products (inverse and direct) and Fourier coefficients. Polynomials are computed in fp64, then rounded, and
///   vorticity/divergence to winds is in fp64. In "fp32" results are accurate to ~1e-7 (relative to the largest
///   value); the fewer the fields the more accurate, as few fields are multiplied by kernels that compute in fp64
/// - "fft_precision": "fp64" (default) or "fp32", of the FFTs, inverse and direct. An error if the FFT has no single
///   precision in this build (see linalg::fft::has_fp32). Faster with FFTW and MKL, not with pocketfft. Regional
///   grids transformed without FFT are in fp64 regardless
///
/// How the transforms are computed:
/// - "legendre": "on-the-fly" (default, unless given a Legendre cache with tables) or "table" (default given such a
///   cache; without one the tables are computed). On the fly the polynomials are generated per zonal wavenumber as
///   they are multiplied (see LegendreOnTheFly): no memory nor cache for them, and faster than tables for few fields
/// - "matrix_multiply": the Legendre products, "auto" (default: the built-in kernels up to 8 fields, BLAS GEMM for
///   more; without BLAS, the kernels), "builtin-kernel" or "blas" (requires atlas with BLAS). The kernels compute in
///   fp64: "legendre_precision" "fp32" is faster where BLAS multiplies, so for more than 8 fields, or with "blas"
/// - "polar_cutoff": polar latitudes skipped, per zonal wavenumber, where its Legendre polynomials are all below a
///   threshold: "auto" (default, see Legendre::cut_negligible_latitudes), "off", or the threshold (a number >= 0, 0
///   as "off")
/// - "fft": an FFT backend (see linalg/fft/Backend.h): "auto" (default: the library's, ATLAS_LINALG_FFT_BACKEND, else
///   the default of the build), "fftw-estimate" (or "FFTW"), "fftw-measure", "mkl" or "pocketfft"; or "OFF" (regular
///   grids only: the Fourier series summed at each longitude, by a matrix product). "fftw-measure" has faster FFTs,
///   of plans that take minutes to measure unless FFTW has wisdom of them: a Legendre cache created with it holds
///   that wisdom, and without it the plans are measured, with a warning. It requires FFTW with its threads library:
///   without (as with the FFTW interface of a vendor library) it is "fftw-estimate"
///
/// The Legendre cache ("write_legendre": to a file, which must not exist; "export_legendre": held in memory; see
/// LegendreCacheCreatorMP and TransMPCache.h) holds what is costly to make again: the tables if "legendre" is
/// "table", and FFT wisdom if "fft" is "fftw-measure". With neither there is nothing to cache: no file is written,
/// nothing is held (see LegendreCacheCreator::cacheable). A transform given a cache uses what it holds of what it
/// needs.
///
/// Other options: "precompute" (unstructured grids: the polynomials of all points computed once, default false) and
/// "warning" (as "local").
///
/// The environment sets the defaults of "legendre" and "fft" (ATLAS_TRANS_MP_LEGENDRE, ATLAS_LINALG_FFT_BACKEND) and,
/// for tuning and tests, the blocking of the on-the-fly products (ATLAS_TRANS_MP_OTF_BLOCK, _NV, _TILE, and
/// ATLAS_TRANS_MP_OTF_BLAS, the number of rows, two per field, from which "matrix_multiply" "auto" uses BLAS: see
/// TransMP::Legendre::options) and the instruction set of the vectorised kernels (ATLAS_TRANS_MP_SIMD, see
/// SimdMP.h: by default the CPU's best).
///
/// Threads. A transform uses the threads of OpenMP (OMP_NUM_THREADS; one in builds without OpenMP): zonal wavenumbers
/// in the Legendre transforms, and blocks of latitudes in the Fourier transforms, are shared between them, each
/// writing its own part of the result. Results do not depend on the number of threads. BLAS is to run on one thread
/// (as OPENBLAS_NUM_THREADS=1), not to compete with them. The number of threads is the caller's choice: the larger
/// the truncation the more are of use (measured: 8 at T159, 16 at T319, 32 at T639), and more than that is slower.
/// One transform can also be used by several threads at once: transforms keep no state between calls, their workspace
/// is per call and per thread, and they copy no atlas handles (whose reference counts are not thread-safe).
///
/// Direct transforms (Gaussian quadrature, with the Legendre tables and products of the inverse transforms):
/// - the (area-weighted) mean of each field is removed before the transform, in fp64, and added back to its (0, 0)
///   coefficient: rounding errors are relative to the field's variations, not its mean
/// - "regional_dirtrans": cropped grids, whose fields have no unique spherical harmonics, required:
///   - "fill": the fields extended to the global grid, from the nearest point of the area (row nearest in latitude,
///     then longitude) tapered to the area mean (winds: to zero) over "fill_width" degrees (default 720 /
///     truncation, two of the shortest wavelengths), then transformed: no edge, so little ringing (for filtering or
///     smoothing)
///   - "least_squares": the coefficients whose inverse transform best matches the area, regularised:
///     min |A s - g|^2 + lambda N |L s|^2, with A the (cropped) inverse transform, N the number of points of the global
///     grid and L^2 = diag(1 + (n (n + 1) / (T (T + 1)))^2) (winds: in stream function/velocity potential), by
///     (Jacobi-preconditioned) conjugate gradients from "fill"; "least_squares_lambda" (default 1e-6),
///     "least_squares_tolerance" (relative residual of the normal equations, default 1e-6 in fp64, 2e-6 in fp32),
///     "least_squares_max_iterations" (default 100). Coefficients barely present in the area are held by the
///     regularisation only: iterations grow as lambda^-1/2, the area's fit converging well before
/// - "missing_values": grid points that are NaN (missing values), for direct transforms: "throw" (default) or
///   "least_squares" (as regional_dirtrans "least_squares", fitting the other points only, from the fields with their
///   missing values set to their mean; winds: a point missing in u or v is missing in both; cropped grids need
///   regional_dirtrans "least_squares")
///
/// Not implemented (as "local"; the "ifs" backend has them): gradients (invtrans_grad), and the adjoints of Fields and
/// FieldSets (invtrans_adj, invtrans_grad_adj, invtrans_vordiv2wind_adj, dirtrans_adj, dirtrans_wind2vordiv_adj). The
/// adjoint of the inverse transform is implemented for arrays (invtrans_adj).

class TransMP : public trans::TransImpl {
public:
    enum class Precision
    {
        fp64,
        fp32
    };

    TransMP(const Grid&, const long truncation, const eckit::Configuration& = util::NoConfig());
    TransMP(const Grid&, const Domain&, const long truncation, const eckit::Configuration& = util::NoConfig());
    TransMP(const Cache&, const Grid&, const long truncation, const eckit::Configuration& = util::NoConfig());
    TransMP(const Cache&, const Grid&, const Domain&, const long truncation,
            const eckit::Configuration& = util::NoConfig());

    virtual ~TransMP() override;

    virtual int truncation() const override { return truncation_; }

    virtual size_t nb_spectral_coefficients() const override { return (truncation_ + 1) * (truncation_ + 2); }
    virtual size_t nb_spectral_coefficients_global() const override { return (truncation_ + 1) * (truncation_ + 2); }

    virtual const Grid& grid() const override { return grid_; }
    virtual const functionspace::Spectral& spectral() const override;

    virtual void invtrans(const Field& spfield, Field& gpfield,
                          const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans(const FieldSet& spfields, FieldSet& gpfields,
                          const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_grad(const Field& spfield, Field& gradfield,
                               const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_grad(const FieldSet& spfields, FieldSet& gradfields,
                               const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_vordiv2wind(const Field& spvor, const Field& spdiv, Field& gpwind,
                                      const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_adj(const Field& gpfield, Field& spfield,
                              const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_adj(const FieldSet& gpfields, FieldSet& spfields,
                              const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_grad_adj(const Field& gradfield, Field& spfield,
                                   const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_grad_adj(const FieldSet& spfields, FieldSet& gradfields,
                                   const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_vordiv2wind_adj(const Field& gpwind, Field& spvor, Field& spdiv,
                                          const eckit::Configuration& = util::NoConfig()) const override;

    // -- IFS style API --

    virtual void invtrans(const int nb_scalar_fields, const double scalar_spectra[], const int nb_vordiv_fields,
                          const double vorticity_spectra[], const double divergence_spectra[], double gp_fields[],
                          const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans(const int nb_scalar_fields, const double scalar_spectra[], double gp_fields[],
                          const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans(const int nb_vordiv_fields, const double vorticity_spectra[],
                          const double divergence_spectra[], double gp_fields[],
                          const eckit::Configuration& = util::NoConfig()) const override;

    /// Inverse transform of scalar fields held separately (one pointer per field, see TransImpl): values read and
    /// written in place, converted to and from the working precision on the way (no interlacing, no extra pass)
    virtual void invtrans(const int nb_scalar_fields, const double* const scalar_spectra[], double* const gp_fields[],
                          const eckit::Configuration& = util::NoConfig()) const override;

    /// Inverse transform of scalar and vorticity/divergence fields held separately (one pointer per field, see
    /// TransImpl), read and written in place
    virtual void invtrans(const int nb_scalar_fields, const double* const scalar_spectra[], const int nb_vordiv_fields,
                          const double* const vorticity_spectra[], const double* const divergence_spectra[],
                          double* const gp_fields[], const eckit::Configuration& = util::NoConfig()) const override;

    Precision precision() const { return precision_; }

    virtual void invtrans_adj(const int nb_scalar_fields, const double gp_fields[], const int nb_vordiv_fields,
                              double vorticity_spectra[], double divergence_spectra[], double scalar_spectra[],
                              const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_adj(const int nb_scalar_fields, const double gp_fields[], double scalar_spectra[],
                              const eckit::Configuration& = util::NoConfig()) const override;

    virtual void invtrans_adj(const int nb_vordiv_fields, const double gp_fields[], double vorticity_spectra[],
                              double divergence_spectra[],
                              const eckit::Configuration& = util::NoConfig()) const override;

    /// Direct transform of scalar fields held separately (one pointer per field, see TransImpl), read and written in
    /// place
    virtual void dirtrans(const int nb_scalar_fields, const double* const gp_fields[], double* const scalar_spectra[],
                          const eckit::Configuration& = util::NoConfig()) const override;

    /// Direct transform of scalar and wind fields held separately (one pointer per field, see TransImpl): u of each
    /// pair, then v of each pair, then the scalars
    virtual void dirtrans(const int nb_scalar_fields, const int nb_vordiv_fields, const double* const gp_fields[],
                          double* const scalar_spectra[], double* const vorticity_spectra[],
                          double* const divergence_spectra[], const eckit::Configuration& = util::NoConfig()) const override;

    virtual void dirtrans(const int nb_fields, const double scalar_fields[], double scalar_spectra[],
                          const eckit::Configuration& = util::NoConfig()) const override;

    virtual void dirtrans(const int nb_fields, const double wind_fields[], double vorticity_spectra[],
                          double divergence_spectra[], const eckit::Configuration& = util::NoConfig()) const override;

    // -- NOT SUPPORTED -- //

    virtual void dirtrans(const Field& gpfield, Field& spfield,
                          const eckit::Configuration& = util::NoConfig()) const override;

    virtual void dirtrans(const FieldSet& gpfields, FieldSet& spfields,
                          const eckit::Configuration& = util::NoConfig()) const override;

    virtual void dirtrans_wind2vordiv(const Field& gpwind, Field& spvor, Field& spdiv,
                                      const eckit::Configuration& = util::NoConfig()) const override;

    virtual void dirtrans_adj(const Field& spfield, Field& gpfield,
                              const eckit::Configuration& = util::NoConfig()) const override;

    virtual void dirtrans_adj(const FieldSet& spfields, FieldSet& gpfields,
                              const eckit::Configuration& = util::NoConfig()) const override;

    virtual void dirtrans_wind2vordiv_adj(const Field& spvor, const Field& spdiv, Field& gpwind,
                                          const eckit::Configuration& = util::NoConfig()) const override;

private:
    // The parts of the transform, each in its own internal header and source (TransMP<Part>.h, .cc)
    class Geometry;  // structured grids: the rows among the latitudes of the Legendre polynomials
    class Legendre;  // structured grids: the Legendre polynomials (tables, or on the fly) and transforms
    class Fourier;   // structured grids: the FFTs and Fourier transforms
    class VorDiv;    // vorticity and divergence to and from the spectral winds
    class Regional;  // direct transforms of cropped grids and of missing values: fill, least squares
    class Unstructured;  // unstructured grids: inverse transforms point by point

    enum class Direction
    {
        direct,  // Gaussian quadrature (global grids)
        adjoint  // the transpose of invtrans (global or cropped grids)
    };

    // Vorticity/divergence pairs and scalars, to u, v (of each pair) and scalars
    template <typename IOValue>
    void invtrans_fields(const detail::SpectralFields<detail::SpectralField<IOValue>>&,
                         IOValue* const gp_fields[]) const;

    // The first nb_wind_fields fields are U = u cos(lat), V = v cos(lat). Structured grids in the working precision
    // Value, with spectral/grid-point data precision IOValue
    template <typename Value, typename IOValue>
    void invtrans_structured(const std::vector<detail::SpectralField<IOValue>>& spectra, int nb_wind_fields,
                             IOValue* const gp_fields[]) const;

    // u, v (of each pair) and scalars, to vorticity/divergence pairs and scalars
    template <typename IOValue>
    void dirtrans_fields(const IOValue* const gp_fields[],
                         const detail::SpectralFields<detail::SpectralOutput<IOValue>>&, Direction) const;

    // The first nb_wind_fields fields are u, v, to the spectra of u / cos(lat), v / cos(lat) (direct), or the adjoint
    // of the inverse transform of U, V (adjoint); in the working precision Value
    template <typename Value, typename IOValue>
    void dirtrans_structured(const IOValue* const gp_fields[], int nb_wind_fields,
                             const std::vector<detail::SpectralOutput<IOValue>>& spectra, Direction) const;

    bool warning() const;

    // The Legendre cache, if asked to export it ("export_legendre")
    Cache export_legendre() const;
    friend class LegendreCacheCreatorMP;

private:
    functionspace::Spectral spectral_;  // serial, as "local" (created with the transform, for thread safety)
    Grid grid_;

    // (handles are made once: their reference counts are not thread-safe, so transforms copy none)
    StructuredGrid structured_;  // the grid, if structured

    int truncation_;
    Cache cache_;  // as given (the Legendre tables it holds are used in place)
    Precision precision_;
    int warning_;

    std::unique_ptr<const Unstructured> unstructured_;  // (unstructured grids, instead of the parts below)
    std::unique_ptr<const Geometry> geometry_;  // (structured grids)
    std::unique_ptr<const Legendre> legendre_;  // (structured grids)
    std::unique_ptr<const Fourier> fourier_;    // (structured grids)
    std::unique_ptr<const VorDiv> vordiv_;
    std::unique_ptr<const Regional> regional_;
};

//-----------------------------------------------------------------------------

}  // namespace trans::mp
}  // namespace atlas
