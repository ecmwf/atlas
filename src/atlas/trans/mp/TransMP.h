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

/// @class TransMP
///
/// Inverse spherical harmonics transforms to any grid, derived from TransLocal ("local"), optimised for structured
/// grids (global, or regional as a crop of a global grid). Unstructured grids are transformed point by point, in fp64.
/// Direct transforms (and the adjoint of the inverse transforms) from Gaussian grids, global or cropped.
///
/// Configuration:
/// - "precision": "fp64" (default) or "fp32", the working precision on structured grids: Legendre polynomials (and
///   their caches), Legendre products and Fourier coefficients (the FFTs: "fft_precision"). Polynomials are computed in fp64, then rounded;
///   vorticity/divergence to U/V is spectral, in fp64; input and output arrays are fp64
///   (converted on the fly); unstructured grids are always transformed in fp64
/// - "matrix_multiply": the Legendre matrix multiplications, of tables or on the fly (see "legendre")
///   - "auto" (default): the built-in kernel for few fields (tables: up to 8 with AVX2/FMA, in 8-row blocks, otherwise
///     1; on the fly: below ATLAS_TRANS_MP_OTF_BLAS rows), BLAS GEMM beyond; without BLAS, the built-in kernel
///   - "builtin-kernel": the built-in kernel (memory-bound products of few rows: faster than GEMM)
///   - "blas": BLAS GEMM (dgemm/sgemm), requires atlas with BLAS
/// - "polar_cutoff": polar latitudes skipped, per zonal wavenumber, where its Legendre polynomials are all below a
///   threshold: "auto" (default, see cut_negligible_latitudes), "off", or the threshold (a number >= 0, 0 as "off")
/// - "fft": an FFT backend (see linalg/fft/Backend.h), or "OFF" (regular grids only: the Fourier series summed at
///   each longitude, by a matrix product, as on regional grids that are not a crop of a global grid, whose rows FFTs
///   cannot sample)
///   - "auto" (default): the library's (ATLAS_LINALG_FFT_BACKEND), else the default of the build
///   - "fftw-estimate" (or "FFTW"): FFTW with estimated plans, made in no time to speak of
///   - "fftw-measure": FFTW with measured plans (see linalg::FFTWMeasure): FFTs 20-25% faster, of plans that take
///     long to measure (O1280: 49 s, against 2 s) unless FFTW has wisdom of them, which a Legendre cache created
///     with "fftw-measure" holds (O1280: 1.5 MB), and without which they are measured, with a warning. It requires
///     FFTW with its threads library (for a thread-safe planner): without (e.g. MKL's FFTW interface) it is
///     "fftw-estimate" and no wisdom is cached, with a warning if configured (not if it is the library's default)
///   - "mkl", "pocketfft"
/// - "fft_precision": "fp64" (default) or "fp32", the precision of the FFTs, inverse and direct, whatever "precision"
///   is, with errors of ~1e-7. In "fp32" inverse transforms are 3-12% faster with FFTW and 6-17% with MKL, but 2-15%
///   slower with pocketfft (T639 and T1279, "precision" "fp32"). An error if the FFT has no single precision in this
///   build (see linalg::fft::has_fp32).
///   Regional grids transformed without FFT are in fp64 regardless
/// - "precompute": unstructured grids, polynomials of all points precomputed (default false)
/// - "write_legendre", "export_legendre": the Legendre cache of the transform, written to a file (which must not
///   exist) or held in memory (see LegendreCacheCreatorMP): the tables if "legendre" is "table", FFT wisdom if
///   "fft" is "fftw-measure", and a trailer stating what there is (see TransMPCache.h); so a cache can hold
///   tables, wisdom or both, and with neither there is nothing to cache: no file is written, nothing is held (see
///   LegendreCacheCreator::cacheable). A transform given a cache uses what it holds of what it needs, and makes no
///   cache (unless it computes tables the cache does not hold)
/// - "warning": as "local"
/// - "legendre": "on-the-fly" (default, unless given a Legendre cache with tables) or "table" (default given such a
///   cache; without one the tables are computed): the
///   polynomials generated per zonal wavenumber as they are multiplied, instead of tables (see LegendreOnTheFly; no
///   memory nor cache for them, faster than tables for up to 4-8 fields): fused with the products in registers, rows
///   in blocks of ATLAS_TRANS_MP_OTF_BLOCK (default 4) by 4 ATLAS_TRANS_MP_OTF_NV latitudes (default 4 with AVX2,
///   otherwise 4 for one row, 2 for more); with BLAS, from ATLAS_TRANS_MP_OTF_BLAS rows (default 16: AMD Rome, T1279,
///   fused as fast as BLAS; half as many if BLAS multiplies in fp32) in tiles of ATLAS_TRANS_MP_OTF_TILE latitudes
///   (default 32) multiplied by BLAS GEMM
/// - "simd": the instruction set of the explicitly vectorised kernels (see SimdMP.h): "auto" (default, the CPU's
///   best: "avx2" on x86-64 with AVX2/FMA, otherwise "baseline"), "avx2", "baseline" (vector extensions for the
///   build's target: SSE2, NEON) or "scalar" (portable C++, the reference); ATLAS_TRANS_MP_SIMD sets the default
/// - "legendre_tables": the tables (and Legendre caches) computed by "recurrence" (default, the recurrence of
///   LegendreOnTheFly: 1.7x faster; polynomials within ~n u of exact near the poles, the transforms alike to their
///   rounding) or "belousov" (compute_legendre_polynomials, as "local": ~u)
/// - the environment sets the defaults of "legendre", "legendre_tables", "fft" and "simd"
///   (ATLAS_TRANS_MP_LEGENDRE, ATLAS_TRANS_MP_LEGENDRE_TABLES, ATLAS_LINALG_FFT_BACKEND, ATLAS_TRANS_MP_SIMD; tests
///   and benchmarks), and tunes the on-the-fly products (ATLAS_TRANS_MP_OTF_BLOCK, _NV, _BLAS, _TILE, as above)
///
/// Direct transforms (Gaussian quadrature, with the Legendre tables and products of the inverse transforms):
/// - "dirtrans_accumulation": precision fp32, "fp64" (default: the products of the fp32 polynomials accumulated in
///   fp64, from fp64 Fourier coefficients) or "working" (all fp32)
/// - "dirtrans_remove_mean": the (area-weighted) mean of each field removed before the transform, in fp64, and added
///   back to its (0, 0) coefficient (default true): rounding errors relative to the field's variations, not its mean
/// - "regional_dirtrans": cropped grids, whose fields have no unique spherical harmonics, required:
///   - "fill": the fields extended to the global grid, from the nearest point of the area (row nearest in latitude,
///     then longitude) tapered to the area mean (winds: to zero) over "fill_width" degrees (default 720 / truncation, two of the shortest wavelengths),
///     then transformed: no edge, so little ringing (for filtering or smoothing)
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

    template <typename IOValue>
    void invtrans_unstructured(const std::vector<detail::SpectralField<IOValue>>& spectra, int nb_wind_fields,
                               IOValue* const gp_fields[]) const;

    // u, v (of each pair) and scalars, to vorticity/divergence pairs and scalars
    template <typename IOValue>
    void dirtrans_fields(const IOValue* const gp_fields[],
                         const detail::SpectralFields<detail::SpectralOutput<IOValue>>&, Direction) const;

    // The first nb_wind_fields fields are u, v, to the spectra of u / cos(lat), v / cos(lat) (direct), or the adjoint
    // of the inverse transform of U, V (adjoint); in the working precision Value, accumulated in Acc
    template <typename Value, typename Acc, typename IOValue>
    void dirtrans_structured(const IOValue* const gp_fields[], int nb_wind_fields,
                             const std::vector<detail::SpectralOutput<IOValue>>& spectra, Direction) const;

    bool warning() const;

    // The Legendre cache, if asked to export it ("export_legendre")
    Cache export_legendre() const;
    friend class LegendreCacheCreatorMP;

private:
    functionspace::Spectral spectral_;  // serial, as "local" (created with the transform, for thread safety)
    Grid grid_;
    int truncation_;
    Cache cache_;  // as given (the Legendre tables it holds are used in place)
    Precision precision_;
    bool dirtrans_accumulation_fp64_;
    bool dirtrans_remove_mean_;
    int warning_;

    // unstructured grids
    bool precompute_;
    std::vector<double> unstructured_legendre_;  // if precomputed: polynomials of each point

    std::unique_ptr<const Geometry> geometry_;  // (structured grids)
    std::unique_ptr<const Legendre> legendre_;  // (structured grids)
    std::unique_ptr<const Fourier> fourier_;    // (structured grids)
    std::unique_ptr<const VorDiv> vordiv_;
    std::unique_ptr<const Regional> regional_;
};

//-----------------------------------------------------------------------------

}  // namespace trans::mp
}  // namespace atlas
