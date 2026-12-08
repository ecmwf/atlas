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
#include <mutex>
#include <vector>

#include "atlas/array.h"
#include "atlas/functionspace/Spectral.h"
#include "atlas/grid/Grid.h"
#include "atlas/trans/detail/TransImpl.h"
#include "atlas/trans/mp/LegendreOnTheFlyMP.h"

//-----------------------------------------------------------------------------
// Forward declarations

namespace atlas {
class Field;
class FieldSet;
class StructuredGrid;
}  // namespace atlas

namespace atlas::linalg {
class FFT;
}

//-----------------------------------------------------------------------------

namespace atlas {
namespace trans::mp {

class LegendreCacheCreatorMP;
int fourier_truncation(const int truncation,  // truncation
                       const int nx,          // number of longitudes
                       const int nxmax,       // maximum nx
                       const int ndgl,        // number of latitudes
                       const double lat,      // latitude in radian
                       const bool regular);   // regular grid

//-----------------------------------------------------------------------------

/// @class TransMP
///
/// Inverse spherical harmonics transforms to any grid, derived from TransLocal ("local"), optimised for structured
/// grids (global, or regional as a crop of a global grid). Unstructured grids are transformed point by point, in fp64.
/// Direct transforms (and the adjoint of the inverse transforms) from Gaussian grids, global or cropped.
///
/// Configuration:
/// - "precision": "fp64" (default) or "fp32", the working precision on structured grids: Legendre polynomials (and
///   their caches), Legendre products, Fourier coefficients and FFTs. Polynomials are computed in fp64, then rounded;
///   vorticity/divergence to U/V is spectral, in fp64; input and output arrays are fp64
///   (converted on the fly); unstructured grids are always transformed in fp64
/// - "matrix_multiply": the Legendre matrix multiplications
///   - "auto" (default): the built-in kernel for few fields (up to 8 with AVX2/FMA, in 8-row blocks, otherwise 1),
///     BLAS GEMM beyond; without BLAS, the built-in kernel
///   - "builtin-kernel": the built-in kernel (memory-bound products of few rows: faster than GEMM)
///   - "blas": BLAS GEMM (dgemm/sgemm), requires atlas with BLAS
/// - "polar_cutoff": polar latitudes skipped, per zonal wavenumber, where its Legendre polynomials are all below a
///   threshold: "auto" (default, see cut_negligible_latitudes), "off", or the threshold (a number >= 0, 0 as "off")
/// - "pole_winds": winds on pole rows, "analytical" (default, the limit at the pole) or "shifted" (the division at
///   89.9999999 deg, as "local")
/// - "fft": "FFTW" (default) or "pocketfft"
/// - "precompute": unstructured grids, polynomials of all points precomputed (default false)
/// - "write_legendre", "export_legendre", "write_fft", "warning": as "local"
/// - "legendre": "on-the-fly" (default, unless given a Legendre cache) or "table" (default given a cache): the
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
/// - the environment sets the defaults of "legendre", "legendre_tables" and "simd" (ATLAS_TRANS_MP_LEGENDRE,
///   ATLAS_TRANS_MP_LEGENDRE_TABLES, ATLAS_TRANS_MP_SIMD; tests and benchmarks), and tunes the on-the-fly products
///   (ATLAS_TRANS_MP_OTF_BLOCK, _NV, _BLAS, _TILE, as above)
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
///     "least_squares_tolerance" (relative residual of the normal equations, default 1e-6),
///     "least_squares_max_iterations" (default 100). Coefficients barely present in the area are held by the
///     regularisation only: iterations grow as lambda^-1/2, the area's fit converging well before
/// - "missing_values": grid points that are NaN (missing values), for direct transforms: "throw" (default) or
///   "least_squares" (as regional_dirtrans "least_squares", fitting the other points only, from the fields with their
///   missing values set to their mean; winds: a point missing in u or v is missing in both; cropped grids need
///   regional_dirtrans "least_squares")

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
    // Fourier coefficients layout: zonal wavenumber slowest, so that the Legendre transform (per wavenumber) writes
    // contiguously, while the FFT input copy (per latitude) reads strided; measured 3-10% faster overall than the
    // opposite (as "local"), more so with several fields
    inline constexpr int posMethod(const int jfld, const int imag, const int jlat, const int jm, const int nb_fields,
                                   const int nlats) const {
        return imag + 2 * (jlat + nlats * (jfld + nb_fields * jm));
    }

    // Spectral coefficients of one field, stored up to truncation, at stride: interleaved fields (as the IFS-style
    // API, fields fastest) point into one array with stride the number of fields, separate fields have stride 1
    template <typename T>
    struct SpectralField {
        const T* data;
        size_t stride;
        int truncation;
        T operator[](size_t i) const { return data[i * stride]; }
    };

    // Spectral coefficients written by the direct (and adjoint) transforms, layout as SpectralField
    template <typename T>
    struct SpectralOutput {
        T* data;
        size_t stride;
        int truncation;
        T& operator[](size_t i) const { return data[i * stride]; }
    };

    template <typename T>
    static std::vector<SpectralField<T>> interleaved(const T spectra[], int nb_fields, int truncation);

    template <typename T>
    static std::vector<SpectralOutput<T>> interleaved_output(T spectra[], int nb_fields, int truncation);

    template <typename T>
    static std::vector<SpectralOutput<T>> separate_output(T* const spectra[], int nb_fields, int truncation);

    template <typename T>
    static std::vector<SpectralField<T>> separate(const T* const spectra[], int nb_fields, int truncation);

    template <typename T>
    std::vector<T*> contiguous(T gp_fields[], int nb_fields) const;

    // Vorticity/divergence pairs and scalars, to u, v (of each pair) and scalars
    template <typename IOValue>
    void invtrans_fields(const std::vector<SpectralField<IOValue>>& scalars,
                         const std::vector<SpectralField<IOValue>>& vorticity,
                         const std::vector<SpectralField<IOValue>>& divergence, IOValue* const gp_fields[]) const;

    // The first nb_wind_fields fields are U = u cos(lat), V = v cos(lat). Structured grids in the working precision
    // Value (precision_ for "dispatch"), with spectral/grid-point data precision IOValue
    template <typename IOValue>
    void invtrans_structured_dispatch(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                                      IOValue* const gp_fields[]) const;

    template <typename Value, typename IOValue>
    void invtrans_structured(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                             IOValue* const gp_fields[]) const;

    template <typename IOValue>
    void invtrans_unstructured(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                               IOValue* const gp_fields[]) const;

    template <typename Value, typename SpValue>
    void invtrans_legendre(const int nlats, const std::vector<SpectralField<SpValue>>& spectra,
                           Value scl_fourier[]) const;

    template <typename Value, typename GpValue>
    void invtrans_fourier_regular(const int nlats, const int nlons, const int nb_fields, const Value scl_fourier[],
                                  GpValue* const gp_fields[]) const;

    template <typename Value, typename GpValue>
    void invtrans_fourier_reduced(const int nlats, const StructuredGrid& g, const int nb_fields,
                                  const Value scl_fourier[], GpValue* const gp_fields[]) const;

    template <typename Value>
    void cut_negligible_latitudes(const Value* sym, const Value* asym, const double cutoff);

    // on-the-fly Legendre polynomials
    void otf_cut_negligible_latitudes(const double cutoff, const double u, const double lats[]);
    bool otf_blas(const int nrows, const bool fp32) const;

    template <typename Value>
    const Value* legendre_sym() const;

    template <typename Value>
    const Value* legendre_asym() const;

    // Spectral U, V (up to truncation_ + 1) from vorticity and divergence of one pair (up to truncation_)
    template <typename SpValue, typename UVValue>
    void vordiv_to_UV(const SpectralField<SpValue>& vorticity, const SpectralField<SpValue>& divergence, UVValue U[],
                      UVValue V[]) const;

    // -- direct transforms, and the adjoint of the inverse transforms --

    enum class Direction
    {
        direct,  // Gaussian quadrature (global grids)
        adjoint  // the transpose of invtrans (global or cropped grids)
    };

    // u, v (of each pair) and scalars, to vorticity/divergence pairs and scalars
    template <typename IOValue>
    void dirtrans_fields(const int nb_scalar_fields, const int nb_vordiv_fields, const IOValue* const gp_fields[],
                         const std::vector<SpectralOutput<IOValue>>& scalars,
                         const std::vector<SpectralOutput<IOValue>>& vorticity,
                         const std::vector<SpectralOutput<IOValue>>& divergence, Direction) const;

    // The first nb_wind_fields fields are u, v, to the spectra of u / cos(lat), v / cos(lat) (direct), or the adjoint
    // of the inverse transform of U, V (adjoint); in the working precision Value, accumulated in Acc
    template <typename IOValue>
    void dirtrans_structured_dispatch(const IOValue* const gp_fields[], const int nb_wind_fields,
                                      const std::vector<SpectralOutput<IOValue>>& spectra, Direction) const;

    template <typename Value, typename Acc, typename IOValue>
    void dirtrans_structured(const IOValue* const gp_fields[], const int nb_wind_fields,
                             const std::vector<SpectralOutput<IOValue>>& spectra, Direction) const;

    template <typename Acc, typename GpValue>
    void dirtrans_fourier(const int nlats, const StructuredGrid& g, const int nb_fields, const int nb_wind_fields,
                          const GpValue* const gp_fields[], const std::vector<double>& means, Acc scl_fourier[],
                          Direction) const;

    template <typename Value, typename Acc, typename SpValue>
    void dirtrans_legendre(const int nlats, const Acc scl_fourier[], const std::vector<SpectralOutput<SpValue>>& spectra,
                           Direction) const;

    // Vorticity/divergence of one pair from the spectra of u / cos(lat), v / cos(lat) (up to truncation_ + 1), and
    // the transpose of vordiv_to_UV
    template <typename SpValue>
    void UV_to_vordiv(const SpValue Uc[], const SpValue Vc[], const SpectralOutput<SpValue>& vorticity,
                      const SpectralOutput<SpValue>& divergence) const;

    template <typename SpValue>
    void vordiv_to_UV_adjoint(const SpValue U[], const SpValue V[], const SpectralOutput<SpValue>& vorticity,
                              const SpectralOutput<SpValue>& divergence) const;

    // cropped grids
    template <typename IOValue>
    void dirtrans_fill(const int nb_scalar_fields, const int nb_vordiv_fields, const IOValue* const gp_fields[],
                       const std::vector<SpectralOutput<IOValue>>& scalars,
                       const std::vector<SpectralOutput<IOValue>>& vorticity,
                       const std::vector<SpectralOutput<IOValue>>& divergence) const;

    // cropped grids, and missing values (NaN; mask: fit only the points that are not)
    template <typename IOValue>
    void dirtrans_least_squares(const int nb_scalar_fields, const int nb_vordiv_fields,
                                const IOValue* const gp_fields[], const std::vector<SpectralOutput<IOValue>>& scalars,
                                const std::vector<SpectralOutput<IOValue>>& vorticity,
                                const std::vector<SpectralOutput<IOValue>>& divergence, bool mask = false) const;

    void dirtrans_setup() const;            // Gaussian weights (once, on the first direct transform)
    const TransMP& global_transform() const;  // cropped grids: the transform of the global grid (once)

    bool warning(const eckit::Configuration& = util::NoConfig()) const;

    friend class LegendreCacheCreatorMP;

private:
    functionspace::Spectral spectral_;  // serial, as "local" (created with the transform, for thread safety)
    Grid grid_;
    Grid gridGlobal_;
    bool useFFT_;
    bool precompute_;  // unstructured grids
    int truncation_;
    idx_t nlatsNH_;
    idx_t nlatsSH_;
    idx_t nlatsLeg_;
    idx_t nlatsLegReduced_;
    idx_t nlatsLegDomain_;
    std::vector<idx_t> jlonMin_;
    idx_t jlatMin_;
    int nlonsMaxGlobal_;
    std::vector<idx_t> nlonsGlobal_;
    std::vector<idx_t> nlat0_;
    idx_t nlatsGlobal_;

    std::vector<double> unstructured_legendre_;  // unstructured grids, if precomputed: polynomials of each point
    double* legendre_sym_{nullptr};
    double* legendre_asym_{nullptr};
    float* legendre_sym_fp32_{nullptr};   // if precision_ is fp32
    float* legendre_asym_fp32_{nullptr};  // if precision_ is fp32
    bool own_legendre_{false};            // legendre_sym_/asym_ allocated here (not in a cache)
    bool own_legendre_fp32_{false};       // legendre_sym_fp32_/asym_fp32_ allocated here (not in a cache)
    double* fourier_{nullptr};
    std::vector<size_t> legendre_sym_begin_;
    std::vector<size_t> legendre_asym_begin_;

    bool legendre_tables_recurrence_{true};  // tables computed by the recurrence of LegendreOnTheFly (or Belousov's)
    InstructionSet instruction_set_{InstructionSet::scalar};  // of the kernels (see SimdMP.h)

    // on-the-fly Legendre polynomials
    bool legendre_otf_{false};
    std::unique_ptr<LegendreOnTheFly> otf_;
    LegendreOnTheFly::Options otf_options_;    // fused products
    int otf_blas_rows_{16};                    // the fewest rows multiplied by BLAS in fp64 (if available)
    int otf_tile_{32};                         // latitudes per tile (BLAS)

    Cache cache_;
    Cache export_legendre_;
    const void* legendre_cache_{nullptr};
    size_t legendre_cachesize_{0};
    const void* fft_cache_{nullptr};
    size_t fft_cachesize_{0};

    std::unique_ptr<linalg::FFT> fft_;

    Precision precision_;  // before members initialised from it
    bool pole_winds_analytical_;
    enum class MatrixMultiply
    {
        automatic,       // built-in kernel for few rows, BLAS GEMM otherwise
        builtin_kernel,  // built-in kernel
        blas             // BLAS GEMM
    } matrix_multiply_;
    std::string fft_backend_;
    int warning_ = 0;

    // vorticity/divergence to U/V coefficients (Temperton 1991, eq. 2.12-2.13), up to truncation_ + 1
    std::vector<double> vordiv_epsilon_;
    std::vector<double> vordiv_laplacian_inverse_;

    // direct transforms
    util::Config config_;  // of the transform (for the global transform of cropped grids)
    bool dirtrans_accumulation_fp64_;
    bool dirtrans_remove_mean_;
    enum class RegionalDirtrans
    {
        none,
        fill,
        least_squares
    } regional_dirtrans_;
    double fill_width_;  // degrees
    double least_squares_lambda_;
    double least_squares_tolerance_;
    int least_squares_max_iterations_;
    bool missing_values_least_squares_;  // or throw

    mutable std::once_flag dirtrans_once_;
    mutable std::vector<double> gaussian_weights_;  // per Legendre latitude (hemisphere, from the pole), sum 1/2
    mutable std::once_flag global_once_;
    mutable std::unique_ptr<TransMP> global_;
};

//-----------------------------------------------------------------------------

}  // namespace trans::mp
}  // namespace atlas
