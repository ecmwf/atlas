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

#include "atlas/array.h"
#include "atlas/functionspace/Spectral.h"
#include "atlas/grid/Grid.h"
#include "atlas/linalg/dense/Backend.h"
#include "atlas/trans/detail/TransImpl.h"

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

namespace detail {
struct FFT_Data;
}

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
///
/// Configuration:
/// - "precision": "fp64" (default) or "fp32", the working precision on structured grids: Legendre polynomials (and
///   their caches), Legendre products, Fourier coefficients and FFTs. Polynomials are computed in fp64, then rounded;
///   vorticity/divergence to U/V is spectral, in fp64; input and output arrays are fp64
///   (converted on the fly); unstructured grids are always transformed in fp64
/// - "matrix_multiply": the Legendre matrix multiplications
///   - "auto" (default): the built-in kernel for few fields (up to 4 with AVX2/FMA, otherwise 1), BLAS GEMM beyond
///   - "builtin-kernel": the built-in kernel (memory-bound products of few rows: faster than GEMM)
///   - "blas": BLAS GEMM (dgemm/sgemm), requires atlas with BLAS
///   - an eckit dense backend ("lapack", "eigen", "mkl", "generic", ...): its GEMM, fp64 only
/// - "polar_cutoff": polar latitudes skipped, per zonal wavenumber, where its Legendre polynomials are all below a
///   threshold: "auto" (default, see cut_negligible_latitudes), "off", or the threshold (a number >= 0, 0 as "off")
/// - "pole_winds": winds on pole rows, "analytical" (default, the limit at the pole) or "shifted" (the division at
///   89.9999999 deg, as "local")
/// - "fft": "FFTW" (default) or "pocketfft"
/// - "precompute": unstructured grids, polynomials of all points precomputed (default false)
/// - "write_legendre", "export_legendre", "write_fft", "warning": as "local"
///
/// Direct and adjoint transforms are not implemented.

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

    virtual void dirtrans(const int nb_fields, const double scalar_fields[], double scalar_spectra[],
                          const eckit::Configuration& = util::NoConfig()) const override;

    virtual void dirtrans(const int nb_fields, const double wind_fields[], double vorticity_spectra[],
                          double divergence_spectra[], const eckit::Configuration& = util::NoConfig()) const override;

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

    template <typename T>
    static std::vector<SpectralField<T>> interleaved(const T spectra[], int nb_fields, int truncation);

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

    template <typename Value>
    const Value* legendre_sym() const;

    template <typename Value>
    const Value* legendre_asym() const;

    // Spectral U, V (up to truncation_ + 1) from vorticity and divergence of one pair (up to truncation_)
    template <typename SpValue, typename UVValue>
    void vordiv_to_UV(const SpectralField<SpValue>& vorticity, const SpectralField<SpValue>& divergence, UVValue U[],
                      UVValue V[]) const;

    bool warning(const eckit::Configuration& = util::NoConfig()) const;

    friend class LegendreCacheCreatorMP;

private:
    mutable functionspace::Spectral spectral_;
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

    Cache cache_;
    Cache export_legendre_;
    const void* legendre_cache_{nullptr};
    size_t legendre_cachesize_{0};
    const void* fft_cache_{nullptr};
    size_t fft_cachesize_{0};

    std::unique_ptr<detail::FFT_Data> fft_data_;
    std::unique_ptr<linalg::FFT> fft_;

    Precision precision_;  // before members initialised from it
    bool pole_winds_analytical_;
    enum class MatrixMultiply
    {
        automatic,       // built-in kernel for few rows, BLAS GEMM otherwise
        builtin_kernel,  // built-in kernel
        blas,            // BLAS GEMM
        dense            // GEMM of the eckit dense backend linalg_backend_ (fp64)
    } matrix_multiply_;
    std::string linalg_backend_;  // eckit dense backend, also of the (fp64) DFT where there is no FFT
    std::string fft_backend_;
    int warning_ = 0;

    // vorticity/divergence to U/V coefficients (Temperton 1991, eq. 2.12-2.13), up to truncation_ + 1
    std::vector<double> vordiv_epsilon_;
    std::vector<double> vordiv_laplacian_inverse_;
};

//-----------------------------------------------------------------------------

}  // namespace trans::mp
}  // namespace atlas
