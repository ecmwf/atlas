/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// TransMP: the direct and adjoint transforms (and their Field and FieldSet versions)

#include "atlas/trans/mp/TransMP.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/grid/StructuredGrid.h"
#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/mp/TransMPDetail.h"
#include "atlas/trans/mp/TransMPFourier.h"
#include "atlas/trans/mp/TransMPGeometry.h"
#include "atlas/trans/mp/TransMPLegendre.h"
#include "atlas/trans/mp/TransMPRegional.h"
#include "atlas/trans/mp/TransMPVorDiv.h"
#include "atlas/util/Constants.h"

namespace atlas {
namespace trans::mp {

using namespace detail;

// --------------------------------------------------------------------------------------------------------------------

// the Field versions of dirtrans: as invtrans', over the array versions (rank-1 fields; halo points, if any, appended)
void TransMP::dirtrans(const Field& gpfield, Field& spfield, const eckit::Configuration& config) const {
    ATLAS_ASSERT(gpfield.rank() == 1, "TransMP::dirtrans: rank-1 fields (one scalar field)");
    ATLAS_ASSERT(spfield.rank() == 1, "TransMP::dirtrans: rank-1 fields (one scalar field)");
    const auto gp_field = array::make_view<double, 1>(gpfield);
    auto scalar_spectra = array::make_view<double, 1>(spfield);
    ATLAS_ASSERT(gp_field.shape(0) >= grid().size());
    ATLAS_ASSERT(scalar_spectra.size() == nb_spectral_coefficients());
    dirtrans(1, gp_field.data(), scalar_spectra.data(), config);
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans(const FieldSet& gpfields, FieldSet& spfields, const eckit::Configuration& config) const {
    ATLAS_ASSERT(spfields.size() == gpfields.size());
    for (idx_t f = 0; f < gpfields.size(); ++f) {
        dirtrans(gpfields[f], spfields[f], config);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// as invtrans_vordiv2wind: rank-1 spectra and wind (2, points) or (points, 2), or rank-2 spectra (coefficients,
// levels) and wind (points, levels, 2); the array version takes winds (component, level, point)
void TransMP::dirtrans_wind2vordiv(const Field& gpwind, Field& spvor, Field& spdiv,
                                   const eckit::Configuration& config) const {
    ATLAS_ASSERT(spvor.rank() == spdiv.rank(), "Vorticity and divergence ranks must match");
    ATLAS_ASSERT(spvor.shape() == spdiv.shape(), "Vorticity and divergence shapes must match");
    ATLAS_ASSERT(spvor.rank() == 1 || spvor.rank() == 2, "TransMP::dirtrans_wind2vordiv: rank-1 or rank-2 spectral fields");
    const int nb_vordiv_fields = spvor.rank() == 2 ? static_cast<int>(spvor.shape(1)) : 1;
    const idx_t nb_grid_points = grid().size();
    const size_t nb_levels     = eckit::into_unsigned(nb_vordiv_fields);
    const size_t nb_points     = eckit::into_unsigned(nb_grid_points);
    ATLAS_ASSERT(spvor.size() == nb_spectral_coefficients() * nb_levels);
    double* vorticity_spectra  = spvor.array().data<double>();
    double* divergence_spectra = spdiv.array().data<double>();

    const size_t wind_size = 2 * nb_levels * nb_points;
    PooledBuffer<double> wind(wind_size);
    if (spvor.rank() == 2) {
        ATLAS_ASSERT(gpwind.rank() == 3, "Rank-2 spectral fields require a rank-3 wind field");
        ATLAS_ASSERT(gpwind.shape(0) == nb_grid_points, "Wind horizontal dimension must match the grid size");
        ATLAS_ASSERT(gpwind.shape(1) == nb_vordiv_fields, "Wind levels must match the spectral fields");
        ATLAS_ASSERT(gpwind.shape(2) == 2, "Wind field must have two components");
        const auto gp = array::make_view<double, 3>(gpwind);
        for (idx_t point = 0; point < nb_grid_points; ++point) {
            for (idx_t level = 0; level < nb_vordiv_fields; ++level) {
                for (idx_t c = 0; c < 2; ++c) {
                    wind[(size_t(c) * nb_levels + size_t(level)) * nb_points + size_t(point)] = gp(point, level, c);
                }
            }
        }
    }
    else {
        ATLAS_ASSERT(gpwind.rank() == 2, "Rank-1 spectral fields require a rank-2 wind field");
        const auto gp = array::make_view<double, 2>(gpwind);
        if (gp.shape(0) == 2 && gp.shape(1) == nb_grid_points) {
            std::copy(gp.data(), gp.data() + wind_size, wind.data());
        }
        else if (gp.shape(0) == nb_grid_points && gp.shape(1) == 2) {
            for (idx_t point = 0; point < nb_grid_points; ++point) {
                wind[size_t(point)]             = gp(point, 0);
                wind[nb_points + size_t(point)] = gp(point, 1);
            }
        }
        else {
            ATLAS_NOTIMPLEMENTED;
        }
    }
    dirtrans(nb_vordiv_fields, wind.data(), vorticity_spectra, divergence_spectra, config);
}


void TransMP::dirtrans_adj(const Field& spfield, Field& gpfield, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

void TransMP::dirtrans_adj(const FieldSet& spfields, FieldSet& gpfields, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}

void TransMP::dirtrans_wind2vordiv_adj(const Field& spvor, const Field& spdiv, Field& gpwind,
                                       const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
    // Not implemented and not planned.
    // Use the TransIFS implementation instead.
}


// --------------------------------------------------------------------------------------------------------------------

// --------------------------------------------------------------------------------------------------------------------
// Direct transforms, and the adjoint of the inverse transforms
//
// Direct (Gaussian quadrature, global grids): per latitude, the forward FFT (the Fourier coefficients F_m = X_m / n of
// the inverse's convention f = F_0 + 2 Re sum_m F_m e^(i m lon)); per zonal wavenumber m, the coefficients
//   s_n^m = sum_lat w_lat P_n^m(lat) F_m(lat)
// with the Gaussian weights w (sum 1, as the polynomials' normalisation: 0.5 * integral(P^2) = 1), both hemispheres
// from one product each: symmetric polynomials with w (F_north + F_south), antisymmetric with w (F_north - F_south).
// Adjoint (global or cropped grids): the transpose of each step of invtrans, in reverse: the grid points (zero
// elsewhere on the global latitudes) to the Fourier coefficients (forward FFT, 2 X_m for 0 < m < n / 2), and the
// same products without the weights.
// Winds: u / cos(lat), v / cos(lat) are transformed (to truncation_ + 1) as scalars, then to vorticity and divergence
// (see VorDiv).
// --------------------------------------------------------------------------------------------------------------------

void TransMP::dirtrans(const int nb_scalar_fields, const double* const gp_fields[], double* const scalar_spectra[],
                       const eckit::Configuration&) const {
    dirtrans_fields<double>(gp_fields, {separate_output(scalar_spectra, nb_scalar_fields, truncation_), {}, {}},
                            Direction::direct);
}

void TransMP::dirtrans(const int nb_scalar_fields, const int nb_vordiv_fields, const double* const gp_fields[],
                       double* const scalar_spectra[], double* const vorticity_spectra[],
                       double* const divergence_spectra[], const eckit::Configuration&) const {
    dirtrans_fields<double>(gp_fields,
                            {separate_output(scalar_spectra, nb_scalar_fields, truncation_),
                             separate_output(vorticity_spectra, nb_vordiv_fields, truncation_),
                             separate_output(divergence_spectra, nb_vordiv_fields, truncation_)},
                            Direction::direct);
}

void TransMP::dirtrans(const int nb_fields, const double scalar_fields[], double scalar_spectra[],
                       const eckit::Configuration&) const {
    dirtrans_fields<double>(contiguous(scalar_fields, nb_fields, eckit::into_unsigned(grid_.size())).data(),
                            {interleaved_output(scalar_spectra, nb_fields, truncation_), {}, {}}, Direction::direct);
}

void TransMP::dirtrans(const int nb_fields, const double wind_fields[], double vorticity_spectra[],
                       double divergence_spectra[], const eckit::Configuration&) const {
    dirtrans_fields<double>(contiguous(wind_fields, 2 * nb_fields, eckit::into_unsigned(grid_.size())).data(),
                            {{},
                             interleaved_output(vorticity_spectra, nb_fields, truncation_),
                             interleaved_output(divergence_spectra, nb_fields, truncation_)},
                            Direction::direct);
}

void TransMP::invtrans_adj(const int nb_scalar_fields, const double gp_fields[], double scalar_spectra[],
                           const eckit::Configuration&) const {
    dirtrans_fields<double>(contiguous(gp_fields, nb_scalar_fields, eckit::into_unsigned(grid_.size())).data(),
                            {interleaved_output(scalar_spectra, nb_scalar_fields, truncation_), {}, {}},
                            Direction::adjoint);
}

void TransMP::invtrans_adj(const int nb_vordiv_fields, const double gp_fields[], double vorticity_spectra[],
                           double divergence_spectra[], const eckit::Configuration&) const {
    dirtrans_fields<double>(contiguous(gp_fields, 2 * nb_vordiv_fields, eckit::into_unsigned(grid_.size())).data(),
                            {{},
                             interleaved_output(vorticity_spectra, nb_vordiv_fields, truncation_),
                             interleaved_output(divergence_spectra, nb_vordiv_fields, truncation_)},
                            Direction::adjoint);
}

void TransMP::invtrans_adj(const int nb_scalar_fields, const double gp_fields[], const int nb_vordiv_fields,
                           double vorticity_spectra[], double divergence_spectra[], double scalar_spectra[],
                           const eckit::Configuration&) const {
    dirtrans_fields<double>(contiguous(gp_fields, 2 * nb_vordiv_fields + nb_scalar_fields,
                                       eckit::into_unsigned(grid_.size()))
                                .data(),
                            {interleaved_output(scalar_spectra, nb_scalar_fields, truncation_),
                             interleaved_output(vorticity_spectra, nb_vordiv_fields, truncation_),
                             interleaved_output(divergence_spectra, nb_vordiv_fields, truncation_)},
                            Direction::adjoint);
}

// --------------------------------------------------------------------------------------------------------------------

template <typename IOValue>
void TransMP::dirtrans_fields(const IOValue* const gp_fields[], const SpectralFields<SpectralOutput<IOValue>>& spectra,
                              const Direction direction) const {
    ATLAS_ASSERT(spectra.vorticity.size() == spectra.divergence.size());
    const size_t nb_vordiv = spectra.vorticity.size();
    const size_t nb_fields = 2 * nb_vordiv + spectra.scalars.size();  // in grid points
    if (nb_fields == 0) {
        return;
    }
    if (not(fourier_ && fourier_->fft())) {
        throw_NotImplemented(
            "TransMP: direct (and adjoint) transforms need a Gaussian grid, global or cropped from a global one, "
            "and an FFT",
            Here());
    }
    geometry_->gaussian_weights();  // (computed here if not yet, unless the grid is not Gaussian)

    // missing values (NaN) have no spectral representation (one would spread to every coefficient): refused, or
    // the other points fitted
    if (direction == Direction::direct) {
        const size_t N = eckit::into_unsigned(grid_.size());
        for (size_t f = 0; f < nb_fields; ++f) {
            const IOValue* g = gp_fields[f];
            if (std::any_of(g, g + N, [](IOValue v) { return std::isnan(v); })) {
                if (not regional_->missing_values_least_squares()) {
                    ATLAS_THROW_EXCEPTION("TransMP: dirtrans input field "
                                          << f << " has missing values (NaN), see option missing_values");
                }
                if (not grid_.domain().global() && regional_->method() != Regional::Method::least_squares) {
                    ATLAS_THROW_EXCEPTION(
                        "TransMP: missing values (NaN) on a cropped grid need regional_dirtrans least_squares");
                }
                return regional_->least_squares(gp_fields, spectra, true);
            }
        }
    }

    if (direction == Direction::direct && not grid_.domain().global()) {
        switch (regional_->method()) {
            case Regional::Method::fill:
                return regional_->fill(gp_fields, spectra);
            case Regional::Method::least_squares:
                return regional_->least_squares(gp_fields, spectra, false);
            default:
                ATLAS_THROW_EXCEPTION(
                    "TransMP: the direct transform of a cropped grid needs regional_dirtrans (fill or least_squares): "
                    "regional fields have no unique spherical harmonics");
        }
    }
    ATLAS_TRACE(direction == Direction::direct ? "TransMP::dirtrans" : "TransMP::invtrans_adj");

    // u, v of each pair to the spectra of u / cos(lat), v / cos(lat), then vorticity/divergence; scalars in place
    const size_t size_uv = 2 * legendre_size(eckit::into_unsigned(truncation_ + 1));
    PooledBuffer<IOValue> UV(2 * nb_vordiv * size_uv);  // of each pair's u, then of each pair's v
    std::vector<SpectralOutput<IOValue>> fields;
    for (size_t i = 0; i < 2 * nb_vordiv; i++) {
        fields.push_back({UV.data() + size_uv * i, 1, truncation_ + 1});
    }
    fields.insert(fields.end(), spectra.scalars.begin(), spectra.scalars.end());

    const int nb_wind_fields = 2 * int(nb_vordiv);
    if (precision_ == Precision::fp64) {
        dirtrans_structured<double>(gp_fields, nb_wind_fields, fields, direction);
    }
    else {
        dirtrans_structured<float>(gp_fields, nb_wind_fields, fields, direction);
    }

    if (nb_vordiv > 0) {
        ATLAS_TRACE(direction == Direction::direct ? "UV to vordiv" : "vordiv to UV (adjoint)");
        for (size_t i = 0; i < nb_vordiv; i++) {
            const IOValue* U = UV.data() + size_uv * i;
            const IOValue* V = UV.data() + size_uv * (nb_vordiv + i);
            if (direction == Direction::direct) {
                vordiv_->from_UV(U, V, spectra.vorticity[i], spectra.divergence[i]);
            }
            else {
                vordiv_->to_UV_adjoint(U, V, spectra.vorticity[i], spectra.divergence[i]);
            }
        }
    }
}

template <typename Value, typename IOValue>
void TransMP::dirtrans_structured(const IOValue* const gp_fields[], const int nb_wind_fields,
                                  const std::vector<SpectralOutput<IOValue>>& spectra,
                                  const Direction direction) const {
    const int nb_fields = int(spectra.size());
    const StructuredGrid& g = structured_;
    const int nlats   = g.ny();
    const bool direct = direction == Direction::direct;

    // (direct) the mean of each field, in fp64: removed before the transform, added to its (0, 0) coefficient after
    std::vector<double> means(spectra.size(), 0.);
    if (direct) {
        ATLAS_TRACE("mean");
        const std::vector<double>& weights = geometry_->gaussian_weights();
        const std::vector<size_t> offset   = row_offsets(g);  // of each latitude in the grid-point fields

        // the mean of each row, shared between threads; then summed in order, the same whatever their number
        std::vector<double> row_means(eckit::into_unsigned(nlats));
        for (int jfld = 0; jfld < nb_fields; jfld++) {
            const IOValue* field = gp_fields[jfld];

            atlas_omp_parallel_for (int jlat = 0; jlat < nlats; jlat++) {
                const idx_t nx     = g.nx(jlat);
                const IOValue* gp  = field + offset[jlat];
                const double scale =
                    jfld < nb_wind_fields ? 1. / std::cos(g.y(jlat) * util::Constants::degreesToRadians()) : 1.;

                double sum = 0.;
                for (idx_t jlon = 0; jlon < nx; jlon++) {
                    sum += static_cast<double>(gp[jlon]);
                }
                row_means[jlat] = weights[jlat < nlats / 2 ? jlat : nlats - 1 - jlat] * scale * sum / double(nx);
            }

            means[jfld] = std::accumulate(row_means.begin(), row_means.end(), 0.);
        }
    }

    // Fourier coefficients (zero beyond each latitude's wavenumbers)
    const size_t size = spectra.size() * 2 * eckit::into_unsigned(nlats) * eckit::into_unsigned(truncation_ + 1);
    PooledBuffer<Value> scl_fourier(size);
    {
        Value* const zero = scl_fourier.data();
        atlas_omp_parallel_for (size_t i = 0; i < size; i++) {
            zero[i] = Value(0);
        }
    }

    fourier_->direct(nb_fields, nb_wind_fields, gp_fields, means, scl_fourier.data(), direction);
    legendre_->direct<Value>(nlats, scl_fourier.data(), spectra, direction);

    for (int jfld = 0; jfld < nb_fields && direct; jfld++) {
        spectra[jfld][0] = static_cast<IOValue>(static_cast<double>(spectra[jfld][0]) + means[jfld]);
    }
}

// (used by the direct transforms of cropped grids)
template void TransMP::dirtrans_fields<double>(const double* const[], const SpectralFields<SpectralOutput<double>>&,
                                               Direction) const;

}  // namespace trans::mp
}  // namespace atlas
