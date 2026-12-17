/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// TransMP: the inverse transforms (and their Field and FieldSet versions)

#include "atlas/trans/mp/TransMP.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/grid/Iterator.h"
#include "atlas/grid/StructuredGrid.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/mp/LegendrePolynomialsMP.h"
#include "atlas/trans/mp/TransMPDetail.h"
#include "atlas/trans/mp/TransMPFourier.h"
#include "atlas/trans/mp/TransMPLegendre.h"
#include "atlas/trans/mp/TransMPVorDiv.h"
#include "atlas/util/Constants.h"

namespace atlas {
namespace trans::mp {

using namespace detail;

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans(const Field& spfield, Field& gpfield, const eckit::Configuration& config) const {
    int nb_scalar_fields = 1;
    ATLAS_ASSERT(spfield.rank() == 1, "TransMP::invtrans: rank-1 fields (one scalar field)");
    ATLAS_ASSERT(gpfield.rank() == 1, "TransMP::invtrans: rank-1 fields (one scalar field)");
    const auto scalar_spectra = array::make_view<double, 1>(spfield);
    auto gp_fields            = array::make_view<double, 1>(gpfield);
    ATLAS_ASSERT(gp_fields.shape(0) >= grid().size());
    ATLAS_ASSERT(scalar_spectra.size() == nb_spectral_coefficients());

    invtrans(nb_scalar_fields, scalar_spectra.data(), gp_fields.data(), config);
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans(const FieldSet& spfields, FieldSet& gpfields, const eckit::Configuration& config) const {
    ATLAS_ASSERT(spfields.size() == gpfields.size());
    for (idx_t f = 0; f < spfields.size(); ++f) {
        invtrans(spfields[f], gpfields[f], config);
    }
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_grad(const Field& /*spfield*/, Field& /*gradfield*/, const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_grad(const FieldSet& /*spfields*/, FieldSet& /*gradfields*/, const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

static void gp_transpose(const int nb_size, const int nb_fields, const double gp_tmp[], double gp_fields[]) {
    for (int jgp = 0; jgp < nb_size; jgp++) {
        for (int jfld = 0; jfld < nb_fields; jfld++) {
            gp_fields[jfld * nb_size + jgp] = gp_tmp[jgp * nb_fields + jfld];
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_vordiv2wind(const Field& spvor, const Field& spdiv, Field& gpwind,
                                   const eckit::Configuration& config) const {
    ATLAS_ASSERT(spvor.rank() == spdiv.rank(), "Vorticity and divergence ranks must match");
    ATLAS_ASSERT(spvor.shape() == spdiv.shape(), "Vorticity and divergence shapes must match");
    ATLAS_ASSERT(spvor.rank() == 1 || spvor.rank() == 2, "TransMP::invtrans_vordiv2wind: rank-1 or rank-2 spectral fields");

    if (spvor.rank() == 2) {
        // Rank-2 spectral fields (spectral coefficients, levels) require a rank-3 wind field (grid points, levels, 2);
        // the array version takes the spectra as they are, and gives winds (component, level, point)
        const int nb_vordiv_fields = static_cast<int>(spvor.shape(1));
        const idx_t nb_grid_points = grid().size();
        const size_t nb_levels     = eckit::into_unsigned(nb_vordiv_fields);
        const size_t nb_points     = eckit::into_unsigned(nb_grid_points);

        ATLAS_ASSERT(gpwind.rank() == 3, "Rank-2 spectral fields require a rank-3 wind field");
        ATLAS_ASSERT(gpwind.shape(0) == nb_grid_points, "Wind horizontal dimension must match the grid size");
        ATLAS_ASSERT(gpwind.shape(1) == nb_vordiv_fields, "Wind levels must match the spectral fields");
        ATLAS_ASSERT(gpwind.shape(2) == 2, "Wind field must have two components");

        const auto vorticity_spectra    = array::make_view<double, 2>(spvor);
        const auto divergence_spectra   = array::make_view<double, 2>(spdiv);
        auto gp_fields                  = array::make_view<double, 3>(gpwind);
        const size_t spectral_data_size = nb_spectral_coefficients() * nb_levels;
        ATLAS_ASSERT(vorticity_spectra.size() == spectral_data_size);
        ATLAS_ASSERT(divergence_spectra.size() == spectral_data_size);

        PooledBuffer<double> wind(2 * nb_levels * nb_points);
        invtrans(nb_vordiv_fields, vorticity_spectra.data(), divergence_spectra.data(), wind.data(), config);

        for (idx_t point = 0; point < nb_grid_points; ++point) {
            for (idx_t level = 0; level < nb_vordiv_fields; ++level) {
                for (idx_t c = 0; c < 2; ++c) {
                    gp_fields(point, level, c) =
                        wind[(size_t(c) * nb_levels + size_t(level)) * nb_points + size_t(point)];
                }
            }
        }
        return;
    }

    int nb_vordiv_fields          = 1;
    const auto vorticity_spectra  = array::make_view<double, 1>(spvor);
    const auto divergence_spectra = array::make_view<double, 1>(spdiv);
    auto gp_fields                = array::make_view<double, 2>(gpwind);

    ATLAS_ASSERT(vorticity_spectra.size() == nb_spectral_coefficients());
    ATLAS_ASSERT(divergence_spectra.size() == nb_spectral_coefficients());

    if (gp_fields.shape(1) == grid().size() && gp_fields.shape(0) == 2) {
        invtrans(nb_vordiv_fields, vorticity_spectra.data(), divergence_spectra.data(), gp_fields.data(), config);
    }
    else if (gp_fields.shape(0) == grid().size() && gp_fields.shape(1) == 2) {
        array::ArrayT<double> gpwind_t(gp_fields.shape(1), gp_fields.shape(0));
        auto gp_fields_t = array::make_view<double, 2>(gpwind_t);
        invtrans(nb_vordiv_fields, vorticity_spectra.data(), divergence_spectra.data(), gp_fields_t.data(), config);
        gp_transpose(2, grid().size(), gp_fields_t.data(), gp_fields.data());
    }
    else {
        ATLAS_NOTIMPLEMENTED;
    }
}

void TransMP::invtrans_adj(const Field& gpfield, Field& spfield, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_adj(const FieldSet& gpfields, FieldSet& spfields, const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_grad_adj(const Field& /*gradfield*/, Field& /*spfield*/, const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_grad_adj(const FieldSet& /*gradfields*/, FieldSet& /*spfields*/,
                                const eckit::Configuration&) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans_vordiv2wind_adj(const Field& gpwind, Field& spvor, Field& spdiv,
                                       const eckit::Configuration& config) const {
    ATLAS_NOTIMPLEMENTED;
}

// --------------------------------------------------------------------------------------------------------------------

void TransMP::invtrans(const int nb_scalar_fields, const double scalar_spectra[], double gp_fields[],
                       const eckit::Configuration&) const {
    invtrans_fields<double>({interleaved(scalar_spectra, nb_scalar_fields, truncation_), {}, {}},
                            contiguous(gp_fields, nb_scalar_fields, eckit::into_unsigned(grid_.size())).data());
}

void TransMP::invtrans(const int nb_vordiv_fields, const double vorticity_spectra[], const double divergence_spectra[],
                       double gp_fields[], const eckit::Configuration& config) const {
    invtrans(0, nullptr, nb_vordiv_fields, vorticity_spectra, divergence_spectra, gp_fields, config);
}

void TransMP::invtrans(const int nb_scalar_fields, const double scalar_spectra[], const int nb_vordiv_fields,
                       const double vorticity_spectra[], const double divergence_spectra[], double gp_fields[],
                       const eckit::Configuration&) const {
    invtrans_fields<double>(
        {interleaved(scalar_spectra, nb_scalar_fields, truncation_),
         interleaved(vorticity_spectra, nb_vordiv_fields, truncation_),
         interleaved(divergence_spectra, nb_vordiv_fields, truncation_)},
        contiguous(gp_fields, 2 * nb_vordiv_fields + nb_scalar_fields, eckit::into_unsigned(grid_.size())).data());
}

void TransMP::invtrans(const int nb_scalar_fields, const double* const scalar_spectra[], double* const gp_fields[],
                       const eckit::Configuration&) const {
    invtrans_fields<double>({separate(scalar_spectra, nb_scalar_fields, truncation_), {}, {}}, gp_fields);
}

void TransMP::invtrans(const int nb_scalar_fields, const double* const scalar_spectra[], const int nb_vordiv_fields,
                       const double* const vorticity_spectra[], const double* const divergence_spectra[],
                       double* const gp_fields[], const eckit::Configuration&) const {
    invtrans_fields<double>({separate(scalar_spectra, nb_scalar_fields, truncation_),
                             separate(vorticity_spectra, nb_vordiv_fields, truncation_),
                             separate(divergence_spectra, nb_vordiv_fields, truncation_)},
                            gp_fields);
}

// --------------------------------------------------------------------------------------------------------------------

// U, V of each pair (one array per field, up to truncation_ + 1) then scalars (as given, up to truncation_), in one
// transform, without copying the scalars or merging any fields
template <typename IOValue>
void TransMP::invtrans_fields(const SpectralFields<SpectralField<IOValue>>& spectra,
                              IOValue* const gp_fields[]) const {
    ATLAS_ASSERT(spectra.vorticity.size() == spectra.divergence.size());
    const size_t nb_vordiv = spectra.vorticity.size();
    if (spectra.scalars.empty() && nb_vordiv == 0) {
        return;
    }
    ATLAS_TRACE("TransMP::invtrans");

    const size_t size_uv = 2 * legendre_size(eckit::into_unsigned(truncation_ + 1));
    PooledBuffer<IOValue> UV(2 * nb_vordiv * size_uv);  // U of each pair, then V of each pair
    std::vector<SpectralField<IOValue>> fields;
    if (nb_vordiv > 0) {
        ATLAS_TRACE("vordiv to UV");
        for (size_t i = 0; i < nb_vordiv; i++) {
            vordiv_->to_UV(spectra.vorticity[i], spectra.divergence[i], UV.data() + size_uv * i,
                           UV.data() + size_uv * (nb_vordiv + i));
        }
        for (size_t i = 0; i < 2 * nb_vordiv; i++) {
            fields.push_back({UV.data() + size_uv * i, 1, truncation_ + 1});
        }
    }
    fields.insert(fields.end(), spectra.scalars.begin(), spectra.scalars.end());

    const int nb_wind_fields = 2 * int(nb_vordiv);
    if (not legendre_) {
        invtrans_unstructured(fields, nb_wind_fields, gp_fields);
    }
    else if (precision_ == Precision::fp32) {
        invtrans_structured<float>(fields, nb_wind_fields, gp_fields);
    }
    else {
        invtrans_structured<double>(fields, nb_wind_fields, gp_fields);
    }
}

// --------------------------------------------------------------------------------------------------------------------

namespace {

// The limit of U/cos(lat) at a pole, where U vanishes: only m = 1 contributes, P_n^1(sin(lat)) / cos(lat) -> L_n =
// sqrt((2n + 1) n (n + 1)) / 2 at the north pole, (-1)^(n + 1) L_n at the south pole. With the Fourier convention of
// the transform, the wind there is 2 (A_r cos(lon) - A_i sin(lon)), A = sum_n U_n^1 L_n (a sum of T terms): the values
// differ with longitude, as the local east/north directions turn
template <typename Value>
struct PoleWind {
    Value a_r = 0;
    Value a_i = 0;

    template <typename Field>
    PoleWind(const Field& field, const bool south) {
        const int T = field.truncation;
        for (int n = 1; n <= T; n++) {
            const double sign = south && n % 2 == 0 ? -1. : 1.;
            const auto L      = static_cast<Value>(sign * std::sqrt((2. * n + 1.) * n * (n + 1.)) / 2.);
            const size_t k    = 2 * spectral_index(T, 1, n);
            a_r += static_cast<Value>(field[k]) * L;
            a_i += static_cast<Value>(field[k + 1]) * L;
        }
    }

    Value at(const double lon) const { return 2 * (a_r * Value(std::cos(lon)) - a_i * Value(std::sin(lon))); }
};

}  // namespace

template <typename Value, typename IOValue>
void TransMP::invtrans_structured(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                                  IOValue* const gp_fields[]) const {
    const int nb_fields = int(spectra.size());
    ATLAS_TRACE("invtrans_uv structured");
    const StructuredGrid g(grid_);
    const int nlats = g.ny();

    // Fourier coefficients, fully written by the Legendre transform
    PooledBuffer<Value> scl_fourier(spectra.size() * 2 * eckit::into_unsigned(nlats) *
                                    eckit::into_unsigned(truncation_ + 1));

    legendre_->inverse(nlats, spectra, scl_fourier.data());
    fourier_->inverse(nb_fields, scl_fourier.data(), gp_fields);

    // u, v from U = u cos(lat), V = v cos(lat)
    if (nb_wind_fields > 0) {
        ATLAS_TRACE("compute u,v from U,V");
        std::vector<IOValue> coslatinvs(nlats);
        for (idx_t j = 0; j < nlats; ++j) {
            const double lat = std::clamp(g.y(j), -latPole, latPole);
            coslatinvs[j]    = static_cast<IOValue>(1. / std::cos(lat * util::Constants::degreesToRadians()));
        }
        for (idx_t jfld = 0; jfld < nb_wind_fields; jfld++) {
            IOValue* gp = gp_fields[jfld];
            for (idx_t jlat = 0; jlat < nlats; jlat++) {
                for (idx_t jlon = 0, nx = g.nx(jlat); jlon < nx; jlon++) {
                    *gp++ *= coslatinvs[jlat];
                }
            }
        }

        // Pole rows: the limit of U/cos(lat) (PoleWind, in the working precision), as the division (at latPole above)
        // amplifies the rounding errors of U by 1/cos(latPole) ~ 6e8 (meaningless winds in fp32)
        const std::vector<size_t> offset = row_offsets(g);
        for (idx_t jlat = 0; jlat < nlats; jlat++) {
            const double y = g.y(jlat);
            if (std::abs(y) != 90.) {
                continue;
            }
            for (idx_t jfld = 0; jfld < nb_wind_fields; jfld++) {
                const PoleWind<Value> wind(spectra[jfld], y < 0.);
                IOValue* gp = gp_fields[jfld] + offset[jlat];
                for (idx_t jlon = 0, nx = g.nx(jlat); jlon < nx; jlon++) {
                    gp[jlon] = static_cast<IOValue>(wind.at(g.x(jlon, jlat) * util::Constants::degreesToRadians()));
                }
            }
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Unstructured grids (as "local"): per point, the Legendre polynomials at its latitude (precomputed, or computed in
// turn), the Fourier coefficients of each field and their sum at its longitude, in fp64; winds are U, V / cos(lat),
// at a pole as pole rows (PoleWind)
template <typename IOValue>
void TransMP::invtrans_unstructured(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                                    IOValue* const gp_fields[]) const {
    ATLAS_TRACE("invtrans_unstructured");
    if (not precompute_ && warning()) {
        Log::warning() << "TransMP: unstructured grids are transformed point by point, without FFT (slow)"
                       << std::endl;
    }

    const int trc     = truncation_ + 1;  // of the polynomials
    const size_t size = legendre_size(eckit::into_unsigned(trc));
    LegendrePolynomialsWorkspace workspace(trc);
    std::vector<double> legendre(precompute_ ? 0 : size);
    std::vector<double> cos_m(eckit::into_unsigned(trc + 1));
    std::vector<double> sin_m(cos_m.size());

    size_t ip = 0;
    for (const PointLonLat p : grid_.lonlat()) {
        const double lon = p.lon() * util::Constants::degreesToRadians();
        const double lat = p.lat() * util::Constants::degreesToRadians();
        const double* P  = precompute_ ? unstructured_legendre_.data() + size * ip : legendre.data();
        if (not precompute_) {
            compute_legendre_polynomials_lat(lat, legendre.data(), workspace);
        }
        for (int m = 0; m <= trc; m++) {
            cos_m[m] = std::cos(m * lon);
            sin_m[m] = std::sin(m * lon);
        }

        for (size_t jfld = 0; jfld < spectra.size(); jfld++) {
            const auto& field = spectra[jfld];
            const int T       = field.truncation;
            double value      = 0.;
            for (int m = 0; m <= T; m++) {
                const double* Pm = P + size_t((2 * trc + 3 - m) * m / 2) - size_t(m);  // indexed by n
                const size_t k0  = size_t((2 * T + 3 - m) * m / 2) - size_t(m);     // of (m, n) in the field
                double re        = 0.;
                double im        = 0.;
                for (int n = m; n <= T; n++) {
                    re += static_cast<double>(field[2 * (k0 + size_t(n))]) * Pm[n];
                    im += static_cast<double>(field[2 * (k0 + size_t(n)) + 1]) * Pm[n];
                }
                value += m == 0 ? re : 2. * (re * cos_m[m] - im * sin_m[m]);
            }
            if (int(jfld) >= nb_wind_fields) {
                gp_fields[jfld][ip] = static_cast<IOValue>(value);
            }
            else if (std::abs(p.lat()) == 90.) {
                gp_fields[jfld][ip] = static_cast<IOValue>(PoleWind<double>(field, p.lat() < 0.).at(lon));
            }
            else {
                const double latw = std::clamp(p.lat(), -latPole, latPole) * util::Constants::degreesToRadians();
                gp_fields[jfld][ip] = static_cast<IOValue>(value / std::cos(latw));
            }
        }
        ++ip;
    }
}

// (used by the direct transforms of cropped grids)
template void TransMP::invtrans_fields<double>(const SpectralFields<SpectralField<double>>&, double* const[]) const;

}  // namespace trans::mp
}  // namespace atlas
