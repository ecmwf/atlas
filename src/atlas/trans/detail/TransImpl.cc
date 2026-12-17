/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "TransImpl.h"

#include <algorithm>
#include <vector>

#include "atlas/grid/Grid.h"
#include "atlas/parallel/mpi/mpi.h"
#include "atlas/runtime/Exception.h"

namespace atlas {
namespace trans {

TransImpl::~TransImpl() = default;

int TransImpl::handle() const {
    ATLAS_NOTIMPLEMENTED;
}

namespace {
// fields held separately, interlaced (fields fastest) as the transforms read them; one field needs no interlacing
const double* interlace(const double* const fields[], int nb_fields, size_t size, std::vector<double>& buffer) {
    if (nb_fields <= 1) {
        return nb_fields == 1 ? fields[0] : nullptr;
    }
    buffer.resize(size * size_t(nb_fields));
    for (int f = 0; f < nb_fields; ++f) {
        for (size_t i = 0; i < size; ++i) {
            buffer[i * size_t(nb_fields) + size_t(f)] = fields[f][i];
        }
    }
    return buffer.data();
}

// the inverse: interlaced fields (fields fastest) to fields held separately
void split(const double interlaced[], int nb_fields, size_t size, double* const fields[]) {
    for (int f = 0; f < nb_fields; ++f) {
        for (size_t i = 0; i < size; ++i) {
            fields[f][i] = interlaced[i * size_t(nb_fields) + size_t(f)];
        }
    }
}
}  // namespace

void TransImpl::invtrans(const int nb_scalar_fields, const double* const scalar_spectra[], double* const gp_fields[],
                         const eckit::Configuration& config) const {
    invtrans(nb_scalar_fields, scalar_spectra, 0, nullptr, nullptr, gp_fields, config);
}

void TransImpl::invtrans(const int nb_scalar_fields, const double* const scalar_spectra[], const int nb_vordiv_fields,
                         const double* const vorticity_spectra[], const double* const divergence_spectra[],
                         double* const gp_fields[], const eckit::Configuration& config) const {
    // fields of all the grid points, and their spectra (on one task, or gathered)
    const bool global = config.getBool("global", false);
    ATLAS_ASSERT_MSG(global || mpi::size() == 1, "TransImpl::invtrans: fields held separately need option global");
    invtrans_interlaced(nb_scalar_fields, scalar_spectra, nb_vordiv_fields, vorticity_spectra, divergence_spectra,
                        gp_fields, global ? nb_spectral_coefficients_global() : nb_spectral_coefficients(),
                        size_t(grid().size()), config);
}

void TransImpl::invtrans_interlaced(const int nb_scalar_fields, const double* const scalar_spectra[],
                                    const int nb_vordiv_fields, const double* const vorticity_spectra[],
                                    const double* const divergence_spectra[], double* const gp_fields[],
                                    size_t nb_sp, size_t nb_gp, const eckit::Configuration& config) const {
    // one output per field, so no options adding outputs (as the "ifs" backend's)
    ATLAS_ASSERT_MSG(not config.getBool("scalar_derivatives", false) && not config.getBool("wind_EW_derivatives", false) &&
                         not config.getBool("vorticity_divergence_fields", false),
                     "TransImpl::invtrans: fields held separately, one output per field (no derivatives, no "
                     "vorticity/divergence fields)");
    const int nb_fields = 2 * nb_vordiv_fields + nb_scalar_fields;

    std::vector<double> sc, vo, di;
    const auto* scalars    = interlace(scalar_spectra, nb_scalar_fields, nb_sp, sc);
    const auto* vorticity  = interlace(vorticity_spectra, nb_vordiv_fields, nb_sp, vo);
    const auto* divergence = interlace(divergence_spectra, nb_vordiv_fields, nb_sp, di);

    // grid-point fields contiguous in the caller's memory are written in place, otherwise split after
    bool contiguous = true;
    for (int f = 1; f < nb_fields && contiguous; ++f) {
        contiguous = gp_fields[f] == gp_fields[0] + size_t(f) * nb_gp;
    }
    std::vector<double> buffer(contiguous ? 0 : nb_gp * size_t(nb_fields));
    double* gp = contiguous ? gp_fields[0] : buffer.data();

    if (nb_vordiv_fields == 0) {
        invtrans(nb_scalar_fields, scalars, gp, config);
    }
    else if (nb_scalar_fields == 0) {
        invtrans(nb_vordiv_fields, vorticity, divergence, gp, config);
    }
    else {
        invtrans(nb_scalar_fields, scalars, nb_vordiv_fields, vorticity, divergence, gp, config);
    }

    for (int f = 0; f < nb_fields && not contiguous; ++f) {
        std::copy(gp + size_t(f) * nb_gp, gp + size_t(f + 1) * nb_gp, gp_fields[f]);
    }
}

void TransImpl::dirtrans(const int nb_scalar_fields, const double* const gp_fields[], double* const scalar_spectra[],
                         const eckit::Configuration& config) const {
    dirtrans(nb_scalar_fields, 0, gp_fields, scalar_spectra, nullptr, nullptr, config);
}

void TransImpl::dirtrans(const int nb_scalar_fields, const int nb_vordiv_fields, const double* const gp_fields[],
                         double* const scalar_spectra[], double* const vorticity_spectra[],
                         double* const divergence_spectra[], const eckit::Configuration& config) const {
    const bool global = config.getBool("global", false);
    ATLAS_ASSERT_MSG(global || mpi::size() == 1, "TransImpl::dirtrans: fields held separately need option global");
    dirtrans_interlaced(nb_scalar_fields, nb_vordiv_fields, gp_fields, scalar_spectra, vorticity_spectra,
                        divergence_spectra, global ? nb_spectral_coefficients_global() : nb_spectral_coefficients(),
                        size_t(grid().size()), config);
}

void TransImpl::dirtrans_interlaced(const int nb_scalar_fields, const int nb_vordiv_fields,
                                    const double* const gp_fields[], double* const scalar_spectra[],
                                    double* const vorticity_spectra[], double* const divergence_spectra[],
                                    size_t nb_sp, size_t nb_gp, const eckit::Configuration& config) const {
    // grid-point fields one after the other (winds: u of each pair, then v of each pair), unless they already are
    auto gather = [nb_gp](const double* const fields[], int nb_fields, std::vector<double>& buffer) {
        bool contiguous = true;
        for (int f = 1; f < nb_fields && contiguous; ++f) {
            contiguous = fields[f] == fields[0] + size_t(f) * nb_gp;
        }
        if (nb_fields == 0 || contiguous) {
            return nb_fields == 0 ? static_cast<const double*>(nullptr) : fields[0];
        }
        buffer.resize(nb_gp * size_t(nb_fields));
        for (int f = 0; f < nb_fields; ++f) {
            std::copy(fields[f], fields[f] + nb_gp, buffer.data() + size_t(f) * nb_gp);
        }
        return static_cast<const double*>(buffer.data());
    };

    // spectra interlaced (fields fastest) by the transforms, split after; one field needs no interlacing
    auto spectra = [nb_sp](double* const fields[], int nb_fields, std::vector<double>& buffer) {
        if (nb_fields == 1) {
            return fields[0];
        }
        buffer.resize(nb_sp * size_t(nb_fields));
        return buffer.data();
    };

    if (nb_vordiv_fields > 0) {
        std::vector<double> gp, vo, di;
        double* vor = spectra(vorticity_spectra, nb_vordiv_fields, vo);
        double* div = spectra(divergence_spectra, nb_vordiv_fields, di);
        dirtrans(nb_vordiv_fields, gather(gp_fields, 2 * nb_vordiv_fields, gp), vor, div, config);
        if (nb_vordiv_fields > 1) {
            split(vor, nb_vordiv_fields, nb_sp, vorticity_spectra);
            split(div, nb_vordiv_fields, nb_sp, divergence_spectra);
        }
    }
    if (nb_scalar_fields > 0) {
        std::vector<double> gp, sc;
        double* sp = spectra(scalar_spectra, nb_scalar_fields, sc);
        dirtrans(nb_scalar_fields, gather(gp_fields + 2 * nb_vordiv_fields, nb_scalar_fields, gp), sp, config);
        if (nb_scalar_fields > 1) {
            split(sp, nb_scalar_fields, nb_sp, scalar_spectra);
        }
    }
}

}  // namespace trans
}  // namespace atlas
