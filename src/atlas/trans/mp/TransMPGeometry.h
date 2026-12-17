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

#include <mutex>
#include <vector>

#include "atlas/grid/Grid.h"
#include "atlas/library/config.h"
#include "atlas/trans/mp/TransMP.h"

namespace atlas {
class Domain;
}

namespace atlas::trans::mp {

/// Structured grids: where the grid's rows are among the latitudes of the Legendre polynomials, which are those of a
/// hemisphere (from the pole) of the global grid it is cropped from, or its own rows if it is a regional grid not
/// nested in a global one (regular only: transformed without FFT)
class TransMP::Geometry {
public:
    /// @param grid the grid as given, from which the transform's grid is cropped (to domain)
    Geometry(const Grid& grid, const Domain& domain, const Grid& cropped, int truncation);

    Grid global;         // the global grid, or the cropped grid itself if it is not nested in one
    bool nested{true};   // in a global grid
    idx_t nlatsGlobal{0};
    idx_t jlatMin{0};    // the global row of the grid's first row
    idx_t jlatMinLeg{0};  // the first latitude of the polynomials in the domain
    idx_t nlatsNH{0};     // rows north of the equator, south of it; rows on the equator count in both
    idx_t nlatsSH{0};
    idx_t nlatsLegDomain{0};   // latitudes of the polynomials in the domain (the hemisphere with most rows)
    idx_t nlatsLeg{0};         // latitudes of the polynomials
    idx_t nlatsLegReduced{0};  // latitudes of the polynomials to the domain's nearest to the equator: those used
    std::vector<double> latitudes;  // of the polynomials (radian; pole rows moved to latPole)

    // Per zonal wavenumber, the first latitude of the polynomials it is transformed at: on reduced grids, rows
    // towards the pole have too few points for the higher wavenumbers
    std::vector<idx_t> nlat0;

    /// Gaussian quadrature weights of the latitudes of the polynomials, normalised to sum 1/2 (computed once, on the
    /// first direct transform)
    /// @throws if these are not the latitudes of a Gaussian grid
    const std::vector<double>& gaussian_weights() const;

private:
    mutable std::once_flag gaussian_weights_once_;
    mutable std::vector<double> gaussian_weights_;
};

}  // namespace atlas::trans::mp
