/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMPGeometry.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>

#include "eckit/types/FloatCompare.h"
#include "eckit/utils/SafeCasts.h"

#include "atlas/domain.h"
#include "atlas/grid/StructuredGrid.h"
#include "atlas/grid/detail/spacing/gaussian/Latitudes.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/mp/TransMPDetail.h"
#include "atlas/util/Constants.h"

namespace atlas::trans::mp {

using namespace detail;

namespace {

// The highest zonal wavenumber a row of nx longitudes resolves, at latitude lat (radian) of a grid of ndgl latitudes:
// linear (regular grids, or truncation >= ndgl - 1), quadratic or cubic otherwise, as the reduced Gaussian grids are
// built. From ectrans (G%NMEN in setup_geom_mod.F90; also TransLocal.cc's fourier_truncation), with the same
// arithmetic, including the quadratic weight's integer division (Fortran: 3*(NSMAXLIN-NSMAX)/NDGL), so that mp cuts
// the same wavenumbers as ectrans and "local"
int fourier_truncation(const int truncation, const int nx, const int ndgl, const double lat, const bool regular) {
    const int linear    = ndgl - 1;
    const int quadratic = ndgl * 2 / 3 - 1;
    int trc             = truncation;
    if (truncation >= linear || regular) {
        trc = (nx - 1) / 2;
    }
    else if (truncation >= quadratic) {
        const double weight = 3 * (linear - truncation) / ndgl;
        trc                 = static_cast<int>((nx - 1) / (2 + weight * std::pow(std::cos(lat), 2)));
    }
    else {
        trc = static_cast<int>((nx - 1) / (2 + std::pow(std::cos(lat), 2)) - 1);
    }
    return std::min(truncation, trc);
}

}  // namespace

TransMP::Geometry::Geometry(const Grid& grid, const Domain& domain, const Grid& cropped, const int truncation):
    global(grid) {
    const StructuredGrid g(cropped);
    const idx_t nlats = g.ny();
    idx_t neqtr       = 0;

    // check location of domain relative to the equator:
    for (idx_t j = 0; j < nlats; ++j) {
        // assumptions: latitudes in g.y(j) are monotone and decreasing
        // no assumption on whether we have 0, 1 or 2 latitudes at the equator
        double lat = g.y(j);
        (eckit::types::is_approximately_equal(lat, 0.) ? neqtr : (lat < 0 ? nlatsSH : nlatsNH))++;
    }
    if (neqtr > 0) {
        nlatsNH++;
        nlatsSH++;
    }
    nlatsLegDomain = std::max(nlatsNH, nlatsSH);

    if (not global.domain().global()) {
        // The grid is not a nest of a global grid
        if (RegularGrid(cropped)) {
            nested         = false;
            nlatsNH        = nlats;
            nlatsSH        = 0;
            nlatsLegDomain = nlatsNH;
            global         = cropped;
        }
        else {  // non-nested reduced grids are not supported
            std::ostringstream log;
            log << "Transforms to non-regular regional grids is not supported, unless it defined as a cropping of "
                   "a global grid."
                << std::endl;
            log << "    Input grid: " << grid.spec() << std::endl;
            log << "    Applied domain: " << domain << std::endl;
            log << "    Regional grid after Domain applied (the output grid): " << cropped.spec() << std::endl;
            throw_NotImplemented(log.str(), Here());
        }
    }

    const StructuredGrid gs_global(global);
    ATLAS_ASSERT(gs_global);  // assert structured grid
    nlatsGlobal = gs_global.ny();
    if (cropped.domain().global()) {
        Log::debug() << "Global grid with " << nlats << " latitudes." << std::endl;
    }
    else {
        Log::debug() << "Grid has " << nlats << " latitudes. Global grid has " << nlatsGlobal << std::endl;
    }
    for (idx_t jlat = 0; jlat < nlatsGlobal; jlat++) {
        if (gs_global.y(jlat) > g.y(0)) {
            jlatMin++;
        }
    }
    jlatMinLeg = jlatMin;
    if (nlatsNH < nlatsSH) {
        jlatMinLeg += nlatsNH - nlatsSH;
    }
    if (jlatMin >= (nlatsGlobal + 1) / 2) {
        jlatMinLeg -= 2 * (jlatMin - (nlatsGlobal + 1) / 2);
        if (nlatsGlobal % 2 == 1) {
            jlatMinLeg--;
        }
    }
    if (nested) {
        nlatsLeg        = (nlatsGlobal + 1) / 2;
        nlatsLegReduced = jlatMinLeg + nlatsLegDomain;
    }
    else {
        nlatsLeg        = nlatsLegDomain;
        nlatsLegReduced = nlatsLeg;
    }

    // reduce truncation towards the pole for reduced meshes:
    nlat0.assign(eckit::into_unsigned(truncation) + 1, 0);
    if (nested) {
        int nmen0 = -1;
        for (idx_t jlat = 0; jlat < nlatsGlobal / 2; jlat++) {
            double lat = gs_global.y(jlat) * util::Constants::degreesToRadians();
            int nmen   = fourier_truncation(truncation, gs_global.nx(jlat), nlatsGlobal, lat, RegularGrid(gs_global));
            nmen       = std::max(nmen0, nmen);
            for (int j = nmen0 + 1; j <= nmen; j++) {
                nlat0[j] = std::max(jlatMinLeg, jlat);
            }
            nmen0 = nmen;
        }
        for (int j = nmen0 + 1; j <= truncation; j++) {
            nlat0[j] = nlatsLeg;
        }
    }

    // latitudes of the Legendre polynomials (pole rows moved to latPole)
    const StructuredGrid& gsLeg = nested ? gs_global : g;
    const bool north            = nlatsNH >= nlatsSH || nested;
    for (idx_t j = 0; j < nlatsLeg; ++j) {
        const double lat = north ? gsLeg.y(j) : -gsLeg.y(nlats - 1 - j);
        latitudes.push_back(std::clamp(lat, -latPole, latPole) * util::Constants::degreesToRadians());
    }
}

const std::vector<double>& TransMP::Geometry::gaussian_weights() const {
    std::call_once(gaussian_weights_once_, [this] {
        ATLAS_TRACE("TransMP: direct transforms setup");
        const StructuredGrid gs(global);
        const idx_t N = gs.ny() / 2;
        std::vector<double> lats(eckit::into_unsigned(N));
        std::vector<double> weights(eckit::into_unsigned(N));
        bool gaussian = gs.ny() == 2 * N && N == nlatsLeg;
        if (gaussian) {
            grid::spacing::gaussian::gaussian_quadrature_npole_equator(lats.size(), lats.data(), weights.data());
            for (idx_t j = 0; j < N && gaussian; ++j) {
                gaussian = std::abs(lats[j] - gs.y(j)) < 1.e-9 && std::abs(lats[j] + gs.y(gs.ny() - 1 - j)) < 1.e-9;
            }
        }
        if (not gaussian) {
            throw_NotImplemented("TransMP: direct (and adjoint) transforms need the latitudes of a Gaussian grid",
                                 Here());
        }
        const double sum = std::accumulate(weights.begin(), weights.end(), 0.);
        for (auto& w : weights) {
            w /= 2. * sum;
        }
        gaussian_weights_ = std::move(weights);
    });
    return gaussian_weights_;
}

}  // namespace atlas::trans::mp
