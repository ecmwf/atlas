/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#pragma once

#include <vector>

#include "atlas/grid/Grid.h"
#include "atlas/trans/mp/TransMP.h"
#include "atlas/trans/mp/TransMPDetail.h"

namespace atlas::trans::mp {

/// The inverse transforms of unstructured grids (and of structured grids with a projection), point by point, in
/// fp64: at each point the Legendre polynomials of its latitude (by Belousov's method, one latitude at a time: see
/// LegendrePolynomialsMP.h), the Fourier coefficients of each field, and their sum at its longitude.
///
/// There are no rows of points to share polynomials or FFTs between, so this is slow, and for few points. The
/// polynomials of every point can be computed once ("precompute"), for the transforms that follow, at the cost of
/// their memory.
class TransMP::Unstructured {
public:
    /// @param warn of the memory of precomputed polynomials, and of the transforms being slow
    Unstructured(const Grid&, int truncation, bool precompute, bool warn);

    /// The first nb_wind_fields fields are U = u cos(lat), V = v cos(lat): the winds are U, V / cos(lat), and at a
    /// pole their limit (as on the pole rows of structured grids)
    template <typename IOValue>
    void inverse(const std::vector<detail::SpectralField<IOValue>>& spectra, int nb_wind_fields,
                 IOValue* const gp_fields[]) const;

private:
    std::vector<PointLonLat> points_;
    const int truncation_;
    const bool warn_;
    std::vector<double> precomputed_;  // the polynomials of each point, if precomputed
};

}  // namespace atlas::trans::mp
