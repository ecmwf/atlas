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

#include <vector>

#include "atlas/trans/mp/TransMP.h"
#include "atlas/trans/mp/TransMPDetail.h"

namespace atlas::trans::mp {

/// Spectral vorticity and divergence (up to a truncation T) to and from the spectral winds U = u cos(lat), V = v
/// cos(lat), or u / cos(lat), v / cos(lat) (up to T + 1: one more total wavenumber), in fp64
class TransMP::VorDiv {
public:
    explicit VorDiv(int truncation);

    /// U, V from the vorticity and divergence of one pair (which can be of lower truncation)
    template <typename SpValue, typename UVValue>
    void to_UV(const detail::SpectralField<SpValue>& vorticity, const detail::SpectralField<SpValue>& divergence,
               UVValue U[], UVValue V[]) const;

    /// The transpose of to_UV
    template <typename SpValue>
    void to_UV_adjoint(const SpValue U[], const SpValue V[], const detail::SpectralOutput<SpValue>& vorticity,
                       const detail::SpectralOutput<SpValue>& divergence) const;

    /// Vorticity and divergence of one pair from the spectra of u / cos(lat), v / cos(lat)
    template <typename SpValue>
    void from_UV(const SpValue Uc[], const SpValue Vc[], const detail::SpectralOutput<SpValue>& vorticity,
                 const detail::SpectralOutput<SpValue>& divergence) const;

private:
    // (Temperton 1991, eq. 2.12-2.13), up to truncation_ + 1
    const int truncation_;
    std::vector<double> epsilon_;
    std::vector<double> laplacian_inverse_;
};

}  // namespace atlas::trans::mp
