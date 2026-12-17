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

#include <memory>
#include <mutex>
#include <vector>

#include "atlas/trans/mp/TransMP.h"
#include "atlas/trans/mp/TransMPDetail.h"
#include "atlas/util/Config.h"

namespace atlas::trans::mp {

/// Direct transforms of fields that do not cover the sphere, which have no unique spherical harmonics: on cropped
/// grids ("regional_dirtrans"), or with missing values ("missing_values"), see TransMP
class TransMP::Regional {
public:
    enum class Method
    {
        none,
        fill,
        least_squares
    };

    /// @param config of the transform (validated)
    Regional(const TransMP&, const eckit::Configuration& config);

    Method method() const { return method_; }  // of cropped grids
    bool missing_values_least_squares() const { return missing_values_least_squares_; }  // or throw

    /// The fields extended to the global grid, and transformed
    template <typename IOValue>
    void fill(const IOValue* const gp_fields[], const detail::SpectralFields<detail::SpectralOutput<IOValue>>&) const;

    /// The coefficients whose inverse transform best matches the fields, regularised
    /// @param mask fit only the points that are not missing values (NaN)
    template <typename IOValue>
    void least_squares(const IOValue* const gp_fields[], const detail::SpectralFields<detail::SpectralOutput<IOValue>>&,
                       bool mask) const;

private:
    // per coefficient of a field, of scalars and of vorticity/divergence: the regularisation, and the diagonal of
    // the normal equations
    struct Diagonals {
        std::vector<double> regularisation;
        std::vector<double> regularisation_wind;
        std::vector<double> diagonal;
        std::vector<double> diagonal_wind;
    };
    Diagonals diagonals() const;

    const TransMP& global_transform() const;  // the transform of the global grid (once)

    const TransMP& trans_;
    const util::Config config_;  // of the transform (for the global transform)
    Method method_;
    double fill_width_;  // degrees
    double lambda_;
    double tolerance_;
    int max_iterations_;
    bool missing_values_least_squares_;

    mutable std::once_flag global_once_;
    mutable std::unique_ptr<TransMP> global_;
};

}  // namespace atlas::trans::mp
