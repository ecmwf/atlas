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

// Internal to the FFT backends of vendor libraries (fft/MKL.cc, fft/FFTWPlans.cc)

#include <cfenv>

#include "atlas/library/FloatingPointExceptions.h"

namespace atlas::linalg::fft {

/// The FFTs of vendor libraries raise floating point exceptions in arithmetic of their own (MKL in single precision
/// with AVX-512: overflow, of transforms that are correct), which trap where atlas has trapping enabled (ATLAS_FPE).
/// In the scope of one of these they are not trapped, and those raised are cleared
class VendorTraps {
public:
    VendorTraps():
        overflow_(library::disable_floating_point_exception(FE_OVERFLOW)),
        invalid_(library::disable_floating_point_exception(FE_INVALID)),
        divbyzero_(library::disable_floating_point_exception(FE_DIVBYZERO)) {}

    ~VendorTraps() {
        if (overflow_ || invalid_ || divbyzero_) {
            std::feclearexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO);
        }
        if (overflow_) {
            library::enable_floating_point_exception(FE_OVERFLOW);
        }
        if (invalid_) {
            library::enable_floating_point_exception(FE_INVALID);
        }
        if (divbyzero_) {
            library::enable_floating_point_exception(FE_DIVBYZERO);
        }
    }

    VendorTraps(const VendorTraps&)            = delete;
    VendorTraps& operator=(const VendorTraps&) = delete;

private:
    const bool overflow_;  // if it was trapped
    const bool invalid_;
    const bool divbyzero_;
};

}  // namespace atlas::linalg::fft
