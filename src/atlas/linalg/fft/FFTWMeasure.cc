/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "FFTWMeasure.h"

#include "atlas/linalg/fft/FFTWPlans.h"

namespace atlas::linalg {

FFTWMeasure::FFTWMeasure(): FFTW(fftw::Planning::measure) {}

std::string FFTWMeasure::wisdom() const {
    return fftw::wisdom();
}

bool FFTWMeasure::import_wisdom(const std::string& wisdom) {
    return fftw::import_wisdom(wisdom);
}

}  // namespace atlas::linalg
