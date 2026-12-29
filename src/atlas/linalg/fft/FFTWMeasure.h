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

#include <string>

#include "atlas/linalg/fft/FFT.h"

namespace atlas::linalg {

/// "fftw-measure": FFTW with measured plans (FFTW_MEASURE), where "fftw-estimate" (linalg::FFTW) estimates them:
/// faster transforms, of plans that take long to measure unless FFTW has wisdom of them. The wisdom of the plans made
/// is exported for another process to import (wisdom, import_wisdom): plans are then made from it, and measured
/// otherwise (with a warning, once per process).
///
/// Only in builds with FFTW itself and its threads library (ATLAS_HAVE_FFTW_THREADS, for FFTW's planner to serialise
/// those planning elsewhere in the process; not with the FFTW interface of a vendor library, which has no wisdom),
/// where fft::create makes it. In single precision (fp32), with libfftw3f and its threads library as well.
class FFTWMeasure : public FFTW {
public:
    static const std::string& static_type() {
        static std::string _static_type{"fftw-measure"};
        return _static_type;
    }
    const std::string& type() const override { return static_type(); }

    FFTWMeasure();

    /// FFTW's wisdom (of all plans measured by the process, in both precisions): as text (empty if there is none),
    /// and added to from text (false if it is not wisdom; a wisdom already imported is not parsed again)
    std::string wisdom() const override;
    bool import_wisdom(const std::string&) override;
};

}  // namespace atlas::linalg
