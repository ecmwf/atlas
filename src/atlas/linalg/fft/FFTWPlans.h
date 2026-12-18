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

// Internal to the FFTW backends (fft/FFTW.cc, fft/FFTWMeasure.cc)

#include <complex>
#include <cstddef>
#include <memory>
#include <string>

#include "atlas/library/defines.h"

namespace atlas::linalg::fftw {

/// How plans are made: estimated (in no time to speak of), or measured (faster transforms, of plans that take long to
/// measure unless FFTW has wisdom of them)
enum class Planning
{
    estimate,
    measure
};

/// Transforms of `howmany` series of n real values each, from (inverse) or to (forward) their n / 2 + 1 complex
/// coefficients, the series dist_real and dist_complex values apart
struct Transform {
    bool inverse;
    int n;
    int howmany;
    int dist_real;
    int dist_complex;
};

Transform inverse(size_t howmany, size_t n, size_t dist_complex, size_t dist_real);
Transform forward(size_t howmany, size_t n, size_t dist_real, size_t dist_complex);

/// How many plans the process has made, and how
struct Planned {
    size_t estimated;
    size_t from_wisdom;
    size_t measured;
};
Planned planned();

/// The process as it started: no plans kept, no wisdom (to test planning; plans in use remain valid)
void forget();

/// FFTW's wisdom of the plans measured by the process, in every precision, as text; and added to from such text
/// (false if it is not wisdom). Only in builds with measured plans (ATLAS_HAVE_FFTW_THREADS)
std::string wisdom();
bool import_wisdom(const std::string&);

/// The FFTW library of the build, as it names itself (as "fftw-3.3.10-sse2-avx"): wisdom is of the library that
/// measured the plans. Empty without FFTW
std::string version();

/// The plans a backend has used, of those of the process.
///
/// The process keeps every plan made, for whichever backend comes to need it: a client setting up a transform for
/// each field (as MIR) plans for the first only. A plan is of a transform and of the alignment of its arrays, and
/// is made on arrays of its own aligned as those given, which are left untouched (measuring overwrites its arrays).
/// Transforms are out of place.
///
/// FFTW's planner is global and not thread-safe: plans are made, and destroyed, under one lock. A backend looks up
/// the process' plans once, so that transforms on several threads share that lock only when they plan.
template <typename Real>
class Plans {
public:
    explicit Plans(Planning);
    ~Plans();

    Plans(const Plans&)            = delete;
    Plans& operator=(const Plans&) = delete;

    void plan(const Transform&, const Real* real, const std::complex<Real>* complex);

    /// The transform, from complex to real if inverse (which overwrites the complex array), from real to complex
    /// otherwise
    void execute(const Transform&, Real* real, std::complex<Real>* complex);

private:
    struct Used;
    const Planning planning_;
    const std::unique_ptr<Used> used_;
};

/// The plans of a backend, in the precisions of the build
struct BackendPlans {
    explicit BackendPlans(Planning planning):
        fp64(planning)
#if ATLAS_HAVE_FFTW_SINGLE
        ,
        fp32(planning)
#endif
    {
    }

    Plans<double> fp64;
#if ATLAS_HAVE_FFTW_SINGLE
    Plans<float> fp32;
#endif
};

}  // namespace atlas::linalg::fftw
