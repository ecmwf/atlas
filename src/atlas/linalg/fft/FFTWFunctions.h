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

// Internal to the FFTW backends (fft/FFTW*.cc), in builds with FFTW

#include <complex>

#include "fftw3.h"

#include "atlas/library/defines.h"

namespace atlas::linalg {

/// FFTW's functions in double precision (libfftw3) or single (libfftw3f, if of the build), which are separate
/// libraries, each with its planner, plans and wisdom
template <typename Real>
struct FFTWFunctions;

#define ATLAS_FFTW_FUNCTIONS(REAL, X)                                                                                  \
    template <>                                                                                                        \
    struct FFTWFunctions<REAL> {                                                                                       \
        using Plan    = X(plan);                                                                                       \
        using Complex = X(complex);                                                                                    \
        static Plan plan_c2r(int n, int howmany, std::complex<REAL>* in, int dist_in, REAL* out, int dist_out,         \
                             unsigned flags) {                                                                         \
            return X(plan_many_dft_c2r)(1, &n, howmany, reinterpret_cast<Complex*>(in), nullptr, 1, dist_in, out,      \
                                        nullptr, 1, dist_out, flags);                                                  \
        }                                                                                                              \
        static Plan plan_r2c(int n, int howmany, REAL* in, int dist_in, std::complex<REAL>* out, int dist_out,         \
                             unsigned flags) {                                                                         \
            return X(plan_many_dft_r2c)(1, &n, howmany, in, nullptr, 1, dist_in, reinterpret_cast<Complex*>(out),      \
                                        nullptr, 1, dist_out, flags);                                                  \
        }                                                                                                              \
        static void execute(Plan plan, std::complex<REAL>* in, REAL* out) {                                            \
            X(execute_dft_c2r)(plan, reinterpret_cast<Complex*>(in), out);                                             \
        }                                                                                                              \
        static void execute(Plan plan, REAL* in, std::complex<REAL>* out) {                                            \
            X(execute_dft_r2c)(plan, in, reinterpret_cast<Complex*>(out));                                             \
        }                                                                                                              \
        static void destroy(Plan plan) { X(destroy_plan)(plan); }                                                      \
    }

#define ATLAS_FFTW_DOUBLE(name) fftw_##name
#define ATLAS_FFTW_SINGLE(name) fftwf_##name

ATLAS_FFTW_FUNCTIONS(double, ATLAS_FFTW_DOUBLE);
#if ATLAS_HAVE_FFTW_SINGLE
ATLAS_FFTW_FUNCTIONS(float, ATLAS_FFTW_SINGLE);
#endif

}  // namespace atlas::linalg
