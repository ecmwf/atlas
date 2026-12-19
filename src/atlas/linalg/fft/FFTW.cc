/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "FFT.h"

#include "atlas/library/defines.h"
#include "atlas/linalg/fft/FFTWPlans.h"
#include "atlas/runtime/Exception.h"

namespace atlas::linalg {

FFTW::Planned FFTW::planned() {
    const auto planned = fftw::planned();
    return {planned.estimated, planned.from_wisdom, planned.measured};
}

void FFTW::forget() {
    fftw::forget();
}

#if ATLAS_HAVE_FFTW

FFTW::FFTW(): FFTW(fftw::Planning::estimate) {}

FFTW::FFTW(const fftw::Planning planning): plans_(new fftw::BackendPlans(planning)) {}

FFTW::~FFTW() = default;

void FFTW::do_plan_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const {
    plans_->fp64.plan(fftw::inverse(1, size_out, size_out / 2 + 1, size_out), out, in);
}

void FFTW::do_plan_inverse_c2r_many(size_t howmany, size_t /*size_in*/, size_t size_out, size_t dist_in,
                                    size_t dist_out, std::complex<double>* in, double* out) const {
    plans_->fp64.plan(fftw::inverse(howmany, size_out, dist_in, dist_out), out, in);
}

void FFTW::do_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const {
    plans_->fp64.execute(fftw::inverse(1, size_out, size_out / 2 + 1, size_out), out, in);
}

void FFTW::do_inverse_c2r_many(size_t howmany, size_t /*size_in*/, size_t size_out, size_t dist_in, size_t dist_out,
                               std::complex<double>* in, double* out) const {
    plans_->fp64.execute(fftw::inverse(howmany, size_out, dist_in, dist_out), out, in);
}

void FFTW::do_plan_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const {
    plans_->fp64.plan(fftw::forward(1, size_in, size_in, size_in / 2 + 1), in, out);
}

void FFTW::do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t /*size_out*/, size_t dist_in,
                                    size_t dist_out, double* in, std::complex<double>* out) const {
    plans_->fp64.plan(fftw::forward(howmany, size_in, dist_in, dist_out), in, out);
}

void FFTW::do_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const {
    plans_->fp64.execute(fftw::forward(1, size_in, size_in, size_in / 2 + 1), in, out);
}

void FFTW::do_forward_r2c_many(size_t howmany, size_t size_in, size_t /*size_out*/, size_t dist_in, size_t dist_out,
                               double* in, std::complex<double>* out) const {
    plans_->fp64.execute(fftw::forward(howmany, size_in, dist_in, dist_out), in, out);
}

// Single precision: with libfftw3f, otherwise not implemented (as FFT)

#if ATLAS_HAVE_FFTW_SINGLE

void FFTW::do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                                    std::complex<float>* in, float* out) const {
    plans_->fp32.plan(fftw::inverse(howmany, size_out, dist_in, dist_out), out, in);
}

void FFTW::do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                               std::complex<float>* in, float* out) const {
    plans_->fp32.execute(fftw::inverse(howmany, size_out, dist_in, dist_out), out, in);
}

void FFTW::do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                                    std::complex<float>* out) const {
    plans_->fp32.plan(fftw::forward(howmany, size_in, dist_in, dist_out), in, out);
}

void FFTW::do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                               std::complex<float>* out) const {
    plans_->fp32.execute(fftw::forward(howmany, size_in, dist_in, dist_out), in, out);
}

#else

void FFTW::do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                                    std::complex<float>* in, float* out) const {
    FFT::do_plan_inverse_c2r_many(howmany, size_out, dist_in, dist_out, in, out);
}

void FFTW::do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                               std::complex<float>* in, float* out) const {
    FFT::do_inverse_c2r_many(howmany, size_out, dist_in, dist_out, in, out);
}

void FFTW::do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                                    std::complex<float>* out) const {
    FFT::do_plan_forward_r2c_many(howmany, size_in, dist_in, dist_out, in, out);
}

void FFTW::do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                               std::complex<float>* out) const {
    FFT::do_forward_r2c_many(howmany, size_in, dist_in, dist_out, in, out);
}

#endif

#else

// Without FFTW: not a backend of the build (see fft/Backend.cc), and not to be constructed

FFTW::FFTW() {
    throw_Exception("Atlas was not compiled with FFTW support", Here());
}

FFTW::FFTW(fftw::Planning): FFTW() {}

FFTW::~FFTW() = default;

#define ATLAS_FFTW_NOT_SUPPORTED(...)                                                                                  \
    void FFTW::__VA_ARGS__ const {                                                                                     \
        throw_Exception("Atlas was not compiled with FFTW support", Here());                                           \
    }

ATLAS_FFTW_NOT_SUPPORTED(do_plan_inverse_c2r(size_t, std::complex<double>*, double*))
ATLAS_FFTW_NOT_SUPPORTED(do_plan_inverse_c2r_many(size_t, size_t, size_t, size_t, size_t, std::complex<double>*, double*))
ATLAS_FFTW_NOT_SUPPORTED(do_inverse_c2r(size_t, std::complex<double>*, double*))
ATLAS_FFTW_NOT_SUPPORTED(do_inverse_c2r_many(size_t, size_t, size_t, size_t, size_t, std::complex<double>*, double*))
ATLAS_FFTW_NOT_SUPPORTED(do_plan_forward_r2c(size_t, double*, std::complex<double>*))
ATLAS_FFTW_NOT_SUPPORTED(do_plan_forward_r2c_many(size_t, size_t, size_t, size_t, size_t, double*, std::complex<double>*))
ATLAS_FFTW_NOT_SUPPORTED(do_forward_r2c(size_t, double*, std::complex<double>*))
ATLAS_FFTW_NOT_SUPPORTED(do_forward_r2c_many(size_t, size_t, size_t, size_t, size_t, double*, std::complex<double>*))
ATLAS_FFTW_NOT_SUPPORTED(do_plan_inverse_c2r_many(size_t, size_t, size_t, size_t, std::complex<float>*, float*))
ATLAS_FFTW_NOT_SUPPORTED(do_inverse_c2r_many(size_t, size_t, size_t, size_t, std::complex<float>*, float*))
ATLAS_FFTW_NOT_SUPPORTED(do_plan_forward_r2c_many(size_t, size_t, size_t, size_t, float*, std::complex<float>*))
ATLAS_FFTW_NOT_SUPPORTED(do_forward_r2c_many(size_t, size_t, size_t, size_t, float*, std::complex<float>*))

#endif

}  // namespace atlas::linalg
