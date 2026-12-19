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

#include <complex>
#include <cstddef>
#include <memory>
#include <string>

#include "atlas/linalg/fft/FFT.h"

namespace atlas::linalg {

/// "mkl": the FFTs of Intel MKL, by its own interface (DFTI) rather than its FFTW interface: MKL and FFTW itself can
/// then be in one build, each a backend to choose from at run time.
///
/// The transforms are those of linalg::FFTW (unnormalised, out of place), except that the input of c2r is preserved.
/// Descriptors (MKL's plans) are made on first use and kept, per transform, by the process: every MKL shares them, as
/// linalg::FFTW shares its plans. Making them costs little next to measuring plans, so there is no wisdom of them.
///
/// Only in builds with MKL's FFTs (ATLAS_HAVE_MKL_FFT), where fft::create makes it: elsewhere this is not constructed.
class MKL : public FFT {
public:
    static const std::string& static_type() {
        static std::string _static_type{"mkl"};
        return _static_type;
    }
    const std::string& type() const override { return static_type(); }

    /// The descriptors made by the process so far (0 without MKL's FFTs)
    static size_t descriptors_made();

private:
    void do_plan_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out,
                                  std::complex<double>* in, double* out) const override;
    void do_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out,
                             std::complex<double>* in, double* out) const override;
    void do_plan_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const override;
    void do_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const override;
    void do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out,
                                  double* in, std::complex<double>* out) const override;
    void do_forward_r2c_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out,
                             double* in, std::complex<double>* out) const override;
    void do_plan_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const override;
    void do_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const override;

    void do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                                  std::complex<float>* in, float* out) const override;
    void do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in,
                             float* out) const override;
    void do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                                  std::complex<float>* out) const override;
    void do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                             std::complex<float>* out) const override;
};

}  // namespace atlas::linalg
