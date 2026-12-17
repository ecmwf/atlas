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

/// "fftw-measure": FFTW with measured plans (FFTW_MEASURE), where "fftw-estimate" (linalg::FFTW) estimates them:
/// faster transforms, of plans that take long to measure unless FFTW has wisdom of them. The wisdom of the plans made
/// is exported for another process to import (wisdom, import_wisdom).
///
/// Plans are made from wisdom if there is, measured otherwise (with a warning, once per process), on arrays of their
/// own aligned as those given: measuring overwrites its arrays, and a transform may need a plan not made before
/// (arrays aligned differently). The transforms are those of linalg::FFTW (out of place; c2r overwrites its input).
///
/// The process keeps the plans made, for whichever FFTWMeasure comes to need them, and imports a given wisdom once:
/// a client setting up a transform for each field (as MIR) plans, and imports the wisdom of its cache, for the first.
///
/// FFTW's planner and wisdom are global and not thread-safe. They are used here under the lock of atlas' FFTW plans,
/// after fftw_make_planner_thread_safe (of FFTW's threads library, required), which serialises the planner for those
/// planning elsewhere under other locks.
///
/// Only in builds with FFTW itself and its threads library (ATLAS_HAVE_FFTW_THREADS; not with the FFTW interface of
/// a vendor library, which has no wisdom), where fft::create makes it: elsewhere this is not constructed, forget()
/// does nothing and nothing is planned(). In single precision (fp32), with libfftw3f and its threads library as well.
class FFTWMeasure : public FFT {
public:
    static const std::string& static_type() {
        static std::string _static_type{"fftw-measure"};
        return _static_type;
    }
    const std::string& type() const override { return static_type(); }

    FFTWMeasure();
    ~FFTWMeasure() override;

    /// FFTW's wisdom (of all plans made by the process): as text (empty if there is none), and added to from text
    /// (false if it is not wisdom; a wisdom already imported is not parsed again)
    std::string wisdom() const override;
    bool import_wisdom(const std::string&) override;

    /// The process as it started: no wisdom, no plans kept (to test planning; plans in use remain valid)
    static void forget();

    /// How many plans the process has made from wisdom, and by measuring
    struct Planned {
        size_t from_wisdom;
        size_t measured;
    };
    static Planned planned();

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

    struct Plans;
    const std::unique_ptr<Plans> plans_;
};

}  // namespace atlas::linalg
