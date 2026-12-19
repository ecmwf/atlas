/*
 * (C) Copyright 2025- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */
#pragma once

#include <cstdint>
#include <complex>
#include <string>
#include <map>
#include <memory>

#include "atlas/array/mdspan.h"

namespace atlas::linalg {

/// A backend of FFTs, created by name (see fft/Backend.h)
class FFT {
public:
    virtual ~FFT() {}

    /// The name of the backend
    virtual const std::string& type() const = 0;

    /// What the backend knows of its plans that is worth keeping, for another process to import instead of planning
    /// again (as text, e.g. FFTW's wisdom of measured plans): empty, and not imported (false), for backends whose
    /// plans cost nothing to speak of
    virtual std::string wisdom() const { return {}; }
    virtual bool import_wisdom(const std::string&) { return false; }

    void plan_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const {
        do_plan_inverse_c2r_many(howmany, size_in, size_out, dist_in, dist_out, in, out);
    }
    void plan_inverse_c2r_many(
        array::mdspan<std::complex<double>,array::dims<2>,array::layout_stride> in,
        array::mdspan<double,array::dims<2>,array::layout_stride> out) {
            auto howmany = in.extent(0);
            auto size_in = in.extent(1);
            auto size_out = out.extent(1);
            auto dist_in = in.stride(0);
            auto dist_out = out.stride(0);
        do_plan_inverse_c2r_many(howmany, size_in, size_out, dist_in, dist_out, in.data_handle(), out.data_handle());
    }
    void plan_inverse_c2r_many(size_t howmany, size_t size_out, std::complex<double>* in, double* out) const {
        auto size_in = (size_out / 2 ) + 1;
        auto dist_in = size_in;
        auto dist_out = size_out;
        do_plan_inverse_c2r_many(howmany, size_in, size_out, dist_in, dist_out, in, out);
    }

    void inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const {
        do_inverse_c2r_many(howmany, size_in, size_out, dist_in, dist_out, in, out);
    }
    void inverse_c2r_many(
        array::mdspan<std::complex<double>,array::dims<2>,array::layout_stride> in,
        array::mdspan<double,array::dims<2>,array::layout_stride> out) {
            auto howmany = in.extent(0);
            auto size_in = in.extent(1);
            auto size_out = out.extent(1);
            auto dist_in = in.stride(0);
            auto dist_out = out.stride(0);
        do_inverse_c2r_many(howmany, size_in, size_out, dist_in, dist_out, in.data_handle(), out.data_handle());
    }
    void inverse_c2r_many(size_t howmany, size_t size_out, std::complex<double>* in, double* out) const {
        auto size_in = (size_out / 2 ) + 1;
        auto dist_in = size_in;
        auto dist_out = size_out;
        inverse_c2r_many(howmany, size_in, size_out, dist_in, dist_out, in, out);
    }

    void plan_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) {
        do_plan_inverse_c2r(size_out, in, out);
    }

    void inverse_c2r(size_t size_out, std::complex<double>* in, double* out) {
        do_inverse_c2r(size_out, in, out);
    }

    // Forward real-to-complex transforms (unnormalised: out_k = sum_j in_j exp(-2 pi i j k / n)), of size_in real
    // values to size_in / 2 + 1 complex values; the input is preserved
    void plan_forward_r2c_many(size_t howmany, size_t size_in, double* in, std::complex<double>* out) const {
        do_plan_forward_r2c_many(howmany, size_in, size_in / 2 + 1, size_in, size_in / 2 + 1, in, out);
    }
    void forward_r2c_many(size_t howmany, size_t size_in, double* in, std::complex<double>* out) const {
        do_forward_r2c_many(howmany, size_in, size_in / 2 + 1, size_in, size_in / 2 + 1, in, out);
    }
    void plan_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const {
        do_plan_forward_r2c(size_in, in, out);
    }
    void forward_r2c(size_t size_in, double* in, std::complex<double>* out) const {
        do_forward_r2c(size_in, in, out);
    }

    // As above, in single precision (fp32): of the backends that have it in this build (see fft::has_fp32), an error
    // with the others
    void plan_inverse_c2r_many(size_t howmany, size_t size_out, std::complex<float>* in, float* out) const {
        do_plan_inverse_c2r_many(howmany, size_out, size_out / 2 + 1, size_out, in, out);
    }
    void inverse_c2r_many(size_t howmany, size_t size_out, std::complex<float>* in, float* out) const {
        do_inverse_c2r_many(howmany, size_out, size_out / 2 + 1, size_out, in, out);
    }
    void inverse_c2r_many(size_t howmany, size_t /*size_in*/, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in, float* out) const {
        do_inverse_c2r_many(howmany, size_out, dist_in, dist_out, in, out);
    }
    void plan_inverse_c2r(size_t size_out, std::complex<float>* in, float* out) const {
        plan_inverse_c2r_many(1, size_out, in, out);
    }
    void inverse_c2r(size_t size_out, std::complex<float>* in, float* out) const {
        inverse_c2r_many(1, size_out, in, out);
    }
    void plan_forward_r2c_many(size_t howmany, size_t size_in, float* in, std::complex<float>* out) const {
        do_plan_forward_r2c_many(howmany, size_in, size_in, size_in / 2 + 1, in, out);
    }
    void forward_r2c_many(size_t howmany, size_t size_in, float* in, std::complex<float>* out) const {
        do_forward_r2c_many(howmany, size_in, size_in, size_in / 2 + 1, in, out);
    }
    void plan_forward_r2c(size_t size_in, float* in, std::complex<float>* out) const {
        plan_forward_r2c_many(1, size_in, in, out);
    }
    void forward_r2c(size_t size_in, float* in, std::complex<float>* out) const {
        forward_r2c_many(1, size_in, in, out);
    }

private:

    virtual void do_plan_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const = 0;
    virtual void do_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const = 0;
    virtual void do_plan_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const = 0;
    virtual void do_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const = 0;
    virtual void do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, double* in, std::complex<double>* out) const = 0;
    virtual void do_forward_r2c_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, double* in, std::complex<double>* out) const = 0;
    virtual void do_plan_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const = 0;
    virtual void do_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const = 0;

protected:
    // Single precision (one series: howmany 1); not implemented by default
    virtual void do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in, float* out) const;
    virtual void do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in, float* out) const;
    virtual void do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in, std::complex<float>* out) const;
    virtual void do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in, std::complex<float>* out) const;
};

namespace fftw {
enum class Planning;
struct BackendPlans;
}  // namespace fftw

/// "fftw-estimate": FFTW (or the FFTW interface of a vendor library, as the build found) with estimated plans
/// (FFTW_ESTIMATE), made in no time to speak of.
///
/// The process keeps the plans made, for whichever FFTW comes to need them (see fft/FFTWPlans.h): a client setting up
/// a transform for each field plans for the first only. Transforms are out of place, and c2r overwrites its input.
///
/// Only in builds with FFTW (ATLAS_HAVE_FFTW), where fft::create makes it; in single precision (fp32), with libfftw3f
/// as well.
class FFTW : public FFT {
public:
    static const std::string& static_type() {
        static std::string _static_type{"fftw-estimate"};
        return _static_type;
    }
    const std::string& type() const override { return static_type(); }
    FFTW();
    ~FFTW() override;

    /// How many plans the process has made, and how
    struct Planned {
        size_t estimated;
        size_t from_wisdom;
        size_t measured;
    };
    static Planned planned();

    /// The process as it started: no plans kept, no wisdom (to test planning; plans in use remain valid)
    static void forget();

protected:
    explicit FFTW(fftw::Planning);

private:
    void do_plan_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const override;
    void do_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const override;
    void do_plan_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const override;
    void do_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const override;
    void do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, double* in, std::complex<double>* out) const override;
    void do_forward_r2c_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, double* in, std::complex<double>* out) const override;
    void do_plan_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const override;
    void do_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const override;

    void do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in, float* out) const override;
    void do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in, float* out) const override;
    void do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in, std::complex<float>* out) const override;
    void do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in, std::complex<float>* out) const override;

    const std::unique_ptr<fftw::BackendPlans> plans_;
};

class pocketfft : public FFT {
public:
    static const std::string& static_type() {
        static std::string _static_type{"pocketfft"};
        return _static_type;
    }
    const std::string& type() const override { return static_type(); }
    virtual ~pocketfft() {}

private:
    void do_plan_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const override;
    void do_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const override;
    void do_plan_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const override;
    void do_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const override;
    void do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, double* in, std::complex<double>* out) const override;
    void do_forward_r2c_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, double* in, std::complex<double>* out) const override;
    void do_plan_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const override;
    void do_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const override;

    void do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in, float* out) const override;
    void do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in, float* out) const override;
    void do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in, std::complex<float>* out) const override;
    void do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in, std::complex<float>* out) const override;
};

} // namespace atlas::linalg
