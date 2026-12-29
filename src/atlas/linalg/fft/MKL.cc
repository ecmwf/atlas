/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "MKL.h"

#include "atlas/linalg/fft/VendorTraps.h"
#include "atlas/library/defines.h"

// Without MKL's FFTs: not a backend of the build (see fft/Backend.cc), so not constructed

#if ATLAS_HAVE_MKL_FFT

#include <map>
#include <memory>
#include <mutex>
#include <tuple>

#include "mkl_dfti.h"

#include "eckit/utils/SafeCasts.h"

#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Trace.h"

namespace atlas::linalg {

namespace {

void check(const MKL_LONG status, const char* what) {
    if (status != DFTI_NO_ERROR) {
        ATLAS_THROW_EXCEPTION("FFT backend \"mkl\": " << what << " failed: " << DftiErrorMessage(status));
    }
}

struct Transform {
    bool fp32;     // single precision (or double)
    bool inverse;  // c2r (or r2c)
    MKL_LONG n;    // real values of each transform
    MKL_LONG howmany;
    MKL_LONG dist_in;  // between transforms, in values of the input (complex if inverse, real otherwise)
    MKL_LONG dist_out;
};

using Key = std::tuple<bool, bool, MKL_LONG, MKL_LONG, MKL_LONG, MKL_LONG>;

// A committed descriptor of real transforms in one direction, between n real values and n / 2 + 1 complex values
// (conjugate-even storage, as FFTW's r2c/c2r), out of place. It is of one direction because the distances between
// transforms are those of the input and output of the computation, which swap with the direction
struct Descriptor {
    explicit Descriptor(const Transform& t) {
        ATLAS_TRACE("MKL: descriptor");
        // (the functions behind the macro DftiCreateDescriptor, for each precision and one dimension)
        check(t.fp32 ? DftiCreateDescriptor_s_1d(&handle, DFTI_REAL, t.n)
                     : DftiCreateDescriptor_d_1d(&handle, DFTI_REAL, t.n),
              "DftiCreateDescriptor");
        check(DftiSetValue(handle, DFTI_PLACEMENT, DFTI_NOT_INPLACE), "DFTI_PLACEMENT");
        check(DftiSetValue(handle, DFTI_CONJUGATE_EVEN_STORAGE, DFTI_COMPLEX_COMPLEX), "DFTI_CONJUGATE_EVEN_STORAGE");
        check(DftiSetValue(handle, DFTI_PACKED_FORMAT, DFTI_CCE_FORMAT), "DFTI_PACKED_FORMAT");

        // unnormalised in both directions (MKL's default, stated: as FFTW's)
        check(DftiSetValue(handle, DFTI_FORWARD_SCALE, 1.), "DFTI_FORWARD_SCALE");
        check(DftiSetValue(handle, DFTI_BACKWARD_SCALE, 1.), "DFTI_BACKWARD_SCALE");

        if (t.howmany > 1) {
            check(DftiSetValue(handle, DFTI_NUMBER_OF_TRANSFORMS, t.howmany), "DFTI_NUMBER_OF_TRANSFORMS");
            check(DftiSetValue(handle, DFTI_INPUT_DISTANCE, t.dist_in), "DFTI_INPUT_DISTANCE");
            check(DftiSetValue(handle, DFTI_OUTPUT_DISTANCE, t.dist_out), "DFTI_OUTPUT_DISTANCE");
        }
        check(DftiCommitDescriptor(handle), "DftiCommitDescriptor");
    }

    ~Descriptor() { DftiFreeDescriptor(&handle); }

    Descriptor(const Descriptor&)            = delete;
    Descriptor& operator=(const Descriptor&) = delete;

    DFTI_DESCRIPTOR_HANDLE handle{nullptr};
};

Transform inverse(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, bool fp32 = false) {
    return {fp32, true, eckit::into_signed<MKL_LONG>(size_out), eckit::into_signed<MKL_LONG>(howmany),
            eckit::into_signed<MKL_LONG>(dist_in), eckit::into_signed<MKL_LONG>(dist_out)};
}

Transform forward(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, bool fp32 = false) {
    return {fp32, false, eckit::into_signed<MKL_LONG>(size_in), eckit::into_signed<MKL_LONG>(howmany),
            eckit::into_signed<MKL_LONG>(dist_in), eckit::into_signed<MKL_LONG>(dist_out)};
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

namespace {

// The descriptors of the process, made on first use and shared by every MKL: a program that makes many of them (as
// one for each spectral transform) makes each descriptor once. A committed descriptor computes on several threads at
// once. Never destroyed: descriptors can be freed with static objects, at exit
struct Descriptors {
    std::map<Key, std::unique_ptr<Descriptor>> descriptors;
    std::mutex mutex;  // protects descriptors
};

Descriptors& descriptors() {
    static auto* instance = new Descriptors;
    return *instance;
}

DFTI_DESCRIPTOR_HANDLE descriptor(const Transform& t) {
    const Key key(t.fp32, t.inverse, t.n, t.howmany, t.dist_in, t.dist_out);

    auto& all = descriptors();
    std::lock_guard lock(all.mutex);

    auto it = all.descriptors.find(key);
    if (it == all.descriptors.end()) {
        it = all.descriptors.emplace(key, std::make_unique<Descriptor>(t)).first;
    }
    return it->second->handle;
}

}  // namespace

size_t MKL::descriptors_made() {
    auto& all = descriptors();
    std::lock_guard lock(all.mutex);
    return all.descriptors.size();
}

// --------------------------------------------------------------------------------------------------------------------

void MKL::do_plan_inverse_c2r(size_t size_out, std::complex<double>* /*in*/, double* /*out*/) const {
    descriptor(inverse(1, size_out, size_out / 2 + 1, size_out));
}

void MKL::do_plan_inverse_c2r_many(size_t howmany, size_t /*size_in*/, size_t size_out, size_t dist_in,
                                   size_t dist_out, std::complex<double>* /*in*/, double* /*out*/) const {
    descriptor(inverse(howmany, size_out, dist_in, dist_out));
}

void MKL::do_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const {
    ATLAS_TRACE("MKL::inverse_c2r");
    const fft::VendorTraps untrapped;
    check(DftiComputeBackward(descriptor(inverse(1, size_out, size_out / 2 + 1, size_out)), in, out),
          "DftiComputeBackward");
}

void MKL::do_inverse_c2r_many(size_t howmany, size_t /*size_in*/, size_t size_out, size_t dist_in, size_t dist_out,
                              std::complex<double>* in, double* out) const {
    ATLAS_TRACE("MKL::inverse_c2r");
    const fft::VendorTraps untrapped;
    check(DftiComputeBackward(descriptor(inverse(howmany, size_out, dist_in, dist_out)), in, out),
          "DftiComputeBackward");
}

void MKL::do_plan_forward_r2c(size_t size_in, double* /*in*/, std::complex<double>* /*out*/) const {
    descriptor(forward(1, size_in, size_in, size_in / 2 + 1));
}

void MKL::do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t /*size_out*/, size_t dist_in,
                                   size_t dist_out, double* /*in*/, std::complex<double>* /*out*/) const {
    descriptor(forward(howmany, size_in, dist_in, dist_out));
}

void MKL::do_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const {
    ATLAS_TRACE("MKL::forward_r2c");
    const fft::VendorTraps untrapped;
    check(DftiComputeForward(descriptor(forward(1, size_in, size_in, size_in / 2 + 1)), in, out),
          "DftiComputeForward");
}

void MKL::do_forward_r2c_many(size_t howmany, size_t size_in, size_t /*size_out*/, size_t dist_in, size_t dist_out,
                              double* in, std::complex<double>* out) const {
    ATLAS_TRACE("MKL::forward_r2c");
    const fft::VendorTraps untrapped;
    check(DftiComputeForward(descriptor(forward(howmany, size_in, dist_in, dist_out)), in, out),
          "DftiComputeForward");
}

void MKL::do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                                   std::complex<float>* /*in*/, float* /*out*/) const {
    descriptor(inverse(howmany, size_out, dist_in, dist_out, true));
}

void MKL::do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                              std::complex<float>* in, float* out) const {
    ATLAS_TRACE("MKL::inverse_c2r");
    const fft::VendorTraps untrapped;
    check(DftiComputeBackward(descriptor(inverse(howmany, size_out, dist_in, dist_out, true)), in, out),
          "DftiComputeBackward");
}

void MKL::do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* /*in*/,
                                   std::complex<float>* /*out*/) const {
    descriptor(forward(howmany, size_in, dist_in, dist_out, true));
}

void MKL::do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                              std::complex<float>* out) const {
    ATLAS_TRACE("MKL::forward_r2c");
    const fft::VendorTraps untrapped;
    check(DftiComputeForward(descriptor(forward(howmany, size_in, dist_in, dist_out, true)), in, out),
          "DftiComputeForward");
}

}  // namespace atlas::linalg

#else

namespace atlas::linalg {

size_t MKL::descriptors_made() {
    return 0;
}

}  // namespace atlas::linalg

#endif
