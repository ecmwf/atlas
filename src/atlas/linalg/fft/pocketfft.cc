/*
 * (C) Copyright 2025- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "FFT.h"

#include <cstdlib>

#include "atlas/library/defines.h"


#if ATLAS_HAVE_POCKETFFT

#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/Trace.h"

ATLAS_SUPPRESS_WARNINGS_PUSH
ATLAS_SUPPRESS_WARNINGS_BOTH_INLINE_NOINLINE
#define POCKETFFT_CACHE_SIZE 4000
// POCKETFFT_CACHE_SIZE should keep O8000 grid fft's in cache
#define POCKETFFT_NAMESPACE atlas::detail::pocketfft
#include "pocketfft_hdronly.h"
ATLAS_SUPPRESS_WARNINGS_PUSH

namespace atlas::linalg {
    namespace pf = POCKETFFT_NAMESPACE;

    void pocketfft::do_plan_inverse_c2r(size_t /*size_out*/, std::complex<double>* /*in*/, double* /*out*/) const {}
    void pocketfft::do_plan_inverse_c2r_many(size_t /*howmany*/, size_t /*size_in*/, size_t /*size_out*/, size_t /*dist_in*/, size_t /*dist_out*/, std::complex<double>* /*in*/, double* /*out*/) const {}
    void pocketfft::do_inverse_c2r(const size_t size_out, std::complex<double>* in, double* out) const {
        ATLAS_TRACE("pocketfft::inverse_c2r");
        static const pf::stride_t stride_in{sizeof(std::complex<double>)}; // in bytes
        static const pf::stride_t stride_out{sizeof(double)}; // in bytes
        constexpr size_t axis = 0;
        constexpr double fct = 1.0;
        constexpr size_t nthreads = 1;
        constexpr bool direction = pf::BACKWARD;
        pf::shape_t shape_out{size_out};
        pf::c2r(shape_out, stride_in, stride_out, axis, direction, in, out, fct, nthreads);
    }
    void pocketfft::do_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const {
        ATLAS_TRACE("pocketfft::inverse_c2r");
        static const pf::stride_t stride_in{sizeof(std::complex<double>)}; // in bytes
        static const pf::stride_t stride_out{sizeof(double)}; // in bytes
        const size_t idist = dist_in;
        const size_t odist = dist_out;
        constexpr size_t axis = 0;
        constexpr double fct = 1.0;
        constexpr size_t nthreads = 1;
        constexpr bool direction = pf::BACKWARD;
        const pf::shape_t shape_out{size_out};

        atlas_omp_parallel_for(size_t j=0; j<howmany; ++j) {
            pf::c2r(shape_out, stride_in, stride_out, axis, direction, in+j*idist, out+j*odist, fct, nthreads);
        }
    }

    void pocketfft::do_plan_forward_r2c(size_t /*size_in*/, double* /*in*/, std::complex<double>* /*out*/) const {}
    void pocketfft::do_plan_forward_r2c_many(size_t /*howmany*/, size_t /*size_in*/, size_t /*size_out*/, size_t /*dist_in*/, size_t /*dist_out*/, double* /*in*/, std::complex<double>* /*out*/) const {}
    void pocketfft::do_forward_r2c(const size_t size_in, double* in, std::complex<double>* out) const {
        ATLAS_TRACE("pocketfft::forward_r2c");
        static const pf::stride_t stride_in{sizeof(double)}; // in bytes
        static const pf::stride_t stride_out{sizeof(std::complex<double>)}; // in bytes
        constexpr size_t axis = 0;
        constexpr double fct = 1.0;
        constexpr size_t nthreads = 1;
        pf::shape_t shape_in{size_in};
        pf::r2c(shape_in, stride_in, stride_out, axis, pf::FORWARD, in, out, fct, nthreads);
    }
    void pocketfft::do_forward_r2c_many(size_t howmany, size_t size_in, size_t /*size_out*/, size_t dist_in, size_t dist_out, double* in, std::complex<double>* out) const {
        ATLAS_TRACE("pocketfft::forward_r2c");
        static const pf::stride_t stride_in{sizeof(double)}; // in bytes
        static const pf::stride_t stride_out{sizeof(std::complex<double>)}; // in bytes
        constexpr size_t axis = 0;
        constexpr double fct = 1.0;
        constexpr size_t nthreads = 1;
        const pf::shape_t shape_in{size_in};

        atlas_omp_parallel_for(size_t j=0; j<howmany; ++j) {
            pf::r2c(shape_in, stride_in, stride_out, axis, pf::FORWARD, in+j*dist_in, out+j*dist_out, fct, nthreads);
        }
    }

    void pocketfft::do_plan_inverse_c2r_many(size_t, size_t, size_t, size_t, std::complex<float>*, float*) const {}
    void pocketfft::do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out, std::complex<float>* in, float* out) const {
        ATLAS_TRACE("pocketfft::inverse_c2r");
        const pf::shape_t shape_out{size_out};
        const pf::stride_t stride_in{sizeof(std::complex<float>)}; // in bytes
        const pf::stride_t stride_out{sizeof(float)}; // in bytes
        atlas_omp_parallel_for(size_t j=0; j<howmany; ++j) {
            pf::c2r(shape_out, stride_in, stride_out, 0, pf::BACKWARD, in+j*dist_in, out+j*dist_out, 1.f, 1);
        }
    }
    void pocketfft::do_plan_forward_r2c_many(size_t, size_t, size_t, size_t, float*, std::complex<float>*) const {}
    void pocketfft::do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in, std::complex<float>* out) const {
        ATLAS_TRACE("pocketfft::forward_r2c");
        const pf::shape_t shape_in{size_in};
        const pf::stride_t stride_in{sizeof(float)}; // in bytes
        const pf::stride_t stride_out{sizeof(std::complex<float>)}; // in bytes
        atlas_omp_parallel_for(size_t j=0; j<howmany; ++j) {
            pf::r2c(shape_in, stride_in, stride_out, 0, pf::FORWARD, in+j*dist_in, out+j*dist_out, 1.f, 1);
        }
    }

}  // namespace atlas::linalg

#else

#include "atlas/runtime/Exception.h"
#define THROW_ATLAS_POCKETFFT_NOT_SUPPORTED() throw_Exception("Atlas was not compiled with pocketfft support", Here())

namespace atlas::linalg {

    void pocketfft::do_plan_inverse_c2r(size_t /*size_out*/, std::complex<double>* /*in*/, double* /*out*/) const {}
    void pocketfft::do_plan_inverse_c2r_many(size_t /*howmany*/, size_t /*size_in*/, size_t /*size_out*/, size_t /*dist_in*/, size_t /*dist_out*/, std::complex<double>* /*in*/, double* /*out*/) const {}
    void pocketfft::do_inverse_c2r(const size_t /*size_out*/, std::complex<double>* /*in*/, double* /*out*/) const {
        THROW_ATLAS_POCKETFFT_NOT_SUPPORTED();
    }
    void pocketfft::do_inverse_c2r_many(size_t howmany, size_t size_in, size_t size_out, size_t dist_in, size_t dist_out, std::complex<double>* in, double* out) const {
        THROW_ATLAS_POCKETFFT_NOT_SUPPORTED();
    }
    void pocketfft::do_plan_forward_r2c(size_t /*size_in*/, double* /*in*/, std::complex<double>* /*out*/) const {}
    void pocketfft::do_plan_forward_r2c_many(size_t /*howmany*/, size_t /*size_in*/, size_t /*size_out*/, size_t /*dist_in*/, size_t /*dist_out*/, double* /*in*/, std::complex<double>* /*out*/) const {}
    void pocketfft::do_forward_r2c(const size_t /*size_in*/, double* /*in*/, std::complex<double>* /*out*/) const {
        THROW_ATLAS_POCKETFFT_NOT_SUPPORTED();
    }
    void pocketfft::do_forward_r2c_many(size_t, size_t, size_t, size_t, size_t, double*, std::complex<double>*) const {
        THROW_ATLAS_POCKETFFT_NOT_SUPPORTED();
    }
    void pocketfft::do_plan_inverse_c2r_many(size_t, size_t, size_t, size_t, std::complex<float>*, float*) const {}
    void pocketfft::do_inverse_c2r_many(size_t, size_t, size_t, size_t, std::complex<float>*, float*) const {
        THROW_ATLAS_POCKETFFT_NOT_SUPPORTED();
    }
    void pocketfft::do_plan_forward_r2c_many(size_t, size_t, size_t, size_t, float*, std::complex<float>*) const {}
    void pocketfft::do_forward_r2c_many(size_t, size_t, size_t, size_t, float*, std::complex<float>*) const {
        THROW_ATLAS_POCKETFFT_NOT_SUPPORTED();
    }

}  // namespace atlas::linalg

#endif
