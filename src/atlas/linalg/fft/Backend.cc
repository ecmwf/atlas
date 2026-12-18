/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "Backend.h"

#include <mutex>
#include <sstream>

#include "atlas/library/Library.h"
#include "atlas/library/defines.h"
#include "atlas/linalg/fft/FFTWMeasure.h"
#include "atlas/linalg/fft/FFTWPlans.h"
#include "atlas/linalg/fft/MKL.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"

namespace atlas::linalg::fft {

namespace {

using Create = std::unique_ptr<FFT> (*)();

template <typename T>
std::unique_ptr<FFT> create_backend() {
    return std::make_unique<T>();
}

// How each backend is created, in the builds that have it
#if ATLAS_HAVE_FFTW
constexpr Create fftw_estimate = create_backend<FFTW>;
#else
constexpr Create fftw_estimate = nullptr;
#endif

#if ATLAS_HAVE_FFTW_THREADS
constexpr Create fftw_measure = create_backend<FFTWMeasure>;
#else
constexpr Create fftw_measure = nullptr;
#endif

#if ATLAS_HAVE_MKL_FFT
constexpr Create mkl = create_backend<MKL>;
#else
constexpr Create mkl = nullptr;
#endif

#if ATLAS_HAVE_POCKETFFT
constexpr Create pocket_fft = create_backend<pocketfft>;
#else
constexpr Create pocket_fft = nullptr;
#endif

struct Backend {
    std::string name;
    std::string alias;  // another name it goes by, if any
    bool wisdom;
    bool fp32;  // in single precision too
    Create create;  // none if not of this build
};

const std::vector<Backend>& backends() {
    static const std::vector<Backend> all{
        {FFTW::static_type(), "FFTW", false, ATLAS_HAVE_FFTW_SINGLE, fftw_estimate},
        {FFTWMeasure::static_type(), "", true, ATLAS_HAVE_FFTW_SINGLE_THREADS, fftw_measure},
        {MKL::static_type(), "mkl-fftw", false, true, mkl},
        {pocketfft::static_type(), "", false, true, pocket_fft},
    };
    return all;
}

// The backend of a name or alias, of this build or not; none if the name is not a backend's
const Backend* find(const std::string& name) {
    for (const Backend& backend : backends()) {
        if (name == backend.name || (name == backend.alias && not name.empty())) {
            return &backend;
        }
    }
    return nullptr;
}

std::string names(const std::vector<std::string>& list) {
    std::ostringstream out;
    const char* sep = "";
    for (const std::string& name : list) {
        out << sep << name;
        sep = ", ";
    }
    return out.str();
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

const std::vector<std::string>& available() {
    static const std::vector<std::string> list = [] {
        std::vector<std::string> l;
        for (const Backend& backend : backends()) {
            if (backend.create != nullptr) {
                l.push_back(backend.name);
            }
        }
        return l;
    }();
    return list;
}

bool available(const std::string& name) {
    const Backend* backend = find(name);
    return backend != nullptr && backend->create != nullptr;
}

bool has_wisdom(const std::string& name) {
    const Backend* backend = find(name);
    return backend != nullptr && backend->wisdom;
}

std::string wisdom_library(const std::string& name) {
    return has_wisdom(name) ? fftw::version() : std::string();
}

bool has_fp32(const std::string& name) {
    const Backend* backend = find(name);
    return backend != nullptr && backend->create != nullptr && backend->fp32;
}

// (CMake has checked that it is a backend of the build, if the build has any)
const std::string& build_default() {
    static const std::string name = ATLAS_FFT_BACKEND_DEFAULT;
    if (not available(name)) {
        ATLAS_THROW_EXCEPTION("atlas was built without FFT backends");
    }
    return name;
}

std::string resolve(const std::string& request) {
    // (the library's backend is a default, not a request by name)
    const bool by_name     = not request.empty() && request != "auto";
    const std::string name = by_name ? request : atlas::Library::instance().linalgFFTBackend();
    if (name.empty() || name == "auto") {
        return build_default();
    }

    const Backend* backend = find(name);
    if (backend == nullptr) {
        std::vector<std::string> known;
        for (const Backend& b : backends()) {
            known.push_back(b.name);
        }
        ATLAS_THROW_EXCEPTION("FFT backend \"" << name << "\" is not one of " << names(known) << " (available: "
                                               << names(available()) << ")");
    }
    if (backend->create != nullptr) {
        return backend->name;
    }

    // not of this build: measured plans may be estimated instead, and defaults replaced; other requests are errors
    const bool estimate = backend->name == FFTWMeasure::static_type() && available(FFTW::static_type());
    if (by_name && not estimate) {
        ATLAS_THROW_EXCEPTION("FFT backend \"" << name << "\" is not available in this build of atlas (available: "
                                               << names(available()) << ")");
    }

    const std::string& instead = estimate ? FFTW::static_type() : build_default();
    static std::once_flag warned;
    std::call_once(warned, [&] {
        Log::warning() << "FFT backend \"" << name << "\" is not available in this build of atlas (available: "
                       << names(available()) << "): \"" << instead << "\" is used instead"
                       << (estimate ? " (measured plans require FFTW itself, not MKL's FFTW interface, and its threads "
                                      "library)"
                                    : "")
                       << std::endl;
    });
    return instead;
}

std::unique_ptr<FFT> create(const std::string& request) {
    return find(resolve(request))->create();
}

}  // namespace atlas::linalg::fft

// --------------------------------------------------------------------------------------------------------------------

namespace atlas::linalg {

namespace {

[[noreturn]] void no_fp32(const FFT& fft) {
    ATLAS_THROW_EXCEPTION("FFT backend \"" << fft.type() << "\" has no single precision (fp32) in this build of atlas");
}

}  // namespace

void FFT::do_plan_inverse_c2r_many(size_t, size_t, size_t, size_t, std::complex<float>*, float*) const {
    no_fp32(*this);
}

void FFT::do_inverse_c2r_many(size_t, size_t, size_t, size_t, std::complex<float>*, float*) const {
    no_fp32(*this);
}

void FFT::do_plan_forward_r2c_many(size_t, size_t, size_t, size_t, float*, std::complex<float>*) const {
    no_fp32(*this);
}

void FFT::do_forward_r2c_many(size_t, size_t, size_t, size_t, float*, std::complex<float>*) const {
    no_fp32(*this);
}

}  // namespace atlas::linalg
