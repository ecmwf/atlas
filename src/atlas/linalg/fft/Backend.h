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

#include <memory>
#include <string>
#include <vector>

#include "atlas/linalg/fft/FFT.h"

namespace atlas::linalg::fft {

/// The FFT backends (linalg::FFT), by name:
/// - "fftw-estimate" (or "FFTW"): FFTW, or the FFTW interface of a vendor library (as the build found), with
///   estimated plans (linalg::FFTW)
/// - "fftw-measure": FFTW itself with measured plans, and wisdom of them (linalg::FFTWMeasure); requires FFTW's
///   threads library
/// - "mkl" (or "mkl-fftw"): Intel MKL, by its own interface (linalg::MKL)
/// - "pocketfft" (linalg::pocketfft)
/// Which of them a build has depends on its features (FFTW, FFTW_THREADS, MKL_FFT, POCKETFFT).
///
/// A backend is requested by name, or as "auto" (or ""): the backend of atlas::Library::linalgFFTBackend() (the
/// resource "atlas-linalg-fft-backend", or ATLAS_LINALG_FFT_BACKEND in the environment) if set, else the build's
/// default (CMake's ATLAS_FFT_BACKEND_DEFAULT).
///
/// A backend that the build does not have is an error if requested by name, except "fftw-measure", which is then
/// "fftw-estimate" (if the build has it). Set as the library's backend, it is replaced by the build's default. Either
/// replacement is warned about, once. Names that are not a backend's are always errors.

/// The backends of this build
const std::vector<std::string>& available();

/// If a backend (by name or alias) is of this build
bool available(const std::string& name);

/// If a backend (by name or alias) has wisdom of its plans (see linalg::FFT::wisdom)
bool has_wisdom(const std::string& name);

/// The library a backend's wisdom is of (as "fftw-3.3.10-sse2-avx"): wisdom is found again only by the library that
/// measured the plans. Empty for backends without wisdom
std::string wisdom_library(const std::string& name);

/// If a backend (by name or alias) has transforms in single precision (fp32) in this build
bool has_fp32(const std::string& name);

/// The default backend of this build
const std::string& build_default();

/// The name of the backend, of this build, that a request is for
std::string resolve(const std::string& request = "auto");

/// The backend that a request is for
std::unique_ptr<FFT> create(const std::string& request = "auto");

}  // namespace atlas::linalg::fft
