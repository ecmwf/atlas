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

// Internal to the FFTW backends (fft/FFTW*.cc)

#include <mutex>

namespace atlas::linalg {

/// FFTW's planner and wisdom are global and not thread-safe: every plan of atlas is created and destroyed, and
/// wisdom imported and exported, under this lock (builds with FFTW only)
std::mutex& fftw_planner_mutex();

}  // namespace atlas::linalg
