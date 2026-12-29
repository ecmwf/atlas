// (C) Copyright 2026- ECMWF.
//
// This software is licensed under the terms of the Apache Licence Version 2.0
// which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
// In applying this licence, ECMWF does not waive the privileges and immunities
// granted to it by virtue of its status as an intergovernmental organisation nor
// does it submit to any jurisdiction.

#pragma once

#include <iostream>

#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

// Keep intentional test aborts from leaving core dumps.
inline void disable_test_core_dumps() {
#if defined(__unix__) || defined(__APPLE__)
    const rlimit core_limit{0, 0};
    if (setrlimit(RLIMIT_CORE, &core_limit) != 0) {
        std::cerr << "warning: cannot disable core dumps" << std::endl;
    }
#endif
}
