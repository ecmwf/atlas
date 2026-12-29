// (C) Copyright 2026- ECMWF.
//
// This software is licensed under the terms of the Apache Licence Version 2.0
// which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
// In applying this licence, ECMWF does not waive the privileges and immunities
// granted to it by virtue of its status as an intergovernmental organisation nor
// does it submit to any jurisdiction.

#include <cstdlib>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>

#include "../TestDisableCoreDumps.h"

extern "C" void atlas_test_disable_core_dumps() {
    disable_test_core_dumps();
}

extern "C" void atlas_test_throw_from_fortran() {
    disable_test_core_dumps();
    std::cerr << "expected C++ exception in Fortran" << std::endl;
    throw std::runtime_error("expected C++ exception in Fortran");
}

#ifndef ATLAS_TEST_FAILURE_FORTRAN
int main(int argc, char** argv) {
    if (argc == 1) {
        return 0;
    }
    const std::string mode(argv[1]);
    if (mode == "abort" || mode == "terminate" || mode == "exception") {
        disable_test_core_dumps();
        std::cerr << "expected issue [42]" << std::endl;
        if (mode == "abort") {
            std::abort();
        }
        if (mode == "terminate") {
            std::terminate();
        }
        throw std::runtime_error("expected unhandled C++ exception");
    }
    std::cerr << "expected issue [42]" << std::endl;
    return mode == "nonzero" ? 1 : 0;
}
#endif
