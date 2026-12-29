# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

ecbuild_add_test( TARGET atlas_test_expected_failure_cpp_probe
  SOURCES test_expected_failure.cc
)
if( TARGET atlas_f )
ecbuild_add_test( TARGET atlas_test_expected_failure_fortran_probe
  SOURCES test_expected_failure.F90 test_expected_failure.cc
  DEFINITIONS ATLAS_TEST_FAILURE_FORTRAN
  LINKER_LANGUAGE Fortran
)
endif()

foreach( language cpp fortran )
  if( language STREQUAL "fortran" AND NOT TARGET atlas_f )
    continue()
  endif()
  if( language STREQUAL "cpp" )
    set( cases nonzero abort terminate exception )
  else()
    set( cases nonzero abort exception )
  endif()
  foreach( case IN LISTS cases )
    set( executable atlas_test_expected_failure_${language}_probe )
    set( expected_output "expected issue \\[[0-9]+\\]" )
    if( language STREQUAL "fortran" AND case STREQUAL "exception" )
      set( expected_output "expected C[+][+] exception in Fortran" )
    elseif( language STREQUAL "cpp" AND case STREQUAL "nonzero" )
      set( expected_output "deliberatly_non_matching;${expected_output}" ) # alternatives are allowed separated by ;
    endif()
    atlas_add_test( TARGET atlas_test_expected_failure_${language}_${case}
      COMMAND ${executable}
      ARGS ${case}
      TEST_PROPERTIES EXPECT_FAILURE TRUE PASS_REGULAR_EXPRESSION "${expected_output}" TIMEOUT 60
    )
  endforeach()
endforeach()

atlas_add_test( TARGET atlas_test_expected_failure_disabled
  COMMAND ${CMAKE_COMMAND}
  ARGS -E echo "result 42"
  TEST_PROPERTIES EXPECT_FAILURE FALSE PASS_REGULAR_EXPRESSION "result [0-9]+" TIMEOUT 60
)
atlas_add_test( TARGET atlas_test_expected_failure_without_regex
  COMMAND atlas_test_expected_failure_cpp_probe
  ARGS nonzero
  TEST_PROPERTIES EXPECT_FAILURE TRUE TIMEOUT 60
)
