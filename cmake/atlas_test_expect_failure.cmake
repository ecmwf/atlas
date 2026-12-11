# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

function( decode_test_value output value )
  string( REPLACE "%5D" "]" value "${value}" )
  string( REPLACE "%5B" "[" value "${value}" )
  string( REPLACE "%3B" ";" value "${value}" )
  string( REPLACE "%25" "%" value "${value}" )
  set( ${output} "${value}" PARENT_SCOPE )
endfunction()

set( arguments )
if( TEST_ARGUMENT_COUNT GREATER 0 )
  math( EXPR last_argument "${TEST_ARGUMENT_COUNT} - 1" )
  foreach( index RANGE ${last_argument} )
    decode_test_value( argument "${TEST_ARGUMENT_${index}}" )
    string( REPLACE ";" "\\;" argument "${argument}" )
    list( APPEND arguments "${argument}" )
  endforeach()
endif()

execute_process(
  COMMAND ${TEST_LAUNCHER} ${TEST_EMULATOR} "${TEST_PROGRAM}" ${arguments}
  RESULT_VARIABLE result
  OUTPUT_VARIABLE stdout
  ERROR_VARIABLE stderr
)

if( result STREQUAL "0" OR
    ( NOT result MATCHES "^-?[0-9]+$" AND NOT result STREQUAL "Subprocess aborted" ) )
  message( FATAL_ERROR "Expected a nonzero exit or abort, got '${result}'\n${stdout}\n${stderr}" )
endif()

if( DEFINED EXPECTED_MESSAGE )
  decode_test_value( EXPECTED_MESSAGE "${EXPECTED_MESSAGE}" )
  set( matched FALSE )
  foreach( pattern IN LISTS EXPECTED_MESSAGE )
    if( "${stdout}\n${stderr}" MATCHES "${pattern}" )
      set( matched TRUE )
      break()
    endif()
  endforeach()
  if( NOT matched )
    message( FATAL_ERROR "Expected output matching '${EXPECTED_MESSAGE}', got:\n${stdout}\n${stderr}" )
  endif()
endif()
