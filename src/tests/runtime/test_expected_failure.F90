! (C) Copyright 2026- ECMWF.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation nor
! does it submit to any jurisdiction.

program test_expected_failure
  use iso_fortran_env, only: error_unit
  implicit none
  character(len=16) :: argument

  interface
    subroutine disable_core_dumps() bind(c, name='atlas_test_disable_core_dumps')
    end subroutine
    subroutine abort_process() bind(c, name='abort')
    end subroutine
    subroutine throw_from_cpp() bind(c, name='atlas_test_throw_from_fortran')
    end subroutine
  end interface

  call get_command_argument(1, argument)
  select case(trim(argument))
  case('nonzero')
    error stop 'expected issue [42]'
  case('success')
    write(error_unit, '(a)') 'expected issue [42]'
  case('abort')
    call disable_core_dumps()
    write(error_unit, '(a)') 'expected issue [42]'
    flush(error_unit)
    call abort_process()
  case('exception')
    call throw_from_cpp()
  case('')
    continue
  case default
    error stop 'unknown test argument'
  end select
end program
