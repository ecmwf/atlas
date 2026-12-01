! (C) Copyright 2013 ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation nor
! does it submit to any jurisdiction.

module time_error_fixture
  use iso_fortran_env, only: error_unit
  implicit none
  logical :: recorded = .false.
  character(len=256) :: handler_message = ''
contains
  subroutine record_failure(message)
    character(len=*), intent(in) :: message
    recorded = .true.
    handler_message = message
  end subroutine
  logical function failure_recorded()
    failure_recorded = recorded
  end function
  subroutine reset_recorded_failures()
    recorded = .false.
    handler_message = ''
  end subroutine
  subroutine check_failure(expected, allow_suffix)
    character(len=*), intent(in) :: expected
    logical, optional, intent(in) :: allow_suffix
    logical :: matches
    matches = trim(handler_message) == expected
    if (present(allow_suffix)) then
      if (allow_suffix) matches = index(handler_message, expected) == 1
    endif
    if (.not. failure_recorded() .or. .not. matches) then
      write(error_unit, '(4a)') 'expected: ', expected, '; recorded: ', trim(handler_message)
      error stop 'unexpected recorded clock failure'
    endif
    call reset_recorded_failures()
  end subroutine
end module

program test_time_fortran
  use iso_c_binding, only: c_int, c_int64_t, c_double, c_char, c_size_t
  use atlas_module, only: atlas_steady_clock_now, atlas_stopwatch, atlas_wall_time, atlas_wall_time_now, &
    & atlas_wall_time_from_unix, atlas_time_set_abort_handler, atlas_time_reset_abort_handler
  use time_error_fixture, only: record_failure, failure_recorded, check_failure, handler_message
  implicit none
  type(atlas_stopwatch) :: timer, copy
  type(atlas_wall_time) :: wall, snapshot
  real(c_double) :: first, second
  integer(c_int64_t) :: before, after
  integer :: i
  character(len=32) :: argument
  character(kind=c_char) :: buffer(31)

  interface
    function reference_wall_seconds() bind(c, name="atlas_test_wall_seconds") result(seconds)
      import :: c_int64_t
      integer(c_int64_t) :: seconds
    end function
    function format_iso8601(seconds, nanoseconds, output, length) bind(c, name="atlas_time_iso8601") result(status)
      import :: c_int, c_int64_t, c_char, c_size_t
      integer(c_int64_t), value :: seconds, nanoseconds
      character(kind=c_char), intent(inout) :: output(*)
      integer(c_size_t), value :: length
      integer(c_int) :: status
    end function
  end interface

  call test_recoverable_failures()

  wall = atlas_wall_time_from_unix(0_c_int64_t, 123456789_c_int64_t)
  if (wall%iso8601() /= '1970-01-01T00:00:00.123456789Z') error stop 'wrong epoch formatting'
  wall = atlas_wall_time_from_unix(-1_c_int64_t, 999999999_c_int64_t)
  if (wall%iso8601() /= '1969-12-31T23:59:59.999999999Z') error stop 'wrong pre-epoch formatting'
  if (format_iso8601(0_c_int64_t, 0_c_int64_t, buffer, 29_c_size_t) == 0) &
    error stop 'short output buffer was accepted'
  if (format_iso8601(0_c_int64_t, -1_c_int64_t, buffer, 30_c_size_t) == 0) &
    error stop 'negative nanoseconds were accepted'
  buffer = '?'
  if (format_iso8601(0_c_int64_t, 0_c_int64_t, buffer, 30_c_size_t) /= 0) &
    error stop 'exact-size output buffer was rejected'
  if (buffer(30) /= 'Z' .or. buffer(31) /= '?') error stop 'incorrect output length'
  snapshot = wall
  wall = atlas_wall_time_from_unix(951782400_c_int64_t, 1_c_int64_t)
  if (wall%iso8601() /= '2000-02-29T00:00:00.000000001Z') error stop 'wrong leap day formatting'
  before = reference_wall_seconds() ! number of seconds elapsed since the Unix epoch (00:00:00 UTC, 1 January 1970)
  wall = atlas_wall_time_now()
  after = reference_wall_seconds()
  if (before == -1_c_int64_t .or. after == -1_c_int64_t) error stop 'reference wall clock failed'
  if (wall%unix_seconds() < min(before,after)-1 .or. wall%unix_seconds() > max(before,after)+1) &
    error stop 'wall clock does not match Unix time'
  if (snapshot%unix_seconds() /= -1_c_int64_t) error stop 'wall time copy changed'
  if (wall%fractional_nanoseconds() < 0 .or. wall%fractional_nanoseconds() >= 1000000000) &
    error stop 'invalid wall clock nanoseconds'
  argument = wall%iso8601()
  if (argument(30:30) /= 'Z') error stop 'wall clock is not UTC'

  call timer%start()
  if (timer%elapsed() < 0._c_double) error stop 'first stopwatch start went backwards'
  first = atlas_steady_clock_now()
  if (first < 0._c_double) error stop 'steady clock must be nonnegative'
  do i=1,100000
    second = atlas_steady_clock_now()
    if (second < first) error stop 'steady clock went backwards'
    if (second > first) exit
  enddo
  if (second <= first) error stop 'steady clock did not advance'

  call timer%start()
  first = timer%elapsed()
  do i=1,100000
    second = timer%elapsed()
    if (second > first) exit
  enddo
  if (second <= first) error stop 'monotonic timer did not advance'
  copy = timer
  if (copy%elapsed() < first) error stop 'copied timer went backwards'
  call timer%start()
  if (timer%elapsed() < 0._c_double) error stop 'reset timer went backwards'

contains

  subroutine test_recoverable_failures()
    type(atlas_stopwatch) :: timer
    type(atlas_wall_time) :: wall
    real(c_double) :: elapsed
    integer(c_int64_t) :: value
    character(kind=c_char, len=30) :: text

    call atlas_time_set_abort_handler(record_failure)
    elapsed = timer%elapsed()
    call check_failure('atlas_stopwatch has not been started')

    wall = atlas_wall_time_from_unix(0_c_int64_t, -1_c_int64_t)
    call check_failure('wall time nanoseconds must be in [0, 1000000000)')
    wall = atlas_wall_time_from_unix(0_c_int64_t, 1000000000_c_int64_t)
    call check_failure('wall time nanoseconds must be in [0, 1000000000)')

    value = wall%unix_seconds()
    call check_failure('atlas_wall_time is uninitialized')
    value = wall%fractional_nanoseconds()
    call check_failure('atlas_wall_time is uninitialized')
    text = wall%iso8601()
    call check_failure('atlas_wall_time is uninitialized')

    wall = atlas_wall_time_from_unix(253402300800_c_int64_t, 0_c_int64_t)
    if (failure_recorded()) error stop 'wall constructor reported an error'
    text = wall%iso8601()
    call check_failure('UTC conversion failed; error code: ', allow_suffix=.true.)
    if (failure_recorded() .or. handler_message /= '') error stop 'recorded failures were not reset'
    wall = atlas_wall_time_now()
    if (failure_recorded()) error stop 'wall clock reported an error'
    value = wall%unix_seconds()
    if (failure_recorded()) error stop 'wall seconds reported an error'
    value = wall%fractional_nanoseconds()
    if (failure_recorded()) error stop 'wall nanoseconds reported an error'
    text = wall%iso8601()
    if (failure_recorded()) error stop 'wall formatting reported an error'
    call timer%start()
    elapsed = timer%elapsed()
    if (failure_recorded() .or. elapsed < 0._c_double) error stop 'stopwatch reported an error'
    call atlas_time_reset_abort_handler()
    elapsed = timer%elapsed()
    if (failure_recorded()) error stop 'default stopwatch reported an error'
  end subroutine
end program
