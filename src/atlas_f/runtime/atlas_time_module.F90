! (C) Copyright 2013 ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation nor
! does it submit to any jurisdiction.

module atlas_time_module
  !! Clock API failures throw C++ exceptions by default. An injected handler may
  !! record a failure and return. The caller must check the handler's state before
  !! using a result: results of failed operations are invalid, and a failed wall-time
  !! constructor returns an uninitialized value. Fortran has no exception handler;
  !! propagation through Fortran frames to a C++ caller depends on the compiler ABI.
  use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_double, c_char, c_size_t, c_null_char
  implicit none
  private
  public :: atlas_steady_clock_now, atlas_stopwatch, atlas_wall_time, atlas_wall_time_now, &
    & atlas_wall_time_from_unix, atlas_time_abort_handler, atlas_time_set_abort_handler, &
    & atlas_time_reset_abort_handler

  abstract interface
    subroutine atlas_time_abort_handler(message)
      !! Handler for a clock failure; `message` describes the failure.
      character(len=*), intent(in) :: message
    end subroutine
  end interface
  procedure(atlas_time_abort_handler), pointer :: abort_handler => null()

  type :: atlas_stopwatch
    !! A value-type stopwatch for measuring elapsed time with a steady clock.
    !!
    !! Call `start()` before reading `elapsed()`. A default-initialized stopwatch
    !! has not been started. Assignment copies the start time, so both copies
    !! measure from the same instant until either one is restarted.
    !!
    !! ```fortran
    !! use iso_c_binding, only: c_double
    !! use atlas_time_module, only: atlas_stopwatch
    !! type(atlas_stopwatch) :: timer
    !! real(c_double) :: seconds
    !! call timer%start()
    !! ! Perform the work to be measured.
    !! seconds = timer%elapsed()
    !! ```
    private
    real(c_double) :: seconds = -1._c_double
  contains
    procedure :: start => stopwatch_start
      !! Start or restart the stopwatch at the current steady-clock instant.
    procedure :: elapsed => stopwatch_elapsed
      !! Return the elapsed time in seconds as `real(c_double)`.
      !!
      !! Reading does not stop or reset the stopwatch. Calling this method before
      !! `start()` reports a failure; the result is invalid if a handler returns.
      !! Clock resolution and floating-point precision determine the smallest
      !! measurable interval.
  end type

  type :: atlas_wall_time
    !! A value representing a wall-clock instant as Unix seconds and fractional nanoseconds.
    !!
    !! The epoch is 1970-01-01 00:00:00 UTC. As with POSIX time, leap seconds are
    !! not represented. Negative seconds represent instants before the epoch.
    !! Values may be copied by assignment.
    !!
    !! Initialize a value with [[atlas_wall_time_now]] or [[atlas_wall_time_from_unix]]
    !! before calling its methods. A default-initialized value is not a valid instant;
    !! calling a method on it reports a failure.
    !!
    !! ```fortran
    !! use iso_c_binding, only: c_int64_t
    !! use atlas_time_module, only: atlas_wall_time, atlas_wall_time_from_unix
    !! type(atlas_wall_time) :: time
    !! time = atlas_wall_time_from_unix(-1_c_int64_t, 999999999_c_int64_t)
    !! print '(a)', time%iso8601() ! 1969-12-31T23:59:59.999999999Z
    !! ```
    private
    integer(c_int64_t) :: seconds = 0, nanoseconds = 0
    logical :: valid = .false.
  contains
    procedure :: unix_seconds => wall_unix_seconds
      !! Return the signed integer number of Unix seconds since the epoch.
      !! On failure, the result must not be used; check the handler's state.
    procedure :: fractional_nanoseconds => wall_nanoseconds
      !! Return the nonnegative fractional part of the second, in nanoseconds.
      !! The result is in the range [0, 1000000000).
      !! On failure, the result must not be used; check the handler's state.
    procedure :: iso8601 => wall_iso8601
      !! Format the instant in UTC as `YYYY-MM-DDThh:mm:ss.nnnnnnnnnZ`.
      !!
      !! The result has character kind `c_char` and length 30, with no trailing
      !! null character. Conversion reports a failure if the instant
      !! cannot be represented by the platform's UTC conversion or the four-digit
      !! year format. On failure, the result must not be used; check the handler's
      !! state.
  end type

  interface
    function atlas_steady_clock_now() bind(c, name="atlas_time_steady_seconds") result(seconds)
      !! Return a monotonic steady-clock reading in seconds as `real(c_double)`.
      !!
      !! The origin is established on the first call and is unrelated to the Unix
      !! epoch. Use differences between readings to measure elapsed time, not as
      !! wall-clock timestamps or values to compare across separate runs. Readings
      !! may be equal when calls are closer together than the clock's resolution.
      import :: c_double
      real(c_double) :: seconds
      !! Seconds since the clock's origin.
    end function
    function wall_clock_now(seconds, nanoseconds) bind(c, name="atlas_time_wall_now") result(status)
      import :: c_int, c_int64_t
      integer(c_int64_t), intent(out) :: seconds, nanoseconds
      integer(c_int) :: status
    end function
    function format_iso8601(seconds, nanoseconds, buffer, length) bind(c, name="atlas_time_iso8601") result(status)
      import :: c_int, c_int64_t, c_char, c_size_t
      integer(c_int64_t), value :: seconds, nanoseconds
      character(kind=c_char), intent(out) :: buffer(*)
      integer(c_size_t), value :: length
      integer(c_int) :: status
    end function
    subroutine throw_error(message) bind(c, name="atlas_time_throw")
      import :: c_char
      character(kind=c_char), intent(in) :: message(*)
    end subroutine
  end interface

contains

  subroutine atlas_time_set_abort_handler(handler)
    !! Install a handler for clock failures. If it returns, the failed operation
    !! returns an invalid result; the handler must record the failure so the caller
    !! can inspect it. Without a handler, errors throw a C++ exception.
    !!
    !! The procedure must remain valid until it is reset or replaced. Install or
    !! reset the process-wide handler outside concurrent clock operations, and
    !! ensure the handler itself is safe when called concurrently.
    !!
    !! For example, with application-provided `record_failure` and
    !! `failure_recorded` procedures:
    !!
    !! ```fortran
    !! call atlas_time_set_abort_handler(record_failure)
    !! seconds = timer%elapsed()
    !! if (failure_recorded()) print *, 'Clock failure was recorded'
    !! call atlas_time_reset_abort_handler()
    !! ```
    procedure(atlas_time_abort_handler) :: handler
    abort_handler => handler
  end subroutine

  subroutine atlas_time_reset_abort_handler()
    !! Remove the installed handler and restore the default C++ exception behavior.
    nullify(abort_handler)
  end subroutine

  subroutine report_failure(message)
    character(len=*), intent(in) :: message
    if (associated(abort_handler)) then
      call abort_handler(message)
    else
      call throw_error(message // c_null_char)
    endif
  end subroutine

  subroutine check_status(code, operation)
    integer(c_int), intent(in) :: code
    character(len=*), intent(in) :: operation
    character(len=32) :: status_text
    if (code /= 0) then
      write(status_text, '(i0)') code
      call report_failure(operation // ' failed; error code: ' // trim(status_text))
    endif
  end subroutine

  subroutine stopwatch_start(this)
    class(atlas_stopwatch), intent(inout) :: this
    this%seconds = atlas_steady_clock_now()
  end subroutine

  function stopwatch_elapsed(this) result(seconds)
    class(atlas_stopwatch), intent(in) :: this
    real(c_double) :: seconds
    if (this%seconds == -1._c_double) then
      call report_failure('atlas_stopwatch has not been started')
      seconds = -1._c_double
      return
    endif
    seconds = atlas_steady_clock_now() - this%seconds
  end function

  function atlas_wall_time_now() result(this)
    !! Capture the current system wall-clock instant.
    !!
    !! This clock is not monotonic and may be adjusted; use [[atlas_stopwatch]]
    !! for elapsed time. Nanosecond units do not imply nanosecond clock resolution.
    !! A clock conversion failure reports a failure. If a handler returns, the
    !! result is uninitialized.
    type(atlas_wall_time) :: this
    !! The captured instant.
    integer(c_int) :: code
    code = wall_clock_now(this%seconds, this%nanoseconds)
    call check_status(code, 'system_clock')
    if (code /= 0) then
      this%seconds = 0
      this%nanoseconds = 0
      return
    endif
    this%valid = .true.
  end function

  function atlas_wall_time_from_unix(seconds, nanoseconds) result(this)
    !! Construct a wall-clock instant from Unix seconds and fractional nanoseconds.
    !!
    !! The fractional part is added to the whole seconds, including for negative
    !! seconds: `(-1, 999999999)` is one nanosecond before the epoch. The inputs
    !! are stored without checking whether the instant can later be formatted.
    !! Invalid nanoseconds report a failure. If a handler returns, the result is
    !! uninitialized.
    integer(c_int64_t), intent(in) :: seconds, nanoseconds
    !! Signed seconds since 1970-01-01 00:00:00 UTC and the fractional
    !! nanoseconds, respectively. Nanoseconds must be in [0, 1000000000).
    type(atlas_wall_time) :: this
    !! The constructed instant.
    if (nanoseconds < 0_c_int64_t .or. nanoseconds >= 1000000000_c_int64_t) then
      call report_failure('wall time nanoseconds must be in [0, 1000000000)')
      return
    endif
    this%seconds = seconds
    this%nanoseconds = nanoseconds
    this%valid = .true.
  end function

  function wall_unix_seconds(this) result(seconds)
    class(atlas_wall_time), intent(in) :: this
    integer(c_int64_t) :: seconds
    if (.not. this%valid) then
      call report_failure('atlas_wall_time is uninitialized')
      seconds = 0_c_int64_t
      return
    endif
    seconds = this%seconds
  end function

  function wall_nanoseconds(this) result(nanoseconds)
    class(atlas_wall_time), intent(in) :: this
    integer(c_int64_t) :: nanoseconds
    if (.not. this%valid) then
      call report_failure('atlas_wall_time is uninitialized')
      nanoseconds = -1_c_int64_t
      return
    endif
    nanoseconds = this%nanoseconds
  end function

  function wall_iso8601(this) result(text)
    class(atlas_wall_time), intent(in) :: this
    character(kind=c_char, len=30) :: text
    integer(c_int) :: code
    if (.not. this%valid) then
      call report_failure('atlas_wall_time is uninitialized')
      text = ''
      return
    endif
    code = format_iso8601(this%seconds, this%nanoseconds, text, len(text, kind=c_size_t))
    call check_status(code, 'UTC conversion')
    if (code /= 0) text = ''
  end function
end module
