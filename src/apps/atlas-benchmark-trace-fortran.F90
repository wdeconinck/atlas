! (C) Copyright 2013 ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation nor
! does it submit to any jurisdiction.

! Built when Fortran is enabled; ENABLE_SANDBOX is not required.
! Without Fortran OpenMP, only a single thread is supported (the default).
! Run a single process, with threads pinned to cores when OpenMP is available:
! OMP_NUM_THREADS=32 OMP_PLACES=cores OMP_PROC_BIND=close \
! atlas-benchmark-trace-fortran --iterations 100000 --max-threads 32
!
! Weak-scaling stress test: every thread repeatedly instruments almost no work.
! Each thread runs all N iterations concurrently; OpenMP does not split the loop.
! With T threads there are N*T operations. Ideal weak scaling keeps wall time and
! thread-ns/op constant, scaling-slowdown near 1, and reduces ns/op by a factor T.
! Contention, synchronization, and limited cores can increase wall time instead.
! All cases include the same volatile increment. Results are medians of three
! samples, excluding thread creation and persistent-trace setup/finalization.
! no-trace makes no trace calls in the timed loop, representing instrumentation
! preprocessed out. net-ns/op subtracts this baseline at the same team size.
! retain/release isolates ownership reference updates without per-iteration allocation.
! Compare this case between ownership implementations. Only thread zero records
! timings, but all threads exercise Fortran ownership. ATLAS_TRACE=0 mutes logging,
! not timer collection. Use the same build type and binding when comparing builds.

program atlas_benchmark_trace_fortran
  use iso_c_binding, only: c_ptr, c_int, c_char, c_null_char
  use iso_fortran_env, only: int64, real64, error_unit
#ifdef _OPENMP
  use omp_lib, only: omp_get_max_threads, omp_get_num_threads, omp_set_dynamic
#endif
  use atlas_module, only: atlas_library, atlas_trace, atlas_stopwatch
  use atlas_Trace_c_binding, only: retain_atlas_Trace, release_atlas_Trace
  implicit none
  integer, parameter :: baseline=1, initialize=2, construct=3, copy_handle=4, ownership=5, reuse=6
  character(len=17), parameter :: names(6) = [character(len=17) :: &
    'no-trace', 'init/final', 'constructor/final', 'copy/final', 'retain/release', 'resume/pause']
  integer :: iterations, max_threads
  logical :: help_requested, advanced = .false.

  interface
    function setenv(name, value, overwrite) bind(c, name='setenv') result(status)
      import :: c_int, c_char
      character(kind=c_char), intent(in) :: name(*), value(*)
      integer(c_int), value :: overwrite
      integer(c_int) :: status
    end function
  end interface

  iterations = 100000
  max_threads = 1
#ifdef _OPENMP
  max_threads = omp_get_max_threads()
#endif
  call read_options(help_requested)
  if (help_requested) then
    call print_help()
  else
    call run_benchmark()
  endif

contains

  subroutine run_benchmark()
    integer :: threads, mode, sample
    real(real64) :: samples(3), elapsed, baseline_time, operations, serial_time(6)
#ifndef _OPENMP
    if (max_threads /= 1) error stop 'Fortran OpenMP is unavailable; max-threads must be 1'
#endif
    call set_disabled('ATLAS_TRACE')
    call set_disabled('ATLAS_TRACE_BARRIERS')
    call set_disabled('ATLAS_TRACE_REPORT')
    call set_disabled('AUTO_LOAD_PLUGINS')
#ifdef _OPENMP
    call omp_set_dynamic(.false.)
#endif
    call atlas_library%initialise()

    print '(a,i0)', '# iterations per thread: ', iterations
    print '(a)', '# median of 3 samples; ns/op uses total operations across the team'
    print '(a)', '# thread-ns/op = wall time / iterations; ideal throughput scaling has slowdown = 1'
    print '(a)', '# net-ns/op subtracts no-trace; vs-no-trace is the wall-time ratio to no-trace'
    print '(a)', '# whitespace-separated columns; comment lines start with #'
    print '(a7,1x,a18,1x,a13,3(1x,a12),1x,a16,1x,a12)', &
      'threads', 'case              ', 'seconds', 'ns/op', 'net-ns/op', 'thread-ns/op', 'scaling-slowdown', 'vs-no-trace'
    threads = 1
    do
      operations = real(iterations, real64) * real(threads, real64)
      do mode=baseline,reuse
        if (.not. advanced .and. (mode == copy_handle .or. mode == ownership)) cycle
        call measure(mode, min(iterations, 100), threads, elapsed)
        do sample=1,size(samples)
          call measure(mode, iterations, threads, samples(sample))
          if (samples(sample) <= 0._real64) error stop 'benchmark timer did not advance; increase iterations'
        enddo
        elapsed = sum(samples) - minval(samples) - maxval(samples)
        if (mode == baseline) baseline_time = elapsed
        if (threads == 1) serial_time(mode) = elapsed
        print '(i7,1x,a18,1x,es13.5,3(1x,f12.3),1x,f16.3,1x,f12.3)', threads, names(mode)//' ', elapsed, &
          elapsed * 1.e9_real64 / operations, (elapsed-baseline_time) * 1.e9_real64 / operations, &
          elapsed * 1.e9_real64 / real(iterations,real64), elapsed / serial_time(mode), elapsed / baseline_time
      enddo
      if (threads == max_threads) exit
      threads = threads + min(threads, max_threads-threads)
    enddo
    call atlas_library%finalise()
  end subroutine

  subroutine print_help()
    print '(a)', 'Usage: atlas-benchmark-trace-fortran [OPTIONS]'
    print '(a)', ''
    print '(a)', 'Measure Fortran trace overhead with almost no work per iteration.'
    print '(a)', ''
    print '(a)', 'Options:'
    print '(a)', '  -h, --help              Show this help without initialising Atlas.'
    print '(a)', '  -n, --iterations N      Iterations per thread (default: 100000).'
    print '(a)', '  -t, --max-threads N     Maximum team size (default: OpenMP maximum, or 1).'
    print '(a)', '      --advanced          Also benchmark handle copying and reference updates.'
    print '(a)', 'Numeric options also accept --option=N. Values must be positive integers.'
    print '(a)', 'Legacy positional arguments [iterations] [max-threads] are also accepted.'
    print '(a)', ''
    print '(a)', 'Team sizes increase from 1 by doubling, including the requested maximum.'
    print '(a)', 'Without Fortran OpenMP, only --max-threads 1 is supported.'
    print '(a)', 'Weak scaling: every thread concurrently runs all N iterations on its own trace handles.'
    print '(a)', 'The loop is not split among threads: T threads perform N*T operations in total.'
    print '(a)', 'Ideally, with enough cores, seconds and thread-ns/op stay constant as T increases,'
    print '(a)', 'scaling-slowdown stays near 1, and ns/op decreases by a factor T.'
    print '(a)', 'Contention, synchronization, and limited cores can increase wall time instead.'
    print '(a)', 'Results are medians of 3 samples, excluding thread creation and persistent-trace setup.'
    print '(a)', ''
    print '(a)', 'Cases (each iteration also increments the same volatile counter):'
    print '(a)', '  no-trace           Increment only, with no trace calls; the baseline for net-ns/op.'
    print '(a)', '  init/final         Call trace%init(), then trace%final() on every iteration.'
    print '(a)', '  constructor/final  Assign atlas_trace(...) to a handle, then call its final() method.'
    print '(a)', '  resume/pause       Resume and pause a persistent trace on every iteration.'
    print '(a)', ''
    print '(a)', 'Additional cases with --advanced:'
    print '(a)', '  copy/final         Copy a persistent paused trace handle, then finalise the copy.'
    print '(a)', '                     The copy shares ownership; it does not create a new timed region.'
    print '(a)', '  retain/release     Retain and release the persistent trace through its C pointer.'
    print '(a)', '                     Isolates ownership reference updates without per-iteration allocation.'
    print '(a)', 'Persistent traces are separate per thread; their setup and finalisation are not timed.'
    print '(a)', 'Only thread zero records trace timings, but all threads exercise the trace API.'
    print '(a)', ''
    print '(a)', 'Output is an aligned, whitespace-separated table with a header and # comment lines.'
    print '(a)', 'Seconds are wall time; ns/op uses total team operations; net-ns/op subtracts no-trace.'
    print '(a)', 'thread-ns/op uses per-thread iterations; scaling-slowdown compares to one thread.'
    print '(a)', 'vs-no-trace is the wall-time ratio to no-trace at the same team size.'
    print '(a)', ''
    print '(a)', 'Environment: AUTO_LOAD_PLUGINS, ATLAS_TRACE, ATLAS_TRACE_BARRIERS and ATLAS_TRACE_REPORT'
    print '(a)', 'are set to 0 before Atlas initialisation, overriding any inherited values.'
    print '(a)', 'Use OMP_PLACES=cores OMP_PROC_BIND=close for consistent thread binding.'
    print '(a)', ''
    print '(a)', 'Example:'
    print '(a)', '  atlas-benchmark-trace-fortran --iterations 100000 --max-threads 4'
  end subroutine

  subroutine option_error(message)
    character(len=*), intent(in) :: message
    write(error_unit, '(a)') trim(message)
    write(error_unit, '(a)') 'Use --help for usage.'
    error stop 'invalid benchmark options'
  end subroutine

  subroutine get_argument(index, argument)
    integer, intent(in) :: index
    character(len=*), intent(out) :: argument
    integer :: status
    call get_command_argument(index, argument, status=status)
    if (status /= 0) call option_error('Cannot read benchmark argument (missing or too long).')
  end subroutine

  subroutine read_positive_integer(argument, value)
    character(len=*), intent(in) :: argument
    integer, intent(out) :: value
    integer :: status
    if (len_trim(argument) == 0) call option_error('Expected a positive integer.')
    if (verify(trim(argument), '0123456789') /= 0) &
      call option_error('Expected a positive integer, got: '//trim(argument))
    read(argument, *, iostat=status) value
    if (status /= 0) call option_error('Integer is out of range: '//trim(argument))
    if (value <= 0) call option_error('Expected a positive integer, got: '//trim(argument))
  end subroutine

  subroutine read_options(help_requested)
    logical, intent(out) :: help_requested
    character(len=256) :: argument, value, option
    integer :: argument_index, separator, positional
    help_requested = .false.
    argument_index = 1
    positional = 0
    do while (argument_index <= command_argument_count())
      call get_argument(argument_index, argument)
      if (argument == '--help' .or. argument == '-h') then
        help_requested = .true.
        return
      endif
      separator = index(argument, '=')
      option = argument
      if (separator > 0) option = argument(:separator-1)
      select case(trim(option))
      case('--advanced')
        if (separator > 0) call option_error('--advanced does not take a value.')
        advanced = .true.
      case('--iterations', '-n', '--max-threads', '-t')
        if (separator > 0) then
          value = argument(separator+1:)
        else
          argument_index = argument_index + 1
          if (argument_index > command_argument_count()) call option_error('Missing value for '//trim(option))
          call get_argument(argument_index, value)
        endif
        if (option == '--iterations' .or. option == '-n') then
          call read_positive_integer(value, iterations)
        else
          call read_positive_integer(value, max_threads)
        endif
      case default
        if (argument(1:1) == '-') call option_error('Unknown option: '//trim(argument))
        positional = positional + 1
        select case(positional)
        case(1)
          call read_positive_integer(argument, iterations)
        case(2)
          call read_positive_integer(argument, max_threads)
        case default
          call option_error('Too many positional arguments.')
        end select
      end select
      argument_index = argument_index + 1
    enddo
  end subroutine

  subroutine set_disabled(name)
    character(len=*), intent(in) :: name
    if (setenv(name//c_null_char, '0'//c_null_char, 1_c_int) /= 0_c_int) then
      write(error_unit, '(a)') 'Cannot set '//name//'=0'
      error stop 'cannot configure benchmark environment'
    endif
  end subroutine

  subroutine measure(mode, iterations, threads, seconds)
    integer, intent(in) :: mode, iterations, threads
    real(real64), intent(out) :: seconds
    integer(int64) :: completed
    type(atlas_stopwatch) :: timer
    completed = 0_int64
    seconds = 0._real64
!$omp parallel num_threads(threads) reduction(+:completed)
    call measure_thread(mode, iterations, threads, seconds, timer, completed)
!$omp end parallel
    if (completed /= int(iterations,int64) * int(threads,int64)) error stop 'incorrect benchmark operation count'
  end subroutine

  ! Procedure-local handles are private to each thread without an OpenMP BLOCK construct.
  recursive subroutine measure_thread(mode, iterations, threads, seconds, timer, completed)
    integer, intent(in) :: mode, iterations, threads
    real(real64), intent(inout) :: seconds
    type(atlas_stopwatch), intent(inout) :: timer
    integer(int64), intent(inout) :: completed
    type(atlas_trace) :: trace, copy
    type(c_ptr) :: ptr
    integer :: i
    integer(int64), volatile :: work
#ifdef _OPENMP
    if (omp_get_num_threads() /= threads) error stop 'OpenMP did not supply the requested team size'
#endif
    work = 0_int64
    if (mode >= copy_handle) then
      call trace%init('trace-benchmark', 1, 'persistent trace')
      call trace%pause()
      ptr = trace%c_ptr()
    endif
!$omp barrier
!$omp master
    call timer%start()
!$omp end master
!$omp barrier
    select case(mode)
    case(baseline)
      do i=1,iterations
        work = work + 1_int64
      enddo
    case(initialize)
      do i=1,iterations
        call trace%init('trace-benchmark', 2, 'short trace')
        work = work + 1_int64
        call trace%final()
      enddo
    case(construct)
      do i=1,iterations
        trace = atlas_trace('trace-benchmark', 3, 'short trace')
        work = work + 1_int64
        call trace%final()
      enddo
    case(copy_handle)
      do i=1,iterations
        copy = trace
        work = work + 1_int64
        call copy%final()
      enddo
    case(ownership)
      do i=1,iterations
        call retain_atlas_Trace(ptr)
        work = work + 1_int64
        call release_atlas_Trace(ptr)
      enddo
    case(reuse)
      do i=1,iterations
        call trace%resume()
        work = work + 1_int64
        call trace%pause()
      enddo
    end select
!$omp barrier
!$omp master
    seconds = timer%elapsed()
!$omp end master
!$omp barrier
    if (mode >= copy_handle) call trace%final()
    completed = completed + work
  end subroutine
end program atlas_benchmark_trace_fortran
