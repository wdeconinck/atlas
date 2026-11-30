! (C) Copyright 2013 ECMWF.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation nor
! does it submit to any jurisdiction.

#include "atlas/atlas_f.h"

module atlas_Trace_module

use, intrinsic :: iso_c_binding, only : c_ptr, c_null_ptr, c_associated

implicit none

public :: atlas_Trace


private

!-----------------------------
! atlas_Trace                !
!-----------------------------

! With GNU Fortran 10, assign constructor results to a scalar before broadcasting to an array.
! Assign constructor results to a named trace before passing them to a read-only
! procedure: direct constructor arguments are not automatically released.
! For inspect(trace) with type(atlas_Trace), intent(in) :: trace:
!
!   ! Unsafe: the temporary trace remains allocated and active after the call.
!   call inspect(atlas_Trace(__FILE__, __LINE__, "temporary trace"))
!
!   ! Safe: assign the constructor result, then release the named owner.
!   type(atlas_Trace) :: trace  ! Declare before executable statements.
!   trace = atlas_Trace(__FILE__, __LINE__, "named trace")
!   call inspect(trace)
!   call trace%final()
!
! Alternatively, use call trace%init(__FILE__, __LINE__, "named trace")
! instead of constructor assignment to avoid constructor-result ownership overhead.
! Both forms accept zero to five labels after the title.
! %init() records the previous interval and reuses the trace for a new phase.
! Reinitialization requires exclusive ownership; release any copies first.
! Only %init() accepts paused=.true.; constructors always start immediately.
! Paused initialization prepares a zero-time measurement without activating its
! stack entry. Use %resume() / %pause() for timed fragments, then %stop().
!
!   call trace%init(__FILE__, __LINE__, "compute", paused=.true.)
!   call trace%resume()
!   ! Timed work
!   call trace%init(__FILE__, __LINE__, "output", paused=.true.)
!   ! Untimed preparation
!   call trace%resume()
!   ! Timed output
!   call trace%stop()
type :: atlas_Trace
  ! Allocatable storage is initialized reliably for Intel OpenMP PRIVATE arrays.
  type(c_ptr), allocatable, private :: ptr
  ! Constructor results transfer their initial reference on assignment, as in FCKIT.
  logical, private :: return_value = .false.
contains
  procedure, private :: init_labels_0 => atlas_Trace__init_labels_0
  procedure, private :: init_labels_1 => atlas_Trace__init_labels_1
  procedure, private :: init_labels_2 => atlas_Trace__init_labels_2
  procedure, private :: init_labels_3 => atlas_Trace__init_labels_3
  procedure, private :: init_labels_4 => atlas_Trace__init_labels_4
  procedure, private :: init_labels_5 => atlas_Trace__init_labels_5
  generic, public :: init => init_labels_0, init_labels_1, init_labels_2, init_labels_3, init_labels_4, init_labels_5
  procedure, public :: final   => atlas_Trace__final
  procedure, public :: c_ptr   => atlas_Trace__c_ptr
! Public methods

  procedure, public :: running
  procedure, public :: start
  procedure, public :: stop
  procedure, public :: pause
  procedure, public :: resume
  procedure, public :: elapsed

  procedure, private :: assignment_operator => atlas_Trace__assign
  generic, public :: assignment(=) => assignment_operator
#if FCKIT_HAVE_FINAL
  final :: atlas_Trace__final_auto
#endif
end type

interface atlas_Trace
  module procedure atlas_Trace__labels_0
  module procedure atlas_Trace__labels_1
  module procedure atlas_Trace__labels_2
  module procedure atlas_Trace__labels_3
  module procedure atlas_Trace__labels_4
  module procedure atlas_Trace__labels_5
end interface

!========================================================
contains
!========================================================

function atlas_Trace__labels_0(file,line,title) result(this)
  use, intrinsic :: iso_c_binding, only : c_ptr
  use atlas_Trace_c_binding
  type(atlas_Trace) :: this
  character(len=*) , intent(in) :: file
  integer          , intent(in) :: line
  character(len=*) , intent(in) :: title
  call this%init(file, line, title)
  call return_atlas_Trace(this%ptr)
  this%return_value = .true.
end function

function atlas_Trace__labels_1(file,line,title,label) result(this)
  use atlas_Trace_c_binding
  type(atlas_Trace) :: this
  character(len=*) , intent(in) :: file
  integer          , intent(in) :: line
  character(len=*) , intent(in) :: title
  character(len=*) , intent(in) :: label
  call this%init(file, line, title, label)
  call return_atlas_Trace(this%ptr)
  this%return_value = .true.
end function
function atlas_Trace__labels_2(file,line,title,label1,label2) result(this)
  use atlas_Trace_c_binding
  type(atlas_Trace) :: this
  character(len=*) , intent(in) :: file
  integer          , intent(in) :: line
  character(len=*) , intent(in) :: title
  character(len=*) , intent(in) :: label1, label2
  call this%init(file, line, title, label1, label2)
  call return_atlas_Trace(this%ptr)
  this%return_value = .true.
end function
function atlas_Trace__labels_3(file,line,title,label1,label2,label3) result(this)
  use atlas_Trace_c_binding
  type(atlas_Trace) :: this
  character(len=*) , intent(in) :: file
  integer          , intent(in) :: line
  character(len=*) , intent(in) :: title
  character(len=*) , intent(in) :: label1, label2, label3
  call this%init(file, line, title, label1, label2, label3)
  call return_atlas_Trace(this%ptr)
  this%return_value = .true.
end function
function atlas_Trace__labels_4(file,line,title,label1,label2,label3,label4) result(this)
  use atlas_Trace_c_binding
  type(atlas_Trace) :: this
  character(len=*) , intent(in) :: file
  integer          , intent(in) :: line
  character(len=*) , intent(in) :: title
  character(len=*) , intent(in) :: label1, label2, label3, label4
  call this%init(file, line, title, label1, label2, label3, label4)
  call return_atlas_Trace(this%ptr)
  this%return_value = .true.
end function
function atlas_Trace__labels_5(file,line,title,label1,label2,label3,label4,label5) result(this)
  use atlas_Trace_c_binding
  type(atlas_Trace) :: this
  character(len=*) , intent(in) :: file
  integer          , intent(in) :: line
  character(len=*) , intent(in) :: title
  character(len=*) , intent(in) :: label1, label2, label3, label4, label5
  call this%init(file, line, title, label1, label2, label3, label4, label5)
  call return_atlas_Trace(this%ptr)
  this%return_value = .true.
end function
!-------------------------------------------------------------------------------

function atlas_Trace__paused(paused) result(flag)
  use, intrinsic :: iso_c_binding, only : c_int
  logical, optional, intent(in) :: paused
  integer(c_int) :: flag
  flag = 0_c_int
  if (present(paused)) flag = merge(1_c_int, 0_c_int, paused)
end function

subroutine atlas_Trace__init_labels_0(this, file, line, title, paused)
  use, intrinsic :: iso_c_binding, only : c_size_t
  use atlas_Trace_c_binding
  class(atlas_Trace), intent(inout) :: this
  character(len=*), intent(in) :: file, title
  integer, intent(in) :: line
  logical, optional, intent(in) :: paused
  type(c_ptr) :: ptr
  ! Read the old pointer before allocatable assignment can allocate this%ptr.
  ptr = atlas_Trace_init__labels_0(this%c_ptr(), file, len_trim(file, kind=c_size_t), line, title, &
    & len_trim(title, kind=c_size_t), atlas_Trace__paused(paused))
  this%ptr = ptr
  this%return_value = .false.
end subroutine

subroutine atlas_Trace__init_labels_1(this, file, line, title, label, paused)
  use, intrinsic :: iso_c_binding, only : c_size_t
  use atlas_Trace_c_binding
  class(atlas_Trace), intent(inout) :: this
  character(len=*), intent(in) :: file, title, label
  integer, intent(in) :: line
  logical, optional, intent(in) :: paused
  type(c_ptr) :: ptr
  ! Read the old pointer before allocatable assignment can allocate this%ptr.
  ptr = atlas_Trace_init__labels_1(this%c_ptr(), file, len_trim(file, kind=c_size_t), line, &
    & title, len_trim(title, kind=c_size_t), label, len_trim(label, kind=c_size_t), atlas_Trace__paused(paused))
  this%ptr = ptr
  this%return_value = .false.
end subroutine

subroutine atlas_Trace__init_labels_2(this, file, line, title, label1, label2, paused)
  use, intrinsic :: iso_c_binding, only : c_size_t
  use atlas_Trace_c_binding
  class(atlas_Trace), intent(inout) :: this
  character(len=*), intent(in) :: file, title, label1, label2
  integer, intent(in) :: line
  logical, optional, intent(in) :: paused
  type(c_ptr) :: ptr
  ! Read the old pointer before allocatable assignment can allocate this%ptr.
  ptr = atlas_Trace_init__labels_2(this%c_ptr(), file, len_trim(file, kind=c_size_t), line, &
    & title, len_trim(title, kind=c_size_t), &
    & label1, len_trim(label1, kind=c_size_t), &
    & label2, len_trim(label2, kind=c_size_t), &
    & atlas_Trace__paused(paused))
  this%ptr = ptr
  this%return_value = .false.
end subroutine

subroutine atlas_Trace__init_labels_3(this, file, line, title, label1, label2, label3, paused)
  use, intrinsic :: iso_c_binding, only : c_size_t
  use atlas_Trace_c_binding
  class(atlas_Trace), intent(inout) :: this
  character(len=*), intent(in) :: file, title, label1, label2, label3
  integer, intent(in) :: line
  logical, optional, intent(in) :: paused
  type(c_ptr) :: ptr
  ! Read the old pointer before allocatable assignment can allocate this%ptr.
  ptr = atlas_Trace_init__labels_3(this%c_ptr(), file, len_trim(file, kind=c_size_t), line, &
    & title, len_trim(title, kind=c_size_t), &
    & label1, len_trim(label1, kind=c_size_t), &
    & label2, len_trim(label2, kind=c_size_t), &
    & label3, len_trim(label3, kind=c_size_t), &
    & atlas_Trace__paused(paused))
  this%ptr = ptr
  this%return_value = .false.
end subroutine

subroutine atlas_Trace__init_labels_4(this, file, line, title, label1, label2, label3, label4, paused)
  use, intrinsic :: iso_c_binding, only : c_size_t
  use atlas_Trace_c_binding
  class(atlas_Trace), intent(inout) :: this
  character(len=*), intent(in) :: file, title, label1, label2, label3, label4
  integer, intent(in) :: line
  logical, optional, intent(in) :: paused
  type(c_ptr) :: ptr
  ! Read the old pointer before allocatable assignment can allocate this%ptr.
  ptr = atlas_Trace_init__labels_4(this%c_ptr(), file, len_trim(file, kind=c_size_t), line, &
    & title, len_trim(title, kind=c_size_t), &
    & label1, len_trim(label1, kind=c_size_t), &
    & label2, len_trim(label2, kind=c_size_t), &
    & label3, len_trim(label3, kind=c_size_t), &
    & label4, len_trim(label4, kind=c_size_t), &
    & atlas_Trace__paused(paused))
  this%ptr = ptr
  this%return_value = .false.
end subroutine

subroutine atlas_Trace__init_labels_5(this, file, line, title, label1, label2, label3, label4, label5, paused)
  use, intrinsic :: iso_c_binding, only : c_size_t
  use atlas_Trace_c_binding
  class(atlas_Trace), intent(inout) :: this
  character(len=*), intent(in) :: file, title, label1, label2, label3, label4, label5
  integer, intent(in) :: line
  logical, optional, intent(in) :: paused
  type(c_ptr) :: ptr
  ! Read the old pointer before allocatable assignment can allocate this%ptr.
  ptr = atlas_Trace_init__labels_5(this%c_ptr(), file, len_trim(file, kind=c_size_t), line, &
    & title, len_trim(title, kind=c_size_t), &
    & label1, len_trim(label1, kind=c_size_t), &
    & label2, len_trim(label2, kind=c_size_t), &
    & label3, len_trim(label3, kind=c_size_t), &
    & label4, len_trim(label4, kind=c_size_t), &
    & label5, len_trim(label5, kind=c_size_t), &
    & atlas_Trace__paused(paused))
  this%ptr = ptr
  this%return_value = .false.
end subroutine

impure elemental subroutine atlas_Trace__final(this)
  use atlas_Trace_c_binding
  class(atlas_Trace), intent(inout) :: this
  if (allocated(this%ptr)) then
    call release_atlas_Trace(this%ptr)
    deallocate(this%ptr)
  endif
  this%return_value = .false.
end subroutine

impure elemental subroutine atlas_Trace__assign(lhs, rhs)
  use atlas_Trace_c_binding
  class(atlas_Trace), intent(inout) :: lhs
#if defined(__NVCOMPILER_MAJOR__) && \
    (__NVCOMPILER_MAJOR__ < 25 || (__NVCOMPILER_MAJOR__ == 25 && __NVCOMPILER_MINOR__ < 9))
  ! NVHPC before 25.9 can bypass host-associated assignment unless RHS is polymorphic.
  ! Required with tested versions 22.11, 23.7, 24.1, 24.5, 24.7, 24.9, 25.1, 25.3, 25.5 and 25.7.
  class(atlas_Trace), intent(in) :: rhs
#else
  type(atlas_Trace), intent(in) :: rhs
#endif
  if (c_associated(lhs%c_ptr(), rhs%c_ptr())) return
  if (allocated(rhs%ptr)) call retain_atlas_Trace(rhs%ptr)
  call lhs%final()
  if (allocated(rhs%ptr)) lhs%ptr = rhs%ptr
end subroutine

function atlas_Trace__c_ptr(this) result(ptr)
  class(atlas_Trace), intent(in) :: this
  type(c_ptr) :: ptr
  ptr = c_null_ptr
  if (allocated(this%ptr)) ptr = this%ptr
end function

!-------------------------------------------------------------------------------

function running( this )
  use atlas_Trace_c_binding
  logical :: running
  class(atlas_Trace) :: this
  if( atlas_Trace__running( this%c_ptr() ) == 0 ) then
    running = .False.
  else
    running = .True.
  endif
end function

!-------------------------------------------------------------------------------

function elapsed( this )
  use, intrinsic :: iso_c_binding, only : c_double
  use atlas_Trace_c_binding
  real(c_double) :: elapsed
  class(atlas_Trace) :: this
  elapsed = atlas_Trace__elapsed( this%c_ptr() )
end function

!-------------------------------------------------------------------------------

subroutine start( this )
  use atlas_Trace_c_binding
  class(atlas_Trace) :: this
  call atlas_Trace__start( this%c_ptr() )
end subroutine

!-------------------------------------------------------------------------------

subroutine stop( this )
  use atlas_Trace_c_binding
  class(atlas_Trace) :: this
  call atlas_Trace__stop( this%c_ptr() )
end subroutine

!-------------------------------------------------------------------------------

subroutine pause( this )
  use atlas_Trace_c_binding
  class(atlas_Trace) :: this
  call atlas_Trace__pause( this%c_ptr() )
end subroutine

!-------------------------------------------------------------------------------

subroutine resume( this )
  use atlas_Trace_c_binding
  class(atlas_Trace) :: this
  call atlas_Trace__resume( this%c_ptr() )
end subroutine

!-------------------------------------------------------------------------------

#if FCKIT_HAVE_FINAL
ATLAS_FINAL subroutine atlas_Trace__final_auto(this)
  type(atlas_Trace), intent(inout) :: this
  if (.not. this%return_value) call this%final()
end subroutine
#endif

end module atlas_Trace_module

