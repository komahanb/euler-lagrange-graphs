!=====================================================================!
! Module for the memory of a computation, the memory model, as
! operation_cost is the cost model. Its demand is the peak of the
! bytes held at once over a solve by each storage, field, halo and
! solver workspace: a peak, not a sum. What is held at once adds; what
! is held in turn takes the larger. Its supply is the capacity of the
! hardware on each part of the share, and hardware % admits compares
! the two (operation_hardware).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_memory

  use iso_fortran_env, only : dp => real64, int64

  implicit none

  private
  public :: memory

  type :: memory
     real(dp)       :: bytes  = 0.0_dp   ! held at the peak, of the whole problem, split by the share
     integer(int64) :: fields = 0        ! fields held at the peak, each with its halo on every part
  end type memory

end module operation_memory
