!=====================================================================!
! Module for the memory of a computation, the memory model, as
! operation_cost is the cost model. Its demand is the peak of the bytes
! held over a solve by every storage, field, halo and solver workspace:
! a peak, not a sum. What is held at the same time adds up; what is
! held in turn takes the larger. A field is counted, not sized: the
! memory model reads its values and its halo from the share, whose
! side-A members number every unknown field's values from the basis of
! its own manifold. Its supply is the capacity of the hardware on each
! part of the share, and hardware % admits compares the two
! (operation_hardware).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_memory

  use iso_fortran_env, only : dp => real64, int64

  implicit none

  private
  public :: memory

  type :: memory
     real(dp)       :: bytes      = 0.0_dp   ! storages and workspace at the peak, whole problem
     integer(int64) :: num_fields = 0        ! fields at the peak, each with its values and halo
  end type memory

end module operation_memory
