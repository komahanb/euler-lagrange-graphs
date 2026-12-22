!=====================================================================!
! Module for the cost of a computation: the operations it performs,
! the bytes it stores, and the exchanges it makes, each of which pays
! a link's latency whatever its size. A cost names no hardware; the
! hardware turns it into seconds (operation_hardware).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_cost

  use iso_fortran_env, only : dp => real64, int64

  implicit none

  private
  public :: cost

  type :: cost
     real(dp)       :: operations = 0.0_dp
     real(dp)       :: bytes      = 0.0_dp
     integer(int64) :: exchanges  = 0
  end type cost

end module operation_cost
