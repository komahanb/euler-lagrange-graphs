!=====================================================================!
! Module for the cost of a computation: the operations it performs
! and the bytes it stores. A cost names no hardware; the hardware
! turns it into seconds (operation_hardware).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_cost

  use iso_fortran_env, only : dp => real64

  implicit none

  private
  public :: cost

  type :: cost
     real(dp) :: operations = 0.0_dp
     real(dp) :: bytes      = 0.0_dp
  end type cost

end module operation_cost
