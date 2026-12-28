!=====================================================================!
! Module for the cost of a computation, the cost model: the operations
! it performs, the exchanges it makes, each of which pays the latency
! of a link whatever its size, and the bytes that each exchange sends.
! A cost names no hardware; the hardware turns it into seconds
! (operation_hardware). The memory a computation holds is the memory
! model (operation_memory).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_cost

  use iso_fortran_env, only : dp => real64, int64

  implicit none

  private
  public :: cost

  type :: cost
     real(dp)       :: num_operations = 0.0_dp   ! operations it performs
     integer(int64) :: num_exchanges  = 0        ! exchanges it makes, each paying a link's latency
     real(dp)       :: bytes          = 0.0_dp   ! sent by each exchange
  end type cost

end module operation_cost
