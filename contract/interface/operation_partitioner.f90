!=====================================================================!
! Module for the default partitioner, the minimum cut: the cut that
! makes the time of the slowest processor least, counting its work at
! its rate and its cut entries over its links, within the memory of
! each processor.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_partitioner

  use iso_fortran_env     , only : int64
  use graph_incidence     , only : incidence_graph
  use operation_hardware  , only : hardware
  use operation_lagrangian, only : partitioner

  implicit none

  private
  public :: minimum_cut

  type, extends(partitioner) :: minimum_cut
   contains
     procedure :: owners => minimum_cut_owners
  end type minimum_cut

contains

  !=====================================================================!
  ! The owners at one level: the minimum cut of the problem's structure
  ! onto the parts of the machine.
  !=====================================================================!

  pure subroutine minimum_cut_owners(this, problem, machine, owner)

    class(minimum_cut)    , intent(in)               :: this
    class(incidence_graph), intent(in)               :: problem
    class(hardware)       , intent(in)               :: machine
    integer(int64)        , allocatable, intent(out) :: owner(:)

    error stop 'minimum_cut_owners: its body is not written yet; the interface states only its contract'

  end subroutine minimum_cut_owners

end module operation_partitioner
