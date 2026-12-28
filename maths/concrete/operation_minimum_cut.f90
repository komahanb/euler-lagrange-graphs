!=====================================================================!
! Module for the default partitioner, the minimum cut: the cut that
! makes the time of the slowest processor least, counting its work at
! its rate and its cut entries over its links, within the memory of
! each processor.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_minimum_cut

  use iso_fortran_env     , only : int64
  use graph_incidence     , only : incidence_graph, GRAPH_SIDE_A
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
  ! onto the parts of the machine. On one part nothing is cut.
  !=====================================================================!

  pure subroutine minimum_cut_owners(this, problem, machine, owner)

    class(minimum_cut)    , intent(in)               :: this
    class(incidence_graph), intent(in)               :: problem
    class(hardware)       , intent(in)               :: machine
    integer(int64)        , allocatable, intent(out) :: owner(:)

    if (machine % num_parts() /= 1) error stop 'minimum_cut_owners: the cut onto several parts is not written yet'

    allocate(owner(problem % count(GRAPH_SIDE_A)), source = 1_int64)

  end subroutine minimum_cut_owners

end module operation_minimum_cut
