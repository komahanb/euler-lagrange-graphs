!=====================================================================!
! Module for the default partitioner: the cut that leaves the slowest
! processor's time least, its work at its rate and its cut entries
! over its links, within each processor's memory.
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

  subroutine minimum_cut_owners(this, problem, machine, owner)

    class(minimum_cut)         , intent(in)  :: this
    class(incidence_graph)     , intent(in)  :: problem
    class(hardware)            , intent(in)  :: machine
    integer(int64), allocatable, intent(out) :: owner(:)

    error stop

  end subroutine minimum_cut_owners

end module operation_partitioner
