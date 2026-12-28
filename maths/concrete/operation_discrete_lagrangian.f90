!=====================================================================!
! Module for the discrete Lagrangian: the restriction of a continuous
! Lagrangian onto the unisolvent points of its basis. Its fields are
! coefficients in the nodal basis of those points.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_discrete_lagrangian

  use iso_fortran_env     , only : dp => real64, int64
  use operation_field     , only : manifold, field
  use operation_matrix    , only : matrix
  use operation_lagrangian, only : lagrangian
  use graph_incidence     , only : incidence_graph

  implicit none

  private
  public :: discrete_lagrangian

  type, extends(lagrangian) :: discrete_lagrangian
   contains
     procedure :: restriction            => discrete_restriction
     procedure :: prolongation           => discrete_prolongation
     procedure :: unknowns               => discrete_unknowns
     procedure :: partial                => discrete_partial
     procedure :: second_partial         => discrete_second_partial
     procedure :: block_entries          => discrete_block_entries
     procedure :: preconditioner_entries => discrete_preconditioner_entries
     procedure :: estimate               => discrete_estimate
     procedure :: structure              => discrete_structure
  end type discrete_lagrangian

contains

  !=====================================================================!
  ! Restricts the discrete Lagrangian onto omega.
  !=====================================================================!

  impure function discrete_restriction(this, omega) result(mapped)

    class(discrete_lagrangian), intent(in)         :: this
    class(manifold)           , intent(in), target :: omega
    class(field)              , allocatable        :: mapped

    error stop 'discrete_restriction: its body is not written yet; the interface states only its contract'

  end function discrete_restriction

  !=====================================================================!
  ! Prolongs the discrete Lagrangian onto omega.
  !=====================================================================!

  impure function discrete_prolongation(this, omega) result(mapped)

    class(discrete_lagrangian), intent(in)         :: this
    class(manifold)           , intent(in), target :: omega
    class(field)              , allocatable        :: mapped

    error stop 'discrete_prolongation: its body is not written yet; the interface states only its contract'

  end function discrete_prolongation

  !=====================================================================!
  ! The unknowns of the discrete Lagrangian, deduced from its statement.
  !=====================================================================!

  impure function discrete_unknowns(this) result(solution)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , allocatable :: solution

    error stop 'discrete_unknowns: its body is not written yet; the interface states only its contract'

  end function discrete_unknowns

  !=====================================================================!
  ! The partial of the discrete Lagrangian at the solution, dL/dz.
  !=====================================================================!

  impure function discrete_partial(this, solution) result(gradient)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , intent(in)  :: solution
    class(field)              , allocatable :: gradient

    error stop 'discrete_partial: its body is not written yet; the interface states only its contract'

  end function discrete_partial

  !=====================================================================!
  ! The action of the second partials of the discrete Lagrangian on v.
  !=====================================================================!

  impure function discrete_second_partial(this, solution, direction) result(action)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , intent(in)  :: solution, direction
    class(field)              , allocatable :: action

    error stop 'discrete_second_partial: its body is not written yet; the interface states only its contract'

  end function discrete_second_partial

  !=====================================================================!
  ! The entries of block (row_block, column_block) at the solution,
  ! added into block.
  !=====================================================================!

  pure subroutine discrete_block_entries(this, solution, row_block, column_block, block)

    class(discrete_lagrangian), intent(in)    :: this
    class(field)              , intent(in)    :: solution
    integer                   , intent(in)    :: row_block, column_block
    class(matrix)             , intent(inout) :: block

    error stop 'discrete_block_entries: its body is not written yet; the interface states only its contract'

  end subroutine discrete_block_entries

  !=====================================================================!
  ! The entries of the leading part of block (row_block, column_block)
  ! at the solution, added into matrix.
  !=====================================================================!

  pure subroutine discrete_preconditioner_entries(this, solution, row_block, column_block, block)

    class(discrete_lagrangian), intent(in)    :: this
    class(field)              , intent(in)    :: solution
    integer                   , intent(in)    :: row_block, column_block
    class(matrix)             , intent(inout) :: block

    error stop 'discrete_preconditioner_entries: its body is not written yet; the interface states only its contract'

  end subroutine discrete_preconditioner_entries

  !=====================================================================!
  ! The adjoint estimate of the discretization error of the discrete
  ! Lagrangian in the objective.
  !=====================================================================!

  pure function discrete_estimate(this, solution) result(estimate)

    class(discrete_lagrangian), intent(in) :: this
    class(field)              , intent(in) :: solution
    real(dp)                               :: estimate

    estimate = 0.0_dp

    error stop 'discrete_estimate: its body is not written yet; the interface states only its contract'

  end function discrete_estimate

  !=====================================================================!
  ! The structure of the second partials of the discrete Lagrangian,
  ! without values.
  !=====================================================================!

  impure function discrete_structure(this) result(structure)

    class(discrete_lagrangian), intent(in)  :: this
    class(incidence_graph)    , allocatable :: structure

    error stop 'discrete_structure: its body is not written yet; the interface states only its contract'

  end function discrete_structure

end module operation_discrete_lagrangian
