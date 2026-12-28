!=====================================================================!
! Module for the discrete Lagrangian: the restriction of a continuous
! Lagrangian onto the unisolvent points of its basis. Its fields are
! the coefficients in the nodal basis of those points, and it is the
! continuous Lagrangian at the fields prolonged, L_h(z_h) = L(P z_h).
! So by the chain rule each fact it states is that of the continuous
! one there, restricted back; the statement and both maps are written
! once, in lagrangian.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_discrete_lagrangian

  use iso_fortran_env         , only : dp => real64
  use operation_field         , only : manifold, field
  use operation_matrix        , only : matrix
  use operation_lagrangian    , only : lagrangian, assignment(=)
  use operation_discrete_field, only : discrete_field
  use graph_incidence         , only : incidence_graph

  implicit none

  private
  public :: discrete_lagrangian

  type, extends(lagrangian) :: discrete_lagrangian
   contains
     procedure          :: fields                 => discrete_lagrangian_fields
     procedure          :: partial                => discrete_partial
     procedure          :: second_partial         => discrete_second_partial
     procedure          :: block_entries          => discrete_block_entries
     procedure          :: preconditioner_entries => discrete_preconditioner_entries
     procedure          :: estimate               => discrete_estimate
     procedure          :: structure              => discrete_structure
     procedure, private :: origin                 => discrete_origin   ! the Lagrangian that this one was restricted from
  end type discrete_lagrangian

contains

  !=====================================================================!
  ! The Lagrangian that this one was restricted from: it, prolonged onto
  ! the manifold that its points are on. Each fact that the discrete
  ! Lagrangian states is that of this one.
  !=====================================================================!

  impure function discrete_origin(this) result(problem)

    class(discrete_lagrangian), intent(in)  :: this
    class(lagrangian)         , allocatable :: problem

    select type (lambda => this % lambda)
    class is (discrete_field)
       problem = this % prolongation(lambda % origin % manifold)
    end select

  end function discrete_origin

  !=====================================================================!
  ! The fields of the discrete Lagrangian: those of the continuous
  ! one, restricted.
  !=====================================================================!

  impure function discrete_lagrangian_fields(this) result(solution)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , allocatable :: solution, whole_solution
    class(lagrangian)         , allocatable :: problem

    problem = this % origin()
    allocate(whole_solution, source = problem % fields())
    allocate(solution, source = whole_solution % restriction(this % manifold))

  end function discrete_lagrangian_fields

  !=====================================================================!
  ! The partial of the discrete Lagrangian at the solution, dL/dz.
  !=====================================================================!

  impure function discrete_partial(this, solution) result(gradient)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , intent(in)  :: solution
    class(field)              , allocatable :: gradient, whole_gradient
    class(lagrangian)         , allocatable :: problem

    problem = this % origin()
    allocate(whole_gradient, source = problem % partial(solution % prolongation(problem % manifold)))
    allocate(gradient, source = whole_gradient % restriction(this % manifold))

  end function discrete_partial

  !=====================================================================!
  ! The action of the second partials of the discrete Lagrangian on
  ! direction.
  !=====================================================================!

  impure function discrete_second_partial(this, solution, direction) result(action)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , intent(in)  :: solution, direction
    class(field)              , allocatable :: action, whole_action
    class(lagrangian)         , allocatable :: problem

    problem = this % origin()
    allocate(whole_action, source = problem % second_partial(solution % prolongation(problem % manifold), direction % prolongation(problem % manifold)))
    allocate(action, source = whole_action % restriction(this % manifold))

  end function discrete_second_partial

  !=====================================================================!
  ! The entries of block (row_block, column_block) at the solution,
  ! added into block.
  !=====================================================================!

  impure subroutine discrete_block_entries(this, solution, row_block, column_block, block)

    class(discrete_lagrangian), intent(in)    :: this
    class(field)              , intent(in)    :: solution
    integer                   , intent(in)    :: row_block, column_block
    class(matrix)             , intent(inout) :: block
    class(lagrangian)         , allocatable   :: problem

    problem = this % origin()
    call problem % block_entries(solution % prolongation(problem % manifold), row_block, column_block, block)

  end subroutine discrete_block_entries

  !=====================================================================!
  ! The entries of the leading part of block (row_block, column_block)
  ! at the solution, added into block.
  !=====================================================================!

  impure subroutine discrete_preconditioner_entries(this, solution, row_block, column_block, block)

    class(discrete_lagrangian), intent(in)    :: this
    class(field)              , intent(in)    :: solution
    integer                   , intent(in)    :: row_block, column_block
    class(matrix)             , intent(inout) :: block
    class(lagrangian)         , allocatable   :: problem

    problem = this % origin()
    call problem % preconditioner_entries(solution % prolongation(problem % manifold), row_block, column_block, block)

  end subroutine discrete_preconditioner_entries

  !=====================================================================!
  ! The adjoint estimate of the discretization error of the discrete
  ! Lagrangian in the objective.
  !=====================================================================!

  impure function discrete_estimate(this, solution) result(estimate)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , intent(in)  :: solution
    real(dp)                                :: estimate
    class(lagrangian)         , allocatable :: problem

    problem  = this % origin()
    estimate = problem % estimate(solution % prolongation(problem % manifold))

  end function discrete_estimate

  !=====================================================================!
  ! The structure of the second partials of the discrete Lagrangian,
  ! without values: that of the continuous one, since each of its
  ! numbers is that of one basis function.
  !=====================================================================!

  impure function discrete_structure(this) result(structure)

    class(discrete_lagrangian), intent(in)  :: this
    class(incidence_graph)    , allocatable :: structure
    class(lagrangian)         , allocatable :: problem

    problem = this % origin()
    allocate(structure, source = problem % structure())

  end function discrete_structure

end module operation_discrete_lagrangian
