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
  use operation_storage   , only : storage
  use operation_lagrangian, only : lagrangian
  use graph_incidence     , only : incidence_graph
  use operation_cost      , only : cost

  implicit none

  private
  public :: discrete_lagrangian

  type, extends(lagrangian) :: discrete_lagrangian
   contains
     procedure :: restriction            => discrete_restriction
     procedure :: prolongation           => discrete_prolongation
     procedure :: unknowns               => discrete_unknowns
     procedure :: stationarity           => discrete_stationarity
     procedure :: second_partial         => discrete_second_partial
     procedure :: block_entries          => discrete_block_entries
     procedure :: preconditioner_entries => discrete_preconditioner_entries
     procedure :: extent                 => discrete_extent
     procedure :: nonzeros               => discrete_nonzeros
     procedure :: estimate               => discrete_estimate
     procedure :: structure              => discrete_structure
     procedure :: cost                   => discrete_cost
  end type discrete_lagrangian

contains

  !=====================================================================!
  ! Restricts the discrete Lagrangian onto omega.
  !=====================================================================!

  pure function discrete_restriction(this, omega) result(mapped)

    class(discrete_lagrangian), intent(in)         :: this
    class(manifold)           , intent(in), target :: omega
    class(field)              , allocatable        :: mapped

    error stop 'discrete_restriction: its body is not written yet; the interface states only its contract'

  end function discrete_restriction

  !=====================================================================!
  ! Prolongs the discrete Lagrangian onto omega.
  !=====================================================================!

  pure function discrete_prolongation(this, omega) result(mapped)

    class(discrete_lagrangian), intent(in)         :: this
    class(manifold)           , intent(in), target :: omega
    class(field)              , allocatable        :: mapped

    error stop 'discrete_prolongation: its body is not written yet; the interface states only its contract'

  end function discrete_prolongation

  !=====================================================================!
  ! The unknowns of the discrete Lagrangian, deduced from its statement.
  !=====================================================================!

  pure function discrete_unknowns(this) result(z)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , allocatable :: z

    error stop 'discrete_unknowns: its body is not written yet; the interface states only its contract'

  end function discrete_unknowns

  !=====================================================================!
  ! The stationarity of the discrete Lagrangian at z.
  !=====================================================================!

  pure function discrete_stationarity(this, z) result(g)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , intent(in)  :: z
    class(field)              , allocatable :: g

    error stop 'discrete_stationarity: its body is not written yet; the interface states only its contract'

  end function discrete_stationarity

  !=====================================================================!
  ! The action of the second partials of the discrete Lagrangian on v.
  !=====================================================================!

  pure function discrete_second_partial(this, z, v) result(Hv)

    class(discrete_lagrangian), intent(in)  :: this
    class(field)              , intent(in)  :: z, v
    class(field)              , allocatable :: Hv

    error stop 'discrete_second_partial: its body is not written yet; the interface states only its contract'

  end function discrete_second_partial

  !=====================================================================!
  ! The entries of block (a, b) at z, added into matrix.
  !=====================================================================!

  pure subroutine discrete_block_entries(this, z, a, b, matrix)

    class(discrete_lagrangian), intent(in)    :: this
    class(field)              , intent(in)    :: z
    integer                   , intent(in)    :: a, b
    class(storage)            , intent(inout) :: matrix

    error stop 'discrete_block_entries: its body is not written yet; the interface states only its contract'

  end subroutine discrete_block_entries

  !=====================================================================!
  ! The entries of the leading part of block (a, b) at z, added into
  ! matrix.
  !=====================================================================!

  pure subroutine discrete_preconditioner_entries(this, z, a, b, matrix)

    class(discrete_lagrangian), intent(in)    :: this
    class(field)              , intent(in)    :: z
    integer                   , intent(in)    :: a, b
    class(storage)            , intent(inout) :: matrix

    error stop 'discrete_preconditioner_entries: its body is not written yet; the interface states only its contract'

  end subroutine discrete_preconditioner_entries

  !=====================================================================!
  ! The number of unknowns in block a.
  !=====================================================================!

  pure function discrete_extent(this, a) result(num_unknowns)

    class(discrete_lagrangian), intent(in) :: this
    integer                   , intent(in) :: a
    integer(int64)                         :: num_unknowns

    num_unknowns = 0

    error stop 'discrete_extent: its body is not written yet; the interface states only its contract'

  end function discrete_extent

  !=====================================================================!
  ! The number of entries in block (a, b).
  !=====================================================================!

  pure function discrete_nonzeros(this, a, b) result(num_entries)

    class(discrete_lagrangian), intent(in) :: this
    integer                   , intent(in) :: a, b
    integer(int64)                         :: num_entries

    num_entries = 0

    error stop 'discrete_nonzeros: its body is not written yet; the interface states only its contract'

  end function discrete_nonzeros

  !=====================================================================!
  ! The adjoint estimate of the discretization error of the discrete
  ! Lagrangian in the objective.
  !=====================================================================!

  pure function discrete_estimate(this, z) result(estimate)

    class(discrete_lagrangian), intent(in) :: this
    class(field)              , intent(in) :: z
    real(dp)                               :: estimate

    estimate = 0.0_dp

    error stop 'discrete_estimate: its body is not written yet; the interface states only its contract'

  end function discrete_estimate

  !=====================================================================!
  ! The structure of the second partials of the discrete Lagrangian,
  ! without values.
  !=====================================================================!

  pure function discrete_structure(this) result(structure)

    class(discrete_lagrangian), intent(in)  :: this
    class(incidence_graph)    , allocatable :: structure

    error stop 'discrete_structure: its body is not written yet; the interface states only its contract'

  end function discrete_structure

  !=====================================================================!
  ! The cost of one exchange of the halo of the discrete Lagrangian on a
  ! part.
  !=====================================================================!

  pure function discrete_cost(this, part) result(expense)

    class(discrete_lagrangian), intent(in) :: this
    integer(int64)            , intent(in) :: part
    type(cost)                             :: expense

    error stop 'discrete_cost: its body is not written yet; the interface states only its contract'

  end function discrete_cost

end module operation_discrete_lagrangian
