!=====================================================================!
! Module for the continuous Lagrangian: its fields are coefficients in
! the family of the basis of Omega.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_lagrangian

  use iso_fortran_env     , only : dp => real64, int64
  use operation_field     , only : manifold, field
  use operation_storage   , only : storage
  use operation_lagrangian, only : lagrangian
  use graph_incidence     , only : incidence_graph
  use operation_cost      , only : cost

  implicit none

  private
  public :: continuous_lagrangian

  type, extends(lagrangian) :: continuous_lagrangian
   contains
     procedure :: restriction            => continuous_restriction
     procedure :: prolongation           => continuous_prolongation
     procedure :: unknowns               => continuous_unknowns
     procedure :: stationarity           => continuous_stationarity
     procedure :: second_partial         => continuous_second_partial
     procedure :: block_entries          => continuous_block_entries
     procedure :: preconditioner_entries => continuous_preconditioner_entries
     procedure :: extent                 => continuous_extent
     procedure :: nonzeros               => continuous_nonzeros
     procedure :: estimate               => continuous_estimate
     procedure :: structure              => continuous_structure
     procedure :: cost                   => continuous_cost
  end type continuous_lagrangian

contains

  !=====================================================================!
  ! Restricts the continuous Lagrangian onto omega.
  !=====================================================================!

  pure function continuous_restriction(this, omega) result(mapped)

    class(continuous_lagrangian), intent(in)         :: this
    class(manifold)             , intent(in), target :: omega
    class(field)                , allocatable        :: mapped

    error stop 'continuous_restriction: its body is not written yet; the interface states only its contract'

  end function continuous_restriction

  !=====================================================================!
  ! Prolongs the continuous Lagrangian onto omega.
  !=====================================================================!

  pure function continuous_prolongation(this, omega) result(mapped)

    class(continuous_lagrangian), intent(in)         :: this
    class(manifold)             , intent(in), target :: omega
    class(field)                , allocatable        :: mapped

    error stop 'continuous_prolongation: its body is not written yet; the interface states only its contract'

  end function continuous_prolongation

  !=====================================================================!
  ! The unknowns of the continuous Lagrangian, deduced from its
  ! statement.
  !=====================================================================!

  pure function continuous_unknowns(this) result(z)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , allocatable :: z

    error stop 'continuous_unknowns: its body is not written yet; the interface states only its contract'

  end function continuous_unknowns

  !=====================================================================!
  ! The stationarity of the continuous Lagrangian at z.
  !=====================================================================!

  pure function continuous_stationarity(this, z) result(g)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: z
    class(field)                , allocatable :: g

    error stop 'continuous_stationarity: its body is not written yet; the interface states only its contract'

  end function continuous_stationarity

  !=====================================================================!
  ! The action of the second partials of the continuous Lagrangian on v.
  !=====================================================================!

  pure function continuous_second_partial(this, z, v) result(Hv)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: z, v
    class(field)                , allocatable :: Hv

    error stop 'continuous_second_partial: its body is not written yet; the interface states only its contract'

  end function continuous_second_partial

  !=====================================================================!
  ! The entries of block (a, b) at z, added into matrix.
  !=====================================================================!

  pure subroutine continuous_block_entries(this, z, a, b, matrix)

    class(continuous_lagrangian), intent(in)    :: this
    class(field)                , intent(in)    :: z
    integer                     , intent(in)    :: a, b
    class(storage)              , intent(inout) :: matrix

    error stop 'continuous_block_entries: its body is not written yet; the interface states only its contract'

  end subroutine continuous_block_entries

  !=====================================================================!
  ! The entries of the leading part of block (a, b) at z, added into
  ! matrix.
  !=====================================================================!

  pure subroutine continuous_preconditioner_entries(this, z, a, b, matrix)

    class(continuous_lagrangian), intent(in)    :: this
    class(field)                , intent(in)    :: z
    integer                     , intent(in)    :: a, b
    class(storage)              , intent(inout) :: matrix

    error stop 'continuous_preconditioner_entries: its body is not written yet; the interface states only its contract'

  end subroutine continuous_preconditioner_entries

  !=====================================================================!
  ! The number of unknowns in block a.
  !=====================================================================!

  pure function continuous_extent(this, a) result(num_unknowns)

    class(continuous_lagrangian), intent(in) :: this
    integer                     , intent(in) :: a
    integer(int64)                           :: num_unknowns

    num_unknowns = 0

    error stop 'continuous_extent: its body is not written yet; the interface states only its contract'

  end function continuous_extent

  !=====================================================================!
  ! The number of entries in block (a, b).
  !=====================================================================!

  pure function continuous_nonzeros(this, a, b) result(num_entries)

    class(continuous_lagrangian), intent(in) :: this
    integer                     , intent(in) :: a, b
    integer(int64)                           :: num_entries

    num_entries = 0

    error stop 'continuous_nonzeros: its body is not written yet; the interface states only its contract'

  end function continuous_nonzeros

  !=====================================================================!
  ! The adjoint estimate of the discretization error of the continuous
  ! Lagrangian in the objective.
  !=====================================================================!

  pure function continuous_estimate(this, z) result(estimate)

    class(continuous_lagrangian), intent(in) :: this
    class(field)                , intent(in) :: z
    real(dp)                                 :: estimate

    estimate = 0.0_dp

    error stop 'continuous_estimate: its body is not written yet; the interface states only its contract'

  end function continuous_estimate

  !=====================================================================!
  ! The structure of the second partials of the continuous Lagrangian,
  ! without values.
  !=====================================================================!

  pure function continuous_structure(this) result(structure)

    class(continuous_lagrangian), intent(in)  :: this
    class(incidence_graph)      , allocatable :: structure

    error stop 'continuous_structure: its body is not written yet; the interface states only its contract'

  end function continuous_structure

  !=====================================================================!
  ! The cost of one exchange of the halo of the continuous Lagrangian on
  ! a part.
  !=====================================================================!

  pure function continuous_cost(this, part) result(expense)

    class(continuous_lagrangian), intent(in) :: this
    integer(int64)              , intent(in) :: part
    type(cost)                               :: expense

    error stop 'continuous_cost: its body is not written yet; the interface states only its contract'

  end function continuous_cost

end module operation_continuous_lagrangian
