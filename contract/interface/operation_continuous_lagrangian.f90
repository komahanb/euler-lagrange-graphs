!=====================================================================!
! Module for the continuous Lagrangian: its fields coefficients in the
! family of the basis of Omega.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_lagrangian

  use iso_fortran_env     , only : dp => real64, int64
  use operation_field     , only : manifold, abstract_field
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

  function continuous_restriction(this, omega) result(y)

    class(continuous_lagrangian), intent(in)         :: this
    class(manifold)             , intent(in), target :: omega
    class(abstract_field)       , allocatable        :: y

    error stop

  end function continuous_restriction

  function continuous_prolongation(this, omega) result(y)

    class(continuous_lagrangian), intent(in)         :: this
    class(manifold)             , intent(in), target :: omega
    class(abstract_field)       , allocatable        :: y

    error stop

  end function continuous_prolongation

  function continuous_unknowns(this) result(z)

    class(continuous_lagrangian), intent(in)  :: this
    class(abstract_field)       , allocatable :: z

    error stop

  end function continuous_unknowns

  function continuous_stationarity(this, z) result(g)

    class(continuous_lagrangian), intent(in)  :: this
    class(abstract_field)       , intent(in)  :: z
    class(abstract_field)       , allocatable :: g

    error stop

  end function continuous_stationarity

  function continuous_second_partial(this, z, v) result(Hv)

    class(continuous_lagrangian), intent(in)  :: this
    class(abstract_field)       , intent(in)  :: z, v
    class(abstract_field)       , allocatable :: Hv

    error stop

  end function continuous_second_partial

  subroutine continuous_block_entries(this, z, a, b, matrix)

    class(continuous_lagrangian), intent(in)    :: this
    class(abstract_field)       , intent(in)    :: z
    integer                     , intent(in)    :: a, b
    class(storage)              , intent(inout) :: matrix

    error stop

  end subroutine continuous_block_entries

  subroutine continuous_preconditioner_entries(this, z, a, b, matrix)

    class(continuous_lagrangian), intent(in)    :: this
    class(abstract_field)       , intent(in)    :: z
    integer                     , intent(in)    :: a, b
    class(storage)              , intent(inout) :: matrix

    error stop

  end subroutine continuous_preconditioner_entries

  function continuous_extent(this, a) result(n)

    class(continuous_lagrangian), intent(in) :: this
    integer                     , intent(in) :: a
    integer(int64)                           :: n

    n = 0
    error stop

  end function continuous_extent

  function continuous_nonzeros(this, a, b) result(n)

    class(continuous_lagrangian), intent(in) :: this
    integer                     , intent(in) :: a, b
    integer(int64)                           :: n

    n = 0
    error stop

  end function continuous_nonzeros


  function continuous_estimate(this, z) result(e)

    class(continuous_lagrangian), intent(in) :: this
    class(abstract_field)       , intent(in) :: z
    real(dp)                                 :: e

    e = 0.0_dp
    error stop

  end function continuous_estimate

  function continuous_structure(this) result(g)

    class(continuous_lagrangian), intent(in)  :: this
    class(incidence_graph)      , allocatable :: g

    error stop

  end function continuous_structure

  function continuous_cost(this, part) result(c)

    class(continuous_lagrangian), intent(in) :: this
    integer(int64)              , intent(in) :: part
    type(cost)                               :: c

    error stop

  end function continuous_cost

end module operation_continuous_lagrangian
