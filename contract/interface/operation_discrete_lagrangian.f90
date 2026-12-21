!=====================================================================!
! Module for the discrete Lagrangian: the restriction of a continuous
! Lagrangian onto the points of a mesh.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_discrete_lagrangian

  use iso_fortran_env     , only : int64
  use operation_field     , only : manifold, abstract_field
  use operation_storage   , only : storage
  use operation_lagrangian, only : lagrangian, minimizer, partitioner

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
     procedure :: minimize               => discrete_minimize
  end type discrete_lagrangian

contains

  function discrete_restriction(this, omega) result(y)

    class(discrete_lagrangian), intent(in)         :: this
    class(manifold)           , intent(in), target :: omega
    class(abstract_field)     , allocatable        :: y

    error stop

  end function discrete_restriction

  function discrete_prolongation(this, omega) result(y)

    class(discrete_lagrangian), intent(in)         :: this
    class(manifold)           , intent(in), target :: omega
    class(abstract_field)     , allocatable        :: y

    error stop

  end function discrete_prolongation

  function discrete_unknowns(this) result(z)

    class(discrete_lagrangian), intent(in)  :: this
    class(abstract_field)     , allocatable :: z

    error stop

  end function discrete_unknowns

  function discrete_stationarity(this, z) result(g)

    class(discrete_lagrangian), intent(in)  :: this
    class(abstract_field)     , intent(in)  :: z
    class(abstract_field)     , allocatable :: g

    error stop

  end function discrete_stationarity

  function discrete_second_partial(this, z, v) result(Hv)

    class(discrete_lagrangian), intent(in)  :: this
    class(abstract_field)     , intent(in)  :: z, v
    class(abstract_field)     , allocatable :: Hv

    error stop

  end function discrete_second_partial

  subroutine discrete_block_entries(this, z, a, b, matrix)

    class(discrete_lagrangian), intent(in)    :: this
    class(abstract_field)     , intent(in)    :: z
    integer                   , intent(in)    :: a, b
    class(storage)            , intent(inout) :: matrix

    error stop

  end subroutine discrete_block_entries

  subroutine discrete_preconditioner_entries(this, z, a, b, matrix)

    class(discrete_lagrangian), intent(in)    :: this
    class(abstract_field)     , intent(in)    :: z
    integer                   , intent(in)    :: a, b
    class(storage)            , intent(inout) :: matrix

    error stop

  end subroutine discrete_preconditioner_entries

  function discrete_extent(this, a) result(n)

    class(discrete_lagrangian), intent(in) :: this
    integer                   , intent(in) :: a
    integer(int64)                         :: n

    n = 0
    error stop

  end function discrete_extent

  function discrete_nonzeros(this, a, b) result(n)

    class(discrete_lagrangian), intent(in) :: this
    integer                   , intent(in) :: a, b
    integer(int64)                         :: n

    n = 0
    error stop

  end function discrete_nonzeros

  subroutine discrete_minimize(this, z, M, P)

    class(discrete_lagrangian), intent(in)           :: this
    class(abstract_field)     , intent(inout)        :: z
    class(minimizer)          , intent(in), optional :: M
    class(partitioner)        , intent(in), optional :: P

    error stop

  end subroutine discrete_minimize

end module operation_discrete_lagrangian
