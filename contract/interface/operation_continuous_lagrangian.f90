!=====================================================================!
! Module for the continuous Lagrangian: its fields functions of the
! coordinates of Omega, its default minimization Newton by GMRES,
! preconditioned by a solve on the points of Omega.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_lagrangian

  use iso_fortran_env     , only : int64
  use operation_field     , only : manifold, abstract_field
  use operation_storage   , only : storage
  use operation_manifold     , only : continuous_manifold
  use operation_lagrangian   , only : lagrangian, minimizer, partitioner, MULTIPLIERS, DESIGN
  use operation_storage      , only : pattern
  use operation_newton       , only : newton
  use operation_linear_solver, only : gmres, inner_solve, leading_part
  use operation_hardware     , only : images
  use operation_partitioner  , only : minimum_cut
  use graph_incidence        , only : incidence_graph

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
     procedure :: minimize               => continuous_minimize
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

  subroutine continuous_minimize(this, z, M, P)

    class(continuous_lagrangian), intent(in)           :: this
    class(abstract_field)       , intent(inout)        :: z
    class(minimizer)            , intent(in), optional :: M
    class(partitioner)          , intent(in), optional :: P

    type(leading_part)                  :: leading
    type(gmres)                         :: coarse, fine
    type(inner_solve)                   :: inner
    type(newton)                        :: figure
    type(minimum_cut)                   :: cut
    type(images)                        :: machine
    type(pattern)                       :: problem
    class(incidence_graph), allocatable :: share
    integer                             :: a, b

    ! The problem graph, from the blocks, partitioned onto the machine
    do a = MULTIPLIERS, DESIGN
       do b = MULTIPLIERS, DESIGN
          call this % block_entries(z, a, b, problem)
       end do
    end do
    call problem % complete()
    share = cut % partition(problem % graph, machine)

    ! The default figure, built inside out: GMRES on Omega, its inner a
    ! solve on the points of Omega, by GMRES on the leading part
    allocate(coarse % inner, source = leading)
    allocate(inner % inner, source = coarse)
    select type (omega => z % manifold)
    class is (continuous_manifold)
       inner % manifold => omega % points
    end select
    allocate(fine % inner, source = inner)
    allocate(figure % solver, source = fine)

    call figure % minimize(this, z)

  end subroutine continuous_minimize

end module operation_continuous_lagrangian
