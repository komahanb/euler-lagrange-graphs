!=====================================================================!
! Module for the linear solvers of a Newton step: H dz = -g, H the
! second partials of a Lagrangian at z. A solver that solves a part
! of the problem by another solver names it inner; inner is
! unallocated at a leaf.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_linear_solver

  use iso_fortran_env     , only : dp => real64, int64
  use operation_cost      , only : cost
  use operation_field     , only : manifold, abstract_field
  use operation_storage   , only : dense, sparse
  use operation_lagrangian, only : lagrangian, MULTIPLIERS, DESIGN

  implicit none

  private
  public :: linear_solver, gmres, inner_solve, leading_part, elimination, dense_direct, gauss_seidel, multigrid

  !=====================================================================!
  ! Type that models a linear solver
  !=====================================================================!

  type, abstract :: linear_solver

     class(linear_solver), allocatable :: inner

   contains

     procedure(solve_interface), deferred :: solve
     procedure(cost_interface) , deferred :: cost

  end type linear_solver

  abstract interface

     function solve_interface(this, L, z, g) result(dz)
       import :: linear_solver, lagrangian, abstract_field
       class(linear_solver) , intent(inout) :: this
       class(lagrangian)    , intent(in)    :: L
       class(abstract_field), intent(in)    :: z, g
       class(abstract_field), allocatable   :: dz
     end function solve_interface

     function cost_interface(this, L) result(c)
       import :: linear_solver, lagrangian, cost
       class(linear_solver), intent(in) :: this
       class(lagrangian)   , intent(in) :: L
       type(cost)                       :: c
     end function cost_interface

  end interface

  ! a Krylov iteration on the action of the second partials, its preconditioner inner
  ! cost: its iterations of second_partial and its Krylov vectors, with its inner
  type, extends(linear_solver) :: gmres
   contains
     procedure :: solve => gmres_solve
     procedure :: cost  => gmres_cost
  end type gmres

  ! the step restricted onto manifold, solved there by inner, prolonged back
  ! cost: its inner's on the coarser manifold, and the two maps
  type, extends(linear_solver) :: inner_solve
     class(manifold), pointer :: manifold => null()
   contains
     procedure :: solve => inner_solve_solve
     procedure :: cost  => inner_solve_cost
  end type inner_solve

  ! the leading part of the second partials, solved by inner
  ! cost: the nonzeros of the leading part, in a sparse storage, with its inner
  type, extends(linear_solver) :: leading_part
     type(sparse) :: matrix
   contains
     procedure :: solve => leading_part_solve
     procedure :: cost  => leading_part_cost
  end type leading_part

  ! one block eliminated where cost(L) is least, the rest solved by inner
  ! cost: the block eliminated, dense, and its inner on the rest
  type, extends(linear_solver) :: elimination
   contains
     procedure :: solve => elimination_solve
     procedure :: cost  => elimination_cost
  end type elimination

  ! every block in one dense matrix, factored
  ! cost: n**3 / 3 operations and 8 n**2 bytes, n the sum of the extents
  type, extends(linear_solver) :: dense_direct
     type(dense) :: matrix
   contains
     procedure :: solve => dense_direct_solve
     procedure :: cost  => dense_direct_cost
  end type dense_direct

  ! a sweep over the rows
  ! cost: its sweeps over the nonzeros, in a sparse storage
  type, extends(linear_solver) :: gauss_seidel
   contains
     procedure :: solve => gauss_seidel_solve
     procedure :: cost  => gauss_seidel_cost
  end type gauss_seidel

  ! a hierarchy of manifolds, the coarsest solved by inner
  ! cost: its levels, the coarsest by inner
  type, extends(linear_solver) :: multigrid
   contains
     procedure :: solve => multigrid_solve
     procedure :: cost  => multigrid_cost
  end type multigrid

contains

  function gmres_solve(this, L, z, g) result(dz)

    class(gmres)          , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    class(abstract_field), allocatable :: v, Hv

    v  = g
    Hv = L % second_partial(z, v)
    error stop

  end function gmres_solve

  function gmres_cost(this, L) result(c)

    class(gmres)          , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    type(cost)                        :: c

    error stop

  end function gmres_cost

  function inner_solve_solve(this, L, z, g) result(dz)

    class(inner_solve)    , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    class(abstract_field), allocatable :: zh, gh, dzh, Lh

    zh = z % restriction(this % manifold)
    gh = g % restriction(this % manifold)
    Lh = L % restriction(this % manifold)

    select type (Lh)
    class is (lagrangian)
       dzh = this % inner % solve(Lh, zh, gh)
    end select

    dz = dzh % prolongation(z % manifold)

  end function inner_solve_solve

  function inner_solve_cost(this, L) result(c)

    class(inner_solve)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    type(cost)                        :: c

    error stop

  end function inner_solve_cost

  function leading_part_solve(this, L, z, g) result(dz)

    class(leading_part)   , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    integer :: a, b

    do a = MULTIPLIERS, DESIGN
       do b = MULTIPLIERS, DESIGN
          call L % preconditioner_entries(z, a, b, this % matrix)
       end do
    end do
    call this % matrix % complete()
    error stop

  end function leading_part_solve

  function leading_part_cost(this, L) result(c)

    class(leading_part)   , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    type(cost)                        :: c

    error stop

  end function leading_part_cost

  function elimination_solve(this, L, z, g) result(dz)

    class(elimination)    , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    error stop

  end function elimination_solve

  function elimination_cost(this, L) result(c)

    class(elimination)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    type(cost)                        :: c

    error stop

  end function elimination_cost

  function dense_direct_solve(this, L, z, g) result(dz)

    class(dense_direct)   , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    integer(int64) :: n
    integer        :: a, b

    n = 0
    do a = MULTIPLIERS, DESIGN
       n = n + L % extent(a)
    end do
    allocate(this % matrix % values(n, n), source = 0.0_dp)

    do a = MULTIPLIERS, DESIGN
       do b = MULTIPLIERS, DESIGN
          call L % block_entries(z, a, b, this % matrix)
       end do
    end do
    call this % matrix % complete()
    error stop

  end function dense_direct_solve

  function dense_direct_cost(this, L) result(c)

    class(dense_direct)   , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    type(cost)                        :: c

    error stop

  end function dense_direct_cost

  function gauss_seidel_solve(this, L, z, g) result(dz)

    class(gauss_seidel)   , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    error stop

  end function gauss_seidel_solve

  function gauss_seidel_cost(this, L) result(c)

    class(gauss_seidel)   , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    type(cost)                        :: c

    error stop

  end function gauss_seidel_cost

  function multigrid_solve(this, L, z, g) result(dz)

    class(multigrid)      , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    error stop

  end function multigrid_solve

  function multigrid_cost(this, L) result(c)

    class(multigrid)      , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    type(cost)                        :: c

    error stop

  end function multigrid_cost

end module operation_linear_solver
