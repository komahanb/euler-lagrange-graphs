!=====================================================================!
! Module for the linear solvers of a Newton step: H dz = -g, H the
! second partials of a Lagrangian at z. A solver that solves a part
! of the problem by another solver names it inner; inner is
! unallocated at a leaf. Each kind reports its cost: what it
! computes, its storage by the storage's own cost, and its exchanges.
! A solver that fills no storage, such as gmres, never fills the
! second partials.
!
! The kinds are all here, and least_time chooses among them: a new
! kind is added here alone.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_linear_solver

  use iso_fortran_env     , only : dp => real64, int64
  use graph_incidence     , only : incidence_graph
  use operation_cost      , only : cost
  use operation_field     , only : abstract_field
  use operation_manifold  , only : continuous_manifold
  use operation_storage   , only : dense, sparse
  use operation_hardware  , only : hardware
  use operation_lagrangian, only : lagrangian, MULTIPLIERS, DESIGN

  implicit none

  private
  public :: linear_solver, gmres, inner_solve, leading_part, elimination, dense_direct, gauss_seidel, multigrid, least_time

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

  ! a Krylov iteration on the action of the second partials,
  ! preconditioned by inner when it has one. cost: its iterations of
  ! second_partial, one exchange each, and its Krylov basis, an extent
  ! by iterations dense storage; nothing filled
  type, extends(linear_solver) :: gmres
   contains
     procedure :: solve => gmres_solve
     procedure :: cost  => gmres_cost
  end type gmres

  ! the step restricted onto the points of L's manifold, solved there
  ! by inner, prolonged back. cost: its inner's on the points, and the
  ! two maps; without an inner, or on a manifold that is its own
  ! points, it does not fit
  type, extends(linear_solver) :: inner_solve
   contains
     procedure :: solve => inner_solve_solve
     procedure :: cost  => inner_solve_cost
  end type inner_solve

  ! the leading part of the second partials, filled into a sparse
  ! storage, solved by inner. cost: the storage's cost of the leading
  ! part's nonzeros, with its inner's; without an inner it does not
  ! fit
  type, extends(linear_solver) :: leading_part
     type(sparse) :: matrix
   contains
     procedure :: solve => leading_part_solve
     procedure :: cost  => leading_part_cost
  end type leading_part

  ! one block eliminated where cost(L) is least, the rest solved by
  ! inner. cost: the dense storage's cost of the block, with its
  ! inner's; without an inner it does not fit
  type, extends(linear_solver) :: elimination
     type(dense) :: matrix
   contains
     procedure :: solve => elimination_solve
     procedure :: cost  => elimination_cost
  end type elimination

  ! every block in one dense matrix, factored; it takes no inner.
  ! cost: n**3 / 3 operations and the dense storage's cost of n by n,
  ! n the sum of the extents
  type, extends(linear_solver) :: dense_direct
     type(dense) :: matrix
   contains
     procedure :: solve => dense_direct_solve
     procedure :: cost  => dense_direct_cost
  end type dense_direct

  ! a sweep over the rows of the second partials, filled into a sparse
  ! storage, inner, when it has one, solving each row's block. cost:
  ! its sweeps over the nonzeros, and the storage's cost
  type, extends(linear_solver) :: gauss_seidel
     type(sparse) :: matrix
   contains
     procedure :: solve => gauss_seidel_solve
     procedure :: cost  => gauss_seidel_cost
  end type gauss_seidel

  ! a hierarchy of manifolds, the coarsest solved by inner. cost: its
  ! levels, with its inner; without an inner it does not fit
  type, extends(linear_solver) :: multigrid
   contains
     procedure :: solve => multigrid_solve
     procedure :: cost  => multigrid_cost
  end type multigrid

  !=====================================================================!
  ! Type that models the default: the kind, with its inner, of least
  ! time on a machine and a share of the problem that fits there. Every
  ! kind is first priced alone, a kind that needs an inner not fitting
  ! without one; then every kind with the least so far as its inner,
  ! while a round lowers the least time. inner_solve's inner is
  ! least_time itself on the points, where inner_solve does not fit, so
  ! the descent ends there. Once made, the choice is inner.
  !=====================================================================!

  type, extends(linear_solver) :: least_time
     class(hardware)       , pointer :: machine => null()
     class(incidence_graph), pointer :: share   => null()
   contains
     procedure :: solve => least_time_solve
     procedure :: cost  => least_time_cost
  end type least_time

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

    select type (omega => L % manifold)
    class is (continuous_manifold)

       zh = z % restriction(omega % points)
       gh = g % restriction(omega % points)
       Lh = L % restriction(omega % points)

       select type (Lh)
       class is (lagrangian)
          dzh = this % inner % solve(Lh, zh, gh)
       end select

       dz = dzh % prolongation(omega)

    class default
       error stop 'inner_solve: the manifold is its own points'
    end select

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

  function least_time_solve(this, L, z, g) result(dz)

    class(least_time)    , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    if (.not. allocated(this % inner)) this % inner = choice(this, L)
    dz = this % inner % solve(L, z, g)

  end function least_time_solve

  function least_time_cost(this, L) result(c)

    class(least_time), intent(in) :: this
    class(lagrangian), intent(in) :: L
    type(cost)                    :: c

    class(linear_solver), allocatable :: chosen

    chosen = choice(this, L)
    c = chosen % cost(L)

  end function least_time_cost

  recursive function choice(this, L) result(chosen)

    class(least_time)   , intent(in)  :: this
    class(lagrangian)   , intent(in)  :: L
    class(linear_solver), allocatable :: chosen

    type(dense_direct) :: direct
    type(gauss_seidel) :: sweep
    type(gmres)        :: krylov
    type(leading_part) :: leading
    type(elimination)  :: eliminated
    type(multigrid)    :: hierarchy
    type(inner_solve)  :: points
    real(dp)           :: least, previous

    ! Every kind alone; a kind that needs an inner does not fit
    ! without one, by its own cost
    least = huge(1.0_dp)
    call consider(direct)
    call consider(sweep)
    call consider(krylov)
    call consider(leading)
    call consider(eliminated)
    call consider(hierarchy)
    allocate(points % inner, source = this)
    call consider(points)

    ! Every kind, its inner the least so far, while a round lowers the
    ! least time
    do
       if (.not. allocated(chosen)) exit
       previous = least
       call nest(direct)
       call nest(sweep)
       call nest(krylov)
       call nest(leading)
       call nest(eliminated)
       call nest(hierarchy)
       if (least >= previous) exit
    end do
    if (.not. allocated(chosen)) error stop 'least_time: no solver fits'

  contains

    ! The kind, its inner the least so far
    subroutine nest(candidate)

      class(linear_solver), intent(inout) :: candidate

      class(linear_solver), allocatable :: inner

      allocate(inner, source = chosen)
      if (allocated(candidate % inner)) deallocate(candidate % inner)
      call move_alloc(inner, candidate % inner)
      call consider(candidate)

    end subroutine nest

    ! The kind, chosen when it fits and is faster than the least so far
    recursive subroutine consider(candidate)

      class(linear_solver), intent(in) :: candidate

      real(dp) :: t

      t = this % machine % elapsed(candidate % cost(L), this % share)
      if (t >= least) return

      least = t
      if (allocated(chosen)) deallocate(chosen)
      allocate(chosen, source = candidate)

    end subroutine consider

  end function choice

end module operation_linear_solver
