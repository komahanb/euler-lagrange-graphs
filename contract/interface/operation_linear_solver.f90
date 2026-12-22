!=====================================================================!
! Module for the linear solvers of a Newton step: H dz = -g, H the
! second partials of a Lagrangian at z. A solver that solves a part
! of the problem by another solver names it inner; inner is
! unallocated at a leaf. Each kind reports its cost on z's share, the
! operations it performs and the exchanges it makes, and its demand on
! the memory model, the bytes and fields it holds at its peak, its
! storage by the storage's own demand.
!
! A solver owns its storage, a block in its form, which its cost and
! demand read. forms chooses the forms of all blocks together, nothing
! by hand and no block favoured by its position: a block with no
! entries is zero; each other block is stored, dense when its entries
! fill it and sparse otherwise, or matrix-free, applied by the action
! of the second partials; of every such set, the one of least time
! among those the memory model admits. L only fills the blocks stored.
!
! The kinds are all here, and least_time chooses among them, each in
! its forms: a new kind is added here alone.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_linear_solver

  use iso_fortran_env     , only : dp => real64, int64
  use operation_cost      , only : cost
  use operation_memory    , only : memory
  use operation_field     , only : abstract_field, manifold
  use operation_storage   , only : block_form, dense, sparse
  use operation_hardware  , only : images
  use operation_lagrangian, only : lagrangian, MULTIPLIERS, DESIGN

  implicit none

  private
  public :: linear_solver, gmres, inner_solve, leading_part, elimination, direct, gauss_seidel, multigrid, least_time

  !=====================================================================!
  ! Type that models a linear solver
  !=====================================================================!

  type, abstract :: linear_solver

     class(linear_solver), allocatable :: inner
     type(block_form)    , allocatable :: matrix(:,:)   ! its storage, a block in its form

   contains

     procedure(solve_interface) , deferred :: solve
     procedure(cost_interface)  , deferred :: cost
     procedure(demand_interface), deferred :: demand

  end type linear_solver

  abstract interface

     function solve_interface(this, L, z, g) result(dz)
       import :: linear_solver, lagrangian, abstract_field
       class(linear_solver) , intent(inout) :: this
       class(lagrangian)    , intent(in)    :: L
       class(abstract_field), intent(in)    :: z, g
       class(abstract_field), allocatable   :: dz
     end function solve_interface

     ! The cost of a solve of L at z, on z's share, in its forms
     function cost_interface(this, L, z) result(c)
       import :: linear_solver, lagrangian, abstract_field, cost
       class(linear_solver) , intent(in) :: this
       class(lagrangian)    , intent(in) :: L
       class(abstract_field), intent(in) :: z
       type(cost)                        :: c
     end function cost_interface

     ! The memory a solve of L at z holds at its peak, in its forms
     function demand_interface(this, L, z) result(m)
       import :: linear_solver, lagrangian, abstract_field, memory
       class(linear_solver) , intent(in) :: this
       class(lagrangian)    , intent(in) :: L
       class(abstract_field), intent(in) :: z
       type(memory)                      :: m
     end function demand_interface

  end interface

  ! a Krylov iteration on the action of the second partials,
  ! preconditioned by inner when it has one. cost: its iterations of
  ! second_partial, one exchange each, with its inner's. demand: its
  ! Krylov basis, a field an iteration, with its inner's; it stores no
  ! block
  type, extends(linear_solver) :: gmres
   contains
     procedure :: solve  => gmres_solve
     procedure :: cost   => gmres_cost
     procedure :: demand => gmres_demand
  end type gmres

  ! the step restricted onto the unisolvent points of the basis of L's
  ! manifold, solved there by inner, prolonged back. cost: its inner's
  ! on the unisolvent points, and the two maps. demand: its inner's
  ! there, with the restricted z and g; without an inner, or on a
  ! nodal basis, its own unisolvent points,
  ! its demand is huge
  type, extends(linear_solver) :: inner_solve
   contains
     procedure :: solve  => inner_solve_solve
     procedure :: cost   => inner_solve_cost
     procedure :: demand => inner_solve_demand
  end type inner_solve

  ! the leading part of the second partials, each block in its form,
  ! solved by inner. cost: its fill, with its inner's. demand: its
  ! blocks' storage, with its inner's; without an inner its demand is
  ! huge
  type, extends(linear_solver) :: leading_part
   contains
     procedure :: solve  => leading_part_solve
     procedure :: cost   => leading_part_cost
     procedure :: demand => leading_part_demand
  end type leading_part

  ! one block eliminated where cost(L, z) is least, the rest solved by
  ! inner. cost: the block's factorization, with its inner's. demand:
  ! the block's storage, with its inner's; without an inner, or the
  ! block matrix-free, its demand is huge
  type, extends(linear_solver) :: elimination
   contains
     procedure :: solve  => elimination_solve
     procedure :: cost   => elimination_cost
     procedure :: demand => elimination_demand
  end type elimination

  ! every block in its form, factored together; it takes no inner.
  ! cost: the factorization of its blocks. demand: their storage and
  ! factors; with a block matrix-free its demand is huge
  type, extends(linear_solver) :: direct
   contains
     procedure :: solve  => direct_solve
     procedure :: cost   => direct_cost
     procedure :: demand => direct_demand
  end type direct

  ! a sweep over the rows of the second partials, each block in its
  ! form, a matrix-free block by its action; inner, when it has one,
  ! solving each row's block. cost: its sweeps over the entries, with
  ! its inner's. demand: its blocks' storage, with its inner's
  type, extends(linear_solver) :: gauss_seidel
   contains
     procedure :: solve  => gauss_seidel_solve
     procedure :: cost   => gauss_seidel_cost
     procedure :: demand => gauss_seidel_demand
  end type gauss_seidel

  ! a hierarchy of manifolds, the coarsest solved by inner. cost: its
  ! levels, with its inner's. demand: a field and its residual a
  ! level, with its inner's; without an inner its demand is huge
  type, extends(linear_solver) :: multigrid
   contains
     procedure :: solve  => multigrid_solve
     procedure :: cost   => multigrid_cost
     procedure :: demand => multigrid_demand
  end type multigrid

  !=====================================================================!
  ! Type that models the default: the kind, in its forms and with its
  ! inner, of least time among those the memory model admits on the
  ! share z is split by. Every kind is first priced alone, a kind that
  ! needs an inner not admitted without one; then every kind with the
  ! least so far as its inner, while a round lowers the least time.
  ! inner_solve's inner is least_time itself on the unisolvent points,
  ! where inner_solve is not admitted, so the descent ends there. Once
  ! made, the choice is inner.
  !=====================================================================!

  type, extends(linear_solver) :: least_time
   contains
     procedure :: solve  => least_time_solve
     procedure :: cost   => least_time_cost
     procedure :: demand => least_time_demand
  end type least_time

contains

  !=====================================================================!
  ! The forms of all blocks of solver, chosen together: every set, each
  ! block with entries stored or matrix-free, priced in solver; the set
  ! of least time t among those the memory model admits. No block is
  ! favoured by its position. matrix unallocated and t huge when the
  ! memory model admits none
  !=====================================================================!

  subroutine forms(solver, L, z, t)

    class(linear_solver) , intent(inout) :: solver
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z
    real(dp)             , intent(out)   :: t

    type(images)                  :: machine
    type(block_form), allocatable :: least(:,:)
    integer         , allocatable :: a(:), b(:)
    real(dp)                      :: time
    integer                       :: set, k, i, j

    ! The blocks with entries; a block with none is zero in every set
    allocate(a(0), b(0))
    do j = MULTIPLIERS, DESIGN
       do i = MULTIPLIERS, DESIGN
          if (L % nonzeros(i, j) == 0) cycle
          a = [a, i]
          b = [b, j]
       end do
    end do

    t = huge(1.0_dp)

    do set = 0, 2**size(a) - 1

       ! The set: each block stored when its bit is set, dense when its
       ! entries fill it and sparse otherwise; matrix-free when not
       if (allocated(solver % matrix)) deallocate(solver % matrix)
       allocate(solver % matrix(MULTIPLIERS:DESIGN, MULTIPLIERS:DESIGN))
       do k = 1, size(a)
          if (.not. btest(set, k - 1)) cycle
          if (L % nonzeros(a(k), b(k)) == L % extent(a(k)) * L % extent(b(k))) then
             allocate(dense :: solver % matrix(a(k), b(k)) % matrix)
          else
             allocate(sparse :: solver % matrix(a(k), b(k)) % matrix)
          end if
       end do

       ! Kept when the memory model admits it and it is faster
       if (.not. machine % admits(solver % demand(L, z), z)) cycle
       time = machine % elapsed(solver % cost(L, z), z)
       if (time >= t) cycle
       t     = time
       least = solver % matrix

    end do

    if (allocated(solver % matrix)) deallocate(solver % matrix)
    if (allocated(least)) call move_alloc(least, solver % matrix)

  end subroutine forms

  !=====================================================================!
  ! The stored blocks of the second partials of L at z, each sized and
  ! filled by L
  !=====================================================================!

  subroutine fill(L, z, matrix)

    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z
    type(block_form)     , intent(inout) :: matrix(MULTIPLIERS:, MULTIPLIERS:)

    integer :: a, b

    do b = MULTIPLIERS, DESIGN
       do a = MULTIPLIERS, DESIGN
          if (.not. allocated(matrix(a, b) % matrix)) cycle
          call matrix(a, b) % matrix % reserve(L % extent(a), L % extent(b), L % nonzeros(a, b))
          call L % block_entries(z, a, b, matrix(a, b) % matrix)
          call matrix(a, b) % matrix % complete()
       end do
    end do

  end subroutine fill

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

  function gmres_cost(this, L, z) result(c)

    class(gmres)          , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    error stop

  end function gmres_cost

  function gmres_demand(this, L, z) result(m)

    class(gmres)          , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    error stop

  end function gmres_demand

  function inner_solve_solve(this, L, z, g) result(dz)

    class(inner_solve)   , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    class(manifold)      , allocatable, target :: unisolvent_points
    class(abstract_field), allocatable         :: zh, gh, dzh, Lh

    unisolvent_points = L % manifold % basis % unisolvent_points()
    if (.not. allocated(unisolvent_points)) &
         & error stop 'inner_solve: a nodal basis is its own unisolvent points'

    ! z, g and L restricted onto the unisolvent points of the basis
    zh = z % restriction(unisolvent_points)
    gh = g % restriction(unisolvent_points)
    Lh = L % restriction(unisolvent_points)

    ! Solved there by inner, and prolonged back
    select type (Lh)
    class is (lagrangian)
       dzh = this % inner % solve(Lh, zh, gh)
    end select
    dz = dzh % prolongation(L % manifold)

  end function inner_solve_solve

  function inner_solve_cost(this, L, z) result(c)

    class(inner_solve)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    error stop

  end function inner_solve_cost

  function inner_solve_demand(this, L, z) result(m)

    class(inner_solve)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    error stop

  end function inner_solve_demand

  function leading_part_solve(this, L, z, g) result(dz)

    class(leading_part)   , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    integer :: a, b
    real(dp) :: t

    ! Its forms, when not yet chosen
    if (.not. allocated(this % matrix)) then
       call forms(this, L, z, t)
       if (.not. allocated(this % matrix)) error stop 'leading_part: no forms the memory model admits'
    end if

    ! The leading part, each block stored in its form
    do b = MULTIPLIERS, DESIGN
       do a = MULTIPLIERS, DESIGN
          if (.not. allocated(this % matrix(a, b) % matrix)) cycle
          call this % matrix(a, b) % matrix % reserve(L % extent(a), L % extent(b), L % nonzeros(a, b))
          call L % preconditioner_entries(z, a, b, this % matrix(a, b) % matrix)
          call this % matrix(a, b) % matrix % complete()
       end do
    end do
    error stop

  end function leading_part_solve

  function leading_part_cost(this, L, z) result(c)

    class(leading_part)   , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    error stop

  end function leading_part_cost

  function leading_part_demand(this, L, z) result(m)

    class(leading_part)   , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    error stop

  end function leading_part_demand

  function elimination_solve(this, L, z, g) result(dz)

    class(elimination)    , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    error stop

  end function elimination_solve

  function elimination_cost(this, L, z) result(c)

    class(elimination)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    error stop

  end function elimination_cost

  function elimination_demand(this, L, z) result(m)

    class(elimination)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    error stop

  end function elimination_demand

  function direct_solve(this, L, z, g) result(dz)

    class(direct)         , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    real(dp) :: t

    ! Its forms, when not yet chosen
    if (.not. allocated(this % matrix)) then
       call forms(this, L, z, t)
       if (.not. allocated(this % matrix)) error stop 'direct: no forms the memory model admits'
    end if

    ! Every block stored in its form
    call fill(L, z, this % matrix)
    error stop

  end function direct_solve

  function direct_cost(this, L, z) result(c)

    class(direct)         , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    error stop

  end function direct_cost

  function direct_demand(this, L, z) result(m)

    class(direct)         , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    error stop

  end function direct_demand

  function gauss_seidel_solve(this, L, z, g) result(dz)

    class(gauss_seidel)   , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    error stop

  end function gauss_seidel_solve

  function gauss_seidel_cost(this, L, z) result(c)

    class(gauss_seidel)   , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    error stop

  end function gauss_seidel_cost

  function gauss_seidel_demand(this, L, z) result(m)

    class(gauss_seidel)   , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    error stop

  end function gauss_seidel_demand

  function multigrid_solve(this, L, z, g) result(dz)

    class(multigrid)      , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    error stop

  end function multigrid_solve

  function multigrid_cost(this, L, z) result(c)

    class(multigrid)      , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    error stop

  end function multigrid_cost

  function multigrid_demand(this, L, z) result(m)

    class(multigrid)      , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    error stop

  end function multigrid_demand

  function least_time_solve(this, L, z, g) result(dz)

    class(least_time)    , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    if (.not. allocated(this % inner)) this % inner = choice(this, L, z)
    dz = this % inner % solve(L, z, g)

  end function least_time_solve

  function least_time_cost(this, L, z) result(c)

    class(least_time)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    class(linear_solver), allocatable :: chosen

    chosen = choice(this, L, z)
    c = chosen % cost(L, z)

  end function least_time_cost

  function least_time_demand(this, L, z) result(m)

    class(least_time)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    class(linear_solver), allocatable :: chosen

    chosen = choice(this, L, z)
    m = chosen % demand(L, z)

  end function least_time_demand

  recursive function choice(this, L, z) result(chosen)

    class(least_time)    , intent(in)  :: this
    class(lagrangian)    , intent(in)  :: L
    class(abstract_field), intent(in)  :: z
    class(linear_solver) , allocatable :: chosen

    type(direct)       :: factored
    type(gauss_seidel) :: sweep
    type(gmres)        :: krylov
    type(leading_part) :: leading
    type(elimination)  :: eliminated
    type(multigrid)    :: hierarchy
    type(inner_solve)  :: inner
    real(dp)           :: least, previous

    ! Every kind alone; a kind that needs an inner is not admitted
    ! without one, by its own demand
    least = huge(1.0_dp)
    call consider(factored)
    call consider(sweep)
    call consider(krylov)
    call consider(leading)
    call consider(eliminated)
    call consider(hierarchy)
    allocate(inner % inner, source = this)
    call consider(inner)

    ! Every kind, its inner the least so far, while a round lowers the
    ! least time
    do
       if (.not. allocated(chosen)) exit
       previous = least
       call nest(factored)
       call nest(sweep)
       call nest(krylov)
       call nest(leading)
       call nest(eliminated)
       call nest(hierarchy)
       if (least >= previous) exit
    end do
    if (.not. allocated(chosen)) error stop 'least_time: the memory model admits no solver'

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

    ! The kind in its forms, chosen when it is faster than the least so
    ! far
    recursive subroutine consider(candidate)

      class(linear_solver), intent(in) :: candidate

      class(linear_solver), allocatable :: trial
      real(dp)                          :: t

      allocate(trial, source = candidate)
      call forms(trial, L, z, t)
      if (t >= least) return

      least = t
      call move_alloc(trial, chosen)

    end subroutine consider

  end function choice

end module operation_linear_solver
