!=====================================================================!
! Module for the linear solvers of a Newton step: H dz = -g, H the
! second partials of a Lagrangian at z. A solver that solves a part
! of the problem by another solver names it inner; inner is
! unallocated at a leaf. Each kind reports its cost on z's share: what
! it computes, its storage by the storage's own cost, and its
! exchanges.
!
! A solver owns its storage, a block in its form. The form of each
! block comes from its expression and memory, by forms, nothing by
! hand: zero when the block has no entries; dense when its entries
! fill it; sparse otherwise; matrix-free, applied by the action of
! the second partials, when its storage does not fit in what the
! blocks before it leave of the capacity of the cost model. L only
! fills the blocks stored.
!
! The kinds are all here, and least_time chooses among them: a new
! kind is added here alone.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_linear_solver

  use iso_fortran_env     , only : dp => real64, int64
  use operation_cost      , only : cost
  use operation_field     , only : abstract_field
  use operation_manifold  , only : continuous_manifold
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

     ! The cost of a solve of L at z, on z's share
     function cost_interface(this, L, z) result(c)
       import :: linear_solver, lagrangian, abstract_field, cost
       class(linear_solver) , intent(in) :: this
       class(lagrangian)    , intent(in) :: L
       class(abstract_field), intent(in) :: z
       type(cost)                        :: c
     end function cost_interface

  end interface

  ! a Krylov iteration on the action of the second partials,
  ! preconditioned by inner when it has one. cost: its iterations of
  ! second_partial, one exchange each, and its Krylov basis, an extent
  ! by iterations dense storage; it stores no block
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

  ! the leading part of the second partials, each block in its form,
  ! solved by inner. cost: its blocks' storage, with its inner's;
  ! without an inner it does not fit
  type, extends(linear_solver) :: leading_part
   contains
     procedure :: solve => leading_part_solve
     procedure :: cost  => leading_part_cost
  end type leading_part

  ! one block eliminated where cost(L, z) is least, the rest solved by
  ! inner. cost: the block's storage in its form and its
  ! factorization, with its inner's; without an inner, or the block
  ! matrix-free, it does not fit
  type, extends(linear_solver) :: elimination
   contains
     procedure :: solve => elimination_solve
     procedure :: cost  => elimination_cost
  end type elimination

  ! every block in its form, factored together; it takes no inner.
  ! cost: the factorization of the stored blocks and their storage;
  ! with a block matrix-free it does not fit
  type, extends(linear_solver) :: direct
   contains
     procedure :: solve => direct_solve
     procedure :: cost  => direct_cost
  end type direct

  ! a sweep over the rows of the second partials, each block in its
  ! form, a matrix-free block by its action; inner, when it has one,
  ! solving each row's block. cost: its sweeps over the nonzeros, and
  ! its blocks' storage
  type, extends(linear_solver) :: gauss_seidel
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
  ! time on the machine and the share z is split by that fits there.
  ! Every kind is first priced alone, a kind that needs an inner not
  ! fitting without one; then every kind with the least so far as its
  ! inner, while a round lowers the least time. inner_solve's inner is
  ! least_time itself on the points, where inner_solve does not fit, so
  ! the descent ends there. Once made, the choice is inner.
  !=====================================================================!

  type, extends(linear_solver) :: least_time
   contains
     procedure :: solve => least_time_solve
     procedure :: cost  => least_time_cost
  end type least_time

contains

  !=====================================================================!
  ! The form of each block of the second partials of L, from its
  ! expression, its entries against its extents, and the capacity of
  ! the machine for z's share: zero, dense, sparse, or matrix-free when
  ! its storage does not fit in what the blocks before it leave. The
  ! storage of each form is allocated, not sized
  !=====================================================================!

  function forms(L, z) result(matrix)

    class(lagrangian)    , intent(in)  :: L
    class(abstract_field), intent(in)  :: z
    type(block_form)     , allocatable :: matrix(:,:)

    type(images)   :: machine
    type(cost)     :: c
    real(dp)       :: memory
    integer(int64) :: entries
    integer        :: a, b

    memory = machine % capacity(z)
    allocate(matrix(MULTIPLIERS:DESIGN, MULTIPLIERS:DESIGN))

    do b = MULTIPLIERS, DESIGN
       do a = MULTIPLIERS, DESIGN

          ! Zero: no entries, no storage
          entries = L % nonzeros(a, b)
          if (entries == 0) cycle

          ! Dense when the entries fill the block, sparse otherwise
          if (entries == L % extent(a) * L % extent(b)) then
             allocate(dense :: matrix(a, b) % matrix)
          else
             allocate(sparse :: matrix(a, b) % matrix)
          end if

          ! Matrix-free when the storage does not fit
          c = matrix(a, b) % matrix % cost(L % extent(a), L % extent(b), entries)
          if (c % bytes > memory) then
             deallocate(matrix(a, b) % matrix)
          else
             memory = memory - c % bytes
          end if

       end do
    end do

  end function forms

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

  function inner_solve_cost(this, L, z) result(c)

    class(inner_solve)    , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    error stop

  end function inner_solve_cost

  function leading_part_solve(this, L, z, g) result(dz)

    class(leading_part)   , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    integer :: a, b

    ! The leading part, each block in its form
    this % matrix = forms(L, z)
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

  function direct_solve(this, L, z, g) result(dz)

    class(direct)         , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(in)    :: z, g
    class(abstract_field), allocatable   :: dz

    ! Every block in its form
    this % matrix = forms(L, z)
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

  recursive function choice(this, L, z) result(chosen)

    class(least_time)    , intent(in)  :: this
    class(lagrangian)    , intent(in)  :: L
    class(abstract_field), intent(in)  :: z
    class(linear_solver) , allocatable :: chosen

    type(images)       :: machine
    type(direct)       :: factored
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
    call consider(factored)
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
       call nest(factored)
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

      t = machine % elapsed(candidate % cost(L, z), z)
      if (t >= least) return

      least = t
      if (allocated(chosen)) deallocate(chosen)
      allocate(chosen, source = candidate)

    end subroutine consider

  end function choice

end module operation_linear_solver
