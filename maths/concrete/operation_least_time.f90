!=====================================================================!
! Module for the kinds of linear solver (operation_linear_solver), and
! for least_time, the default, which chooses among them.
!
! A solver owns its matrix, one block in its form for each block,
! which its cost and demand read. forms chooses the forms of all blocks
! together, with nothing set by hand and no block favoured by its
! position. A block with no entries is zero. Every other block is
! either filled, dense when its entries fill it and sparse otherwise,
! or matrix-free, applied through the action of the second partials. Of
! all such sets, forms takes the one of least time among those the
! memory model admits. L fills only the blocks that are not matrix-free.
!
! All kinds are here, and least_time chooses among them, each in its
! forms: a new kind is added in this module alone.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_least_time

  use iso_fortran_env           , only : dp => real64, int64
  use graph_incidence           , only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B
  use operation_cost            , only : cost
  use operation_memory          , only : memory
  use operation_field           , only : field, manifold
  use operation_matrix          , only : matrix_block, matrix
  use operation_dense           , only : dense
  use operation_sparse          , only : sparse
  use operation_sparse_matrix   , only : sparse_matrix
  use operation_continuous_field, only : continuous_field
  use operation_machine         , only : machine
  use operation_lagrangian      , only : lagrangian, MULTIPLIERS, DESIGN, entries_interface
  use operation_linear_solver   , only : linear_solver

  implicit none

  private
  public :: gmres, inner_solve, leading_part, elimination, direct, gauss_seidel, multigrid, least_time

  ! Type that models GMRES: a Krylov iteration on the action of the
  ! second partials, preconditioned by inner when it has one. Its cost
  ! is its iterations of second_partial, one exchange each, plus its
  ! inner's. Its demand is its Krylov basis, one field for each
  ! iteration, plus its inner's; it holds no block.
  type, extends(linear_solver) :: gmres
   contains
     procedure :: solve  => gmres_solve
     procedure :: cost   => gmres_cost
     procedure :: demand => gmres_demand
  end type gmres

  ! Type that models a solve on the unisolvent points: the step is
  ! restricted onto the unisolvent points of the basis of L's manifold,
  ! solved there by inner, and prolonged back. Its cost is its inner's
  ! on the unisolvent points plus the two maps. Its demand is its
  ! inner's there, plus the restricted solution and g. Without an
  ! inner, or on a nodal basis, which is its own unisolvent points, its
  ! demand is huge.
  type, extends(linear_solver) :: inner_solve
   contains
     procedure :: solve  => inner_solve_solve
     procedure :: cost   => inner_solve_cost
     procedure :: demand => inner_solve_demand
  end type inner_solve

  ! Type that models a solve of the leading part of the second partials,
  ! each block in its form, by inner. Its cost is its fill plus its
  ! inner's. Its demand is that of its blocks plus its inner's;
  ! without an inner, its demand is huge.
  type, extends(linear_solver) :: leading_part
   contains
     procedure :: solve  => leading_part_solve
     procedure :: cost   => leading_part_cost
     procedure :: demand => leading_part_demand
  end type leading_part

  ! Type that models block elimination: the block where cost(L,
  ! solution) is least is eliminated, and the rest is solved by inner.
  ! Its cost is the factorization of that block plus its inner's. Its
  ! demand is the demand of the block plus its inner's; without an
  ! inner, or with the block matrix-free, its demand is huge.
  type, extends(linear_solver) :: elimination
   contains
     procedure :: solve  => elimination_solve
     procedure :: cost   => elimination_cost
     procedure :: demand => elimination_demand
  end type elimination

  ! Type that models a direct solve: every block in its form, factored
  ! together; it takes no inner. Its cost is the factorization of its
  ! blocks. Its demand is their bytes and factors; with any block
  ! matrix-free, its demand is huge.
  type, extends(linear_solver) :: direct
   contains
     procedure :: solve  => direct_solve
     procedure :: cost   => direct_cost
     procedure :: demand => direct_demand
  end type direct

  ! Type that models Gauss-Seidel: sweeps over the rows of the second
  ! partials, each block in its form, a matrix-free block through its
  ! action; inner, when present, solves the block of each row. Its cost
  ! is its sweeps over the entries plus its inner's. Its demand is the
  ! demand of its blocks plus its inner's.
  type, extends(linear_solver) :: gauss_seidel
   contains
     procedure :: solve  => gauss_seidel_solve
     procedure :: cost   => gauss_seidel_cost
     procedure :: demand => gauss_seidel_demand
  end type gauss_seidel

  ! Type that models multigrid: a hierarchy of manifolds, the coarsest
  ! solved by inner. Its cost is its levels plus its inner's. Its demand
  ! is a field and its residual on each level, plus its inner's; without
  ! an inner, its demand is huge.
  type, extends(linear_solver) :: multigrid
   contains
     procedure :: solve  => multigrid_solve
     procedure :: cost   => multigrid_cost
     procedure :: demand => multigrid_demand
  end type multigrid

  !=====================================================================!
  ! Type that models the default solver: of all kinds, each in its
  ! forms and with its inner, the one of least time among those the
  ! memory model admits on the share that the solution is split by.
  ! First each kind is timed alone; a kind that needs an inner is not
  ! admitted without one. Then each kind is tried with the least so far
  ! as its inner, while a round lowers the least time. The inner of
  ! inner_solve is least_time itself on the unisolvent points, where
  ! inner_solve is not admitted, so the descent ends there. The choice
  ! is made once, by whichever of solve, cost and demand is called
  ! first, and kept as its inner for as long as least_time lives: one
  ! basis, since minimize makes its minimizer again on every basis.
  !=====================================================================!

  type, extends(linear_solver) :: least_time
   contains
     procedure :: solve  => least_time_solve
     procedure :: cost   => least_time_cost
     procedure :: demand => least_time_demand
  end type least_time

contains

  !=====================================================================!
  ! The forms of all blocks of solver, chosen together. Every set, each
  ! block with entries either filled or matrix-free, is timed in solver,
  ! and the set of least time, seconds, among those the memory model
  ! admits is taken. No block is favoured by its position. If the memory
  ! model admits no set, solver % matrix is unallocated and seconds is
  ! huge. This choice replaces master's operator_form, with its dense,
  ! sparse and matrix-free kinds in operation_newton.
  !=====================================================================!

  impure subroutine forms(solver, L, solution, seconds)

    class(linear_solver)  , intent(inout) :: solver
    class(lagrangian)     , intent(in)    :: L
    class(field)          , intent(in)    :: solution
    real(dp)              , intent(out)   :: seconds
    type(machine)                         :: hardware
    type(matrix_block)    , allocatable   :: fastest(:,:)
    class(incidence_graph), allocatable   :: structure
    integer               , allocatable   :: rows(:), columns(:)
    real(dp)                              :: time
    integer                               :: set, block, row, column

    ! The blocks with entries, read from the structure; a block with
    ! none is zero in every set
    structure = L % structure()
    allocate(rows(0), columns(0))

    scan_columns: do column = MULTIPLIERS, DESIGN
       scan_rows: do row = MULTIPLIERS, DESIGN

          if (nonzeros(structure, row, column) == 0) cycle

          rows    = [rows, row]
          columns = [columns, column]

       end do scan_rows
    end do scan_columns

    seconds = huge(1.0_dp)

    sets: do set = 0, 2**size(rows) - 1

       ! The set: each block filled when its bit is set, dense when its
       ! entries fill it and sparse otherwise, and matrix-free when its
       ! bit is clear
       if (allocated(solver % matrix)) deallocate(solver % matrix)

       allocate(solver % matrix(MULTIPLIERS:DESIGN, MULTIPLIERS:DESIGN))

       blocks: do block = 1, size(rows)

          if (.not. btest(set, block - 1)) cycle

          choose_form: if (nonzeros(structure, rows(block), columns(block)) == extent(structure, rows(block)) * extent(structure, columns(block))) then
             allocate(dense :: solver % matrix(rows(block), columns(block)) % matrix)
          else
             allocate(sparse :: solver % matrix(rows(block), columns(block)) % matrix)
          end if choose_form

       end do blocks

       ! Take the set when the memory model admits it and it is faster
       if (.not. hardware % admits(solver % demand(L, solution), solution)) cycle

       time = hardware % elapsed(solver % cost(L, solution), solution)

       if (time >= seconds) cycle

       seconds = time
       fastest = solver % matrix

    end do sets

    if (allocated(solver % matrix)) deallocate(solver % matrix)
    if (allocated(fastest)) call move_alloc(fastest, solver % matrix)

  end subroutine forms

  !=====================================================================!
  ! The filled blocks of L at the solution, each reserved from the
  ! structure, filled by L with entries, and completed: the one loop
  ! over the filled blocks, for block_entries and
  ! preconditioner_entries alike.
  !=====================================================================!

  impure subroutine fill(L, solution, matrix, entries)

    class(lagrangian)           , intent(in)    :: L
    class(field)                , intent(in)    :: solution
    type(matrix_block)          , intent(inout) :: matrix(MULTIPLIERS:, MULTIPLIERS:)
    procedure(entries_interface)                :: entries
    class(incidence_graph)      , allocatable   :: structure
    integer                                     :: a, b

    structure = L % structure()

    fill_columns: do b = MULTIPLIERS, DESIGN
       fill_rows: do a = MULTIPLIERS, DESIGN

          if (.not. allocated(matrix(a, b) % matrix)) cycle

          call matrix(a, b) % matrix % reserve(extent(structure, a), extent(structure, b), nonzeros(structure, a, b))
          call entries(L, solution, a, b, matrix(a, b) % matrix)
          call matrix(a, b) % matrix % complete()

       end do fill_rows
    end do fill_columns

  end subroutine fill

  !=====================================================================!
  ! The entries of block (a, b) of the second partials of L at the
  ! solution, added into matrix: L % block_entries, as a procedure that
  ! fill takes.
  !=====================================================================!

  pure subroutine block_entries(L, solution, a, b, block)

    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution
    integer          , intent(in)    :: a, b
    class(matrix)    , intent(inout) :: block

    call L % block_entries(solution, a, b, block)

  end subroutine block_entries

  !=====================================================================!
  ! The entries of the leading part of block (a, b) of L at the
  ! solution, added into matrix: L % preconditioner_entries, as a
  ! procedure that fill takes.
  !=====================================================================!

  pure subroutine preconditioner_entries(L, solution, a, b, block)

    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution
    integer          , intent(in)    :: a, b
    class(matrix)    , intent(inout) :: block

    call L % preconditioner_entries(solution, a, b, block)

  end subroutine preconditioner_entries

  !=====================================================================!
  ! The extent of block a: the number of side-A members, the unknowns,
  ! that part a of the structure owns. The blocks are the first level
  ! of parts of the structure.
  !=====================================================================!

  pure function extent(structure, a) result(num_unknowns)

    class(incidence_graph), intent(in) :: structure
    integer               , intent(in) :: a
    integer(int64)                     :: num_unknowns

    num_unknowns = size(structure % owned(GRAPH_SIDE_A, int(a, int64)), kind = int64)

  end function extent

  !=====================================================================!
  ! The nonzeros of block (a, b): the side-B entries whose row part a of
  ! the structure owns and whose column part b owns, the row and the
  ! column read from the roles of the incidences of each entry, +1 on
  ! its row and -1 on its column. An entry on the diagonal has one
  ! incidence, +1, so its row is its column. Blocks (a, b) and (b, a)
  ! are told apart by the roles.
  !=====================================================================!

  pure function nonzeros(structure, a, b) result(num_entries)

    class(incidence_graph), intent(in)  :: structure
    integer               , intent(in)  :: a, b
    integer(int64)                      :: num_entries
    integer(int64)        , allocatable :: rows(:), entries(:), members(:)
    integer               , allocatable :: roles(:)
    integer(int64)                      :: row, entry, member, column

    num_entries = 0
    rows        = structure % owned(GRAPH_SIDE_A, int(a, int64))

    count_rows: do row = 1, size(rows, kind = int64)

       entries = structure % incident(GRAPH_SIDE_A, rows(row))

       count_entries: do entry = 1, size(entries, kind = int64)

          ! An entry whose column is this row is counted from its row
          if (structure % incidence_role(GRAPH_SIDE_A, rows(row), entries(entry)) == -1) cycle

          ! Its column: the member of role -1, or on the diagonal the
          ! row itself
          members = structure % incident(GRAPH_SIDE_B, entries(entry))
          roles   = [(structure % incidence_role(GRAPH_SIDE_B, entries(entry), members(member)), member = 1, size(members, kind = int64))]
          column  = rows(row)

          if (any(roles == -1)) column = members(findloc(roles, -1, dim = 1))

          if (structure % owner_part(GRAPH_SIDE_A, column) == b) num_entries = num_entries + 1

       end do count_entries
    end do count_rows

  end function nonzeros

  !=====================================================================!
  ! The step dz of GMRES: H dz = -g at the solution. Each vector of its
  ! basis is the action of the second partials on the one before, made
  ! orthogonal to all of them, twice, so that rounding leaves no part
  ! along them. It ends when the residual is at the rounding of g, or
  ! when the basis has as many vectors as g has numbers.
  !=====================================================================!

  impure function gmres_solve(this, L, solution, g) result(dz)

    class(gmres)     , intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution, g
    class(field)     , allocatable   :: dz, basis(:), Hv
    real(dp)         , allocatable   :: triangle(:,:), left(:), cosine(:), sine(:)
    real(dp)                         :: size_of_g, overlap, length
    integer                          :: num_numbers, num_vectors, vector, row, repeat

    if (allocated(this % inner)) error stop 'gmres: a preconditioner is not written yet'

    num_numbers = size(g % values())
    size_of_g   = sqrt(g % manifold % inner_product(g, g))
    allocate(dz, source = solution)
    call dz % multiply(0.0_dp)

    if (size_of_g == 0.0_dp) return

    allocate(basis(num_numbers + 1), source = g)
    allocate(triangle(num_numbers + 1, num_numbers), left(num_numbers + 1), cosine(num_numbers), sine(num_numbers), source = 0.0_dp)
    call basis(1) % multiply(-1.0_dp / size_of_g)
    left(1) = size_of_g

    vectors: do vector = 1, num_numbers

       num_vectors = vector

       if (allocated(Hv)) deallocate(Hv)

       allocate(Hv, source = L % second_partial(solution, basis(vector)))

       ! Orthogonal to the vectors before it; the next place in
       ! the basis has the part along each of them
       repeats: do repeat = 1, 2
          parts: do row = 1, vector

             overlap               = g % manifold % inner_product(Hv, basis(row))
             triangle(row, vector) = triangle(row, vector) + overlap
             call basis(vector + 1) % multiply(0.0_dp)
             call basis(vector + 1) % add(basis(row))
             call basis(vector + 1) % multiply(-overlap)
             call Hv % add(basis(vector + 1))

          end do parts
       end do repeats

       length = sqrt(g % manifold % inner_product(Hv, Hv))

       ! The rotations make the matrix of the parts triangular
       rotations: do row = 1, vector - 1
          triangle(row:row + 1, vector) = [cosine(row) * triangle(row, vector) + sine(row) * triangle(row + 1, vector), &
               &                           cosine(row) * triangle(row + 1, vector) - sine(row) * triangle(row, vector)]
       end do rotations

       overlap                  = hypot(triangle(vector, vector), length)
       cosine(vector)           = triangle(vector, vector) / overlap
       sine(vector)             = length / overlap
       triangle(vector, vector) = overlap
       left(vector + 1)         = -sine(vector) * left(vector)
       left(vector) = cosine(vector) * left(vector)

       if (abs(left(vector + 1)) <= epsilon(1.0_dp) * size_of_g) exit vectors

       call basis(vector + 1) % multiply(0.0_dp)
       call basis(vector + 1) % add(Hv)
       call basis(vector + 1) % multiply(1.0_dp / length)

    end do vectors

    ! The step, the sum of the vectors
    back_substitution: do vector = num_vectors, 1, -1

       left(vector) = (left(vector) - dot_product(triangle(vector, vector + 1:num_vectors), left(vector + 1:num_vectors))) / triangle(vector, vector)
       call basis(vector) % multiply(left(vector))
       call dz % add(basis(vector))

    end do back_substitution

  end function gmres_solve

  !=====================================================================!
  ! The cost of GMRES when it needs a vector for each number: the action
  ! of the second partials on each, and two passes over those before it.
  !=====================================================================!

  impure function gmres_cost(this, L, solution) result(expense)

    class(gmres)          , intent(inout) :: this
    class(lagrangian)     , intent(in)    :: L
    class(field)          , intent(in)    :: solution
    type(cost)                            :: expense
    class(incidence_graph), allocatable   :: structure

    allocate(structure, source = L % structure())

    associate (num_numbers => real(structure % count(GRAPH_SIDE_A), dp), num_entries => real(structure % count(GRAPH_SIDE_B), dp))
      expense % num_operations = num_numbers * 2.0_dp * num_entries + 4.0_dp * num_numbers ** 3
    end associate

  end function gmres_cost

  !=====================================================================!
  ! The peak memory of GMRES when it needs a vector for each number: the
  ! vectors, one more, the action on one, and the triangle.
  !=====================================================================!

  impure function gmres_demand(this, L, solution) result(demand)

    class(gmres)          , intent(inout) :: this
    class(lagrangian)     , intent(in)    :: L
    class(field)          , intent(in)    :: solution
    type(memory)                          :: demand
    class(incidence_graph), allocatable   :: structure

    allocate(structure, source = L % structure())
    demand % num_fields = structure % count(GRAPH_SIDE_A) + 2
    demand % bytes      = real(structure % count(GRAPH_SIDE_A), dp) ** 2 * storage_size(1.0_dp) / 8

    ! With a preconditioner it is not written yet
    if (allocated(this % inner)) demand % bytes = huge(1.0_dp)

  end function gmres_demand

  !=====================================================================!
  ! The step dz of the solve on the unisolvent points.
  !=====================================================================!

  impure function inner_solve_solve(this, L, solution, g) result(dz)

    class(inner_solve), intent(inout)       :: this
    class(lagrangian) , intent(in)          :: L
    class(field)      , intent(in)          :: solution, g
    class(field)      , allocatable         :: dz
    class(manifold)   , allocatable, target :: unisolvent_points
    class(field)      , allocatable         :: zh, gh, dzh, Lh

    unisolvent_points = L % manifold % basis % unisolvent_points()

    if (.not. allocated(unisolvent_points)) &
         & error stop 'inner_solve: a nodal basis is its own unisolvent points'

    ! the solution, g and L restricted onto the unisolvent points of
    ! the basis
    zh = solution % restriction(unisolvent_points)
    gh = g % restriction(unisolvent_points)
    Lh = L % restriction(unisolvent_points)

    ! Solved there by inner, and prolonged back
    select type (Lh)
    class is (lagrangian)
       dzh = this % inner % solve(Lh, zh, gh)
    end select

    dz = dzh % prolongation(L % manifold)

  end function inner_solve_solve

  !=====================================================================!
  ! The cost of the solve on the unisolvent points.
  !=====================================================================!

  impure function inner_solve_cost(this, L, solution) result(expense)

    class(inner_solve), intent(inout) :: this
    class(lagrangian) , intent(in)    :: L
    class(field)      , intent(in)    :: solution
    type(cost)                        :: expense

    error stop 'inner_solve_cost: its body is not written yet; the interface states only its contract'

  end function inner_solve_cost

  !=====================================================================!
  ! The peak memory of the solve on the unisolvent points.
  !=====================================================================!

  impure function inner_solve_demand(this, L, solution) result(demand)

    class(inner_solve), intent(inout) :: this
    class(lagrangian) , intent(in)    :: L
    class(field)      , intent(in)    :: solution
    type(memory)                      :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function inner_solve_demand

  !=====================================================================!
  ! The step dz of the solve of the leading part.
  !=====================================================================!

  impure function leading_part_solve(this, L, solution, g) result(dz)

    class(leading_part), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: L
    class(field)       , intent(in)    :: solution, g
    class(field)       , allocatable   :: dz
    real(dp)                           :: seconds

    ! Its forms, when not yet chosen
    form_blocks: if (.not. allocated(this % matrix)) then

       call forms(this, L, solution, seconds)

       if (.not. allocated(this % matrix)) error stop 'leading_part: no forms the memory model admits'

    end if form_blocks

    ! The leading part, each block in its form
    call fill(L, solution, this % matrix, preconditioner_entries)

    error stop 'leading_part_solve: its body is not written yet; the interface states only its contract'

  end function leading_part_solve

  !=====================================================================!
  ! The cost of the solve of the leading part.
  !=====================================================================!

  impure function leading_part_cost(this, L, solution) result(expense)

    class(leading_part), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: L
    class(field)       , intent(in)    :: solution
    type(cost)                         :: expense

    error stop 'leading_part_cost: its body is not written yet; the interface states only its contract'

  end function leading_part_cost

  !=====================================================================!
  ! The peak memory of the solve of the leading part.
  !=====================================================================!

  impure function leading_part_demand(this, L, solution) result(demand)

    class(leading_part), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: L
    class(field)       , intent(in)    :: solution
    type(memory)                       :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function leading_part_demand

  !=====================================================================!
  ! The step dz of block elimination.
  !=====================================================================!

  impure function elimination_solve(this, L, solution, g) result(dz)

    class(elimination), intent(inout) :: this
    class(lagrangian) , intent(in)    :: L
    class(field)      , intent(in)    :: solution, g
    class(field)      , allocatable   :: dz

    error stop 'elimination_solve: its body is not written yet; the interface states only its contract'

  end function elimination_solve

  !=====================================================================!
  ! The cost of block elimination.
  !=====================================================================!

  impure function elimination_cost(this, L, solution) result(expense)

    class(elimination), intent(inout) :: this
    class(lagrangian) , intent(in)    :: L
    class(field)      , intent(in)    :: solution
    type(cost)                        :: expense

    error stop 'elimination_cost: its body is not written yet; the interface states only its contract'

  end function elimination_cost

  !=====================================================================!
  ! The peak memory of block elimination.
  !=====================================================================!

  impure function elimination_demand(this, L, solution) result(demand)

    class(elimination), intent(inout) :: this
    class(lagrangian) , intent(in)    :: L
    class(field)      , intent(in)    :: solution
    type(memory)                      :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function elimination_demand

  !=====================================================================!
  ! The step dz of the direct solve, H dz = -g: the blocks joined in one
  ! matrix, factored, and solved.
  !=====================================================================!

  impure function direct_solve(this, L, solution, g) result(dz)

    class(direct)         , intent(inout) :: this
    class(lagrangian)     , intent(in)    :: L
    class(field)          , intent(in)    :: solution, g
    class(field)          , allocatable   :: dz
    class(incidence_graph), allocatable   :: structure
    type(sparse_matrix)                   :: whole
    real(dp)                              :: seconds
    integer                               :: a, b, item, first(MULTIPLIERS:DESIGN + 1)
    logical                               :: singular

    ! Its forms, when not yet chosen
    form_blocks: if (.not. allocated(this % matrix)) then

       call forms(this, L, solution, seconds)

       if (.not. allocated(this % matrix)) error stop 'direct: no forms the memory model admits'

    end if form_blocks

    ! Every block in its form
    call fill(L, solution, this % matrix, block_entries)

    ! The numbers before each block
    allocate(structure, source = L % structure())
    first = 0

    extents: do a = MULTIPLIERS, DESIGN
       first(a + 1) = first(a) + int(extent(structure, a))
    end do extents

    whole % num_rows = first(DESIGN + 1)

    join_columns: do b = MULTIPLIERS, DESIGN
       join_rows: do a = MULTIPLIERS, DESIGN

          if (.not. allocated(this % matrix(a, b) % matrix)) cycle join_rows

          select type (block => this % matrix(a, b) % matrix)
          type is (sparse)

             entries: do item = 1, size(block % values)
                call whole % add([first(a) + int(block % rows(item))], [first(b) + int(block % columns(item))], &
                     &           reshape(block % values(item:item), [1, 1]))
             end do entries

          type is (dense)
             call whole % add([(first(a) + item, item = 1, size(block % values, 1))], &
                  &           [(first(b) + item, item = 1, size(block % values, 2))], block % values)
          end select

       end do join_rows
    end do join_columns

    call whole % complete()
    call whole % factor(singular)

    if (singular) error stop 'direct: the second partials of L are singular'

    allocate(dz, source = solution)

    select type (dz)
    class is (continuous_field)
       dz % numbers = whole % solve(-g % values())
    class default

       error stop 'direct: the step of a discrete field is not written yet'

    end select

  end function direct_solve

  !=====================================================================!
  ! The cost of the direct solve: the factorization of a matrix without
  ! a zero, the most that it can take.
  !=====================================================================!

  impure function direct_cost(this, L, solution) result(expense)

    class(direct)         , intent(inout) :: this
    class(lagrangian)     , intent(in)    :: L
    class(field)          , intent(in)    :: solution
    type(cost)                            :: expense
    class(incidence_graph), allocatable   :: structure

    allocate(structure, source = L % structure())
    expense % num_operations = 2.0_dp * real(structure % count(GRAPH_SIDE_A), dp) ** 3 / 3.0_dp

  end function direct_cost

  !=====================================================================!
  ! The peak memory of the direct solve: its blocks, and factors without
  ! a zero, a value and a row for each entry, the most that they can
  ! hold.
  !=====================================================================!

  impure function direct_demand(this, L, solution) result(demand)

    class(direct)         , intent(inout) :: this
    class(lagrangian)     , intent(in)    :: L
    class(field)          , intent(in)    :: solution
    type(memory)                          :: demand, block
    class(incidence_graph), allocatable   :: structure
    integer(int64)                        :: num_entries
    integer                               :: a, b

    allocate(structure, source = L % structure())
    demand % bytes = real(structure % count(GRAPH_SIDE_A), dp) ** 2 * (storage_size(1.0_dp) + storage_size(1)) / 8

    ! It takes no inner
    if (allocated(this % inner) .or. .not. allocated(this % matrix)) demand % bytes = huge(1.0_dp)
    if (allocated(this % inner) .or. .not. allocated(this % matrix)) return

    block_columns: do b = MULTIPLIERS, DESIGN
       block_rows: do a = MULTIPLIERS, DESIGN

          num_entries = nonzeros(structure, a, b)

          if (num_entries == 0) cycle block_rows

          matrix_demand: if (allocated(this % matrix(a, b) % matrix)) then

             block          = this % matrix(a, b) % matrix % demand(extent(structure, a), extent(structure, b), num_entries)
             demand % bytes = demand % bytes + block % bytes

          else

             demand % bytes = huge(1.0_dp)
             return

          end if matrix_demand

       end do block_rows
    end do block_columns

  end function direct_demand

  !=====================================================================!
  ! The step dz of Gauss-Seidel.
  !=====================================================================!

  impure function gauss_seidel_solve(this, L, solution, g) result(dz)

    class(gauss_seidel), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: L
    class(field)       , intent(in)    :: solution, g
    class(field)       , allocatable   :: dz

    error stop 'gauss_seidel_solve: its body is not written yet; the interface states only its contract'

  end function gauss_seidel_solve

  !=====================================================================!
  ! The cost of Gauss-Seidel.
  !=====================================================================!

  impure function gauss_seidel_cost(this, L, solution) result(expense)

    class(gauss_seidel), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: L
    class(field)       , intent(in)    :: solution
    type(cost)                         :: expense

    error stop 'gauss_seidel_cost: its body is not written yet; the interface states only its contract'

  end function gauss_seidel_cost

  !=====================================================================!
  ! The peak memory of Gauss-Seidel.
  !=====================================================================!

  impure function gauss_seidel_demand(this, L, solution) result(demand)

    class(gauss_seidel), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: L
    class(field)       , intent(in)    :: solution
    type(memory)                       :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function gauss_seidel_demand

  !=====================================================================!
  ! The step dz of multigrid.
  !=====================================================================!

  impure function multigrid_solve(this, L, solution, g) result(dz)

    class(multigrid) , intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution, g
    class(field)     , allocatable   :: dz

    error stop 'multigrid_solve: its body is not written yet; the interface states only its contract'

  end function multigrid_solve

  !=====================================================================!
  ! The cost of multigrid.
  !=====================================================================!

  impure function multigrid_cost(this, L, solution) result(expense)

    class(multigrid) , intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution
    type(cost)                       :: expense

    error stop 'multigrid_cost: its body is not written yet; the interface states only its contract'

  end function multigrid_cost

  !=====================================================================!
  ! The peak memory of multigrid.
  !=====================================================================!

  impure function multigrid_demand(this, L, solution) result(demand)

    class(multigrid) , intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution
    type(memory)                     :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function multigrid_demand

  !=====================================================================!
  ! The step dz of the default solver, by its chosen kind.
  !=====================================================================!

  impure function least_time_solve(this, L, solution, g) result(dz)

    class(least_time), intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution, g
    class(field)     , allocatable   :: dz

    if (.not. allocated(this % inner)) this % inner = choice(this, L, solution)

    dz = this % inner % solve(L, solution, g)

  end function least_time_solve

  !=====================================================================!
  ! The cost of the default solver, by its chosen kind, its inner.
  !=====================================================================!

  impure function least_time_cost(this, L, solution) result(expense)

    class(least_time), intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution
    type(cost)                       :: expense

    if (.not. allocated(this % inner)) this % inner = choice(this, L, solution)

    expense = this % inner % cost(L, solution)

  end function least_time_cost

  !=====================================================================!
  ! The peak memory of the default solver, by its chosen kind, its
  ! inner.
  !=====================================================================!

  impure function least_time_demand(this, L, solution) result(demand)

    class(least_time), intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: solution
    type(memory)                     :: demand

    if (.not. allocated(this % inner)) this % inner = choice(this, L, solution)

    demand = this % inner % demand(L, solution)

  end function least_time_demand

  !=====================================================================!
  ! The kind of least time that the memory model admits on the share of
  ! the solution, chosen as least_time describes: each kind alone
  ! first, then nested while a round lowers the least time.
  !=====================================================================!

  recursive impure function choice(this, L, solution) result(fastest_solver)

    class(least_time)   , intent(in)  :: this
    class(lagrangian)   , intent(in)  :: L
    class(field)        , intent(in)  :: solution
    class(linear_solver), allocatable :: fastest_solver
    type(direct)                      :: factored
    type(gauss_seidel)                :: sweep
    type(gmres)                       :: krylov
    type(leading_part)                :: leading
    type(elimination)                 :: eliminated
    type(multigrid)                   :: hierarchy
    class(linear_solver), allocatable :: inner
    real(dp)                          :: least, previous

    ! Each kind alone; a kind that needs an inner is refused without
    ! one, by its own demand
    least = huge(1.0_dp)
    call consider(factored)
    call consider(sweep)
    call consider(krylov)
    call consider(leading)
    call consider(eliminated)
    call consider(hierarchy)
    ! Polymorphic, since gfortran crashes when it releases a variable of
    ! type(inner_solve) whose inner is a least_time
    allocate(inner_solve :: inner)
    allocate(inner % inner, source = this)
    call consider(inner)

    ! Each kind with the least so far as its inner, while a round lowers
    ! the least time
    rounds: do

       if (.not. allocated(fastest_solver)) exit

       previous = least
       call nest(factored)
       call nest(sweep)
       call nest(krylov)
       call nest(leading)
       call nest(eliminated)
       call nest(hierarchy)

       if (least >= previous) exit

    end do rounds

    if (.not. allocated(fastest_solver)) error stop 'least_time: the memory model admits no solver'

  contains

    !----------------------------------------------------------------!
    ! Tries candidate with the least so far as its inner.
    !----------------------------------------------------------------!

    impure subroutine nest(candidate)

      class(linear_solver), intent(in)  :: candidate
      class(linear_solver), allocatable :: nested

      allocate(nested, source = candidate)
      allocate(nested % inner, source = fastest_solver)
      call consider(nested)

    end subroutine nest

    !----------------------------------------------------------------!
    ! Takes candidate in its forms when it is faster than the least so
    ! far.
    !----------------------------------------------------------------!

    recursive impure subroutine consider(candidate)

      class(linear_solver), intent(in)  :: candidate
      class(linear_solver), allocatable :: trial
      real(dp)                          :: seconds

      allocate(trial, source = candidate)
      call forms(trial, L, solution, seconds)

      if (seconds >= least) return

      least = seconds
      call move_alloc(trial, fastest_solver)

    end subroutine consider

  end function choice

end module operation_least_time
