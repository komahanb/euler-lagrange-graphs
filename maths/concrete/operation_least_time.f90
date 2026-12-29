!=====================================================================!
! Module for the kinds of linear solver (operation_linear_solver), and
! for least_time, the default, which chooses among them.
!
! A solver owns its matrix, one block in its form for each block, which
! its cost and demand read. forms chooses the forms of all blocks
! together, with nothing set by hand and no block favoured by its
! position. A block with no entries is zero. Every other block is
! either filled, dense when its entries fill it and sparse otherwise,
! or matrix-free, applied through the action of the second partials. Of
! all such sets, forms takes the one of least time among those the
! memory model admits. The Lagrangian fills only the blocks that are
! not matrix-free.
!
! All kinds are here, and least_time chooses among them, each in its
! forms: a new kind is added in this module alone.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_least_time

  use iso_fortran_env        , only : dp => real64, int64
  use graph_incidence        , only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B
  use operation_cost         , only : cost
  use operation_memory       , only : memory
  use operation_field        , only : field, manifold
  use operation_matrix       , only : matrix_block, matrix
  use operation_dense        , only : dense
  use operation_sparse       , only : sparse
  use operation_machine      , only : machine
  use operation_lagrangian   , only : lagrangian, assignment(=), MULTIPLIERS, FREE, entries_interface
  use operation_linear_solver, only : linear_solver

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
  ! restricted onto the unisolvent points of the basis of the
  ! Lagrangian's manifold, solved there by inner, and prolonged back.
  ! Its cost is its inner's on the unisolvent points plus the two maps.
  ! Its demand is its inner's there, plus the restricted solution and
  ! the gradient. Without an inner, or on a nodal basis, which is its
  ! own unisolvent points, its demand is huge.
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

  ! Type that models block elimination: the block where cost(problem,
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
  ! matrix-free, its demand is huge. It keeps the factors, and does not
  ! factor again where the solution is the same.
  type, extends(linear_solver) :: direct
     type(sparse)              :: whole        ! its blocks as one matrix, with the factors
     real(dp)    , allocatable :: numbers(:)   ! of the solution where it is factored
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
  ! block with entries either filled or matrix-free, and its transpose
  ! alike, is timed in solver,
  ! and the set of least time, seconds, among those the memory model
  ! admits is taken. No block is favoured by its position. If the memory
  ! model admits no set, solver % matrix is unallocated and seconds is
  ! huge. This choice replaces master's operator_form, with its dense,
  ! sparse and matrix-free kinds in operation_newton.
  !=====================================================================!

  impure subroutine forms(solver, problem, solution, seconds)

    class(linear_solver), intent(inout) :: solver
    class(lagrangian)   , intent(in)    :: problem
    class(field)        , intent(in)    :: solution
    real(dp)            , intent(out)   :: seconds
    type(machine)                       :: hardware
    type(matrix_block)  , allocatable   :: fastest(:,:)
    integer             , allocatable   :: rows(:), columns(:)
    logical             , allocatable   :: full(:)   ! whether the entries fill the block
    integer(int64)                      :: num_entries(MULTIPLIERS:FREE, MULTIPLIERS:FREE)
    real(dp)                            :: time
    integer                             :: set, block, row, column

    ! The blocks with entries, read from the structure; a block with
    ! none is zero in every set. The second partials are symmetric, so
    ! a block and its transpose have the same entries and take the same
    ! form, and one of the two is listed
    if (.not. allocated(solver % structure)) allocate(solver % structure, source = problem % structure())

    num_entries = nonzeros(solver % structure)

    allocate(rows(0), columns(0), full(0))

    scan_columns: do column = MULTIPLIERS, FREE
       scan_rows: do row = MULTIPLIERS, column

          if (num_entries(row, column) == 0) cycle scan_rows

          rows    = [rows, row]
          columns = [columns, column]
          full    = [full, num_entries(row, column) == extent(solver % structure, row) * extent(solver % structure, column)]

       end do scan_rows
    end do scan_columns

    seconds = huge(1.0_dp)

    sets: do set = 0, 2**size(rows) - 1

       ! The set: each block filled when its bit is set, dense when its
       ! entries fill it and sparse otherwise, and matrix-free when its
       ! bit is clear
       if (allocated(solver % matrix)) deallocate(solver % matrix)

       allocate(solver % matrix(MULTIPLIERS:FREE, MULTIPLIERS:FREE))

       blocks: do block = 1, size(rows)

          if (.not. btest(set, block - 1)) cycle

          choose_form: if (full(block)) then
             allocate(dense :: solver % matrix(rows(block), columns(block)) % matrix)
          else
             allocate(sparse :: solver % matrix(rows(block), columns(block)) % matrix)
          end if choose_form

          if (rows(block) == columns(block)) cycle

          allocate(solver % matrix(columns(block), rows(block)) % matrix, source = solver % matrix(rows(block), columns(block)) % matrix)

       end do blocks

       ! Take the set when the memory model admits it and it is faster
       if (.not. hardware % admits(solver % demand(problem, solution), solution)) cycle

       time = hardware % elapsed(solver % cost(problem, solution), solution)

       if (time >= seconds) cycle

       seconds = time
       fastest = solver % matrix

    end do sets

    if (allocated(solver % matrix)) deallocate(solver % matrix)
    if (allocated(fastest)) call move_alloc(fastest, solver % matrix)

  end subroutine forms

  !=====================================================================!
  ! The filled blocks of the Lagrangian at the solution, each reserved
  ! from the structure, filled by the Lagrangian with entries, and
  ! completed: the one loop over the filled blocks, for block_entries
  ! and preconditioner_entries alike.
  !=====================================================================!

  impure subroutine fill(problem, solution, structure, matrix, entries)

    class(lagrangian)           , intent(in)    :: problem
    class(field)                , intent(in)    :: solution
    type(matrix_block)          , intent(inout) :: matrix(MULTIPLIERS:, MULTIPLIERS:)
    class(incidence_graph)      , intent(in)    :: structure
    procedure(entries_interface)                :: entries
    integer(int64)                              :: num_entries(MULTIPLIERS:FREE, MULTIPLIERS:FREE)
    integer                                     :: row_block, column_block

    num_entries = nonzeros(structure)

    fill_columns: do column_block = MULTIPLIERS, FREE
       fill_rows: do row_block = MULTIPLIERS, FREE

          if (.not. allocated(matrix(row_block, column_block) % matrix)) cycle

          call matrix(row_block, column_block) % matrix % reserve(extent(structure, row_block), extent(structure, column_block), num_entries(row_block, column_block))
          call entries(problem, solution, row_block, column_block, matrix(row_block, column_block) % matrix)
          call matrix(row_block, column_block) % matrix % complete()

       end do fill_rows
    end do fill_columns

  end subroutine fill

  !=====================================================================!
  ! The entries of block (row_block, column_block) of the second
  ! partials of the Lagrangian at the solution, added into matrix:
  ! problem % block_entries, as a procedure that fill takes.
  !=====================================================================!

  impure subroutine block_entries(problem, solution, row_block, column_block, block)

    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    integer          , intent(in)    :: row_block, column_block
    class(matrix)    , intent(inout) :: block

    call problem % block_entries(solution, row_block, column_block, block)

  end subroutine block_entries

  !=====================================================================!
  ! The entries of the leading part of block (row_block, column_block)
  ! of the Lagrangian at the solution, added into matrix: problem %
  ! preconditioner_entries, as a procedure that fill takes.
  !=====================================================================!

  impure subroutine preconditioner_entries(problem, solution, row_block, column_block, block)

    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    integer          , intent(in)    :: row_block, column_block
    class(matrix)    , intent(inout) :: block

    call problem % preconditioner_entries(solution, row_block, column_block, block)

  end subroutine preconditioner_entries

  !=====================================================================!
  ! The extent of block a: the number of side-A members, the fields,
  ! that part a of the structure owns. The blocks are the first level
  ! of parts of the structure.
  !=====================================================================!

  pure function extent(structure, row_block) result(num_members)

    class(incidence_graph), intent(in) :: structure
    integer               , intent(in) :: row_block
    integer(int64)                     :: num_members

    num_members = size(structure % owned(GRAPH_SIDE_A, int(row_block, int64)), kind = int64)

  end function extent

  !=====================================================================!
  ! The nonzeros of every block, counted in one pass over the entries,
  ! the side-B members. The row and the column of an entry are read from
  ! the roles of its incidences, +1 on its row and -1 on its column, and
  ! its block from the parts that own them. An entry on the diagonal has
  ! one incidence, +1, so its row is its column.
  !=====================================================================!

  pure function nonzeros(structure) result(num_entries)

    class(incidence_graph), intent(in)  :: structure
    integer(int64)                      :: num_entries(MULTIPLIERS:FREE, MULTIPLIERS:FREE)
    integer(int64)        , allocatable :: members(:)
    integer(int64)                      :: entry, member, row, column, row_block, column_block

    num_entries = 0

    count_entries: do entry = 1, structure % count(GRAPH_SIDE_B)

       members = structure % incident(GRAPH_SIDE_B, entry)
       row     = members(1)
       column  = members(1)

       roles: do member = 1, size(members, kind = int64)

          if (structure % incidence_role(GRAPH_SIDE_B, entry, members(member)) == 1) row = members(member)
          if (structure % incidence_role(GRAPH_SIDE_B, entry, members(member)) == -1) column = members(member)

       end do roles

       row_block    = structure % owner_part(GRAPH_SIDE_A, row)
       column_block = structure % owner_part(GRAPH_SIDE_A, column)

       num_entries(row_block, column_block) = num_entries(row_block, column_block) + 1

    end do count_entries

  end function nonzeros

  !=====================================================================!
  ! The increment of GMRES: H increment = -gradient at the
  ! solution. Each vector of its basis is the action of the second
  ! partials on the one before, made orthogonal to all of them, twice,
  ! so that rounding leaves no part along them. It ends when the
  ! residual is at the rounding of the gradient, or when the basis has
  ! as many vectors as the gradient has numbers.
  !=====================================================================!

  impure function gmres_solve(this, problem, solution, gradient) result(increment)

    class(gmres)     , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution, gradient
    class(field)     , allocatable   :: increment, basis(:), action
    real(dp)         , allocatable   :: triangle(:,:), left(:), cosine(:), sine(:)
    real(dp)                         :: gradient_size, overlap, length
    integer                          :: num_numbers, num_vectors, vector, row, repeat

    if (allocated(this % inner)) error stop 'gmres: a preconditioner is not written yet'

    num_numbers   = size(gradient % values())
    gradient_size = sqrt(gradient % manifold % inner_product(gradient, gradient))
    allocate(increment, source = solution)
    call increment % multiply(0.0_dp)

    if (gradient_size == 0.0_dp) return

    allocate(basis(num_numbers + 1), source = gradient)
    allocate(triangle(num_numbers + 1, num_numbers), left(num_numbers + 1), cosine(num_numbers), sine(num_numbers), source = 0.0_dp)
    call basis(1) % multiply(-1.0_dp / gradient_size)
    left(1) = gradient_size

    vectors: do vector = 1, num_numbers

       num_vectors = vector

       if (allocated(action)) deallocate(action)

       allocate(action, source = problem % second_partial(solution, basis(vector)))

       ! Orthogonal to the vectors before it; the next place in
       ! the basis has the part along each of them
       repeats: do repeat = 1, 2
          parts: do row = 1, vector

             overlap               = gradient % manifold % inner_product(action, basis(row))
             triangle(row, vector) = triangle(row, vector) + overlap
             call basis(vector + 1) % multiply(0.0_dp)
             call basis(vector + 1) % add(basis(row))
             call basis(vector + 1) % multiply(-overlap)
             call action % add(basis(vector + 1))

          end do parts
       end do repeats

       length = sqrt(gradient % manifold % inner_product(action, action))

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

       if (abs(left(vector + 1)) <= epsilon(1.0_dp) * gradient_size) exit vectors

       call basis(vector + 1) % multiply(0.0_dp)
       call basis(vector + 1) % add(action)
       call basis(vector + 1) % multiply(1.0_dp / length)

    end do vectors

    print '(2(a, i0), a, es9.2)', ' linear   gmres, rows ', num_numbers, ', vectors ', num_vectors, ', residual ', abs(left(num_vectors + 1)) / gradient_size

    ! The step, the sum of the vectors
    back_substitution: do vector = num_vectors, 1, -1

       left(vector) = (left(vector) - dot_product(triangle(vector, vector + 1:num_vectors), left(vector + 1:num_vectors))) / triangle(vector, vector)
       call basis(vector) % multiply(left(vector))
       call increment % add(basis(vector))

    end do back_substitution

  end function gmres_solve

  !=====================================================================!
  ! The cost of GMRES when it needs a vector for each number: the action
  ! of the second partials on each, and two passes over those before it.
  !=====================================================================!

  impure function gmres_cost(this, problem, solution) result(expense)

    class(gmres)     , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(cost)                       :: expense

    if (.not. allocated(this % structure)) allocate(this % structure, source = problem % structure())

    associate (num_numbers => real(this % structure % count(GRAPH_SIDE_A), dp), num_entries => real(this % structure % count(GRAPH_SIDE_B), dp))
      expense % num_operations = num_numbers * 2.0_dp * num_entries + 4.0_dp * num_numbers ** 3
    end associate

  end function gmres_cost

  !=====================================================================!
  ! The peak memory of GMRES when it needs a vector for each number: the
  ! vectors, one more, the action on one, and the triangle.
  !=====================================================================!

  impure function gmres_demand(this, problem, solution) result(demand)

    class(gmres)     , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(memory)                     :: demand

    if (.not. allocated(this % structure)) allocate(this % structure, source = problem % structure())

    demand % num_fields = this % structure % count(GRAPH_SIDE_A) + 2
    demand % bytes      = real(this % structure % count(GRAPH_SIDE_A), dp) ** 2 * storage_size(1.0_dp) / 8

    ! With a preconditioner it is not written yet
    if (allocated(this % inner)) demand % bytes = huge(1.0_dp)

  end function gmres_demand

  !=====================================================================!
  ! The increment of the solve on the unisolvent points.
  !=====================================================================!

  impure function inner_solve_solve(this, problem, solution, gradient) result(increment)

    class(inner_solve), intent(inout)       :: this
    class(lagrangian) , intent(in)          :: problem
    class(field)      , intent(in)          :: solution, gradient
    class(field)      , allocatable         :: increment
    class(manifold)   , allocatable, target :: unisolvent_points
    class(field)      , allocatable         :: nodal_solution, nodal_gradient, nodal_increment
    class(lagrangian) , allocatable         :: nodal_problem

    unisolvent_points = problem % manifold % basis % unisolvent_points(problem % manifold)

    ! the solution, the gradient and the Lagrangian restricted onto the
    ! unisolvent points of the basis
    nodal_solution = solution % restriction(unisolvent_points)
    nodal_gradient = gradient % restriction(unisolvent_points)
    nodal_problem  = problem % restriction(unisolvent_points)

    ! Solved there by inner, and prolonged back
    nodal_increment = this % inner % solve(nodal_problem, nodal_solution, nodal_gradient)

    increment = nodal_increment % prolongation(problem % manifold)

  end function inner_solve_solve

  !=====================================================================!
  ! The cost of the solve on the unisolvent points.
  !=====================================================================!

  impure function inner_solve_cost(this, problem, solution) result(expense)

    class(inner_solve), intent(inout) :: this
    class(lagrangian) , intent(in)    :: problem
    class(field)      , intent(in)    :: solution
    type(cost)                        :: expense

    error stop 'inner_solve_cost: its body is not written yet; the interface states only its contract'

  end function inner_solve_cost

  !=====================================================================!
  ! The peak memory of the solve on the unisolvent points.
  !=====================================================================!

  impure function inner_solve_demand(this, problem, solution) result(demand)

    class(inner_solve), intent(inout) :: this
    class(lagrangian) , intent(in)    :: problem
    class(field)      , intent(in)    :: solution
    type(memory)                      :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function inner_solve_demand

  !=====================================================================!
  ! The increment of the solve of the leading part.
  !=====================================================================!

  impure function leading_part_solve(this, problem, solution, gradient) result(increment)

    class(leading_part), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: problem
    class(field)       , intent(in)    :: solution, gradient
    class(field)       , allocatable   :: increment
    real(dp)                           :: seconds

    ! Its forms, when not yet chosen
    form_blocks: if (.not. allocated(this % matrix)) then

       call forms(this, problem, solution, seconds)

       if (.not. allocated(this % matrix)) error stop 'leading_part: no forms the memory model admits'

    end if form_blocks

    ! The leading part, each block in its form
    call fill(problem, solution, this % structure, this % matrix, preconditioner_entries)

    error stop 'leading_part_solve: its body is not written yet; the interface states only its contract'

  end function leading_part_solve

  !=====================================================================!
  ! The cost of the solve of the leading part.
  !=====================================================================!

  impure function leading_part_cost(this, problem, solution) result(expense)

    class(leading_part), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: problem
    class(field)       , intent(in)    :: solution
    type(cost)                         :: expense

    error stop 'leading_part_cost: its body is not written yet; the interface states only its contract'

  end function leading_part_cost

  !=====================================================================!
  ! The peak memory of the solve of the leading part.
  !=====================================================================!

  impure function leading_part_demand(this, problem, solution) result(demand)

    class(leading_part), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: problem
    class(field)       , intent(in)    :: solution
    type(memory)                       :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function leading_part_demand

  !=====================================================================!
  ! The increment of block elimination.
  !=====================================================================!

  impure function elimination_solve(this, problem, solution, gradient) result(increment)

    class(elimination), intent(inout) :: this
    class(lagrangian) , intent(in)    :: problem
    class(field)      , intent(in)    :: solution, gradient
    class(field)      , allocatable   :: increment

    error stop 'elimination_solve: its body is not written yet; the interface states only its contract'

  end function elimination_solve

  !=====================================================================!
  ! The cost of block elimination.
  !=====================================================================!

  impure function elimination_cost(this, problem, solution) result(expense)

    class(elimination), intent(inout) :: this
    class(lagrangian) , intent(in)    :: problem
    class(field)      , intent(in)    :: solution
    type(cost)                        :: expense

    error stop 'elimination_cost: its body is not written yet; the interface states only its contract'

  end function elimination_cost

  !=====================================================================!
  ! The peak memory of block elimination.
  !=====================================================================!

  impure function elimination_demand(this, problem, solution) result(demand)

    class(elimination), intent(inout) :: this
    class(lagrangian) , intent(in)    :: problem
    class(field)      , intent(in)    :: solution
    type(memory)                      :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function elimination_demand

  !=====================================================================!
  ! The increment of the direct solve, H increment = -gradient:
  ! the blocks joined in one matrix, factored, and solved.
  !=====================================================================!

  impure function direct_solve(this, problem, solution, gradient) result(increment)

    class(direct)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution, gradient
    class(field)     , allocatable   :: increment
    real(dp)                         :: seconds, remainder
    integer                          :: row_block, column_block, item, column, first(MULTIPLIERS:FREE + 1)
    logical                          :: singular, is_factored

    ! Its forms, when not yet chosen
    form_blocks: if (.not. allocated(this % matrix)) then

       call forms(this, problem, solution, seconds)

       if (.not. allocated(this % matrix)) error stop 'direct: no forms the memory model admits'

    end if form_blocks

    if (this % structure % count(GRAPH_SIDE_A) /= size(solution % numbers)) error stop 'direct: a solver lives for one basis, and this one was made on another'

    ! The same solution has the same second partials
    is_factored = allocated(this % numbers)

    if (is_factored) is_factored = all(abs(this % numbers - solution % numbers) <= 0.0_dp)

    factoring: if (.not. is_factored) then

       ! Every block in its form
       call fill(problem, solution, this % structure, this % matrix, block_entries)

       ! The numbers before each block
       first = 0

       extents: do row_block = MULTIPLIERS, FREE
          first(row_block + 1) = first(row_block) + int(extent(this % structure, row_block))
       end do extents

       call this % whole % reserve(int(first(FREE + 1), int64), int(first(FREE + 1), int64), int(first(FREE + 1), int64))

       join_columns: do column_block = MULTIPLIERS, FREE
          join_rows: do row_block = MULTIPLIERS, FREE

             if (.not. allocated(this % matrix(row_block, column_block) % matrix)) cycle join_rows

             select type (block => this % matrix(row_block, column_block) % matrix)
             type is (sparse)

                entries: do item = 1, size(block % values)
                   call this % whole % add(first(row_block) + block % rows(item), first(column_block) + block % columns(item), block % values(item))
                end do entries

             type is (dense)

                block_columns: do column = 1, size(block % values, 2)
                   block_rows: do item = 1, size(block % values, 1)
                      call this % whole % add(int(first(row_block) + item, int64), int(first(column_block) + column, int64), block % values(item, column))
                   end do block_rows
                end do block_columns

             end select

          end do join_rows
       end do join_columns

       call this % whole % complete()
       call this % whole % factor(singular)

       if (singular) error stop 'direct: the second partials of L are singular'

       this % numbers = solution % numbers

    end if factoring

    allocate(increment, source = solution)

    increment % numbers = this % whole % solve(-gradient % values())
    remainder           = norm2(this % whole % product(increment % numbers) + gradient % values()) / max(norm2(gradient % values()), tiny(1.0_dp))
    print '(3(a, i0), a, es9.2)', ' linear   direct, rows ', this % whole % num_rows, ', entries ', this % whole % num_entries, ', entries of the factors ', &
         & this % whole % lower_first(this % whole % num_rows + 1) + this % whole % upper_first(this % whole % num_rows + 1) - 2, ', residual ', remainder

  end function direct_solve

  !=====================================================================!
  ! The cost of the direct solve: the factorization of a matrix without
  ! a zero, the most that it can take.
  !=====================================================================!

  impure function direct_cost(this, problem, solution) result(expense)

    class(direct)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(cost)                       :: expense

    if (.not. allocated(this % structure)) allocate(this % structure, source = problem % structure())

    expense % num_operations = 2.0_dp * real(this % structure % count(GRAPH_SIDE_A), dp) ** 3 / 3.0_dp

  end function direct_cost

  !=====================================================================!
  ! The peak memory of the direct solve: its blocks, and factors without
  ! a zero, a value and a row for each entry, the most that they can
  ! hold.
  !=====================================================================!

  impure function direct_demand(this, problem, solution) result(demand)

    class(direct)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(memory)                     :: demand, block
    integer(int64)                   :: num_entries(MULTIPLIERS:FREE, MULTIPLIERS:FREE)
    integer                          :: row_block, column_block

    if (.not. allocated(this % structure)) allocate(this % structure, source = problem % structure())

    demand % bytes = real(this % structure % count(GRAPH_SIDE_A), dp) ** 2 * (storage_size(1.0_dp) + storage_size(1)) / 8

    ! It takes no inner
    if (allocated(this % inner) .or. .not. allocated(this % matrix)) demand % bytes = huge(1.0_dp)
    if (allocated(this % inner) .or. .not. allocated(this % matrix)) return

    num_entries = nonzeros(this % structure)

    block_columns: do column_block = MULTIPLIERS, FREE
       block_rows: do row_block = MULTIPLIERS, FREE

          if (num_entries(row_block, column_block) == 0) cycle block_rows

          matrix_demand: if (allocated(this % matrix(row_block, column_block) % matrix)) then

             block          = this % matrix(row_block, column_block) % matrix % demand(extent(this % structure, row_block), extent(this % structure, column_block), num_entries(row_block, column_block))
             demand % bytes = demand % bytes + block % bytes

          else

             demand % bytes = huge(1.0_dp)
             return

          end if matrix_demand

       end do block_rows
    end do block_columns

  end function direct_demand

  !=====================================================================!
  ! The increment of Gauss-Seidel.
  !=====================================================================!

  impure function gauss_seidel_solve(this, problem, solution, gradient) result(increment)

    class(gauss_seidel), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: problem
    class(field)       , intent(in)    :: solution, gradient
    class(field)       , allocatable   :: increment

    error stop 'gauss_seidel_solve: its body is not written yet; the interface states only its contract'

  end function gauss_seidel_solve

  !=====================================================================!
  ! The cost of Gauss-Seidel.
  !=====================================================================!

  impure function gauss_seidel_cost(this, problem, solution) result(expense)

    class(gauss_seidel), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: problem
    class(field)       , intent(in)    :: solution
    type(cost)                         :: expense

    error stop 'gauss_seidel_cost: its body is not written yet; the interface states only its contract'

  end function gauss_seidel_cost

  !=====================================================================!
  ! The peak memory of Gauss-Seidel.
  !=====================================================================!

  impure function gauss_seidel_demand(this, problem, solution) result(demand)

    class(gauss_seidel), intent(inout) :: this
    class(lagrangian)  , intent(in)    :: problem
    class(field)       , intent(in)    :: solution
    type(memory)                       :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function gauss_seidel_demand

  !=====================================================================!
  ! The increment of multigrid.
  !=====================================================================!

  impure function multigrid_solve(this, problem, solution, gradient) result(increment)

    class(multigrid) , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution, gradient
    class(field)     , allocatable   :: increment

    error stop 'multigrid_solve: its body is not written yet; the interface states only its contract'

  end function multigrid_solve

  !=====================================================================!
  ! The cost of multigrid.
  !=====================================================================!

  impure function multigrid_cost(this, problem, solution) result(expense)

    class(multigrid) , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(cost)                       :: expense

    error stop 'multigrid_cost: its body is not written yet; the interface states only its contract'

  end function multigrid_cost

  !=====================================================================!
  ! The peak memory of multigrid.
  !=====================================================================!

  impure function multigrid_demand(this, problem, solution) result(demand)

    class(multigrid) , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(memory)                     :: demand

    ! Its solve is not written yet, so no memory admits it
    demand % bytes = huge(1.0_dp)

  end function multigrid_demand

  !=====================================================================!
  ! The increment of the default solver, by its chosen kind.
  !=====================================================================!

  impure function least_time_solve(this, problem, solution, gradient) result(increment)

    class(least_time), intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution, gradient
    class(field)     , allocatable   :: increment

    if (.not. allocated(this % inner)) this % inner = choice(this, problem, solution)

    increment = this % inner % solve(problem, solution, gradient)

  end function least_time_solve

  !=====================================================================!
  ! The cost of the default solver, by its chosen kind, its inner.
  !=====================================================================!

  impure function least_time_cost(this, problem, solution) result(expense)

    class(least_time), intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(cost)                       :: expense

    if (.not. allocated(this % inner)) this % inner = choice(this, problem, solution)

    expense = this % inner % cost(problem, solution)

  end function least_time_cost

  !=====================================================================!
  ! The peak memory of the default solver, by its chosen kind, its
  ! inner.
  !=====================================================================!

  impure function least_time_demand(this, problem, solution) result(demand)

    class(least_time), intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(memory)                     :: demand

    if (.not. allocated(this % inner)) this % inner = choice(this, problem, solution)

    demand = this % inner % demand(problem, solution)

  end function least_time_demand

  !=====================================================================!
  ! The kind of least time that the memory model admits on the share of
  ! the solution, chosen as least_time describes: each kind alone
  ! first, then nested while a round lowers the least time.
  !=====================================================================!

  recursive impure function choice(this, problem, solution) result(fastest_solver)

    class(least_time)     , intent(in)  :: this
    class(lagrangian)     , intent(in)  :: problem
    class(field)          , intent(in)  :: solution
    class(linear_solver)  , allocatable :: fastest_solver
    type(direct)                        :: factored
    type(gauss_seidel)                  :: sweep
    type(gmres)                         :: krylov
    type(leading_part)                  :: leading
    type(elimination)                   :: eliminated
    type(multigrid)                     :: hierarchy
    class(linear_solver)  , allocatable :: inner
    class(incidence_graph), allocatable :: structure
    real(dp)                            :: least, previous

    ! One structure of the problem, which every kind reads
    allocate(structure, source = problem % structure())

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

      if (.not. allocated(trial % structure)) allocate(trial % structure, source = structure)

      call forms(trial, problem, solution, seconds)

      if (seconds >= least) return

      least = seconds
      call move_alloc(trial, fastest_solver)

    end subroutine consider

  end function choice

end module operation_least_time
