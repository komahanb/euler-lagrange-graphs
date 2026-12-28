!=====================================================================!
! Module for the Lagrangian, problem = objective + <lambda,
! constraints>, and for the two abstractions that act on it and that it
! names: the minimizer and the partitioner. A Lagrangian is a scalar
! field. It is composed of terms: construct makes the term of one law
! and its multiplier, a Lagrangian by itself, and lambda * constraints
! is that term written by the operator. The objective and the terms are
! added into one Lagrangian, problem = objective + lambda *
! constraints. The sum of two Lagrangians is their assembly, with their
! shared unknowns identified.
!
! The terms are the only statement; the blocks are deduced, and nothing
! is flagged. The law of a term fixes one field. The multiplier is
! identified by its term, a state is a field that the law of a term
! fixes, and the design is every other unknown that the objective or a
! law reads. An inequality, a law at most zero with its multiplier at
! least zero, fixes no field, and is a condition on the deduced design
! block alone, as on master.
!
! The Lagrangian states facts: its partial over all three blocks alike,
! the action of its second partials, their entries into a
! matrix that the solver owns, the estimate of its own discretization
! error, and the structure of its second partials, which the
! partitioner and the cost model read. It names no hardware.
!
! The Lagrangian, the minimizer and the partitioner name each other
! (problem % minimize(solution, given_minimizer, given_partitioner,
! guess)), so they share one module. The body of minimize names the
! solvers, which name the Lagrangian, so it is in a submodule,
! operation_lagrangian_minimization.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_lagrangian

  use iso_fortran_env   , only : dp => real64, int64
  use operation_field   , only : field, residual, manifold, assignment(=)
  use operation_matrix  , only : matrix
  use operation_cost    , only : cost
  use operation_memory  , only : memory
  use graph_incidence   , only : incidence_graph
  use operation_hardware, only : hardware

  implicit none

  private
  public :: lagrangian, minimizer, partitioner, MULTIPLIERS, STATES, DESIGN, entries_interface
  public :: assignment(=)

  ! The three blocks of the unknowns, treated alike
  integer, parameter :: MULTIPLIERS = 1   ! the multipliers lambda, one a law
  integer, parameter :: STATES      = 2   ! the fields that the laws fix
  integer, parameter :: DESIGN      = 3   ! every other unknown

  !=====================================================================!
  ! Type that models a Lagrangian. Its operators are those of a field.
  ! Between two Lagrangians, the operator acts on the objectives and the
  ! laws of both apply:
  !
  !      lambda * law        the term of a law and its multiplier
  !      field + problem     the objective, a field added
  !      left + right        the objectives, added or subtracted
  !      left * right        the objectives, multiplied or divided
  !      problem ** power    the objective, raised
  !      factor * problem    both, scaled by a number or a field.
  !
  ! Where the laws hold, the value is the operator on the values. A
  ! multiplier is an unknown, so its scale and its sign are free, and
  ! every stationary point is one of the operator taken on the values
  ! everywhere. That operator has others, where a value is zero and the
  ! laws need not hold, so it is not the one meant here. A term alone
  ! has no objective, so it is neither multiplied by another
  ! Lagrangian, nor divided by one, nor raised.
  !=====================================================================!

  type, abstract, extends(field) :: lagrangian

     class(field)   , allocatable :: objective     ! the objective
     class(residual), allocatable :: constraints   ! the laws
     class(field)   , allocatable :: lambda        ! their multipliers, one a law

   contains

     ! The statement of the Lagrangian
     procedure, non_overridable :: construct                                     ! the term of a law and its multiplier
     procedure, non_overridable :: add            => lagrangian_add              ! a Lagrangian assembled, or an objective added
     procedure, non_overridable :: multiply       => lagrangian_multiply         ! the objective scaled, the laws by the magnitude
     procedure, non_overridable :: add_constant   => lagrangian_add_constant     ! a constant added to the objective
     procedure, non_overridable :: multiply_field => lagrangian_multiply_field   ! the objective multiplied, the laws of both
     procedure, non_overridable :: divide_field   => lagrangian_divide_field     ! the objective divided, the laws of both
     procedure, non_overridable :: raise          => lagrangian_raise            ! the objective raised, the laws as they are
     procedure, non_overridable :: transform      => lagrangian_transform        ! a function of the objective, the laws as they are
     procedure, non_overridable :: slope          => lagrangian_slope            ! the slope of the objective and of each law
     procedure, non_overridable :: restriction    => lagrangian_restriction      ! the objective, the laws and the multipliers, on omega
     procedure, non_overridable :: prolongation   => lagrangian_prolongation     ! the objective, the laws and the multipliers, on omega
     procedure, non_overridable :: value          => lagrangian_value            ! the objective and each term, at the values of the solution
     procedure, non_overridable :: values         => lagrangian_values           ! the number of the objective
     procedure, non_overridable :: provide_values => lagrangian_provide_values   ! those of its minimum
     procedure, private         :: add_objective
     procedure, private         :: join_laws

     ! The facts the Lagrangian states, beside the one of every field:
     ! its partial is dL/dz, over the three blocks alike
     procedure(unknowns_interface)      , deferred :: unknowns                 ! every unknown, one field
     procedure(second_partial_interface), deferred :: second_partial           ! the action on direction
     procedure(entries_interface)       , deferred :: block_entries            ! block (row_block, column_block) of the second partials
     procedure(entries_interface)       , deferred :: preconditioner_entries   ! its leading part
     procedure(estimate_interface)      , deferred :: estimate                 ! the error of the discretization
     procedure(structure_interface)     , deferred :: structure                ! the entries' places, all blocks

     ! The minimization, by the minimizer and the partitioner given, or
     ! by those of least cost; the basis is enriched by the residual of
     ! the Lagrangian against the goal error. Written once for both
     ! sides (operation_lagrangian_minimization).
     procedure, non_overridable :: minimize

  end type lagrangian

  !=====================================================================!
  ! Type that models a minimizer of a Lagrangian.
  !=====================================================================!

  type, abstract :: minimizer

   contains

     procedure(minimize_interface), deferred :: minimize
     procedure(cost_interface)    , deferred :: cost
     procedure(demand_interface)  , deferred :: demand

  end type minimizer

  !=====================================================================!
  ! Type that models a partitioner. Its strategy is the choice of owners
  ! at one level; partition applies the same mapping at every level of
  ! the hardware, written once.
  !=====================================================================!

  type, abstract :: partitioner

   contains

     procedure(owners_interface), deferred        :: owners
     procedure                  , non_overridable :: partition

  end type partitioner

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the unknowns, deduced from the statement: the
     ! multipliers lambda in MULTIPLIERS, the field that the law of
     ! each term fixes in STATES, and every other field that the
     ! objective or the constraints read in DESIGN. A field read twice
     ! is one unknown. An inequality that reads a state is refused,
     ! since an inequality is a condition on the design block alone.
     !----------------------------------------------------------------!

     impure function unknowns_interface(this) result(solution)

       import :: lagrangian, field

       class(lagrangian), intent(in)  :: this
       class(field)     , allocatable :: solution

     end function unknowns_interface

     !----------------------------------------------------------------!
     ! Interface for the action of the second partials of the
     ! Lagrangian on direction.
     !----------------------------------------------------------------!

     impure function second_partial_interface(this, solution, direction) result(action)

       import :: lagrangian, field

       class(lagrangian), intent(in)  :: this
       class(field)     , intent(in)  :: solution, direction
       class(field)     , allocatable :: action

     end function second_partial_interface

     !----------------------------------------------------------------!
     ! Interface for the entries of block (row_block, column_block) at
     ! the solution, added into block, the block's matrix in its form,
     ! in the block's own rows and columns.
     !----------------------------------------------------------------!

     impure subroutine entries_interface(this, solution, row_block, column_block, block)

       import :: lagrangian, field, matrix

       class(lagrangian), intent(in)    :: this
       class(field)     , intent(in)    :: solution
       integer          , intent(in)    :: row_block, column_block
       class(matrix)    , intent(inout) :: block

     end subroutine entries_interface

     !----------------------------------------------------------------!
     ! Interface for the adjoint estimate of the discretization error
     ! in the objective at the solution: the residual weighted by the
     ! multipliers.
     !----------------------------------------------------------------!

     impure function estimate_interface(this, solution) result(estimate)

       import :: lagrangian, field, dp

       class(lagrangian), intent(in) :: this
       class(field)     , intent(in) :: solution
       real(dp)                      :: estimate

     end function estimate_interface

     !----------------------------------------------------------------!
     ! Interface for the structure of the second partials, without their
     ! values: the unknowns in the global numbering (side A), and the
     ! entries of every block, the design block included (side B), each
     ! entry incident on its row and its column. Each unknown field has
     ! as many side-A members as number_of_basis_functions of the basis
     ! of its own manifold, read through its own manifold pointer, so a
     ! design on its own manifold is counted by its own basis. It is
     ! read afresh from the fields' manifolds at every call and kept by
     ! no one across an enrichment, so its side-A members are the values
     ! of the fields on the current basis, and extent, nonzeros and
     ! field_cost, which read it or its partition, agree with the basis.
     !
     ! An entry's row and column are the roles of its incidences: +1 on
     ! its row and -1 on its column. An entry on the diagonal has one
     ! incidence, +1, on the unknown that is both its row and its
     ! column.
     !
     ! The structure marks the blocks itself. Its first level of parts
     ! is the three blocks, MULTIPLIERS, STATES and DESIGN: part a owns
     ! the unknowns of block a. The extent of block a is the number of
     ! side-A members that part row_block owns. The nonzeros of block
     ! (row_block, column_block) are the entries whose row part a owns
     ! and whose column part b owns. The processor partition nests
     ! inside each block, through inner(part). This is the coupling
     ! that a partitioner reads.
     !----------------------------------------------------------------!

     impure function structure_interface(this) result(structure)

       import :: lagrangian, incidence_graph

       class(lagrangian)     , intent(in)  :: this
       class(incidence_graph), allocatable :: structure

     end function structure_interface

     !----------------------------------------------------------------!
     ! Interface for the stationary point of the Lagrangian, starting
     ! from the solution. On return it has the values at that point, in
     ! STATES, DESIGN and MULTIPLIERS, and its outcome is the
     ! stationarity, the estimate and the adjoint error left; nothing
     ! else is returned.
     !----------------------------------------------------------------!

     impure subroutine minimize_interface(this, problem, solution)

       import :: minimizer, lagrangian, field

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: problem
       class(field)     , intent(inout) :: solution

     end subroutine minimize_interface

     !----------------------------------------------------------------!
     ! Interface for the cost of minimizing the Lagrangian from the
     ! solution, on the solution's share. A minimizer may keep what its
     ! cost decides, as Newton's solver does.
     !----------------------------------------------------------------!

     impure function cost_interface(this, problem, solution) result(expense)

       import :: minimizer, lagrangian, field, cost

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: problem
       class(field)     , intent(in)    :: solution
       type(cost)                       :: expense

     end function cost_interface

     !----------------------------------------------------------------!
     ! Interface for the peak memory that a minimization of the
     ! Lagrangian from the solution holds. A minimizer may keep what
     ! its demand decides, as Newton's solver does.
     !----------------------------------------------------------------!

     impure function demand_interface(this, problem, solution) result(demand)

       import :: minimizer, lagrangian, field, memory

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: problem
       class(field)     , intent(in)    :: solution
       type(memory)                     :: demand

     end function demand_interface

     !----------------------------------------------------------------!
     ! Interface for the owner of each member of the problem, one of the
     ! machine's parts: the problem and the machine share one part
     ! relation.
     !----------------------------------------------------------------!

     pure subroutine owners_interface(this, problem, machine, owner)

       import :: partitioner, incidence_graph, hardware, int64

       class(partitioner)    , intent(in)               :: this
       class(incidence_graph), intent(in)               :: problem
       class(hardware)       , intent(in)               :: machine
       integer(int64)        , allocatable, intent(out) :: owner(:)

     end subroutine owners_interface

  end interface

  !=====================================================================!
  ! The assignment of what an operator makes of Lagrangians.
  !=====================================================================!

  interface assignment(=)
     module procedure assign_lagrangian
  end interface assignment(=)

  interface

     !----------------------------------------------------------------!
     ! Interface for the minimization of the Lagrangian from the
     ! solution, by the minimizer and the partitioner given, if any;
     ! its body is in operation_lagrangian_minimization.
     !
     ! guess gives the values that the minimization starts from. It is
     ! a field: the laws that the unknowns meet at the start, as omega
     ! % residual(u - f), with f a formula or the output of a network;
     ! or a solution found before, continuous or at points. An unknown
     ! that the laws do not read keeps its values in the solution.
     !----------------------------------------------------------------!

     recursive module impure subroutine minimize(this, solution, given_minimizer, given_partitioner, guess)
       class(lagrangian) , intent(in)            :: this
       class(field)      , intent(inout), target :: solution
       class(minimizer)  , intent(in), optional  :: given_minimizer
       class(partitioner), intent(in), optional  :: given_partitioner
       class(field)      , intent(in), optional  :: guess
     end subroutine minimize

     !----------------------------------------------------------------!
     ! Interface for the problem with its part relation; its body is in
     ! operation_lagrangian_partition, since it makes a structure.
     !----------------------------------------------------------------!

     module impure function partition(this, problem, machine) result(parted)
       class(partitioner)    , intent(in)  :: this
       class(incidence_graph), intent(in)  :: problem
       class(hardware)       , intent(in)  :: machine
       class(incidence_graph), allocatable :: parted
     end function partition

  end interface

contains

  !=====================================================================!
  ! Constructs the term of one law and its multiplier, <multiplier,
  ! law>, a Lagrangian by itself: the law is in constraints, the
  ! multiplier is lambda, and what this Lagrangian had before is gone.
  ! A residual of several laws is refused, since each law has a
  ! multiplier of its own. The multiplier is an unknown on the slice
  ! where the law applies. The law fixes one field, a state, unless it
  ! is an inequality, which fixes no field and reads only the design
  ! block.
  !=====================================================================!

  impure subroutine construct(this, law, multiplier)

    class(lagrangian), intent(inout) :: this
    class(residual)  , intent(in)    :: law
    class(field)     , intent(in)    :: multiplier

    if (size(law % laws) /= 1) error stop 'construct: each law has a multiplier of its own'

    if (allocated(this % objective))      deallocate(this % objective)
    if (allocated(this % constraints))      deallocate(this % constraints)
    if (allocated(this % lambda)) deallocate(this % lambda)

    allocate(this % constraints, source = law)
    allocate(this % lambda, source = multiplier)
    this % manifold => multiplier % manifold

  end subroutine construct

  !=====================================================================!
  ! problem = result, where result is what an operator made of
  ! Lagrangians: declared a field, it is a Lagrangian. The copy is made
  ! before the left side is released, so the right side may read it. A
  ! field without a law is an objective, which is added to a
  ! Lagrangian, not assigned to one.
  !=====================================================================!

  impure subroutine assign_lagrangian(left, right)

    class(lagrangian), allocatable, intent(inout) :: left
    class(field)     , intent(in)                 :: right
    class(lagrangian), allocatable                :: copy

    select type (right)
    class is (lagrangian)
       allocate(copy, source = right)
    class default

       error stop 'lagrangian: only a Lagrangian is assigned to one, as J + lambda * r'

    end select

    call move_alloc(copy, left)

  end subroutine assign_lagrangian

  !=====================================================================!
  ! Adds to the Lagrangian. The sum of two Lagrangians is their
  ! assembly: the objectives are added, and the laws of both apply. A
  ! field that both read is one unknown. Any other field is added to the
  ! objective. An empty Lagrangian takes the manifold of what is added.
  !=====================================================================!

  impure subroutine lagrangian_add(this, other)

    class(lagrangian), intent(inout) :: this
    class(field)     , intent(in)    :: other

    if (.not. associated(this % manifold)) this % manifold => other % manifold

    select type (other)
    class is (lagrangian)

       if (allocated(other % objective)) call this % add_objective(other % objective)

       call this % join_laws(other)

    class is (residual)

       error stop 'lagrangian: a law joins a Lagrangian with its multiplier, as lambda * r'

    class default
       call this % add_objective(other)
    end select

  end subroutine lagrangian_add

  !=====================================================================!
  ! Adds objective to the objective, which is zero until it has one.
  !=====================================================================!

  impure subroutine add_objective(this, objective)

    class(lagrangian), intent(inout) :: this
    class(field)     , intent(in)    :: objective

    objectives: if (allocated(this % objective)) then
       call this % objective % add(objective)
    else
       allocate(this % objective, source = objective)
    end if objectives

  end subroutine add_objective

  !=====================================================================!
  ! Joins the laws of other and their multipliers after those of this
  ! Lagrangian, in the order written. A term that both have, the same
  ! law with the same multiplier, enters once, so two objectives under
  ! one physics share its laws. That is not written yet: a multiplier
  ! that enters twice stops the program when its unknowns are read.
  !=====================================================================!

  impure subroutine join_laws(this, other)

    class(lagrangian), intent(inout) :: this
    class(lagrangian), intent(in)    :: other

    if (.not. allocated(other % constraints)) return

    constraints: if (allocated(this % constraints)) then

       call this % constraints % add(other % constraints)
       call this % lambda % add(other % lambda)

    else

       allocate(this % constraints, source = other % constraints)
       allocate(this % lambda, source = other % lambda)

    end if constraints

  end subroutine join_laws

  !=====================================================================!
  ! Scales the Lagrangian by factor: the objective is multiplied by
  ! factor, and the constraints by its magnitude, so that an inequality
  ! keeps its sense and a multiplier takes the sign. Every negative of
  ! a Lagrangian is made here.
  !=====================================================================!

  pure subroutine lagrangian_multiply(this, factor)

    class(lagrangian), intent(inout) :: this
    real(dp)         , intent(in)    :: factor

    if (allocated(this % objective)) call this % objective % multiply(factor)
    if (allocated(this % constraints)) call this % constraints % multiply(abs(factor))

  end subroutine lagrangian_multiply

  !=====================================================================!
  ! Adds a constant to the objective.
  !=====================================================================!

  pure subroutine lagrangian_add_constant(this, value)

    class(lagrangian), intent(inout) :: this
    real(dp)         , intent(in)    :: value

    if (.not. allocated(this % objective)) error stop 'lagrangian: a constant is added to an objective, and there is none'

    call this % objective % add_constant(value)

  end subroutine lagrangian_add_constant

  !=====================================================================!
  ! Multiplies the Lagrangian by other. The product of two Lagrangians
  ! is that of their objectives, and the laws of both apply. Any other
  ! field multiplies the objective and each law at every point.
  !=====================================================================!

  impure subroutine lagrangian_multiply_field(this, other)

    class(lagrangian), intent(inout) :: this
    class(field)     , intent(in)    :: other

    select type (other)
    class is (lagrangian)

       if (.not. (allocated(this % objective) .and. allocated(other % objective))) &
            & error stop 'lagrangian: the product of two Lagrangians is that of their objectives, and one has none'

       call this % objective % multiply_field(other % objective)
       call this % join_laws(other)

    class default

       if (allocated(this % objective)) call this % objective % multiply_field(other)
       if (allocated(this % constraints)) call this % constraints % multiply_field(other)

    end select

  end subroutine lagrangian_multiply_field

  !=====================================================================!
  ! Divides the Lagrangian by other. The quotient of two Lagrangians is
  ! that of their objectives, and the laws of both apply. Any other
  ! field divides the objective and each law at every point.
  !=====================================================================!

  impure subroutine lagrangian_divide_field(this, other)

    class(lagrangian), intent(inout) :: this
    class(field)     , intent(in)    :: other

    select type (other)
    class is (lagrangian)

       if (.not. (allocated(this % objective) .and. allocated(other % objective))) &
            & error stop 'lagrangian: the quotient of two Lagrangians is that of their objectives, and one has none'

       call this % objective % divide_field(other % objective)
       call this % join_laws(other)

    class default

       if (allocated(this % objective)) call this % objective % divide_field(other)
       if (allocated(this % constraints)) call this % constraints % divide_field(other)

    end select

  end subroutine lagrangian_divide_field

  !=====================================================================!
  ! Raises the objective to exponent; the laws apply as they are.
  !=====================================================================!

  pure subroutine lagrangian_raise(this, exponent)

    class(lagrangian), intent(inout) :: this
    real(dp)         , intent(in)    :: exponent

    if (.not. allocated(this % objective)) &
         & error stop 'lagrangian: the power of a Lagrangian is that of its objective, and there is none'

    call this % objective % raise(exponent)

  end subroutine lagrangian_raise

  !=====================================================================!
  ! Transforms the objective by a function of it; the laws apply as they
  ! are.
  !=====================================================================!

  pure subroutine lagrangian_transform(this, operation, number, other)

    class(lagrangian), intent(inout)        :: this
    integer          , intent(in)           :: operation
    real(dp)         , intent(in), optional :: number
    class(field)     , intent(in), optional :: other

    if (.not. allocated(this % objective)) &
         & error stop 'lagrangian: a function of a Lagrangian is that of its objective, and there is none'

    call this % objective % transform(operation, number, other)

  end subroutine lagrangian_transform

  !=====================================================================!
  ! The derivative along a coordinate, or along several: that of the
  ! objective, and that of each law, with its multiplier.
  !=====================================================================!

  impure function lagrangian_slope(this, coordinate) result(slope)

    class(lagrangian), intent(in)  :: this
    class(field)     , intent(in)  :: coordinate
    class(field)     , allocatable :: slope

    error stop 'lagrangian_slope: its body is not written yet; the interface states only its contract'

  end function lagrangian_slope

  !=====================================================================!
  ! Restricts the Lagrangian onto omega. The restriction keeps the
  ! operators, so it is that of the objective, of each law and of each
  ! multiplier.
  !=====================================================================!

  impure function lagrangian_restriction(this, omega) result(mapped)

    class(lagrangian), intent(in)         :: this
    class(manifold)  , intent(in), target :: omega
    class(field)     , allocatable        :: mapped
    class(field)     , allocatable        :: multipliers
    class(lagrangian), allocatable        :: problem

    if (.not. allocated(this % constraints)) error stop 'lagrangian_restriction: that of an objective without laws is not written yet'

    ! A Lagrangian of the kind of omega, with every law and multiplier
    allocate(multipliers, source = this % lambda % restriction(omega))
    problem               = multipliers * omega % residual(multipliers)
    problem % constraints = this % constraints % restriction(omega)
    problem % manifold => omega

    if (allocated(this % objective)) call problem % add(this % objective % restriction(omega))

    call move_alloc(problem, mapped)

  end function lagrangian_restriction

  !=====================================================================!
  ! Prolongs the Lagrangian onto omega. The prolongation keeps the
  ! operators, so it is that of the objective, of each law and of each
  ! multiplier.
  !=====================================================================!

  impure function lagrangian_prolongation(this, omega) result(mapped)

    class(lagrangian), intent(in)         :: this
    class(manifold)  , intent(in), target :: omega
    class(field)     , allocatable        :: mapped
    class(field)     , allocatable        :: multipliers
    class(lagrangian), allocatable        :: problem

    if (.not. allocated(this % constraints)) error stop 'lagrangian_prolongation: that of an objective without laws is not written yet'

    ! A Lagrangian of the kind of omega, with every law and multiplier
    allocate(multipliers, source = this % lambda % prolongation(omega))
    problem               = multipliers * omega % residual(multipliers)
    problem % constraints = this % constraints % prolongation(omega)
    problem % manifold => omega

    if (allocated(this % objective)) call problem % add(this % objective % prolongation(omega))

    call move_alloc(problem, mapped)

  end function lagrangian_prolongation

  !=====================================================================!
  ! The Lagrangian, where its unknowns have the values of those of the
  ! solution: the objective, and each law with its multiplier.
  !=====================================================================!

  impure function lagrangian_value(this, solution) result(value)

    class(lagrangian), intent(in)  :: this
    class(field)     , intent(in)  :: solution
    class(field)     , allocatable :: value

    error stop 'lagrangian_value: its body is not written yet; the interface states only its contract'

  end function lagrangian_value

  !=====================================================================!
  ! Gives the unknowns of the solution the values that they have at the
  ! minimum of this Lagrangian.
  !=====================================================================!

  recursive impure subroutine lagrangian_provide_values(this, solution)

    class(lagrangian), intent(in)    :: this
    class(field)     , intent(inout) :: solution
    class(field)     , allocatable   :: minimum

    allocate(minimum, source = this % unknowns())
    call this % minimize(minimum)
    call minimum % provide_values(solution)

  end subroutine lagrangian_provide_values

  !=====================================================================!
  ! The number of a Lagrangian whose laws hold: that of its objective.
  !=====================================================================!

  pure function lagrangian_values(this) result(values)

    class(lagrangian), intent(in)  :: this
    real(dp)         , allocatable :: values(:)

    if (.not. allocated(this % objective)) error stop 'lagrangian: its number is that of an objective, and there is none'

    values = this % objective % values()

  end function lagrangian_values

end module operation_lagrangian
