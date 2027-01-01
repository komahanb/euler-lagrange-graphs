!=====================================================================!
! Module for the Lagrangian, problem = objective + <lambda,
! constraints>, and for the three abstractions that act on it and that
! it names: the minimizer, the partitioner and the network, which learns
! the solutions. A Lagrangian is a scalar field. It is composed of
! terms: construct makes the term of one law and its multiplier, a
! Lagrangian by itself, and lambda * constraints is that term written by
! the operator. The objective and the terms are added into one
! Lagrangian, problem = objective + lambda * constraints. The sum of two
! Lagrangians is their assembly, with their shared fields identified.
!
! The terms are the only statement; the blocks are deduced, and nothing
! is flagged. The law of a term fixes one field. The multiplier is
! identified by its term, a field is fixed when the law of a term fixes
! it, and every other one that the objective or a law reads is free. An
! inequality, a law at most zero with its multiplier at least zero,
! fixes no field, and is a condition on the free block alone.
!
! The Lagrangian states facts: its partial over all three blocks alike,
! the action of its second partials, their entries into a
! matrix that the solver owns, its projection error, which is its
! own discretization error, and the structure of its second partials,
! which the partitioner and the cost model read. It names no hardware.
!
! The Lagrangian, the minimizer, the partitioner and the network name
! each other (problem % minimize(solution, given_minimizer,
! given_partitioner, guess, given_network)), so they share one module.
! The body of minimize names the solvers, which name the Lagrangian, so
! it is in a submodule, operation_lagrangian_minimization. The bodies of
! the network are in operation_network.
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
  public :: lagrangian, minimizer, partitioner, network, MULTIPLIERS, FIXED, FREE, entries_interface
  public :: assignment(=)

  ! The three blocks of the fields, treated alike
  integer, parameter :: MULTIPLIERS = 1   ! the multipliers lambda, one a law
  integer, parameter :: FIXED       = 2   ! the fields that the laws fix
  integer, parameter :: FREE        = 3   ! every other field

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
  ! multiplier is a field, so its scale and its sign are free, and
  ! every stationary point is one of the operator taken on the values
  ! everywhere. That operator has others, where a value is zero and the
  ! laws need not hold, so it is not the one meant here. A term alone
  ! has no objective, so it is neither multiplied by another
  ! Lagrangian, nor divided by one, nor raised.
  !
  ! A Lagrangian on the points of a manifold is the one prolonged onto
  ! the manifold that its points are on, the origin of its manifold, at
  ! the fields prolonged: L_h(z_h) = L(P z_h). So by the chain rule each
  ! fact that it states is that of the prolonged one there, restricted
  ! back. Its partial is so by field, and the six others are written
  ! once here; a kind on a manifold that is not the points of another
  ! states its own.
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
     procedure, non_overridable :: transform      => lagrangian_transform        ! a function of the objective, the laws as they are
     procedure, non_overridable :: slope          => lagrangian_slope            ! the slope of the objective and of each law
     procedure, non_overridable :: restriction    => lagrangian_restriction      ! the objective, the laws and the multipliers, on omega
     procedure, non_overridable :: prolongation   => lagrangian_prolongation     ! the objective, the laws and the multipliers, on omega
     procedure, non_overridable :: value          => lagrangian_value            ! the objective and each term, at the values of the solution
     procedure, non_overridable :: values         => lagrangian_values           ! the number of the objective
     procedure, non_overridable :: provide_values => lagrangian_provide_values   ! those of its minimum
     procedure, private         :: map            => lagrangian_map              ! restricted or prolonged
     procedure, private         :: add_objective
     procedure, private         :: join_laws

     ! The facts the Lagrangian states, beside its partial, dL/dz over
     ! the three blocks alike, which is bound in field. A kind states
     ! its own, and one on the points of a manifold has those of the
     ! one prolonged onto that manifold
     procedure :: fields                 => lagrangian_fields                   ! its fields, as one
     procedure :: second_partial         => lagrangian_second_partial           ! the action on direction
     procedure :: block_entries          => lagrangian_block_entries            ! block (row_block, column_block) of the second partials
     procedure :: preconditioner_entries => lagrangian_preconditioner_entries   ! its leading part
     procedure :: projection_error       => lagrangian_projection_error         ! what the basis leaves out, in the objective
     procedure :: structure              => lagrangian_structure                ! the entries' places, all blocks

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

  !=====================================================================!
  ! Type that models a network, which learns the solutions of a family
  ! of problems, such as one motion at several dampings, and gives each
  ! problem its first guess. It learns beside the problem: its laws are
  ! added to the Lagrangian of the problem, and the sum is minimized.
  !
  !      output = sum of weight * unit
  !      joined = problem - integral(response * unit * state)
  !             + response * (unit_products * weight - state_products).
  !
  ! The output is that of one state, a field that the laws of the
  ! problem fix. Its law is that it equals the state against each unit,
  ! over this problem and all before it, so the weights fit all of the
  ! solutions by least squares. The products are what the network keeps
  ! of the problems before. The response is the multiplier of a weight.
  ! Nothing in the problem reads a weight, so each response is zero, and
  ! no value and no derivative of the problem changes.
  !
  ! The guess is the solution before, and the change of the output from
  ! the inputs of that problem to those of this one. How a state changes
  ! with n inputs is told by n + 1 solutions, so until then the guess is
  ! the solution before alone.
  !
  ! Its inputs are the coordinates of the problem and the numbers that
  ! the laws of the problem give, such as a damping. Another kind of
  ! network extends this one, and states its own inputs and units.
  !=====================================================================!

  type :: network

     integer                      :: num_units     = 10          ! of each output
     integer                      :: num_solutions = 0           ! that it has learned
     real(dp)                     :: least_product = 1.0e-6_dp   ! of a unit with itself, so that two nearly alike are told apart
     class(residual), allocatable :: states                      ! the fields that it learns, each on its manifold
     real(dp)       , allocatable :: input_number(:)             ! that the laws of this problem give, such as a damping
     real(dp)       , allocatable :: input_scale(:)              ! the same numbers in the first problem
     class(manifold), allocatable :: weight_manifold             ! without a coordinate, since a weight is a number
     class(field)   , allocatable :: solution                    ! the last one that it learned
     real(dp)       , allocatable :: weights(:,:)                ! of each unit, for each state
     real(dp)       , allocatable :: unit_products(:,:)          ! of its units with each other, summed over the problems
     real(dp)       , allocatable :: state_products(:,:)         ! of its units with each state, summed over the problems

   contains

     procedure                  :: connect        ! reads the states and the inputs of a problem
     procedure                  :: unit           ! one of its units, a field
     procedure, non_overridable :: position       ! of a unit, along one of the directions that they fill
     procedure, non_overridable :: weight_field   ! of one unit for one state, or its multiplier
     procedure, non_overridable :: output         ! the sum of the units, for one state
     procedure, non_overridable :: add_products   ! of its units, at the inputs of a problem
     procedure, non_overridable :: add_laws       ! its own, to the Lagrangian of a problem
     procedure, non_overridable :: outputs        ! one a state
     procedure, non_overridable :: add_change     ! of the outputs, to a solution
     procedure, non_overridable :: learn          ! the weights and the products at a solution
     procedure, non_overridable :: minimize => network_minimize

  end type network

  abstract interface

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
     ! Interface for the stationary point of the Lagrangian, starting
     ! from the solution. On return it has the values at that point, in
     ! FIXED, FREE and MULTIPLIERS, and its outcome is the
     ! stationarity, the projection error and the adjoint error left;
     ! nothing
     ! else is returned.
     !----------------------------------------------------------------!

     impure subroutine minimize_interface(this, problem, solution)

       import :: minimizer, lagrangian, field

       class(minimizer) , intent(inout)      :: this
       class(lagrangian), intent(in), target :: problem
       class(field)     , intent(inout)      :: solution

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
     ! a field: the laws that the fields meet at the start, as omega
     ! % residual(u - f), with f a formula or the output of a network;
     ! or a solution found before, continuous or at points. A field
     ! that the laws do not read keeps its values in the solution.
     !
     ! given_network learns the solution beside the problem. guess is
     ! read for its first problem alone, since it gives the first guess
     ! of every other.
     !----------------------------------------------------------------!

     recursive module impure subroutine minimize(this, solution, given_minimizer, given_partitioner, guess, given_network)
       class(lagrangian) , intent(in)              :: this
       class(field)      , intent(inout), target   :: solution
       class(minimizer)  , intent(in)   , optional :: given_minimizer
       class(partitioner), intent(in)   , optional :: given_partitioner
       class(field)      , intent(in)   , optional :: guess
       class(network)    , intent(inout), optional :: given_network
     end subroutine minimize

     !----------------------------------------------------------------!
     ! Interface for what the network reads in the problem: the states,
     ! and the numbers that its laws give; its body and those of the
     ! units are in operation_network_units, since they read the kind of
     ! the fields.
     !----------------------------------------------------------------!

     module impure subroutine connect(this, problem, solution)
       class(network)   , intent(inout) :: this
       class(lagrangian), intent(in)    :: problem
       class(field)     , intent(inout) :: solution
     end subroutine connect

     !----------------------------------------------------------------!
     ! Interface for one unit of the network, a field on the manifold of
     ! the states.
     !----------------------------------------------------------------!

     module impure function unit(this, item) result(response)
       class(network), intent(in)  :: this
       integer       , intent(in)  :: item
       class(field)  , allocatable :: response
     end function unit

     !----------------------------------------------------------------!
     ! Interface for the position of a unit along one of the directions
     ! that the units fill evenly, from 0 to 1.
     !----------------------------------------------------------------!

     module pure function position(this, item, direction, num_directions)
       class(network), intent(in) :: this
       integer       , intent(in) :: item, direction, num_directions
       real(dp)                   :: position
     end function position

     !----------------------------------------------------------------!
     ! Interface for the field of this name of one unit for one state:
     ! its weight, or the multiplier of the weight, its response.
     !----------------------------------------------------------------!

     module impure function weight_field(this, name, item, state) result(quantity)
       class(network)  , intent(in), target :: this
       character(len=*), intent(in)         :: name
       integer         , intent(in)         :: item, state
       class(field)    , allocatable        :: quantity
     end function weight_field

     !----------------------------------------------------------------!
     ! Interface for the output for one state: the units, each times its
     ! field of this name, or its weight as learned without a name.
     !----------------------------------------------------------------!

     module impure function output(this, state, name) result(response)
       class(network)  , intent(in), target   :: this
       integer         , intent(in)           :: state
       character(len=*), intent(in), optional :: name
       class(field)    , allocatable          :: response
     end function output

     !----------------------------------------------------------------!
     ! Interface for the products of the units at the inputs of this
     ! problem, added to those of the problems before.
     !----------------------------------------------------------------!

     module impure subroutine add_products(this, solution)
       class(network), intent(inout), target :: this
       class(field)  , intent(in)            :: solution
     end subroutine add_products

     !----------------------------------------------------------------!
     ! Interface for the laws of the network, added to the problem.
     !----------------------------------------------------------------!

     module impure subroutine add_laws(this, problem)
       class(network)   , intent(in), target :: this
       class(lagrangian), intent(inout)      :: problem
     end subroutine add_laws

     !----------------------------------------------------------------!
     ! Interface for the outputs, one a state.
     !----------------------------------------------------------------!

     module impure function outputs(this) result(laws)
       class(network) , intent(in), target :: this
       class(residual), allocatable        :: laws
     end function outputs

     !----------------------------------------------------------------!
     ! Interface for the change of the outputs from the former ones,
     ! added to the states of the solution.
     !----------------------------------------------------------------!

     module impure subroutine add_change(this, solution, former_outputs)
       class(network) , intent(in), target :: this
       class(field)   , intent(inout)      :: solution
       class(residual), intent(in), target :: former_outputs
     end subroutine add_change

     !----------------------------------------------------------------!
     ! Interface for learning a solution, which has the weights.
     !----------------------------------------------------------------!

     module impure subroutine learn(this, solution)
       class(network), intent(inout), target :: this
       class(field)  , intent(in)            :: solution
     end subroutine learn

     !----------------------------------------------------------------!
     ! Interface for the minimization of a problem with the network
     ! beside it.
     !----------------------------------------------------------------!

     recursive module impure subroutine network_minimize(this, problem, solution, given_minimizer, given_partitioner, guess)
       class(network)    , intent(inout)        :: this
       class(lagrangian) , intent(in)           :: problem
       class(field)      , intent(inout)        :: solution
       class(minimizer)  , intent(in), optional :: given_minimizer
       class(partitioner), intent(in), optional :: given_partitioner
       class(field)      , intent(in), optional :: guess
     end subroutine network_minimize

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
  ! multiplier of its own. The multiplier is a field on the slice
  ! where the law applies. The law fixes one field, unless it is an
  ! inequality, which fixes no field and reads only the free block.
  !=====================================================================!

  impure subroutine construct(this, law, multiplier)

    class(lagrangian), intent(inout) :: this
    class(residual)  , intent(in)    :: law
    class(field)     , intent(in)    :: multiplier

    if (law % num_laws() /= 1) error stop 'construct: each law has a multiplier of its own'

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
  ! field that both read is one field. Any other field is added to the
  ! objective. The laws and the objective come in either order: a
  ! Lagrangian has the manifold of the first integral of its objective,
  ! and that of its first law until it has an objective.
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
       this % manifold => objective % manifold

    end if objectives

  end subroutine add_objective

  !=====================================================================!
  ! Joins the laws of other and their multipliers after those of this
  ! Lagrangian, in the order written. A term that both have, the same
  ! law with the same multiplier, enters once, so two objectives under
  ! one physics share its laws. That is not written yet: a multiplier
  ! that enters twice stops the program when its fields are read.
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
  ! Restricts or prolongs the Lagrangian onto omega. Both maps keep the
  ! operators, so it is that of the objective, of each law and of each
  ! multiplier.
  !=====================================================================!

  impure function lagrangian_map(this, omega, is_restriction) result(mapped)

    class(lagrangian), intent(in)         :: this
    class(manifold)  , intent(in), target :: omega
    logical          , intent(in)         :: is_restriction
    class(field)     , allocatable        :: mapped
    class(field)     , allocatable        :: multipliers
    class(lagrangian), allocatable        :: problem

    if (.not. allocated(this % constraints)) error stop 'lagrangian_map: that of an objective without laws is not written yet'

    ! A Lagrangian of the kind of omega, with every law and multiplier
    if (is_restriction)       allocate(multipliers, source = this % lambda % restriction(omega))
    if (.not. is_restriction) allocate(multipliers, source = this % lambda % prolongation(omega))

    problem = multipliers * omega % residual(multipliers)

    if (is_restriction)       problem % constraints = this % constraints % restriction(omega)
    if (.not. is_restriction) problem % constraints = this % constraints % prolongation(omega)

    objective: if (allocated(this % objective)) then

       if (is_restriction)       call problem % add(this % objective % restriction(omega))
       if (.not. is_restriction) call problem % add(this % objective % prolongation(omega))

    end if objective

    problem % manifold => omega

    call move_alloc(problem, mapped)

  end function lagrangian_map

  !=====================================================================!
  ! Restricts the Lagrangian onto omega.
  !=====================================================================!

  impure function lagrangian_restriction(this, omega) result(mapped)

    class(lagrangian), intent(in)         :: this
    class(manifold)  , intent(in), target :: omega
    class(field)     , allocatable        :: mapped

    allocate(mapped, source = this % map(omega, is_restriction = .true.))

  end function lagrangian_restriction

  !=====================================================================!
  ! Prolongs the Lagrangian onto omega.
  !=====================================================================!

  impure function lagrangian_prolongation(this, omega) result(mapped)

    class(lagrangian), intent(in)         :: this
    class(manifold)  , intent(in), target :: omega
    class(field)     , allocatable        :: mapped

    allocate(mapped, source = this % map(omega, is_restriction = .false.))

  end function lagrangian_prolongation

  !=====================================================================!
  ! The fields, deduced from the statement: the multipliers lambda in
  ! MULTIPLIERS, the field that the law of each term fixes in FIXED, and
  ! every other field that the objective or the constraints read in
  ! FREE. A field read twice is one field. An inequality that reads a
  ! fixed field is refused, since an inequality is a condition on the
  ! free block alone.
  !=====================================================================!

  recursive impure function lagrangian_fields(this) result(solution)

    class(lagrangian), intent(in)  :: this
    class(field)     , allocatable :: solution, whole_solution
    class(lagrangian), allocatable :: problem

    if (.not. allocated(this % manifold % origin)) error stop 'lagrangian_fields: those of a Lagrangian on a manifold that is not the points of another are its own'

    problem = this % prolongation(this % manifold % origin)
    allocate(whole_solution, source = problem % fields())
    allocate(solution, source = whole_solution % restriction(this % manifold))

  end function lagrangian_fields

  !=====================================================================!
  ! The action of the second partials of the Lagrangian on direction.
  !=====================================================================!

  recursive impure function lagrangian_second_partial(this, solution, direction) result(action)

    class(lagrangian), intent(in)  :: this
    class(field)     , intent(in)  :: solution, direction
    class(field)     , allocatable :: action, whole_action
    class(lagrangian), allocatable :: problem

    if (.not. allocated(this % manifold % origin)) error stop 'lagrangian_second_partial: that of a Lagrangian on a manifold that is not the points of another is its own'

    problem = this % prolongation(this % manifold % origin)
    allocate(whole_action, source = problem % second_partial(solution % prolongation(problem % manifold), direction % prolongation(problem % manifold)))
    allocate(action, source = whole_action % restriction(this % manifold))

  end function lagrangian_second_partial

  !=====================================================================!
  ! The entries of block (row_block, column_block) at the solution,
  ! added into block, the block's matrix in its form, in the block's own
  ! rows and columns.
  !=====================================================================!

  recursive impure subroutine lagrangian_block_entries(this, solution, row_block, column_block, block)

    class(lagrangian), intent(in)    :: this
    class(field)     , intent(in)    :: solution
    integer          , intent(in)    :: row_block, column_block
    class(matrix)    , intent(inout) :: block
    class(lagrangian), allocatable   :: problem

    if (.not. allocated(this % manifold % origin)) error stop 'lagrangian_block_entries: those of a Lagrangian on a manifold that is not the points of another are its own'

    problem = this % prolongation(this % manifold % origin)
    call problem % block_entries(solution % prolongation(problem % manifold), row_block, column_block, block)

  end subroutine lagrangian_block_entries

  !=====================================================================!
  ! The entries of the leading part of block (row_block, column_block)
  ! at the solution, added into block.
  !=====================================================================!

  recursive impure subroutine lagrangian_preconditioner_entries(this, solution, row_block, column_block, block)

    class(lagrangian), intent(in)    :: this
    class(field)     , intent(in)    :: solution
    integer          , intent(in)    :: row_block, column_block
    class(matrix)    , intent(inout) :: block
    class(lagrangian), allocatable   :: problem

    if (.not. allocated(this % manifold % origin)) error stop 'lagrangian_preconditioner_entries: those of a Lagrangian on a manifold that is not the points of another are its own'

    problem = this % prolongation(this % manifold % origin)
    call problem % preconditioner_entries(solution % prolongation(problem % manifold), row_block, column_block, block)

  end subroutine lagrangian_preconditioner_entries

  !=====================================================================!
  ! The projection error of the Lagrangian at the solution: what the
  ! basis leaves out of the solution of the basis of one degree more,
  ! over the three blocks alike, measured in the second partials of L.
  ! It is the discretization error in the objective. It is never below
  ! the rounding of the terms that the Lagrangian adds, which is
  ! returned when it is asked for.
  !=====================================================================!

  recursive impure function lagrangian_projection_error(this, solution, rounding) result(projection_error)

    class(lagrangian), intent(in)            :: this
    class(field)     , intent(in)            :: solution
    real(dp)         , intent(out), optional :: rounding
    real(dp)                                 :: projection_error
    class(lagrangian), allocatable           :: problem

    if (.not. allocated(this % manifold % origin)) error stop 'lagrangian_projection_error: that of a Lagrangian on a manifold that is not the points of another is its own'

    problem          = this % prolongation(this % manifold % origin)
    projection_error = problem % projection_error(solution % prolongation(problem % manifold), rounding)

  end function lagrangian_projection_error

  !=====================================================================!
  ! The structure of the second partials, without their values: the
  ! fields in the global numbering (side A), and the entries of every
  ! block, the free one included (side B), each entry incident on its
  ! row and its column. Each field has as many side-A members as
  ! number_of_basis_functions of the basis of its own manifold, read
  ! through its own manifold pointer, so a field on another manifold is
  ! counted by its own basis. It is read afresh from the fields'
  ! manifolds at every call and kept by no one across an enrichment, so
  ! its side-A members are the values of the fields on the current
  ! basis, and extent, nonzeros and field_cost, which read it or its
  ! partition, agree with the basis.
  !
  ! An entry's row and column are the roles of its incidences: +1 on its
  ! row and -1 on its column. An entry on the diagonal has one
  ! incidence, +1, on the field that is both its row and its column.
  !
  ! The structure marks the blocks itself. Its first level of parts is
  ! the three blocks, MULTIPLIERS, FIXED and FREE: part a owns the
  ! fields of block a. The extent of block a is the number of side-A
  ! members that part row_block owns. The nonzeros of block (row_block,
  ! column_block) are the entries whose row part a owns and whose column
  ! part b owns. The processor partition nests inside each block,
  ! through inner(part). This is the coupling that a partitioner reads.
  !
  ! That of a Lagrangian that was restricted is that of the whole one,
  ! since each of its numbers is that of one basis function.
  !=====================================================================!

  recursive impure function lagrangian_structure(this) result(structure)

    class(lagrangian)     , intent(in)  :: this
    class(incidence_graph), allocatable :: structure
    class(lagrangian)     , allocatable :: problem

    if (.not. allocated(this % manifold % origin)) error stop 'lagrangian_structure: that of a Lagrangian on a manifold that is not the points of another is its own'

    problem = this % prolongation(this % manifold % origin)
    allocate(structure, source = problem % structure())

  end function lagrangian_structure

  !=====================================================================!
  ! The Lagrangian, where its fields have the values of those of the
  ! solution: the objective, and each law with its multiplier. It is the
  ! value of its integral, the one whose partial is dL/dz.
  !=====================================================================!

  impure function lagrangian_value(this, solution) result(value)

    class(lagrangian), intent(in)  :: this
    class(field)     , intent(in)  :: solution
    class(field)     , allocatable :: value, total

    allocate(total, source = this % manifold % portion_integral(this))
    allocate(value, source = total % value(solution))

  end function lagrangian_value

  !=====================================================================!
  ! Gives the fields of the solution the values that they have at the
  ! minimum of this Lagrangian.
  !=====================================================================!

  recursive impure subroutine lagrangian_provide_values(this, solution)

    class(lagrangian), intent(in)    :: this
    class(field)     , intent(inout) :: solution
    class(field)     , allocatable   :: minimum

    allocate(minimum, source = this % fields())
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
