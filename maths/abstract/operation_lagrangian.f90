!=====================================================================!
! Module for the Lagrangian, L = J + <lambda, r>, and for the two
! abstractions that act on it and that it names: the minimizer and the
! partitioner. A Lagrangian is a scalar field. It is composed of terms:
! construct makes the term of one law and its multiplier, a Lagrangian
! by itself, and lambda * r is that term written by the operator. The
! objective and the terms are added into one Lagrangian, L = J + lambda
! * r. The sum of two Lagrangians is their assembly, with their shared
! unknowns identified.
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
! The Lagrangian, the minimizer and the partitioner name each other (L
! % minimize(solution, given_minimizer, given_partitioner, guess)), so
! they share one module. The body of minimize names the solvers, which
! name the Lagrangian, so it is in a submodule,
! operation_lagrangian_minimization.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_lagrangian

  use iso_fortran_env   , only : dp => real64, int64
  use operation_field   , only : field, residual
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
  !      lambda * r        the term of a law and its multiplier
  !      J + L, J - L      the objective of L, added or subtracted
  !      K + L, K - L      the objectives added or subtracted
  !      K * L, K / L      the objectives multiplied or divided
  !      L ** n            the objective, raised
  !      a * L, L / a      J and r, scaled by a number or a field a.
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

     class(field)   , allocatable :: J        ! the objective
     class(residual), allocatable :: r        ! the laws
     class(field)   , allocatable :: lambda   ! their multipliers, one a law

   contains

     ! The statement of the Lagrangian
     procedure, non_overridable :: construct                                     ! the term of a law and its multiplier
     procedure, non_overridable :: add            => lagrangian_add              ! a Lagrangian assembled, or an objective added
     procedure, non_overridable :: multiply       => lagrangian_multiply         ! J and r scaled, r by the magnitude
     procedure, non_overridable :: add_constant   => lagrangian_add_constant     ! a constant added to J
     procedure, non_overridable :: multiply_field => lagrangian_multiply_field   ! J multiplied, the laws of both
     procedure, non_overridable :: divide_field   => lagrangian_divide_field     ! J divided, the laws of both
     procedure, non_overridable :: raise          => lagrangian_raise            ! J raised, the laws as they are
     procedure, non_overridable :: derivative     => lagrangian_derivative       ! the derivative of J and of each law
     procedure, non_overridable :: dot            => lagrangian_dot              ! the product: L has one component
     procedure, non_overridable :: value          => lagrangian_value            ! J and each term, at the values of the solution
     procedure, non_overridable :: values         => lagrangian_values           ! the number of J
     procedure, non_overridable :: provide_values => lagrangian_provide_values   ! those of its minimum
     procedure, private         :: add_objective
     procedure, private         :: join_laws

     ! The facts the Lagrangian states, beside the one of every field:
     ! its partial is dL/dz, over the three blocks alike
     procedure(unknowns_interface)      , deferred :: unknowns                 ! every unknown, one field
     procedure(second_partial_interface), deferred :: second_partial           ! the action on v
     procedure(entries_interface)       , deferred :: block_entries            ! block (a, b) of the second partials
     procedure(entries_interface)       , deferred :: preconditioner_entries   ! its leading part
     procedure(estimate_interface)      , deferred :: estimate                 ! the error of the discretization
     procedure(structure_interface)     , deferred :: structure                ! the entries' places, all blocks

     ! The minimization, by the minimizer and the partitioner given, or
     ! by those of least cost; the basis is enriched by the
     ! residual of L against the goal error. Written once for both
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
     ! multipliers lambda in MULTIPLIERS, the field that the law of each
     ! term fixes in STATES, and every other field that J or r reads in
     ! DESIGN. A field read twice is one unknown. An inequality that
     ! reads a state is refused, since an inequality is a condition on
     ! the design block alone.
     !----------------------------------------------------------------!

     impure function unknowns_interface(this) result(solution)

       import :: lagrangian, field

       class(lagrangian), intent(in)  :: this
       class(field)     , allocatable :: solution

     end function unknowns_interface

     !----------------------------------------------------------------!
     ! Interface for the action of the second partials of L on v.
     !----------------------------------------------------------------!

     impure function second_partial_interface(this, solution, v) result(Hv)

       import :: lagrangian, field

       class(lagrangian), intent(in)  :: this
       class(field)     , intent(in)  :: solution, v
       class(field)     , allocatable :: Hv

     end function second_partial_interface

     !----------------------------------------------------------------!
     ! Interface for the entries of block (a, b) at the solution, added
     ! into block, the block's matrix in its form, in the block's own
     ! rows and columns.
     !----------------------------------------------------------------!

     pure subroutine entries_interface(this, solution, a, b, block)

       import :: lagrangian, field, matrix

       class(lagrangian), intent(in)    :: this
       class(field)     , intent(in)    :: solution
       integer          , intent(in)    :: a, b
       class(matrix)    , intent(inout) :: block

     end subroutine entries_interface

     !----------------------------------------------------------------!
     ! Interface for the adjoint estimate of the discretization error
     ! in the objective at the solution: the residual weighted by the
     ! multipliers.
     !----------------------------------------------------------------!

     pure function estimate_interface(this, solution) result(estimate)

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
     ! side-A members that part a owns. The nonzeros of block (a, b) are
     ! the entries whose row part a owns and whose column part b owns.
     ! The processor partition nests inside each block, through
     ! inner(part). This is the coupling that a partitioner reads.
     !----------------------------------------------------------------!

     impure function structure_interface(this) result(structure)

       import :: lagrangian, incidence_graph

       class(lagrangian)     , intent(in)  :: this
       class(incidence_graph), allocatable :: structure

     end function structure_interface

     !----------------------------------------------------------------!
     ! Interface for the stationary point of L, starting from the
     ! solution. On return it has the values at that point, in STATES,
     ! DESIGN and MULTIPLIERS, and its outcome is the stationarity, the
     ! estimate and the adjoint error left; nothing else is returned.
     !----------------------------------------------------------------!

     impure subroutine minimize_interface(this, L, solution)

       import :: minimizer, lagrangian, field

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: L
       class(field)     , intent(inout) :: solution

     end subroutine minimize_interface

     !----------------------------------------------------------------!
     ! Interface for the cost of minimizing L from the solution, on the
     ! solution's share. A minimizer may keep what its cost decides, as
     ! Newton's solver does.
     !----------------------------------------------------------------!

     impure function cost_interface(this, L, solution) result(expense)

       import :: minimizer, lagrangian, field, cost

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: L
       class(field)     , intent(in)    :: solution
       type(cost)                       :: expense

     end function cost_interface

     !----------------------------------------------------------------!
     ! Interface for the peak memory that a minimization of L from the
     ! solution holds. A minimizer may keep what its demand decides, as
     ! Newton's solver does.
     !----------------------------------------------------------------!

     impure function demand_interface(this, L, solution) result(demand)

       import :: minimizer, lagrangian, field, memory

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: L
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
     ! Interface for the minimization of L from the solution, by the
     ! minimizer and the partitioner given, if any; its body is in
     ! operation_lagrangian_minimization.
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
  ! law>, a Lagrangian by itself: the law is r, the multiplier is
  ! lambda, and what this Lagrangian had before is gone. A residual of
  ! several laws is refused, since each law has a multiplier of its own.
  ! The multiplier is an unknown on the slice where the law applies. The
  ! law fixes one field, a state, unless it is an inequality, which
  ! fixes no field and reads only the design block.
  !=====================================================================!

  impure subroutine construct(this, law, multiplier)

    class(lagrangian), intent(inout) :: this
    class(residual)  , intent(in)    :: law
    class(field)     , intent(in)    :: multiplier

    if (size(law % laws) /= 1) error stop 'construct: each law has a multiplier of its own'

    if (allocated(this % J))      deallocate(this % J)
    if (allocated(this % r))      deallocate(this % r)
    if (allocated(this % lambda)) deallocate(this % lambda)

    allocate(this % r, source = law)
    allocate(this % lambda, source = multiplier)
    this % manifold => multiplier % manifold

  end subroutine construct

  !=====================================================================!
  ! L = f, where f is what an operator made of Lagrangians: declared a
  ! field, it is a Lagrangian. The copy is made before the left side is
  ! released, so the right side may read it. A field without a law is an
  ! objective, which is added to a Lagrangian, not assigned to one.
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

       if (allocated(other % J)) call this % add_objective(other % J)

       call this % join_laws(other)

    class is (residual)

       error stop 'lagrangian: a law joins a Lagrangian with its multiplier, as lambda * r'

    class default
       call this % add_objective(other)
    end select

  end subroutine lagrangian_add

  !=====================================================================!
  ! Adds objective to J, which is zero until it has one.
  !=====================================================================!

  impure subroutine add_objective(this, objective)

    class(lagrangian), intent(inout) :: this
    class(field)     , intent(in)    :: objective

    objectives: if (allocated(this % J)) then
       call this % J % add(objective)
    else
       allocate(this % J, source = objective)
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

    if (.not. allocated(other % r)) return

    constraints: if (allocated(this % r)) then

       call this % r % add(other % r)
       call this % lambda % add(other % lambda)

    else

       allocate(this % r, source = other % r)
       allocate(this % lambda, source = other % lambda)

    end if constraints

  end subroutine join_laws

  !=====================================================================!
  ! Scales the Lagrangian by factor: J is multiplied by factor, and r by
  ! its magnitude, so that an inequality keeps its sense and a
  ! multiplier takes the sign. Every negative of a Lagrangian is made
  ! here.
  !=====================================================================!

  pure subroutine lagrangian_multiply(this, factor)

    class(lagrangian), intent(inout) :: this
    real(dp)         , intent(in)    :: factor

    if (allocated(this % J)) call this % J % multiply(factor)
    if (allocated(this % r)) call this % r % multiply(abs(factor))

  end subroutine lagrangian_multiply

  !=====================================================================!
  ! Adds a constant to the objective.
  !=====================================================================!

  pure subroutine lagrangian_add_constant(this, value)

    class(lagrangian), intent(inout) :: this
    real(dp)         , intent(in)    :: value

    if (.not. allocated(this % J)) error stop 'lagrangian: a constant is added to an objective, and there is none'

    call this % J % add_constant(value)

  end subroutine lagrangian_add_constant

  !=====================================================================!
  ! Multiplies the Lagrangian by other. The product of two Lagrangians
  ! is that of their objectives, and the laws of both apply. Any other
  ! field multiplies J and each law at every point.
  !=====================================================================!

  impure subroutine lagrangian_multiply_field(this, other)

    class(lagrangian), intent(inout) :: this
    class(field)     , intent(in)    :: other

    select type (other)
    class is (lagrangian)

       if (.not. (allocated(this % J) .and. allocated(other % J))) &
            & error stop 'lagrangian: the product of two Lagrangians is that of their objectives, and one has none'

       call this % J % multiply_field(other % J)
       call this % join_laws(other)

    class default

       if (allocated(this % J)) call this % J % multiply_field(other)
       if (allocated(this % r)) call this % r % multiply_field(other)

    end select

  end subroutine lagrangian_multiply_field

  !=====================================================================!
  ! Divides the Lagrangian by other. The quotient of two Lagrangians is
  ! that of their objectives, and the laws of both apply. Any other
  ! field divides J and each law at every point.
  !=====================================================================!

  impure subroutine lagrangian_divide_field(this, other)

    class(lagrangian), intent(inout) :: this
    class(field)     , intent(in)    :: other

    select type (other)
    class is (lagrangian)

       if (.not. (allocated(this % J) .and. allocated(other % J))) &
            & error stop 'lagrangian: the quotient of two Lagrangians is that of their objectives, and one has none'

       call this % J % divide_field(other % J)
       call this % join_laws(other)

    class default

       if (allocated(this % J)) call this % J % divide_field(other)
       if (allocated(this % r)) call this % r % divide_field(other)

    end select

  end subroutine lagrangian_divide_field

  !=====================================================================!
  ! Raises the objective to exponent; the laws apply as they are.
  !=====================================================================!

  pure subroutine lagrangian_raise(this, exponent)

    class(lagrangian), intent(inout) :: this
    real(dp)         , intent(in)    :: exponent

    if (.not. allocated(this % J)) &
         & error stop 'lagrangian: the power of a Lagrangian is that of its objective, and there is none'

    call this % J % raise(exponent)

  end subroutine lagrangian_raise

  !=====================================================================!
  ! The derivative along a coordinate, or along several: that of the
  ! objective, and that of each law, with its multiplier.
  !=====================================================================!

  impure function lagrangian_derivative(this, first, second, third, fourth) result(derivative)

    class(lagrangian), intent(in)           :: this
    class(field)     , intent(in)           :: first
    class(field)     , intent(in), optional :: second, third, fourth
    class(field)     , allocatable          :: derivative

    error stop 'lagrangian_derivative: its body is not written yet; the interface states only its contract'

  end function lagrangian_derivative

  !=====================================================================!
  ! The dot product with other. A Lagrangian has one component, so this
  ! is the product.
  !=====================================================================!

  impure function lagrangian_dot(this, other) result(product)

    class(lagrangian), intent(in)  :: this
    class(field)     , intent(in)  :: other
    class(field)     , allocatable :: product

    allocate(product, source = this)
    call product % multiply_field(other)

  end function lagrangian_dot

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

    if (.not. allocated(this % J)) error stop 'lagrangian: its number is that of an objective, and there is none'

    values = this % J % values()

  end function lagrangian_values

end module operation_lagrangian
