!=====================================================================!
! Module for the Lagrangian, L = J + <lambda, r>, and for the two
! abstractions that act on it and that it names: the minimizer and the
! partitioner. A Lagrangian is a scalar field. It is composed: a part
! pairs each law with its multiplier and adds to its objective, and the
! parts are added into one Lagrangian. The sum of two Lagrangians is
! their assembly, with their shared unknowns identified.
!
! Pairing is the only statement; the blocks are deduced, and nothing is
! flagged. A law paired with its multiplier fixes one field. The
! multiplier is identified by the pairing, a state is a field that a
! paired law fixes, and the design is every other unknown that the
! objective or a law reads. An inequality, a law at most zero with its
! multiplier at least zero, fixes no field, and is a condition on the
! deduced design block alone, as on master.
!
! The Lagrangian states facts: its partial over all three blocks alike,
! the action of its second partials, their entries into a
! storage that the solver owns, the estimate of its own discretization
! error, and the structure of its second partials, which the
! partitioner and the cost model read. It names no hardware.
!
! The Lagrangian, the minimizer and the partitioner name each other (L
! % minimize(z, M, P)), so they share one module. The body of minimize
! names the solvers, which name the Lagrangian, so it is in a
! submodule, operation_lagrangian_minimization.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_lagrangian

  use iso_fortran_env   , only : dp => real64, int64
  use operation_field   , only : field
  use operation_storage , only : storage
  use operation_cost    , only : cost
  use operation_memory  , only : memory
  use graph_incidence   , only : incidence_graph
  use operation_hardware, only : hardware

  implicit none

  private
  public :: lagrangian, minimizer, partitioner, MULTIPLIERS, STATES, DESIGN, entries_interface

  ! The three blocks of the unknowns z, treated alike
  integer, parameter :: MULTIPLIERS = 1   ! the multipliers lambda, by pairing
  integer, parameter :: STATES      = 2   ! the fields that paired laws fix
  integer, parameter :: DESIGN      = 3   ! every other unknown

  !=====================================================================!
  ! Type that models a Lagrangian.
  !=====================================================================!

  type, abstract, extends(field) :: lagrangian

     class(field), allocatable :: J        ! the objective
     class(field), allocatable :: r        ! the laws
     class(field), allocatable :: lambda   ! their multipliers, paired

   contains

     ! The statement of the Lagrangian
     procedure, non_overridable :: pair                              ! a law into r, its multiplier into lambda
     procedure, non_overridable :: add      => lagrangian_add        ! a part, assembled
     procedure, non_overridable :: multiply => lagrangian_multiply   ! J and r scaled

     ! The facts the Lagrangian states
     procedure(unknowns_interface)      , deferred :: unknowns                 ! every unknown, one field
     procedure(partial_interface)       , deferred :: partial                  ! dL/dz, all three blocks
     procedure(second_partial_interface), deferred :: second_partial           ! the action on v
     procedure(entries_interface)       , deferred :: block_entries            ! block (a, b) of the second partials
     procedure(entries_interface)       , deferred :: preconditioner_entries   ! its leading part
     procedure(estimate_interface)      , deferred :: estimate                 ! the error of the discretization
     procedure(structure_interface)     , deferred :: structure                ! the entries' places, all blocks

     ! The minimization, with M and P when present and the least cost
     ! otherwise; the basis is enriched by the residual of L against the
     ! goal error. Written once for both sides
     ! (operation_lagrangian_minimization).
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
     ! multipliers lambda in MULTIPLIERS, the field that each paired law
     ! fixes in STATES, and every other field that J or r reads in
     ! DESIGN. A field read twice is one unknown. An inequality that
     ! reads a state is refused, since an inequality is a condition on
     ! the design block alone.
     !----------------------------------------------------------------!

     pure function unknowns_interface(this) result(z)

       import :: lagrangian, field

       class(lagrangian), intent(in)  :: this
       class(field)     , allocatable :: z

     end function unknowns_interface

     !----------------------------------------------------------------!
     ! Interface for the partial of L, dL/dz, over all three blocks.
     ! Stationarity is the condition that it vanishes, which Newton
     ! drives to the estimate.
     !----------------------------------------------------------------!

     pure function partial_interface(this, z) result(g)

       import :: lagrangian, field

       class(lagrangian), intent(in)  :: this
       class(field)     , intent(in)  :: z
       class(field)     , allocatable :: g

     end function partial_interface

     !----------------------------------------------------------------!
     ! Interface for the action of the second partials of L on v.
     !----------------------------------------------------------------!

     pure function second_partial_interface(this, z, v) result(Hv)

       import :: lagrangian, field

       class(lagrangian), intent(in)  :: this
       class(field)     , intent(in)  :: z, v
       class(field)     , allocatable :: Hv

     end function second_partial_interface

     !----------------------------------------------------------------!
     ! Interface for the entries of block (a, b) at z, added into
     ! matrix, the block's storage in its form, in the block's own rows
     ! and columns.
     !----------------------------------------------------------------!

     pure subroutine entries_interface(this, z, a, b, matrix)

       import :: lagrangian, field, storage

       class(lagrangian), intent(in)    :: this
       class(field)     , intent(in)    :: z
       integer          , intent(in)    :: a, b
       class(storage)   , intent(inout) :: matrix

     end subroutine entries_interface

     !----------------------------------------------------------------!
     ! Interface for the adjoint estimate of the discretization error in
     ! the objective at z: the residual weighted by the multipliers.
     !----------------------------------------------------------------!

     pure function estimate_interface(this, z) result(estimate)

       import :: lagrangian, field, dp

       class(lagrangian), intent(in) :: this
       class(field)     , intent(in) :: z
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

     pure function structure_interface(this) result(structure)

       import :: lagrangian, incidence_graph

       class(lagrangian)     , intent(in)  :: this
       class(incidence_graph), allocatable :: structure

     end function structure_interface

     !----------------------------------------------------------------!
     ! Interface for the stationary point of L, starting from z. On
     ! return, z holds the solution in STATES and DESIGN and the
     ! multipliers in MULTIPLIERS, and z % outcome holds the
     ! stationarity, the estimate and the adjoint error left; nothing
     ! else is returned.
     !----------------------------------------------------------------!

     impure subroutine minimize_interface(this, L, z)

       import :: minimizer, lagrangian, field

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: L
       class(field)     , intent(inout) :: z

     end subroutine minimize_interface

     !----------------------------------------------------------------!
     ! Interface for the cost of minimizing L from z, on z's share. A
     ! minimizer may keep what its cost decides, as Newton's solver
     ! does.
     !----------------------------------------------------------------!

     impure function cost_interface(this, L, z) result(expense)

       import :: minimizer, lagrangian, field, cost

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: L
       class(field)     , intent(in)    :: z
       type(cost)                       :: expense

     end function cost_interface

     !----------------------------------------------------------------!
     ! Interface for the peak memory that a minimization of L from z
     ! holds. A minimizer may keep what its demand decides, as Newton's
     ! solver does.
     !----------------------------------------------------------------!

     impure function demand_interface(this, L, z) result(demand)

       import :: minimizer, lagrangian, field, memory

       class(minimizer) , intent(inout) :: this
       class(lagrangian), intent(in)    :: L
       class(field)     , intent(in)    :: z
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

  interface

     !----------------------------------------------------------------!
     ! Interface for the minimization of L from z, with M and P when
     ! present; its body is in operation_lagrangian_minimization.
     !----------------------------------------------------------------!

     module impure subroutine minimize(this, z, M, P)
       class(lagrangian) , intent(in)            :: this
       class(field)      , intent(inout), target :: z
       class(minimizer)  , intent(in), optional  :: M
       class(partitioner), intent(in), optional  :: P
     end subroutine minimize

  end interface

contains

  !=====================================================================!
  ! Pairs a law with its multiplier: the law goes into r and the
  ! multiplier into lambda. The law fixes one field, a state, unless it
  ! is an inequality, which fixes no field and reads only the design
  ! block.
  !=====================================================================!

  pure subroutine pair(this, law, multiplier)

    class(lagrangian), intent(inout)         :: this
    class(field)     , intent(in)            :: law
    class(field)     , intent(inout), target :: multiplier

    error stop 'pair: its body is not written yet; the interface states only its contract'

  end subroutine pair

  !=====================================================================!
  ! The sum of two Lagrangians: the objectives are added, and the laws
  ! and their multipliers are joined. A field that both read is one
  ! unknown.
  !=====================================================================!

  pure subroutine lagrangian_add(this, other)

    class(lagrangian), intent(inout) :: this
    class(field)     , intent(in)    :: other

    select type (other)
    class is (lagrangian)

       error stop 'lagrangian_add: its body is not written yet; the interface states only its contract'

    class default

       error stop 'lagrangian: only a Lagrangian is added to a Lagrangian'

    end select

  end subroutine lagrangian_add

  !=====================================================================!
  ! Scales the Lagrangian by factor: J and r are both multiplied.
  !=====================================================================!

  pure subroutine lagrangian_multiply(this, factor)

    class(lagrangian), intent(inout) :: this
    real(dp)         , intent(in)    :: factor

    call this % J % multiply(factor)
    call this % r % multiply(factor)

  end subroutine lagrangian_multiply

  !=====================================================================!
  ! The problem with its part relation. The first level of parts of the
  ! problem is the three blocks, which the structure marks itself, and
  ! the processor partition nests inside each block: the owners of the
  ! graph of the block, problem % inner(block), on the parts of the
  ! machine, then the graph of each part partitioned in the same way
  ! onto the graph of its processor, machine % inner(part), down to the
  ! leaves.
  !=====================================================================!

  recursive pure function partition(this, problem, machine) result(parted)

    class(partitioner)    , intent(in)  :: this
    class(incidence_graph), intent(in)  :: problem
    class(hardware)       , intent(in)  :: machine
    class(incidence_graph), allocatable :: parted
    integer(int64)        , allocatable :: owner(:)
    integer(int64)                      :: block

    blocks: do block = 1, problem % num_parts()
       call this % owners(problem % inner(block), machine, owner)
    end do blocks

    error stop 'partition: its body is not written yet; the interface states only its contract'

  end function partition

end module operation_lagrangian
