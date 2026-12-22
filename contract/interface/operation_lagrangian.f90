!=====================================================================!
! Module for the Lagrangian, L = J + <lambda, r>, and for the two
! abstractions that act on it and that it names: the minimizer and
! the partitioner. A Lagrangian is a scalar field. It is composed: a
! part declares its unknowns into their blocks, pairs each law with
! its multiplier, adds to its objective, and parts are added into one
! Lagrangian. The sum of two Lagrangians is their assembly, their
! shared unknowns identified.
!
! The Lagrangian states facts: its stationarity over all three blocks
! alike, the action of its second partials, their entries into a
! storage the solver owns, the extents and nonzeros a cost model
! reads, the estimate of its own discretization error, and the
! structure of its second partials, which the partitioner reads. It
! names no hardware.
!
! The Lagrangian, the minimizer and the partitioner name each other
! (L % minimize(z, M, P)), so they share one module. The body of
! minimize names the solvers, which name the Lagrangian, so it is a
! submodule, operation_lagrangian_minimization.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_lagrangian

  use iso_fortran_env  , only : dp => real64, int64
  use operation_field  , only : abstract_field
  use operation_storage, only : storage
  use operation_cost   , only : cost
  use graph_incidence  , only : incidence_graph
  use operation_hardware, only : hardware

  implicit none

  private
  public :: lagrangian, minimizer, partitioner, unknown, MULTIPLIERS, STATES, DESIGN

  integer, parameter :: MULTIPLIERS = 1, STATES = 2, DESIGN = 3

  !=====================================================================!
  ! Type that models an unknown of a Lagrangian: a field and its block
  !=====================================================================!

  type :: unknown
     class(abstract_field), pointer :: z => null()
     integer                        :: block = STATES
  end type unknown

  !=====================================================================!
  ! Type that models a Lagrangian
  !=====================================================================!

  type, abstract, extends(abstract_field) :: lagrangian

     class(abstract_field), allocatable :: J            ! the objective
     class(abstract_field), allocatable :: r            ! the laws
     type(unknown)        , allocatable :: declared(:)

   contains

     ! The statement
     procedure, non_overridable :: declare                          ! z into STATES or DESIGN
     procedure, non_overridable :: pair                             ! a law, its multiplier into MULTIPLIERS
     procedure, non_overridable :: add      => lagrangian_add       ! a part, assembled
     procedure, non_overridable :: multiply => lagrangian_multiply  ! J and r scaled

     ! The facts
     procedure(unknowns_interface)      , deferred :: unknowns               ! every declared unknown, one field
     procedure(stationarity_interface)  , deferred :: stationarity           ! dL/dz, all three blocks
     procedure(second_partial_interface), deferred :: second_partial         ! the action on v
     procedure(entries_interface)       , deferred :: block_entries          ! block (a, b) of the second partials
     procedure(entries_interface)       , deferred :: preconditioner_entries ! its leading part
     procedure(extent_interface)        , deferred :: extent                 ! the unknowns of block a
     procedure(nonzeros_interface)      , deferred :: nonzeros               ! the entries of block (a, b)
     procedure(estimate_interface)      , deferred :: estimate               ! the error of the discretization
     procedure(structure_interface)     , deferred :: structure              ! the entries' places, all blocks

     ! The minimization: M and P when present, the least cost when
     ! absent, written once for both sides (operation_lagrangian_minimization)
     procedure, non_overridable :: minimize

  end type lagrangian

  !=====================================================================!
  ! Type that models a minimizer of a Lagrangian
  !=====================================================================!

  type, abstract :: minimizer

   contains

     procedure(minimize_interface), deferred :: minimize
     procedure(cost_interface)              , deferred :: cost

  end type minimizer

  !=====================================================================!
  ! Type that models a partitioner: the owners at one level are its
  ! strategy; the same mapping at every level of the hardware is
  ! written once, in partition
  !=====================================================================!

  type, abstract :: partitioner

   contains

     procedure(owners_interface), deferred :: owners
     procedure, non_overridable           :: partition

  end type partitioner

  abstract interface

     function unknowns_interface(this) result(z)
       import :: lagrangian, abstract_field
       class(lagrangian)    , intent(in)  :: this
       class(abstract_field), allocatable :: z
     end function unknowns_interface

     function stationarity_interface(this, z) result(g)
       import :: lagrangian, abstract_field
       class(lagrangian)    , intent(in)  :: this
       class(abstract_field), intent(in)  :: z
       class(abstract_field), allocatable :: g
     end function stationarity_interface

     function second_partial_interface(this, z, v) result(Hv)
       import :: lagrangian, abstract_field
       class(lagrangian)    , intent(in)  :: this
       class(abstract_field), intent(in)  :: z, v
       class(abstract_field), allocatable :: Hv
     end function second_partial_interface

     ! The entries of block (a, b) at z, added into matrix in the whole
     ! numbering of the unknowns
     subroutine entries_interface(this, z, a, b, matrix)
       import :: lagrangian, abstract_field, storage
       class(lagrangian)    , intent(in)    :: this
       class(abstract_field), intent(in)    :: z
       integer              , intent(in)    :: a, b
       class(storage)       , intent(inout) :: matrix
     end subroutine entries_interface

     function extent_interface(this, a) result(n)
       import :: lagrangian, int64
       class(lagrangian), intent(in) :: this
       integer          , intent(in) :: a
       integer(int64)                :: n
     end function extent_interface

     function nonzeros_interface(this, a, b) result(n)
       import :: lagrangian, int64
       class(lagrangian), intent(in) :: this
       integer          , intent(in) :: a, b
       integer(int64)                :: n
     end function nonzeros_interface

     ! The adjoint estimate of the error of the discretization in the
     ! objective: the residual weighted by the multipliers, at z
     function estimate_interface(this, z) result(e)
       import :: lagrangian, abstract_field, dp
       class(lagrangian)    , intent(in) :: this
       class(abstract_field), intent(in) :: z
       real(dp)                          :: e
     end function estimate_interface

     ! The structure of the second partials without their values: the
     ! unknowns in the whole numbering (side A) and the entries of every
     ! block, the design's included (side B), each entry incident to its
     ! row and its column. The coupling a partitioner reads
     function structure_interface(this) result(g)
       import :: lagrangian, incidence_graph
       class(lagrangian)     , intent(in)  :: this
       class(incidence_graph), allocatable :: g
     end function structure_interface

     subroutine minimize_interface(this, L, z)
       import :: minimizer, lagrangian, abstract_field
       class(minimizer)     , intent(inout) :: this
       class(lagrangian)    , intent(in)    :: L
       class(abstract_field), intent(inout) :: z
     end subroutine minimize_interface

     function cost_interface(this, L) result(c)
       import :: minimizer, lagrangian, cost
       class(minimizer) , intent(in) :: this
       class(lagrangian), intent(in) :: L
       type(cost)                    :: c
     end function cost_interface

     ! The part that owns each member of the problem, one of the
     ! machine's parts: the problem and the machine share one part
     ! relation
     subroutine owners_interface(this, problem, machine, owner)
       import :: partitioner, incidence_graph, hardware, int64
       class(partitioner)         , intent(in)  :: this
       class(incidence_graph)     , intent(in)  :: problem
       class(hardware)            , intent(in)  :: machine
       integer(int64), allocatable, intent(out) :: owner(:)
     end subroutine owners_interface

  end interface

  interface

     module subroutine minimize(this, z, M, P)
       class(lagrangian)    , intent(in)           :: this
       class(abstract_field), intent(inout)        :: z
       class(minimizer)     , intent(in), optional :: M
       class(partitioner)   , intent(in), optional :: P
     end subroutine minimize

  end interface

contains

  subroutine declare(this, z, block)

    class(lagrangian)    , intent(inout)         :: this
    class(abstract_field), intent(inout), target :: z
    integer              , intent(in)            :: block

    error stop

  end subroutine declare

  subroutine pair(this, law, multiplier)

    class(lagrangian)    , intent(inout)         :: this
    class(abstract_field), intent(in)            :: law
    class(abstract_field), intent(inout), target :: multiplier

    error stop

  end subroutine pair

  !=====================================================================!
  ! The sum of two Lagrangians: the objectives added, the laws joined,
  ! the unknowns of both declared, a shared unknown once
  !=====================================================================!

  subroutine lagrangian_add(this, other)

    class(lagrangian)    , intent(inout) :: this
    class(abstract_field), intent(in)    :: other

    select type (other)
    class is (lagrangian)
       error stop
    class default
       error stop 'lagrangian: only a Lagrangian is added to a Lagrangian'
    end select

  end subroutine lagrangian_add

  subroutine lagrangian_multiply(this, a)

    class(lagrangian), intent(inout) :: this
    real(dp)         , intent(in)    :: a

    call this % J % multiply(a)
    call this % r % multiply(a)

  end subroutine lagrangian_multiply

  !=====================================================================!
  ! The problem with its part relation: the owners at this level, then
  ! each part's graph partitioned the same way onto the graph of its
  ! processor, machine % inner(part), down to the leaves
  !=====================================================================!

  recursive function partition(this, problem, machine) result(parted)

    class(partitioner)    , intent(in)  :: this
    class(incidence_graph), intent(in)  :: problem
    class(hardware)       , intent(in)  :: machine
    class(incidence_graph), allocatable :: parted

    integer(int64), allocatable :: owner(:)

    call this % owners(problem, machine, owner)
    error stop

  end function partition

end module operation_lagrangian
