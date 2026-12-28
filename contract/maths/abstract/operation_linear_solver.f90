!=====================================================================!
! Module for the linear solver of a Newton step, H dz = -g, where H is
! the second partials of a Lagrangian at z. A solver that solves part of
! the problem with another solver names that solver inner; inner is
! unallocated at a leaf. Each kind reports its cost on z's share, the
! operations it performs and the exchanges it makes, and its demand on
! the memory model, the bytes and fields it holds at its peak, its
! storage counted by the storage's own demand.
!
! The kinds are in operation_least_time, which chooses among them.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_linear_solver

  use operation_cost      , only : cost
  use operation_memory    , only : memory
  use operation_field     , only : field
  use operation_storage   , only : block_form
  use operation_lagrangian, only : lagrangian

  implicit none

  private
  public :: linear_solver

  !=====================================================================!
  ! Type that models a linear solver.
  !=====================================================================!

  type, abstract :: linear_solver

     class(linear_solver), allocatable :: inner         ! the solver of a part; unallocated at a leaf
     type(block_form)    , allocatable :: matrix(:,:)   ! its storage, each block in its form

   contains

     procedure(solve_interface) , deferred :: solve
     procedure(cost_interface)  , deferred :: cost
     procedure(demand_interface), deferred :: demand

  end type linear_solver

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the step dz of the linear solve H dz = -g at z.
     !----------------------------------------------------------------!

     impure function solve_interface(this, L, z, g) result(dz)

       import :: linear_solver, lagrangian, field

       class(linear_solver), intent(inout) :: this
       class(lagrangian)   , intent(in)    :: L
       class(field)        , intent(in)    :: z, g
       class(field)        , allocatable   :: dz

     end function solve_interface

     !----------------------------------------------------------------!
     ! Interface for the cost of a solve of L at z on z's share, in the
     ! solver's forms. When a block's entries are added, an entry whose
     ! row another part owns is sent to that part over the partition's
     ! cut, in one exchange that this cost counts, beside the halo
     ! exchange that field_cost counts. A solver may keep what its cost
     ! decides, as least_time keeps its choice.
     !----------------------------------------------------------------!

     impure function cost_interface(this, L, z) result(expense)

       import :: linear_solver, lagrangian, field, cost

       class(linear_solver), intent(inout) :: this
       class(lagrangian)   , intent(in)    :: L
       class(field)        , intent(in)    :: z
       type(cost)                          :: expense

     end function cost_interface

     !----------------------------------------------------------------!
     ! Interface for the peak memory of a solve of L at z, in the
     ! solver's forms. A solver may keep what its demand decides, as
     ! least_time keeps its choice.
     !----------------------------------------------------------------!

     impure function demand_interface(this, L, z) result(demand)

       import :: linear_solver, lagrangian, field, memory

       class(linear_solver), intent(inout) :: this
       class(lagrangian)   , intent(in)    :: L
       class(field)        , intent(in)    :: z
       type(memory)                        :: demand

     end function demand_interface

  end interface

end module operation_linear_solver
