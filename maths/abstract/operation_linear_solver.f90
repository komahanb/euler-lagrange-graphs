!=====================================================================!
! Module for the linear solver of a Newton step, H increment =
! -gradient, where H is the second partials of a Lagrangian at the
! solution. A solver that solves part of the problem with another
! solver names that solver inner; inner is unallocated at a leaf. Each
! kind reports its cost on the solution's share, the operations it
! performs and the exchanges it makes, and its demand on the memory
! model, the bytes and fields it holds at its peak, its matrix counted
! by the matrix's own demand.
!
! The kinds are in operation_least_time, which chooses among them.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_linear_solver

  use iso_fortran_env     , only : int64
  use graph_incidence     , only : incidence_graph
  use operation_cost      , only : cost
  use operation_memory    , only : memory
  use operation_field     , only : field
  use operation_matrix    , only : matrix_block
  use operation_lagrangian, only : lagrangian

  implicit none

  private
  public :: linear_solver

  !=====================================================================!
  ! Type that models a linear solver.
  !=====================================================================!

  type, abstract :: linear_solver

     class(linear_solver)  , allocatable :: inner              ! the solver of a part; unallocated at a leaf
     type(matrix_block)    , allocatable :: matrix(:,:)        ! its blocks, each in its form
     class(incidence_graph), allocatable :: structure          ! of the problem, read once: a solver lives for one basis
     integer(int64)        , allocatable :: num_entries(:,:)   ! of the structure in each block, counted once

   contains

     procedure(solve_interface) , deferred :: solve
     procedure(cost_interface)  , deferred :: cost
     procedure(demand_interface), deferred :: demand

  end type linear_solver

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the increment of the linear solve H increment =
     ! -gradient at the solution.
     !----------------------------------------------------------------!

     impure function solve_interface(this, problem, solution, gradient) result(increment)

       import :: linear_solver, lagrangian, field

       class(linear_solver), intent(inout) :: this
       class(lagrangian)   , intent(in)    :: problem
       class(field)        , intent(in)    :: solution, gradient
       class(field)        , allocatable   :: increment

     end function solve_interface

     !----------------------------------------------------------------!
     ! Interface for the cost of a solve of the Lagrangian at the
     ! solution on the solution's share, in the solver's forms. When a
     ! block's entries are added, an entry whose row another part owns
     ! is sent to that part over the partition's cut, in one exchange
     ! that this cost counts, beside the halo exchange that field_cost
     ! counts. A solver may keep what its cost decides, as least_time
     ! keeps its choice.
     !----------------------------------------------------------------!

     impure function cost_interface(this, problem, solution) result(expense)

       import :: linear_solver, lagrangian, field, cost

       class(linear_solver), intent(inout) :: this
       class(lagrangian)   , intent(in)    :: problem
       class(field)        , intent(in)    :: solution
       type(cost)                          :: expense

     end function cost_interface

     !----------------------------------------------------------------!
     ! Interface for the peak memory of a solve of the Lagrangian at
     ! the solution, in the solver's forms. A solver may keep what its
     ! demand decides, as least_time keeps its choice.
     !----------------------------------------------------------------!

     impure function demand_interface(this, problem, solution) result(demand)

       import :: linear_solver, lagrangian, field, memory

       class(linear_solver), intent(inout) :: this
       class(lagrangian)   , intent(in)    :: problem
       class(field)        , intent(in)    :: solution
       type(memory)                        :: demand

     end function demand_interface

  end interface

end module operation_linear_solver
