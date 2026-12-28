!=====================================================================!
! Module for Newton's method. Each step solves the second partials
! against the partial with the linear solver, driving stationarity,
! the condition that the partial vanishes, until the change
! that a step makes in the Lagrangian, which is the error of the
! iteration in the objective, is below the Lagrangian's estimate of its
! discretization error in the objective. Both are errors in the
! objective, so they compare directly; there is no tolerance. An
! estimate larger than the objective tells nothing, and is not read.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_newton

  use iso_fortran_env        , only : dp => real64
  use operation_cost         , only : cost
  use operation_memory       , only : memory
  use operation_field        , only : field
  use operation_lagrangian   , only : lagrangian, minimizer
  use operation_linear_solver, only : linear_solver

  implicit none

  private
  public :: newton

  type, extends(minimizer) :: newton
     class(linear_solver), allocatable :: solver   ! the linear solver of each step
   contains
     procedure :: minimize => newton_minimize
     procedure :: cost     => newton_cost
     procedure :: demand   => newton_demand
  end type newton

contains

  !=====================================================================!
  ! Minimizes the Lagrangian from the solution by Newton's method. A
  ! step that does not make the stationarity fall is halved.
  !=====================================================================!

  impure subroutine newton_minimize(this, problem, solution)

    class(newton)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(inout) :: solution
    class(field)     , allocatable   :: gradient, increment, trial, objective
    real(dp)                         :: change, length, step_size, solution_size, objective_size

    allocate(gradient, source = problem % partial(solution))

    steps: do

       ! The sign of the estimate is the direction of the error, not its
       ! size
       solution % outcome % stationarity = sqrt(gradient % manifold % inner_product(gradient, gradient))
       solution % outcome % estimate     = abs(problem % estimate(solution))

       ! H increment = -gradient, and the change it makes
       ! in the Lagrangian, <gradient, increment>/2: the error of the
       ! iteration in the objective
       increment = this % solver % solve(problem, solution, gradient)
       change    = 0.5_dp * abs(gradient % manifold % inner_product(gradient, increment))

       step_size     = sqrt(increment % manifold % inner_product(increment, increment))
       solution_size = sqrt(solution % manifold % inner_product(solution, solution))
       length        = 1.0_dp

       ! The error after a step is the square of that before, so with a
       ! step below the root of rounding the solution is stationary
       stationary: if (step_size <= sqrt(epsilon(1.0_dp)) * solution_size) then

          call solution % add(increment)
          gradient                          = problem % partial(solution)
          solution % outcome % stationarity = sqrt(gradient % manifold % inner_product(gradient, gradient))
          return

       end if stationary

       halvings: do

          trial = solution
          call trial % add(increment)
          gradient = problem % partial(trial)

          if (sqrt(gradient % manifold % inner_product(gradient, gradient)) < solution % outcome % stationarity) exit halvings

          call increment % multiply(0.5_dp)
          length = 0.5_dp * length

          if (length < sqrt(epsilon(1.0_dp))) &
               & error stop 'newton: no step makes the partial of L fall, and the solution is not stationary'

       end do halvings

       call solution % add(increment)

       ! Stop when the error of the iteration is below the error of the
       ! discretization. Both are read only where the full step makes
       ! the partial fall: far from the solution neither is an error.
       ! Nor is an estimate that is larger than the objective. An
       ! inequality has to hold whatever the objective loses by it, so
       ! with one the steps go on until the solution is stationary
       bounded: if (allocated(problem % constraints)) then
          if (any(problem % constraints % laws % inequality)) cycle steps
       end if bounded

       if (length < 1.0_dp) cycle steps
       if (change > solution % outcome % estimate) cycle steps

       allocate(objective, source = problem % objective % value(solution))
       objective_size = maxval(abs(objective % values()))
       deallocate(objective)

       if (solution % outcome % estimate <= objective_size) exit steps

    end do steps

  end subroutine newton_minimize

  !=====================================================================!
  ! The cost of Newton: the cost of its solver for each step.
  !=====================================================================!

  impure function newton_cost(this, problem, solution) result(expense)

    class(newton)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(cost)                       :: expense

    expense = this % solver % cost(problem, solution)

    error stop 'newton_cost: its body is not written yet; the interface states only its contract'

  end function newton_cost

  !=====================================================================!
  ! The peak memory of Newton: the peak of its solver, plus three
  ! fields, the solution, the gradient and the increment, which Newton
  ! holds while its solver solves.
  !=====================================================================!

  impure function newton_demand(this, problem, solution) result(demand)

    class(newton)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: problem
    class(field)     , intent(in)    :: solution
    type(memory)                     :: demand

    demand              = this % solver % demand(problem, solution)
    demand % num_fields = demand % num_fields + 3

  end function newton_demand

end module operation_newton
