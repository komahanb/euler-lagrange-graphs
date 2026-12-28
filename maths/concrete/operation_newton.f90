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
! The estimate costs more than the step itself. So it is made only where
! it is read: after a whole step whose change is no larger than the
! objective, and where the solution is stationary.
!
! Each step prints a line: the size of the partial of L and the estimate
! of the error of J, both before the step, the change of L that the step
! makes, and the length of the step that is taken, of the whole one. The
! estimate is a dash where it is not read. The linear solver prints a
! line of its own before it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_newton

  use iso_fortran_env        , only : dp => real64
  use operation_cost         , only : cost
  use operation_memory       , only : memory
  use operation_field        , only : field, residual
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

    class(newton)    , intent(inout)      :: this
    class(lagrangian), intent(in), target :: problem
    class(field)     , intent(inout)      :: solution
    class(residual)  , pointer            :: law
    class(field)     , allocatable        :: gradient, increment, trial, objective
    real(dp)                              :: change, length, step_size, solution_size, objective_size
    integer                               :: num_steps, item
    logical                               :: has_inequality                                     ! among the laws
    logical                               :: is_decisive                                        ! whether the step may be the last
    character(len=14)                     :: estimate_text
    character(len=*) , parameter          :: step_form = '(a, i4, es14.5, a, es14.5, es15.3)'   ! of the line of a step

    allocate(gradient, source = problem % partial(solution))

    has_inequality = .false.

    laws: do item = 1, problem % constraints % num_laws()

       law => problem % constraints % law(item)
       has_inequality = has_inequality .or. law % inequality

    end do laws

    num_steps = 0
    print '(a)', ' newton  step    size of dL    error of J   change of L length of step'

    steps: do

       solution % outcome % stationarity = sqrt(gradient % manifold % inner_product(gradient, gradient))

       ! H increment = -gradient, and the change it makes
       ! in the Lagrangian, <gradient, increment>/2: the error of the
       ! iteration in the objective
       increment = this % solver % solve(problem, solution, gradient)
       change    = 0.5_dp * abs(gradient % manifold % inner_product(gradient, increment))
       num_steps = num_steps + 1

       step_size     = sqrt(increment % manifold % inner_product(increment, increment))
       solution_size = sqrt(solution % manifold % inner_product(solution, solution))
       length        = 1.0_dp

       ! The error after a step is the square of that before, so with a
       ! step below the root of rounding the solution is stationary
       stationary: if (step_size <= sqrt(epsilon(1.0_dp)) * solution_size) then

          solution % outcome % estimate = abs(problem % estimate(solution))
          write(estimate_text, '(es14.5)') solution % outcome % estimate
          print step_form, ' newton  ', num_steps, solution % outcome % stationarity, estimate_text, change, length
          print '(a, i0, a)', ' newton   stops at step ', num_steps, ': the solution is stationary to rounding'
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

       ! Stop when the error of the iteration is below the error of the
       ! discretization. Both are read only where the full step makes
       ! the partial fall: far from the solution neither is an error.
       ! Nor is an estimate that is larger than the objective. An
       ! inequality has to hold whatever the objective loses by it, so
       ! with one the steps go on until the solution is stationary
       objective      = problem % objective % value(trial)
       objective_size = maxval(abs(objective % values()))
       is_decisive    = length >= 1.0_dp   ! the whole step was taken
       is_decisive    = is_decisive .and. change <= objective_size   ! or no estimate is large enough
       is_decisive    = is_decisive .and. .not. has_inequality
       estimate_text  = '             -'

       ! The sign of the estimate is the direction of the error, not its
       ! size
       estimation: if (is_decisive) then

          solution % outcome % estimate = abs(problem % estimate(solution))
          write(estimate_text, '(es14.5)') solution % outcome % estimate
          is_decisive = change <= solution % outcome % estimate .and. solution % outcome % estimate <= objective_size

       end if estimation

       print step_form, ' newton  ', num_steps, solution % outcome % stationarity, estimate_text, change, length
       call solution % add(increment)

       if (is_decisive) exit steps

    end do steps

    print '(a, i0, a)', ' newton   stops at step ', num_steps, ': the change of L is below the error of J'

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
