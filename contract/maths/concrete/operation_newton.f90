!=====================================================================!
! Module for Newton's method. Each step solves the second partials
! against the partial with the linear solver, driving stationarity,
! the condition that the partial vanishes, until the change
! that a step makes in the Lagrangian, which is the error of the
! iteration in the objective, is below the Lagrangian's estimate of its
! discretization error in the objective. Both are errors in the
! objective, so they compare directly; there is no tolerance.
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
  ! Minimizes L from z by Newton's method.
  !=====================================================================!

  impure subroutine newton_minimize(this, L, z)

    class(newton)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(inout) :: z
    class(field)     , allocatable   :: g, dz
    real(dp)                         :: change

    steps: do

       ! The partial at z, whose norm is the stationarity, and the size
       ! of the estimate of the discretization error in the objective;
       ! the sign of the estimate is the direction of the error, not its
       ! size
       g                          = L % partial(z)
       z % outcome % stationarity = sqrt(g % manifold % inner_product(g, g))
       z % outcome % estimate     = abs(L % estimate(z))

       ! The step, and the change it makes in the Lagrangian,
       ! -<g, dz>/2: the error of the iteration in the objective
       call g % multiply(-1.0_dp)
       dz     = this % solver % solve(L, z, g)
       change = 0.5_dp * abs(g % manifold % inner_product(g, dz))
       call z % add(dz)

       ! Stop when the error of the iteration is below the error of the
       ! discretization
       if (change <= z % outcome % estimate) exit

    end do steps

  end subroutine newton_minimize

  !=====================================================================!
  ! The cost of Newton: the cost of its solver for each step.
  !=====================================================================!

  impure function newton_cost(this, L, z) result(expense)

    class(newton)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: z
    type(cost)                       :: expense

    expense = this % solver % cost(L, z)

    error stop 'newton_cost: its body is not written yet; the interface states only its contract'

  end function newton_cost

  !=====================================================================!
  ! The peak memory of Newton: the peak of its solver, plus three
  ! fields, z, the partial g and the step dz, which Newton holds
  ! while its solver solves.
  !=====================================================================!

  impure function newton_demand(this, L, z) result(demand)

    class(newton)    , intent(inout) :: this
    class(lagrangian), intent(in)    :: L
    class(field)     , intent(in)    :: z
    type(memory)                     :: demand

    demand              = this % solver % demand(L, z)
    demand % num_fields = demand % num_fields + 3

  end function newton_demand

end module operation_newton
