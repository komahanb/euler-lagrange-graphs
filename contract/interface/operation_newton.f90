!=====================================================================!
! Module for Newton's method: the step solves the second partials
! against the stationarity, by its linear solver, until the change a
! step makes in the Lagrangian, the iteration's error in the objective,
! is below the Lagrangian's estimate of its discretization's error in
! the objective. Both are errors in the objective, so they compare;
! there is no tolerance.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_newton

  use iso_fortran_env        , only : dp => real64
  use operation_cost         , only : cost
  use operation_memory       , only : memory
  use operation_field        , only : abstract_field
  use operation_lagrangian   , only : lagrangian, minimizer
  use operation_linear_solver, only : linear_solver

  implicit none

  private
  public :: newton

  type, extends(minimizer) :: newton
     class(linear_solver), allocatable :: solver
   contains
     procedure :: minimize => newton_minimize
     procedure :: cost     => newton_cost
     procedure :: demand   => newton_demand
  end type newton

contains

  subroutine newton_minimize(this, L, z)

    class(newton)        , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(inout) :: z

    class(abstract_field), allocatable :: g, dz

    real(dp) :: change

    do

       ! The stationarity, and the size of the estimate of the
       ! discretization's error in the objective, at z; its sign is the
       ! direction of the error, not its size
       g = L % stationarity(z)
       z % outcome % stationarity = sqrt(g % manifold % inner_product(g, g))
       z % outcome % estimate     = abs(L % estimate(z))

       ! The step, and the change it makes in the Lagrangian, -<g, dz>/2:
       ! the error of the iteration in the objective
       call g % multiply(-1.0_dp)
       dz = this % solver % solve(L, z, g)
       change = 0.5_dp * abs(g % manifold % inner_product(g, dz))
       call z % add(dz)

       ! The iteration's error below the discretization's
       if (change <= z % outcome % estimate) exit

    end do

  end subroutine newton_minimize

  function newton_cost(this, L, z) result(c)

    class(newton)        , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(cost)                        :: c

    c = this % solver % cost(L, z)
    error stop

  end function newton_cost

  !=====================================================================!
  ! Newton holds z, the stationarity g and the step dz while its solver
  ! solves: the solver's peak and three fields
  !=====================================================================!

  function newton_demand(this, L, z) result(m)

    class(newton)        , intent(in) :: this
    class(lagrangian)    , intent(in) :: L
    class(abstract_field), intent(in) :: z
    type(memory)                      :: m

    m = this % solver % demand(L, z)
    m % fields = m % fields + 3

  end function newton_demand

end module operation_newton
