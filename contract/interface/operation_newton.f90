!=====================================================================!
! Module for Newton's method: the step solves the second partials
! against the stationarity, by its linear solver, until the norm of
! the stationarity meets the estimate, or the step no longer changes
! the unknowns.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_newton

  use iso_fortran_env        , only : dp => real64
  use operation_cost         , only : cost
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
  end type newton

contains

  subroutine newton_minimize(this, L, z)

    class(newton)        , intent(inout) :: this
    class(lagrangian)    , intent(in)    :: L
    class(abstract_field), intent(inout) :: z

    class(abstract_field), allocatable :: g, dz

    do

       ! The stationarity reduced to the estimate of the error
       g = L % stationarity(z)
       z % outcome % stationarity = sqrt(g % manifold % inner_product(g, g))
       if (z % outcome % stationarity <= z % outcome % estimate) exit

       ! The step, unless it no longer changes z: the rounding of the
       ! arithmetic is reached
       call g % multiply(-1.0_dp)
       dz = this % solver % solve(L, z, g)
       if (sqrt(dz % manifold % inner_product(dz, dz)) <= epsilon(1.0_dp) * sqrt(z % manifold % inner_product(z, z))) exit
       call z % add(dz)

    end do

  end subroutine newton_minimize

  function newton_cost(this, L) result(c)

    class(newton)    , intent(in) :: this
    class(lagrangian), intent(in) :: L
    type(cost)                    :: c

    error stop

  end function newton_cost

end module operation_newton
