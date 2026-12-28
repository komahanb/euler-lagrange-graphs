!=====================================================================!
! The values of the unknowns where the laws of a continuous residual
! hold.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_field) operation_law_values

  use operation_continuous_lagrangian, only : continuous_lagrangian

  implicit none

contains

  !=====================================================================!
  ! Gives the unknowns of the solution the values where these laws
  ! hold: where the objective, the integral of half the square of each
  ! equation, is least. An unknown that no law reads keeps its own.
  !=====================================================================!

  recursive module impure subroutine continuous_law_values(this, solution)

    class(continuous_residual) , intent(in)    :: this
    class(field)               , intent(inout) :: solution
    type(continuous_field)     , allocatable   :: objective
    type(continuous_lagrangian)                :: problem

    select type (solution)
    class is (continuous_field)

       ! The objective has the portions of the solution, for their bases
       ! alone: they are cancelled, and add nothing to it
       allocate(objective, source = solution)
       deallocate(objective % numbers)
       objective % portion % orientation = 0

       call add_equations(this)

       ! The Lagrangian of this objective has no law
       problem % manifold => solution % manifold
       allocate(problem % objective, source = objective)
       allocate(continuous_residual :: problem % constraints)

       call problem % minimize(solution)

    class default

       error stop 'continuous_law_values: that on points is not written yet'

    end select

  contains

    !===================================================================!
    ! Adds half the square of the equation of each law to the objective,
    ! over the slice of the law.
    !===================================================================!

    recursive impure subroutine add_equations(law)

      class(residual), intent(in) :: law

      if (law % inequality) error stop 'continuous_law_values: an inequality gives no value'

      call objective % add(law % slice % portion_integral(law % equation ** 2 / 2.0_dp))

      if (allocated(law % joined)) call add_equations(law % joined)

    end subroutine add_equations

  end subroutine continuous_law_values

end submodule operation_law_values
