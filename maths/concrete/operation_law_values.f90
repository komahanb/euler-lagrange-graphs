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
    integer                                    :: item

    if (any(this % laws % inequality)) error stop 'continuous_law_values: an inequality gives no value'

    select type (solution)
    class is (continuous_field)

       ! The objective has the portions of the solution, for their bases
       ! alone: they are cancelled, and add nothing to it
       allocate(objective, source = solution)
       deallocate(objective % numbers)
       objective % portion % orientation = 0

       laws: do item = 1, size(this % laws)
          call objective % add(this % laws(item) % slice % portion_integral(this % laws(item) % equation ** 2 / 2.0_dp))
       end do laws

       ! The Lagrangian of this objective has no law
       problem % manifold => solution % manifold
       allocate(problem % objective, source = objective)
       allocate(continuous_residual :: problem % constraints)
       allocate(problem % constraints % laws(0))

       call problem % minimize(solution)

    class default

       error stop 'continuous_law_values: that on points is not written yet'

    end select

  end subroutine continuous_law_values

end submodule operation_law_values
