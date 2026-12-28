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
    type(continuous_field)                     :: objective
    type(continuous_lagrangian)                :: problem
    integer                                    :: item

    if (any(this % laws % inequality)) error stop 'continuous_law_values: an inequality gives no value'

    select type (solution)
    class is (continuous_field)

       ! The objective, on the bases of the solution
       objective % manifold => solution % manifold
       objective % box % axis   = solution % box % axis
       objective % box % line   = solution % box % line
       objective % unknown_name = solution % unknown_name
       objective % degree       = solution % degree
       objective % continuity   = solution % continuity
       objective % last_number  = solution % last_number
       objective % num_points   = solution % num_points
       objective % block        = solution % block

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
