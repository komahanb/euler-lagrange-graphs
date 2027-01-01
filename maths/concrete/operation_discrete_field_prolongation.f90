!=====================================================================!
! The prolongation of a discrete field onto a continuous manifold.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_discrete_field) operation_discrete_field_prolongation

  use operation_continuous_field, only : continuous_field

  implicit none

contains

  !=====================================================================!
  ! Prolongs this discrete field onto omega: each value times its nodal
  ! function, summed. A function is one at its own point, so the values
  ! are the numbers of the continuous field.
  !=====================================================================!

  module impure function discrete_prolongation(this, omega) result(mapped)

    class(discrete_field), intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(field)         , allocatable        :: mapped

    if (.not. allocated(this % whole_field)) error stop 'discrete_prolongation: that of a field made on the points is not written yet'

    allocate(mapped, source = this % whole_field)
    mapped % manifold => omega

    select type (mapped)
    class is (continuous_field)
       if (allocated(this % numbers)) mapped % numbers = this % numbers
    end select

  end function discrete_prolongation

end submodule operation_discrete_field_prolongation
