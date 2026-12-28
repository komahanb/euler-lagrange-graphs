!=====================================================================!
! The restriction of a continuous field onto a discrete manifold.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_field) operation_continuous_field_restriction

  use operation_discrete_field, only : discrete_manifold, discrete_field

  implicit none

contains

  !=====================================================================!
  ! Restricts this continuous field onto omega: the value of each
  ! unknown at its own points of omega. A function of the polynomial
  ! family is one at its own point, so on its own points the values are
  ! the numbers. On a smoother basis the numbers of a point are the
  ! value there and its derivatives.
  !=====================================================================!

  module impure function continuous_restriction(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped
    type(discrete_field)   , allocatable        :: nodal_field

    if (.not. allocated(this % numbers)) error stop 'continuous_restriction: that of an expression is not written yet'

    select type (omega)
    class is (discrete_manifold)

       if (omega % family % number_of_basis_functions() /= this % manifold % basis % number_of_basis_functions()) &
            & error stop 'continuous_restriction: that onto the points of another basis is not written yet'

       allocate(nodal_field)
       nodal_field % manifold => omega

       allocate(nodal_field % origin, source = this)
       nodal_field % numbers = this % numbers

    class default

       error stop 'continuous_restriction: that onto a continuous manifold is not written yet'

    end select

    call move_alloc(nodal_field, mapped)

  end function continuous_restriction

end submodule operation_continuous_field_restriction
