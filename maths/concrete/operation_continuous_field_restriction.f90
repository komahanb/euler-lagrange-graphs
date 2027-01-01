!=====================================================================!
! The restriction of a continuous field onto another manifold.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_field) operation_continuous_field_restriction

  use operation_discrete_field, only : discrete_manifold, discrete_field

  implicit none

contains

  !=====================================================================!
  ! Restricts this continuous field onto omega: the value of each
  ! field at its own points of omega. A function of the polynomial
  ! family is one at its own point, so on its own points the values are
  ! the numbers. On a smoother basis the numbers of a point are the
  ! value there and its derivatives. An expression has no numbers until
  ! its fields have, so its restriction keeps the expression, and so
  ! does that onto a slice, an end or a portion of its manifold.
  !=====================================================================!

  module impure function continuous_restriction(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped
    type(discrete_field)   , allocatable        :: nodal_field
    integer                                     :: item

    select type (omega)
    class is (discrete_manifold)

       allocate(nodal_field)
       nodal_field % manifold => omega
       allocate(nodal_field % whole_field, source = this)

       numbers: if (allocated(this % numbers)) then

          if (omega % omega % basis % number_of_basis_functions() /= this % manifold % basis % number_of_basis_functions()) &
               & error stop 'continuous_restriction: that onto the points of another basis is not written yet'

          nodal_field % numbers = this % numbers

          if (.not. allocated(this % portion)) exit numbers

          ! A smoother basis has derivatives among its numbers
          fields: do item = 1, size(this % portion)
             if (any(this % portion(item) % line % continuity > 0)) nodal_field % differentiated = .true.
          end do fields

       end if numbers

       call move_alloc(nodal_field, mapped)

    class default

       if (allocated(this % numbers)) error stop 'continuous_restriction: that of a solution onto a continuous manifold is not written yet'

       allocate(mapped, source = this)
       mapped % manifold => omega

    end select

  end function continuous_restriction

end submodule operation_continuous_field_restriction
