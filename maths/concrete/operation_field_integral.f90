!=====================================================================!
! The integral of a field over a manifold: a field without a coordinate,
! which keeps the integrand and the lines it is integrated on.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_field_functions) operation_field_integral

  use operation_continuous_field, only : continuous_manifold, continuous_field

  implicit none

contains

  !=====================================================================!
  ! The integral of integrand over omega, or over any portion of it.
  !=====================================================================!

  module impure function integral(integrand, omega) result(total)

    class(field)   , intent(in)         :: integrand
    class(manifold), intent(in), target :: omega
    class(field)   , allocatable        :: total

    allocate(total, mold = integrand)
    total % manifold => omega

    select type (total)
    class is (continuous_field)

       select type (integrand)
       class is (continuous_field)

          select type (omega)
          class is (continuous_manifold)

             if (integrand % formula % root == 0) error stop 'integral: only that of a formula is written yet'

             total % assembly = omega % assembly

             if (.not. allocated(total % assembly % coordinate)) allocate(total % assembly % coordinate(0))

             associate (first => omega % assembly % line(:size(total % assembly % coordinate)) % first, &
                  &     last  => omega % assembly % line(:size(total % assembly % coordinate)) % last)
               call total % assembly % add_term(integrand % formula, pack(total % assembly % coordinate, first == last), pack(first, first == last))
             end associate

          end select

       end select

    class default

       error stop 'integral: that of a discrete field is not written yet'

    end select

  end function integral

end submodule operation_field_integral
