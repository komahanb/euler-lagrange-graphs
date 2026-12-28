!=====================================================================!
! The integral of a field over a manifold: a field without a coordinate,
! which keeps the integrand and the lines it is integrated on.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_field_functions) operation_field_integral

  implicit none

contains

  !=====================================================================!
  ! The integral of integrand over omega, or over any portion of it.
  !=====================================================================!

  module impure function integral(integrand, omega) result(total)

    class(field)   , intent(in)         :: integrand
    class(manifold), intent(in), target :: omega
    class(field)   , allocatable        :: total

    allocate(total, source = omega % integral(integrand))

  end function integral

end submodule operation_field_integral
