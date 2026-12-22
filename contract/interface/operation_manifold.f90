!=====================================================================!
! Module for the two siblings of the manifold, with one interface: one
! member, the basis, and one binding of their own, the inner product,
! with the quadrature it owns. The continuous sibling is Omega, its
! basis a family; the discrete sibling is the unisolvent points of a
! basis, its own basis nodal. The errors and enrich are the abstract
! manifold's, written once (operation_field).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_manifold

  use iso_fortran_env, only : dp => real64
  use operation_field, only : manifold, abstract_field

  implicit none

  private
  public :: continuous_manifold, discrete_manifold

  !=====================================================================!
  ! Type that models the discrete sibling: its basis nodal, its inner
  ! product M_h a sum over its points, exact there
  !=====================================================================!

  type, extends(manifold) :: discrete_manifold
   contains
     procedure :: inner_product => quadrature
     procedure :: refine        => discrete_refine
  end type discrete_manifold

  !=====================================================================!
  ! Type that models the continuous sibling, Omega: its basis a family,
  ! its inner product M the exact integral where the expression closes,
  ! a quadrature of its own otherwise
  !=====================================================================!

  type, extends(manifold) :: continuous_manifold
   contains
     procedure :: inner_product => integration
     procedure :: refine        => continuous_refine
  end type continuous_manifold

contains

  function quadrature(this, x, y) result(s)

    class(discrete_manifold), intent(in) :: this
    class(abstract_field)   , intent(in) :: x, y
    real(dp)                             :: s

    s = 0.0_dp
    error stop

  end function quadrature

  ! A sum over its points is exact: no point is added
  subroutine discrete_refine(this)

    class(discrete_manifold), intent(inout) :: this

  end subroutine discrete_refine

  function integration(this, x, y) result(s)

    class(continuous_manifold), intent(in) :: this
    class(abstract_field)     , intent(in) :: x, y
    real(dp)                               :: s

    s = 0.0_dp
    error stop

  end function integration

  subroutine continuous_refine(this)

    class(continuous_manifold), intent(inout) :: this

    error stop

  end subroutine continuous_refine

end module operation_manifold
