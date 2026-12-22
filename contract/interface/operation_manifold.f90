!=====================================================================!
! Module for the two manifolds, continuous and discrete, with one
! interface: one member, the basis, and the inner product, with its
! quadrature points. The continuous manifold is Omega, its
! basis a family; the discrete manifold is the unisolvent points of a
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
  ! Type that models the discrete manifold: its basis nodal, its inner
  ! product M_h a sum over its points, exact there
  !=====================================================================!

  type, extends(manifold) :: discrete_manifold
   contains
     procedure :: inner_product         => quadrature
     procedure :: add_quadrature_points => discrete_add_quadrature_points
  end type discrete_manifold

  !=====================================================================!
  ! Type that models the continuous manifold, Omega: its basis a family,
  ! its inner product M the exact integral where the expression closes,
  ! quadrature at its own quadrature points otherwise
  !=====================================================================!

  type, extends(manifold) :: continuous_manifold
   contains
     procedure :: inner_product         => integration
     procedure :: add_quadrature_points => continuous_add_quadrature_points
  end type continuous_manifold

contains

  function quadrature(this, x, y) result(s)

    class(discrete_manifold), intent(in) :: this
    class(abstract_field)   , intent(in) :: x, y
    real(dp)                             :: s

    s = 0.0_dp
    error stop

  end function quadrature

  ! A sum over its points is exact: no quadrature point is added
  subroutine discrete_add_quadrature_points(this)

    class(discrete_manifold), intent(inout) :: this

  end subroutine discrete_add_quadrature_points

  function integration(this, x, y) result(s)

    class(continuous_manifold), intent(in) :: this
    class(abstract_field)     , intent(in) :: x, y
    real(dp)                               :: s

    s = 0.0_dp
    error stop

  end function integration

  subroutine continuous_add_quadrature_points(this)

    class(continuous_manifold), intent(inout) :: this

    error stop

  end subroutine continuous_add_quadrature_points

end module operation_manifold
