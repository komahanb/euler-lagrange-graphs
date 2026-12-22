!=====================================================================!
! Module for the bases of the manifold: a family of the continuous
! manifold, and the nodal basis of the discrete manifold. A basis
! enriches as its family allows and makes its unisolvent points; the
! manifold's enrich calls the basis's (operation_field). A further
! family, a spline enriched by knot insertion or a Fourier basis
! enriched in modes, is added here alone.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_basis

  use iso_fortran_env, only : dp => real64
  use operation_field, only : basis, manifold, abstract_field

  implicit none

  private
  public :: polynomial, nodal

  !=====================================================================!
  ! Type that models a polynomial family: enriched in order, element by
  ! element; its unisolvent points made from the order it has
  !=====================================================================!

  type, extends(basis) :: polynomial
   contains
     procedure :: enrich            => polynomial_enrich
     procedure :: unisolvent_points => polynomial_unisolvent_points
  end type polynomial

  !=====================================================================!
  ! Type that models a nodal basis: one function a point, one at its own
  ! point and zero at the others. It enriches nothing, and its
  ! unisolvent points are the discrete manifold that holds it
  !=====================================================================!

  type, extends(basis) :: nodal
   contains
     procedure :: enrich            => nodal_enrich
     procedure :: unisolvent_points => nodal_unisolvent_points
  end type nodal

contains

  function polynomial_enrich(this, z, g, goal_error) result(enriched)

    class(polynomial)    , intent(inout) :: this
    class(abstract_field), intent(in)    :: z, g
    real(dp)             , intent(in)    :: goal_error
    logical                              :: enriched

    enriched = .false.
    error stop

  end function polynomial_enrich

  function polynomial_unisolvent_points(this) result(unisolvent_points)

    class(polynomial), intent(in)  :: this
    class(manifold)  , allocatable :: unisolvent_points

    error stop

  end function polynomial_unisolvent_points

  function nodal_enrich(this, z, g, goal_error) result(enriched)

    class(nodal)         , intent(inout) :: this
    class(abstract_field), intent(in)    :: z, g
    real(dp)             , intent(in)    :: goal_error
    logical                              :: enriched

    enriched = .false.

  end function nodal_enrich

  ! Unallocated: the discrete manifold that holds it is its unisolvent
  ! points
  function nodal_unisolvent_points(this) result(unisolvent_points)

    class(nodal)   , intent(in)  :: this
    class(manifold), allocatable :: unisolvent_points

  end function nodal_unisolvent_points

end module operation_basis
