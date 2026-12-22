!=====================================================================!
! Module for the nodal basis, the discrete manifold's basis: one
! function a point, one at its own point and zero at the others. A
! family of the continuous manifold is the example's (front_end).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_basis

  use iso_fortran_env, only : dp => real64
  use operation_field, only : basis, manifold, abstract_field

  implicit none

  private
  public :: nodal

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
