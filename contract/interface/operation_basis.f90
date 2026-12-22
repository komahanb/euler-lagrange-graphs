!=====================================================================!
! Module for the bases of the manifold: a family of the continuous
! sibling, and the nodal basis of the discrete sibling. A basis
! supplies its step of enrichment and the placing of its unisolvent
! points; the manifold enriches (operation_field). A further family, a
! spline enriched by knot insertion or a Fourier basis enriched in
! modes, is added here alone.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_basis

  use iso_fortran_env, only : dp => real64
  use operation_field, only : basis, abstract_field

  implicit none

  private
  public :: polynomial, nodal

  !=====================================================================!
  ! Type that models a polynomial family: enriched in order, element by
  ! element; its unisolvent points placed again after each step
  !=====================================================================!

  type, extends(basis) :: polynomial
   contains
     procedure :: step  => polynomial_step
     procedure :: place => polynomial_place
  end type polynomial

  !=====================================================================!
  ! Type that models a nodal basis: one function a point, one at its own
  ! point and zero at the others; the points live inside it, at their
  ! coordinates. It enriches nothing and places nothing
  !=====================================================================!

  type, extends(basis) :: nodal
     real(dp), allocatable :: coordinates(:,:)
   contains
     procedure :: step  => nodal_step
     procedure :: place => nodal_place
  end type nodal

contains

  function polynomial_step(this, z, g) result(enriched)

    class(polynomial)    , intent(inout) :: this
    class(abstract_field), intent(in)    :: z, g
    logical                              :: enriched

    enriched = .false.
    error stop

  end function polynomial_step

  subroutine polynomial_place(this)

    class(polynomial), intent(inout) :: this

    error stop

  end subroutine polynomial_place

  function nodal_step(this, z, g) result(enriched)

    class(nodal)         , intent(inout) :: this
    class(abstract_field), intent(in)    :: z, g
    logical                              :: enriched

    enriched = .false.

  end function nodal_step

  subroutine nodal_place(this)

    class(nodal), intent(inout) :: this

  end subroutine nodal_place

end module operation_basis
