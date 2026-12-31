!=====================================================================!
! Module for the discrete Lagrangian: the restriction of a continuous
! Lagrangian onto the unisolvent points of its basis. Its fields are
! the coefficients in the nodal basis of those points, and it is the
! continuous Lagrangian at the fields prolonged, L_h(z_h) = L(P z_h).
! So by the chain rule each fact it states is that of the continuous
! one there, restricted back; the statement, both maps and the facts
! are written once, in lagrangian, and this kind states nothing of its
! own.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_discrete_lagrangian

  use operation_lagrangian, only : lagrangian

  implicit none

  private
  public :: discrete_lagrangian

  type, extends(lagrangian) :: discrete_lagrangian
  end type discrete_lagrangian

end module operation_discrete_lagrangian
