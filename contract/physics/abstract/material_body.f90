!=====================================================================!
! Module for a body and its laws. A body is made of three things: its
! material, the manifold whose coordinates name its particles at each
! instant; the density of its mass; and its parametrization, the place
! of each particle in space, a field of those coordinates and of the
! unknowns. The unknowns tell the kinds of body apart:
!
!      x = c                      a point, by its centre c
!      x = c + C(q) X             a rigid body, by its attitude q too
!      x = c + C(q) (X + u(X))    an elastic body, by u(X) too.
!
! The rest is calculus. The velocity is the derivative of the
! parametrization in time, the kinetic energy is half the density times
! the square of the velocity, and the law of each unknown is the
! stationarity in it of the Lagrangian density, the kinetic energy less
! the potential energy. So both are written here once, for every kind of
! body. Rigid bodies, elastic bodies and vehicles are its kinds.
!
! The module reads the abstractions of mathematics alone, the manifold,
! the field and the residual, and names no kind of them.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module material_body

  use iso_fortran_env, only : dp => real64
  use operation_field, only : manifold, field, residual

  implicit none

  private
  public :: body

  !=====================================================================!
  ! Type that models a body: its material with the density of its mass,
  ! its parametrization, and what follows from them.
  !=====================================================================!

  type, abstract :: body

     class(manifold), allocatable :: material   ! its particles, at each instant
     class(field)   , allocatable :: density    ! its mass, by the measure of the material

   contains

     procedure(parametrization_interface), deferred        :: parametrization   ! the place of each particle
     procedure                           , non_overridable :: kinetic_energy    ! its density, half rho v . v
     procedure                           , non_overridable :: laws              ! one for each unknown

  end type body

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the parametrization of the body: the place of each
     ! particle at each instant, a field of the material with one
     ! component for each dimension of space. It reads the unknowns of
     ! the body.
     !----------------------------------------------------------------!

     impure function parametrization_interface(this) result(place)

       import :: body, field

       class(body) , intent(in), target :: this
       class(field), allocatable        :: place

     end function parametrization_interface

  end interface

contains

  !=====================================================================!
  ! The density of the kinetic energy: half the density of the mass
  ! times the square of the velocity, the derivative of the
  ! parametrization in time.
  !=====================================================================!

  impure function kinetic_energy(this) result(energy)

    class(body) , intent(in), target :: this
    class(field), allocatable        :: energy, instant, place, velocity

    instant  = this % material % coordinate('t')
    place    = this % parametrization()
    velocity = place % derivative(instant)
    energy   = 0.5_dp * this % density * velocity % dot(velocity)

  end function kinetic_energy

  !=====================================================================!
  ! The laws of the body: one for each unknown that its parametrization
  ! reads, the stationarity in it of the Lagrangian density. The law of
  ! an unknown is integrated over the coordinates of the material that
  ! the unknown does not depend on: over the whole body for an unknown
  ! of time alone, and over the section of a beam for one of time and of
  ! the place along the beam.
  !=====================================================================!

  impure function laws(this, lagrangian_density) result(stationarity)

    class(body)    , intent(in), target :: this
    class(field)   , intent(in)         :: lagrangian_density
    class(residual), allocatable        :: stationarity

    error stop 'laws: its body is not written yet; the interface states only its contract'

  end function laws

end module material_body
