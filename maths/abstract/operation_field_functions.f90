!=====================================================================!
! Module for the functions of a field, and for its integral. A function
! acts on the value of the field at each point. The integral of a field
! over a manifold is the inner product of the field with one, and it is
! a field itself, without a coordinate: an objective.
!
! They are plain functions, so that they take an expression, sin(x - y),
! which a type-bound function does not. They have the names of
! mathematics, and those are also the names of the intrinsic functions
! of a real, so a module that uses both renames one of them:
!
!      use operation_field_functions, only : field_root => sqrt.
!
! For the same reason they are in a module of their own: the module of
! the field takes the square root of a real.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_field_functions

  use iso_fortran_env, only : dp => real64
  use operation_field, only : manifold, field

  implicit none

  private
  public :: integral, sin, cos, exp, log, tanh, sqrt, max, heaviside, normalized_cosh

  interface

     !----------------------------------------------------------------!
     ! Interface for the integral of integrand over omega, or over any
     ! portion of it; its body is in operation_field_integral, since it
     ! reads the kind of the field. Those of the functions are in
     ! operation_elementary_functions.
     !----------------------------------------------------------------!

     module impure function integral(integrand, omega) result(total)
       class(field)   , intent(in)         :: integrand
       class(manifold), intent(in), target :: omega
       class(field)   , allocatable        :: total
     end function integral

     !----------------------------------------------------------------!
     ! Interface for the sine of angle at each point.
     !----------------------------------------------------------------!

     module impure function sin(angle) result(sine)
       class(field), intent(in)  :: angle
       class(field), allocatable :: sine
     end function sin

     !----------------------------------------------------------------!
     ! Interface for the cosine of angle at each point.
     !----------------------------------------------------------------!

     module impure function cos(angle) result(cosine)
       class(field), intent(in)  :: angle
       class(field), allocatable :: cosine
     end function cos

     !----------------------------------------------------------------!
     ! Interface for the exponential of exponent at each point.
     !----------------------------------------------------------------!

     module impure function exp(exponent) result(power)
       class(field), intent(in)  :: exponent
       class(field), allocatable :: power
     end function exp

     !----------------------------------------------------------------!
     ! Interface for the natural logarithm of argument at each point.
     !----------------------------------------------------------------!

     module impure function log(argument) result(logarithm)
       class(field), intent(in)  :: argument
       class(field), allocatable :: logarithm
     end function log

     !----------------------------------------------------------------!
     ! Interface for the hyperbolic tangent of argument at each point.
     !----------------------------------------------------------------!

     module impure function tanh(argument) result(tangent)
       class(field), intent(in)  :: argument
       class(field), allocatable :: tangent
     end function tanh

     !----------------------------------------------------------------!
     ! Interface for the square root of square at each point.
     !----------------------------------------------------------------!

     module impure function sqrt(square) result(root)
       class(field), intent(in)  :: square
       class(field), allocatable :: root
     end function sqrt

     !----------------------------------------------------------------!
     ! Interface for the larger of bound and argument at each point.
     !----------------------------------------------------------------!

     module impure function max(bound, argument) result(larger)
       real(dp)    , intent(in)  :: bound
       class(field), intent(in)  :: argument
       class(field), allocatable :: larger
     end function max

     !----------------------------------------------------------------!
     ! Interface for the unit step of argument at each point: one where
     ! it is positive, and zero elsewhere. A step of an unknown stops
     ! the program.
     !----------------------------------------------------------------!

     module impure function heaviside(argument) result(step)
       class(field), intent(in)  :: argument
       class(field), allocatable :: step
     end function heaviside

     !----------------------------------------------------------------!
     ! Interface for the normalized hyperbolic cosine at each point,
     ! 2 (cosh(argument) - 1) / argument ** 2, one where argument is
     ! zero.
     !----------------------------------------------------------------!

     module impure function normalized_cosh(argument) result(ratio)
       class(field), intent(in)  :: argument
       class(field), allocatable :: ratio
     end function normalized_cosh

  end interface

end module operation_field_functions
