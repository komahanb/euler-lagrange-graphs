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
  use operation_field, only : manifold, field, GREATER, SINE_NODE => SINE, COSINE_NODE => COSINE, EXPONENTIAL_NODE => EXPONENTIAL, &
       & LOGARITHM_NODE => LOGARITHM, TANGENT_NODE => TANGENT, ROOT_NODE => ROOT, HEAVISIDE_NODE => HEAVISIDE, &
       & NORMALIZED_COSH_NODE => NORMALIZED_COSH

  implicit none

  private
  public :: integral, sin, cos, exp, log, tanh, sqrt, max, heaviside, normalized_cosh

contains

  !=====================================================================!
  ! The integral of integrand over omega, or over any portion of it.
  !=====================================================================!

  impure function integral(integrand, omega) result(total)

    class(field)   , intent(in)         :: integrand
    class(manifold), intent(in), target :: omega
    class(field)   , allocatable        :: total

    allocate(total, source = omega % integral(integrand))

  end function integral

  !=====================================================================!
  ! The sine of angle at each point.
  !=====================================================================!

  impure function sin(angle) result(sine)

    class(field), intent(in)  :: angle
    class(field), allocatable :: sine

    allocate(sine, source = angle)
    call sine % transform(SINE_NODE)

  end function sin

  !=====================================================================!
  ! The cosine of angle at each point.
  !=====================================================================!

  impure function cos(angle) result(cosine)

    class(field), intent(in)  :: angle
    class(field), allocatable :: cosine

    allocate(cosine, source = angle)
    call cosine % transform(COSINE_NODE)

  end function cos

  !=====================================================================!
  ! The exponential of exponent at each point.
  !=====================================================================!

  impure function exp(exponent) result(power)

    class(field), intent(in)  :: exponent
    class(field), allocatable :: power

    allocate(power, source = exponent)
    call power % transform(EXPONENTIAL_NODE)

  end function exp

  !=====================================================================!
  ! The natural logarithm of argument at each point.
  !=====================================================================!

  impure function log(argument) result(logarithm)

    class(field), intent(in)  :: argument
    class(field), allocatable :: logarithm

    allocate(logarithm, source = argument)
    call logarithm % transform(LOGARITHM_NODE)

  end function log

  !=====================================================================!
  ! The hyperbolic tangent of argument at each point.
  !=====================================================================!

  impure function tanh(argument) result(tangent)

    class(field), intent(in)  :: argument
    class(field), allocatable :: tangent

    allocate(tangent, source = argument)
    call tangent % transform(TANGENT_NODE)

  end function tanh

  !=====================================================================!
  ! The square root of square at each point.
  !=====================================================================!

  impure function sqrt(square) result(root)

    class(field), intent(in)  :: square
    class(field), allocatable :: root

    allocate(root, source = square)
    call root % transform(ROOT_NODE)

  end function sqrt

  !=====================================================================!
  ! The larger of bound and argument at each point.
  !=====================================================================!

  impure function max(bound, argument) result(larger)

    real(dp)    , intent(in)  :: bound
    class(field), intent(in)  :: argument
    class(field), allocatable :: larger

    allocate(larger, source = argument)
    call larger % transform(GREATER, bound)

  end function max

  !=====================================================================!
  ! The unit step of argument at each point: one where it is positive,
  ! and zero elsewhere.
  !=====================================================================!

  impure function heaviside(argument) result(step)

    class(field), intent(in)  :: argument
    class(field), allocatable :: step

    allocate(step, source = argument)
    call step % transform(HEAVISIDE_NODE)

  end function heaviside

  !=====================================================================!
  ! The normalized hyperbolic cosine at each point, 2 (cosh(argument) -
  ! 1) / argument ** 2, which is one where argument is zero.
  !=====================================================================!

  impure function normalized_cosh(argument) result(ratio)

    class(field), intent(in)  :: argument
    class(field), allocatable :: ratio

    allocate(ratio, source = argument)
    call ratio % transform(NORMALIZED_COSH_NODE)

  end function normalized_cosh

end module operation_field_functions
