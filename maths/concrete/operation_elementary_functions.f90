!=====================================================================!
! The elementary functions of a field: each acts on the value of the
! field at every point, by the transform of its own kind.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_field_functions) operation_elementary_functions

  use operation_expression, only : GREATER, SINE_NODE => SINE, COSINE_NODE => COSINE, EXPONENTIAL_NODE => EXPONENTIAL, &
       & LOGARITHM_NODE => LOGARITHM, TANGENT_NODE => TANGENT, ROOT_NODE => ROOT, HEAVISIDE_NODE => HEAVISIDE, NORMALIZED_COSH_NODE => NORMALIZED_COSH

  implicit none

contains

  !=====================================================================!
  ! The sine of angle at each point.
  !=====================================================================!

  module impure function sin(angle) result(sine)

    class(field), intent(in)  :: angle
    class(field), allocatable :: sine

    allocate(sine, source = angle)
    call sine % transform(SINE_NODE)

  end function sin

  !=====================================================================!
  ! The cosine of angle at each point.
  !=====================================================================!

  module impure function cos(angle) result(cosine)

    class(field), intent(in)  :: angle
    class(field), allocatable :: cosine

    allocate(cosine, source = angle)
    call cosine % transform(COSINE_NODE)

  end function cos

  !=====================================================================!
  ! The exponential of exponent at each point.
  !=====================================================================!

  module impure function exp(exponent) result(power)

    class(field), intent(in)  :: exponent
    class(field), allocatable :: power

    allocate(power, source = exponent)
    call power % transform(EXPONENTIAL_NODE)

  end function exp

  !=====================================================================!
  ! The natural logarithm of argument at each point.
  !=====================================================================!

  module impure function log(argument) result(logarithm)

    class(field), intent(in)  :: argument
    class(field), allocatable :: logarithm

    allocate(logarithm, source = argument)
    call logarithm % transform(LOGARITHM_NODE)

  end function log

  !=====================================================================!
  ! The hyperbolic tangent of argument at each point.
  !=====================================================================!

  module impure function tanh(argument) result(tangent)

    class(field), intent(in)  :: argument
    class(field), allocatable :: tangent

    allocate(tangent, source = argument)
    call tangent % transform(TANGENT_NODE)

  end function tanh

  !=====================================================================!
  ! The square root of square at each point.
  !=====================================================================!

  module impure function sqrt(square) result(root)

    class(field), intent(in)  :: square
    class(field), allocatable :: root

    allocate(root, source = square)
    call root % transform(ROOT_NODE)

  end function sqrt

  !=====================================================================!
  ! The larger of bound and argument at each point.
  !=====================================================================!

  module impure function max(bound, argument) result(larger)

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

  module impure function heaviside(argument) result(step)

    class(field), intent(in)  :: argument
    class(field), allocatable :: step

    allocate(step, source = argument)
    call step % transform(HEAVISIDE_NODE)

  end function heaviside

  !=====================================================================!
  ! The normalized hyperbolic cosine at each point, 2 (cosh(argument) -
  ! 1) / argument ** 2, which is one where argument is zero.
  !=====================================================================!

  module impure function normalized_cosh(argument) result(ratio)

    class(field), intent(in)  :: argument
    class(field), allocatable :: ratio

    allocate(ratio, source = argument)
    call ratio % transform(NORMALIZED_COSH_NODE)

  end function normalized_cosh

end submodule operation_elementary_functions
