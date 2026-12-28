!=====================================================================!
! The elementary functions of a field: each acts on the value of the
! field at every point, so that of an expression is an expression.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_field_functions) operation_elementary_functions

  use operation_continuous_field, only : continuous_field
  use operation_expression      , only : expression, GREATER, SINE_NODE => SINE, COSINE_NODE => COSINE, EXPONENTIAL_NODE => EXPONENTIAL, &
       & LOGARITHM_NODE => LOGARITHM, TANGENT_NODE => TANGENT, ROOT_NODE => ROOT, HEAVISIDE_NODE => HEAVISIDE, NORMALIZED_COSH_NODE => NORMALIZED_COSH, COORDINATE

  implicit none

contains

  !=====================================================================!
  ! The sine of angle at each point.
  !=====================================================================!

  module impure function sin(angle) result(sine)

    class(field), intent(in)  :: angle
    class(field), allocatable :: sine

    allocate(sine, source = angle)

    select type (sine)
    class is (continuous_field)
       call sine % formula % transform(SINE_NODE)
    class default

       error stop 'sin: that of a discrete field is not written yet'

    end select

  end function sin

  !=====================================================================!
  ! The cosine of angle at each point.
  !=====================================================================!

  module impure function cos(angle) result(cosine)

    class(field), intent(in)  :: angle
    class(field), allocatable :: cosine

    allocate(cosine, source = angle)

    select type (cosine)
    class is (continuous_field)
       call cosine % formula % transform(COSINE_NODE)
    class default

       error stop 'cos: that of a discrete field is not written yet'

    end select

  end function cos

  !=====================================================================!
  ! The exponential of exponent at each point.
  !=====================================================================!

  module impure function exp(exponent) result(power)

    class(field), intent(in)  :: exponent
    class(field), allocatable :: power

    allocate(power, source = exponent)

    select type (power)
    class is (continuous_field)
       call power % formula % transform(EXPONENTIAL_NODE)
    class default

       error stop 'exp: that of a discrete field is not written yet'

    end select

  end function exp

  !=====================================================================!
  ! The natural logarithm of argument at each point.
  !=====================================================================!

  module impure function log(argument) result(logarithm)

    class(field), intent(in)  :: argument
    class(field), allocatable :: logarithm

    allocate(logarithm, source = argument)

    select type (logarithm)
    class is (continuous_field)
       call logarithm % formula % transform(LOGARITHM_NODE)
    class default

       error stop 'log: that of a discrete field is not written yet'

    end select

  end function log

  !=====================================================================!
  ! The hyperbolic tangent of argument at each point.
  !=====================================================================!

  module impure function tanh(argument) result(tangent)

    class(field), intent(in)  :: argument
    class(field), allocatable :: tangent

    allocate(tangent, source = argument)

    select type (tangent)
    class is (continuous_field)
       call tangent % formula % transform(TANGENT_NODE)
    class default

       error stop 'tanh: that of a discrete field is not written yet'

    end select

  end function tanh

  !=====================================================================!
  ! The square root of square at each point.
  !=====================================================================!

  module impure function sqrt(square) result(root)

    class(field), intent(in)  :: square
    class(field), allocatable :: root

    allocate(root, source = square)

    select type (root)
    class is (continuous_field)
       call root % formula % transform(ROOT_NODE)
    class default

       error stop 'sqrt: that of a discrete field is not written yet'

    end select

  end function sqrt

  !=====================================================================!
  ! The larger of bound and argument at each point.
  !=====================================================================!

  module impure function max(bound, argument) result(larger)

    real(dp)        , intent(in)  :: bound
    class(field)    , intent(in)  :: argument
    class(field)    , allocatable :: larger
    type(expression)              :: constant

    call constant % append_number(bound)
    allocate(larger, source = argument)

    select type (larger)
    class is (continuous_field)
       call larger % formula % combine(GREATER, constant)
    class default

       error stop 'max: that of a discrete field is not written yet'

    end select

  end function max

  !=====================================================================!
  ! The unit step of argument at each point: one where it is positive,
  ! and zero elsewhere. The slope of a step is not read by a quadrature,
  ! so an argument with an unknown, a design among them, is refused.
  !=====================================================================!

  module impure function heaviside(argument) result(step)

    class(field), intent(in)  :: argument
    class(field), allocatable :: step

    allocate(step, source = argument)

    select type (step)
    class is (continuous_field)

       if (any(step % formula % node(1, step % formula % variables()) /= COORDINATE)) &
            & error stop 'heaviside: the step of an unknown has no slope that a quadrature reads'

       call step % formula % transform(HEAVISIDE_NODE)

    class default

       error stop 'heaviside: that of a discrete field is not written yet'

    end select

  end function heaviside

  !=====================================================================!
  ! The normalized hyperbolic cosine at each point, 2 (cosh(argument) -
  ! 1) / argument ** 2, which is one where argument is zero.
  !=====================================================================!

  module impure function normalized_cosh(argument) result(ratio)

    class(field), intent(in)  :: argument
    class(field), allocatable :: ratio

    allocate(ratio, source = argument)

    select type (ratio)
    class is (continuous_field)
       call ratio % formula % transform(NORMALIZED_COSH_NODE)
    class default

       error stop 'normalized_cosh: that of a discrete field is not written yet'

    end select

  end function normalized_cosh

end submodule operation_elementary_functions
