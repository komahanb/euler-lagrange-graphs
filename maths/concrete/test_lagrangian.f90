!=====================================================================!
! Tests of the assembly of a Lagrangian: decay and its design, the
! oscillator of Van der Pol and its design gradient, and a membrane on a
! square. The errors must fall at the order of each basis.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_lagrangian

  use iso_fortran_env                , only : dp => real64
  use operation_expression           , only : expression, UNKNOWN, COORDINATE, PRODUCT, SUM, EXPONENTIAL, SINE, COSINE
  use operation_lagrangian_assembly  , only : lagrangian_assembly
  use operation_continuous_field     , only : continuous_field, continuous_manifold, continuous_residual
  use operation_continuous_lagrangian, only : continuous_lagrangian
  use operation_lagrangian           , only : STATES
  use operation_polynomial           , only : polynomial

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp)   ! the half of the turn
  integer             :: degree, level
  real(dp)            :: objective(3), kappa(3), error(3), exact, slope, above, below, multiplier, unused, order(2)

  ! J is the integral of u ** 2, for u' + s u = 0, u(0) = 1 and s = 2
  exact = (1 - exp(-4.0_dp)) / 4
  slope = exp(-4.0_dp) / 2 - (1 - exp(-4.0_dp)) / 8
  print '(a)', ' decay, the errors of J and of dJ/ds'

  decay_degrees: do degree = 1, 3
     decay_levels: do level = 1, 3
        call decay(degree, 2 ** (level + 1), 2.0_dp, .false., objective(level), kappa(level))
     end do decay_levels

     order(1) = log(abs(objective(2) - exact) / abs(objective(3) - exact)) / log(2.0_dp)
     order(2) = log(abs(-kappa(2) - slope) / abs(-kappa(3) - slope)) / log(2.0_dp)
     print '(a, i2, 3es10.2, a, f5.2, a, 3es10.2, a, f5.2)', '  degree', degree, abs(objective - exact), ' order', &
          & order(1), '  |', abs(-kappa - slope), ' order', order(2)

     if (any(order < 2 * degree - 0.2_dp)) error stop ' FAIL : the order of decay'

  end do decay_degrees

  call decay(3, 16, 1.0_dp, .true., unused, multiplier)
  print '(a, es10.2)', ' the design found from s = 1, its error', abs(multiplier - 2)

  if (abs(multiplier - 2) > 1.0e-8_dp) error stop ' FAIL : the design of decay'

  call oscillator(3, 40, 1.0_dp, unused, multiplier)
  call oscillator(3, 40, 1.0_dp + 1.0e-4_dp, above, unused)
  call oscillator(3, 40, 1.0_dp - 1.0e-4_dp, below, unused)
  slope = (above - below) / 2.0e-4_dp
  print '(a, 2f16.10, es10.2)', ' Van der Pol dJ/dmu, by the multiplier and by a difference', -multiplier, slope, abs(multiplier + slope)

  if (abs(multiplier + slope) > 1.0e-8_dp) error stop ' FAIL : the design gradient of Van der Pol'

  print '(a)', ' membrane on a square, the errors at the nodes'

  membrane_degrees: do degree = 1, 4
     membrane_levels: do level = 1, 3
        call membrane(degree, 2 ** level, error(level))
     end do membrane_levels

     order(1) = log(error(2) / error(3)) / log(2.0_dp)
     print '(a, i2, 3es10.2, a, f5.2)', '  degree', degree, error, ' order', order(1)

     if (order(1) < degree + 0.8_dp) error stop ' FAIL : the order of the membrane'

  end do membrane_degrees

  print '(a)', ' PASS : the assembly of a Lagrangian'

contains

  !=====================================================================!
  ! The expression of an unknown, by its name with its arguments.
  !=====================================================================!

  pure function unknown_field(name) result(formula)

    character(len=*), intent(in) :: name
    type(expression)             :: formula

    call formula % append_leaf(UNKNOWN, name)

  end function unknown_field

  !=====================================================================!
  ! The expression of a coordinate, by its name.
  !=====================================================================!

  pure function coordinate_field(name) result(formula)

    character(len=*), intent(in) :: name
    type(expression)             :: formula

    call formula % append_leaf(COORDINATE, name)

  end function coordinate_field

  !=====================================================================!
  ! The expression of a number.
  !=====================================================================!

  pure function number(value) result(formula)

    real(dp)        , intent(in) :: value
    type(expression)             :: formula

    call formula % append_number(value)

  end function number

  !=====================================================================!
  ! Two expressions, joined by an operator.
  !=====================================================================!

  pure function joined(left, operation, right) result(formula)

    type(expression), intent(in) :: left, right
    integer         , intent(in) :: operation
    type(expression)             :: formula

    formula = left
    call formula % combine(operation, right)

  end function joined

  !=====================================================================!
  ! The derivative of an expression along a coordinate.
  !=====================================================================!

  impure function derivative(whole, coordinate) result(formula)

    type(expression), intent(in) :: whole
    character(len=*), intent(in) :: coordinate
    type(expression)             :: formula

    formula = whole
    call formula % differentiate(coordinate)

  end function derivative

  !=====================================================================!
  ! Minimizes from the numbers given: the terms are the objective of a
  ! Lagrangian that has no law besides.
  !=====================================================================!

  impure subroutine minimize(lagrangian, numbers)

    type(lagrangian_assembly)  , intent(in)    :: lagrangian
    real(dp)                   , intent(inout) :: numbers(:)
    type(continuous_manifold)  , target        :: box
    type(continuous_lagrangian)                :: problem
    type(continuous_field)                     :: solution

    box % assembly = lagrangian
    box % basis    = polynomial(0.0_dp, 1.0_dp, 1, 1, 0)
    solution % manifold => box
    solution % assembly = lagrangian
    solution % numbers  = numbers
    solution % block    = spread(STATES, 1, size(lagrangian % unknown))
    problem % manifold => box
    allocate(problem % objective, source = solution)
    allocate(continuous_residual :: problem % constraints)
    allocate(problem % constraints % laws(0))

    call problem % minimize(solution)

    numbers = solution % numbers

  end subroutine minimize

  !=====================================================================!
  ! Decay. With free, the design s is found by the least square of u and
  ! exp(-2 t); otherwise s is fixed by a law, whose multiplier is kappa.
  !=====================================================================!

  impure subroutine decay(degree, num_cells, start, free, objective, kappa)

    integer                  , intent(in)  :: degree, num_cells
    real(dp)                 , intent(in)  :: start
    logical                  , intent(in)  :: free
    real(dp)                 , intent(out) :: objective, kappa
    type(lagrangian_assembly)              :: lagrangian, integral
    type(expression)                       :: state, design, misfit, target
    real(dp)                 , allocatable :: numbers(:)
    integer                                :: range(2)

    call lagrangian % add_coordinate('t', 0.0_dp, 1.0_dp, num_cells)
    call lagrangian % add_unknown('u(t)', [degree], [0])
    call lagrangian % add_unknown('lambda(t)', [degree - 1], [-1])
    call lagrangian % add_unknown('nu()', [0], [-1])
    call lagrangian % add_unknown('s()', [0], [-1])

    if (.not. free) call lagrangian % add_unknown('kappa()', [0], [-1])

    lagrangian % num_points = degree + 1
    state                   = unknown_field('u(t)')
    design                  = unknown_field('s()')
    misfit                  = state

    exponential_target: if (free) then

       target = joined(number(-2.0_dp), PRODUCT, coordinate_field('t'))
       call target % transform(EXPONENTIAL)
       misfit = joined(state, SUM, joined(number(-1.0_dp), PRODUCT, target))

    end if exponential_target

    call misfit % raise(2.0_dp)
    integral = lagrangian
    call lagrangian % add_term(misfit)
    call integral % add_term(misfit)
    call lagrangian % add_term(joined(unknown_field('lambda(t)'), PRODUCT, joined(derivative(state, 't'), SUM, joined(design, PRODUCT, state))))
    call lagrangian % add_term(joined(unknown_field('nu()'), PRODUCT, joined(state, SUM, number(-1.0_dp))), ['t'], [0.0_dp])

    if (.not. free) call lagrangian % add_term(joined(unknown_field('kappa()'), PRODUCT, joined(design, SUM, number(-2.0_dp))), ['t'], [0.0_dp])

    allocate(numbers(lagrangian % num_numbers), source = 0.0_dp)
    range                      = lagrangian % numbers('u(t)')
    numbers(range(1):range(2)) = 1.0_dp
    range                      = lagrangian % numbers('s()')
    numbers(range(1))          = start
    call minimize(lagrangian, numbers)
    call integral % evaluate(numbers, objective)

    if (.not. free) range = lagrangian % numbers('kappa()')

    kappa = numbers(range(1))

  end subroutine decay

  !=====================================================================!
  ! The oscillator of Van der Pol, u' = v and v' = mu (1 - u ** 2) v -
  ! u, with mu fixed by a law, whose multiplier is kappa.
  !=====================================================================!

  impure subroutine oscillator(degree, num_cells, mu, objective, kappa)

    integer                  , intent(in)  :: degree, num_cells
    real(dp)                 , intent(in)  :: mu
    real(dp)                 , intent(out) :: objective, kappa
    type(lagrangian_assembly)              :: lagrangian, integral
    type(expression)                       :: state, velocity, damping, square, force, law
    real(dp)                 , allocatable :: numbers(:)
    integer                                :: range(2)

    call lagrangian % add_coordinate('t', 0.0_dp, 4.0_dp, num_cells)
    call lagrangian % add_unknown('u(t)', [degree], [0])
    call lagrangian % add_unknown('v(t)', [degree], [0])
    call lagrangian % add_unknown('a(t)', [degree - 1], [-1])
    call lagrangian % add_unknown('b(t)', [degree - 1], [-1])
    call lagrangian % add_unknown('c()', [0], [-1])
    call lagrangian % add_unknown('d()', [0], [-1])
    call lagrangian % add_unknown('mu()', [0], [-1])
    call lagrangian % add_unknown('kappa()', [0], [-1])

    lagrangian % num_points = degree + 2
    state                   = unknown_field('u(t)')
    velocity                = unknown_field('v(t)')
    damping                 = unknown_field('mu()')
    square                  = state
    call square % raise(2.0_dp)
    integral = lagrangian
    call lagrangian % add_term(square)
    call integral % add_term(square)

    law = joined(derivative(state, 't'), SUM, joined(number(-1.0_dp), PRODUCT, velocity))
    call lagrangian % add_term(joined(unknown_field('a(t)'), PRODUCT, law))
    force = joined(joined(square, SUM, number(-1.0_dp)), PRODUCT, joined(damping, PRODUCT, velocity))
    law   = joined(joined(derivative(velocity, 't'), SUM, force), SUM, state)
    call lagrangian % add_term(joined(unknown_field('b(t)'), PRODUCT, law))
    call lagrangian % add_term(joined(unknown_field('c()'), PRODUCT, joined(state, SUM, number(-2.0_dp))), ['t'], [0.0_dp])
    call lagrangian % add_term(joined(unknown_field('d()'), PRODUCT, velocity), ['t'], [0.0_dp])
    call lagrangian % add_term(joined(unknown_field('kappa()'), PRODUCT, joined(damping, SUM, number(-mu))), ['t'], [0.0_dp])

    allocate(numbers(lagrangian % num_numbers), source = 0.0_dp)
    range                      = lagrangian % numbers('u(t)')
    numbers(range(1):range(2)) = 2.0_dp
    range                      = lagrangian % numbers('mu()')
    numbers(range(1))          = mu
    call minimize(lagrangian, numbers)
    call integral % evaluate(numbers, objective)
    range = lagrangian % numbers('kappa()')
    kappa = numbers(range(1))

  end subroutine oscillator

  !=====================================================================!
  ! A membrane on the unit square, fixed at x = 0, whose exact height is
  ! sin(pi x / 2) cos(pi y).
  !=====================================================================!

  impure subroutine membrane(degree, num_cells, error)

    integer                  , intent(in)  :: degree, num_cells
    real(dp)                 , intent(out) :: error
    type(lagrangian_assembly)              :: lagrangian
    type(expression)                       :: height, slope_x, slope_y, wave_x, wave_y, load
    real(dp)                 , allocatable :: numbers(:), node(:)
    integer                                :: range(2), line, width

    call lagrangian % add_coordinate('x', 0.0_dp, 1.0_dp, num_cells)
    call lagrangian % add_coordinate('y', 0.0_dp, 1.0_dp, num_cells)
    call lagrangian % add_unknown('u(x,y)', [degree, degree], [0, 0])
    call lagrangian % add_unknown('nu(y)', [degree, degree], [0, 0])

    lagrangian % num_points = degree + 3
    height                  = unknown_field('u(x,y)')
    slope_x                 = derivative(height, 'x')
    slope_y                 = derivative(height, 'y')
    call slope_x % raise(2.0_dp)
    call slope_y % raise(2.0_dp)
    wave_x = joined(coordinate_field('x'), PRODUCT, number(pi / 2))
    wave_y = joined(coordinate_field('y'), PRODUCT, number(pi))
    call wave_x % transform(SINE)
    call wave_y % transform(COSINE)
    load = joined(number(-1.25_dp * pi ** 2), PRODUCT, joined(wave_x, PRODUCT, wave_y))
    call lagrangian % add_term(joined(joined(number(0.5_dp), PRODUCT, joined(slope_x, SUM, slope_y)), SUM, joined(load, PRODUCT, height)))
    call lagrangian % add_term(joined(unknown_field('nu(y)'), PRODUCT, height), ['x'], [0.0_dp])

    allocate(numbers(lagrangian % num_numbers), source = 0.0_dp)
    call minimize(lagrangian, numbers)
    node  = lagrangian % unknown(1) % basis(1) % nodes()
    width = size(node)
    range = lagrangian % numbers('u(x,y)')
    error = 0.0_dp

    lines: do line = 1, width

       associate (values => numbers(range(1) + (line - 1) * width:range(1) + line * width - 1))
         error = max(error, maxval(abs(values - sin(pi * node / 2) * cos(pi * node(line)))))
       end associate

    end do lines

  end subroutine membrane

end program test_lagrangian
