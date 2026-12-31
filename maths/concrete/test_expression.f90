!=====================================================================!
! Tests of the expression: its gradient and its hessian against
! differences, after two derivatives along coordinates; its functions;
! its partials of the fifth and the sixth order; and its names.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_expression

  use iso_fortran_env     , only : dp => real64
  use operation_field     , only : PRODUCT, SUM, QUOTIENT, SINE, ROOT, EXPONENTIAL, GREATER, HEAVISIDE, NORMALIZED_COSH
  use operation_expression, only : expression, FIELD, COORDINATE

  implicit none

  type(expression)              :: state, width, place, formula
  real(dp)        , allocatable :: points(:,:), gradient(:,:), hessian(:,:,:), upper(:,:), lower(:,:)
  real(dp)                      :: value(2), above(2), below(2), step, error(3)
  integer         , allocatable :: variables(:)
  integer                       :: item, side

  ! (sin(u w) + sqrt(u) / w) exp(-x), along x and then t
  call state % append_leaf(FIELD, 'u(t,x)')
  call width % append_leaf(FIELD, 'w(t)')
  call place % append_leaf(COORDINATE, 'x')
  formula = state
  call formula % combine(PRODUCT, width)
  call formula % transform(SINE)
  call state % transform(ROOT)
  call state % combine(QUOTIENT, width)
  call formula % combine(SUM, state)
  call width % append_number(-1.0_dp)
  call place % combine(PRODUCT, width)
  call place % transform(EXPONENTIAL)
  call formula % combine(PRODUCT, place)
  call formula % differentiate('x')
  call formula % differentiate('t')

  variables = formula % variables()
  allocate(points(2, size(variables)), gradient(2, size(variables)), upper(2, size(variables)), lower(2, size(variables)))
  allocate(hessian(2, size(variables), size(variables)))
  call random_number(points)
  points = points + 0.5_dp
  call formula % evaluate(points, value, gradient, hessian)

  step = 1.0e-5_dp
  error = 0.0_dp

  ! In the fields; the place is given
  differences: do item = 1, size(variables)

     if (formula % node(1, variables(item)) == COORDINATE) cycle differences

     points(:, item) = points(:, item) + step
     call formula % evaluate(points, above, upper)
     points(:, item) = points(:, item) - 2 * step
     call formula % evaluate(points, below, lower)
     points(:, item) = points(:, item) + step
     error(1)        = max(error(1), maxval(abs((above - below) / (2 * step) - gradient(:, item))))
     error(2)        = max(error(2), maxval(abs((upper - lower) / (2 * step) - hessian(:, :, item))))
     error(3)        = max(error(3), maxval(abs(hessian(:, :, item) - hessian(:, item, :))))

  end do differences

  print '(a, i0, a, i0)', ' nodes ', formula % num_nodes, ', variables ', size(variables)
  print '(a, 3es10.2)'  , ' gradient, hessian, symmetry: ', error

  if (error(1) > 1.0e-7_dp .or. error(2) > 1.0e-7_dp .or. error(3) > 1.0e-12_dp) error stop ' FAIL : the expression'

  print '(a)', ' PASS : the derivatives of an expression'

  ! Each function f(x ** 2 / 2), its slope along x against a difference,
  ! and the slope of that; the greater is that of x ** 2 / 2 and 3/10
  error = 0.0_dp

  functions: do item = SINE, NORMALIZED_COSH

     formula = expression()
     call formula % append_leaf(COORDINATE, 'x')
     call formula % raise(2.0_dp)
     state = expression()
     call state % append_number(0.5_dp)
     call formula % combine(PRODUCT, state)
     width = expression()
     call width % append_number(0.3_dp)

     tested_function: if (item == HEAVISIDE) then
        call formula % combine(GREATER, width)
     else
        call formula % transform(item)
     end if tested_function

     state = formula
     call state % differentiate('x')
     width = state
     call width % differentiate('x')

     places: do side = 1, 2

        call formula % evaluate(reshape([0.6_dp, 0.9_dp] + step, [2, 1]), above)
        call formula % evaluate(reshape([0.6_dp, 0.9_dp] - step, [2, 1]), below)
        call state % evaluate(reshape([0.6_dp, 0.9_dp], [2, 1]), value)
        error(side) = max(error(side), maxval(abs((above - below) / (2 * step) - value)))
        formula = state
        state   = width

     end do places
  end do functions

  print '(a, 2es10.2)', ' each function, its slope and the slope of that: ', error(:2)

  if (any(error(:2) > 1.0e-8_dp)) error stop ' FAIL : a function of an expression'

  ! The normalized cosine where its quotient cancels, and a step
  formula = expression()
  call formula % append_leaf(COORDINATE, 'x')
  state = formula
  call formula % transform(NORMALIZED_COSH)
  call state % transform(HEAVISIDE)
  call formula % evaluate(reshape([0.0_dp, 30.0_dp], [2, 1]), value)
  call state % evaluate(reshape([0.0_dp, 30.0_dp], [2, 1]), above)

  if (abs(value(1) - 1) > 1.0e-15_dp .or. abs(value(2) * 450 / (cosh(30.0_dp) - 1) - 1) > 1.0e-14_dp .or. any(above /= [0, 1])) &
       & error stop ' FAIL : the normalized hyperbolic cosine, or the step'

  ! The power 0 of a coordinate is 1 also at 0, and its slope is 0
  formula = expression()
  call formula % append_leaf(COORDINATE, 'x')
  state = formula
  call formula % raise(0.0_dp)
  call formula % combine(SUM, state)
  state = formula
  call state % differentiate('x')
  call formula % evaluate(reshape([0.0_dp, 2.0_dp], [2, 1]), value)
  call state % evaluate(reshape([(0.0_dp, item = 1, 2 * size(state % variables()))], [2, size(state % variables())]), above)

  if (any(value /= [1, 3]) .or. any(above /= 1)) error stop ' FAIL : the power 0 of an expression'

  print '(a)', ' PASS : the functions of an expression'

  ! (s u) ** 4 + exp(s u): three partials in the state u and two in the
  ! design s, and a sixth in u by the gradient of the fifth
  state = expression()
  width = expression()
  call state % append_leaf(FIELD, 'u(t)')
  call width % append_leaf(FIELD, 's()')
  formula = state
  call formula % combine(PRODUCT, width)
  place = formula
  call place % transform(EXPONENTIAL)
  call formula % raise(4.0_dp)
  call formula % combine(SUM, place)
  variables = formula % variables()

  partials: do item = 1, 5
     call formula % differentiate(variable = variables(merge(1, 2, item <= 3)))
  end do partials

  deallocate(points, gradient)
  allocate(gradient(2, 2))
  points = reshape([0.7_dp, 0.4_dp, 1.3_dp, 0.9_dp], [2, 2])
  call formula % evaluate(points, value, gradient)

  associate (u => points(:, 1), design => points(:, 2))
    error(1) = maxval(abs(value - 288 * u * design ** 2 - exp(u * design) * (design ** 3 * u ** 2 + 6 * design ** 2 * u + 6 * design)))
    error(2) = maxval(abs(gradient(:, 1) - 288 * design ** 2 - exp(u * design) * (design ** 4 * u ** 2 + 8 * design ** 3 * u + 12 * design ** 2)))
  end associate

  print '(a, 2es10.2)', ' the fifth and the sixth partial in state and design: ', error(:2)

  if (any(error(:2) > 1.0e-11_dp)) error stop ' FAIL : a higher partial of an expression'

  print '(a)', ' PASS : the higher partials of an expression'

  ! Two fields whose names differ after 32 letters stay two
  state = expression()
  width = expression()
  call state % append_leaf(FIELD, 'virtual_deflection_of_the_airfoil(azimuth,place)')
  call width % append_leaf(FIELD, 'virtual_deflection_of_the_airfoil(azimuth,level)')
  formula = state
  call formula % combine(PRODUCT, width)

  if (size(formula % variables()) /= 2) error stop ' FAIL : the long names of an expression'

  print '(a)', ' PASS : the long names of an expression'

end program test_expression
