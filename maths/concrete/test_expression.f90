!=====================================================================!
! Tests of the expression: its gradient and its hessian against
! differences, after two derivatives along coordinates.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_expression

  use iso_fortran_env     , only : dp => real64
  use operation_expression, only : expression, UNKNOWN, COORDINATE, PRODUCT, SUM, QUOTIENT, SINE, ROOT, EXPONENTIAL

  implicit none

  type(expression)              :: state, width, place, formula
  real(dp)        , allocatable :: points(:,:), gradient(:,:), hessian(:,:,:), upper(:,:), lower(:,:)
  real(dp)                      :: value(2), above(2), below(2), step, error(3)
  integer         , allocatable :: variables(:)
  integer                       :: item

  ! (sin(u w) + sqrt(u) / w) exp(-x), along x and then t
  call state % append_leaf(UNKNOWN, 'u(t,x)')
  call width % append_leaf(UNKNOWN, 'w(t)')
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

  each: do item = 1, size(variables)

     points(:, item) = points(:, item) + step
     call formula % evaluate(points, above, upper)
     points(:, item) = points(:, item) - 2 * step
     call formula % evaluate(points, below, lower)
     points(:, item) = points(:, item) + step
     error(1)        = max(error(1), maxval(abs((above - below) / (2 * step) - gradient(:, item))))
     error(2)        = max(error(2), maxval(abs((upper - lower) / (2 * step) - hessian(:, :, item))))
     error(3)        = max(error(3), maxval(abs(hessian(:, :, item) - hessian(:, item, :))))

  end do each

  print '(a, i0, a, i0)', ' nodes ', formula % num_nodes, ', variables ', size(variables)
  print '(a, 3es10.2)'  , ' gradient, hessian, symmetry: ', error

  if (error(1) > 1.0e-7_dp .or. error(2) > 1.0e-7_dp .or. error(3) > 1.0e-12_dp) error stop ' FAIL : the expression'

  print '(a)', ' PASS : the derivatives of an expression'

end program test_expression
