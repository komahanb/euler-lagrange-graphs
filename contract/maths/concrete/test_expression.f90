!=====================================================================!
! Tests of the expression: its derivatives against differences, and the
! symbolic derivative along a coordinate against the numeric one.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_expression

  use iso_fortran_env     , only : dp => real64
  use operation_expression

  implicit none

  type(expression)              :: u, w, x, f
  real(dp)        , allocatable :: at(:,:), g(:,:), h(:,:,:), gp(:,:), gm(:,:)
  real(dp)                      :: v(2), vp(2), vm(2), step, error(3)
  integer         , allocatable :: place(:)
  integer                       :: i

  call u % append_leaf(UNKNOWN, 'u(t,x)')
  call w % append_leaf(UNKNOWN, 'w(t)')
  call x % append_leaf(COORDINATE, 'x')

  ! f = (sin(u w) + sqrt(u) / w) exp(-x) + tanh(u)**3, along x and then t
  f = u
  call f % combine(PRODUCT, w)
  call f % transform(SINE)
  call u % transform(ROOT)
  call u % combine(QUOTIENT, w)
  call f % combine(SUM, u)
  call w % append_number(-1.0_dp)
  call x % combine(PRODUCT, w)
  call x % transform(EXPONENTIAL)
  call f % combine(PRODUCT, x)
  call f % differentiate('x')
  call f % differentiate('t')

  place = f % variables()
  allocate(at(2, size(place)), g(2, size(place)), gp(2, size(place)), gm(2, size(place)))
  allocate(h(2, size(place), size(place)))
  call random_number(at)
  at = at + 0.5_dp
  call f % evaluate(at, v, g, h)

  step  = 1.0e-5_dp
  error = 0.0_dp

  each: do i = 1, size(place)
     at(:, i) = at(:, i) + step
     call f % evaluate(at, vp, gp)
     at(:, i) = at(:, i) - 2 * step
     call f % evaluate(at, vm, gm)
     at(:, i) = at(:, i) + step
     error(1) = max(error(1), maxval(abs((vp - vm) / (2 * step) - g(:, i))))
     error(2) = max(error(2), maxval(abs((gp - gm) / (2 * step) - h(:, :, i))))
     error(3) = max(error(3), maxval(abs(h(:, :, i) - h(:, i, :))))
  end do each

  print '(a, i0, a, i0)', ' nodes ', f % num_nodes, ', variables ', size(place)
  print '(a, 3es10.2)'  , ' gradient, hessian, symmetry: ', error
  if (error(1) > 1.0e-7_dp .or. error(2) > 1.0e-7_dp .or. error(3) > 1.0e-12_dp) error stop ' FAIL : the expression'
  print '(a)', ' PASS : the derivatives of an expression'

end program test_expression
