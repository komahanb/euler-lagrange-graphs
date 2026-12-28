program test_lagrangian
  use iso_fortran_env, only : dp => real64
  use operation_expression
  use operation_lagrangian_assembly, only : lagrangian_assembly
  use operation_newton, only : newton
  use operation_polynomial, only : polynomial
  implicit none
  real(dp), parameter :: pi = acos(-1.0_dp)
  integer :: degree, k
  real(dp) :: J(3), kappa(3), exact, slope, a, b, c, e(3), s
  exact = (1 - exp(-4.0_dp)) / 4
  slope = exp(-4.0_dp) / 2 - (1 - exp(-4.0_dp)) / 8
  print '(a)', ' decay: J = int u**2, u'' + s u = 0, u(0) = 1, s = 2; errors of J and of dJ/ds'
  do degree = 1, 3
     do k = 1, 3
        call decay(degree, 2**(k + 1), 2.0_dp, .false., J(k), kappa(k))
     end do
     print '(a,i2,3es10.2,a,f5.2,a,3es10.2,a,f5.2)', '  degree', degree, abs(J - exact), ' order', &
          & log(abs(J(2) - exact) / abs(J(3) - exact)) / log(2.0_dp), '  |', abs(-kappa - slope), ' order', &
          & log(abs(-kappa(2) - slope) / abs(-kappa(3) - slope)) / log(2.0_dp)
  end do
  call decay(3, 16, 1.0_dp, .true., a, s)
  print '(a,es10.2)', ' design found from s = 1, error', abs(s - 2)
  call oscillator(3, 40, 1.0_dp, a, c)
  call oscillator(3, 40, 1.0_dp + 1e-4_dp, a, s)
  call oscillator(3, 40, 1.0_dp - 1e-4_dp, b, s)
  print '(a,2f16.10,es10.2)', ' Van der Pol dJ/dmu, multiplier and difference', -c, (a - b) / 2e-4_dp, abs(c + (a - b) / 2e-4_dp)
  print '(a)', ' membrane on a square, errors at the nodes'
  do degree = 1, 4
     do k = 1, 3
        call membrane(degree, 2**(k), e(k))
     end do
     print '(a,i2,3es10.2,a,f5.2)', '  degree', degree, e, ' order', log(e(2) / e(3)) / log(2.0_dp)
  end do
contains
  type(expression) function unknown_named(name) result(f)
    character(len=*), intent(in) :: name
    call f % append_leaf(UNKNOWN, name)
  end function
  type(expression) function number(value) result(f)
    real(dp), intent(in) :: value
    call f % append_number(value)
  end function
  type(expression) function both(a, operation, b) result(f)
    type(expression), intent(in) :: a, b
    integer, intent(in) :: operation
    f = a
    call f % combine(operation, b)
  end function
  type(expression) function slope_of(a, x) result(f)
    type(expression), intent(in) :: a
    character(len=*), intent(in) :: x
    f = a
    call f % differentiate(x)
  end function
  subroutine report(solver)
    type(newton), intent(in) :: solver
    if (.not. solver % converged) print '(a,i4,2es10.2)', ' NOT CONVERGED', solver % num_steps, solver % stationarity, solver % rounding
  end subroutine
  subroutine decay(degree, cells, start, free, J, kappa)
    integer, intent(in) :: degree, cells
    real(dp), intent(in) :: start
    logical, intent(in) :: free
    real(dp), intent(out) :: J, kappa
    type(lagrangian_assembly) :: L, objective
    type(expression) :: u, s, f, target, t
    type(newton) :: solver
    real(dp), allocatable :: z(:)
    integer :: n(2)
    call L % add_coordinate('t', 0.0_dp, 1.0_dp, cells)
    call L % add_unknown('u(t)', degree, .true.)
    call L % add_unknown('lambda(t)', degree - 1, .false.)
    call L % add_unknown('nu()', 0, .false.)
    call L % add_unknown('s()', 0, .false.)
    if (.not. free) call L % add_unknown('kappa()', 0, .false.)
    L % num_points = degree + 1
    u = unknown_named('u(t)'); s = unknown_named('s()')
    f = u
    if (free) then
       call t % append_leaf(COORDINATE, 't')
       target = both(number(-2.0_dp), PRODUCT, t)
       call target % transform(EXPONENTIAL)
       f = both(u, SUM, both(number(-1.0_dp), PRODUCT, target))
    end if
    call f % raise(2.0_dp)
    objective = L
    call L % add_term(f)
    call objective % add_term(f)
    call L % add_term(both(unknown_named('lambda(t)'), PRODUCT, both(slope_of(u, 't'), SUM, both(s, PRODUCT, u))))
    call L % add_term(both(unknown_named('nu()'), PRODUCT, both(u, SUM, number(-1.0_dp))), ['t'], [0.0_dp])
    if (.not. free) call L % add_term(both(unknown_named('kappa()'), PRODUCT, both(s, SUM, number(-2.0_dp))), ['t'], [0.0_dp])
    allocate(z(L % num_numbers), source = 0.0_dp)
    n = L % numbers('u(t)'); z(n(1):n(2)) = 1.0_dp
    n = L % numbers('s()'); z(n(1)) = start
    call solver % minimize(L, z)
    call report(solver)
    call objective % evaluate(z, J)
    if (.not. free) n = L % numbers('kappa()')
    kappa = z(n(1))
  end subroutine
  subroutine oscillator(degree, cells, mu, J, kappa)
    integer, intent(in) :: degree, cells
    real(dp), intent(in) :: mu
    real(dp), intent(out) :: J, kappa
    type(lagrangian_assembly) :: L, objective
    type(expression) :: u, v, m, f
    type(newton) :: solver
    real(dp), allocatable :: z(:)
    integer :: n(2)
    call L % add_coordinate('t', 0.0_dp, 4.0_dp, cells)
    call L % add_unknown('u(t)', degree, .true.)
    call L % add_unknown('v(t)', degree, .true.)
    call L % add_unknown('a(t)', degree - 1, .false.)
    call L % add_unknown('b(t)', degree - 1, .false.)
    call L % add_unknown('c()', 0, .false.)
    call L % add_unknown('d()', 0, .false.)
    call L % add_unknown('mu()', 0, .false.)
    call L % add_unknown('kappa()', 0, .false.)
    L % num_points = degree + 2
    u = unknown_named('u(t)'); v = unknown_named('v(t)'); m = unknown_named('mu()')
    f = u
    call f % raise(2.0_dp)
    objective = L
    call L % add_term(f); call objective % add_term(f)
    call L % add_term(both(unknown_named('a(t)'), PRODUCT, both(slope_of(u, 't'), SUM, both(number(-1.0_dp), PRODUCT, v))))
    ! v' - mu (1 - u**2) v + u
    f = both(both(f, SUM, number(-1.0_dp)), PRODUCT, both(m, PRODUCT, v))
    f = both(both(slope_of(v, 't'), SUM, f), SUM, u)
    call L % add_term(both(unknown_named('b(t)'), PRODUCT, f))
    call L % add_term(both(unknown_named('c()'), PRODUCT, both(u, SUM, number(-2.0_dp))), ['t'], [0.0_dp])
    call L % add_term(both(unknown_named('d()'), PRODUCT, v), ['t'], [0.0_dp])
    call L % add_term(both(unknown_named('kappa()'), PRODUCT, both(m, SUM, number(-mu))), ['t'], [0.0_dp])
    allocate(z(L % num_numbers), source = 0.0_dp)
    n = L % numbers('u(t)'); z(n(1):n(2)) = 2.0_dp
    n = L % numbers('mu()'); z(n(1)) = mu
    call solver % minimize(L, z)
    call report(solver)
    call objective % evaluate(z, J)
    n = L % numbers('kappa()'); kappa = z(n(1))
  end subroutine
  subroutine membrane(degree, cells, error)
    integer, intent(in) :: degree, cells
    real(dp), intent(out) :: error
    type(lagrangian_assembly) :: L
    type(expression) :: u, x, y, f, ux, uy
    type(newton) :: solver
    real(dp), allocatable :: z(:), node(:)
    integer :: n(2), i, m
    call L % add_coordinate('x', 0.0_dp, 1.0_dp, cells)
    call L % add_coordinate('y', 0.0_dp, 1.0_dp, cells)
    call L % add_unknown('u(x,y)', degree, .true.)
    call L % add_unknown('nu(y)', degree, .true.)
    L % num_points = degree + 3
    u = unknown_named('u(x,y)')
    ux = slope_of(u, 'x'); call ux % raise(2.0_dp)
    uy = slope_of(u, 'y'); call uy % raise(2.0_dp)
    call x % append_leaf(COORDINATE, 'x'); call y % append_leaf(COORDINATE, 'y')
    x = both(x, PRODUCT, number(pi / 2)); call x % transform(SINE)
    y = both(y, PRODUCT, number(pi)); call y % transform(COSINE)
    f = both(number(-1.25_dp * pi**2), PRODUCT, both(x, PRODUCT, y))
    call L % add_term(both(both(number(0.5_dp), PRODUCT, both(ux, SUM, uy)), SUM, both(f, PRODUCT, u)))
    call L % add_term(both(unknown_named('nu(y)'), PRODUCT, u), ['x'], [0.0_dp])
    allocate(z(L % num_numbers), source = 0.0_dp)
    call solver % minimize(L, z)
    call report(solver)
    node = L % unknown(1) % basis(1) % nodes(); m = size(node)
    n = L % numbers('u(x,y)')
    error = 0
    do i = 1, m
       error = max(error, maxval(abs(z(n(1) + (i - 1) * m:n(1) + i * m - 1) - sin(pi * node / 2) * cos(pi * node(i)))))
    end do
  end subroutine
end program test_lagrangian
