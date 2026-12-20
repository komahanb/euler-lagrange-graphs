!=====================================================================!
! The continuous minimize and its discrete mirror, against a closed form
! and against one another, each statement through the library alone:
!
!      call L   % minimize(field, on=omega_h)     the functions of time
!      call L_h % minimize(solution, from=start)  the values at instants
!
! 1. A problem with a closed form,
!
!      minimize    J = int_0^T [(q - g)^2 + (beta / T) d^2] / 2 dt
!      subject to  q_t + a q = d,   q(0) = q0,
!
!      q(t) = c + (q0 - c) exp(-a t),   c = d / a,
!
!    d and the multiplier of the initial condition in closed form.
! 2. Van der Pol with its parameter free, on polynomials of degree p:
!    the design, the steps of Newton's method, and the Krylov steps of
!    each on 4 p, 8 p and 16 p steps between instants of Chebyshev and
!    Lobatto, preconditioned by the backward difference.
! 3. The ladder: the degree raised until the stationarity is below each
!    estimate.
! 4. The discrete mirror: the design by each family against the
!    continuous one, and its order.
!
! The numbers to reproduce are those recorded when the contract was
! first stated, in contract/test_basis_output.txt and
! contract/test_ratio_clustered_output.txt.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program continuous_minimize

  use util_precision        , only : dp
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, restriction, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_functional  , only : functional_sum
  use operation_pairing     , only : stated_pairs, inner_product
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             operator(+), operator(*), restriction, prolongation
  use operation_family      , only : dirk, bdf, adams, chain, START_BY_DIRK
  use operation_newton      , only : newton, no_elimination, linear_elimination, nonlinear_elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer
  use operation_basis       , only : polynomial_basis, basis_stationarity
  use operation_ladder      , only : ladder, rung, chebyshev_lobatto

  implicit none

  real(dp), parameter :: design_found = 1.48375238552171_dp
  integer :: failures = 0

  call closed_form()
  call van_der_pol()
  if (failures > 0) then
     print '(i0, a)', failures, ' checks failed'
     error stop 1
  end if
  print '(a)', 'every check passes'

contains

  subroutine checked(satisfied, what)
    logical         , intent(in) :: satisfied
    character(len=*), intent(in) :: what
    if (satisfied) then
       print '(2a)', ' PASS : ', what
    else
       print '(2a)', ' FAIL : ', what
       failures = failures + 1
    end if
  end subroutine checked

  subroutine closed_form()

    real(dp), parameter :: a = 1.5_dp, g = 2.0_dp, q0 = 1.0_dp, beta = 0.1_dp, T_end = 2.0_dp
    type(continuous_manifold)   :: omega
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: t, d, q, J, lambda, lambda_0, found, part
    type(continuous_residual)   :: r, r_0
    type(continuous_lagrangian) :: L
    real(dp) :: P, E, c, amplitude, exact, multiplier, error, x
    integer  :: k, n

    P     = T_end - (1.0_dp - exp(-a * T_end)) / a
    E     = (1.0_dp - exp(-a * T_end))**2
    exact = (g * P / a - q0 * E / (2.0_dp * a**2)) / (beta + P / a**2 - E / (2.0_dp * a**3))
    c     = exact / a
    amplitude  = q0 - c
    multiplier = -(c - g) * (1.0_dp - exp(-a * T_end)) / a &
         &       - amplitude * (1.0_dp - exp(-2.0_dp * a * T_end)) / (2.0_dp * a)

    omega    = continuous_manifold(time=interval(0.0_dp, T_end), design=parameter('d', 1.0_dp))
    t        = omega % coordinate('t')
    d        = omega % coordinate('d')
    q        = omega % unknown('q', [t, d])
    r        = continuous_residual(omega, [q % derivative([t]) + a * q - d])
    r_0      = continuous_residual(omega % boundary(t, 0.0_dp), [q - q0])
    J        = integral(((q - g)**2 + (beta / T_end) * d**2) / 2.0_dp, over=omega % time())
    lambda   = r % multiplier('lambda', [t, d])
    lambda_0 = r_0 % multiplier('lambda_0', [d])
    L        = J + lambda * r + lambda_0 * r_0

    print '(a)', '1. the closed form'
    print '(a)', '    instants  degree or more   |d - exact|   |q - exact|  |lambda_0 - exact|  stationarity      estimate'
    do n = 20, 160, 140
       omega_h = omega % discretize(time=points(n + 1), design=expansion(order=1), &
            &                       scheme=chain(of=bdf(2), start=START_BY_DIRK))
       call L % minimize(found, on=omega_h)
       part  = found % fields(['q'])
       error = 0.0_dp
       do k = 0, 100
          x     = T_end * real(k, dp) / 100.0_dp
          error = max(error, abs(part % value([x]) - (c + amplitude * exp(-a * x))))
       end do
       part = found % fields(['d'])
       x    = abs(part % value() - exact)
       part = found % fields(['lambda_0'])
       print '(i12, 16x, 5es14.2)', n + 1, x, error, abs(part % value() - multiplier), found % outcome % stationarity, &
            &                        found % outcome % estimate
       call checked(found % outcome % converged, 'the continuous minimize converged')
       call checked(x < abs(found % outcome % estimate) .and. error < 10.0_dp * abs(found % outcome % estimate), &
            &       'the design and the state are nearer the closed form than the estimate of the discrete image')
    end do

  end subroutine closed_form

  subroutine van_der_pol()

    type(continuous_manifold)   :: omega
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: t, nu, u, J, squared, lambda_omega, lambda_ic, found
    type(continuous_residual)   :: r_omega, r_ic
    type(continuous_lagrangian) :: L
    type(discrete_lagrangian)   :: L_h
    type(discrete_field)        :: solution, start, J_h, squared_h
    type(basis_stationarity)    :: G
    type(ladder)                :: climb
    type(polynomial_basis)      :: test
    type(chain)                 :: scheme
    type(discrete_minimizer)    :: by
    character(len=24), parameter :: named(6) = [character(len=24) :: 'bdf(1)', 'bdf(2)', 'bdf(3)', 'adams(2)', &
         &                                       'dirk(2)', 'dirk(2), bdf(2), adams(2)']
    integer , parameter   :: degree(7) = [8, 12, 16, 20, 24, 32, 40], ratio(3) = [4, 8, 16]
    ! the design recorded on each degree
    real(dp), parameter   :: recorded(5) = [1.48375440859542_dp, 1.48375238578424_dp, 1.48375238552204_dp, &
         &                                  1.48375238552171_dp, 1.48375238552171_dp]
    ! at 400 steps the design of each chain as the library gave it
    ! before the one minimize, and the order of each. The error of
    ! bdf(3) changes sign over these steps, so its order is not read.
    real(dp), parameter   :: before(6) = [1.48706451715959_dp, 1.48379988164118_dp, 1.48375244333099_dp, &
         &                                1.48377114558261_dp, 1.48375707944997_dp, 1.48377140550117_dp]
    integer , parameter   :: order(6) = [1, 2, 0, 2, 2, 2]
    real(dp), allocatable :: z(:)
    real(dp) :: error, previous, observed, estimate
    integer  :: k, i, p, n, steps(3), outer(3)
    logical  :: converged

    omega        = continuous_manifold(time=interval(0.0_dp, 2.0_dp), design=parameter('nu', 1.0_dp))
    t            = omega % coordinate('t')
    nu           = omega % coordinate('nu')
    u            = omega % unknown('u', [t, nu])
    r_omega      = continuous_residual(omega, [u % derivative([t, t]) - nu*(1.0_dp - u*u)*u % derivative([t]) + u])
    r_ic         = continuous_residual(omega % boundary(t, 0.0_dp), [u - 2.0_dp, u % derivative([t]) - 0.0_dp])
    J            = integral((u*u + u % derivative([t])**2)/2.0_dp, over=omega % time())
    lambda_omega = r_omega % multiplier('lambda_omega', [t, nu])
    lambda_ic    = r_ic % multiplier('lambda_ic', [nu])
    L            = J + lambda_omega*r_omega + lambda_ic*r_ic

    print '(a)', '2. Van der Pol on polynomials of degree p; Krylov steps at 4 p, 8 p and 16 p'
    print '(a)', '     p  Newton                    nu  variation of L   4 p   8 p  16 p  unknowns'
    test % degree = 50
    climb % scheme = chain(of=bdf(1), start=START_BY_DIRK)
    do k = 1, size(degree)
       p     = degree(k)
       steps = 0
       outer = 0
       do i = 1, size(ratio)
          if (p * ratio(i) > 400) cycle
          G = basis_stationarity(stated_pairs(L % pair), polynomial_basis(degree=p), L % objective)
          if (allocated(z)) deallocate(z)
          allocate(z(G % num_unknowns()), source=0.0_dp)
          z(1)       = 1.0_dp
          z(2)       = -1.0_dp
          z(size(z)) = 1.0_dp
          climb % continuous = G
          call climb % solved(rung(G % basis, chebyshev_lobatto(0.0_dp, 2.0_dp, ratio(i) * p + 1)), z, converged)
          if (.not. converged) failures = failures + 1
          steps(i) = climb % krylov_steps
          outer(i) = climb % newton_steps
       end do
       print '(i6, i8, f22.14, es16.2, 3i6, i10)', p, maxval(outer), z(size(z)), G % variation(z, test), steps, size(z)
       if (k <= size(recorded)) call checked(abs(z(size(z)) - recorded(k)) < 1.0e-12_dp, 'the design recorded at this degree')
       call checked(maxval(outer) <= 6, 'at most the six steps of Newton''s method recorded')
       call checked(steps(2) <= 20 .and. steps(3) <= 15, 'the Krylov steps flat in p at 8 p and 16 p')
    end do

    print '(a)', '3. the degree raised until the stationarity is below the estimate'
    print '(a)', '    estimate  degree  instants  Newton  Krylov                    nu  stationarity'
    climb % on = chebyshev_lobatto(0.0_dp, 2.0_dp, 3)
    do k = 1, 3
       estimate = 10.0_dp**(-3 * k)
       climb % continuous = basis_stationarity(stated_pairs(L % pair), polynomial_basis(degree=6), L % objective)
       deallocate(z)
       allocate(z(climb % continuous % num_unknowns()), source=0.0_dp)
       z(1)       = 1.0_dp
       z(2)       = -1.0_dp
       z(size(z)) = 1.0_dp
       call climb % minimize(z, estimate, converged)
       print '(es12.1, i8, i10, 2i8, f22.14, es14.2)', estimate, climb % continuous % basis % count() - 1, &
            & climb % instants, climb % newton_steps, climb % krylov_steps, z(size(z)), climb % stationarity
       call checked(converged .and. climb % stationarity <= estimate, 'the ladder ended below the estimate')
       call checked(abs(z(size(z)) - design_found) < estimate, 'the design is within the estimate')
    end do

    print '(a)', '4. the discrete mirror'
    print '(a)', '   scheme                      steps                    nu     |nu - nu*|    order'
    do k = 1, size(named)
       previous = 0.0_dp
       n        = 50
       do while (n <= 400)
          select case (k)
          case (1); scheme = chain(of=bdf(1), start=START_BY_DIRK)
          case (2); scheme = chain(of=bdf(2), start=START_BY_DIRK)
          case (3); scheme = chain(of=bdf(3), start=START_BY_DIRK)
          case (4); scheme = chain(of=adams(2), start=START_BY_DIRK)
          case (5); scheme = chain(of=dirk(2), start=START_BY_DIRK)
          case (6); scheme = chain([dirk(2), bdf(2), adams(2)], from=[1, 3, 8])
          end select
          omega_h = omega % discretize(time=points(n + 1), design=expansion(order=1), scheme=scheme)
          start   = restriction(continuous_field(omega, [2.0_dp]), onto=omega_h)
          L_h     = restriction(L, onto=omega_h)
          call L_h % minimize(solution, from=start)
          call checked(solution % outcome % converged, 'the discrete minimize converged')
          if (n == 400 .and. k == 6) then
             ! the inner product of a field with itself, and the integral
             ! of its square
             squared   = inner_product(u, u, omega % time())
             squared_h = squared % at(solution)
             squared   = integral(u*u, over=omega % time())
             J_h       = squared % at(solution)
             call checked(abs(squared_h % value(1, 1) - J_h % value(1, 1)) == 0.0_dp, &
                  &       'the inner product of u with u is the integral of its square')
             found = prolongation(solution % fields(['u']), onto=omega)
             J_h   = solution % fields(['u'])
             call checked(abs(found % value([2.0_dp]) - J_h % value(n + 1, 1)) < 1.0e-4_dp, &
                  &       'the prolongation of u meets u at the last instant')
          end if
          start    = solution % fields(['nu'])
          error    = abs(start % value(1, 1) - design_found)
          observed = 0.0_dp
          if (previous > 0.0_dp) observed = log(previous / error) / log(2.0_dp)
          print '(3x, a24, i9, f22.14, es15.2, f9.2)', named(k), n, start % value(1, 1), error, observed
          previous = error
          n        = 2 * n
       end do
       call checked(abs(start % value(1, 1) - before(k)) < 1.0e-12_dp, 'the design found before the one minimize')
       if (order(k) > 0) call checked(abs(observed - real(order(k), dp)) < 0.3_dp, 'the order of the family')
    end do

    print '(a)', '5. the stages of dirk(2) retained, eliminated and projected, by the internal minimizer'
    omega_h = omega % discretize(time=points(51), design=expansion(order=1), scheme=chain(of=dirk(2), start=START_BY_DIRK))
    start   = restriction(continuous_field(omega, [2.0_dp]), onto=omega_h)
    L_h     = restriction(L, onto=omega_h)
    do k = 1, 3
       select case (k)
       case (1); by = discrete_minimizer(L_h, newton(dense_direct(), tolerance=1.0e-13_dp, eliminating=no_elimination()))
       case (2); by = discrete_minimizer(L_h, newton(dense_direct(), tolerance=1.0e-13_dp, eliminating=linear_elimination()))
       case (3); by = discrete_minimizer(L_h, newton(dense_direct(), tolerance=1.0e-13_dp, &
            &                                       eliminating=nonlinear_elimination()))
       end select
       call by % minimize(L_h, solution, from=start)
       J_h = solution % fields(['nu'])
       if (k == 1) previous = J_h % value(1, 1)
       print '(i6, f22.14)', k, J_h % value(1, 1)
       call checked(abs(J_h % value(1, 1) - previous) < 1.0e-10_dp, 'one design however the stages are solved')
    end do

  end subroutine van_der_pol

end program continuous_minimize
