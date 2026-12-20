!=====================================================================!
! The two siblings on the Van der Pol design problem of
! physics/van_der_pol/van_der_pol.f90, problem (d):
!
!      L = int_0^2 [(u^2 + u_t^2)/2 + lambda (u_tt - nu (1 - u^2) u_t + u)] dt
!          + psi_a (u(0) - 2) + psi_b u_t(0),
!
! the design nu free, so that the stationarity in nu chooses it.
!
!   1  The continuous minimize: Newton steps in function space on
!      interpolants of degree m, each a linear equation with varying
!      coefficients; nu and J as m grows, against the limit of the
!      designs that the repository records for its second-order chain
!      (1.49416034, ..., 1.48378214 at 21, ..., 321 instants).
!   2  The discrete minimize, first-order backward scheme with every
!      rate an unknown of its own scheme law, started from the
!      continuous fields sampled on the points: the iterations of
!      GMRES with no preconditioner, the frozen system of the first
!      step, and the leading part handed down; the errors against the
!      continuous fields; the scheme multipliers against the
!      continuous momenta.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
program test_van_der_pol

  use iso_fortran_env     , only : int64
  use lagrangian_contract
  use operation_family    , only : bdf, adams
  use sketch_spectral     , only : spectral_lagrangian, spectral_fields, spectral_minimizer
  use sketch_discrete     , only : scheme_lagrangian, vector_fields, block_minimizer
  use operation_expression, only : expression, unknown, design, constant, component, &
       &                           operator(+), operator(-), operator(*), operator(**)
  use operation_manifold  , only : continuous_manifold, interval
  use operation_field     , only : continuous_field, discrete_field, operator(-)

  implicit none

  real(dp), parameter :: T_end = 2.0_dp, u_0 = 2.0_dp, nu_0 = 1.0_dp
  integer , parameter :: degrees(4) = [16, 24, 32, 48], sizes(4) = [50, 100, 200, 400]
  real(dp), parameter :: recorded(5) = [1.49416034_dp, 1.48607390_dp, 1.48427214_dp, 1.48387450_dp, 1.48378214_dp]

  type(spectral_lagrangian) :: L
  type(spectral_minimizer)  :: by_fields
  type(block_minimizer)     :: by_vectors
  class(lagrangian_fields)  , allocatable :: start, solution, reference
  class(discrete_lagrangian), allocatable :: L_h
  real(dp) :: nu_m(size(degrees)), nu_ref, nu_limit, err(4), previous(4), J_ref
  integer  :: i, n, choice, iu, il, inu, iut, iutt
  integer  :: counts(3), steps(3)
  character(len=8) :: shown(3)
  type(discrete_field) :: du, dl
  real(dp) :: nu_rk
  type(continuous_field) :: cu, cl

  by_vectors % memory = memory_available()
  call statement(L)
  iu   = find('u')
  iut  = find('u_t')
  iutt = find('u_tt')
  il   = find('lambda')
  inu  = find('nu')

  print '(a)', 'Van der Pol, problem (d): the design nu chosen by the stationarity'
  print '(a)', ''
  print '(a)', '1  Continuous minimize: Newton steps in function space'
  print '(a)', '   degree  Newton steps  final stationarity          nu                    J'
  by_fields % iterations = 40
  by_fields % tolerance  = 1.0e-11_dp
  do i = 1, size(degrees)
     call L % prepared(degrees(i))
     start = initial(L)
     call L % minimize(start, solution, by=by_fields)
     select type (solution)
     type is (spectral_fields)
        nu_m(i) = solution % s(inu)
        print '(i9, i14, es20.2, f22.14, f20.14)', degrees(i), size(by_fields % history) - 1, &
             & by_fields % history(size(by_fields % history)), nu_m(i), L % value(solution) - lagrangian_laws(solution)
     end select
     if (i == size(degrees)) call move_alloc(solution, reference)
     deallocate(L % t, L % D, L % w)
     if (i < size(degrees)) then
        continue
     end if
  end do
  call L % prepared(degrees(size(degrees)))
  nu_ref = nu_m(size(nu_m))
  nu_limit = recorded(5) + (recorded(5) - recorded(4)) / 3.0_dp
  print '(a, es9.2)', '   |nu(m = 32) - nu(m = 48)|                               ', abs(nu_m(3) - nu_m(4))
  print '(a, f16.12, a, es9.2)', '   independent: RK4 at 40000 steps, dJ/dnu = 0 by secant ', rk_design(), &
       & '   difference ', abs(rk_design() - nu_ref)
  print '(a, f16.12, a, es9.2)', '   the repository''s second-order chain, extrapolated     ', nu_limit, &
       & '   difference ', abs(nu_limit - nu_ref)

  print '(a)', ''
  print '(a)', '2  Discrete minimize, rates explicit, started from the continuous fields sampled on the points'
  print '(a)', '   GMRES iterations per Newton step (largest; ''>'' did not reach 1e-10 in 1200), Newton steps'
  print '(a)', '       n  unknowns      none    frozen   leading    steps   |nu_h - nu|  order  |u_h - u|  order' // &
       & '  |lambda_h - lambda|  order  |phi - pi_2|  |psi - pi_1|'
  do i = 1, size(sizes)
     n = sizes(i)
     L_h = L % discretize(n + 1, RATES_EXPLICIT, bdf(1))
     select type (L_h)
     type is (scheme_lagrangian)
     select type (reference)
     type is (spectral_fields)
        do choice = PRECONDITION_NONE, PRECONDITION_LEADING
           by_vectors % solve = SOLVE_ITERATIVE
           by_vectors % preconditioner = choice
           start = L % sampled_on(reference, L_h)
           call L_h % minimize(start, solution, by=by_vectors)
           counts(choice + 1) = maxval(abs(by_vectors % inner))
           steps(choice + 1)  = size(by_vectors % inner)
           write(shown(choice + 1), '(i8)') counts(choice + 1)
           if (any(by_vectors % inner < 0)) shown(choice + 1)(1:1) = '>'
        end do
        select type (solution)
        type is (vector_fields)
           cu = L % field(reference, iu)
           cl = L % field(reference, il)
           du = L_h % field(solution, iu) - cu % discretize(L_h % points)
           dl = L_h % field(solution, il) - cl % discretize(L_h % points)
           err(1) = abs(solution % x(L_h % entry(inu, 0)) - nu_ref)
           err(2) = maxval(abs(du % value))
           err(3) = maxval(abs(dl % value(2:, 1)))
           if (i == 1) previous = err
           print '(i8, i10, 3a10, i9, es14.2, f7.2, es11.2, f7.2, es21.2, f7.2, 2es14.2)', n, count(L_h % active), &
                & shown, steps(3), err(1), log(previous(1) / err(1)) / log(2.0_dp), err(2), &
                & log(previous(2) / err(2)) / log(2.0_dp), err(3), log(previous(3) / err(3)) / log(2.0_dp), &
                & momentum_gap(L_h, solution, iutt), momentum_gap(L_h, solution, iut)
           previous = err
        end select
     end select
     end select
  end do

contains

  ! The design by an independent route: J(nu) by RK4 on the state
  ! equation alone, dJ/dnu by central differences, its zero by secant
  real(dp) function rk_design() result(b)
    real(dp) :: a, fa, fb, c
    integer  :: i
    a = 1.47_dp
    b = 1.50_dp
    fa = slope(a)
    fb = slope(b)
    do i = 1, 40
       c = b - fb * (b - a) / (fb - fa)
       a = b
       fa = fb
       b = c
       fb = slope(b)
       if (abs(b - a) < 1.0e-12_dp) exit
    end do
  end function rk_design

  real(dp) function slope(nu)
    real(dp), intent(in) :: nu
    slope = (energy(nu + 1.0e-5_dp) - energy(nu - 1.0e-5_dp)) / 2.0e-5_dp
  end function slope

  real(dp) function energy(nu)
    real(dp), intent(in) :: nu
    integer , parameter  :: steps = 40000
    real(dp) :: y(3), k1(3), k2(3), k3(3), k4(3), h
    integer  :: k
    h = T_end / steps
    nu_rk = nu
    y = [u_0, 0.0_dp, 0.0_dp]
    do k = 1, steps
       k1 = rate(y)
       k2 = rate(y + h / 2 * k1)
       k3 = rate(y + h / 2 * k2)
       k4 = rate(y + h * k3)
       y  = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    end do
    energy = y(3)
  end function energy

  function rate(y) result(r)
    real(dp), intent(in) :: y(3)
    real(dp) :: r(3)
    r = [y(2), nu_rk * (1.0_dp - y(1)**2) * y(2) - y(1), (y(1)**2 + y(2)**2) / 2]
  end function rate

  integer function find(name) result(u)
    character(len=*), intent(in) :: name
    do u = 1, size(L % declared)
       if (L % declared(u) % name == name) return
    end do
    error stop 'test_van_der_pol: no unknown of that name'
  end function find

  subroutine statement(P)
    type(spectral_lagrangian), intent(inout) :: P
    type(expression) :: u, lambda, psi_a, psi_b, nu
    integer :: k
    P % manifold = continuous_manifold(time=interval(0.0_dp, T_end))
    P % t0 = 0.0_dp
    P % t1 = T_end
    u      = unknown(1)
    lambda = unknown(2)
    psi_a  = unknown(3)
    psi_b  = unknown(4)
    nu     = design(1)
    k = P % declare('u', BLOCK_STATES, 1)
    k = P % declare('u_t', BLOCK_STATES, 1, rate=1)
    k = P % declare('u_tt', BLOCK_STATES, 1, rate=2)
    k = P % declare('lambda', BLOCK_MULTIPLIERS, 2)
    k = P % declare('psi_a', BLOCK_MULTIPLIERS, 3, support=ONCE)
    k = P % declare('psi_b', BLOCK_MULTIPLIERS, 4, support=ONCE)
    k = P % declare('nu', BLOCK_DESIGN, 1)
    call P % add(constant(0.5_dp) * (u**2 + component(u, 1)**2) &
         & + lambda * (component(u, 2) - nu * (constant(1.0_dp) - u**2) * component(u, 1) + u), OVER_MANIFOLD)
    call P % add(psi_a * (u - constant(u_0)) + psi_b * component(u, 1), AT_START)
  end subroutine statement

  ! the start of the continuous minimize: u = 2 cos t, nu = nu_0
  function initial(P) result(z)
    type(spectral_lagrangian), intent(in) :: P
    class(lagrangian_fields), allocatable :: z
    type(spectral_fields) :: f
    f = spectral_fields(spread(spread(0.0_dp, 1, P % m + 1), 2, size(P % declared)), &
         & spread(0.0_dp, 1, size(P % declared)))
    f % v(:, iu) = u_0 * cos(P % t)
    f % s(inu) = nu_0
    allocate(z, source=f)
  end function initial

  ! the terms that vanish at a stationary point: the laws paired with
  ! their multipliers, so that L minus them is J
  real(dp) function lagrangian_laws(z)
    type(spectral_fields), intent(in) :: z
    type(spectral_fields) :: zero_multipliers
    zero_multipliers = z
    zero_multipliers % v(:, il) = 0.0_dp
    zero_multipliers % s(find('psi_a')) = 0.0_dp
    zero_multipliers % s(find('psi_b')) = 0.0_dp
    lagrangian_laws = L % value(z) - L % value(zero_multipliers)
  end function lagrangian_laws

  ! the largest gap between the multipliers of the scheme law of rate u
  ! and the continuous momentum at the points
  real(dp) function momentum_gap(L_h, z, u)
    type(scheme_lagrangian), intent(in) :: L_h
    type(vector_fields)    , intent(in) :: z
    integer                , intent(in) :: u
    real(dp), allocatable :: pi_r(:)
    type(scheme_lagrangian) :: copy
    integer :: k
    select type (reference)
    type is (spectral_fields)
       pi_r = L % momentum(reference, u)
       momentum_gap = 0.0_dp
       do k = 1, L_h % n - 1
          momentum_gap = max(momentum_gap, abs(z % x(L_h % scheme(u, k)) - at_points(pi_r, L_h % t(k))))
       end do
    end select
  end function momentum_gap

  ! the interpolant through values at the continuous points, at t
  real(dp) function at_points(values, t)
    real(dp), intent(in) :: values(0:), t
    type(spectral_fields) :: f
    select type (reference)
    type is (spectral_fields)
       f = reference
       f % v(:, il) = values
       at_points = L % at(f, il, t)
    end select
  end function at_points

  integer(int64) function memory_available()
    character(len=128) :: line
    integer :: unit, ios
    integer(int64) :: kb
    memory_available = huge(1_int64) / 32
    open(newunit=unit, file='/proc/meminfo', status='old', action='read', iostat=ios)
    if (ios /= 0) return
    do
       read(unit, '(a)', iostat=ios) line
       if (ios /= 0) exit
       if (index(line, 'MemAvailable:') == 1) then
          read(line(14:), *) kb
          memory_available = 1024_int64 * kb
          exit
       end if
    end do
    close(unit)
  end function memory_available

end program test_van_der_pol
