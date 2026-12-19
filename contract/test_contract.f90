!=====================================================================!
! The test of the contract on a problem with a closed form,
!
!      minimize    J = 1/2 int_0^T (q - g)^2 dt + beta/2 d^2
!      subject to  q_t + a q = d,   q(0) = q0,
!
!      L = int_0^T [1/2 (q - g)^2 + lambda (q_t + a q - d)] dt
!          + psi0 (q(0) - q0) + beta/2 d^2,
!
! stated as an assembly of two parts (the objective; the laws) on
! their own numbering of the fields. The continuous Lagrangian's
! minimize returns continuous fields on the manifold, compared field
! against field with the analytic fields; the discrete Lagrangian's
! minimize, first-order backward scheme, its rates explicit and
! substituted, returns discrete fields on the points, compared with
! the exact solution of the discrete laws and with the analytic
! fields as the points are refined.
!
!      q(t)      = c + A exp(-a t),  c = d/a,  A = q0 - c
!      lambda(t) = -(c - g)(1 - exp(-a(T - t)))/a
!                  - A (exp(-a t) - exp(a t - 2 a T))/(2 a)
!      d         from beta d = int lambda dt,   psi0 = lambda(0)
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
program test_contract

  use iso_fortran_env     , only : int64
  use lagrangian_contract
  use sketch_continuous   , only : closed_form_lagrangian, closed_form_fields, closed_form_minimizer
  use sketch_discrete     , only : scheme_lagrangian, vector_fields, block_minimizer
  use operation_expression, only : expression, unknown, design, constant, component, &
       &                           operator(+), operator(-), operator(*), operator(**)
  use operation_manifold  , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field     , only : continuous_field, discrete_field, exp, &
       &                           operator(+), operator(-), operator(*)

  implicit none

  real(dp), parameter :: a = 1.5_dp, g = 2.0_dp, q0 = 1.0_dp, beta = 0.1_dp, T_end = 2.0_dp
  type(closed_form_lagrangian)  :: L, objective, laws, direct
  type(closed_form_minimizer)   :: by_fields
  type(block_minimizer)        :: by_vectors
  class(lagrangian_fields), allocatable :: start, solution
  class(discrete_lagrangian), allocatable :: L_h
  type(continuous_field) :: t, q_exact, lambda_exact, q_c, lambda_c
  type(discrete_manifold) :: fine
  type(discrete_field)   :: dq, dl
  real(dp) :: d_exact, psi0_exact, d_c, psi0_c, previous(3), now(3), reference(3)
  integer  :: i, n, grouping, iq, il, ip, id, u
  integer, parameter :: sizes(5) = [20, 40, 80, 160, 320]
  character(len=11) :: label(2) = ['explicit   ', 'substituted']

  ! the parts, each on its own numbering of the fields
  call statement_of_objective(objective)
  call statement_of_laws(laws)
  L % manifold = continuous_manifold(time=interval(0.0_dp, T_end))
  L % t0 = 0.0_dp
  L % t1 = T_end
  call L % assemble(objective)
  call L % assemble(laws)
  iq = find(L, 'q')
  il = find(L, 'lambda')
  ip = find(L, 'psi0')
  id = find(L, 'd')

  print '(a)', 'The contract on a problem with a closed form'
  print '(a)', ''
  print '(a)', 'Assembly: objective + laws, unknowns by name'
  do u = 1, size(L % declared)
     print '(a, a8, a, i0, a, i0, a, i0, a, i0)', '   ', L % declared(u) % name, '  block ', L % declared(u) % block, &
          & '  field ', L % declared(u) % field, '  rate ', L % declared(u) % rate, '  support ', L % declared(u) % support
  end do

  ! the analytic fields on the manifold
  call analytic(d_exact, psi0_exact)
  print '(a, 2es24.16)', '   analytic d, psi0 ', d_exact, psi0_exact
  t = L % manifold % coordinate('t')
  q_exact      = q_on(t, d_exact)
  lambda_exact = lambda_on(t, d_exact)
  fine = L % manifold % discretize(time=points(2001))

  ! the continuous Lagrangian: minimize returns continuous fields
  start = L % zero_fields()
  call L % minimize(start, solution, by=by_fields)
  select type (solution)
  type is (closed_form_fields)
     q_c      = solution % field(iq, L % manifold)
     lambda_c = solution % field(il, L % manifold)
     d_c      = solution % s(id)
     psi0_c   = solution % s(ip)
  end select
  dq = difference(q_c, q_exact, fine)
  dl = difference(lambda_c, lambda_exact, fine)
  print '(a)', ''
  print '(a)', 'Continuous Lagrangian, minimize in function space (fields against the analytic fields)'
  print '(a, *(es10.2))', '   stationarity norm by iteration ', by_fields % history
  print '(a, es24.16, a, es9.2)', '   d     ', d_c, '   error ', abs(d_c - d_exact)
  print '(a, es24.16, a, es9.2)', '   psi0  ', psi0_c, '   error ', abs(psi0_c - psi0_exact)
  print '(a, es9.2)', '   max |q - q exact|           ', maxval(abs(dq % value))
  print '(a, es9.2)', '   max |lambda - lambda exact| ', maxval(abs(dl % value))

  ! the same problem stated directly, not assembled
  call statement_direct(direct)
  start = direct % zero_fields()
  call direct % minimize(start, solution, by=by_fields)
  select type (solution)
  type is (closed_form_fields)
     print '(a, es9.2)', '   assembled against stated directly, |d - d| ', abs(solution % s(find(direct, 'd')) - d_c)
  end select

  ! the discrete Lagrangian: minimize returns discrete fields
  by_vectors % memory = memory_available()
  by_vectors % solve  = SOLVE_DIRECT
  do grouping = RATES_EXPLICIT, RATES_SUBSTITUTED
     print '(a)', ''
     print '(a, a)', 'Discrete Lagrangian, first-order backward scheme, rates ', trim(label(grouping))
     print '(a)', '       n  unknowns  |against exact discrete|   |q - q(t)|  order  |lambda - lambda(t)|  order' // &
          & '  |d - d exact|  order'
     do i = 1, size(sizes)
        n = sizes(i)
        L_h = L % discretize(n + 1, grouping, [1.0_dp, -1.0_dp])
        start = L_h % zero_fields()
        call L_h % minimize(start, solution, by=by_vectors)
        select type (L_h)
        type is (scheme_lagrangian)
        select type (solution)
        type is (vector_fields)
           reference = exact_discrete_gap(L_h, solution)
           dq = f_minus_d(L_h % field(solution, iq), q_exact % discretize(L_h % points))
           dl = f_minus_d(L_h % field(solution, il), lambda_exact % discretize(L_h % points))
           now = [maxval(abs(dq % value)), maxval(abs(dl % value(2:, 1))), &
                & abs(solution % x(L_h % entry(id, 0)) - d_exact)]
           if (i == 1) previous = now
           print '(i8, i10, es14.2, 3(es16.2, f7.2))', n, count(L_h % active), maxval(reference), &
                & now(1), log(previous(1) / now(1)) / log(2.0_dp), now(2), log(previous(2) / now(2)) / log(2.0_dp), &
                & now(3), log(previous(3) / now(3)) / log(2.0_dp)
           previous = now
           if (i == size(sizes)) call forms_printed(by_vectors % form)
        end select
        end select
     end do
  end do

contains

  integer function find(L, name) result(u)
    class(lagrangian), intent(in) :: L
    character(len=*) , intent(in) :: name
    do u = 1, size(L % declared)
       if (L % declared(u) % name == name) return
    end do
    error stop 'test_contract: no unknown of that name'
  end function find

  subroutine statement_of_objective(P)
    type(closed_form_lagrangian), intent(inout) :: P
    type(expression) :: q, d
    integer :: u
    q = unknown(1)
    d = design(1)
    u = P % declare('q', BLOCK_STATES, 1)
    u = P % declare('d', BLOCK_DESIGN, 1)
    call P % add(constant(0.5_dp) * (q - constant(g))**2, OVER_MANIFOLD)
    call P % add(constant(0.5_dp * beta) * d**2, ONCE)
  end subroutine statement_of_objective

  ! the laws, the multiplier numbered first and the state second
  subroutine statement_of_laws(P)
    type(closed_form_lagrangian), intent(inout) :: P
    type(expression) :: lambda, q, psi0, d
    integer :: u
    lambda = unknown(1)
    q      = unknown(2)
    psi0   = unknown(3)
    d      = design(1)
    u = P % declare('lambda', BLOCK_MULTIPLIERS, 1)
    u = P % declare('q', BLOCK_STATES, 2)
    u = P % declare('q_t', BLOCK_STATES, 2, rate=1)
    u = P % declare('psi0', BLOCK_MULTIPLIERS, 3, support=ONCE)
    u = P % declare('d', BLOCK_DESIGN, 1)
    call P % add(lambda * (component(q, 1) + constant(a) * q - d), OVER_MANIFOLD)
    call P % add(psi0 * (q - constant(q0)), AT_START)
  end subroutine statement_of_laws

  subroutine statement_direct(P)
    type(closed_form_lagrangian), intent(inout) :: P
    type(expression) :: q, lambda, psi0, d
    integer :: u
    P % manifold = continuous_manifold(time=interval(0.0_dp, T_end))
    P % t0 = 0.0_dp
    P % t1 = T_end
    q = unknown(1)
    lambda = unknown(2)
    psi0 = unknown(3)
    d = design(1)
    u = P % declare('q', BLOCK_STATES, 1)
    u = P % declare('q_t', BLOCK_STATES, 1, rate=1)
    u = P % declare('lambda', BLOCK_MULTIPLIERS, 2)
    u = P % declare('psi0', BLOCK_MULTIPLIERS, 3, support=ONCE)
    u = P % declare('d', BLOCK_DESIGN, 1)
    call P % add(constant(0.5_dp) * (q - constant(g))**2 + lambda * (component(q, 1) + constant(a) * q - d), &
         & OVER_MANIFOLD)
    call P % add(psi0 * (q - constant(q0)), AT_START)
    call P % add(constant(0.5_dp * beta) * d**2, ONCE)
  end subroutine statement_direct

  ! the analytic design and multiplier of the initial data
  subroutine analytic(d, psi0)
    real(dp), intent(out) :: d, psi0
    real(dp) :: P, E2, lhs, rhs, c, amp
    P   = T_end - (1.0_dp - exp(-a * T_end)) / a
    E2  = (1.0_dp - exp(-a * T_end))**2
    lhs = beta + P / a**2 - E2 / (2.0_dp * a**3)
    rhs = g * P / a - q0 * E2 / (2.0_dp * a**2)
    d   = rhs / lhs
    c   = d / a
    amp   = q0 - c
    psi0 = -(c - g) * (1.0_dp - exp(-a * T_end)) / a - amp * (1.0_dp - exp(-2.0_dp * a * T_end)) / (2.0_dp * a)
  end subroutine analytic

  function q_on(t, d) result(f)
    type(continuous_field), intent(in) :: t
    real(dp)              , intent(in) :: d
    type(continuous_field)             :: f
    f = d / a + (q0 - d / a) * exp((-a) * t)
  end function q_on

  function lambda_on(t, d) result(f)
    type(continuous_field), intent(in) :: t
    real(dp)              , intent(in) :: d
    type(continuous_field)             :: f
    real(dp) :: c, amp
    c = d / a
    amp = q0 - c
    f = -(c - g) / a + ((c - g) / a * exp(-a * T_end) + amp / (2.0_dp * a) * exp(-2.0_dp * a * T_end)) * exp(a * t)
    f = f + (-amp / (2.0_dp * a)) * exp((-a) * t)
  end function lambda_on

  function f_minus_d(x, y) result(z)
    type(discrete_field), intent(in) :: x, y
    type(discrete_field)             :: z
    z = x - y
  end function f_minus_d

  ! the difference of two continuous fields, sampled on the points
  function difference(x, y, on) result(z)
    type(continuous_field) , intent(in) :: x, y
    type(discrete_manifold), intent(in) :: on
    type(discrete_field)                :: z
    type(continuous_field) :: w
    w = x - y
    z = w % discretize(on)
  end function difference

  ! The gap to the exact solution of the discrete laws, by their own
  ! recurrences, independent of the contract: q, lambda (k >= 1), d
  function exact_discrete_gap(L_h, z) result(gap)
    type(scheme_lagrangian), intent(in) :: L_h
    type(vector_fields)    , intent(in) :: z
    real(dp) :: gap(3)
    real(dp), allocatable :: q(:,:), lam(:,:)
    real(dp) :: h, f(0:1), d
    integer  :: n, k, s
    n = L_h % n - 1
    h = L_h % h
    allocate(q(0:n, 0:1), lam(1:n + 1, 0:1))
    do s = 0, 1
       q(0, s) = q0
       do k = 1, n
          q(k, s) = (q(k - 1, s) + h * s) / (1.0_dp + a * h)
       end do
       lam(n + 1, s) = 0.0_dp
       do k = n, 1, -1
          lam(k, s) = (lam(k + 1, s) - h * (q(k, s) - g)) / (1.0_dp + a * h)
       end do
       f(s) = beta * s - h * sum(lam(1:n, s))
    end do
    d = -f(0) / (f(1) - f(0))
    gap(1) = maxval(abs(z % x(L_h % entry(iq, 0:n)) - (q(:, 0) + d * (q(:, 1) - q(:, 0)))))
    gap(2) = maxval(abs(z % x(L_h % entry(il, 1:n)) - (lam(1:n, 0) + d * (lam(1:n, 1) - lam(1:n, 0)))))
    gap(3) = abs(z % x(L_h % entry(id, 0)) - d)
  end function exact_discrete_gap

  subroutine forms_printed(form)
    type(block_form), intent(in) :: form(3,3)
    character(len=11), parameter :: name(0:3) = ['zero       ', 'dense      ', 'sparse     ', 'matrix-free']
    character(len=11), parameter :: block(3) = ['multipliers', 'states     ', 'design     ']
    integer :: r, c
    print '(a)', '   forms of the nine blocks at the finest points (rows: multipliers, states, design)'
    do r = 1, 3
       print '(a, a11, 3(a, a11, a, i0, a))', '     ', block(r), ('  ', name(form(r, c) % form), '(', &
            & form(r, c) % nonzeros, ')', c = 1, 3)
    end do
  end subroutine forms_printed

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

end program test_contract
