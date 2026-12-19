!=====================================================================!
! The two siblings in one solve, checked against the theory of each
! space on the template problem,
!
!      L = int_0^T [1/2 (q - g)^2 + lambda (q_t + a q + b q^3 - d)] dt
!          + psi0 (q(0) - q0) + beta/2 d^2.
!
! The continuous Lagrangian hands down, through discretize, the
! leading part of each block, read from its expressions; the discrete
! minimizer preconditions GMRES with that part, discretized as the
! block is. The handoffs are checked against the analytic fields
! (function space) and the exact discrete solution (vector space):
!
!   1  the leading part handed down, by name;
!   2  the continuous fields sampled on the points as the start of the
!      discrete minimize: the discrete stationarity there is the
!      truncation error of the scheme, of order one in the norm of the
!      rows (set by the rows at the ends and of the design, whose sums
!      are first-order quadratures), and the minimize from there gives
!      the exact discrete solution;
!   3  the multipliers: psi_k = lambda_k and psi0_h = lambda_1 exactly
!      (vector space), lambda_k -> lambda(t_k) at order one (function
!      space);
!   4  the pattern from the expressions contains every nonzero of the
!      discrete second partials;
!   5  the spectrum of P^(-1) K, P the leading part: within a bound
!      that does not grow as the points are refined;
!   6  the iterations of GMRES on the linear template, a stiff one and
!      a nonlinear one, as the points are refined: no preconditioner,
!      the frozen system of the first step, the leading part.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
program test_preconditioning

  use iso_fortran_env     , only : int64
  use lagrangian_contract
  use sketch_continuous   , only : closed_form_lagrangian, closed_form_fields, closed_form_minimizer, exponential_sum
  use sketch_discrete     , only : scheme_lagrangian, vector_fields, block_minimizer
  use operation_expression, only : expression, unknown, design, constant, component, &
       &                           operator(+), operator(-), operator(*), operator(**)
  use operation_manifold  , only : continuous_manifold, interval

  implicit none

  real(dp), parameter :: g = 2.0_dp, q0 = 1.0_dp, beta = 0.1_dp, T_end = 2.0_dp
  integer , parameter :: sizes(5) = [50, 100, 200, 400, 800]
  character(len=11), parameter :: block_name(3) = ['multipliers', 'states     ', 'design     ']
  character(len=8) , parameter :: measure_name(4) = ['interior', 'start   ', 'end     ', 'once    ']

  type(closed_form_lagrangian) :: L
  type(closed_form_minimizer)  :: by_fields
  type(block_minimizer)        :: by_vectors
  class(lagrangian_fields)  , allocatable :: start, continuous, solution, from_zero, again
  class(discrete_lagrangian), allocatable :: L_h
  type(exponential_sum) :: f
  real(dp), allocatable :: K_full(:,:), P_lead(:,:)
  real(dp) :: lambda_0, now(2), previous(2), spread_now(2)
  integer  :: i, n, m, u, v, k, iq, iqt, il, ip, id, variant, choice, steps
  integer  :: counts(3, size(sizes)), newton(3, size(sizes))
  character(len=40) :: variant_name(3) = ['linear     a = 1.5                   ', &
       &                                  'stiff      a = 100                   ', &
       &                                  'nonlinear  a = 1.5, b = 2 (q^3 term) ']
  real(dp) :: a_of(3) = [1.5_dp, 100.0_dp, 1.5_dp], b_of(3) = [0.0_dp, 0.0_dp, 2.0_dp]

  by_vectors % memory = memory_available()

  ! the linear template and its continuous solution
  call statement(L, 1.5_dp, 0.0_dp)
  iq  = find(L, 'q')
  iqt = find(L, 'q_t')
  il  = find(L, 'lambda')
  ip  = find(L, 'psi0')
  id  = find(L, 'd')
  start = L % zero_fields()
  call L % minimize(start, continuous, by=by_fields)

  print '(a)', 'The two siblings in one solve'
  print '(a)', ''
  print '(a)', '1  The leading part handed down by the continuous Lagrangian'
  do m = 1, size(L % term)
     do u = 1, size(L % declared)
        do v = 1, size(L % declared)
           if (u > v .and. L % declared(u) % block == L % declared(v) % block) cycle
           if (L % leading(m, u, v)) print '(4a, a8, a, a8, 3a)', '   ', measure_name(L % term(m) % measured), &
                & '  ', '(', L % declared(u) % name, ', ', L % declared(v) % name, ')  block (', &
                & trim(block_name(L % declared(u) % block)) // ', ' // trim(block_name(L % declared(v) % block)), ')'
        end do
     end do
  end do

  print '(a)', ''
  print '(a)', '2-4  Handoffs against the theory of each space (rates substituted for 2; explicit for 3)'
  print '(a)', '       n  |stationarity at sampled|  order  |from sampled - from zero|  |psi - lambda|  ' // &
       & '|psi0_h - lambda_1|  |lambda_k - lambda(t_k)|  order  nonzeros outside pattern'
  by_vectors % solve = SOLVE_DIRECT
  do i = 1, size(sizes)
     n = sizes(i)
     ! 2: the continuous fields as the start of the discrete minimize
     L_h = L % discretize(n + 1, RATES_SUBSTITUTED, [1.0_dp, -1.0_dp])
     select type (L_h)
     type is (scheme_lagrangian)
     select type (continuous)
     type is (closed_form_fields)
        start = sampled(L_h, continuous)
        now(1) = stationarity_norm(L_h, start)
        call L_h % minimize(start, solution, by=by_vectors)
        from_zero = L_h % zero_fields()
        call L_h % minimize(from_zero, again, by=by_vectors)
        select type (solution)
        type is (vector_fields)
        select type (from_zero => again)
        type is (vector_fields)
           spread_now(1) = maxval(abs(pack(solution % x - from_zero % x, L_h % active)))
        end select
        end select
     end select
     end select
     ! 3: the multipliers, rates explicit
     L_h = L % discretize(n + 1, RATES_EXPLICIT, [1.0_dp, -1.0_dp])
     from_zero = L_h % zero_fields()
     call L_h % minimize(from_zero, solution, by=by_vectors)
     select type (L_h)
     type is (scheme_lagrangian)
     select type (solution)
     type is (vector_fields)
     select type (continuous)
     type is (closed_form_fields)
        spread_now(2) = 0.0_dp
        now(2) = 0.0_dp
        do k = 1, n
           spread_now(2) = max(spread_now(2), abs(solution % x(L_h % scheme(iqt, k)) - solution % x(L_h % entry(il, k))))
           now(2) = max(now(2), abs(solution % x(L_h % entry(il, k)) - continuous % f(il) % at(L_h % t(k))))
        end do
        lambda_0 = abs(solution % x(L_h % entry(ip, 0)) - solution % x(L_h % entry(il, 1)))
        if (i == 1) previous = now
        print '(i8, es26.2, f7.2, es27.2, es16.2, es20.2, es25.2, f7.2, i26)', n, now(1), &
             & log(previous(1) / now(1)) / log(2.0_dp), spread_now(1), spread_now(2), lambda_0, now(2), &
             & log(previous(2) / now(2)) / log(2.0_dp), outside_pattern(L_h, solution)
        previous = now
     end select
     end select
     end select
  end do

  print '(a)', ''
  print '(a)', '5  The spectrum of P^(-1) K, P the leading part handed down (rates substituted)'
  print '(a)', '       n  max |mu - 1|  min |mu|  max |mu|'
  do i = 1, size(sizes) - 1
     n = sizes(i)
     L_h = L % discretize(n + 1, RATES_SUBSTITUTED, [1.0_dp, -1.0_dp])
     select type (L_h)
     type is (scheme_lagrangian)
        start = L_h % zero_fields()
        K_full = system(L_h, start, leading=.false.)
        P_lead = system(L_h, start, leading=.true.)
        call spectrum_printed(n, K_full, P_lead)
     end select
  end do

  print '(a)', ''
  print '(a)', '6  GMRES iterations per Newton step (largest over the steps), rates substituted, to 1e-10'
  do variant = 1, 3
     call statement(L, a_of(variant), b_of(variant))
     print '(a)', ''
     print '(2a)', '   ', trim(variant_name(variant))
     print '(a)', '       n  unknowns   none  frozen  leading   Newton steps'
     do i = 1, size(sizes)
        n = sizes(i)
        L_h = L % discretize(n + 1, RATES_SUBSTITUTED, [1.0_dp, -1.0_dp])
        do choice = PRECONDITION_NONE, PRECONDITION_LEADING
           by_vectors % solve = SOLVE_ITERATIVE
           by_vectors % preconditioner = choice
           start = L_h % zero_fields()
           call L_h % minimize(start, solution, by=by_vectors)
           counts(choice + 1, i) = maxval(by_vectors % inner)
           newton(choice + 1, i) = size(by_vectors % inner)
        end do
        select type (L_h)
        type is (scheme_lagrangian)
           print '(i8, i10, i7, i8, i9, 3i5)', n, count(L_h % active), counts(:, i), newton(:, i)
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
    error stop 'test_preconditioning: no unknown of that name'
  end function find

  subroutine statement(P, a, b)
    type(closed_form_lagrangian), intent(inout) :: P
    real(dp)                    , intent(in)    :: a, b
    type(expression) :: q, lambda, psi0, d, law
    integer :: u
    if (allocated(P % declared)) deallocate(P % declared)
    if (allocated(P % term)) deallocate(P % term)
    if (allocated(P % domain)) deallocate(P % domain)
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
    law = component(q, 1) + constant(a) * q - d
    if (b /= 0.0_dp) law = law + constant(b) * q**3
    call P % add(constant(0.5_dp) * (q - constant(g))**2 + lambda * law, OVER_MANIFOLD)
    call P % add(psi0 * (q - constant(q0)), AT_START)
    call P % add(constant(0.5_dp * beta) * d**2, ONCE)
  end subroutine statement

  ! The continuous fields sampled on the points: each entry the value
  ! of its unknown's field at its point
  function sampled(L_h, z) result(s)
    type(scheme_lagrangian) , intent(in) :: L_h
    type(closed_form_fields), intent(in) :: z
    class(lagrangian_fields), allocatable :: s
    real(dp), allocatable :: x(:)
    type(exponential_sum) :: f
    integer :: u, k
    allocate(x(L_h % nx), source=0.0_dp)
    do u = 1, size(L_h % declared)
       do k = 0, L_h % n - 1
          if (L_h % entry(u, k) == 0) cycle
          if (L_h % declared(u) % support == ONCE) then
             x(L_h % entry(u, k)) = z % s(u)
          else
             f = z % f(u)
             x(L_h % entry(u, k)) = f % at(L_h % t(k))
          end if
       end do
    end do
    allocate(s, source=vector_fields(x))
  end function sampled

  real(dp) function stationarity_norm(L_h, z)
    type(scheme_lagrangian) , intent(in) :: L_h
    class(lagrangian_fields), intent(in) :: z
    class(lagrangian_residual), allocatable :: r
    r = L_h % stationarity(z)
    stationarity_norm = r % norm()
  end function stationarity_norm

  ! the system of the second partials, or of their leading part
  function system(L_h, z, leading) result(K)
    type(scheme_lagrangian) , intent(in) :: L_h
    class(lagrangian_fields), intent(in) :: z
    logical                 , intent(in) :: leading
    real(dp), allocatable :: K(:,:)
    integer , allocatable :: at(:), rows(:), columns(:)
    integer :: a, b, i, n
    at = pack([(i, i = 1, L_h % nx)], L_h % active)
    n  = size(at)
    allocate(K(n, n), source=0.0_dp)
    do a = 1, 3
       do b = 1, 3
          rows    = pack([(i, i = 1, n)], L_h % block_of(at) == a)
          columns = pack([(i, i = 1, n)], L_h % block_of(at) == b)
          if (size(rows) == 0 .or. size(columns) == 0) cycle
          if (leading) then
             K(rows, columns) = L_h % preconditioner_entries(z, a, b)
          else
             K(rows, columns) = L_h % block_entries(z, a, b)
          end if
       end do
    end do
  end function system

  ! the nonzeros of the second partials at z outside the symbolic pattern
  integer function outside_pattern(L_h, z)
    type(scheme_lagrangian) , intent(in) :: L_h
    class(lagrangian_fields), intent(in) :: z
    type(scheme_lagrangian) :: copy
    real(dp), allocatable :: H(:,:)
    select type (z)
    type is (vector_fields)
       copy = L_h
       allocate(H(L_h % nx, L_h % nx))
       call copy % second_partials(z % x + 0.37_dp, H=H)
       outside_pattern = count(H /= 0.0_dp .and. .not. L_h % pattern)
    end select
  end function outside_pattern

  subroutine spectrum_printed(n, K, P)
    integer , intent(in) :: n
    real(dp), intent(in) :: K(:,:), P(:,:)
    real(dp), allocatable :: A(:,:), wr(:), wi(:), work(:)
    integer , allocatable :: pivot(:)
    real(dp) :: vl(1,1), vr(1,1)
    integer :: m, info
    m = size(K, 1)
    A = K
    P_copy: block
      real(dp), allocatable :: F(:,:)
      F = P
      allocate(pivot(m))
      call dgesv(m, m, F, m, pivot, A, m, info)
    end block P_copy
    allocate(wr(m), wi(m), work(8 * m))
    call dgeev('N', 'N', m, A, m, wr, wi, vl, 1, vr, 1, work, 8 * m, info)
    print '(i8, 3es10.2)', n, maxval(abs(cmplx(wr - 1.0_dp, wi, dp))), minval(abs(cmplx(wr, wi, dp))), &
         & maxval(abs(cmplx(wr, wi, dp)))
  end subroutine spectrum_printed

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

end program test_preconditioning
