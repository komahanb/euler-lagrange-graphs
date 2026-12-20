!=====================================================================!
! The loop of the two siblings on Van der Pol, problem (d): on each
! cycle the discrete sibling is minimized on n points, preconditioned
! by the leading part that the continuous sibling hands down and
! started from the restriction of the field of the cycle before; its
! field is prolonged to a continuous field in the manifold's basis of
! degree p, and the variation of the continuous L is evaluated on that
! field. Then n and p are raised and the cycle repeats. Each cycle is
! also run from a cold start (u = 2 cos t, nu = 1) for comparison.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
program test_ratio
  use iso_fortran_env     , only : int64
  use lagrangian_contract
  use operation_family    , only : bdf, adams
  use sketch_galerkin     , only : polynomial_basis, basis_lagrangian, coefficient_fields, coefficient_residual, galerkin_minimizer, restricted, prolonged
  use sketch_continuous   , only : closed_form_lagrangian, closed_form_fields, closed_form_minimizer
  use sketch_discrete     , only : scheme_lagrangian, vector_fields, vector_residual, block_minimizer
  use operation_expression, only : expression, unknown, design, constant, component, &
       &                           operator(+), operator(-), operator(*), operator(**)
  use operation_manifold  , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field     , only : continuous_field, discrete_field, exp, operator(+), operator(-), operator(*)

  implicit none

  real(dp), parameter :: g = 2.0_dp, q0 = 1.0_dp, beta = 0.1_dp, T_end = 2.0_dp, u_0 = 2.0_dp
  type(basis_lagrangian)       :: L
  type(closed_form_lagrangian) :: C
  type(galerkin_minimizer)     :: by_basis
  type(closed_form_minimizer)  :: by_closed_form
  type(block_minimizer)        :: by_vectors
  type(polynomial_basis)       :: test, B
  class(lagrangian_fields)  , allocatable :: start, solution, reference
  class(lagrangian_fields), allocatable :: current
  class(discrete_lagrangian), allocatable :: L_h
  type(continuous_field) :: t, q_exact, lambda_exact
  type(discrete_manifold) :: fine
  real(dp) :: d_exact, err(3), residual, nu_rk, nu_p, previous(2), nu_rk_value
  integer  :: i, p, n, choice, counts(3), steps(3)
  integer  :: degrees_b(6) = [2, 4, 6, 8, 10, 12], degrees_v(5) = [8, 12, 16, 20, 24], sizes(4) = [50, 100, 200, 400]
  character(len=8) :: shown(3)
  real(dp) :: nu_rk_saved, sv(3), undone
  real(dp), allocatable :: retained(:)

  integer :: m, nb, u, k, info, step_n, ip, iq, outer, outer_none, most, most_none, nn
  integer :: degrees_k(6) = [12, 16, 20, 24, 32, 40], ratios_k(3) = [4, 8, 16]
  real(dp) :: nu_ref, u_err, gnorm, gnew, alpha_s
  real(dp), allocatable :: A(:,:), Gm(:,:), W(:), cc(:), Pt(:,:), H(:,:), gv(:), dz(:), Kd(:,:), Pl(:,:)
  integer , allocatable :: at(:), lpivot(:), pivot(:), slot_of(:)
  class(lagrangian_fields), allocatable :: ref_field, x_at
  logical :: with_m, clustered
  character(len=16) :: argument
  character(len=12) :: shown_none
  type(scheme_lagrangian) :: S_h

  call get_command_argument(1, argument)
  clustered = argument == 'clustered'
  test = polynomial_basis(p=50, nodes=104, t0=0.0_dp, t1=T_end)
  by_vectors % memory = memory_available()
  by_basis % iterations = 40

  call van_der_pol(L, polynomial_basis(p=48, nodes=152, t0=0.0_dp, t1=T_end))
  start = initial(L)
  call L % minimize(start, ref_field, by=by_basis)
  select type (ref_field)
  type is (coefficient_fields)
     nu_ref  = L % number(ref_field, 6)
     q_exact = L % field(ref_field, 1)
  end select

  print '(a)', 'Van der Pol: Newton on the continuous L in the basis of degree p, its linear system solved by GMRES'
  print '(a)', 'on the second partials, preconditioned on the right by the discrete solve on n points'
  print '(a)', '(restriction by the transpose of the prolongation, discrete GMRES with the leading part, prolongation)'
  print '(a)', ''
  print '(a)', '    p     n  n/p   outer GMRES (with, none)   Newton   variation of L   |nu - nu_ref|   max|u - u_ref|'
  do ip = 1, size(degrees_k)
     p = degrees_k(ip)
     nb = p + 1
     call van_der_pol(L, polynomial_basis(p=p, nodes=3 * p + 8, t0=0.0_dp, t1=T_end))
     ! without the discrete preconditioner, once for each p
     current = initial(L)
     call newton(.false., most_none)
     write(shown_none, '(i6)') most_none
     do iq = 1, size(ratios_k)
        nn = ratios_k(iq) * p
        if (nn > 600) cycle
        L_h = L % discretize(nn + 1, RATES_EXPLICIT, bdf(1))
        ! the instants clustered at the ends as the basis resolves them:
        ! the Chebyshev-Gauss-Lobatto points of the interval
        select type (L_h)
        type is (scheme_lagrangian)
           if (clustered) call L_h % placed([(0.5_dp * T_end * (1.0_dp - cos(acos(-1.0_dp) * k / nn)), k = 0, nn)])
           S_h = L_h
        end select
        by_vectors % form = S_h % forms(by_vectors % memory)
        at = pack([(k, k = 1, S_h % nx)], S_h % active)
        allocate(slot_of(S_h % nx), source=0)
        slot_of(at) = [(k, k = 1, size(at))]
        m = S_h % n
        if (allocated(A)) deallocate(A, W)
        allocate(A(m, nb), W(m))
        W = 0.5_dp * ([S_h % t(1:m - 1), S_h % t(m - 1)] - [S_h % t(0), S_h % t(0:m - 2)])
        do k = 0, m - 1
           A(k + 1, :) = L % basis % values(S_h % t(k), 0)
        end do
        Gm = matmul(transpose(A), spread(W, 2, nb) * A)
        allocate(pivot(nb))
        Pt = transpose(spread(W, 2, nb) * A)
        call dgesv(nb, m, Gm, nb, pivot, Pt, nb, info)
        deallocate(pivot)
        current = initial(L)
        call newton(.true., most)
        select type (current)
        type is (coefficient_fields)
           residual = L % variation(fields_of(L, current), numbers_of(L, current), test, 0.0_dp, T_end)
           t = L % field(current, 1)
           u_err = apart(t, q_exact)
           print '(i5, i6, i5, i12, a12, i12, es17.2, es16.2, es16.2)', p, nn, nn / p, most, shown_none, step_n, residual, &
                & abs(L % number(current, 6) - nu_ref), u_err
        end select
        shown_none = '      "'
        deallocate(slot_of)
     end do
  end do

contains

  ! Newton on the continuous L in the coefficients: H dz = -g by GMRES,
  ! with the discrete solve as the right preconditioner when with_m
  subroutine newton(with_m, most)
    logical, intent(in)  :: with_m
    integer, intent(out) :: most
    integer :: s, its, halving
    most = 0
    step_n = 0
    do s = 1, 30
       select type (current)
       type is (coefficient_fields)
          if (allocated(gv)) deallocate(gv, H)
          allocate(gv(size(current % c)), H(size(current % c), size(current % c)))
          call L % system(current % c, g=gv, H=H)
          gnorm = norm2(gv)
          if (gnorm < 1.0e-10_dp) exit
          if (with_m) call prepare(current)
          dz = -gv
          call krylov(H, dz, with_m, its)
          most = max(most, its)
          step_n = step_n + 1
          ! halve the step until the stationarity falls
          alpha_s = 1.0_dp
          do halving = 1, 30
             call L % system(current % c + alpha_s * dz, g=gv)
             gnew = norm2(gv)
             if (gnew < gnorm) exit
             alpha_s = 0.5_dp * alpha_s
          end do
          current % c = current % c + alpha_s * dz
       end select
    end do
  end subroutine newton

  ! the discrete system and its leading part at the restriction of z
  subroutine prepare(z)
    type(coefficient_fields), intent(in) :: z
    integer :: a, b, nk
    integer, allocatable :: rows(:), columns(:)
    x_at = restricted(L, z, S_h)
    nk = size(at)
    if (allocated(Kd)) deallocate(Kd, Pl, lpivot)
    allocate(Kd(nk, nk), Pl(nk, nk), source=0.0_dp)
    allocate(lpivot(nk))
    do a = 1, 3
       do b = 1, 3
          if (by_vectors % form(a, b) % form == FORM_ZERO) cycle
          rows    = pack([(k, k = 1, nk)], S_h % block_of(at) == a)
          columns = pack([(k, k = 1, nk)], S_h % block_of(at) == b)
          Kd(rows, columns) = S_h % block_entries(x_at, a, b)
          Pl(rows, columns) = S_h % preconditioner_entries(x_at, a, b)
       end do
    end do
    call dgetrf(nk, nk, Pl, nk, lpivot, info)
  end subroutine prepare

  ! the preconditioner: restriction, the discrete solve, prolongation
  function preconditioned(v) result(w)
    real(dp), intent(in) :: v(:)
    real(dp), allocatable :: w(:), r(:), rhs(:)
    integer :: u, its
    allocate(r(S_h % nx), source=0.0_dp)
    do u = 1, size(L % declared)
       if (L % declared(u) % rate > 0) cycle
       if (L % declared(u) % support == ONCE) then
          r(S_h % entry(u, 0)) = v(L % first(u))
          cycle
       end if
       rhs = matmul(v(L % first(u):L % first(u) + nb - 1), Pt)
       do k = 0, m - 1
          r(S_h % entry(u, k)) = rhs(k + 1)
       end do
    end do
    rhs = r(at)
    call gmres(Kd, rhs, Pl, lpivot, 1.0e-10_dp, 1200, its)
    r = 0.0_dp
    r(at) = rhs
    allocate(w(size(v)), source=0.0_dp)
    do u = 1, size(L % declared)
       if (L % declared(u) % rate > 0) cycle
       if (L % declared(u) % support == ONCE) then
          w(L % first(u)) = r(S_h % entry(u, 0))
          cycle
       end if
       w(L % first(u):L % first(u) + nb - 1) = matmul(Pt, [(r(S_h % entry(u, k)), k = 0, m - 1)])
    end do
  end function preconditioned

  ! GMRES on H x = b to 1e-10, right preconditioned when with_m; x in b
  subroutine krylov(H, b, with_m, its)
    real(dp), intent(in)    :: H(:,:)
    real(dp), intent(inout) :: b(:)
    logical , intent(in)    :: with_m
    integer , intent(out)   :: its
    real(dp), allocatable :: V(:,:), Z(:,:), R(:,:), cs(:), sn(:), e(:), y(:), w(:)
    real(dp) :: beta, temp
    integer :: nd, j, i, top
    nd = size(b)
    top = 3 * nd
    allocate(V(nd, top + 1), Z(nd, top), R(top + 1, top), cs(top), sn(top), e(top + 1), source=0.0_dp)
    beta = norm2(b)
    V(:, 1) = b / beta
    e(1) = beta
    its = 0
    do j = 1, top
       if (with_m) then
          Z(:, j) = preconditioned(V(:, j))
       else
          Z(:, j) = V(:, j)
       end if
       w = matmul(H, Z(:, j))
       do i = 1, j
          R(i, j) = dot_product(w, V(:, i))
          w = w - R(i, j) * V(:, i)
       end do
       R(j + 1, j) = norm2(w)
       if (R(j + 1, j) > 0.0_dp) V(:, j + 1) = w / R(j + 1, j)
       do i = 1, j - 1
          temp = cs(i) * R(i, j) + sn(i) * R(i + 1, j)
          R(i + 1, j) = -sn(i) * R(i, j) + cs(i) * R(i + 1, j)
          R(i, j) = temp
       end do
       temp = sqrt(R(j, j)**2 + R(j + 1, j)**2)
       cs(j) = R(j, j) / temp
       sn(j) = R(j + 1, j) / temp
       R(j, j) = temp
       R(j + 1, j) = 0.0_dp
       e(j + 1) = -sn(j) * e(j)
       e(j) = cs(j) * e(j)
       its = j
       if (abs(e(j + 1)) <= 1.0e-10_dp * beta) exit
    end do
    allocate(y(its))
    do i = its, 1, -1
       y(i) = (e(i) - dot_product(R(i, i + 1:its), y(i + 1:its))) / R(i, i)
    end do
    b = matmul(Z(:, 1:its), y)
  end subroutine krylov

  ! the largest difference of two fields on 401 points of the interval
  real(dp) function apart(f, g)
    type(continuous_field), intent(in) :: f, g
    integer :: k
    real(dp) :: at
    apart = 0.0_dp
    do k = 0, 400
       at = T_end * k / 400.0_dp
       apart = max(apart, abs(f % component(1) % value_at([at]) - g % component(1) % value_at([at])))
    end do
  end function apart

  subroutine template(P, a, basis, by_parts)
    type(basis_lagrangian), intent(inout) :: P
    real(dp)              , intent(in)    :: a
    type(polynomial_basis), intent(in)    :: basis
    logical , optional    , intent(in)    :: by_parts
    type(expression) :: q, lambda, d
    integer :: u
    logical :: weak
    weak = .true.
    if (present(by_parts)) weak = by_parts
    call reset(P)
    q = unknown(1)
    lambda = unknown(2)
    d = design(1)
    ! only the rates that L reads are declared
    u = P % declare('q', BLOCK_STATES, 1)
    if (.not. weak) u = P % declare('q_t', BLOCK_STATES, 1, rate=1)
    u = P % declare('lambda', BLOCK_MULTIPLIERS, 2)
    if (weak) u = P % declare('lambda_t', BLOCK_MULTIPLIERS, 2, rate=1)
    u = P % declare('d', BLOCK_DESIGN, 1)
    if (.not. weak) then
       ! the integration by parts undone: the same L
       call P % add(constant(0.5_dp) * (q - constant(g))**2 + lambda * (component(q, 1) + constant(a) * q - d), &
            & OVER_MANIFOLD)
       call P % add(lambda * (q - constant(q0)), AT_START)
    else
       call P % add(constant(0.5_dp) * (q - constant(g))**2 - component(lambda, 1) * q &
            & + lambda * (constant(a) * q - d), OVER_MANIFOLD)
       call P % add(lambda * q, AT_END)
       call P % add(constant(-q0) * lambda, AT_START)
    end if
    call P % add(constant(0.5_dp * beta) * d**2, ONCE)
    allocate(P % basis, source=basis)
    call P % laid_out()
  end subroutine template

  ! the conditions at the start come out of L by parts: the integrand
  ! integrated by parts leaves pi_2 du_t + pi_1 du at the start, with
  ! the momenta pi_2 = dl/du_tt = lambda and
  ! pi_1 = dl/du_t - D_t dl/du_tt = u_t - lambda nu (1 - u^2) - lambda_t;
  ! the data put in, they are the multipliers of the conditions
  subroutine van_der_pol(P, basis)
    type(basis_lagrangian), intent(inout) :: P
    type(polynomial_basis), intent(in)    :: basis
    type(expression) :: u, lambda, nu
    integer :: k
    call reset(P)
    u      = unknown(1)
    lambda = unknown(2)
    nu     = design(1)
    k = P % declare('u', BLOCK_STATES, 1)
    k = P % declare('u_t', BLOCK_STATES, 1, rate=1)
    k = P % declare('u_tt', BLOCK_STATES, 1, rate=2)
    k = P % declare('lambda', BLOCK_MULTIPLIERS, 2)
    k = P % declare('lambda_t', BLOCK_MULTIPLIERS, 2, rate=1)
    k = P % declare('nu', BLOCK_DESIGN, 1)
    call P % add(constant(0.5_dp) * (u**2 + component(u, 1)**2) &
         & + lambda * (component(u, 2) - nu * (constant(1.0_dp) - u**2) * component(u, 1) + u), OVER_MANIFOLD)
    call P % add(lambda * component(u, 1) + (component(u, 1) - lambda * nu * (constant(1.0_dp) - u**2) &
         & - component(lambda, 1)) * (u - constant(u_0)), AT_START)
    allocate(P % basis, source=basis)
    call P % laid_out()
  end subroutine van_der_pol

  subroutine reset(P)
    type(basis_lagrangian), intent(inout) :: P
    if (allocated(P % declared)) deallocate(P % declared)
    if (allocated(P % term)) deallocate(P % term)
    if (allocated(P % domain)) deallocate(P % domain)
    if (allocated(P % basis)) deallocate(P % basis)
    if (allocated(P % first)) deallocate(P % first, P % size_of)
    P % manifold = continuous_manifold(time=interval(0.0_dp, T_end))
    P % t0 = 0.0_dp
    P % t1 = T_end
  end subroutine reset

  subroutine template_closed(P, a)
    type(closed_form_lagrangian), intent(inout) :: P
    real(dp)                    , intent(in)    :: a
    type(expression) :: q, lambda, d
    integer :: u
    P % manifold = continuous_manifold(time=interval(0.0_dp, T_end))
    P % t0 = 0.0_dp
    P % t1 = T_end
    q = unknown(1)
    lambda = unknown(2)
    d = design(1)
    u = P % declare('q', BLOCK_STATES, 1)
    u = P % declare('q_t', BLOCK_STATES, 1, rate=1)
    u = P % declare('lambda', BLOCK_MULTIPLIERS, 2)
    u = P % declare('d', BLOCK_DESIGN, 1)
    call P % add(constant(0.5_dp) * (q - constant(g))**2 + lambda * (component(q, 1) + constant(a) * q - d), &
         & OVER_MANIFOLD)
    call P % add(lambda * (q - constant(q0)), AT_START)
    call P % add(constant(0.5_dp * beta) * d**2, ONCE)
  end subroutine template_closed

  ! the fields and numbers that a minimize returned, for the variation
  function fields_of(P, z) result(f)
    type(basis_lagrangian)  , intent(in) :: P
    type(coefficient_fields), intent(in) :: z
    type(continuous_field), allocatable  :: f(:)
    integer :: u
    allocate(f(size(P % declared)))
    do u = 1, size(P % declared)
       if (P % declared(u) % support == ONCE .or. P % declared(u) % rate > 0) cycle
       f(u) = P % field(z, u)
    end do
  end function fields_of

  function numbers_of(P, z) result(s)
    type(basis_lagrangian)  , intent(in) :: P
    type(coefficient_fields), intent(in) :: z
    real(dp), allocatable :: s(:)
    integer :: u
    allocate(s(size(P % declared)), source=0.0_dp)
    do u = 1, size(P % declared)
       if (P % declared(u) % support == ONCE) s(u) = P % number(z, u)
    end do
  end function numbers_of

  function fields_closed(P, z) result(f)
    type(closed_form_lagrangian), intent(in) :: P
    type(closed_form_fields)    , intent(in) :: z
    type(continuous_field), allocatable :: f(:)
    integer :: u
    allocate(f(size(P % declared)))
    do u = 1, size(P % declared)
       if (P % declared(u) % support == ONCE .or. P % declared(u) % rate > 0) cycle
       f(u) = z % field(u, P % manifold)
    end do
  end function fields_closed

  ! the fields against the closed form, field against field, and the
  ! variation of L at them
  subroutine compared(P, z, a, d, err, residual)
    type(basis_lagrangian)  , intent(in)  :: P
    class(lagrangian_fields), intent(in)  :: z
    real(dp)                , intent(in)  :: a, d
    real(dp)                , intent(out) :: err(3), residual
    type(continuous_field) :: t, q_x, l_x, dq, dl
    type(discrete_manifold) :: on
    type(discrete_field) :: sq, sl
    real(dp) :: c, amp
    on = P % manifold % discretize(time=points(401))
    t  = P % manifold % coordinate('t')
    if (a == 0.0_dp) then
       q_x = q0 + d * t
       l_x = -((q0 - g) * (T_end - t) + (0.5_dp * d) * (T_end * T_end - t * t))
    else
       c   = d / a
       amp = q0 - c
       q_x = c + amp * exp((-a) * t)
       l_x = -(c - g) / a + ((c - g) / a * exp(-a * T_end) + amp / (2.0_dp * a) * exp(-2.0_dp * a * T_end)) * &
            & exp(a * t) + (-amp / (2.0_dp * a)) * exp((-a) * t)
    end if
    select type (z)
    type is (coefficient_fields)
       dq = P % field(z, find(P, 'q')) - q_x
       dl = P % field(z, find(P, 'lambda')) - l_x
       sq = dq % discretize(on)
       sl = dl % discretize(on)
       err = [maxval(abs(sq % value)), maxval(abs(sl % value)), abs(P % number(z, find(P, 'd')) - d)]
       residual = P % variation(fields_of(P, z), numbers_of(P, z), test, 0.0_dp, T_end)
    end select
  end subroutine compared

  subroutine exact_polynomial(d)
    real(dp), intent(out) :: d
    d = -(q0 - g) * T_end**2 / 2 / (beta + T_end**3 / 3)
  end subroutine exact_polynomial

  subroutine exact_exponential(a, d)
    real(dp), intent(in)  :: a
    real(dp), intent(out) :: d
    real(dp) :: P, E2
    P  = T_end - (1.0_dp - exp(-a * T_end)) / a
    E2 = (1.0_dp - exp(-a * T_end))**2
    d  = (g * P / a - q0 * E2 / (2.0_dp * a**2)) / (beta + P / a**2 - E2 / (2.0_dp * a**3))
  end subroutine exact_exponential

  ! the start of the Van der Pol minimize: u = 2 cos t projected, nu = 1
  function initial(P) result(z)
    type(basis_lagrangian), intent(in) :: P
    class(lagrangian_fields), allocatable :: z
    real(dp), allocatable :: c(:), pts(:), wts(:), phi(:), M(:,:), rhs(:)
    integer , allocatable :: pivot(:)
    integer :: k, n, info
    n = P % size_of(1)
    allocate(c(sum(P % size_of)), source=0.0_dp)
    call P % basis % quadrature(pts, wts)
    allocate(M(n, n), rhs(n), source=0.0_dp)
    allocate(pivot(n))
    do k = 1, size(pts)
       phi = P % basis % values(pts(k), 0)
       M   = M + wts(k) * spread(phi, 2, n) * spread(phi, 1, n)
       rhs = rhs + wts(k) * phi * u_0 * cos(pts(k))
    end do
    call dgesv(n, 1, M, n, pivot, rhs, n, info)
    c(P % first(1):P % first(1) + n - 1) = rhs
    c(P % first(6)) = 1.0_dp
    allocate(z, source=coefficient_fields(c))
  end function initial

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
    slope = (energy(nu + 1.0e-4_dp) - energy(nu - 1.0e-4_dp)) / 2.0e-4_dp
  end function slope

  real(dp) function energy(nu)
    real(dp), intent(in) :: nu
    integer , parameter  :: steps = 40000
    real(dp) :: y(3), k1(3), k2(3), k3(3), k4(3), h
    integer  :: k
    h = T_end / steps
    nu_rk_saved = nu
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
    r = [y(2), nu_rk_saved * (1.0_dp - y(1)**2) * y(2) - y(1), (y(1)**2 + y(2)**2) / 2]
  end function rate

  integer function find(P, name)
    class(lagrangian), intent(in) :: P
    character(len=*) , intent(in) :: name
    do find = 1, size(P % declared)
       if (P % declared(find) % name == name) return
    end do
    error stop 'test_basis: no such unknown'
  end function find

  ! the size of the Newton system at z, and its extreme singular values
  function conditioned(P, z) result(sv)
    type(basis_lagrangian)  , intent(in) :: P
    class(lagrangian_fields), intent(in) :: z
    real(dp) :: sv(3)
    real(dp), allocatable :: H(:,:), s(:), work(:), u(:,:), vt(:,:)
    integer :: n, info
    select type (z)
    type is (coefficient_fields)
       n = size(z % c)
       allocate(H(n, n), s(n), work(10 * n + 64), u(1, 1), vt(1, 1))
       call P % system(z % c, H=H)
       call dgesvd('N', 'N', n, n, H, n, s, u, 1, vt, 1, work, size(work), info)
       sv = [real(n, dp), minval(s), maxval(s)]
    end select
  end function conditioned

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

  ! the LAPACK GMRES of the uniform study, retained so that the two
  ! placements of the instants are compared by one solver
  subroutine gmres(A, b, P, pivot, tol, limit, iterations)
    real(dp), intent(in)    :: A(:,:), P(:,:), tol
    real(dp), intent(inout) :: b(:)
    integer , intent(in)    :: pivot(:), limit
    integer , intent(out)   :: iterations
    real(dp), allocatable :: V(:,:), Z(:,:), H(:,:), cs(:), sn(:), e(:), y(:), w(:)
    real(dp) :: beta, temp
    integer :: n, j, i, info, top
    n   = size(b)
    top = min(n, limit)
    allocate(V(n, top + 1), Z(n, top), H(top + 1, top), cs(top), sn(top), e(top + 1), source=0.0_dp)
    beta = norm2(b)
    iterations = 0
    if (beta == 0.0_dp) return
    V(:, 1) = b / beta
    e(1) = beta
    do j = 1, top
       Z(:, j) = V(:, j)
       if (size(P) > 0) call dgetrs('N', n, 1, P, n, pivot, Z(:, j), n, info)
       w = matmul(A, Z(:, j))
       do i = 1, j
          H(i, j) = dot_product(w, V(:, i))
          w = w - H(i, j) * V(:, i)
       end do
       H(j + 1, j) = norm2(w)
       if (H(j + 1, j) > 0.0_dp) V(:, j + 1) = w / H(j + 1, j)
       do i = 1, j - 1
          temp        =  cs(i) * H(i, j) + sn(i) * H(i + 1, j)
          H(i + 1, j) = -sn(i) * H(i, j) + cs(i) * H(i + 1, j)
          H(i, j)     = temp
       end do
       temp  = sqrt(H(j, j)**2 + H(j + 1, j)**2)
       cs(j) = H(j, j) / temp
       sn(j) = H(j + 1, j) / temp
       H(j, j) = temp
       H(j + 1, j) = 0.0_dp
       e(j + 1) = -sn(j) * e(j)
       e(j)     =  cs(j) * e(j)
       iterations = j
       if (abs(e(j + 1)) <= tol * beta) exit
       if (j == top) iterations = -top
    end do
    if (iterations < 0) then
       ! not converged within the limit: the step so far, marked
       iterations = -top
    end if
    ! y from the triangle, x = Z y
    j = abs(iterations)
    allocate(y(j))
    do i = j, 1, -1
       y(i) = (e(i) - dot_product(H(i, i + 1:j), y(i + 1:j))) / H(i, i)
    end do
    b = matmul(Z(:, 1:j), y)
  end subroutine gmres

end program test_ratio
