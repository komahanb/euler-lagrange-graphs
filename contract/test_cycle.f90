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
program test_cycle
  use iso_fortran_env     , only : int64
  use lagrangian_contract
  use operation_family    , only : bdf, adams
  use sketch_galerkin     , only : polynomial_basis, basis_lagrangian, coefficient_fields, galerkin_minimizer, restricted, prolonged
  use sketch_continuous   , only : closed_form_lagrangian, closed_form_fields, closed_form_minimizer
  use sketch_discrete     , only : scheme_lagrangian, vector_fields, block_minimizer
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
  class(discrete_lagrangian), allocatable :: L_h
  type(continuous_field) :: t, q_exact, lambda_exact
  type(discrete_manifold) :: fine
  real(dp) :: d_exact, err(3), residual, nu_rk, nu_p, previous(2), nu_rk_value
  integer  :: i, p, n, choice, counts(3), steps(3)
  integer  :: degrees_b(6) = [2, 4, 6, 8, 10, 12], degrees_v(5) = [8, 12, 16, 20, 24], sizes(4) = [50, 100, 200, 400]
  character(len=8) :: shown(3)
  real(dp) :: nu_rk_saved, sv(3), undone
  real(dp), allocatable :: retained(:)

  type(basis_lagrangian) :: L0
  class(lagrangian_fields), allocatable :: cold, previous_field, ref_field
  integer :: cycle, sizes_c(5) = [50, 100, 200, 400, 800], degrees_c(5) = [8, 12, 16, 20, 24]
  integer :: warm_its, warm_steps, cold_its, cold_steps
  real(dp) :: nu_ref, u_err, nu_h, previous_residual
  character(len=8) :: wshown, cshown
  type(discrete_field) :: sampled

  test = polynomial_basis(p=30, nodes=64, t0=0.0_dp, t1=T_end)
  by_vectors % memory = memory_available()
  by_vectors % solve = SOLVE_ITERATIVE
  by_vectors % preconditioner = PRECONDITION_LEADING
  by_basis % iterations = 40

  ! the reference: the continuous sibling in the basis of degree 24
  call van_der_pol(L, polynomial_basis(p=24, nodes=80, t0=0.0_dp, t1=T_end))
  start = initial(L)
  call L % minimize(start, ref_field, by=by_basis)
  select type (ref_field)
  type is (coefficient_fields)
     nu_ref  = L % number(ref_field, 6)
     q_exact = L % field(ref_field, 1)
  end select
  fine = L % manifold % discretize(time=points(401))

  ! the cold start, and the first field of the loop
  call van_der_pol(L0, polynomial_basis(p=8, nodes=32, t0=0.0_dp, t1=T_end))
  cold = initial(L0)
  call van_der_pol(L, polynomial_basis(p=8, nodes=32, t0=0.0_dp, t1=T_end))
  previous_field = initial(L)

  print '(a)', 'Van der Pol: discrete minimize, prolong, variation of the continuous L, refine, repeat'
  print '(a, f20.14)', '   reference nu (continuous sibling, degree 24) ', nu_ref
  print '(a)', ''
  print '(a)', ' cycle     n   p   GMRES (warm, cold)   Newton (warm, cold)   variation of L   ratio   |nu - nu_ref|   max|u - u_ref|'
  previous_residual = 0.0_dp
  do cycle = 1, size(sizes_c)
     n = sizes_c(cycle)
     L_h = L % discretize(n + 1, RATES_EXPLICIT, bdf(1))
     select type (L_h)
     type is (scheme_lagrangian)
        ! warm: the restriction of the field of the cycle before
        select type (previous_field)
        type is (coefficient_fields)
           start = restricted(L, previous_field, L_h)
        end select
        call L_h % minimize(start, solution, by=by_vectors)
        warm_its = maxval(abs(by_vectors % inner))
        warm_steps = size(by_vectors % inner)
        write(wshown, '(i6)') warm_its
        if (any(by_vectors % inner < 0)) wshown(1:1) = '>'
        ! cold
        select type (cold)
        type is (coefficient_fields)
           start = restricted(L0, cold, L_h)
        end select
        call L_h % minimize(start, reference, by=by_vectors)
        cold_its = maxval(abs(by_vectors % inner))
        cold_steps = size(by_vectors % inner)
        write(cshown, '(i6)') cold_its
        if (any(by_vectors % inner < 0)) cshown(1:1) = '>'
        ! the prolongation, in the basis of the raised degree
        p = degrees_c(cycle)
        call van_der_pol(L, polynomial_basis(p=p, nodes=3 * p + 8, t0=0.0_dp, t1=T_end))
        select type (solution)
        type is (vector_fields)
           nu_h = solution % x(L_h % entry(6, 0))
           previous_field = prolonged(L, solution % x, L_h)
        end select
        select type (previous_field)
        type is (coefficient_fields)
           residual = L % variation(fields_of(L, previous_field), numbers_of(L, previous_field), test, 0.0_dp, T_end)
           t = L % field(previous_field, 1)
           u_err = apart(t, q_exact)
        end select
        if (previous_residual > 0.0_dp) then
           print '(i6, i6, i4, 2a7, i14, i7, es17.2, f8.2, es16.2, es16.2)', cycle, n, p, wshown, cshown, warm_steps, &
                & cold_steps, residual, previous_residual / residual, abs(nu_h - nu_ref), u_err
        else
           print '(i6, i6, i4, 2a7, i14, i7, es17.2, a8, es16.2, es16.2)', cycle, n, p, wshown, cshown, warm_steps, &
                & cold_steps, residual, '     -  ', abs(nu_h - nu_ref), u_err
        end if
        previous_residual = residual
     end select
  end do

contains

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

end program test_cycle
