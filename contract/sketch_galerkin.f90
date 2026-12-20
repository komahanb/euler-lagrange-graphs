!=====================================================================!
! The continuous sibling when the manifold carries a basis, and one
! such basis.
!
! The basis. A polynomial family on an interval of time: the Legendre
! polynomials of degree 0..p in x = (2t - t0 - t1)/(t1 - t0), Gauss
! quadrature on enough points for the products of the laws. A spline
! or NURBS patch is another extension of the same type.
!
! The Lagrangian. Every field unknown, a multiplier as much as a state,
! is expanded in the manifold's basis at its full degree. Each law is
! written into L in its weak form, integrated by parts, so that its
! initial data are terms of L at the start that read the multiplier
! of the law and its rates there; no multiplier is declared for a
! condition, and the system is square. minimize is
! the stationarity of L in the coefficients and the numbers, the Ritz-
! Galerkin decomposition, solved by Newton's method:
!
!      dL/dc_(b,j) = int sum over o of dl/db^(o) phi_j^(o) dt + the terms
!                    at the start and end
!      d2L/dc dc   = int sum over o, o' of phi^(o) d2l/db^(o) db'^(o') phi^(o')
!
! and returns continuous fields on the manifold: coefficients times
! the basis. Whether they are exact is not a flag: the variation of L
! at them, against any test basis, is zero or is the error.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
module sketch_galerkin

  use lagrangian_contract
  use operation_family    , only : family
  use operation_expression, only : expression
  use operation_manifold  , only : continuous_manifold, discrete_manifold, points
  use operation_field     , only : continuous_field, operator(+), operator(-), operator(*)
  use sketch_discrete     , only : scheme_lagrangian, scheme_lagrangian_of, vector_fields

  implicit none

  private
  public :: polynomial_basis, basis_lagrangian, coefficient_fields, coefficient_residual, galerkin_minimizer, &
       & basis_rung, restricted, prolonged

  !-------------------------------------------------------------------!
  ! The Legendre polynomials of degree 0..p on [t0, t1]
  !-------------------------------------------------------------------!
  type, extends(manifold_basis) :: polynomial_basis
     integer  :: p = 0
     integer  :: nodes = 0
     real(dp) :: t0 = 0.0_dp, t1 = 1.0_dp
   contains
     procedure :: count      => polynomial_count
     procedure :: values     => polynomial_values
     procedure :: quadrature => polynomial_quadrature
     procedure :: field      => polynomial_field
  end type polynomial_basis

  type, extends(lagrangian_fields) :: coefficient_fields
     real(dp), allocatable :: c(:)       ! the coefficients of every field, then the numbers
   contains
     procedure :: combined => coefficients_combined
  end type coefficient_fields

  type, extends(lagrangian_residual) :: coefficient_residual
     real(dp), allocatable :: g(:)
   contains
     procedure :: norm => coefficient_norm
  end type coefficient_residual

  type, extends(continuous_lagrangian) :: basis_lagrangian
     real(dp) :: t0 = 0.0_dp, t1 = 1.0_dp
     integer , allocatable :: first(:), size_of(:)
     type(quadrature_rule), allocatable :: rule(:)   ! the rule of each term
   contains
     procedure :: laid_out
     procedure :: zero_fields     => zero_coefficients
     procedure :: value           => value_coefficients
     procedure :: stationarity    => stationarity_coefficients
     procedure :: linear_operator => operator_coefficients_basis
     procedure :: discretize      => discretize_basis
     procedure :: system          => system_coefficients
     procedure :: field           => field_of
     procedure :: number          => number_of
  end type basis_lagrangian

  ! The rung of a basis on an interval and a scheme on its points:
  ! restriction the values at the points, prolongation the coefficients
  ! that the values fix in the discrete inner product
  type, extends(rung) :: basis_rung
   contains
     procedure :: restriction  => rung_restriction
     procedure :: prolongation => rung_prolongation
     procedure :: apart        => rung_apart_coefficients
  end type basis_rung

  interface basis_rung
     module procedure basis_rung_of
  end interface basis_rung

  type, extends(continuous_minimizer) :: galerkin_minimizer
   contains
     procedure :: step => step_galerkin
  end type galerkin_minimizer

contains

  integer function polynomial_count(this)
    class(polynomial_basis), intent(in) :: this
    polynomial_count = this % p + 1
  end function polynomial_count

  ! P_k^(r)(t), k = 0..p, by the recurrences of the polynomials and of
  ! their first and second derivatives in x
  function polynomial_values(this, t, r) result(v)
    class(polynomial_basis), intent(in) :: this
    real(dp)               , intent(in) :: t
    integer                , intent(in) :: r
    real(dp), allocatable               :: v(:)
    real(dp) :: x, P(0:max(this % p, 1)), dlp(0:max(this % p, 1)), d2lp(0:max(this % p, 1)), scale
    integer  :: k
    x = (2.0_dp * t - this % t0 - this % t1) / (this % t1 - this % t0)
    P = 0.0_dp
    dlp = 0.0_dp
    d2lp = 0.0_dp
    P(0) = 1.0_dp
    P(1) = x
    dlp(1) = 1.0_dp
    do k = 1, this % p - 1
       P(k + 1)   = ((2 * k + 1) * x * P(k) - k * P(k - 1)) / (k + 1)
       dlp(k + 1)  = ((2 * k + 1) * (P(k) + x * dlp(k)) - k * dlp(k - 1)) / (k + 1)
       d2lp(k + 1) = ((2 * k + 1) * (2.0_dp * dlp(k) + x * d2lp(k)) - k * d2lp(k - 1)) / (k + 1)
    end do
    scale = 2.0_dp / (this % t1 - this % t0)
    select case (r)
    case (0)
       v = P(0:this % p)
    case (1)
       v = scale * dlp(0:this % p)
    case (2)
       v = scale**2 * d2lp(0:this % p)
    case default
       error stop 'sketch_galerkin: rates of the third order are the agent''s work'
    end select
  end function polynomial_values

  ! Gauss-Legendre points and weights on [t0, t1]
  subroutine polynomial_quadrature(this, points, weights, products, extra)
    class(polynomial_basis), intent(in)  :: this
    real(dp), allocatable  , intent(out) :: points(:), weights(:)
    integer, optional      , intent(in)  :: products, extra
    real(dp), parameter :: pi = 3.141592653589793238_dp
    real(dp) :: x, p0, p1, p2, dp1
    integer  :: n, i, k, it
    ! Gauss points: n of them are exact to degree 2n - 1
    n = this % nodes
    if (present(products)) n = (products * this % p + extra) / 2 + 1
    allocate(points(n), weights(n))
    do i = 1, n
       x = cos(pi * (i - 0.25_dp) / (n + 0.5_dp))
       do it = 1, 100
          p0 = 1.0_dp
          p1 = x
          do k = 1, n - 1
             p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
             p0 = p1
             p1 = p2
          end do
          dp1 = n * (x * p1 - p0) / (x * x - 1.0_dp)
          if (abs(p1 / dp1) < 1.0e-16_dp) exit
          x = x - p1 / dp1
       end do
       points(n + 1 - i)  = this % t0 + (x + 1.0_dp) * (this % t1 - this % t0) / 2
       weights(n + 1 - i) = (this % t1 - this % t0) / ((1.0_dp - x * x) * dp1 * dp1)
    end do
  end subroutine polynomial_quadrature

  ! The field sum_k c_k P_k(x(t)) on the manifold, by the recurrence
  function polynomial_field(this, c, manifold) result(f)
    class(polynomial_basis)  , intent(in) :: this
    real(dp)                 , intent(in) :: c(:)
    type(continuous_manifold), intent(in) :: manifold
    type(continuous_field)                :: f
    type(continuous_field) :: t, x, P0, P1, P2
    integer :: k
    t  = manifold % coordinate('t')
    x  = (2.0_dp / (this % t1 - this % t0)) * t - (this % t0 + this % t1) / (this % t1 - this % t0)
    P0 = continuous_field(manifold, [1.0_dp])
    f  = c(1) * P0
    if (size(c) == 1) return
    P1 = x
    f  = f + c(2) * P1
    do k = 1, size(c) - 2
       P2 = (real(2 * k + 1, dp) / (k + 1)) * (x * P1) - (real(k, dp) / (k + 1)) * P0
       f  = f + c(k + 2) * P2
       P0 = P1
       P1 = P2
    end do
  end function polynomial_field

  !-------------------------------------------------------------------!
  ! The coefficients
  !-------------------------------------------------------------------!

  function coefficients_combined(this, c, other) result(sum)
    class(coefficient_fields), intent(in)  :: this
    real(dp)                 , intent(in)  :: c
    class(lagrangian_fields) , intent(in)  :: other
    class(lagrangian_fields) , allocatable :: sum
    select type (other)
    type is (coefficient_fields)
       allocate(sum, source=coefficient_fields(this % c + c * other % c))
    end select
  end function coefficients_combined

  real(dp) function coefficient_norm(this)
    class(coefficient_residual), intent(in) :: this
    coefficient_norm = norm2(this % g)
  end function coefficient_norm

  ! The layout: every field unknown, a multiplier as much as a state,
  ! its coefficients in the manifold's own basis, then one entry per
  ! number. The conditions at the ends are terms of L that read the
  ! multipliers there; no field lives in a basis of its own.
  subroutine laid_out(this)
    class(basis_lagrangian), intent(inout) :: this
    integer :: n, u, at
    n = size(this % declared)
    if (allocated(this % first)) deallocate(this % first, this % size_of)
    allocate(this % first(n), this % size_of(n), source=0)
    at = 1
    do u = 1, n
       if (this % declared(u) % support == ONCE .or. this % declared(u) % rate > 0) cycle
       this % first(u)   = at
       this % size_of(u) = this % basis % count()
       at = at + this % size_of(u)
    end do
    do u = 1, n
       if (this % declared(u) % support /= ONCE) cycle
       this % first(u) = at
       this % size_of(u) = 1
       at = at + 1
    end do
    ! the rule of each term, as its expression decides
    if (allocated(this % rule)) deallocate(this % rule)
    allocate(this % rule(size(this % term)))
    do u = 1, size(this % term)
       if (this % term(u) % measured == OVER_MANIFOLD) &
            & call this % rule_of(u, this % rule(u) % points, this % rule(u) % weights)
    end do
  end subroutine laid_out

  integer function base(L, u) result(b)
    class(lagrangian), intent(in) :: L
    integer          , intent(in) :: u
    do b = 1, size(L % declared)
       if (L % declared(b) % support /= ONCE .and. L % declared(b) % field == L % declared(u) % field &
            & .and. L % declared(b) % rate == 0) return
    end do
    b = 0
  end function base

  function zero_coefficients(this) result(z)
    class(basis_lagrangian), intent(in)   :: this
    class(lagrangian_fields), allocatable :: z
    allocate(z, source=coefficient_fields(spread(0.0_dp, 1, sum(this % size_of))))
  end function zero_coefficients

  ! The rows of the component of u at t: its entries and their weights
  subroutine reads_at(L, u, t, at, by)
    class(basis_lagrangian), intent(in)  :: L
    integer                , intent(in)  :: u
    real(dp)               , intent(in)  :: t
    integer , allocatable  , intent(out) :: at(:)
    real(dp), allocatable  , intent(out) :: by(:)
    integer :: ub, j
    if (L % declared(u) % support == ONCE) then
       at = [L % first(u)]
       by = [1.0_dp]
       return
    end if
    ub = base(L, u)
    by = L % basis % values(t, L % declared(u) % rate)
    at = [(L % first(ub) + j - 1, j = 1, L % size_of(ub))]
  end subroutine reads_at

  ! The value, the stationarity and the second partials in the
  ! coefficients at z
  subroutine system_coefficients(this, z, value, g, H)
    class(basis_lagrangian), intent(in)            :: this
    real(dp)               , intent(in)            :: z(:)
    real(dp)               , intent(out), optional :: value, g(:), H(:,:)
    real(dp), allocatable :: points(:), weights(:), q(:), nu(:), bu(:), bv(:)
    integer , allocatable :: au(:), av(:)
    type(expression) :: x
    real(dp) :: t, w, pu
    integer  :: k, m, u, v, n, a
    n = size(this % declared)
    if (present(value)) value = 0.0_dp
    if (present(g)) g = 0.0_dp
    if (present(H)) H = 0.0_dp
    ! each term on its own rule: exact where its integral closes, a
    ! term at an end on that end alone
    do m = 1, size(this % term)
       select case (this % term(m) % measured)
       case (OVER_MANIFOLD)
          points  = this % rule(m) % points
          weights = this % rule(m) % weights
       case (AT_END)
          points  = [this % t1]
          weights = [1.0_dp]
       case default
          points  = [this % t0]
          weights = [1.0_dp]
       end select
       do k = 1, size(points)
          t = points(k)
          w = weights(k)
          call tuple_at(t)
          if (present(value)) value = value + w * this % term(m) % integrand % value_on(q, nu)
          do u = 1, n
             call reads_at(this, u, t, au, bu)
             if (present(g)) then
                x  = this % partial(this % term(m) % integrand, u)
                pu = x % value_on(q, nu)
                g(au) = g(au) + w * pu * bu
             end if
             if (.not. present(H)) cycle
             do v = 1, n
                x = this % second_partial(this % term(m) % integrand, u, v)
                if (this % vanishes(x)) cycle
                call reads_at(this, v, t, av, bv)
                pu = x % value_on(q, nu)
                do a = 1, size(au)
                   H(au(a), av) = H(au(a), av) + w * pu * bu(a) * bv
                end do
             end do
          end do
       end do
    end do

  contains

    subroutine tuple_at(t)
      real(dp), intent(in) :: t
      integer :: u
      q  = [(0.0_dp, u = 1, this % domain % num_components())]
      nu = [(0.0_dp, u = 1, max(1, this % domain % num_designs()))]
      do u = 1, n
         call reads_at(this, u, t, au, bu)
         if (this % declared(u) % block == BLOCK_DESIGN) then
            nu(this % declared(u) % field) = sum(bu * z(au))
         else
            q(this % slot(u)) = sum(bu * z(au))
         end if
      end do
    end subroutine tuple_at

  end subroutine system_coefficients

  real(dp) function value_coefficients(this, z)
    class(basis_lagrangian) , intent(in) :: this
    class(lagrangian_fields), intent(in) :: z
    select type (z)
    type is (coefficient_fields)
       call this % system(z % c, value=value_coefficients)
    end select
  end function value_coefficients

  function stationarity_coefficients(this, z) result(g)
    class(basis_lagrangian) , intent(in)    :: this
    class(lagrangian_fields), intent(in)    :: z
    class(lagrangian_residual), allocatable :: g
    type(coefficient_residual) :: r
    select type (z)
    type is (coefficient_fields)
       allocate(r % g(size(z % c)))
       call this % system(z % c, g=r % g)
    end select
    allocate(g, source=r)
  end function stationarity_coefficients

  subroutine operator_coefficients_basis(this, fields, scalars, rate, value, design)
    class(basis_lagrangian), intent(in)  :: this
    integer, allocatable   , intent(out) :: fields(:), scalars(:)
    real(dp), allocatable  , intent(out) :: rate(:,:), value(:,:), design(:,:)
    error stop 'sketch_galerkin: the step reads the second partials in the basis through system'
  end subroutine operator_coefficients_basis

  ! The continuous field of the declared unknown u on the manifold
  function field_of(this, z, u) result(f)
    class(basis_lagrangian) , intent(in) :: this
    type(coefficient_fields), intent(in) :: z
    integer                 , intent(in) :: u
    type(continuous_field)               :: f
    if (this % declared(u) % support == ONCE) then
       f = continuous_field(this % manifold, [z % c(this % first(u))])
       return
    end if
    f = this % basis % field(z % c(this % first(u):this % first(u) + this % size_of(u) - 1), this % manifold)
  end function field_of

  real(dp) function number_of(this, z, u)
    class(basis_lagrangian) , intent(in) :: this
    type(coefficient_fields), intent(in) :: z
    integer                 , intent(in) :: u
    number_of = z % c(this % first(u))
  end function number_of

  ! The discrete sibling on n points, with the leading part handed down
  function discretize_basis(this, n, grouping, scheme) result(image)
    class(basis_lagrangian)   , intent(in)  :: this
    integer                   , intent(in)  :: n, grouping
    class(family)             , intent(in)  :: scheme
    class(discrete_lagrangian), allocatable :: image
    type(discrete_manifold) :: on
    logical, allocatable    :: pair(:,:,:)
    integer :: m, u, v
    on = this % manifold % discretize(time=points(n))
    allocate(image, source=scheme_lagrangian_of(this, on, grouping, scheme))
    allocate(pair(size(this % term), size(this % declared), size(this % declared)))
    do m = 1, size(this % term)
       do u = 1, size(this % declared)
          do v = 1, size(this % declared)
             pair(m, u, v) = this % leading(m, u, v)
          end do
       end do
    end do
    image % leading_pair = pair
  end function discretize_basis

  ! The fields sampled on the points of the discrete sibling, the
  ! multipliers of its scheme laws, which the continuous sibling does
  ! not hold, left at zero
  function restricted(this, z, L_h) result(s)
    class(basis_lagrangian) , intent(in) :: this
    type(coefficient_fields), intent(in) :: z
    type(scheme_lagrangian) , intent(in) :: L_h
    class(lagrangian_fields), allocatable :: s
    real(dp), allocatable :: x(:), by(:)
    integer , allocatable :: at(:)
    integer :: u, k
    allocate(x(L_h % nx), source=0.0_dp)
    do u = 1, size(L_h % declared)
       do k = 0, L_h % n - 1
          if (L_h % entry(u, k) == 0) cycle
          call reads_at(this, u, L_h % t(k), at, by)
          x(L_h % entry(u, k)) = sum(by * z % c(at))
       end do
    end do
    allocate(s, source=vector_fields(x))
  end function restricted

  ! The prolongation: the values of a discrete field at the points of
  ! the discrete sibling to a continuous field in the manifold's basis,
  ! c the coefficients that the values fix in the discrete inner product
  ! (trapezoid weights), and each number as it stands. When the points
  ! are no more than the functions of the basis, the values fix c
  ! exactly and the restriction after the prolongation is the identity.
  function prolonged(this, x, L_h) result(z)
    class(basis_lagrangian), intent(in) :: this
    real(dp)               , intent(in) :: x(:)
    type(scheme_lagrangian), intent(in) :: L_h
    class(lagrangian_fields), allocatable :: z
    real(dp), allocatable :: c(:), A(:,:), b(:), w(:), work(:)
    integer :: u, k, m, nb, info
    allocate(c(sum(this % size_of)), source=0.0_dp)
    nb = this % basis % count()
    m  = L_h % n
    allocate(A(m, nb), b(m), w(m), work(64 * (m + nb)))
    ! the trapezoid weights of the points, uniform or not
    w = 0.5_dp * ([L_h % t(1:m - 1), L_h % t(m - 1)] - [L_h % t(0), L_h % t(0:m - 2)])
    do u = 1, size(this % declared)
       if (this % declared(u) % rate > 0) cycle
       if (this % declared(u) % support == ONCE) then
          c(this % first(u)) = x(L_h % entry(u, 0))
          cycle
       end if
       do k = 0, m - 1
          A(k + 1, :) = sqrt(w(k + 1)) * this % basis % values(L_h % t(k), 0)
          b(k + 1)    = sqrt(w(k + 1)) * x(L_h % entry(u, k))
       end do
       call dgels('N', m, nb, 1, A, m, b, m, work, size(work), info)
       c(this % first(u):this % first(u) + nb - 1) = b(1:nb)
    end do
    allocate(z, source=coefficient_fields(c))
  end function prolonged

  !-------------------------------------------------------------------!
  ! The Newton step in the coefficients
  !-------------------------------------------------------------------!

  function step_galerkin(this, L, z, g) result(dz)
    class(galerkin_minimizer) , intent(inout) :: this
    class(lagrangian)         , intent(in)    :: L
    class(lagrangian_fields)  , intent(in)    :: z
    class(lagrangian_residual), intent(in)    :: g
    class(lagrangian_fields)  , allocatable   :: dz
    real(dp), allocatable :: H(:,:), rhs(:)
    integer , allocatable :: pivot(:)
    integer :: n, info
    select type (L)
    class is (basis_lagrangian)
    select type (z)
    type is (coefficient_fields)
    select type (g)
    type is (coefficient_residual)
       n = size(z % c)
       allocate(H(n, n), pivot(n))
       call L % system(z % c, H=H)
       rhs = -g % g
       call dgesv(n, 1, H, n, pivot, rhs, n, info)
       if (info /= 0) error stop 'sketch_galerkin: the stationarity in the basis is singular'
       allocate(dz, source=coefficient_fields(rhs))
    end select
    end select
    end select
  end function step_galerkin

  ! The rung of L on n points: the discretization is the restriction of
  ! the Lagrangian, and the rung holds both siblings
  function basis_rung_of(L, n, grouping, scheme) result(r)
    type(basis_lagrangian), intent(in) :: L
    integer               , intent(in) :: n, grouping
    class(family)         , intent(in) :: scheme
    type(basis_rung) :: r
    allocate(r % continuous, source=L)
    r % discrete = L % discretize(n, grouping, scheme)
  end function basis_rung_of

  function rung_restriction(this, z) result(image)
    class(basis_rung)       , intent(in) :: this
    class(lagrangian_fields), intent(in) :: z
    class(lagrangian_fields), allocatable :: image
    select type (L => this % continuous)
    type is (basis_lagrangian)
    select type (L_h => this % discrete)
    type is (scheme_lagrangian)
    select type (z)
    type is (coefficient_fields)
       image = restricted(L, z, L_h)
    end select
    end select
    end select
  end function rung_restriction

  function rung_prolongation(this, z) result(image)
    class(basis_rung)       , intent(in) :: this
    class(lagrangian_fields), intent(in) :: z
    class(lagrangian_fields), allocatable :: image
    select type (L => this % continuous)
    type is (basis_lagrangian)
    select type (L_h => this % discrete)
    type is (scheme_lagrangian)
    select type (z)
    type is (vector_fields)
       image = prolonged(L, z % x, L_h)
    end select
    end select
    end select
  end function rung_prolongation

  real(dp) function rung_apart_coefficients(this, a, b)
    class(basis_rung)       , intent(in) :: this
    class(lagrangian_fields), intent(in) :: a, b
    rung_apart_coefficients = huge(1.0_dp)
    select type (a)
    type is (coefficient_fields)
    select type (b)
    type is (coefficient_fields)
       rung_apart_coefficients = maxval(abs(a % c - b % c))
    end select
    end select
  end function rung_apart_coefficients

end module sketch_galerkin
