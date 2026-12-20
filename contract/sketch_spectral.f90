!=====================================================================!
! A second implementation of the continuous sibling: the fields of an
! interval of time held as Chebyshev interpolants of degree m, so that
! the arithmetic is that of functions to the accuracy of the
! interpolant, and minimize is a sequence of Newton steps in function
! space, each a linear equation with varying coefficients:
!
!      stationarity in a field b   E_b = p_b - D p_(b,1) + D^2 p_(b,2)
!                                  (p_(b,o) = dl/d b^(o), the partial in
!                                  its rate of order o)
!      at the end                  p_(b,1) - D p_(b,2) + end terms
!                                  p_(b,2) + end terms of its rate
!      at the start                the same, of opposite sign, with the
!                                  start terms
!      stationarity in a number s  int p_s dt + the terms at the points
!
! A Newton step solves the linearized stationarity, read from the
! second partials of the expressions at the points, in the norm
! int E^2 dt + the rows at the ends and of the numbers squared; the
! residual of that norm vanishes as m grows, at the rate of the
! interpolant. No law needs a closed form: a nonlinear law, a rate of
! the second order and varying coefficients are the same step.
!
! The multiplier of the scheme law of the rate of order r of a field,
! in the discrete sibling, is the continuous momentum
!
!      pi_r = sum over o >= r of (-D)^(o - r) p_(b,o),
!
! which sampled supplies the discrete start of every unknown.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
module sketch_spectral

  use lagrangian_contract
  use operation_family    , only : family
  use operation_expression, only : expression
  use operation_manifold  , only : continuous_manifold, discrete_manifold, points
  use operation_field     , only : continuous_field, operator(+), operator(-), operator(*)
  use sketch_discrete     , only : scheme_lagrangian, scheme_lagrangian_of, vector_fields

  implicit none

  private
  public :: spectral_lagrangian, spectral_fields, spectral_residual, spectral_minimizer

  real(dp), parameter :: pi = 3.141592653589793238_dp

  type, extends(lagrangian_fields) :: spectral_fields
     real(dp), allocatable :: v(:,:)     ! v(0:m, u): field u at the points
     real(dp), allocatable :: s(:)       ! s(u): the numbers
   contains
     procedure :: combined => spectral_combined
  end type spectral_fields

  type, extends(lagrangian_residual) :: spectral_residual
     real(dp), allocatable :: interior(:,:), w(:), rows(:)
   contains
     procedure :: norm => spectral_norm
  end type spectral_residual

  type, extends(continuous_lagrangian) :: spectral_lagrangian
     real(dp) :: t0 = 0.0_dp, t1 = 1.0_dp
     integer  :: m = 32
     real(dp), allocatable :: t(:), D(:,:), w(:)
   contains
     procedure :: prepared
     procedure :: zero_fields     => zero_spectral
     procedure :: value           => value_spectral
     procedure :: stationarity    => stationarity_spectral
     procedure :: linear_operator => operator_spectral
     procedure :: discretize      => discretize_spectral
     procedure :: linearized
     procedure :: component_values
     procedure :: at
     procedure :: field
     procedure :: momentum
     procedure :: sampled_on
  end type spectral_lagrangian

  type, extends(continuous_minimizer) :: spectral_minimizer
   contains
     procedure :: step => step_spectral
  end type spectral_minimizer

contains

  function spectral_combined(this, c, other) result(sum)
    class(spectral_fields)  , intent(in)  :: this
    real(dp)                , intent(in)  :: c
    class(lagrangian_fields), intent(in)  :: other
    class(lagrangian_fields), allocatable :: sum
    select type (other)
    type is (spectral_fields)
       allocate(sum, source=spectral_fields(this % v + c * other % v, this % s + c * other % s))
    class default
       error stop 'sketch_spectral: continuous fields combine with continuous fields alone'
    end select
  end function spectral_combined

  real(dp) function spectral_norm(this)
    class(spectral_residual), intent(in) :: this
    integer :: u
    spectral_norm = sum(this % rows**2)
    do u = 1, size(this % interior, 2)
       spectral_norm = spectral_norm + sum(this % w * this % interior(:, u)**2)
    end do
    spectral_norm = sqrt(spectral_norm)
  end function spectral_norm

  !===================================================================!
  ! The points of degree m on [t0, t1], ascending; the derivative and
  ! the Clenshaw-Curtis weights there
  !===================================================================!

  subroutine prepared(this, m)
    class(spectral_lagrangian), intent(inout) :: this
    integer                   , intent(in)    :: m
    real(dp) :: x(0:m), c(0:m), theta(0:m), v(1:m - 1), half
    integer  :: i, j, k
    if (mod(m, 2) /= 0) error stop 'sketch_spectral: an even degree'
    this % m = m
    half = (this % t1 - this % t0) / 2
    theta = [(pi * j / m, j = 0, m)]
    x = cos(theta)
    this % t = this % t0 + (1.0_dp - x) * half
    c = 1.0_dp
    c(0) = 2.0_dp
    c(m) = 2.0_dp
    c = c * [((-1.0_dp)**j, j = 0, m)]
    allocate(this % D(0:m, 0:m))
    do i = 0, m
       do j = 0, m
          if (i /= j) this % D(i, j) = (c(i) / c(j)) / (x(i) - x(j))
       end do
    end do
    do i = 0, m
       this % D(i, i) = 0.0_dp
       this % D(i, i) = -sum(this % D(i, :))
    end do
    this % D = -this % D / half                    ! d/dt = -(1/half) d/dx
    allocate(this % w(0:m), source=0.0_dp)
    v = 1.0_dp
    this % w(0) = 1.0_dp / (m**2 - 1.0_dp)
    this % w(m) = this % w(0)
    do k = 1, m / 2 - 1
       v = v - 2.0_dp * cos(2.0_dp * k * theta(1:m - 1)) / (4.0_dp * k**2 - 1.0_dp)
    end do
    v = v - cos(m * theta(1:m - 1)) / (m**2 - 1.0_dp)
    this % w(1:m - 1) = 2.0_dp * v / m
    this % w = this % w * half
  end subroutine prepared

  ! The declared unknown of rate o of the field of u, or zero
  integer function of_rate(L, u, o) result(r)
    class(lagrangian), intent(in) :: L
    integer          , intent(in) :: u, o
    do r = 1, size(L % declared)
       if (L % declared(r) % block /= BLOCK_DESIGN .and. L % declared(r) % support /= ONCE .and. &
            & L % declared(r) % field == L % declared(u) % field .and. L % declared(r) % rate == o) return
    end do
    r = 0
  end function of_rate

  logical function is_field(L, u)
    class(lagrangian), intent(in) :: L
    integer          , intent(in) :: u
    is_field = L % declared(u) % support /= ONCE .and. L % declared(u) % rate == 0
  end function is_field

  function zero_spectral(this) result(z)
    class(spectral_lagrangian), intent(in) :: this
    class(lagrangian_fields), allocatable  :: z
    allocate(z, source=spectral_fields(spread(spread(0.0_dp, 1, this % m + 1), 2, size(this % declared)), &
         & spread(0.0_dp, 1, size(this % declared))))
  end function zero_spectral

  ! The values of the component of every declared unknown at the points
  function component_values(this, z) result(c)
    class(spectral_lagrangian), intent(in) :: this
    type(spectral_fields)     , intent(in) :: z
    real(dp), allocatable :: c(:,:)
    integer :: u, r
    allocate(c(0:this % m, size(this % declared)))
    do u = 1, size(this % declared)
       if (this % declared(u) % support == ONCE) then
          c(:, u) = z % s(u)
       else
          c(:, u) = z % v(:, of_rate(this, u, 0))
          do r = 1, this % declared(u) % rate
             c(:, u) = matmul(this % D, c(:, u))
          end do
       end if
    end do
  end function component_values

  subroutine tuple_of(L, c, j, q, nu)
    class(spectral_lagrangian), intent(in)  :: L
    real(dp)                  , intent(in)  :: c(0:, :)
    integer                   , intent(in)  :: j
    real(dp), allocatable     , intent(out) :: q(:), nu(:)
    integer :: u
    allocate(q(L % domain % num_components()), source=0.0_dp)
    allocate(nu(max(1, L % domain % num_designs())), source=0.0_dp)
    do u = 1, size(L % declared)
       if (L % declared(u) % block == BLOCK_DESIGN) then
          nu(L % declared(u) % field) = c(j, u)
       else
          q(L % slot(u)) = c(j, u)
       end if
    end do
  end subroutine tuple_of

  ! The value at t of the interpolant through values at the points
  real(dp) function interpolated(L, values, t) result(f)
    class(spectral_lagrangian), intent(in) :: L
    real(dp)                  , intent(in) :: values(0:)
    real(dp)                  , intent(in) :: t
    real(dp) :: a(0:L % m), x, b0, b1, b2
    integer  :: k
    a = coefficients(L % m, values)
    x = 1.0_dp - 2.0_dp * (t - L % t0) / (L % t1 - L % t0)
    b1 = 0.0_dp
    b2 = 0.0_dp
    do k = L % m, 1, -1
       b0 = a(k) + 2.0_dp * x * b1 - b2
       b2 = b1
       b1 = b0
    end do
    f = a(0) + x * b1 - b2
  end function interpolated

  ! The Chebyshev coefficients of the interpolant, the ends halved
  function coefficients(m, values) result(a)
    integer , intent(in) :: m
    real(dp), intent(in) :: values(0:)
    real(dp) :: a(0:m)
    integer  :: j, k
    real(dp) :: weight
    do k = 0, m
       a(k) = 0.0_dp
       do j = 0, m
          weight = 1.0_dp
          if (j == 0 .or. j == m) weight = 0.5_dp
          a(k) = a(k) + weight * values(j) * cos(pi * j * k / m)
       end do
       a(k) = 2.0_dp * a(k) / m
    end do
    a(0) = a(0) / 2
    a(m) = a(m) / 2
  end function coefficients

  ! The value at t of the component of the declared unknown u
  real(dp) function at(this, z, u, t)
    class(spectral_lagrangian), intent(in) :: this
    type(spectral_fields)     , intent(in) :: z
    integer                   , intent(in) :: u
    real(dp)                  , intent(in) :: t
    real(dp), allocatable :: c(:,:)
    if (this % declared(u) % support == ONCE) then
       at = z % s(u)
       return
    end if
    c  = this % component_values(z)
    at = interpolated(this, c(:, u), t)
  end function at

  ! The field of the declared unknown u on the manifold: the
  ! interpolant written as a continuous field by Clenshaw's recurrence
  function field(this, z, u) result(f)
    class(spectral_lagrangian), intent(in) :: this
    type(spectral_fields)     , intent(in) :: z
    integer                   , intent(in) :: u
    type(continuous_field)                 :: f
    type(continuous_field) :: t, x, b0, b1, b2
    real(dp), allocatable :: c(:,:)
    real(dp) :: a(0:this % m)
    integer  :: k
    if (this % declared(u) % support == ONCE) then
       f = continuous_field(this % manifold, [z % s(u)])
       return
    end if
    c = this % component_values(z)
    a = coefficients(this % m, c(:, u))
    t = this % manifold % coordinate('t')
    x = 1.0_dp - (2.0_dp / (this % t1 - this % t0)) * (t - this % t0)
    b1 = continuous_field(this % manifold, [0.0_dp])
    b2 = b1
    do k = this % m, 1, -1
       b0 = a(k) + (2.0_dp * x) * b1 - b2
       b2 = b1
       b1 = b0
    end do
    f = a(0) + x * b1 - b2
  end function field

  ! The partials of the terms over the manifold in every unknown at the
  ! points, p(j, u), and the second partials h(j, u, v)
  subroutine partials_at_points(L, c, p, h)
    class(spectral_lagrangian), intent(in)  :: L
    real(dp)                  , intent(in)  :: c(0:, :)
    real(dp), allocatable     , intent(out) :: p(:,:), h(:,:,:)
    real(dp), allocatable :: q(:), nu(:)
    type(expression) :: x
    integer :: j, k, u, v, n
    n = size(L % declared)
    allocate(p(0:L % m, n), h(0:L % m, n, n), source=0.0_dp)
    do k = 1, size(L % term)
       if (L % term(k) % measured /= OVER_MANIFOLD) cycle
       do u = 1, n
          x = L % partial(L % term(k) % integrand, u)
          do j = 0, L % m
             call tuple_of(L, c, j, q, nu)
             p(j, u) = p(j, u) + x % value_on(q, nu)
          end do
          do v = 1, n
             x = L % second_partial(L % term(k) % integrand, u, v)
             if (L % vanishes(x)) cycle
             do j = 0, L % m
                call tuple_of(L, c, j, q, nu)
                h(j, u, v) = h(j, u, v) + x % value_on(q, nu)
             end do
          end do
       end do
    end do
  end subroutine partials_at_points

  ! The partials, and second partials, of the terms measured at a point
  subroutine partials_at_point(L, c, j, measured, p, h)
    class(spectral_lagrangian), intent(in)  :: L
    real(dp)                  , intent(in)  :: c(0:, :)
    integer                   , intent(in)  :: j, measured
    real(dp), allocatable     , intent(out) :: p(:), h(:,:)
    real(dp), allocatable :: q(:), nu(:)
    type(expression) :: x
    integer :: k, u, v, n
    n = size(L % declared)
    allocate(p(n), h(n, n), source=0.0_dp)
    call tuple_of(L, c, j, q, nu)
    do k = 1, size(L % term)
       if (L % term(k) % measured /= measured) cycle
       do u = 1, n
          x = L % partial(L % term(k) % integrand, u)
          p(u) = p(u) + x % value_on(q, nu)
          do v = 1, n
             x = L % second_partial(L % term(k) % integrand, u, v)
             if (.not. L % vanishes(x)) h(u, v) = h(u, v) + x % value_on(q, nu)
          end do
       end do
    end do
  end subroutine partials_at_point

  !===================================================================!
  ! The stationarity at z and its linearization in the unknowns X, the
  ! values of each field at the points and the numbers:
  !
  !      rows      the interior of each field at each point, then
  !                the four rows at the ends of each field, then the
  !                row of each number
  !      jacobian  d rows / d X
  !===================================================================!

  subroutine linearized(this, z, interior, rows, jacobian, weight)
    class(spectral_lagrangian), intent(in)  :: this
    type(spectral_fields)     , intent(in)  :: z
    real(dp), allocatable     , intent(out) :: interior(:,:), rows(:)
    real(dp), allocatable     , intent(out), optional :: jacobian(:,:), weight(:)
    real(dp), allocatable :: c(:,:), p(:,:), h(:,:,:), ps(:), hs(:,:), pe(:), he(:,:), po(:), ho(:,:)
    real(dp), allocatable :: Cmap(:,:,:), dpart(:,:,:), dE(:,:), row(:), full(:), R(:,:)
    integer , allocatable :: fields(:), numbers(:), at(:)
    integer :: n, nm, nx, u, v, b, r1, r2, i, j, f, k, nrows, order, ni
    logical :: linear
    linear = present(jacobian)
    n  = size(this % declared)
    nm = this % m
    fields  = pack([(u, u = 1, n)], [(is_field(this, u), u = 1, n)])
    numbers = pack([(u, u = 1, n)], this % declared % support == ONCE)
    nx = size(fields) * (nm + 1) + size(numbers)
    c = this % component_values(z)
    call partials_at_points(this, c, p, h)
    call partials_at_point(this, c, 0, AT_START, ps, hs)
    call partials_at_point(this, c, nm, AT_END, pe, he)
    call partials_at_point(this, c, 0, ONCE, po, ho)

    ! the map from X to each component at the points
    if (linear) then
       allocate(Cmap(0:nm, nx, n), source=0.0_dp)
       do u = 1, n
          if (this % declared(u) % support == ONCE) then
             Cmap(:, size(fields) * (nm + 1) + findloc(numbers, u, dim=1), u) = 1.0_dp
          else
             f = findloc(fields, of_rate(this, u, 0), dim=1)
             at = [((f - 1) * (nm + 1) + j + 1, j = 0, nm)]
             Cmap(:, at, u) = identity(nm + 1)
             do r1 = 1, this % declared(u) % rate
                Cmap(:, at, u) = matmul(this % D, Cmap(:, at, u))
             end do
          end if
       end do
       ! the linearized partial of each unknown at the points
       allocate(dpart(0:nm, nx, n), source=0.0_dp)
       do u = 1, n
          do v = 1, n
             if (all(h(:, u, v) == 0.0_dp)) cycle
             do j = 0, nm
                dpart(j, :, u) = dpart(j, :, u) + h(j, u, v) * Cmap(j, :, v)
             end do
          end do
       end do
    end if

    ! the interior is collocated at the ni = m + 1 - order points of the
    ! first kind, order the order of the system, so that the rows at the
    ! ends and of the numbers complete a square system (Driscoll-Hale)
    order = maxval(pack(this % declared % rate, this % declared % support /= ONCE))
    ni    = nm + 1 - order
    R     = resampling(nm, ni)
    nrows = 4 * size(fields) + size(numbers)
    allocate(interior(0:ni - 1, size(fields)), rows(nrows), source=0.0_dp)
    if (linear) allocate(jacobian(size(fields) * ni + nrows, nx), weight(size(fields) * ni + nrows), &
         & source=0.0_dp)
    k = 0
    do i = 1, size(fields)
       b  = fields(i)
       r1 = of_rate(this, b, 1)
       r2 = of_rate(this, b, 2)
       ! inside: p_b - D p_(b,1) + D^2 p_(b,2)
       full = p(:, b)
       if (r1 > 0) full = full - matmul(this % D, p(:, r1))
       if (r2 > 0) full = full + matmul(this % D, matmul(this % D, p(:, r2)))
       interior(:, i) = matmul(R, full)
       if (linear) then
          dE = dpart(:, :, b)
          if (r1 > 0) dE = dE - matmul(this % D, dpart(:, :, r1))
          if (r2 > 0) dE = dE + matmul(this % D, matmul(this % D, dpart(:, :, r2)))
          jacobian((i - 1) * ni + 1:i * ni, :) = matmul(R, dE)
          weight((i - 1) * ni + 1:i * ni) = sqrt((this % t1 - this % t0) / ni)
       end if
       ! the rows at the ends: the value, then the rate, at the end and
       ! at the start
       call end_rows(nm, 1.0_dp, pe, he, 1)
       call end_rows(0, -1.0_dp, ps, hs, 2)
    end do
    do i = 1, size(numbers)
       u = numbers(i)
       k = k + 1
       rows(k) = sum(this % w * p(:, u)) + ps(u) + pe(u) + po(u)
       if (linear) then
          row = matmul(this % w, dpart(:, :, u))
          do v = 1, n
             row = row + hs(u, v) * Cmap(0, :, v) + he(u, v) * Cmap(nm, :, v) + ho(u, v) * Cmap(0, :, v)
          end do
          jacobian(size(fields) * ni + k, :) = row
          weight(size(fields) * ni + k) = 1.0_dp
       end if
    end do

  contains

    subroutine end_rows(j, sign, pt, ht, which)
      integer , intent(in) :: j, which
      real(dp), intent(in) :: sign, pt(:), ht(:,:)
      real(dp), allocatable :: dvalue(:), drate(:)
      real(dp) :: value, rate, Dp2(0:nm)
      integer  :: v
      value = 0.0_dp
      rate  = 0.0_dp
      allocate(dvalue(nx), drate(nx), source=0.0_dp)
      if (r1 > 0) value = value + p(j, r1)
      if (r2 > 0) then
         Dp2 = matmul(this % D, p(:, r2))
         value = value - Dp2(j)
         rate  = rate + p(j, r2)
      end if
      value = sign * value + pt(b)
      if (r1 > 0) rate = sign * rate + pt(r1)
      if (r1 == 0) rate = 0.0_dp
      if (linear) then
         if (r1 > 0) dvalue = dvalue + dpart(j, :, r1)
         if (r2 > 0) then
            dvalue = dvalue - matmul(this % D(j, :), dpart(:, :, r2))
            drate  = drate + dpart(j, :, r2)
         end if
         dvalue = sign * dvalue
         drate  = sign * drate
         do v = 1, n
            dvalue = dvalue + ht(b, v) * Cmap(j, :, v)
            if (r1 > 0) drate = drate + ht(r1, v) * Cmap(j, :, v)
         end do
      end if
      k = k + 1
      rows(k) = value
      if (linear) then
         jacobian(size(fields) * ni + k, :) = dvalue
         weight(size(fields) * ni + k) = 1.0_dp
      end if
      k = k + 1
      rows(k) = rate
      if (linear) then
         jacobian(size(fields) * ni + k, :) = drate
         weight(size(fields) * ni + k) = 1.0_dp
      end if
    end subroutine end_rows

    function identity(n) result(I)
      integer, intent(in) :: n
      real(dp) :: I(n, n)
      integer :: k
      I = 0.0_dp
      do k = 1, n
         I(k, k) = 1.0_dp
      end do
    end function identity

  end subroutine linearized

  ! The barycentric interpolation from the m + 1 points of the second
  ! kind to the ni points of the first kind, both ascending in time
  function resampling(m, ni) result(R)
    integer, intent(in) :: m, ni
    real(dp) :: R(ni, 0:m)
    real(dp) :: x(0:m), w(0:m), y, s
    integer  :: i, j
    x = [(cos(pi * j / m), j = 0, m)]
    w = [((-1.0_dp)**j, j = 0, m)]
    w(0) = w(0) / 2
    w(m) = w(m) / 2
    do i = 1, ni
       y = cos((2 * i - 1) * pi / (2 * ni))
       if (any(abs(y - x) < 1.0e-15_dp)) then
          R(i, :) = merge(1.0_dp, 0.0_dp, abs(y - x) < 1.0e-15_dp)
          cycle
       end if
       R(i, :) = w / (y - x)
       s = sum(R(i, :))
       R(i, :) = R(i, :) / s
    end do
  end function resampling

  function stationarity_spectral(this, z) result(g)
    class(spectral_lagrangian), intent(in) :: this
    class(lagrangian_fields)  , intent(in) :: z
    class(lagrangian_residual), allocatable :: g
    type(spectral_residual) :: r
    select type (z)
    type is (spectral_fields)
       call this % linearized(z, r % interior, r % rows)
       r % w = spread((this % t1 - this % t0) / size(r % interior, 1), 1, size(r % interior, 1))
    end select
    allocate(g, source=r)
  end function stationarity_spectral

  real(dp) function value_spectral(this, z)
    class(spectral_lagrangian), intent(in) :: this
    class(lagrangian_fields)  , intent(in) :: z
    real(dp), allocatable :: c(:,:), q(:), nu(:)
    integer :: k, j
    value_spectral = 0.0_dp
    select type (z)
    type is (spectral_fields)
       c = this % component_values(z)
       do k = 1, size(this % term)
          select case (this % term(k) % measured)
          case (OVER_MANIFOLD)
             do j = 0, this % m
                call tuple_of(this, c, j, q, nu)
                value_spectral = value_spectral + this % w(j) * this % term(k) % integrand % value_on(q, nu)
             end do
          case (AT_START, ONCE)
             call tuple_of(this, c, 0, q, nu)
             value_spectral = value_spectral + this % term(k) % integrand % value_on(q, nu)
          case (AT_END)
             call tuple_of(this, c, this % m, q, nu)
             value_spectral = value_spectral + this % term(k) % integrand % value_on(q, nu)
          end select
       end do
    end select
  end function value_spectral

  subroutine operator_spectral(this, fields, scalars, rate, value, design)
    class(spectral_lagrangian), intent(in)  :: this
    integer, allocatable      , intent(out) :: fields(:), scalars(:)
    real(dp), allocatable     , intent(out) :: rate(:,:), value(:,:), design(:,:)
    error stop 'sketch_spectral: the coefficients vary; the step reads them through linearized'
  end subroutine operator_spectral

  ! The discrete sibling on n points, with the leading part handed down
  function discretize_spectral(this, n, grouping, scheme) result(image)
    class(spectral_lagrangian), intent(in)  :: this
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
  end function discretize_spectral

  ! The momentum of the rate of order r of the field of u at the points:
  ! sum over o >= r of (-D)^(o - r) p_(b,o)
  function momentum(this, z, u) result(pi_r)
    class(spectral_lagrangian), intent(in) :: this
    type(spectral_fields)     , intent(in) :: z
    integer                   , intent(in) :: u
    real(dp), allocatable :: pi_r(:)
    real(dp), allocatable :: c(:,:), p(:,:), h(:,:,:), term(:)
    integer :: o, ro, i
    c = this % component_values(z)
    call partials_at_points(this, c, p, h)
    allocate(pi_r(0:this % m), source=0.0_dp)
    do o = this % declared(u) % rate, 2
       ro = of_rate(this, u, o)
       if (ro == 0) cycle
       term = p(:, ro)
       do i = 1, o - this % declared(u) % rate
          term = -matmul(this % D, term)
       end do
       pi_r = pi_r + term
    end do
  end function momentum

  ! The continuous fields sampled on the points of the discrete sibling:
  ! each unknown its field's value, each scheme multiplier its momentum
  function sampled_on(this, z, L_h) result(s)
    class(spectral_lagrangian), intent(in) :: this
    type(spectral_fields)     , intent(in) :: z
    type(scheme_lagrangian)   , intent(in) :: L_h
    class(lagrangian_fields), allocatable  :: s
    real(dp), allocatable :: x(:), c(:,:), pi_r(:)
    integer :: u, k
    allocate(x(L_h % nx), source=0.0_dp)
    c = this % component_values(z)
    do u = 1, size(L_h % declared)
       if (L_h % declared(u) % support == ONCE) then
          x(L_h % entry(u, 0)) = z % s(u)
          cycle
       end if
       do k = 0, L_h % n - 1
          if (L_h % entry(u, k) > 0) x(L_h % entry(u, k)) = interpolated(this, c(:, u), L_h % t(k))
       end do
       if (L_h % declared(u) % rate >= 1 .and. L_h % grouping == RATES_EXPLICIT) then
          pi_r = this % momentum(z, u)
          do k = 1, L_h % n - 1
             x(L_h % scheme(u, k)) = interpolated(this, pi_r, L_h % t(k))
          end do
       end if
    end do
    allocate(s, source=vector_fields(x))
  end function sampled_on

  !===================================================================!
  ! The Newton step in function space: the linearized stationarity
  ! solved in the norm of the interpolants
  !===================================================================!

  function step_spectral(this, L, z, g) result(dz)
    class(spectral_minimizer) , intent(inout) :: this
    class(lagrangian)         , intent(in)    :: L
    class(lagrangian_fields)  , intent(in)    :: z
    class(lagrangian_residual), intent(in)    :: g
    class(lagrangian_fields)  , allocatable   :: dz
    real(dp), allocatable :: interior(:,:), rows(:), J(:,:), weight(:), rhs(:,:), work(:)
    type(spectral_fields) :: step
    integer :: nr, nx, i, info, nf, f, u
    select type (L)
    class is (spectral_lagrangian)
    select type (z)
    type is (spectral_fields)
       call L % linearized(z, interior, rows, J, weight)
       nr = size(J, 1)
       nx = size(J, 2)
       allocate(rhs(max(nr, nx), 1), source=0.0_dp)
       rhs(1:nr, 1) = -weight * [reshape(interior, [size(interior)]), rows]
       do i = 1, nr
          J(i, :) = weight(i) * J(i, :)
       end do
       allocate(work(64 * (nr + nx)))
       call dgels('N', nr, nx, 1, J, nr, rhs, max(nr, nx), work, size(work), info)
       if (info /= 0) error stop 'sketch_spectral: the linearized stationarity does not determine the step'
       step = spectral_fields(0.0_dp * z % v, 0.0_dp * z % s)
       nf = 0
       do u = 1, size(L % declared)
          if (.not. is_field(L, u)) cycle
          nf = nf + 1
          step % v(:, u) = rhs((nf - 1) * (L % m + 1) + 1:nf * (L % m + 1), 1)
       end do
       f = nf * (L % m + 1)
       do u = 1, size(L % declared)
          if (L % declared(u) % support /= ONCE) cycle
          f = f + 1
          step % s(u) = rhs(f, 1)
       end do
       allocate(dz, source=step)
    end select
    end select
  end function step_spectral

end module sketch_spectral
