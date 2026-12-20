!=====================================================================!
! A first implementation of the continuous sibling, enough for a test:
! a Lagrangian over an interval of time whose second partials are
! constants (linear laws, quadratic objective) and whose rates are of
! the first order. Its fields are closed forms, sums of exponentials,
! and minimize returns them as continuous fields on the manifold.
!
!      stationarity in a field u   E_u = dl/du - D_t dl/du_t   (interior)
!                                  - dl/du_t + terms at the start
!                                  + dl/du_t + terms at the end
!      stationarity in a number s  int dl/ds dt + terms at the ends
!
! The Newton step solves the interior in closed form,
!
!      A1 dy_t + A0 dy + B ds = -E,  A1 = d2l/du dv_t - d2l/du_t dv,
!      A0 = d2l/du dv,  B = d2l/du ds,
!
! by the eigenvalues of M = -A1^(-1) A0 and a particular solution of
! each exponential of E, and the rows at the ends and of the numbers
! by superposition. A rate of the second order, a resonant forcing or
! second partials that read the unknowns are left to the agent: a
! sequence of functions on a basis.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
module sketch_continuous

  use lagrangian_contract
  use operation_family    , only : family
  use operation_expression, only : expression
  use operation_manifold  , only : continuous_manifold, discrete_manifold, points
  use sketch_discrete     , only : scheme_lagrangian_of
  use operation_field     , only : continuous_field, exp, operator(+), operator(*)

  implicit none

  private
  public :: exponential_sum, closed_form_lagrangian, closed_form_fields, closed_form_residual, closed_form_minimizer

  ! A function of time: sum_i c(i) exp(r(i) t)
  type :: exponential_sum
     real(dp), allocatable :: c(:), r(:)
   contains
     procedure :: at        => sum_at
     procedure :: rate_of   => sum_rate
     procedure :: integral  => sum_integral
     procedure :: plus      => sum_plus
     procedure :: scaled    => sum_scaled
  end type exponential_sum

  ! The fields: a closed form per declared field, a number per number
  type, extends(lagrangian_fields) :: closed_form_fields
     type(exponential_sum), allocatable :: f(:)
     real(dp)             , allocatable :: s(:)
   contains
     procedure :: combined => fields_combined_closed
     procedure :: field    => as_field
  end type closed_form_fields

  ! The residual: the interior of each field, its value at the ends,
  ! and the stationarity in each number
  type, extends(lagrangian_residual) :: closed_form_residual
     type(exponential_sum), allocatable :: interior(:)
     real(dp)             , allocatable :: start(:), end(:), number(:)
     real(dp) :: t0 = 0.0_dp, t1 = 0.0_dp
   contains
     procedure :: norm => residual_norm_closed
     procedure :: rows => residual_rows
  end type closed_form_residual

  type, extends(continuous_lagrangian) :: closed_form_lagrangian
     real(dp) :: t0 = 0.0_dp, t1 = 0.0_dp
   contains
     procedure :: zero_fields     => zero_closed
     procedure :: value           => value_closed
     procedure :: stationarity    => stationarity_closed
     procedure :: linear_operator => operator_closed
     procedure :: discretize      => discretize_closed
     procedure :: component       => component_closed
     procedure :: tuple           => tuple_closed
  end type closed_form_lagrangian

  type, extends(continuous_minimizer) :: closed_form_minimizer
   contains
     procedure :: step => step_closed
  end type closed_form_minimizer

  real(dp), parameter :: SAME = 1.0e-12_dp

contains

  !-------------------------------------------------------------------!
  ! The closed forms
  !-------------------------------------------------------------------!

  pure real(dp) function sum_at(this, t)
    class(exponential_sum), intent(in) :: this
    real(dp)              , intent(in) :: t
    sum_at = 0.0_dp
    if (allocated(this % c)) sum_at = sum(this % c * exp(this % r * t))
  end function sum_at

  function sum_rate(this) result(d)
    class(exponential_sum), intent(in) :: this
    type(exponential_sum)              :: d
    d % c = this % c * this % r
    d % r = this % r
  end function sum_rate

  pure real(dp) function sum_integral(this, t0, t1)
    class(exponential_sum), intent(in) :: this
    real(dp)              , intent(in) :: t0, t1
    integer :: i
    sum_integral = 0.0_dp
    do i = 1, size(this % c)
       if (abs(this % r(i)) <= SAME) then
          sum_integral = sum_integral + this % c(i) * (t1 - t0)
       else
          sum_integral = sum_integral + this % c(i) * (exp(this % r(i) * t1) - exp(this % r(i) * t0)) / this % r(i)
       end if
    end do
  end function sum_integral

  ! this + a other, the exponentials of one rate joined
  function sum_plus(this, a, other) result(s)
    class(exponential_sum), intent(in) :: this
    real(dp)              , intent(in) :: a
    type(exponential_sum) , intent(in) :: other
    type(exponential_sum)              :: s
    integer :: i, j
    s % c = this % c
    s % r = this % r
    do i = 1, size(other % c)
       j = 0
       if (size(s % r) > 0) j = findloc(abs(s % r - other % r(i)) <= SAME * max(1.0_dp, abs(other % r(i))), &
            & .true., dim=1)
       if (j > 0) then
          s % c(j) = s % c(j) + a * other % c(i)
       else
          s % c = [s % c, a * other % c(i)]
          s % r = [s % r, other % r(i)]
       end if
    end do
  end function sum_plus

  function sum_scaled(this, a) result(s)
    class(exponential_sum), intent(in) :: this
    real(dp)              , intent(in) :: a
    type(exponential_sum)              :: s
    s % c = a * this % c
    s % r = this % r
  end function sum_scaled

  function constant_sum(a) result(s)
    real(dp), intent(in) :: a
    type(exponential_sum) :: s
    s % c = [a]
    s % r = [0.0_dp]
  end function constant_sum

  function empty_sum() result(s)
    type(exponential_sum) :: s
    allocate(s % c(0), s % r(0))
  end function empty_sum

  !-------------------------------------------------------------------!
  ! The fields
  !-------------------------------------------------------------------!

  function fields_combined_closed(this, c, other) result(sum)
    class(closed_form_fields), intent(in)  :: this
    real(dp)                 , intent(in)  :: c
    class(lagrangian_fields) , intent(in)  :: other
    class(lagrangian_fields) , allocatable :: sum
    type(closed_form_fields) :: s
    integer :: i
    select type (other)
    type is (closed_form_fields)
       s = this
       do i = 1, size(s % f)
          s % f(i) = this % f(i) % plus(c, other % f(i))
       end do
       s % s = this % s + c * other % s
    class default
       error stop 'sketch_continuous: continuous fields combine with continuous fields alone'
    end select
    allocate(sum, source=s)
  end function fields_combined_closed

  ! The field of the declared unknown u on the manifold: the closed form
  ! written as a continuous field, sum_i c_i exp(r_i t)
  function as_field(this, u, manifold) result(field)
    class(closed_form_fields) , intent(in) :: this
    integer                   , intent(in) :: u
    type(continuous_manifold) , intent(in) :: manifold
    type(continuous_field)                 :: field
    type(continuous_field) :: t
    integer :: i
    t = manifold % coordinate('t')
    field = continuous_field(manifold, [this % s(u)])
    if (.not. allocated(this % f(u) % c)) return
    do i = 1, size(this % f(u) % c)
       field = field + this % f(u) % c(i) * exp(this % f(u) % r(i) * t)
    end do
  end function as_field

  !-------------------------------------------------------------------!
  ! The Lagrangian
  !-------------------------------------------------------------------!

  function zero_closed(this) result(z)
    class(closed_form_lagrangian), intent(in) :: this
    class(lagrangian_fields), allocatable     :: z
    type(closed_form_fields) :: f
    integer :: u
    allocate(f % f(size(this % declared)))
    do u = 1, size(this % declared)
       f % f(u) = empty_sum()
    end do
    allocate(f % s(size(this % declared)), source=0.0_dp)
    allocate(z, source=f)
  end function zero_closed

  ! The value of the component of u at t: a field, its rate, or a number
  real(dp) function component_closed(this, z, u, t) result(v)
    class(closed_form_lagrangian), intent(in) :: this
    type(closed_form_fields)     , intent(in) :: z
    integer                      , intent(in) :: u
    real(dp)                     , intent(in) :: t
    type(exponential_sum) :: f
    integer :: b
    associate(d => this % declared(u))
      if (d % support == ONCE) then
         v = z % s(u)
      else
         b = base_of(this, u)
         f = z % f(b)
         if (d % rate == 1) f = f % rate_of()
         v = f % at(t)
      end if
    end associate
  end function component_closed

  ! The tuple and the design of a point at t
  subroutine tuple_closed(this, z, t, q, nu)
    class(closed_form_lagrangian), intent(in)  :: this
    type(closed_form_fields)     , intent(in)  :: z
    real(dp)                     , intent(in)  :: t
    real(dp), allocatable        , intent(out) :: q(:), nu(:)
    integer :: u
    allocate(q(this % domain % num_components()), source=0.0_dp)
    allocate(nu(max(1, this % domain % num_designs())), source=0.0_dp)
    do u = 1, size(this % declared)
       if (this % declared(u) % block == BLOCK_DESIGN) then
          nu(this % declared(u) % field) = z % s(u)
       else
          q(this % slot(u)) = this % component(z, u, t)
       end if
    end do
  end subroutine tuple_closed

  ! The declared unknown of rate zero of u's field
  integer function base_of(L, u) result(b)
    class(lagrangian), intent(in) :: L
    integer          , intent(in) :: u
    do b = 1, size(L % declared)
       if (L % declared(b) % block /= BLOCK_DESIGN .and. L % declared(b) % field == L % declared(u) % field &
            & .and. L % declared(b) % rate == 0) return
    end do
    error stop 'sketch_continuous: a rate is declared without its field'
  end function base_of

  ! The declared unknown of the rate of order one of field b, or zero
  integer function rate_of_base(L, b) result(r)
    class(lagrangian), intent(in) :: L
    integer          , intent(in) :: b
    do r = 1, size(L % declared)
       if (L % declared(r) % block /= BLOCK_DESIGN .and. L % declared(r) % field == L % declared(b) % field &
            & .and. L % declared(r) % rate == 1) return
    end do
    r = 0
  end function rate_of_base

  ! The value: the integral of the terms over the manifold, at its ends
  ! and once, by the trapezoid rule on a fine grid of the closed forms
  real(dp) function value_closed(this, z)
    class(closed_form_lagrangian), intent(in) :: this
    class(lagrangian_fields)     , intent(in) :: z
    real(dp), allocatable :: q(:), nu(:)
    integer, parameter :: n = 4000
    integer :: k, j
    real(dp) :: t, w
    value_closed = 0.0_dp
    select type (z)
    type is (closed_form_fields)
       do k = 1, size(this % term)
          select case (this % term(k) % measured)
          case (OVER_MANIFOLD)
             do j = 0, n
                t = this % t0 + (this % t1 - this % t0) * j / n
                w = (this % t1 - this % t0) / n
                if (j == 0 .or. j == n) w = w / 2
                call this % tuple(z, t, q, nu)
                value_closed = value_closed + w * this % term(k) % integrand % value_on(q, nu)
             end do
          case (AT_START, ONCE)
             call this % tuple(z, this % t0, q, nu)
             value_closed = value_closed + this % term(k) % integrand % value_on(q, nu)
          case (AT_END)
             call this % tuple(z, this % t1, q, nu)
             value_closed = value_closed + this % term(k) % integrand % value_on(q, nu)
          end select
       end do
    end select
  end function value_closed

  ! The second partials of the terms over the manifold: constants
  function constant_partials(this) result(h)
    class(closed_form_lagrangian), intent(in) :: this
    real(dp), allocatable :: h(:,:)
    type(expression) :: x
    real(dp), allocatable :: q(:), nu(:)
    integer :: k, u, v, n
    n = size(this % declared)
    allocate(h(n, n), source=0.0_dp)
    allocate(q(this % domain % num_components()), source=0.0_dp)
    allocate(nu(max(1, this % domain % num_designs())), source=0.0_dp)
    do k = 1, size(this % term)
       if (this % term(k) % measured /= OVER_MANIFOLD) cycle
       do u = 1, n
          do v = 1, n
             x = this % second_partial(this % term(k) % integrand, u, v)
             if (this % vanishes(x)) cycle
             if (.not. this % constant_in_unknowns(x)) then
                error stop 'sketch_continuous: a second partial reads the unknowns; the closed form is for &
                     &linear laws and a quadratic objective, and a sequence of functions is the agent''s work'
             end if
             h(u, v) = h(u, v) + x % value_on(q, nu)
          end do
       end do
    end do
  end function constant_partials

  ! The partial of the terms over the manifold in u as a closed form:
  ! its value at zero plus the constant second partials times the
  ! components of z
  function partial_closed(this, z, u, h) result(p)
    class(closed_form_lagrangian), intent(in) :: this
    type(closed_form_fields)     , intent(in) :: z
    integer                      , intent(in) :: u
    real(dp)                     , intent(in) :: h(:,:)
    type(exponential_sum)                     :: p
    real(dp), allocatable :: q(:), nu(:)
    type(exponential_sum) :: f
    type(expression) :: x
    integer :: k, v
    allocate(q(this % domain % num_components()), source=0.0_dp)
    allocate(nu(max(1, this % domain % num_designs())), source=0.0_dp)
    p = constant_sum(0.0_dp)
    do k = 1, size(this % term)
       if (this % term(k) % measured /= OVER_MANIFOLD) cycle
       x = this % partial(this % term(k) % integrand, u)
       p = p % plus(1.0_dp, constant_sum(x % value_on(q, nu)))
    end do
    do v = 1, size(this % declared)
       if (h(u, v) == 0.0_dp) cycle
       if (this % declared(v) % support == ONCE) then
          p = p % plus(h(u, v), constant_sum(z % s(v)))
       else
          f = z % f(base_of(this, v))
          if (this % declared(v) % rate == 1) f = f % rate_of()
          p = p % plus(h(u, v), f)
       end if
    end do
  end function partial_closed

  ! The partials of the terms at the start, the end or once in u at z
  real(dp) function point_partials(this, z, u, measured, t) result(p)
    class(closed_form_lagrangian), intent(in) :: this
    type(closed_form_fields)     , intent(in) :: z
    integer                      , intent(in) :: u, measured
    real(dp)                     , intent(in) :: t
    real(dp), allocatable :: q(:), nu(:)
    type(expression) :: x
    integer :: k
    p = 0.0_dp
    call this % tuple(z, t, q, nu)
    do k = 1, size(this % term)
       if (this % term(k) % measured /= measured) cycle
       x = this % partial(this % term(k) % integrand, u)
       p = p + x % value_on(q, nu)
    end do
  end function point_partials

  function stationarity_closed(this, z) result(g)
    class(closed_form_lagrangian), intent(in) :: this
    class(lagrangian_fields)     , intent(in) :: z
    class(lagrangian_residual), allocatable   :: g
    type(closed_form_residual) :: r
    type(exponential_sum)      :: p0, p1
    real(dp), allocatable :: h(:,:)
    integer :: u, n, ur
    n = size(this % declared)
    h = constant_partials(this)
    allocate(r % interior(n), r % start(n), r % end(n), r % number(n))
    r % start = 0.0_dp
    r % end = 0.0_dp
    r % number = 0.0_dp
    r % t0 = this % t0
    r % t1 = this % t1
    select type (z)
    type is (closed_form_fields)
       do u = 1, n
          r % interior(u) = empty_sum()
          associate(d => this % declared(u))
            if (d % support == ONCE) then
               ! a number: the integral of its partial and the terms at the points
               p0 = partial_closed(this, z, u, h)
               r % number(u) = p0 % integral(this % t0, this % t1) + point_partials(this, z, u, AT_START, this % t0) &
                    & + point_partials(this, z, u, AT_END, this % t1) + point_partials(this, z, u, ONCE, this % t0)
            else if (d % rate == 0) then
               ! a field: the Euler-Lagrange operator inside, the ends
               p0 = partial_closed(this, z, u, h)
               ur = rate_of_base(this, u)
               if (ur > 0) then
                  p1 = partial_closed(this, z, ur, h)
               else
                  p1 = constant_sum(0.0_dp)
               end if
               r % interior(u) = p0 % plus(-1.0_dp, p1 % rate_of())
               r % start(u) = -p1 % at(this % t0) + point_partials(this, z, u, AT_START, this % t0)
               r % end(u)   =  p1 % at(this % t1) + point_partials(this, z, u, AT_END, this % t1)
            end if
          end associate
       end do
    end select
    allocate(g, source=r)
  end function stationarity_closed

  real(dp) function residual_norm_closed(this)
    class(closed_form_residual), intent(in) :: this
    type(exponential_sum) :: sq
    integer :: u, i, j
    residual_norm_closed = sum(this % start**2) + sum(this % end**2) + sum(this % number**2)
    do u = 1, size(this % interior)
       if (.not. allocated(this % interior(u) % c)) cycle
       sq = empty_sum()
       do i = 1, size(this % interior(u) % c)
          do j = 1, size(this % interior(u) % c)
             sq = sq % plus(this % interior(u) % c(i) * this % interior(u) % c(j), &
                  & exponential_sum([1.0_dp], [this % interior(u) % r(i) + this % interior(u) % r(j)]))
          end do
       end do
       residual_norm_closed = residual_norm_closed + abs(sq % integral(this % t0, this % t1))
    end do
    residual_norm_closed = sqrt(residual_norm_closed)
  end function residual_norm_closed

  ! The rows at the ends and of the numbers, in one vector
  function residual_rows(this) result(rows)
    class(closed_form_residual), intent(in) :: this
    real(dp), allocatable :: rows(:)
    rows = [this % start, this % end, this % number]
  end function residual_rows

  ! The hand-off: the fields, the numbers and the coefficients
  subroutine operator_closed(this, fields, scalars, rate, value, design)
    class(closed_form_lagrangian), intent(in)  :: this
    integer, allocatable         , intent(out) :: fields(:), scalars(:)
    real(dp), allocatable        , intent(out) :: rate(:,:), value(:,:), design(:,:)
    real(dp), allocatable :: h(:,:)
    integer :: i, j, u, v, ru, rv, n
    n = size(this % declared)
    h = constant_partials(this)
    fields  = pack([(u, u = 1, n)], this % declared % support /= ONCE .and. this % declared % rate == 0)
    scalars = pack([(u, u = 1, n)], this % declared % support == ONCE)
    allocate(rate(size(fields), size(fields)), value(size(fields), size(fields)), &
         & design(size(fields), size(scalars)), source=0.0_dp)
    do i = 1, size(fields)
       u  = fields(i)
       ru = rate_of_base(this, u)
       do j = 1, size(fields)
          v  = fields(j)
          rv = rate_of_base(this, v)
          value(i, j) = h(u, v)
          if (rv > 0) rate(i, j) = rate(i, j) + h(u, rv)
          if (ru > 0) rate(i, j) = rate(i, j) - h(ru, v)
          if (ru > 0 .and. rv > 0) then
             if (h(ru, rv) /= 0.0_dp) error stop 'sketch_continuous: a rate read twice gives a law of the second &
                  &order, which the closed form leaves to the agent'
          end if
       end do
       do j = 1, size(scalars)
          design(i, j) = h(u, scalars(j))
       end do
    end do
  end subroutine operator_closed

  ! The discrete sibling on n points of the manifold
  function discretize_closed(this, n, grouping, scheme) result(image)
    class(closed_form_lagrangian), intent(in)  :: this
    integer                      , intent(in)  :: n, grouping
    class(family)                , intent(in)  :: scheme
    class(discrete_lagrangian)   , allocatable :: image
    type(discrete_manifold) :: on
    logical, allocatable    :: pair(:,:,:)
    integer :: m, u, v
    on = this % manifold % discretize(time=points(n))
    allocate(image, source=scheme_lagrangian_of(this, on, grouping, scheme))
    ! the leading part, read from the continuous expressions
    allocate(pair(size(this % term), size(this % declared), size(this % declared)))
    do m = 1, size(this % term)
       do u = 1, size(this % declared)
          do v = 1, size(this % declared)
             pair(m, u, v) = this % leading(m, u, v)
          end do
       end do
    end do
    image % leading_pair = pair
  end function discretize_closed

  !-------------------------------------------------------------------!
  ! The Newton step in function space
  !-------------------------------------------------------------------!

  function step_closed(this, L, z, g) result(dz)
    class(closed_form_minimizer), intent(inout) :: this
    class(lagrangian)           , intent(in)    :: L
    class(lagrangian_fields)    , intent(in)    :: z
    class(lagrangian_residual)  , intent(in)    :: g
    class(lagrangian_fields)    , allocatable   :: dz

    integer , allocatable :: fields(:), scalars(:), pivot(:)
    real(dp), allocatable :: A1(:,:), A0(:,:), B(:,:), evolution(:,:), A1_inverse(:,:), wr(:), wi(:), vr(:,:), work(:), &
         & e(:), p(:), shifted(:,:), rows0(:), sensitivity(:,:), x(:,:), rates(:)
    type(closed_form_fields), allocatable :: basis(:)
    type(closed_form_fields) :: particular, trial
    class(lagrangian_fields), allocatable :: moved
    class(lagrangian_residual), allocatable :: r
    real(dp) :: vl(1,1), scale
    integer :: n, m, i, j, k, info, nr, nc
    logical, allocatable :: retained(:)

    select type (L)
    class is (closed_form_lagrangian)
    select type (g)
    type is (closed_form_residual)
    select type (z)
    type is (closed_form_fields)

       call L % linear_operator(fields, scalars, A1, A0, B)
       n = size(fields)
       m = size(scalars)

       ! evolution = -A1^(-1) A0, its eigenvalues and eigenvectors
       A1_inverse = identity(n)
       shifted = A1
       allocate(pivot(n))
       call dgesv(n, n, shifted, n, pivot, A1_inverse, n, info)
       if (info /= 0) error stop 'sketch_continuous: the rates of the stationarity do not determine the fields'
       evolution = -matmul(A1_inverse, A0)
       allocate(wr(n), wi(n), vr(n, n), work(8 * n))
       shifted = evolution
       call dgeev('N', 'V', n, shifted, n, wr, wi, vl, 1, vr, n, work, 8 * n, info)
       if (info /= 0 .or. any(wi /= 0.0_dp)) error stop 'sketch_continuous: the closed form takes real eigenvalues'

       ! the particular solution of the interior: each exponential of E,
       ! (alpha I - evolution) p = -A1^(-1) e
       particular = zero_like(z)
       rates = [real(dp) ::]
       do i = 1, n
          if (allocated(g % interior(fields(i)) % r)) rates = [rates, g % interior(fields(i)) % r]
       end do
       do k = 1, size(rates)
          if (any(abs(rates(1:k - 1) - rates(k)) <= SAME * max(1.0_dp, abs(rates(k))))) cycle
          if (any(abs(wr - rates(k)) <= SAME * max(1.0_dp, abs(rates(k))))) then
             error stop 'sketch_continuous: a resonant forcing is left to the agent'
          end if
          allocate(e(n), source=0.0_dp)
          do i = 1, n
             associate(f => g % interior(fields(i)))
               do j = 1, size(f % r)
                  if (abs(f % r(j) - rates(k)) <= SAME * max(1.0_dp, abs(rates(k)))) e(i) = e(i) + f % c(j)
               end do
             end associate
          end do
          p = -matmul(A1_inverse, e)
          shifted = rates(k) * identity(n) - evolution
          call dgesv(n, 1, shifted, n, pivot, p, n, info)
          do i = 1, n
             particular % f(fields(i)) = particular % f(fields(i)) % plus(1.0_dp, exponential_sum([p(i)], [rates(k)]))
          end do
          deallocate(e)
       end do

       ! the basis: n homogeneous solutions and, for each number, its
       ! unit step and the constant field it forces
       allocate(basis(n + m))
       do i = 1, n
          basis(i) = zero_like(z)
          do j = 1, n
             basis(i) % f(fields(j)) = exponential_sum([vr(j, i)], [wr(i)])
          end do
       end do
       do i = 1, m
          basis(n + i) = zero_like(z)
          basis(n + i) % s(scalars(i)) = 1.0_dp
          if (any(abs(wr) <= SAME)) error stop 'sketch_continuous: a number forcing a zero eigenvalue is left to the agent'
          p = matmul(A1_inverse, B(:, i))
          shifted = -evolution
          call dgesv(n, 1, shifted, n, pivot, p, n, info)
          p = -p
          do j = 1, n
             basis(n + i) % f(fields(j)) = constant_sum(p(j))
          end do
       end do

       ! the rows at the ends and of the numbers by superposition
       moved = z % combined(1.0_dp, particular)
       r = L % stationarity(moved)
       select type (r)
       type is (closed_form_residual)
          rows0 = r % rows()
       end select
       allocate(sensitivity(size(rows0), n + m))
       do i = 1, n + m
          trial = particular
          trial = combine_closed(trial, basis(i))
          moved = z % combined(1.0_dp, trial)
          r = L % stationarity(moved)
          select type (r)
          type is (closed_form_residual)
             sensitivity(:, i) = r % rows() - rows0
          end select
       end do
       scale = max(1.0_dp, maxval(abs(sensitivity)), maxval(abs(rows0)))
       retained = [(any(abs(sensitivity(i, :)) > 1.0e-14_dp * scale) .or. abs(rows0(i)) > 1.0e-14_dp * scale, i = 1, size(rows0))]
       nr = count(retained)
       nc = n + m
       if (nr /= nc) error stop 'sketch_continuous: the conditions at the ends and the numbers do not fix the fields'
       sensitivity = sensitivity(pack([(i, i = 1, size(rows0))], retained), :)
       allocate(x(nc, 1))
       x(:, 1) = -pack(rows0, retained)
       deallocate(pivot)
       allocate(pivot(nc))
       call dgesv(nc, 1, sensitivity, nc, pivot, x, nc, info)
       if (info /= 0) error stop 'sketch_continuous: the rows at the ends and of the numbers are singular'

       trial = particular
       do i = 1, nc
          trial = combine_closed(trial, scaled_fields(basis(i), x(i, 1)))
       end do
       allocate(dz, source=trial)

    end select
    end select
    end select

  contains

    function identity(n) result(I)
      integer, intent(in) :: n
      real(dp) :: I(n, n)
      integer :: k
      I = 0.0_dp
      do k = 1, n
         I(k, k) = 1.0_dp
      end do
    end function identity

  end function step_closed

  function zero_like(z) result(f)
    type(closed_form_fields), intent(in) :: z
    type(closed_form_fields) :: f
    integer :: u
    allocate(f % f(size(z % f)))
    do u = 1, size(z % f)
       f % f(u) = empty_sum()
    end do
    allocate(f % s(size(z % s)), source=0.0_dp)
  end function zero_like

  function scaled_fields(a, c) result(s)
    type(closed_form_fields), intent(in) :: a
    real(dp)                , intent(in) :: c
    type(closed_form_fields) :: s
    integer :: u
    s = a
    do u = 1, size(s % f)
       s % f(u) = a % f(u) % scaled(c)
    end do
    s % s = c * a % s
  end function scaled_fields

  function combine_closed(a, b) result(s)
    type(closed_form_fields), intent(in) :: a, b
    type(closed_form_fields) :: s
    integer :: u
    s = a
    do u = 1, size(s % f)
       s % f(u) = a % f(u) % plus(1.0_dp, b % f(u))
    end do
    s % s = a % s + b % s
  end function combine_closed

end module sketch_continuous
