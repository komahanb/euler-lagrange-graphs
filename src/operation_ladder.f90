!=====================================================================!
! Module that minimizes a Lagrangian in a basis by two levels: Newton's
! method on the stationarity in the basis, each linear step a Krylov
! solve preconditioned by the same Lagrangian on instants,
!
!      x = P ( K_h^-1 ( P^T r ) ),
!
! P the prolongation of values at the instants to coefficients, by
! least squares in the trapezoidal weights of the instants, its
! transpose the restriction of a residual, and K_h the second partials
! of L on the instants, each rate there by the row of the chain. The
! restriction of a field is its values at the instants, and the two
! join to the identity, P (R c) = c, where the instants determine the
! functions of the basis.
!
! Two rules decide the rest. The instants are the fewest points of
! Chebyshev and Lobatto at which one point more no longer lowers
! the distance of P (R c) from c. The basis is raised while the stationarity against
! a richer basis exceeds the estimate of the error the caller gives, by
! as many functions as lower it there at the ratio its coefficients
! decrease by.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_ladder

  use util_precision        , only : dp
  use util_verbosity        , only : verbosity
  use util_derivative_terms , only : derivative_terms, value
  use graph_fractal         , only : graph
  use view_directed         , only : directed_graph
  use view_directed_stored  , only : stored_directed_graph
  use field_stored          , only : stored_field
  use operation_action      , only : operation
  use operation_minimizer   , only : minimizer, solve_result, SOLVE_CONVERGED
  use util_factorisation    , only : dense_factorisation
  use operation_gmres       , only : gmres
  use operation_newton      , only : newton
  use operation_family      , only : family, chain, bdf, adams
  use operation_basis       , only : manifold_basis, basis_stationarity, OVER_TIME, AT_TIME

  implicit none

  private
  public :: rung, rung_preconditioner, ladder, chebyshev_lobatto, highest_supported

  !-------------------------------------------------------------------!
  ! Type that models a rung: a basis on an interval and the instants a
  ! field of it is read at, with the maps between the coefficients and
  ! the values
  !-------------------------------------------------------------------!

  type :: rung
     real(dp), allocatable :: t(:)
     real(dp), allocatable :: at(:,:)       ! at(k, j), function j at instant k
     real(dp), allocatable :: fit(:,:)      ! the prolongation
   contains
     procedure :: restriction          => rung_restriction
     procedure :: prolongation         => rung_prolongation
     procedure :: residual_restriction => rung_residual_restriction
     procedure :: identity             => rung_identity
  end type rung

  interface rung
     module procedure rung_of
  end interface rung

  ! The row of a family at a step, and what the preconditioner counts
  type :: family_row
     integer , allocatable :: offset(:), upper(:)
     real(dp), allocatable :: c(:)
  end type family_row

  type :: krylov_account
     integer :: applied = 0, solves = 0, most = 0
  end type krylov_account

  !-------------------------------------------------------------------!
  ! Type that models the preconditioner by a rung: stated at each step
  ! of Newton's method at the point the jacobian was formed at, it
  ! forms the second partials on the instants and factorises them
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: rung_preconditioner
     type(rung)                           :: step
     type(basis_stationarity)             :: continuous
     type(family_row)       , allocatable :: row(:)
     real(dp)               , allocatable :: weight(:)
     integer                , allocatable :: entry(:,:), scheme(:,:), active(:)
     integer                              :: total = 0
     type(dense_factorisation)            :: factors
     type(krylov_account)   , pointer     :: counted => null()
   contains
     procedure :: name  => rung_preconditioner_name
     procedure :: state => rung_preconditioner_state
     procedure :: solve => rung_preconditioner_solve
     procedure, private :: second_partials
  end type rung_preconditioner

  interface rung_preconditioner
     module procedure preconditioner_of
  end interface rung_preconditioner

  !-------------------------------------------------------------------!
  ! Type that models the ladder: the stationarity in a basis, the chain
  ! of the instants, and what the last minimization took
  !-------------------------------------------------------------------!

  type :: ladder
     type(basis_stationarity) :: continuous
     type(chain)              :: scheme
     real(dp), allocatable    :: on(:)          ! the instants of the discrete manifold
     integer                  :: instants = 0, newton_steps = 0, krylov_steps = 0
     real(dp)                 :: stationarity = huge(1.0_dp)
   contains
     procedure :: minimize => ladder_minimize
     procedure :: solved   => ladder_solved
     procedure, private :: rung_for
  end type ladder

contains

  !===================================================================!
  ! Returns n instants on an interval, the points of Chebyshev and
  ! Lobatto, nearer one another towards the ends
  !===================================================================!

  pure function chebyshev_lobatto(from, to, n) result(t)

    real(dp), intent(in) :: from, to
    integer , intent(in) :: n
    real(dp)             :: t(n)

    integer :: k

    t = [(from + 0.5_dp * (to - from) * (1.0_dp - cos(acos(-1.0_dp) * real(k, dp) / real(n - 1, dp))), k = 0, n - 1)]
    t(1) = from
    t(n) = to

  end function chebyshev_lobatto

  !===================================================================!
  ! Returns the rung of a basis and instants: the values of the
  ! functions and the least squares in the trapezoidal weights,
  ! fit = (A^T W A)^-1 A^T W, by the orthogonal columns of W^(1/2) A
  !===================================================================!

  function rung_of(basis, t) result(this)

    class(manifold_basis), intent(in) :: basis
    real(dp)             , intent(in) :: t(:)
    type(rung)                        :: this

    real(dp), allocatable :: q(:,:), r(:,:), w(:)
    real(dp)              :: part
    integer               :: n, m, i, j, pass

    m = size(t)
    n = basis % count()
    this % t = t
    allocate(this % at(m, n), r(n, n), source=0.0_dp)
    do i = 1, m
       this % at(i, :) = basis % values(t(i), 0)
    end do
    w = sqrt(0.5_dp * ([t(2:m), t(m)] - [t(1), t(1:m - 1)]))
    q = spread(w, 2, n) * this % at
    do j = 1, n
       do pass = 1, 2
          do i = 1, j - 1
             part    = dot_product(q(:, i), q(:, j))
             r(i, j) = r(i, j) + part
             q(:, j) = q(:, j) - part * q(:, i)
          end do
       end do
       r(j, j) = norm2(q(:, j))
       q(:, j) = q(:, j) / r(j, j)
    end do
    this % fit = transpose(q * spread(w, 2, n))
    do i = n, 1, -1
       this % fit(i, :) = (this % fit(i, :) - matmul(r(i, i + 1:n), this % fit(i + 1:n, :))) / r(i, i)
    end do

  end function rung_of

  pure function rung_restriction(this, x) result(y)

    class(rung), intent(in) :: this
    real(dp)   , intent(in) :: x(:)
    real(dp)                :: y(size(this % at, 1))

    y = matmul(this % at, x)

  end function rung_restriction

  pure function rung_prolongation(this, x) result(y)

    class(rung), intent(in) :: this
    real(dp)   , intent(in) :: x(:)
    real(dp)                :: y(size(this % fit, 1))

    y = matmul(this % fit, x)

  end function rung_prolongation

  pure function rung_residual_restriction(this, x) result(y)

    class(rung), intent(in) :: this
    real(dp)   , intent(in) :: x(:)
    real(dp)                :: y(size(this % fit, 2))

    y = matmul(x, this % fit)

  end function rung_residual_restriction

  !===================================================================!
  ! Returns how far the prolongation after the restriction is from the
  ! identity, the largest entry of P R - 1
  !===================================================================!

  pure real(dp) function rung_identity(this) result(far)

    class(rung), intent(in) :: this

    real(dp) :: product(size(this % fit, 1), size(this % at, 2))
    integer  :: j

    product = matmul(this % fit, this % at)
    do j = 1, size(product, 2)
       product(j, j) = product(j, j) - 1.0_dp
    end do
    far = maxval(abs(product))

  end function rung_identity

  !===================================================================!
  ! Returns the rung of a basis at the fewest points of Chebyshev and
  ! Lobatto at which one point more no longer lowers its distance from
  ! the identity
  !===================================================================!

  function rung_at_fewest(basis) result(fewest)

    class(manifold_basis), intent(in) :: basis
    type(rung)                        :: fewest

    type(rung) :: more
    integer    :: n

    n = max(2, basis % count())
    fewest = rung(basis, chebyshev_lobatto(basis % from, basis % to, n))
    do
       n    = n + 1
       more = rung(basis, chebyshev_lobatto(basis % from, basis % to, n))
       if (.not. more % identity() < fewest % identity()) exit
       fewest = more
    end do

  end function rung_at_fewest

  !===================================================================!
  ! Returns whether the maps of a rung join to the identity to the
  ! arithmetic, an error of rounding for each instant its sums run over
  !===================================================================!

  pure logical function supports(step)

    type(rung), intent(in) :: step

    supports = step % identity() <= size(step % at, 1) * epsilon(1.0_dp)

  end function supports

  !===================================================================!
  ! Returns the most functions, raised one by one from a basis, that
  ! the instants given determine
  !===================================================================!

  function highest_supported(basis, t) result(highest)

    class(manifold_basis), intent(in)  :: basis
    real(dp)             , intent(in)  :: t(:)
    class(manifold_basis), allocatable :: highest

    class(manifold_basis), allocatable :: more

    allocate(highest, source=basis)
    do while (highest % count() < size(t))
       more = highest % raised(1)
       if (.not. supports(rung(more, t))) return
       highest = more
    end do

  end function highest_supported

  !===================================================================!
  ! Returns the rung of a basis: on the instants of the discrete
  ! manifold where they determine it, on the fewest points of Chebyshev
  ! and Lobatto that do where they do not
  !===================================================================!

  function rung_for(this, basis) result(step)

    class(ladder)        , intent(in) :: this
    class(manifold_basis), intent(in) :: basis
    type(rung)                        :: step

    if (size(this % on) >= basis % count()) then
       step = rung(basis, this % on)
       if (supports(step)) return
    end if
    step = rung_at_fewest(basis)

  end function rung_for

  !===================================================================!
  ! Returns the preconditioner of a stationarity by a rung, each rate
  ! on the instants by the row of the chain there: that of a multistep
  ! family of the order the instants behind allow, and for a family of
  ! stages, or Newmark's, which read no instants alone, the trapezoidal
  ! row
  !===================================================================!

  function preconditioner_of(continuous, step, scheme) result(this)

    type(basis_stationarity), intent(in) :: continuous
    type(rung)              , intent(in) :: step
    type(chain)             , intent(in) :: scheme
    type(rung_preconditioner)            :: this

    type(derivative_terms), allocatable :: dt(:), weight(:)
    type(family)                        :: at_step
    integer , allocatable               :: offset(:), tail(:), instant(:)
    integer                             :: n, nc, k, e, head, u

    this % continuous = continuous
    this % step       = step
    allocate(this % counted)
    n = size(step % t)
    allocate(this % row(n - 1))
    allocate(this % weight(0:n - 1), source=0.0_dp)
    ! the steps into the instants, none into the first
    dt = [derivative_terms(0.0_dp, 0), (derivative_terms(step % t(k + 1) - step % t(k), 0), k = 1, n - 1)]
    do k = 1, n - 1
       at_step = scheme % family_at(k + 1)
       select case (at_step % name())
       case ('bdf')
          head    = 1
          at_step = bdf(min(at_step % history_depth(1), k))
       case ('adams-moulton')
          head    = 0
          at_step = adams(min(at_step % accuracy(), k + 1))
       case default
          head    = 0
          at_step = adams(2)
       end select
       call at_step % row_pattern(head, 1, offset, tail)
       associate (r => this % row(k))
         r % offset = [0, offset]
         r % upper  = [head, tail]
         r % c      = [-1.0_dp, (value(at_step % edge_coefficient(dt(1:k + 1), k + 1 - offset(e), k + 1, tail(e), &
              & head)) * value(dt(k + 1))**(tail(e) - head), e = 1, size(offset))]
         r % c      = r % c * value(dt(k + 1))**max(0, head - minval(tail))
       end associate
       call at_step % step_quadrature(dt(1:k + 1), k + 1, weight, instant=instant)
       do e = 1, size(instant)
          this % weight(instant(e) - 1) = this % weight(instant(e) - 1) + value(weight(e)) * value(dt(k + 1))
       end do
    end do

    ! the entries: each component at each instant, a number once, and
    ! the multiplier of each rate's row at each step
    nc = size(continuous % component)
    allocate(this % entry(nc, 0:n - 1), this % scheme(nc, 0:n - 1), source=0)
    do u = 1, nc
       if (continuous % component(u) % number) then
          this % total       = this % total + 1
          this % entry(u, :) = this % total
          cycle
       end if
       do k = 0, n - 1
          this % total       = this % total + 1
          this % entry(u, k) = this % total
       end do
       if (continuous % component(u) % rate < 1) cycle
       do k = 1, n - 1
          this % total        = this % total + 1
          this % scheme(u, k) = this % total
       end do
    end do

  end function preconditioner_of

  pure function rung_preconditioner_name(this) result(name)

    class(rung_preconditioner), intent(in) :: this
    character(len=:), allocatable          :: name

    associate (u1 => this); end associate
    name = 'rung'

  end function rung_preconditioner_name

  !===================================================================!
  ! Forms the second partials of L on the instants at the point z
  !===================================================================!

  subroutine second_partials(this, z, h)

    class(rung_preconditioner), intent(in)  :: this
    real(dp)                  , intent(in)  :: z(:)
    real(dp), allocatable     , intent(out) :: h(:,:)

    real(dp), allocatable :: q(:), s(:)
    real(dp)              :: w, t
    integer               :: n, m, k, u, v, i, below, e, at

    n = size(this % step % t)
    allocate(h(this % total, this % total), source=0.0_dp)
    associate (g => this % continuous)
      do m = 1, size(g % term)
         do k = 0, n - 1
            t = this % step % t(k + 1)
            if (g % term(m) % measured == OVER_TIME) then
               w = this % weight(k)
            else if (g % term(m) % measured == AT_TIME) then
               w = merge(1.0_dp, 0.0_dp, t == g % term(m) % time)
            else
               w = merge(1.0_dp, 0.0_dp, k == 0)
            end if
            if (w == 0.0_dp) cycle
            call g % tuple_at(z, t, q, s)
            do u = 1, size(g % component)
               do v = 1, size(g % component)
                  if (g % absent_second(m, u, v)) cycle
                  h(this % entry(u, k), this % entry(v, k)) = h(this % entry(u, k), this % entry(v, k)) &
                       & + w * g % second(m, u, v) % value_on(q, s, [t])
               end do
            end do
         end do
      end do
      ! the rows of the family, a rate from the rate below it
      do u = 1, size(g % component)
         if (g % component(u) % number .or. g % component(u) % rate < 1) cycle
         do below = 1, size(g % component)
            if (g % component(below) % number) cycle
            if (g % component(below) % field == g % component(u) % field .and. &
                 & g % component(below) % rate == g % component(u) % rate - 1) exit
         end do
         do k = 1, n - 1
            e = this % scheme(u, k)
            do i = 1, size(this % row(k) % c)
               at = this % entry(merge(u, below, this % row(k) % upper(i) == 1), k - this % row(k) % offset(i))
               h(e, at) = h(e, at) + this % row(k) % c(i)
               h(at, e) = h(at, e) + this % row(k) % c(i)
            end do
         end do
      end do
    end associate

  end subroutine second_partials

  !===================================================================!
  ! States the preconditioner at the point the jacobian was formed at.
  ! An entry no second partial reads, a multiplier at an instant of no
  ! weight or a rate before the first step, is no unknown.
  !===================================================================!

  subroutine rung_preconditioner_state(this, action, context, unknown_domain, num_unknowns, &
       & num_components, coupling, stored_inputs)

    class(rung_preconditioner), intent(inout)        :: this
    class(operation)          , intent(in)           :: action
    class(directed_graph)     , intent(in)           :: context
    type(graph)               , intent(in)           :: unknown_domain
    integer                   , intent(in)           :: num_unknowns
    integer                   , intent(in), optional :: num_components
    class(directed_graph)     , intent(in), optional :: coupling
    type(stored_field)        , intent(in), optional :: stored_inputs(:)

    real(dp), allocatable :: h(:,:)
    integer               :: i

    associate (u1 => action, u2 => context, u3 => num_components, u4 => coupling, u5 => stored_inputs); end associate
    this % unknown_domain = unknown_domain
    this % num_unknowns   = num_unknowns
    call this % second_partials(this % continuous % record % at, h)
    this % active = pack([(i, i = 1, this % total)], [(any(h(i, :) /= 0.0_dp), i = 1, this % total)])
    call this % factors % factorise(h(this % active, this % active), epsilon(1.0_dp), equilibrated=.true.)
    if (this % factors % singular()) error stop 'operation_ladder: the second partials on the instants are singular'
    this % counted % solves  = this % counted % solves + 1
    this % counted % applied = 0

  end subroutine rung_preconditioner_state

  subroutine rung_preconditioner_solve(this, rhs, x, achieved)

    class(rung_preconditioner), intent(inout) :: this
    real(dp)                  , intent(in)    :: rhs(:)
    real(dp)                  , intent(inout) :: x(:)
    real(dp)                  , intent(out)   :: achieved

    real(dp), allocatable :: r(:), y(:)
    integer               :: u, n

    n = this % continuous % basis % count()
    allocate(r(this % total), source=0.0_dp)
    associate (c => this % continuous % component)
      do u = 1, size(c)
         if (c(u) % number) then
            r(this % entry(u, 0)) = rhs(c(u) % first)
         else if (c(u) % rate == 0) then
            r(this % entry(u, :)) = this % step % residual_restriction(rhs(c(u) % first:c(u) % first + n - 1))
         end if
      end do
      call this % factors % substitute(r(this % active), y, .false.)
      r = 0.0_dp
      r(this % active) = y
      do u = 1, size(c)
         if (c(u) % number) then
            x(c(u) % first) = r(this % entry(u, 0))
         else if (c(u) % rate == 0) then
            x(c(u) % first:c(u) % first + n - 1) = this % step % prolongation(r(this % entry(u, :)))
         end if
      end do
    end associate
    this % counted % applied = this % counted % applied + 1
    this % counted % most    = max(this % counted % most, this % counted % applied - 1)
    achieved = 0.0_dp
    call this % record_result(achieved, 1, SOLVE_CONVERGED)

  end subroutine rung_preconditioner_solve

  !===================================================================!
  ! Solves the stationarity in the basis it is stated in from z, on
  ! the instants of a rung
  !===================================================================!

  subroutine ladder_solved(this, step, z, converged)

    class(ladder)        , intent(inout) :: this
    type(rung)           , intent(in)    :: step
    real(dp)             , intent(inout) :: z(:)
    logical              , intent(out)   :: converged

    type(rung_preconditioner)   :: inner
    type(newton)                :: outer
    type(gmres)                 :: krylov
    type(stored_directed_graph) :: host
    type(solve_result)          :: reached
    real(dp)                    :: achieved
    integer                     :: n

    n      = size(z)
    inner  = rung_preconditioner(this % continuous, step, this % scheme)
    krylov = gmres(preconditioner=inner, restart=n, tolerance=1.0e-10_dp)
    outer  = newton(krylov, tolerance=1.0e-13_dp)
    host   = stored_directed_graph(n, tails=[integer ::], heads=[integer ::])
    call outer % state(this % continuous, host, host % vertex_set(), n)
    call outer % solve(spread(0.0_dp, 1, n), z, achieved)
    reached   = outer % result()
    converged = reached % converged()
    this % instants     = size(step % t)
    this % newton_steps = inner % counted % solves
    this % krylov_steps = inner % counted % most
    deallocate(inner % counted)

  end subroutine ladder_solved

  !===================================================================!
  ! Minimizes from the coefficients z in the basis the stationarity is
  ! stated in: solves, reads the stationarity against a basis of twice
  ! the functions, and raises the basis until it is below the magnitude
  ! of the estimate, or until two raises in succession do not lower it,
  ! since a function even about the middle may add nothing.
  ! Where no estimate is formed, the largest real, that end is the one
  ! sought.
  !===================================================================!

  subroutine ladder_minimize(this, z, estimate, converged)

    class(ladder)        , intent(inout) :: this
    real(dp), allocatable, intent(inout) :: z(:)
    real(dp)             , intent(in)    :: estimate
    logical              , intent(out)   :: converged

    type(rung)                         :: step, next
    class(manifold_basis), allocatable :: test, more
    real(dp), allocatable              :: raised(:), before(:)
    real(dp)                           :: least, ratio, level
    logical                            :: formed
    integer                            :: n, f, by, without

    least   = huge(1.0_dp)
    without = 0
    formed  = abs(estimate) < huge(1.0_dp)
    level   = merge(abs(estimate), epsilon(1.0_dp), formed)
    do
       step = this % rung_for(this % continuous % basis)
       call this % solved(step, z, converged)
       if (.not. converged) return
       n    = this % continuous % basis % count()
       test = this % continuous % basis % raised(n)
       this % stationarity = this % continuous % variation(z, test)
       if (verbosity >= 1) print '(a, i0, a, i0, a, i0, a, i0, 2(a, es10.3))', 'ladder: ', n, ' functions, ', &
            & this % instants, ' instants, ', this % newton_steps, ' Newton steps, at most ', this % krylov_steps, &
            & ' Krylov steps each, the stationarity ', this % stationarity, ' against the estimate ', level
       if (this % stationarity <= level) return
       without = merge(0, without + 1, this % stationarity < least)
       least   = min(least, this % stationarity)
       if (without == 2) then
          converged = .not. formed
          return
       end if
       ratio = this % continuous % decrease(z, test)
       by    = 1
       if (ratio < 1.0_dp .and. ratio > 0.0_dp .and. level > 0.0_dp) &
            & by = min(n, max(1, ceiling(log(level / this % stationarity) / log(ratio))))
       more  = this % continuous % basis % raised(by)
       next  = rung_at_fewest(more)
       before = z
       allocate(raised(this % continuous % num_expanded() * more % count() + this % continuous % num_numbers))
       do f = 1, this % continuous % num_expanded()
          raised((f - 1) * more % count() + 1:f * more % count()) = &
               & next % prolongation(sampled(this % continuous % basis, next % t, before((f - 1) * n + 1:f * n)))
       end do
       raised(this % continuous % num_expanded() * more % count() + 1:) = &
            & before(this % continuous % num_expanded() * n + 1:)
       call this % continuous % restated_in(more)
       call move_alloc(raised, z)
    end do

  contains

    function sampled(basis, t, c) result(x)
      class(manifold_basis), intent(in) :: basis
      real(dp)             , intent(in) :: t(:), c(:)
      real(dp) :: x(size(t))
      integer  :: k
      do k = 1, size(t)
         x(k) = dot_product(basis % values(t(k), 0), c)
      end do
    end function sampled

  end subroutine ladder_minimize

end module operation_ladder
