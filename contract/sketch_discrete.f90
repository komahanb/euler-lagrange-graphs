!=====================================================================!
! A first implementation of the discrete sibling, enough for a test:
! the statement on n points of an interval of time, each term over
! the manifold summed with the weight h at the points 1..n-1 (the
! quadrature of the first-order backward scheme), a term at the start
! at point 0, at the end at point n-1, and a number once.
!
! The rates are grouped one of two ways, one Lagrangian either way:
!
!      explicit      q_t(k) an unknown, the scheme law
!                    psi_k (sum_i alpha_i q_(k-i) - h q_t(k)) added;
!                    a rate of order r the same law on the rate of
!                    order r - 1
!      substituted   q_t(k) = sum_i alpha_i q_(k-i) / h in every term
!
! An entry that no second partial reads (the multiplier at point 0, a
! rate at point 0) is not an unknown. The second partials come from
! the symbolic partials of the statement, their pattern from where
! they vanish; the minimizer solves the full system, each block in
! the form the Lagrangian gives it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
module sketch_discrete

  use iso_fortran_env     , only : int64
  use lagrangian_contract
  use operation_expression, only : expression
  use operation_field     , only : discrete_field

  implicit none

  private
  public :: scheme_lagrangian, scheme_lagrangian_of, vector_fields, vector_residual, block_minimizer, gmres

  type, extends(lagrangian_fields) :: vector_fields
     real(dp), allocatable :: x(:)
   contains
     procedure :: combined => vector_combined
  end type vector_fields

  type, extends(lagrangian_residual) :: vector_residual
     real(dp), allocatable :: g(:)
     logical , allocatable :: active(:)
   contains
     procedure :: norm => vector_norm
  end type vector_residual

  type, extends(discrete_lagrangian) :: scheme_lagrangian
     integer  :: n = 0
     real(dp) :: h = 0.0_dp
     real(dp), allocatable :: t(:)
     integer , allocatable :: entry(:,:)     ! entry(u, k), zero for none
     integer , allocatable :: scheme(:,:)    ! the multiplier of the scheme law of rate u at k
     integer , allocatable :: block_of(:)
     logical , allocatable :: active(:), pattern(:,:)
     integer  :: nx = 0
     type(expression), allocatable :: p(:,:), pp(:,:,:)
     logical , allocatable :: zero(:,:,:)
   contains
     procedure :: zero_fields   => zero_vector
     procedure :: value         => value_vector
     procedure :: stationarity  => stationarity_vector
     procedure :: block_entries => entries_vector
     procedure :: preconditioner_entries => leading_entries_vector
     procedure :: extent        => extent_vector
     procedure :: nonzeros      => nonzeros_vector
     procedure :: second_partials
     procedure :: field         => field_vector
  end type scheme_lagrangian

  type, extends(discrete_minimizer) :: block_minimizer
     integer(int64) :: memory = 0
     real(dp)       :: inner_tolerance = 1.0e-10_dp
     integer        :: inner_limit = 1200
     real(dp), allocatable :: frozen(:,:)
     integer , allocatable :: frozen_pivot(:)
   contains
     procedure :: step => step_blocks
  end type block_minimizer

contains

  function vector_combined(this, c, other) result(sum)
    class(vector_fields)    , intent(in)  :: this
    real(dp)                , intent(in)  :: c
    class(lagrangian_fields), intent(in)  :: other
    class(lagrangian_fields), allocatable :: sum
    select type (other)
    type is (vector_fields)
       allocate(sum, source=vector_fields(this % x + c * other % x))
    class default
       error stop 'sketch_discrete: discrete fields combine with discrete fields alone'
    end select
  end function vector_combined

  real(dp) function vector_norm(this)
    class(vector_residual), intent(in) :: this
    vector_norm = sqrt(sum(pack(this % g, this % active)**2))
  end function vector_norm

  !===================================================================!
  ! The discrete Lagrangian of a statement on its points
  !===================================================================!

  function scheme_lagrangian_of(statement, points, grouping, alpha) result(this)

    use operation_manifold, only : discrete_manifold
    class(lagrangian)      , intent(in) :: statement
    type(discrete_manifold), intent(in) :: points
    integer                , intent(in) :: grouping
    real(dp)               , intent(in) :: alpha(:)
    type(scheme_lagrangian)             :: this

    integer :: u, v, k, m, nd, nt, i, j
    real(dp), allocatable :: position(:)

    this % declared = statement % declared
    this % term     = statement % term
    allocate(this % domain, source=statement % domain)
    this % points   = points
    this % grouping = grouping
    this % alpha    = alpha
    this % n        = points % num_points()
    allocate(this % t(0:this % n - 1))
    do k = 0, this % n - 1
       position = points % position(k + 1)
       this % t(k) = position(1)
    end do
    this % h = this % t(1) - this % t(0)

    ! the entries
    nd = size(this % declared)
    allocate(this % entry(nd, 0:this % n - 1), this % scheme(nd, 0:this % n - 1), source=0)
    this % nx = 0
    this % block_of = [integer ::]
    do u = 1, nd
       associate(d => this % declared(u))
         if (d % support == ONCE) then
            call next(u, 0, d % block)
         else if (d % rate == 0 .or. grouping == RATES_EXPLICIT) then
            do k = 0, this % n - 1
               call next(u, k, d % block)
            end do
         end if
       end associate
    end do
    if (grouping == RATES_EXPLICIT) then
       do u = 1, nd
          if (this % declared(u) % rate < 1) cycle
          do k = 1, this % n - 1
             this % nx = this % nx + 1
             this % scheme(u, k) = this % nx
             this % block_of = [this % block_of, BLOCK_MULTIPLIERS]
          end do
       end do
    end if

    ! the symbolic partials of every term, and where they vanish
    nt = size(this % term)
    allocate(this % p(nt, nd), this % pp(nt, nd, nd), this % zero(nt, nd, nd))
    do m = 1, nt
       do u = 1, nd
          this % p(m, u) = this % partial(this % term(m) % integrand, u)
          do v = 1, nd
             this % pp(m, u, v) = this % second_partial(this % term(m) % integrand, u, v)
             this % zero(m, u, v) = this % vanishes(this % pp(m, u, v))
          end do
       end do
    end do

    ! the pattern of the second partials, and the entries it reads
    allocate(this % pattern(this % nx, this % nx), source=.false.)
    call this % second_partials(spread(0.0_dp, 1, this % nx), pattern_only=.true.)
    this % active = [(any(this % pattern(i, :)), i = 1, this % nx)]

  contains

    subroutine next(u, k, block)
      integer, intent(in) :: u, k, block
      this % nx = this % nx + 1
      this % entry(u, k) = this % nx
      this % block_of = [this % block_of, block]
    end subroutine next

  end function scheme_lagrangian_of

  ! The entries and coefficients of the component of u at point k
  subroutine reads(this, u, k, at, by)
    class(scheme_lagrangian), intent(in)  :: this
    integer                 , intent(in)  :: u, k
    integer , allocatable   , intent(out) :: at(:)
    real(dp), allocatable   , intent(out) :: by(:)
    integer :: b, i
    associate(d => this % declared(u))
      if (d % support == ONCE) then
         at = [this % entry(u, 0)]
         by = [1.0_dp]
      else if (d % rate == 0 .or. this % grouping == RATES_EXPLICIT) then
         at = [this % entry(u, k)]
         by = [1.0_dp]
      else
         if (d % rate > 1) error stop 'sketch_discrete: a substituted rate above the first is the agent''s work'
         do b = 1, size(this % declared)
            if (this % declared(b) % field == d % field .and. this % declared(b) % rate == 0 &
                 & .and. this % declared(b) % block /= BLOCK_DESIGN) exit
         end do
         at = [integer ::]
         by = [real(dp) ::]
         do i = 1, size(this % alpha)
            if (k - i + 1 < 0) cycle
            at = [at, this % entry(b, k - i + 1)]
            by = [by, this % alpha(i) / this % h]
         end do
      end if
    end associate
  end subroutine reads

  ! The tuple and the design at point k
  subroutine tuple_at(this, x, k, q, nu)
    class(scheme_lagrangian), intent(in)  :: this
    real(dp)                , intent(in)  :: x(:)
    integer                 , intent(in)  :: k
    real(dp), allocatable   , intent(out) :: q(:), nu(:)
    integer , allocatable :: at(:)
    real(dp), allocatable :: by(:)
    integer :: u
    allocate(q(this % domain % num_components()), source=0.0_dp)
    allocate(nu(max(1, this % domain % num_designs())), source=0.0_dp)
    do u = 1, size(this % declared)
       call reads(this, u, k, at, by)
       if (this % declared(u) % block == BLOCK_DESIGN) then
          nu(this % declared(u) % field) = sum(by * x(at))
       else
          q(this % slot(u)) = sum(by * x(at))
       end if
    end do
  end subroutine tuple_at

  ! The points and weights a term is measured at
  subroutine measured_at(this, measured, k, w)
    class(scheme_lagrangian), intent(in)  :: this
    integer                 , intent(in)  :: measured
    integer , allocatable   , intent(out) :: k(:)
    real(dp), allocatable   , intent(out) :: w(:)
    integer :: j
    select case (measured)
    case (OVER_MANIFOLD)
       k = [(j, j = 1, this % n - 1)]
       w = spread(this % h, 1, this % n - 1)
    case (AT_START, ONCE)
       k = [0]
       w = [1.0_dp]
    case (AT_END)
       k = [this % n - 1]
       w = [1.0_dp]
    end select
  end subroutine measured_at

  !===================================================================!
  ! The value, the stationarity and the second partials at x
  !===================================================================!

  subroutine second_partials(this, x, value, g, H, pattern_only, leading_only)
    class(scheme_lagrangian), intent(inout)         :: this
    real(dp)                , intent(in)            :: x(:)
    real(dp)                , intent(out), optional :: value, g(:), H(:,:)
    logical                 , intent(in) , optional :: pattern_only, leading_only
    integer , allocatable :: points(:), au(:), av(:)
    real(dp), allocatable :: w(:), q(:), nu(:), bu(:), bv(:)
    integer  :: m, j, k, u, v, a, b, i, e
    real(dp) :: puv, s
    logical  :: only, lead
    only = .false.
    if (present(pattern_only)) only = pattern_only
    lead = .false.
    if (present(leading_only)) lead = leading_only
    if (lead .and. .not. allocated(this % leading_pair)) error stop 'sketch_discrete: no leading part was handed &
         &down; a discrete Lagrangian takes it from its continuous sibling'

    if (present(value)) value = 0.0_dp
    if (present(g)) g = 0.0_dp
    if (present(H)) H = 0.0_dp
    do m = 1, size(this % term)
       call measured_at(this, this % term(m) % measured, points, w)
       do j = 1, size(points)
          k = points(j)
          if (.not. only) call tuple_at(this, x, k, q, nu)
          if (present(value)) value = value + w(j) * this % term(m) % integrand % value_on(q, nu)
          do u = 1, size(this % declared)
             call reads(this, u, k, au, bu)
             if (present(g)) then
                s = this % p(m, u) % value_on(q, nu)
                g(au) = g(au) + w(j) * s * bu
             end if
             do v = 1, size(this % declared)
                if (this % zero(m, u, v)) cycle
                if (lead) then
                   if (.not. this % leading_pair(m, u, v)) cycle
                end if
                call reads(this, v, k, av, bv)
                do a = 1, size(au)
                   do b = 1, size(av)
                      this % pattern(au(a), av(b)) = .true.
                   end do
                end do
                if (only .or. .not. present(H)) cycle
                puv = this % pp(m, u, v) % value_on(q, nu)
                do a = 1, size(au)
                   H(au(a), av) = H(au(a), av) + w(j) * puv * bu(a) * bv
                end do
             end do
          end do
       end do
    end do
    ! the scheme laws: psi_k (sum_i alpha_i q_(k-i) - h q_t(k))
    do u = 1, size(this % declared)
       if (this % declared(u) % rate < 1 .or. this % grouping /= RATES_EXPLICIT) cycle
       ! the law of a rate reads the rate one order lower
       do b = 1, size(this % declared)
          if (this % declared(b) % field == this % declared(u) % field &
               & .and. this % declared(b) % rate == this % declared(u) % rate - 1 &
               & .and. this % declared(b) % block /= BLOCK_DESIGN) exit
       end do
       do k = 1, this % n - 1
          e  = this % scheme(u, k)
          au = [this % entry(u, k)]
          bu = [-this % h]
          do i = 1, size(this % alpha)
             if (k - i + 1 < 0) cycle
             au = [au, this % entry(b, k - i + 1)]
             bu = [bu, this % alpha(i)]
          end do
          s = sum(bu * x(au))
          if (present(value)) value = value + x(e) * s
          if (present(g)) then
             g(e)  = g(e) + s
             g(au) = g(au) + bu * x(e)
          end if
          this % pattern(e, au) = .true.
          this % pattern(au, e) = .true.
          if (present(H) .and. .not. only) then
             H(e, au) = H(e, au) + bu
             H(au, e) = H(au, e) + bu
          end if
       end do
    end do
  end subroutine second_partials

  function zero_vector(this) result(z)
    class(scheme_lagrangian), intent(in) :: this
    class(lagrangian_fields), allocatable :: z
    allocate(z, source=vector_fields(spread(0.0_dp, 1, this % nx)))
  end function zero_vector

  real(dp) function value_vector(this, z)
    class(scheme_lagrangian), intent(in) :: this
    class(lagrangian_fields), intent(in) :: z
    type(scheme_lagrangian) :: copy
    copy = this
    select type (z)
    type is (vector_fields)
       call copy % second_partials(z % x, value=value_vector)
    end select
  end function value_vector

  function stationarity_vector(this, z) result(g)
    class(scheme_lagrangian), intent(in)    :: this
    class(lagrangian_fields), intent(in)    :: z
    class(lagrangian_residual), allocatable :: g
    type(scheme_lagrangian) :: copy
    type(vector_residual)   :: r
    copy = this
    allocate(r % g(this % nx))
    r % active = this % active
    select type (z)
    type is (vector_fields)
       call copy % second_partials(z % x, g=r % g)
    end select
    allocate(g, source=r)
  end function stationarity_vector

  function entries_vector(this, z, a, b) result(entries)
    class(scheme_lagrangian), intent(in) :: this
    class(lagrangian_fields), intent(in) :: z
    integer                 , intent(in) :: a, b
    real(dp), allocatable                :: entries(:,:)
    type(scheme_lagrangian) :: copy
    real(dp), allocatable :: H(:,:)
    integer , allocatable :: rows(:), columns(:)
    integer :: i
    copy = this
    allocate(H(this % nx, this % nx))
    select type (z)
    type is (vector_fields)
       call copy % second_partials(z % x, H=H)
    end select
    rows    = pack([(i, i = 1, this % nx)], this % active .and. this % block_of == a)
    columns = pack([(i, i = 1, this % nx)], this % active .and. this % block_of == b)
    entries = H(rows, columns)
  end function entries_vector

  ! The leading part of block (a, b): the pairs the continuous sibling
  ! handed down, discretized as the block is; the scheme laws, which
  ! define the rates, whole
  function leading_entries_vector(this, z, a, b) result(entries)
    class(scheme_lagrangian), intent(in) :: this
    class(lagrangian_fields), intent(in) :: z
    integer                 , intent(in) :: a, b
    real(dp), allocatable                :: entries(:,:)
    type(scheme_lagrangian) :: copy
    real(dp), allocatable :: H(:,:)
    integer , allocatable :: rows(:), columns(:)
    integer :: i
    copy = this
    allocate(H(this % nx, this % nx))
    select type (z)
    type is (vector_fields)
       call copy % second_partials(z % x, H=H, leading_only=.true.)
    end select
    rows    = pack([(i, i = 1, this % nx)], this % active .and. this % block_of == a)
    columns = pack([(i, i = 1, this % nx)], this % active .and. this % block_of == b)
    entries = H(rows, columns)
  end function leading_entries_vector

  integer(int64) function extent_vector(this, a)
    class(scheme_lagrangian), intent(in) :: this
    integer                 , intent(in) :: a
    extent_vector = count(this % active .and. this % block_of == a)
  end function extent_vector

  integer(int64) function nonzeros_vector(this, a, b)
    class(scheme_lagrangian), intent(in) :: this
    integer                 , intent(in) :: a, b
    integer :: i
    nonzeros_vector = 0
    do i = 1, this % nx
       if (.not. this % active(i) .or. this % block_of(i) /= a) cycle
       nonzeros_vector = nonzeros_vector + count(this % pattern(i, :) .and. this % active .and. this % block_of == b)
    end do
  end function nonzeros_vector

  ! The discrete field of the declared unknown u on the points; an
  ! entry that is not an unknown reads zero
  function field_vector(this, z, u) result(f)
    class(scheme_lagrangian), intent(in) :: this
    type(vector_fields)     , intent(in) :: z
    integer                 , intent(in) :: u
    type(discrete_field)                 :: f
    real(dp) :: v(this % n, 1)
    integer  :: k
    v = 0.0_dp
    do k = 0, this % n - 1
       if (this % declared(u) % support == ONCE) then
          v(k + 1, 1) = z % x(this % entry(u, 0))
       else if (this % entry(u, k) > 0) then
          if (this % active(this % entry(u, k))) v(k + 1, 1) = z % x(this % entry(u, k))
       end if
    end do
    f = discrete_field(this % points, v, [this % declared(u) % name])
  end function field_vector

  !===================================================================!
  ! The Newton step in vector space: the full system, each block in
  ! its form; solved directly, or by GMRES preconditioned by nothing,
  ! by the frozen system of the first step, or by the leading part
  !===================================================================!

  function step_blocks(this, L, z, g) result(dz)
    class(block_minimizer)    , intent(inout) :: this
    class(lagrangian)         , intent(in)    :: L
    class(lagrangian_fields)  , intent(in)    :: z
    class(lagrangian_residual), intent(in)    :: g
    class(lagrangian_fields)  , allocatable   :: dz
    real(dp), allocatable :: K(:,:), P(:,:), rhs(:), dx(:)
    integer , allocatable :: at(:), pivot(:)
    integer :: n, i, info, iterations
    if (this % strategy /= STRATEGY_FULL) error stop 'sketch_discrete: the reduced and partitioned strategies &
         &are the agent''s work'
    select type (L)
    class is (scheme_lagrangian)
    select type (g)
    type is (vector_residual)
       this % form = L % forms(this % memory)
       at  = pack([(i, i = 1, L % nx)], L % active)
       n   = size(at)
       K   = assembled(L, z, at, leading=.false.)
       rhs = -g % g(at)
       if (size(this % history) == 1) then
          if (allocated(this % inner)) deallocate(this % inner)
          allocate(this % inner(0))
       end if
       allocate(pivot(n))
       if (this % solve == SOLVE_DIRECT) then
          call dgesv(n, 1, K, n, pivot, rhs, n, info)
          if (info /= 0) error stop 'sketch_discrete: the stationarity system is singular'
          iterations = 0
       else
          select case (this % preconditioner)
          case (PRECONDITION_NONE)
             allocate(P(0, 0))
          case (PRECONDITION_FROZEN)
             if (size(this % history) == 1 .or. .not. allocated(this % frozen)) then
                this % frozen = K
                if (allocated(this % frozen_pivot)) deallocate(this % frozen_pivot)
                allocate(this % frozen_pivot(n))
                call dgetrf(n, n, this % frozen, n, this % frozen_pivot, info)
             end if
             P = this % frozen
             pivot = this % frozen_pivot
          case (PRECONDITION_LEADING)
             P = assembled(L, z, at, leading=.true.)
             call dgetrf(n, n, P, n, pivot, info)
             if (info /= 0) error stop 'sketch_discrete: the leading part is singular'
          end select
          call gmres(K, rhs, P, pivot, this % inner_tolerance, this % inner_limit, iterations)
       end if
       this % inner = [this % inner, iterations]
       allocate(dx(L % nx), source=0.0_dp)
       dx(at) = rhs
       allocate(dz, source=vector_fields(dx))
    end select
    end select

  contains

    ! the system on the entries at, block by block in their forms
    function assembled(L, z, at, leading) result(K)
      class(scheme_lagrangian), intent(in) :: L
      class(lagrangian_fields), intent(in) :: z
      integer                 , intent(in) :: at(:)
      logical                 , intent(in) :: leading
      real(dp), allocatable :: K(:,:)
      integer , allocatable :: rows(:), columns(:)
      integer :: a, b, i, n
      n = size(at)
      allocate(K(n, n), source=0.0_dp)
      do a = 1, 3
         do b = 1, 3
            select case (this % form(a, b) % form)
            case (FORM_ZERO)
               cycle
            case (FORM_MATRIX_FREE)
               error stop 'sketch_discrete: a matrix-free block is the agent''s work'
            end select
            rows    = pack([(i, i = 1, n)], L % block_of(at) == a)
            columns = pack([(i, i = 1, n)], L % block_of(at) == b)
            if (leading) then
               K(rows, columns) = L % preconditioner_entries(z, a, b)
            else
               K(rows, columns) = L % block_entries(z, a, b)
            end if
         end do
      end do
    end function assembled

  end function step_blocks

  !===================================================================!
  ! GMRES, preconditioned on the right by the factors of P (none when
  ! P is empty), to the relative residual tol; x returns in b
  !===================================================================!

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

end module sketch_discrete
