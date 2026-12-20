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
!                    psi_k (the family's row at step k) added;
!                    a rate of order r the same law on the rate of
!                    order r - 1
!      substituted   q_t(k) from the family's row in every term (BDF)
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
  use operation_family    , only : family, bdf, adams
  use util_derivative_terms, only : derivative_terms, value
  use operation_expression, only : expression
  use operation_field     , only : discrete_field
  use operation_minimizer , only : solve_result
  use operation_gmres     , only : krylov => gmres
  use operation_dense_direct, only : dense_direct
  use operation_stencil   , only : stencil
  use graph_fractal       , only : graph
  use view_directed_stored, only : stored_directed_graph
  use view_directed       , only : directed_graph
  use operation_action    , only : operation
  use field_stored        , only : stored_field

  implicit none

  private
  public :: scheme_lagrangian, scheme_lagrangian_of, vector_fields, vector_residual, block_minimizer, solved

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

  ! The row of the scheme at one step: sum over e of c_e x_e = 0, x_e the
  ! rate below (upper = 0) or the rate (upper = 1) at the instant
  ! offset_e behind, scaled so that the rate's own coefficient is the
  ! step's power that the library's tower gives it
  type :: scheme_row
     integer , allocatable :: offset(:), upper(:)
     real(dp), allocatable :: c(:)
  end type scheme_row

  type, extends(discrete_lagrangian) :: scheme_lagrangian
     integer  :: n = 0
     real(dp) :: h = 0.0_dp
     type(scheme_row), allocatable :: row(:)        ! row(k), k = 1 .. n - 1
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
     procedure :: placed
     procedure :: field         => field_vector
  end type scheme_lagrangian

  type, extends(discrete_minimizer) :: block_minimizer
     integer(int64) :: memory = 0
     real(dp)       :: inner_tolerance = 1.0e-10_dp
     integer        :: inner_limit = 1200
     real(dp), allocatable :: frozen(:,:)
   contains
     procedure :: step => step_blocks
  end type block_minimizer

  ! The direct solve of the library on an operator of its own, which a
  ! GMRES stated on another does not restate: the leading part handed
  ! down. It counts its applications, one per Krylov direction.
  type, extends(dense_direct) :: counted_direct
     integer :: applied = 0
     logical :: fixed = .false.
   contains
     procedure :: solve => counted_solve
     procedure :: state => counted_state
  end type counted_direct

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

  function scheme_lagrangian_of(statement, points, grouping, scheme) result(this)

    use operation_manifold, only : discrete_manifold
    class(lagrangian)      , intent(in) :: statement
    type(discrete_manifold), intent(in) :: points
    integer                , intent(in) :: grouping
    class(family)          , intent(in) :: scheme
    type(scheme_lagrangian)             :: this

    integer :: u, v, k, m, nd, nt, i, j
    real(dp), allocatable :: position(:)

    this % declared = statement % declared
    this % term     = statement % term
    allocate(this % domain, source=statement % domain)
    this % points   = points
    this % grouping = grouping
    allocate(this % scheme_family, source=scheme)
    this % n        = points % num_points()
    allocate(this % t(0:this % n - 1))
    do k = 0, this % n - 1
       position = points % position(k + 1)
       this % t(k) = position(1)
    end do
    this % h = this % t(1) - this % t(0)
    call this % placed(this % t)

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
         ! the rate from the row: the rate alone at offset zero
         associate (r => this % row(max(k, 1)))
           if (any(r % upper == 1 .and. r % offset > 0)) error stop 'sketch_discrete: a family whose row &
                &reads earlier rates (Adams) keeps its rates explicit'
           at = [integer ::]
           by = [real(dp) ::]
           do i = 1, size(r % c)
              if (r % upper(i) == 1 .or. k - r % offset(i) < 0) cycle
              at = [at, this % entry(b, k - r % offset(i))]
              by = [by, -r % c(i) / r % c(findloc(r % upper, 1, dim=1))]
           end do
         end associate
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
       k = [(findloc(this % t, this % rule % points(j), dim=1) - 1, j = 1, size(this % rule % points))]
       w = this % rule % weights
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
    ! the scheme laws: psi_k (the row of the family at step k)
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
          au = [integer ::]
          bu = [real(dp) ::]
          do i = 1, size(this % row(k) % c)
             if (k - this % row(k) % offset(i) < 0) cycle
             au = [au, this % entry(merge(u, b, this % row(k) % upper(i) == 1), k - this % row(k) % offset(i))]
             bu = [bu, this % row(k) % c(i)]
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
    integer , allocatable :: at(:)
    integer :: n, i, iterations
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
       select case (merge(-1, this % preconditioner, this % solve == SOLVE_DIRECT))
       case (-1)
          P = K
       case (PRECONDITION_NONE)
          allocate(P(0, 0))
       case (PRECONDITION_FROZEN)
          if (size(this % history) == 1 .or. .not. allocated(this % frozen)) this % frozen = K
          P = this % frozen
       case (PRECONDITION_LEADING)
          P = assembled(L, z, at, leading=.true.)
       end select
       call solved(K, P, rhs, merge(0.0_dp, this % inner_tolerance, this % solve == SOLVE_DIRECT), &
            & this % inner_limit, iterations)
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
  ! K x = b by the library's minimizers: its direct solve when the
  ! tolerance is zero, otherwise its GMRES to the relative residual
  ! tol, preconditioned on the right by its direct solve of P (none
  ! when P is empty). x returns in b; iterations counts the Krylov
  ! directions, -limit when the limit was reached.
  !===================================================================!

  subroutine solved(K, P, b, tol, limit, iterations)
    real(dp), intent(in)    :: K(:,:), P(:,:), tol
    real(dp), intent(inout) :: b(:)
    integer , intent(in)    :: limit
    integer , intent(out)   :: iterations
    type(graph)                 :: u
    type(stored_directed_graph) :: host
    type(counted_direct), save  :: inverse
    real(dp), allocatable, save :: stated(:,:)
    type(krylov)                :: solver
    type(stencil)               :: M
    real(dp), allocatable       :: x(:), identity(:,:)
    real(dp)                    :: achieved
    integer, save               :: version = 0
    type(solve_result)          :: outcome
    integer :: n, i
    n = size(b)
    call u % declare()
    host = stored_directed_graph(n, tails=[integer ::], heads=[integer ::])
    allocate(x(n), source=0.0_dp)
    ! the preconditioner, the identity when none is stated
    if (size(P) == 0) then
       allocate(identity(n, n), source=0.0_dp)
       identity(:, :) = reshape([(merge(1.0_dp, 0.0_dp, mod(i, n + 1) == 1), i = 1, n * n)], [n, n])
    else
       identity = P
    end if
    ! a preconditioner stated before is factorised once
    if (.not. allocated(stated) .or. .not. same(stated, identity)) then
       stated = identity
       M = stencil(identity)
       version = version + 1
       call M % versioned(version)
       inverse % fixed = .false.
       call inverse % state(M, host, u, n)
       inverse % fixed = .true.
    end if
    inverse % applied = 0
    if (tol == 0.0_dp) then
       call inverse % solve(b, x, achieved)
       b = x
       iterations = 0
       return
    end if
    solver = krylov(preconditioner=inverse, restart=limit, tolerance=tol)
    solver % max_iterations = 1
    call solver % state(stencil(K), host, u, n)
    call solver % solve(b, x, achieved)
    b = x
    select type (pc => solver % preconditioner)
    type is (counted_direct)
       iterations = pc % applied - 1      ! the last forms the candidate
    end select
    outcome = solver % result()
    if (.not. outcome % converged()) iterations = -iterations
  contains
    logical function same(a, b)
      real(dp), intent(in) :: a(:,:), b(:,:)
      same = all(shape(a) == shape(b))
      if (same) same = all(a == b)
    end function same
  end subroutine solved

  subroutine counted_state(this, action, context, unknown_domain, num_unknowns, num_components, coupling, &
       & stored_inputs)
    class(counted_direct)        , intent(inout)        :: this
    class(operation)             , intent(in)           :: action
    class(directed_graph)        , intent(in)           :: context
    type(graph)                  , intent(in)           :: unknown_domain
    integer                      , intent(in)           :: num_unknowns
    integer                      , intent(in), optional :: num_components
    class(directed_graph)        , intent(in), optional :: coupling
    type(stored_field)           , intent(in), optional :: stored_inputs(:)
    if (this % fixed) return
    call this % dense_direct % state(action, context, unknown_domain, num_unknowns, num_components, coupling, &
         & stored_inputs)
  end subroutine counted_state

  subroutine counted_solve(this, rhs, x, achieved)
    class(counted_direct), intent(inout) :: this
    real(dp)             , intent(in)    :: rhs(:)
    real(dp)             , intent(inout) :: x(:)
    real(dp)             , intent(out)   :: achieved
    this % applied = this % applied + 1
    call this % dense_direct % solve(rhs, x, achieved)
  end subroutine counted_solve

  ! The instants t, the rows of the scheme on them and its rule, all
  ! from the family: a BDF row determines the rate from the slope of
  ! the interpolant through the instants, an Adams row the rate below
  ! from the quadrature of the rate over the step; the step quadrature
  ! of the family is the rule of the integrals of L. The first steps
  ! take the family of the order the instants behind allow.
  subroutine placed(this, t)
    class(scheme_lagrangian), intent(inout) :: this
    real(dp)                , intent(in)    :: t(0:)
    type(derivative_terms), allocatable :: dt(:), weight(:)
    class(family), allocatable :: step
    integer, allocatable :: offset(:), tail(:), instant(:)
    real(dp), allocatable :: w(:)
    integer :: k, e, head, order
    logical :: is_bdf
    this % t = t
    dt = [(derivative_terms(t(k) - t(k - 1), 0), k = 1, size(t) - 1)]
    call this % scheme_family % row_pattern(1, 1, offset, tail)
    is_bdf = size(offset) > 0
    order  = merge(size(offset) - 1, 0, is_bdf)
    if (.not. is_bdf) then
       call this % scheme_family % row_pattern(0, 1, offset, tail)
       if (size(offset) == 0) error stop 'sketch_discrete: a staged family (DIRK) or Newmark is the agent''s work'
       order = size(offset) - 1
    end if
    if (allocated(this % row)) deallocate(this % row)
    allocate(this % row(size(t) - 1))
    allocate(w(0:size(t) - 1), source=0.0_dp)
    do k = 1, size(t) - 1
       if (allocated(step)) deallocate(step)
       if (is_bdf) then
          allocate(step, source=bdf(min(order, k)))
       else
          allocate(step, source=adams(min(order, k)))
       end if
       head = merge(1, 0, is_bdf)
       call step % row_pattern(head, 1, offset, tail)
       associate (r => this % row(k))
         r % offset = [0, offset]
         r % upper  = [head, tail]
         r % c      = [-1.0_dp, (value(step % edge_coefficient(dt(1:k), k - offset(e), k, tail(e), head)) &
              & * value(dt(k))**(tail(e) - head), e = 1, size(offset))]
         ! scaled as the rows of the first-order backward scheme were
         r % c = r % c * value(dt(k))**max(0, head - minval(tail))
       end associate
       call step % step_quadrature(dt(1:k), k, weight, instant=instant)
       w(instant) = w(instant) + [(value(weight(e)) * value(dt(k)), e = 1, size(weight))]
    end do
    this % rule = quadrature_rule(pack(t, w /= 0.0_dp), pack(w, w /= 0.0_dp))
  end subroutine placed

end module sketch_discrete
