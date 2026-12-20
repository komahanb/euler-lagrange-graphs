!=====================================================================!
! Module that states the stationarity of a Lagrangian in a basis of
! functions on its manifold. Every field of time, a multiplier as a
! state, is expanded in the functions of the basis,
!
!      q(t) = sum over k of c_k phi_k(t),
!
! and the stationarity is taken in the coefficients and the numbers,
!
!      dL/dc_(q,j)    = int sum over r of dl/dq^(r) phi_j^(r) dt + ends
!      d2L/dc_j dc'_k = int sum over r, s of
!                       phi_j^(r) d2l/dq^(r) dq'^(s) phi_k^(s) dt + ends.
!
! The laws on a face of time are paired with the momenta of L there,
! which the variation integrated by parts leaves at the ends,
!
!      lambda_ic = +- sum over r of (-D)^r dl/dq^(k+r+1),
!
! so that the system is square: a condition on the k-th rate of a state
! has the coefficient of the variation of that rate for its multiplier.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_basis

  use util_precision              , only : dp
  use graph_fractal               , only : graph
  use view_directed               , only : directed_graph
  use view_directed_stored        , only : stored_directed_graph
  use field_calculus              , only : field
  use field_stored                , only : stored_field
  use token_identity              , only : token
  use operation_action            , only : operation, binding, bound_real_vector
  use operation_reference_element , only : quadrature_rule, CELL_SEGMENT
  use operation_expression        , only : expression, expression_vertex, VERTEX_CONSTANT, FIRST_COORDINATE
  use operation_expression        , only : VERTEX_LEAF, VERTEX_SUM, VERTEX_DIFFERENCE, VERTEX_PRODUCT, VERTEX_QUOTIENT
  use operation_expression        , only : VERTEX_INTEGER_POWER, VERTEX_DERIVATIVE
  use operation_expression        , only : ARGUMENT_STATE, ARGUMENT_MULTIPLIER
  use operation_expression        , only : unknown, jet_form, on_domain, partial_derivative, partial_in_design
  use operation_expression        , only : boundary_terms, constant
  use operation_expression        , only : operator(+), operator(-), operator(*), operator(/)
  use operation_field             , only : continuous_field, WHOLE, TIME_FACE, TIME_FACTOR
  use operation_field             , only : operator(+), operator(-), operator(*)
  use operation_functional        , only : functional_sum
  use operation_manifold          , only : continuous_manifold
  use operation_pairing           , only : stated_term

  implicit none

  private
  public :: manifold_basis, polynomial_basis, basis_stationarity

  !-------------------------------------------------------------------!
  ! Type that every basis of functions of time on a manifold extends:
  ! their number, their rates at a time, the field of coefficients, and
  ! the rule of an integral of a product of them
  !-------------------------------------------------------------------!

  type, abstract :: manifold_basis
     real(dp) :: from = 0.0_dp, to = 1.0_dp
   contains
     procedure(basis_count) , deferred :: count
     procedure(basis_values), deferred :: values
     procedure(basis_field) , deferred :: field
     procedure(basis_rule)  , deferred :: integration_rule
     procedure(basis_raised), deferred :: raised
  end type manifold_basis

  abstract interface

     pure integer function basis_count(this)
       import :: manifold_basis
       class(manifold_basis), intent(in) :: this
     end function basis_count

     pure function basis_values(this, t, rate) result(v)
       import :: manifold_basis, dp
       class(manifold_basis), intent(in) :: this
       real(dp)             , intent(in) :: t
       integer              , intent(in) :: rate
       real(dp), allocatable             :: v(:)
     end function basis_values

     function basis_field(this, c, manifold) result(f)
       import :: manifold_basis, continuous_manifold, continuous_field, dp
       class(manifold_basis)    , intent(in) :: this
       real(dp)                 , intent(in) :: c(:)
       type(continuous_manifold), intent(in) :: manifold
       type(continuous_field)                :: f
     end function basis_field

     ! the rule on the interval exact for an integrand of as many
     ! factors of the basis, times a polynomial in time of the degree
     ! given; below zero, the integrand is no polynomial
     function basis_rule(this, factors, degree) result(rule)
       import :: manifold_basis, quadrature_rule
       class(manifold_basis), intent(in) :: this
       integer              , intent(in) :: factors, degree
       type(quadrature_rule)             :: rule
     end function basis_rule

     ! the basis of as many functions more
     function basis_raised(this, by) result(more)
       import :: manifold_basis
       class(manifold_basis), intent(in)  :: this
       integer              , intent(in)  :: by
       class(manifold_basis), allocatable :: more
     end function basis_raised

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the polynomials of Legendre of degree zero to
  ! degree on the interval
  !-------------------------------------------------------------------!

  type, extends(manifold_basis) :: polynomial_basis
     integer :: degree = 0
   contains
     procedure :: count            => polynomial_count
     procedure :: values           => polynomial_values
     procedure :: field            => polynomial_field
     procedure :: integration_rule => polynomial_rule
     procedure :: raised           => polynomial_raised
  end type polynomial_basis

  ! The point z the second partials were last formed at, which a
  ! preconditioner of the jacobian reads
  type :: basis_record
     real(dp), allocatable :: at(:)
  end type basis_record

  ! Where a term of L is measured: over the interval, at a time, or
  ! once, on the design
  integer, parameter, public :: OVER_TIME = 1, AT_TIME = 2, ONCE = 3

  ! The blocks of the unknowns
  integer, parameter :: MULTIPLIERS = 1, STATES = 2, DESIGNS = 3

  type :: basis_term
     type(expression)      :: integrand
     integer               :: measured = OVER_TIME
     real(dp)              :: time     = 0.0_dp
     type(quadrature_rule) :: rule
     integer               :: factors = 0, degree = 0
  end type basis_term

  ! A component of the tuple: a field and its rate, or a number
  type :: basis_component
     integer :: block  = STATES
     integer :: field  = 0
     integer :: rate   = 0
     integer :: first  = 0
     logical :: number = .false.
  end type basis_component

  ! A condition on a face of time: its momentum, read at the time
  type :: basis_momentum
     character(len=32) :: name = ''
     type(expression)  :: momentum
     real(dp)          :: time = 0.0_dp
  end type basis_momentum

  !-------------------------------------------------------------------!
  ! Type that models the stationarity of a Lagrangian in a basis, an
  ! operation on z, the coefficients of every field in turn and then
  ! the numbers: apply is dL/dz, explicit_jacobian the entries of
  ! d2L/dz2, and leading_jacobian those of the partials of highest rate
  ! of each law in each unknown
  !-------------------------------------------------------------------!

  type, extends(operation) :: basis_stationarity
     class(manifold_basis), allocatable :: basis
     type(basis_record)   , pointer     :: record => null()
     type(continuous_manifold)          :: manifold
     type(basis_term)     , allocatable :: term(:)
     type(basis_component), allocatable :: component(:)
     type(basis_momentum) , allocatable :: condition(:)
     character(len=32)    , allocatable :: names(:)
     integer              , allocatable :: first(:)
     integer                            :: num_fields = 0, num_numbers = 0
     type(expression)                   :: tuple
     type(expression)     , allocatable :: partial(:,:), second(:,:,:)
     logical              , allocatable :: absent(:,:), absent_second(:,:,:), leads(:,:,:)
   contains
     procedure :: name              => basis_name
     procedure :: domain            => basis_domain
     procedure :: apply             => basis_apply
     procedure :: explicit_jacobian => basis_jacobian
     procedure :: leading_jacobian  => basis_leading_jacobian
     procedure :: num_unknowns      => basis_num_unknowns
     procedure :: variation         => basis_variation
     procedure :: decrease          => basis_decrease
     procedure :: solution          => basis_solution
     procedure :: restated_in       => basis_restated_in
     procedure :: num_expanded      => basis_num_expanded
     procedure :: tuple_at
     procedure, private :: system
     procedure, private :: partial_of
     procedure, private :: leading_of
  end type basis_stationarity

  interface basis_stationarity
     module procedure stationarity_in_basis
  end interface basis_stationarity

contains

  !===================================================================!
  ! Returns the number of the polynomials
  !===================================================================!

  pure integer function polynomial_count(this)

    class(polynomial_basis), intent(in) :: this

    polynomial_count = this % degree + 1

  end function polynomial_count

  !===================================================================!
  ! Returns the rate of every polynomial at a time, by the recurrences
  ! of Legendre's polynomials and of their derivatives,
  !
  !      (k+1) P_(k+1)^(r) = (2k+1) (x P_k^(r) + r P_k^(r-1))
  !                          - k P_(k-1)^(r)
  !===================================================================!

  pure function polynomial_values(this, t, rate) result(v)

    class(polynomial_basis), intent(in) :: this
    real(dp)               , intent(in) :: t
    integer                , intent(in) :: rate
    real(dp), allocatable               :: v(:)

    real(dp) :: below(0:this % degree), p(0:this % degree), x
    integer  :: k, r

    x = (2.0_dp * t - this % from - this % to) / (this % to - this % from)
    below = 0.0_dp
    do r = 0, rate
       p    = 0.0_dp
       p(0) = merge(1.0_dp, 0.0_dp, r == 0)
       if (this % degree > 0) p(1) = x * p(0) + real(r, dp) * below(0)
       do k = 1, this % degree - 1
          p(k + 1) = (real(2 * k + 1, dp) * (x * p(k) + real(r, dp) * below(k)) - real(k, dp) * p(k - 1)) / real(k + 1, dp)
       end do
       below = p
    end do
    v = p * (2.0_dp / (this % to - this % from))**rate

  end function polynomial_values

  !===================================================================!
  ! Returns the field of coefficients c on the manifold
  !===================================================================!

  function polynomial_field(this, c, manifold) result(f)

    class(polynomial_basis)  , intent(in) :: this
    real(dp)                 , intent(in) :: c(:)
    type(continuous_manifold), intent(in) :: manifold
    type(continuous_field)                :: f

    type(continuous_field) :: t, x, before, p, after
    integer                :: k

    t      = manifold % coordinate('t')
    x      = (2.0_dp / (this % to - this % from)) * t - (this % from + this % to) / (this % to - this % from)
    before = continuous_field(manifold, [1.0_dp])
    f      = c(1) * before
    if (size(c) == 1) return
    p = x
    f = f + c(2) * p
    do k = 1, size(c) - 2
       after  = (real(2 * k + 1, dp) / real(k + 1, dp)) * (x * p) - (real(k, dp) / real(k + 1, dp)) * before
       f      = f + c(k + 2) * after
       before = p
       p      = after
    end do

  end function polynomial_field

  function polynomial_raised(this, by) result(more)

    class(polynomial_basis), intent(in) :: this
    integer                , intent(in) :: by
    class(manifold_basis), allocatable  :: more

    allocate(more, source=polynomial_basis(from=this % from, to=this % to, degree=this % degree + by))

  end function polynomial_raised

  !===================================================================!
  ! Returns Gauss's rule exact for the product, of the fewest points;
  ! for an integrand that is no polynomial in time, three points for
  ! each function of the basis
  !===================================================================!

  function polynomial_rule(this, factors, degree) result(rule)

    class(polynomial_basis), intent(in) :: this
    integer                , intent(in) :: factors, degree
    type(quadrature_rule)               :: rule

    if (degree < 0) then
       rule = quadrature_rule(CELL_SEGMENT, 3 * this % count())
    else
       rule = quadrature_rule(CELL_SEGMENT, (factors * this % degree + degree) / 2 + 1)
    end if
    rule % point  = this % from + (this % to - this % from) * rule % point
    rule % weight = (this % to - this % from) * rule % weight

  end function polynomial_rule

  !===================================================================!
  ! Returns the stationarity of a Lagrangian in a basis: its pairings
  ! as the discretization reads them and its objective. Invalid input:
  ! a manifold with a region of space; a law on a face of space; an
  ! inequality; a smooth maximum; a condition on a face of time that
  ! reads several rates, whose multiplier is then no one momentum.
  !===================================================================!

  function stationarity_in_basis(stated, basis, objective) result(this)

    type(stated_term)    , intent(in)           :: stated(:)
    class(manifold_basis), intent(in)           :: basis
    type(functional_sum) , intent(in), optional :: objective
    type(basis_stationarity)                    :: this

    type(expression)              :: density, equation
    type(token)      , allocatable :: declared(:)
    integer          , allocatable :: numbered(:)
    logical                        :: begun
    integer                        :: k, i, m, f, r, u, v, n, whole_law

    whole_law = 0
    do k = 1, size(stated)
       if (stated(k) % manifold % part == WHOLE) whole_law = k
    end do
    if (whole_law == 0) error stop 'operation_basis: the stationarity in a basis is of a law on the manifold'
    this % manifold = stated(whole_law) % manifold
    if (this % manifold % with_space .or. .not. this % manifold % with_time) error stop &
         & 'operation_basis: the stationarity in a basis of functions of time is on a manifold of time'
    allocate(this % basis, source=basis)
    this % basis % from = this % manifold % span % a
    this % basis % to   = this % manifold % span % b
    allocate(this % term(0), this % condition(0))

    ! the states the laws read keep their number, the multipliers are
    ! numbered after them
    this % num_fields = 0
    do k = 1, size(stated)
       do i = 1, size(stated(k) % equation)
          this % num_fields = max(this % num_fields, highest_field(jet_form(stated(k) % equation(i) % component(1))))
       end do
    end do
    if (present(objective)) then
       do i = 1, objective % num_pieces()
          this % num_fields = max(this % num_fields, highest_field(jet_form(objective % piece(i) % component(1))))
       end do
    end if
    allocate(this % names(this % num_fields))
    do f = 1, this % num_fields
       this % names(f) = this % manifold % unknown_name(f)
    end do
    n = this % num_fields
    allocate(declared(0), numbered(0))

    ! the terms over the interval: the objective, then each law of the
    ! manifold paired with its multiplier
    begun = .false.
    if (present(objective)) then
       do i = 1, objective % num_pieces()
          associate (piece => objective % piece(i))
            if (piece % weight > 0.0_dp .or. piece % windowed .or. allocated(piece % integrand)) error stop &
                 & 'operation_basis: an objective in a basis is of integrals over the whole interval and its ends'
            equation = jet_form(piece % component(1))
            if (piece % integrated_part == TIME_FACE) then
               call appended(equation, AT_TIME, piece % integrated_time)
            else if (piece % integrated_part == WHOLE .or. piece % integrated_part == TIME_FACTOR) then
               call appended(equation, OVER_TIME, 0.0_dp)
               call summed(equation)
            else
               error stop 'operation_basis: an objective in a basis is of integrals over the interval and its ends'
            end if
          end associate
       end do
    end if
    do k = 1, size(stated)
       if (stated(k) % inequality) error stop 'operation_basis: a law in a basis is an equality'
       if (stated(k) % manifold % part /= WHOLE) cycle
       m = first_of(k)
       do i = 1, size(stated(k) % equation)
          equation = unknown(m + i - 1) * jet_form(stated(k) % equation(i) % component(1))
          call appended(equation, OVER_TIME, 0.0_dp)
          call summed(equation)
       end do
    end do

    ! the conditions on the faces of time, each with its momentum, and
    ! the laws on the design, each with a number
    do k = 1, size(stated)
       if (stated(k) % manifold % part == WHOLE) cycle
       if (stated(k) % manifold % is_time_face()) then
          do i = 1, size(stated(k) % equation)
             call conditioned(stated(k), jet_form(stated(k) % equation(i) % component(1)))
          end do
       else if (stated(k) % manifold % is_design_factor()) then
          m = first_of(k)
          do i = 1, size(stated(k) % equation)
             call appended(unknown(m + i - 1) * jet_form(stated(k) % equation(i) % component(1)), ONCE, 0.0_dp)
          end do
       else
          error stop 'operation_basis: a law in a basis is on the manifold, a face of time or the design'
       end if
    end do

    ! the tuple that contains every term's, and its components
    this % tuple = this % term(1) % integrand
    do m = 2, size(this % term)
       this % tuple = this % tuple + this % term(m) % integrand
    end do
    call this % tuple % share_arguments(this % tuple)
    call laid_out()
    n = size(this % component)
    allocate(this % partial(size(this % term), n), this % second(size(this % term), n, n))
    allocate(this % absent(size(this % term), n), this % absent_second(size(this % term), n, n))
    do m = 1, size(this % term)
       do u = 1, n
          this % partial(m, u) = this % partial_of(this % term(m) % integrand, u)
          this % absent(m, u)  = zero(this % partial(m, u))
          do v = 1, n
             this % second(m, u, v)        = this % partial_of(this % partial(m, u), v)
             this % absent_second(m, u, v) = zero(this % second(m, u, v))
          end do
       end do
       if (this % term(m) % measured == OVER_TIME) call measured_by(m)
    end do
    this % leads = reshape([(((this % leading_of(m, u, v), m = 1, size(this % term)), u = 1, n), v = 1, n)], &
         & [size(this % term), n, n])
    allocate(this % record)
    call this % declare_arguments(1)

  contains

    ! the sum of the terms over the interval
    subroutine summed(x)
      type(expression), intent(in) :: x
      if (begun) then
         density = density + x
      else
         density = x
      end if
      begun = .true.
    end subroutine summed

    subroutine appended(x, measured, time)
      type(expression), intent(in) :: x
      integer         , intent(in) :: measured
      real(dp)        , intent(in) :: time
      type(basis_term) :: term
      term % integrand = x
      term % measured  = measured
      term % time      = time
      this % term = [this % term, term]
    end subroutine appended

    ! the number of the first component of the multiplier of law k, the
    ! one of an earlier law where they share the multiplier
    integer function first_of(k) result(at)
      integer, intent(in) :: k
      integer :: j
      do j = 1, size(declared)
         if (.not. declared(j) % matches(stated(k) % multiplier % declaration)) cycle
         at = numbered(j)
         return
      end do
      at       = size(this % names) + 1
      declared = [declared, stated(k) % multiplier % declaration]
      numbered = [numbered, at]
      do j = 1, size(stated(k) % equation)
         this % names = [character(len=32) :: this % names, stated(k) % multiplier % name]
      end do
    end function first_of

    ! a condition at an end: the one rate it reads, the momentum of L
    ! along the variation of that rate over the condition's slope, and
    ! their product a term at the end
    subroutine conditioned(law, equation)
      type(stated_term), intent(in) :: law
      type(expression) , intent(in) :: equation
      type(expression), allocatable :: ends(:)
      type(expression)     :: slope
      type(basis_momentum) :: condition
      integer :: f, r, found, rate
      found = 0
      rate  = 0
      do f = 1, this % num_fields
         do r = 0, equation % highest_degree_along(FIRST_COORDINATE, f)
            if (zero(partial_derivative(equation, f, r))) cycle
            if (found > 0) error stop 'operation_basis: a condition on a face of time in a basis is on one rate of one &
                 &state, whose momentum is its multiplier'
            found = f
            rate  = r
            slope = partial_derivative(equation, f, r)
         end do
      end do
      if (found == 0) error stop 'operation_basis: a condition on a face of time reads a state'
      ends = boundary_terms(density, found)
      if (rate + 1 > size(ends)) error stop 'operation_basis: a condition on a face of time is on a rate below the &
           &highest the laws read'
      condition % name = law % multiplier % name
      condition % time = law % manifold % face_value
      if (condition % time == this % manifold % span % a) then
         condition % momentum = ends(rate + 1) / slope
      else
         condition % momentum = constant(-1.0_dp) * ends(rate + 1) / slope
      end if
      this % condition = [this % condition, condition]
      call appended(condition % momentum * equation, AT_TIME, condition % time)
    end subroutine conditioned

    ! the components of the tuple, and the place of each in z: the
    ! coefficients of every field, then the numbers
    subroutine laid_out()
      type(basis_component) :: c
      integer :: f, r, j, at, d
      logical, allocatable :: once_alone(:)
      allocate(this % component(0), this % first(size(this % names)))
      allocate(once_alone(size(this % names)), source=.false.)
      do j = 1, size(stated)
         if (.not. stated(j) % manifold % is_design_factor()) cycle
         at = first_of(j)
         once_alone(at:at + size(stated(j) % equation) - 1) = .true.
      end do
      at = 1
      do f = 1, size(this % names)
         if (once_alone(f)) cycle
         this % first(f) = at
         do r = 0, this % tuple % highest_degree_along(FIRST_COORDINATE, f)
            c = basis_component(merge(STATES, MULTIPLIERS, f <= this % num_fields), f, r, at, .false.)
            this % component = [this % component, c]
         end do
         at = at + this % basis % count()
      end do
      this % num_numbers = 0
      do f = 1, size(this % names)
         if (.not. once_alone(f)) cycle
         this % first(f)  = at
         c = basis_component(MULTIPLIERS, f, 0, at, .true.)
         this % component = [this % component, c]
         at = at + 1
         this % num_numbers = this % num_numbers + 1
      end do
      if (.not. this % manifold % with_design) return
      do d = 1, size(this % manifold % design_parameter)
         c = basis_component(DESIGNS, d, 0, at, .true.)
         this % component   = [this % component, c]
         this % names       = [character(len=32) :: this % names, this % manifold % design_parameter(d) % name]
         this % first       = [this % first, at]
         this % num_numbers = this % num_numbers + 1
         at = at + 1
      end do
    end subroutine laid_out

    ! the product of the basis a term integrates: the sum of its
    ! degrees in each component, and its degree in time. A polynomial of
    ! the unknowns of degree n has no partial of order n + 1 in any of
    ! them, so that its own degree bounds the partials formed
    subroutine measured_by(m)
      integer, intent(in) :: m
      type(expression) :: x
      integer :: u, d, factors, degree, highest

      factors = 0
      degree  = this % term(m) % integrand % polynomial_degree(FIRST_COORDINATE)
      highest = degree_in_unknowns(this % term(m) % integrand)

      if (highest < 0) degree = -1

      ! the partials in each component, until one is zero
      if (degree >= 0) then
         do u = 1, size(this % component)
            if (this % component(u) % number) cycle
            x = this % term(m) % integrand
            do d = 0, highest
               if (zero(x)) exit
               x = this % partial_of(x, u)
            end do
            if (.not. zero(x)) degree = -1
            factors = factors + max(d - 1, 0)
         end do
      end if

      this % term(m) % factors = factors
      this % term(m) % degree  = degree
      this % term(m) % rule    = this % basis % integration_rule(factors, degree)
    end subroutine measured_by

  end function stationarity_in_basis

  !===================================================================!
  ! Returns the highest number of a state an expression reads
  !===================================================================!

  integer function highest_field(x)

    type(expression), intent(in) :: x

    integer :: f

    highest_field = 0
    f = 0
    do
       f = f + 1
       if (f > 1000) return
       if (x % highest_degree_along(FIRST_COORDINATE, f) >= 0) highest_field = f
    end do

  end function highest_field

  !===================================================================!
  ! Returns the degree of an expression as a polynomial of its unknowns
  ! together, the states, their rates and the multipliers, minus one
  ! where it is none
  !
  !      w u**2 u_t        degree 3
  !      cosh(u)           no polynomial: -1
  !===================================================================!

  integer function degree_in_unknowns(x) result(degree)

    type(expression), intent(in) :: x

    type(expression_vertex), allocatable :: v(:)
    integer                , allocatable :: of(:)
    integer                              :: k, a, b

    v = x % vertices()

    allocate(of(size(v)))

    ! each vertex's degree from those of its operands, which precede it
    do k = 1, size(v)

       a = 0
       b = 0
       if (v(k) % first  > 0) a = of(v(k) % first)
       if (v(k) % second > 0) b = of(v(k) % second)

       select case (v(k) % kind)

       ! an unknown is of degree one; a coordinate or a design, zero
       case (VERTEX_LEAF)
          of(k) = merge(1, 0, v(k) % position == ARGUMENT_STATE .or. v(k) % position == ARGUMENT_MULTIPLIER)

       case (VERTEX_CONSTANT)
          of(k) = 0

       case (VERTEX_SUM, VERTEX_DIFFERENCE)
          of(k) = merge(-1, max(a, b), a < 0 .or. b < 0)

       case (VERTEX_PRODUCT)
          of(k) = merge(-1, a + b, a < 0 .or. b < 0)

       ! a polynomial only over a divisor free of the unknowns
       case (VERTEX_QUOTIENT)
          of(k) = merge(a, -1, b == 0)

       ! a polynomial only by a power that is not negative
       case (VERTEX_INTEGER_POWER)
          of(k) = merge(-1, a * nint(v(k) % coefficient), a < 0 .or. (a > 0 .and. v(k) % coefficient < 0.0_dp))

       case (VERTEX_DERIVATIVE)
          of(k) = a

       ! any other function, a polynomial only of what is free of the
       ! unknowns
       case default
          of(k) = merge(0, -1, a == 0 .and. b == 0)

       end select

    end do

    degree = of(size(v))

  end function degree_in_unknowns

  !===================================================================!
  ! Returns whether an expression is the constant zero
  !===================================================================!

  logical function zero(x)

    type(expression), intent(in) :: x

    type(expression_vertex), allocatable :: v(:)

    v    = x % vertices()
    zero = size(v) == 1
    if (zero) zero = v(1) % kind == VERTEX_CONSTANT .and. v(1) % coefficient == 0.0_dp

  end function zero

  !===================================================================!
  ! Returns the partial of an expression in a component of the tuple,
  ! on the tuple
  !===================================================================!

  function partial_of(this, x, u) result(p)

    class(basis_stationarity), intent(in) :: this
    type(expression)         , intent(in) :: x
    integer                  , intent(in) :: u
    type(expression)                      :: p

    associate (c => this % component(u))
      if (c % block == DESIGNS) then
         p = partial_in_design(x, c % field)
      else
         p = partial_derivative(x, c % field, c % rate)
      end if
    end associate
    if (.not. zero(p)) p = on_domain(p, this % tuple)

  end function partial_of

  !===================================================================!
  ! Returns whether the second partial (u, v) of term m is of the
  ! leading part: of the terms measured where m is, of the highest sum
  ! of rates, over the partners of the law where one of the two is a
  ! multiplier, so that each law keeps its principal part, and over the
  ! pair of blocks otherwise
  !===================================================================!

  logical function leading_of(this, m, u, v) result(leading)

    class(basis_stationarity), intent(in) :: this
    integer                  , intent(in) :: m, u, v

    integer :: i, j, k, top, law, other

    leading = .false.
    if (this % absent_second(m, u, v)) return
    associate (c => this % component)
      law = 0
      if (c(u) % block /= c(v) % block) then
         if (c(u) % block == MULTIPLIERS) law = u
         if (c(v) % block == MULTIPLIERS) law = v
      end if
      other = merge(v, u, law == u)
      top   = -1
      do k = 1, size(this % term)
         if (this % term(k) % measured /= this % term(m) % measured) cycle
         if (this % term(k) % time /= this % term(m) % time) cycle
         do i = 1, size(c)
            if (law > 0 .and. i /= law) cycle
            if (law == 0 .and. c(i) % block /= c(u) % block) cycle
            do j = 1, size(c)
               if (c(j) % block /= merge(c(other) % block, c(v) % block, law > 0)) cycle
               if (.not. this % absent_second(k, i, j)) top = max(top, c(i) % rate + c(j) % rate)
            end do
         end do
      end do
      leading = c(u) % rate + c(v) % rate == top
    end associate

  end function leading_of

  pure function basis_name(this) result(name)

    class(basis_stationarity), intent(in) :: this
    character(len=:), allocatable         :: name

    associate (u1 => this); end associate
    name = 'stationarity in a basis'

  end function basis_name

  subroutine basis_domain(this, input_graph, domain, num_entries)

    class(basis_stationarity), intent(in)  :: this
    class(directed_graph)    , intent(in)  :: input_graph
    type(graph)              , intent(out) :: domain
    integer                  , intent(out) :: num_entries

    associate (u1 => this); end associate
    domain      = input_graph % vertex_set()
    num_entries = input_graph % num_vertices()

  end subroutine basis_domain

  !===================================================================!
  ! Returns the number of the coefficients and the numbers
  !===================================================================!

  pure integer function basis_num_unknowns(this) result(n)

    class(basis_stationarity), intent(in) :: this

    n = this % first(size(this % first)) + this % basis % count() - 1
    if (this % num_numbers > 0) n = maxval(this % component % first, mask=this % component % number)

  end function basis_num_unknowns

  !===================================================================!
  ! Returns the number of the fields the basis expands
  !===================================================================!

  pure integer function basis_num_expanded(this) result(n)

    class(basis_stationarity), intent(in) :: this

    n = (this % num_unknowns() - this % num_numbers) / this % basis % count()

  end function basis_num_expanded

  !===================================================================!
  ! States the same Lagrangian in another basis: the places of the
  ! unknowns and the rules of the terms
  !===================================================================!

  subroutine basis_restated_in(this, basis)

    class(basis_stationarity), intent(inout) :: this
    class(manifold_basis)    , intent(in)    :: basis

    integer  :: was, now, u, f, m, expanded
    real(dp) :: from, to

    expanded = this % num_expanded()
    was  = this % basis % count()
    from = this % basis % from
    to   = this % basis % to
    deallocate(this % basis)
    allocate(this % basis, source=basis)
    this % basis % from = from
    this % basis % to   = to
    now  = basis % count()
    do u = 1, size(this % component)
       this % component(u) % first = moved(this % component(u) % first)
    end do
    do f = 1, size(this % first)
       this % first(f) = moved(this % first(f))
    end do
    do m = 1, size(this % term)
       if (this % term(m) % measured == OVER_TIME) this % term(m) % rule = &
            & this % basis % integration_rule(this % term(m) % factors, this % term(m) % degree)
    end do

  contains

    integer function moved(at)
      integer, intent(in) :: at
      if (at > expanded * was) then
         moved = at + expanded * (now - was)
      else
         moved = 1 + ((at - 1) / was) * now
      end if
    end function moved

  end subroutine basis_restated_in

  !===================================================================!
  ! Evaluates the tuple and the design of z at a time
  !===================================================================!

  subroutine tuple_at(this, z, t, q, s)

    class(basis_stationarity), intent(in)  :: this
    real(dp)                 , intent(in)  :: z(:), t
    real(dp), allocatable    , intent(out) :: q(:), s(:)

    integer  :: u, n
    real(dp) :: value

    n = this % basis % count()
    allocate(q(this % tuple % num_components()), s(max(1, this % tuple % num_designs())), source=0.0_dp)
    do u = 1, size(this % component)
       associate (c => this % component(u))
         if (c % number) then
            value = z(c % first)
         else
            value = dot_product(this % basis % values(t, c % rate), z(c % first:c % first + n - 1))
         end if
         if (c % block == DESIGNS) then
            if (c % field <= size(s)) s(c % field) = value
         else
            q(this % tuple % offset_of_field(c % field) + c % rate + 1) = value
         end if
       end associate
    end do

  end subroutine tuple_at

  !===================================================================!
  ! Forms the stationarity g at z, against the functions of the basis
  ! or of a test basis, and the second partials h, whole or the leading
  ! part
  !===================================================================!

  subroutine system(this, z, g, h, leading, test)

    class(basis_stationarity), intent(in)            :: this
    real(dp)                 , intent(in)            :: z(:)
    real(dp), allocatable    , intent(out), optional :: g(:), h(:,:)
    logical                  , intent(in) , optional :: leading
    class(manifold_basis)    , intent(in) , optional :: test

    class(manifold_basis), allocatable :: against
    type(quadrature_rule)              :: rule
    real(dp), allocatable              :: q(:), s(:), bu(:), bv(:)
    integer , allocatable              :: first(:)
    real(dp)                           :: value
    integer                            :: m, l, u, v, n, nt, a, total
    logical                            :: part

    n = this % basis % count()
    if (present(test)) then
       allocate(against, source=test)
    else
       allocate(against, source=this % basis)
    end if
    against % from = this % basis % from
    against % to   = this % basis % to
    nt = against % count()
    part = .false.
    if (present(leading)) part = leading
    ! the places of the rows, the numbers after the coefficients
    first = this % component % first
    do u = 1, size(first)
       first(u) = 1 + ((first(u) - 1) / n) * nt
       if (this % component(u) % number) first(u) = this % component(u) % first + &
            & ((this % num_unknowns() - this % num_numbers) / n) * (nt - n)
    end do
    total = this % num_unknowns() + ((this % num_unknowns() - this % num_numbers) / n) * (nt - n)
    if (present(g)) allocate(g(total), source=0.0_dp)
    if (present(h)) allocate(h(total, total), source=0.0_dp)

    do m = 1, size(this % term)
       select case (this % term(m) % measured)
       case (OVER_TIME)
          rule = this % term(m) % rule
          if (present(test)) rule = against % integration_rule(this % term(m) % factors, this % term(m) % degree)
       case default
          rule % point  = reshape([merge(this % term(m) % time, this % basis % from, &
               & this % term(m) % measured == AT_TIME)], [1, 1])
          rule % weight = [1.0_dp]
       end select
       do l = 1, size(rule % weight)
          associate (t => rule % point(1, l), w => rule % weight(l))
            call this % tuple_at(z, t, q, s)
            do u = 1, size(this % component)
               if (this % absent(m, u)) cycle
               call functions(u, t, bu)
               if (present(g)) then
                  value = this % partial(m, u) % value_on(q, s, [t])
                  g(first(u):first(u) + size(bu) - 1) = g(first(u):first(u) + size(bu) - 1) + w * value * bu
               end if
               if (.not. present(h)) cycle
               do v = 1, size(this % component)
                  if (this % absent_second(m, u, v)) cycle
                  if (part .and. .not. this % leads(m, u, v)) cycle
                  call functions(v, t, bv)
                  value = w * this % second(m, u, v) % value_on(q, s, [t])
                  do a = 1, size(bv)
                     h(first(u):first(u) + size(bu) - 1, first(v) + a - 1) = &
                          & h(first(u):first(u) + size(bu) - 1, first(v) + a - 1) + value * bu * bv(a)
                  end do
               end do
            end do
          end associate
       end do
    end do

  contains

    subroutine functions(u, t, by)
      integer              , intent(in)  :: u
      real(dp)             , intent(in)  :: t
      real(dp), allocatable, intent(out) :: by(:)
      if (this % component(u) % number) then
         by = [1.0_dp]
      else
         by = against % values(t, this % component(u) % rate)
      end if
    end subroutine functions

  end subroutine system

  !===================================================================!
  ! Applies the stationarity at the coefficients and numbers bound
  !===================================================================!

  subroutine basis_apply(this, input_graph, inputs, output)

    class(basis_stationarity), intent(in)           :: this
    class(directed_graph)    , intent(in)           :: input_graph
    type(binding)            , intent(in), optional :: inputs(:)
    class(field), allocatable, intent(inout)        :: output

    type(stored_field)    :: residual
    real(dp), allocatable :: z(:), g(:)

    if (.not. present(inputs)) error stop 'operation_basis: the stationarity is applied at coefficients'
    call bound_real_vector(inputs, this % argument(1), z)
    call this % system(z, g=g)
    residual = stored_field(this % name(), input_graph % vertex_set(), input_graph % num_vertices())
    call residual % set_real_vector(g)
    if (allocated(output)) deallocate(output)
    allocate(output, source=residual)

  end subroutine basis_apply

  !===================================================================!
  ! Return the entries of the second partials, and of their leading
  ! part
  !===================================================================!

  subroutine basis_jacobian(this, input_graph, inputs, which, rows, columns, weights, jacobian_defined)

    class(basis_stationarity), intent(in)  :: this
    class(directed_graph)    , intent(in)  :: input_graph
    type(binding)            , intent(in)  :: inputs(:)
    integer                  , intent(in)  :: which
    integer , allocatable    , intent(out) :: rows(:), columns(:)
    real(dp), allocatable    , intent(out) :: weights(:)
    logical                  , intent(out) :: jacobian_defined

    real(dp), allocatable :: z(:), h(:,:)

    associate (u1 => input_graph, u2 => which); end associate
    call bound_real_vector(inputs, this % argument(1), z)
    this % record % at = z
    call this % system(z, h=h)
    call entries_of(h, rows, columns, weights)
    jacobian_defined = .true.

  end subroutine basis_jacobian

  subroutine basis_leading_jacobian(this, input_graph, inputs, which, rows, columns, weights, jacobian_defined)

    class(basis_stationarity), intent(in)  :: this
    class(directed_graph)    , intent(in)  :: input_graph
    type(binding)            , intent(in)  :: inputs(:)
    integer                  , intent(in)  :: which
    integer , allocatable    , intent(out) :: rows(:), columns(:)
    real(dp), allocatable    , intent(out) :: weights(:)
    logical                  , intent(out) :: jacobian_defined

    real(dp), allocatable :: z(:), h(:,:)

    associate (u1 => input_graph, u2 => which); end associate
    call bound_real_vector(inputs, this % argument(1), z)
    call this % system(z, h=h, leading=.true.)
    call entries_of(h, rows, columns, weights)
    jacobian_defined = .true.

  end subroutine basis_leading_jacobian

  pure subroutine entries_of(h, rows, columns, weights)

    real(dp)             , intent(in)  :: h(:,:)
    integer , allocatable, intent(out) :: rows(:), columns(:)
    real(dp), allocatable, intent(out) :: weights(:)

    integer :: i, j

    rows    = [((i, i = 1, size(h, 1)), j = 1, size(h, 2))]
    columns = [((j, i = 1, size(h, 1)), j = 1, size(h, 2))]
    weights = reshape(h, [size(h)])

  end subroutine entries_of

  !===================================================================!
  ! Returns the length of the stationarity of L at z against every
  ! function of a test basis
  !===================================================================!

  real(dp) function basis_variation(this, z, test) result(length)

    class(basis_stationarity), intent(in) :: this
    real(dp)                 , intent(in) :: z(:)
    class(manifold_basis)    , intent(in) :: test

    real(dp), allocatable :: g(:)

    call this % system(z, g=g, test=test)
    length = norm2(g)

  end function basis_variation

  !===================================================================!
  ! Returns the ratio the stationarity decreases by from one function
  ! of a test basis to the next, beyond the functions of the basis: the
  ! slope, by least squares, of the logarithm of its length over the
  ! fields
  !===================================================================!

  real(dp) function basis_decrease(this, z, test) result(ratio)

    class(basis_stationarity), intent(in) :: this
    real(dp)                 , intent(in) :: z(:)
    class(manifold_basis)    , intent(in) :: test

    real(dp), allocatable :: g(:), x(:), y(:)
    real(dp)              :: length
    integer               :: n, nt, j, f, fields

    call this % system(z, g=g, test=test)
    n      = this % basis % count()
    nt     = test % count()
    fields = this % num_expanded()
    allocate(x(0), y(0))
    do j = n + 1, nt
       length = norm2([(g((f - 1) * nt + j), f = 1, fields)])
       if (.not. length > epsilon(1.0_dp) * max(1.0_dp, maxval(abs(g)))) cycle
       x = [x, real(j, dp)]
       y = [y, log(length)]
    end do
    ratio = 1.0_dp
    if (size(x) < 2) return
    x = x - sum(x) / size(x)
    ratio = exp(dot_product(x, y) / dot_product(x, x))

  end function basis_decrease

  !===================================================================!
  ! Returns the fields of z on the manifold, one component for each
  ! unknown, then the momenta of the conditions, each under its name
  !===================================================================!

  function basis_solution(this, z) result(solution)

    class(basis_stationarity)     , intent(in)  :: this
    real(dp)                      , intent(in)  :: z(:)
    type(continuous_field)                      :: solution

    type(continuous_field), allocatable :: part(:)
    real(dp)              , allocatable :: q(:), s(:)
    integer                             :: f, k, u, n, m

    m = size(this % names)
    n = this % basis % count()
    allocate(part(m + size(this % condition)))
    do f = 1, m
       part(f) = continuous_field(this % manifold, [z(this % first(f))])
       do u = 1, size(this % component)
          if (this % component(u) % number .or. this % component(u) % first /= this % first(f)) cycle
          part(f) = this % basis % field(z(this % first(f):this % first(f) + n - 1), this % manifold)
          exit
       end do
    end do
    do k = 1, size(this % condition)
       call this % tuple_at(z, this % condition(k) % time, q, s)
       associate (momentum => on_domain(this % condition(k) % momentum, this % tuple))
         part(m + k) = continuous_field(this % manifold, [momentum % value_on(q, s, [this % condition(k) % time])])
       end associate
    end do
    solution                  = continuous_field(this % manifold, part)
    solution % component_name = [character(len=32) :: this % names, this % condition % name]

  end function basis_solution

end module operation_basis
