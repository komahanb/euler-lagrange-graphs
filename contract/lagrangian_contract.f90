!=====================================================================!
! The contract of the Lagrangian and of its minimizer. Locked: an
! implementation extends these types and never changes them.
!
! One Lagrangian, three blocks of unknowns: the multipliers, the states
! and the design. A rate (q_t) and a coordinate that moves with the
! design (an instant, a place) are unknowns of the states like any
! other. The Lagrangian is stated once, as integrands (expressions)
! measured over the manifold, at its start or end, or once, and two
! siblings realize the statement:
!
!                       lagrangian (the statement)
!                      /                           \
!     continuous_lagrangian                    discrete_lagrangian
!     continuous fields on the manifold        discrete fields on its points
!     function space: integrals, operators     vector space: sums, matrices
!
! Every partial, in any unknown of any block, is the one routine
! partial; a second partial is a partial of a partial. No routine
! names an adjoint or a tangent: the solution of the stationarity in
! the states and the stationarity in the multipliers along the design
! are rows of one system.
!
! An assembly is the Lagrangian of parts: assemble adds the terms of a
! part onto the unknowns of the same name, every other unknown its own.
!
! The hand-off to the minimizer is three readings of a Lagrangian at a
! point of its space: the stationarity, its right side; the second
! partials, the blocks of its matrix, each in its own form; and the
! leading part of each block, its preconditioner. The continuous
! sibling reads the leading part from its expressions and hands it
! down through discretize; the discrete sibling discretizes it as it
! discretizes the block, and the discrete minimizer preconditions its
! iterative solve with it, a part that does not depend on the points.
!
!      form of a block   zero          every second partial vanishes
!                                      symbolically
!                        dense         stored dense costs no more than
!                                      stored sparse
!                        sparse        its nonzeros fit the memory
!                        matrix-free   the product with a vector alone
!
! The minimizer is one Newton iteration on the stationarity, the same
! loop for both siblings; its step acts in the sibling's space. The
! axes of the step are its approximation, its construction, the form
! of each block, the elimination, the linear solve and the step
! control; the strategy treats the three blocks together (full), the
! design alone with the states and multipliers solved (reduced), or
! block by block (partitioned).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
module lagrangian_contract

  use iso_fortran_env     , only : int64
  use util_precision      , only : dp
  use operation_expression, only : expression, expression_vertex, partial_derivative, partial_in_design, on_domain, &
       & FIRST_COORDINATE
  use operation_expression, only : VERTEX_LEAF, VERTEX_CONSTANT, operator(+)
  use operation_family    , only : family
  use operation_manifold  , only : continuous_manifold, discrete_manifold
  use operation_field     , only : continuous_field

  implicit none

  private
  public :: dp

  ! The blocks of unknowns
  integer, parameter, public :: BLOCK_MULTIPLIERS = 1, BLOCK_STATES = 2, BLOCK_DESIGN = 3

  ! Where an unknown lives and where a term is measured: over the
  ! manifold, at its start or its end, or once (a number)
  integer, parameter, public :: OVER_MANIFOLD = 1, AT_START = 2, AT_END = 3, ONCE = 4

  ! The form of a block of second partials
  integer, parameter, public :: FORM_ZERO = 0, FORM_DENSE = 1, FORM_SPARSE = 2, FORM_MATRIX_FREE = 3

  ! The grouping of the rates in the discrete sibling: unknowns tied by
  ! the scheme law and its multiplier, or substituted by the law
  integer, parameter, public :: RATES_EXPLICIT = 1, RATES_SUBSTITUTED = 2

  ! The strategy of the minimizer
  integer, parameter, public :: STRATEGY_FULL = 1, STRATEGY_REDUCED = 2, STRATEGY_PARTITIONED = 3

  ! The linear solve of the step, and its preconditioner: none, the
  ! frozen second partials of the first step, or the leading part that
  ! the continuous sibling hands down
  integer, parameter, public :: SOLVE_DIRECT = 1, SOLVE_ITERATIVE = 2
  integer, parameter, public :: PRECONDITION_NONE = 0, PRECONDITION_FROZEN = 1, PRECONDITION_LEADING = 2

  !-------------------------------------------------------------------!
  ! One unknown of the Lagrangian: its block, its support, its field
  ! in the expressions (of the design, its design index) and, of a
  ! rate, its order along time
  !-------------------------------------------------------------------!
  type, public :: unknown_declaration
     character(len=:), allocatable :: name
     integer :: block   = BLOCK_STATES
     integer :: support = OVER_MANIFOLD
     integer :: field   = 0
     integer :: rate    = 0
  end type unknown_declaration

  !-------------------------------------------------------------------!
  ! One term: an integrand and where it is measured
  !-------------------------------------------------------------------!
  type, public :: lagrangian_term
     type(expression) :: integrand
     integer          :: measured = OVER_MANIFOLD
  end type lagrangian_term

  !-------------------------------------------------------------------!
  ! The form of one block of the second partials
  !-------------------------------------------------------------------!
  type, public :: block_form
     integer        :: form = FORM_ZERO
     integer(int64) :: rows = 0, columns = 0, nonzeros = 0
  end type block_form

  !-------------------------------------------------------------------!
  ! The basis a manifold carries, when its discretization is supplied:
  ! a spline or NURBS patch, a polynomial family, or any other set of
  ! functions of the manifold. The Lagrangian never chooses it. Its
  ! functions and their rates at a point, its quadrature, and a field
  ! from coefficients. Every field, a multiplier as much as a state,
  ! lives in this one basis.
  !-------------------------------------------------------------------!
  type, abstract, public :: manifold_basis
   contains
     procedure(basis_count)     , deferred :: count
     procedure(basis_values)    , deferred :: values
     procedure(basis_quadrature), deferred :: quadrature
     procedure(basis_field)     , deferred :: field
  end type manifold_basis

  !-------------------------------------------------------------------!
  ! The unknowns at a point of the Lagrangian's space: continuous
  ! fields or discrete fields, with the arithmetic of that space
  !-------------------------------------------------------------------!
  type, abstract, public :: lagrangian_fields
   contains
     procedure(fields_combined), deferred :: combined
  end type lagrangian_fields

  !-------------------------------------------------------------------!
  ! The stationarity at a point, the residual: continuous or discrete,
  ! its norm with the measure of its space
  !-------------------------------------------------------------------!
  type, abstract, public :: lagrangian_residual
   contains
     procedure(residual_norm), deferred :: norm
  end type lagrangian_residual

  !-------------------------------------------------------------------!
  ! The Lagrangian: the statement, shared by both siblings, and the
  ! readings each sibling gives in its own space
  !-------------------------------------------------------------------!
  type, abstract, public :: lagrangian
     type(unknown_declaration), allocatable :: declared(:)
     type(lagrangian_term)    , allocatable :: term(:)
     type(expression)         , allocatable :: domain
   contains
     ! the statement
     procedure, non_overridable :: declare
     procedure, non_overridable :: add
     procedure, non_overridable :: assemble
     ! the partials, one routine for every unknown of every block
     procedure, non_overridable :: partial
     procedure, non_overridable :: second_partial
     procedure, non_overridable :: vanishes
     procedure, non_overridable :: constant_in_unknowns
     procedure, non_overridable :: of_block
     procedure, non_overridable :: leading
     procedure, non_overridable :: slot
     ! minimize: the fields of the sibling's space
     procedure, non_overridable :: minimize
     ! the sibling's space
     procedure(fields_made)     , deferred :: zero_fields
     procedure(lagrangian_value), deferred :: value
     procedure(stationarity_at) , deferred :: stationarity
  end type lagrangian

  !-------------------------------------------------------------------!
  ! The continuous sibling: fields on the manifold, function space
  !-------------------------------------------------------------------!
  type, abstract, extends(lagrangian), public :: continuous_lagrangian
     type(continuous_manifold) :: manifold
     ! the basis of the manifold, when it carries one; minimize then
     ! decomposes every field in it, and otherwise seeks the closed form
     ! or hands the structure of its operator down to the discrete
     class(manifold_basis), allocatable :: basis
   contains
     ! the first variation of L at any fields on the manifold, against
     ! every function of a test basis: zero where the fields are
     ! stationary, its size the error of fields that are not
     procedure, non_overridable :: variation
     ! the rule that integrates a term exactly where its integral closes
     procedure, non_overridable :: rule_of
     ! the second partials as operators on fields: the coefficients of
     ! each field and of its rate in the stationarity of each field
     procedure(operator_coefficients), deferred :: linear_operator
     ! the discrete sibling on n points of the manifold, its rates
     ! grouped and related by the scheme, a family of the library
     procedure(discretized_by)       , deferred :: discretize
  end type continuous_lagrangian

  !-------------------------------------------------------------------!
  ! A quadrature rule: the points of the manifold an integral of L is
  ! evaluated at, and their weights. The continuous sibling takes the
  ! rule from its basis, exact where the integral closes; the discrete
  ! sibling's scheme is its rule. Both integrate the same L.
  !-------------------------------------------------------------------!
  type, public :: quadrature_rule
     real(dp), allocatable :: points(:), weights(:)
  end type quadrature_rule

  !-------------------------------------------------------------------!
  ! The discrete sibling: discrete fields on the points, vector space
  !-------------------------------------------------------------------!
  type, abstract, extends(lagrangian), public :: discrete_lagrangian
     type(discrete_manifold) :: points
     integer                 :: grouping = RATES_EXPLICIT
     ! the scheme: a family of the library (BDF, Adams), whose rows
     ! relate a rate to the one below and whose step quadrature is the
     ! rule of the integrals of L
     class(family), allocatable :: scheme_family
     ! the scheme as the rule of the integrals of L over the manifold
     type(quadrature_rule)   :: rule
     ! the leading part, handed down by the continuous sibling: the
     ! pairs (u, v) of each term in the leading part of their block
     logical , allocatable   :: leading_pair(:,:,:)
   contains
     ! the second partials of block (a, b) and their symbolic pattern
     procedure(block_entries_of), deferred :: block_entries
     ! the leading part of block (a, b), discretized as the block is
     procedure(block_entries_of), deferred :: preconditioner_entries
     procedure(extent_of)       , deferred :: extent
     procedure(pattern_count)   , deferred :: nonzeros
     procedure, non_overridable :: forms
  end type discrete_lagrangian

  !-------------------------------------------------------------------!
  ! A rung of the ladder: the continuous and the discrete Lagrangian of
  ! one problem, and the two maps between their fields. The restriction
  ! takes continuous fields to discrete ones; the prolongation takes
  ! discrete fields to continuous ones in the manifold's basis. Every
  ! pair supplies both. The prolongation after the restriction is the
  ! identity on the fields the basis holds, and identity measures how
  ! far that is from holding.
  !-------------------------------------------------------------------!
  type, abstract, public :: rung
     class(continuous_lagrangian), allocatable :: continuous
     class(discrete_lagrangian)  , allocatable :: discrete
   contains
     procedure(rung_map)  , deferred :: restriction
     procedure(rung_map)  , deferred :: prolongation
     procedure(rung_apart), deferred :: apart
     procedure, non_overridable      :: identity
  end type rung

  !-------------------------------------------------------------------!
  ! The minimizer: one Newton loop for both siblings, the step in the
  ! sibling's space
  !-------------------------------------------------------------------!
  type, abstract, public :: minimizer
     integer  :: strategy   = STRATEGY_FULL
     integer  :: iterations = 20
     real(dp) :: tolerance  = 1.0e-12_dp
     real(dp), allocatable :: history(:)
   contains
     procedure, non_overridable :: minimized
     procedure(newton_step), deferred :: step
  end type minimizer

  type, abstract, extends(minimizer), public :: continuous_minimizer
  end type continuous_minimizer

  type, abstract, extends(minimizer), public :: discrete_minimizer
     ! the axes of the step: the linear model, each derivative exact,
     ! the elimination of none, a direct solve and the full step; the
     ! form of each block from the Lagrangian
     integer :: approximation = 1, construction = 1, elimination = 0, control = 1
     integer :: solve = SOLVE_ITERATIVE, preconditioner = PRECONDITION_LEADING
     type(block_form) :: form(3,3)
     ! the iterations of the linear solve of each step
     integer, allocatable :: inner(:)
  end type discrete_minimizer

  abstract interface

     function rung_map(this, z) result(image)
       import :: rung, lagrangian_fields
       class(rung)             , intent(in) :: this
       class(lagrangian_fields), intent(in) :: z
       class(lagrangian_fields), allocatable :: image
     end function rung_map

     real(dp) function rung_apart(this, a, b)
       import :: rung, lagrangian_fields, dp
       class(rung)             , intent(in) :: this
       class(lagrangian_fields), intent(in) :: a, b
     end function rung_apart

     integer function basis_count(this)
       import :: manifold_basis
       class(manifold_basis), intent(in) :: this
     end function basis_count

     function basis_values(this, t, r) result(v)
       import :: manifold_basis, dp
       class(manifold_basis), intent(in) :: this
       real(dp)             , intent(in) :: t
       integer              , intent(in) :: r
       real(dp), allocatable              :: v(:)
     end function basis_values

     ! a rule exact for a product of `products` functions of the basis
     ! times a polynomial of degree `extra` in the coordinate; without
     ! them, the basis's own rule
     subroutine basis_quadrature(this, points, weights, products, extra)
       import :: manifold_basis, dp
       class(manifold_basis), intent(in)  :: this
       real(dp), allocatable, intent(out) :: points(:), weights(:)
       integer, optional    , intent(in)  :: products, extra
     end subroutine basis_quadrature

     function basis_field(this, c, manifold) result(f)
       import :: manifold_basis, continuous_manifold, continuous_field, dp
       class(manifold_basis)    , intent(in) :: this
       real(dp)                 , intent(in) :: c(:)
       type(continuous_manifold), intent(in) :: manifold
       type(continuous_field)                :: f
     end function basis_field

     function fields_combined(this, c, other) result(sum)
       import :: lagrangian_fields, dp
       class(lagrangian_fields), intent(in)  :: this, other
       real(dp)                , intent(in)  :: c
       class(lagrangian_fields), allocatable :: sum
     end function fields_combined

     real(dp) function residual_norm(this)
       import :: lagrangian_residual, dp
       class(lagrangian_residual), intent(in) :: this
     end function residual_norm

     function fields_made(this) result(z)
       import :: lagrangian, lagrangian_fields
       class(lagrangian), intent(in)          :: this
       class(lagrangian_fields), allocatable  :: z
     end function fields_made

     real(dp) function lagrangian_value(this, z)
       import :: lagrangian, lagrangian_fields, dp
       class(lagrangian)       , intent(in) :: this
       class(lagrangian_fields), intent(in) :: z
     end function lagrangian_value

     function stationarity_at(this, z) result(g)
       import :: lagrangian, lagrangian_fields, lagrangian_residual
       class(lagrangian)         , intent(in) :: this
       class(lagrangian_fields)  , intent(in) :: z
       class(lagrangian_residual), allocatable :: g
     end function stationarity_at

     subroutine operator_coefficients(this, fields, scalars, rate, value, design)
       import :: continuous_lagrangian, dp
       class(continuous_lagrangian), intent(in)  :: this
       integer, allocatable        , intent(out) :: fields(:), scalars(:)
       real(dp), allocatable       , intent(out) :: rate(:,:), value(:,:), design(:,:)
     end subroutine operator_coefficients

     function discretized_by(this, n, grouping, scheme) result(image)
       import :: continuous_lagrangian, discrete_lagrangian, dp, family
       class(continuous_lagrangian), intent(in)  :: this
       integer                     , intent(in)  :: n, grouping
       class(family)               , intent(in)  :: scheme
       class(discrete_lagrangian)  , allocatable :: image
     end function discretized_by

     function block_entries_of(this, z, a, b) result(entries)
       import :: discrete_lagrangian, lagrangian_fields, dp
       class(discrete_lagrangian), intent(in) :: this
       class(lagrangian_fields)  , intent(in) :: z
       integer                   , intent(in) :: a, b
       real(dp), allocatable                  :: entries(:,:)
     end function block_entries_of

     integer(int64) function extent_of(this, a)
       import :: discrete_lagrangian, int64
       class(discrete_lagrangian), intent(in) :: this
       integer                   , intent(in) :: a
     end function extent_of

     integer(int64) function pattern_count(this, a, b)
       import :: discrete_lagrangian, int64
       class(discrete_lagrangian), intent(in) :: this
       integer                   , intent(in) :: a, b
     end function pattern_count

     function newton_step(this, L, z, g) result(dz)
       import :: minimizer, lagrangian, lagrangian_fields, lagrangian_residual
       class(minimizer)          , intent(inout) :: this
       class(lagrangian)         , intent(in)    :: L
       class(lagrangian_fields)  , intent(in)    :: z
       class(lagrangian_residual), intent(in)    :: g
       class(lagrangian_fields)  , allocatable   :: dz
     end function newton_step

  end interface

contains

  ! How far the prolongation after the restriction is from the identity
  ! at the continuous fields z: zero when the points resolve the basis
  real(dp) function identity(this, z)
    class(rung)             , intent(in) :: this
    class(lagrangian_fields), intent(in) :: z
    identity = this % apart(this % prolongation(this % restriction(z)), z)
  end function identity

  !===================================================================!
  ! Declares an unknown; returns its index among the declared
  !===================================================================!

  integer function declare(this, name, block, field, rate, support) result(u)

    class(lagrangian), intent(inout)        :: this
    character(len=*) , intent(in)           :: name
    integer          , intent(in)           :: block, field
    integer          , intent(in), optional :: rate, support

    type(unknown_declaration) :: d

    d % name  = name
    d % block = block
    d % field = field
    if (present(rate)) d % rate = rate
    if (present(support)) d % support = support
    if (block == BLOCK_DESIGN) d % support = ONCE
    if (.not. allocated(this % declared)) allocate(this % declared(0))
    this % declared = [this % declared, d]
    u = size(this % declared)

  end function declare

  !===================================================================!
  ! Adds a term; the domain, the tuple of a point, reads every unknown
  ! that any term reads
  !===================================================================!

  subroutine add(this, integrand, measured)

    class(lagrangian), intent(inout) :: this
    type(expression) , intent(in)    :: integrand
    integer          , intent(in)    :: measured

    if (.not. allocated(this % term)) allocate(this % term(0))
    this % term = [this % term, lagrangian_term(integrand, measured)]
    if (allocated(this % domain)) then
       this % domain = this % domain + integrand
    else
       allocate(this % domain, source=integrand)
    end if

  end subroutine add

  !===================================================================!
  ! Adds a part: its unknowns of the names this declares are this
  ! one's, every other is declared anew, and its terms are read on the
  ! fields so numbered. A design keeps its index.
  !===================================================================!

  subroutine assemble(this, part)

    class(lagrangian), intent(inout) :: this
    class(lagrangian), intent(in)    :: part

    integer, allocatable :: field_of(:)
    integer :: i, j, u, top

    allocate(field_of(maxval([0, part % declared % field])), source=0)
    top = 0
    if (allocated(this % declared)) then
       top = maxval([0, pack(this % declared % field, this % declared % block /= BLOCK_DESIGN)])
    end if
    do i = 1, size(part % declared)
       if (part % declared(i) % block == BLOCK_DESIGN) cycle
       j = 0
       if (allocated(this % declared)) j = findloc([(this % declared(u) % name == part % declared(i) % name, &
            & u = 1, size(this % declared))], .true., dim=1)
       if (j > 0) then
          field_of(part % declared(i) % field) = this % declared(j) % field
       else if (field_of(part % declared(i) % field) == 0) then
          top = top + 1
          field_of(part % declared(i) % field) = top
       end if
    end do
    do i = 1, size(part % declared)
       j = 0
       if (allocated(this % declared)) j = findloc([(this % declared(u) % name == part % declared(i) % name, &
            & u = 1, size(this % declared))], .true., dim=1)
       if (j > 0) cycle
       if (part % declared(i) % block == BLOCK_DESIGN) then
          u = this % declare(part % declared(i) % name, BLOCK_DESIGN, part % declared(i) % field)
       else
          u = this % declare(part % declared(i) % name, part % declared(i) % block, &
               & field_of(part % declared(i) % field), part % declared(i) % rate, part % declared(i) % support)
       end if
    end do
    do i = 1, size(part % term)
       call this % add(part % term(i) % integrand % renumbered(field_of), part % term(i) % measured)
    end do

  end subroutine assemble

  !===================================================================!
  ! Returns the partial of x in the declared unknown u, on the domain:
  ! the one routine for every block
  !===================================================================!

  function partial(this, x, u) result(p)

    class(lagrangian), intent(in) :: this
    type(expression) , intent(in) :: x
    integer          , intent(in) :: u
    type(expression)              :: p

    associate(d => this % declared(u))
      if (d % block == BLOCK_DESIGN) then
         p = on_domain(partial_in_design(x, d % field), this % domain)
      else
         p = on_domain(partial_derivative(x, d % field, d % rate), this % domain)
      end if
    end associate

  end function partial

  !===================================================================!
  ! Returns the second partial of x in the unknowns u and v
  !===================================================================!

  function second_partial(this, x, u, v) result(p)

    class(lagrangian), intent(in) :: this
    type(expression) , intent(in) :: x
    integer          , intent(in) :: u, v
    type(expression)              :: p

    p = this % partial(this % partial(x, u), v)

  end function second_partial

  !===================================================================!
  ! Returns whether x vanishes symbolically: the constant zero alone
  !===================================================================!

  logical function vanishes(this, x)

    class(lagrangian), intent(in) :: this
    type(expression) , intent(in) :: x

    type(expression_vertex), allocatable :: v(:)

    v = x % vertices()
    vanishes = size(v) == 1
    if (vanishes) vanishes = v(1) % kind == VERTEX_CONSTANT .and. v(1) % coefficient == 0.0_dp

  end function vanishes

  !===================================================================!
  ! Returns whether x reads no unknown: no leaf of state or design
  !===================================================================!

  logical function constant_in_unknowns(this, x)

    class(lagrangian), intent(in) :: this
    type(expression) , intent(in) :: x

    type(expression_vertex), allocatable :: v(:)

    v = x % vertices()
    constant_in_unknowns = .not. any(v % kind == VERTEX_LEAF)

  end function constant_in_unknowns

  !===================================================================!
  ! Returns the declared unknowns of block a
  !===================================================================!

  function of_block(this, a) result(u)

    class(lagrangian), intent(in) :: this
    integer          , intent(in) :: a
    integer, allocatable          :: u(:)

    integer :: i

    u = pack([(i, i = 1, size(this % declared))], this % declared % block == a)

  end function of_block

  !===================================================================!
  ! Returns whether the pair (u, v) of term m is in the leading part of
  ! its block: of the terms measured where m is, the pairs of the
  ! highest sum of rates. Each law is its own operator: where one of
  ! the pair is a multiplier, the highest is over that multiplier's
  ! partners alone, so that every law keeps its principal part; any
  ! other block takes the highest over the block. Inside the manifold
  ! and at each end, the leading part is read from the continuous
  ! expression and discretized as the block is.
  !===================================================================!

  logical function leading(this, m, u, v)

    class(lagrangian), intent(in) :: this
    integer          , intent(in) :: m, u, v

    integer :: i, j, k, top, law, other

    leading = .false.
    if (this % vanishes(this % second_partial(this % term(m) % integrand, u, v))) return
    law = 0
    if (this % declared(u) % block /= this % declared(v) % block) then
       if (this % declared(u) % block == BLOCK_MULTIPLIERS) law = u
       if (this % declared(v) % block == BLOCK_MULTIPLIERS) law = v
    end if
    top = -1
    do k = 1, size(this % term)
       if (this % term(k) % measured /= this % term(m) % measured) cycle
       if (law > 0) then
          other = merge(v, u, law == u)
          do j = 1, size(this % declared)
             if (this % declared(j) % block /= this % declared(other) % block) cycle
             if (.not. this % vanishes(this % second_partial(this % term(k) % integrand, law, j))) then
                top = max(top, this % declared(law) % rate + this % declared(j) % rate)
             end if
          end do
       else
          do i = 1, size(this % declared)
             if (this % declared(i) % block /= this % declared(u) % block) cycle
             do j = 1, size(this % declared)
                if (this % declared(j) % block /= this % declared(v) % block) cycle
                if (.not. this % vanishes(this % second_partial(this % term(k) % integrand, i, j))) then
                   top = max(top, this % declared(i) % rate + this % declared(j) % rate)
                end if
             end do
          end do
       end if
    end do
    leading = this % declared(u) % rate + this % declared(v) % rate == top

  end function leading

  !===================================================================!
  ! Returns the slot of the declared unknown u in the tuple of a point
  ! (counted from one), or zero for the design, which is not in it
  !===================================================================!

  integer function slot(this, u)

    class(lagrangian), intent(in) :: this
    integer          , intent(in) :: u

    slot = 0
    if (this % declared(u) % block == BLOCK_DESIGN) return
    slot = this % domain % offset_of_field(this % declared(u) % field) + this % declared(u) % rate + 1

  end function slot

  !===================================================================!
  ! Minimizes: from the start, the fields of the sibling's space at
  ! which the stationarity vanishes
  !===================================================================!

  subroutine minimize(this, start, solution, by)

    class(lagrangian)                    , intent(in)    :: this
    class(lagrangian_fields)             , intent(in)    :: start
    class(lagrangian_fields), allocatable, intent(out)   :: solution
    class(minimizer)                     , intent(inout) :: by

    call by % minimized(this, start, solution)

  end subroutine minimize

  !===================================================================!
  ! The Newton loop: the stationarity, its norm, the step in the
  ! sibling's space, taken whole or halved until the norm falls, until
  ! the norm is the tolerance or no part of the step lowers it
  !===================================================================!

  subroutine minimized(this, L, start, z)

    class(minimizer)                     , intent(inout) :: this
    class(lagrangian)                    , intent(in)    :: L
    class(lagrangian_fields)             , intent(in)    :: start
    class(lagrangian_fields), allocatable, intent(out)   :: z

    class(lagrangian_residual), allocatable :: g, trial
    class(lagrangian_fields)  , allocatable :: dz, next
    real(dp) :: length
    integer  :: k

    allocate(z, source=start)
    if (allocated(this % history)) deallocate(this % history)
    allocate(this % history(0))
    g = L % stationarity(z)
    do k = 1, this % iterations
       this % history = [this % history, g % norm()]
       if (this % history(k) <= this % tolerance) exit
       dz = this % step(L, z, g)
       length = 1.0_dp
       do
          next  = z % combined(length, dz)
          trial = L % stationarity(next)
          if (trial % norm() < this % history(k)) exit
          length = length / 2
          if (length < epsilon(1.0_dp)) return
       end do
       call move_alloc(next, z)
       call move_alloc(trial, g)
    end do

  end subroutine minimized

  !===================================================================!
  ! Returns the form of each block of the second partials from its
  ! extent, its symbolic pattern and the memory available
  !===================================================================!

  function forms(this, memory) result(f)

    class(discrete_lagrangian), intent(in) :: this
    integer(int64)            , intent(in) :: memory
    type(block_form)                       :: f(3,3)

    integer :: a, b

    do a = 1, 3
       do b = 1, 3
          f(a, b) % rows     = this % extent(a)
          f(a, b) % columns  = this % extent(b)
          f(a, b) % nonzeros = this % nonzeros(a, b)
          if (f(a, b) % nonzeros == 0) then
             f(a, b) % form = FORM_ZERO
          else if (8 * f(a, b) % rows * f(a, b) % columns <= 16 * f(a, b) % nonzeros) then
             f(a, b) % form = FORM_DENSE
          else if (16 * f(a, b) % nonzeros <= memory) then
             f(a, b) % form = FORM_SPARSE
          else
             f(a, b) % form = FORM_MATRIX_FREE
          end if
       end do
    end do

  end function forms

  !===================================================================!
  ! The first variation of L at fields on the manifold: field(u) the
  ! continuous field of each declared field unknown, number(u) the value
  ! of each number, against every function w of the test basis,
  !
  !      dL[w] = int sum over o of dl/du^(o) w^(o) dt
  !              + the terms at the start and end, in w and its rates,
  !
  ! for every field unknown, and dL/ds for every number. Returns the
  ! norm of all of them. Nothing in it knows how the fields were made.
  !===================================================================!

  !===================================================================!
  ! The rule for the term m over the manifold. The expression decides:
  ! where the integrand is a polynomial in the unknowns and in the
  ! coordinate, a field of the basis entering it to degree d_u, the
  ! integral closes and the basis returns the rule exact for the
  ! product of sum d_u of its functions; otherwise its own rule.
  !===================================================================!

  subroutine rule_of(this, m, points, weights)

    class(continuous_lagrangian), intent(in)  :: this
    integer                     , intent(in)  :: m
    real(dp), allocatable       , intent(out) :: points(:), weights(:)

    type(expression) :: x
    integer :: u, d, products, extra

    products = 0
    extra = this % term(m) % integrand % polynomial_degree(FIRST_COORDINATE)
    do u = 1, size(this % declared)
       if (this % declared(u) % block == BLOCK_DESIGN .or. this % declared(u) % support == ONCE) cycle
       x = this % term(m) % integrand
       do d = 0, 8
          if (this % vanishes(x)) exit
          x = this % partial(x, u)
       end do
       if (d > 8) extra = -1
       products = products + max(d - 1, 0)
    end do
    if (extra < 0) then
       call this % basis % quadrature(points, weights)
    else
       call this % basis % quadrature(points, weights, products, extra)
    end if

  end subroutine rule_of

  real(dp) function variation(this, field, number, test, t0, t1) result(norm)

    class(continuous_lagrangian), intent(in) :: this
    type(continuous_field)      , intent(in) :: field(:)
    real(dp)                    , intent(in) :: number(:), t0, t1
    class(manifold_basis)       , intent(in) :: test

    type(continuous_field), allocatable :: component(:)
    type(continuous_field) :: t
    type(expression)       :: x
    real(dp), allocatable  :: points(:), weights(:), q(:), nu(:), w(:), dl(:,:), s(:)
    integer :: n, u, v, b, k, j, m, r

    n = size(this % declared)
    t = this % manifold % coordinate('t')
    ! every component, a field and its rates
    allocate(component(n))
    do u = 1, n
       if (this % declared(u) % support == ONCE) cycle
       do b = 1, n
          if (this % declared(b) % support /= ONCE .and. this % declared(b) % field == this % declared(u) % field &
               & .and. this % declared(b) % rate == 0) exit
       end do
       component(u) = field(b)
       do r = 1, this % declared(u) % rate
          component(u) = component(u) % derivative([t])
       end do
       ! a rate is read in its jet form, the operator replaced by the
       ! components it denotes
       component(u) = component(u) % jet_form()
    end do
    call test % quadrature(points, weights)
    allocate(dl(test % count(), n), s(n), source=0.0_dp)
    do k = 1, size(points) + 2
       ! the quadrature points, then the start and the end
       if (k <= size(points)) then
          call tuple(points(k))
       else if (k == size(points) + 1) then
          call tuple(t0)
       else
          call tuple(t1)
       end if
       do m = 1, size(this % term)
          if (k <= size(points) .and. this % term(m) % measured /= OVER_MANIFOLD) cycle
          if (k == size(points) + 1 .and. this % term(m) % measured /= AT_START .and. &
               & this % term(m) % measured /= ONCE) cycle
          if (k == size(points) + 2 .and. this % term(m) % measured /= AT_END) cycle
          do u = 1, n
             x = this % partial(this % term(m) % integrand, u)
             if (this % vanishes(x)) cycle
             if (this % declared(u) % support == ONCE) then
                s(u) = s(u) + merge(weights(min(k, size(points))), 1.0_dp, k <= size(points)) * x % value_on(q, nu)
             else
                w = test % values(merge(points(min(k, size(points))), merge(t0, t1, k == size(points) + 1), &
                     & k <= size(points)), this % declared(u) % rate)
                do b = 1, n
                   if (this % declared(b) % support /= ONCE .and. this % declared(b) % field == &
                        & this % declared(u) % field .and. this % declared(b) % rate == 0) exit
                end do
                dl(:, b) = dl(:, b) + merge(weights(min(k, size(points))), 1.0_dp, k <= size(points)) * &
                     & x % value_on(q, nu) * w
             end if
          end do
       end do
    end do
    norm = sqrt(sum(dl**2) + sum(s**2))

  contains

    subroutine tuple(at)
      real(dp), intent(in) :: at
      integer :: u
      q  = [(0.0_dp, u = 1, this % domain % num_components())]
      nu = [(0.0_dp, u = 1, max(1, this % domain % num_designs()))]
      do u = 1, n
         if (this % declared(u) % block == BLOCK_DESIGN) then
            nu(this % declared(u) % field) = number(u)
         else if (this % declared(u) % support == ONCE) then
            q(this % slot(u)) = number(u)
         else
            q(this % slot(u)) = component(u) % component(1) % value_at([at])
         end if
      end do
    end subroutine tuple

  end function variation

end module lagrangian_contract
