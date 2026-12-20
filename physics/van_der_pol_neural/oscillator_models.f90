!=====================================================================!
! THE OSCILLATOR IN THE SLOTS OF A MECHANICAL SYSTEM, AND THE MODELS
! THAT FILL THEM
!
! An oscillator of one degree of freedom q, of rate p = q_t, is a
! mechanical system of four slots, each a scalar of its state, and one
! law, the stationarity of its action under the forces of the last two:
!
!      kinetic       T(q, p)   its mass d2T/dp2 positive
!      potential     V(q)      no property
!      dissipation   R(q, p)   convex in p, zero and least at rest:
!                              R(q, 0) = 0 and dR/dp(q, 0) = 0
!      source        F(q, p)   a force, declared: its parameters known
!
!      law(q) = d/dt dT/dp - dT/dq + dV/dq + dR/dp - F = 0.
!
! The law is stated once, by the library: the stationarity of T - V in
! q along t is d(T - V)/dq - d/dt d(T - V)/dp (operation_field), and
! the partial of R in the rate is dR/dp, so that
!
!      law(q) = - (T - V) % stationarity(q, t) + R % partial(p) - F.
!
! A gyroscopic slot, a skew-symmetric matrix times the rate, has no
! member in one degree of freedom: the only skew 1 x 1 matrix is zero.
!
! THE BOOKS. The energy E = p dT/dp - T + V changes along the law by
! the power the source supplies less the power the dissipation removes,
!
!      dE/dt = p F - p dR/dp,
!
! and the power removed is never negative: by convexity in p,
! R(q, 0) >= R(q, p) - p dR/dp, so that p dR/dp >= R(q, p) - R(q, 0),
! which is not negative where R is least at rest. Zero at rest alone
! is not enough: R = c p is convex and zero at rest, and its power
! -c p changes sign. So the energy rises only where a declared source
! pays for it, whatever dissipation is learned.
!
! THE RULE. A learned term has no slot of its own: it corrects a slot
! the physics already has, and keeps that slot's property. The
! oscillator never knows whether it is the physics or the network; the
! two differ only in the models plugged in:
!
!      physics   T = p^2/2,  V = q^2/2,  R_P = (mu/2) q^2 p^2,
!                F_P = mu a^2 p, the pumping of Van der Pol;
!                mu and a known
!      network   T, V and F the physics', R_N learned in the cone of
!                dissipation functions (dissipation_cone), or by a
!                perceptron (network_closure)
!
! so that r_v = physics % residual(v) and r_u = network % residual(u),
! and the law of both is q_tt - mu (a^2 - q^2) q_t + q = 0 at R_N =
! R_P. A learned source would enter only through a skew coupling to a
! declared reservoir, the gyroscopic slot of the system and the
! reservoir together, which one degree of freedom does not state.
!
! A model is a scalar of the state with its own parameters, each known
! or unknown. A known parameter enters the model's formula as its
! number, an unknown one as the coordinate of the design factor of its
! name. The unknowns of a model are thus coordinates of the manifold,
! as the weights of a network are (operation_network), and the order
! of statement is the network's: the program forms the design from the
! union of the models' unknowns, connects the oscillator to the
! manifold, then states its residual. A model states the laws c(w) <=
! 0 that keep its slot's property on its unknowns, its admissibility,
! and the program pairs them with their multipliers.
!
!      scalar_model               the parameters, their marks, the
!                                 admissibility, and the formula of the
!                                 concretion
!        basis_model              the sum of coefficients times members
!                                 of families (state_families): T and V
!          dissipation_cone       its members the monomials of even
!                                 powers that read the rate, q^(2i)
!                                 p^(2j), j >= 1, each convex in p and
!                                 zero and least at rest; its
!                                 coefficients nonnegative, -c_k <= 0,
!                                 so that every sum of them is a
!                                 dissipation function
!        van_der_pol_dissipation  (mu/2) q^2 p^2
!        van_der_pol_pumping      mu a^2 p, a source
!        model_sum                the models of one slot summed, as
!                                 R_P and a catch, a patch of the
!                                 state (state_families), in the
!                                 physics' dissipation
!      oscillator                 the four slots and the law
!=====================================================================!

module oscillator_models

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold, parameter
  use operation_field     , only : continuous_field, operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian, only : continuous_residual
  use state_families      , only : pooled_family, polynomial_family, patch_family

  implicit none

  private
  public :: scalar_model, basis_model, dissipation_cone, van_der_pol_dissipation, van_der_pol_pumping, oscillator, &
       &    summand, model_sum, model_connect

  !-------------------------------------------------------------------!
  ! Type that models a scalar of the state (q, p): its parameters, each
  ! known or unknown, and once connected to a manifold, the field of
  ! each, its number or its design coordinate
  !-------------------------------------------------------------------!

  type, abstract :: scalar_model
     ! the parameters, and which of them are unknown
     type(parameter)       , allocatable :: parameters(:)
     logical               , allocatable :: unknown(:)
     ! connected: the manifold, and the field of each parameter
     type(continuous_manifold), allocatable :: on
     type(continuous_field)   , allocatable :: coefficient(:)
   contains
     ! the unknown parameters, at their values or at the values given
     procedure :: design        => model_design
     ! the field of each parameter on the manifold
     procedure :: connect       => model_connect
     ! the scalar at the state (q, p)
     procedure :: value         => model_value
     ! its partial in the rate along the motion q, and the laws of the
     ! unknown fields it is stated by, none where it is stated by its
     ! formula
     procedure :: slope         => model_slope
     procedure :: activation    => model_activation
     procedure :: layer         => model_layer
     ! the laws c(w) <= 0 that keep the slot's property on the
     ! unknowns, none where every value keeps it
     procedure :: admissibility => model_admissibility
     ! the concretion's formula, of the coefficient fields
     procedure(model_formula), deferred :: formula
  end type scalar_model

  abstract interface
     function model_formula(this, q, p) result(f)
       import :: scalar_model, continuous_field
       class(scalar_model)   , intent(in) :: this
       type(continuous_field), intent(in) :: q, p
       type(continuous_field)             :: f
     end function model_formula
  end interface

  !-------------------------------------------------------------------!
  ! Type that models a scalar of the state on a basis: the sum over its
  ! terms of a coefficient times a member of a family of its pool,
  !
  !      f(q, p) = sum over k of c_k phi_(member k)(q, p),
  !
  ! each coefficient a parameter named after the member, as in w_q2p2
  ! for the coefficient of q^2 p^2, known or unknown
  !-------------------------------------------------------------------!

  type, extends(scalar_model) :: basis_model
     ! the families the members are drawn from
     type(pooled_family), allocatable :: pool(:)
     ! each term's family in the pool, and its member there
     integer            , allocatable :: family_of(:), member_of(:)
     ! the word before each coefficient's name
     character(len=:)   , allocatable :: label
   contains
     procedure :: formula   => basis_formula
     ! adds a term: the member of a family, its coefficient at a value
     procedure :: add       => basis_add
     ! whether the member of a family is a term
     procedure :: has       => basis_has
     ! whether the member of a family may be a term
     procedure :: admits    => basis_admits
     procedure :: num_terms => basis_num_terms
  end type basis_model

  interface basis_model
     module procedure create_basis_model
  end interface basis_model

  !-------------------------------------------------------------------!
  ! Type that models the cone of dissipation functions on a basis: its
  ! members the monomials of even powers that read the rate,
  !
  !      R(q, p) = sum over k of c_k q^(2 i_k) p^(2 j_k),  j_k >= 1,
  !      c_k >= 0,
  !
  ! each member convex in p, q^(2i) being nonnegative and p^(2j) convex,
  ! and zero and least at rest, so that every nonnegative sum of them is
  ! a dissipation function. Its admissibility is -c_k <= 0, one law for
  ! each unknown coefficient. The cone is an inner part of the convex
  ! dissipation functions: (1 + q)^2 p^2 is one, and its term 2 q p^2 is
  ! no member; the sums of squares in q times the powers of p^2 would be
  ! the whole. The patches of the state (state_families), a bump in q
  ! times a function of p convex and flat at rest, are members too.
  ! Invalid input: a member that is neither a monomial of even powers
  ! reading the rate nor a patch, or a negative coefficient.
  !-------------------------------------------------------------------!

  type, extends(basis_model) :: dissipation_cone
   contains
     procedure :: add           => cone_add
     procedure :: admits        => cone_admits
     procedure :: admissibility => cone_admissibility
  end type dissipation_cone

  interface dissipation_cone
     module procedure create_dissipation_cone
  end interface dissipation_cone

  !-------------------------------------------------------------------!
  ! Type that models the dissipation function of Van der Pol,
  !
  !      R_P = (mu/2) q^2 p^2,
  !
  ! of the parameter mu, convex in p and least at rest for mu >= 0
  !-------------------------------------------------------------------!

  type, extends(scalar_model) :: van_der_pol_dissipation
   contains
     procedure :: formula => van_der_pol_dissipation_formula
  end type van_der_pol_dissipation

  interface van_der_pol_dissipation
     module procedure create_van_der_pol_dissipation
  end interface van_der_pol_dissipation

  !-------------------------------------------------------------------!
  ! Type that models the pumping of Van der Pol, a source,
  !
  !      F_P = mu a^2 p,
  !
  ! of the parameters mu and a: its power mu a^2 p^2 feeds the energy in
  !-------------------------------------------------------------------!

  type, extends(scalar_model) :: van_der_pol_pumping
   contains
     procedure :: formula => van_der_pol_pumping_formula
  end type van_der_pol_pumping

  interface van_der_pol_pumping
     module procedure create_van_der_pol_pumping
  end interface van_der_pol_pumping

  !-------------------------------------------------------------------!
  ! Type that models one model of a sum, of any kind
  !-------------------------------------------------------------------!

  type :: summand
     class(scalar_model), allocatable :: model
  end type summand

  !-------------------------------------------------------------------!
  ! Type that models a slot filled by a sum of models, f = sum over k of
  ! f_k, as the dissipation of Van der Pol and a catch: its unknowns,
  ! its connection and its admissibility those of its parts, in order.
  ! A sum of dissipation functions is one, each convex in p and zero
  ! and least at rest.
  !-------------------------------------------------------------------!

  type, extends(scalar_model) :: model_sum
     type(summand), allocatable :: parts(:)
   contains
     procedure :: formula       => sum_formula
     procedure :: design        => sum_design
     procedure :: connect       => sum_connect
     procedure :: admissibility => sum_admissibility
  end type model_sum

  interface model_sum
     module procedure create_model_sum
  end interface model_sum

  !-------------------------------------------------------------------!
  ! Type that models an oscillator: its four slots, the source absent
  ! where none is declared, and once connected, the manifold its law is
  ! stated on and the time of that manifold
  !-------------------------------------------------------------------!

  type :: oscillator
     class(scalar_model)      , allocatable :: kinetic, potential, dissipation, source
     type(continuous_manifold), allocatable :: on
     type(continuous_field)   , allocatable :: t
   contains
     ! the unknown parameters of the slots
     procedure :: design           => oscillator_design
     ! the slots, and the time, on the manifold
     procedure :: connect          => oscillator_connect
     ! the field d/dt dT/dp - dT/dq + dV/dq + dR/dp - F of a motion q
     procedure :: law              => oscillator_law
     ! the law of a motion q, a residual of the manifold
     procedure :: residual         => oscillator_residual
     ! the laws of the unknown fields its dissipation is stated by, along
     ! a motion q
     procedure :: layer            => oscillator_layer
     ! the weights of the energy along a motion q
     procedure :: metric           => oscillator_metric
     ! the laws c(w) <= 0 of every slot's admissibility
     procedure :: admissibility    => oscillator_admissibility
     ! the energy along a motion q, the power the source supplies to it,
     ! and the power the dissipation removes from it
     procedure :: energy           => oscillator_energy
     procedure :: supplied_power   => oscillator_supplied_power
     procedure :: dissipated_power => oscillator_dissipated_power
  end type oscillator

  interface oscillator
     module procedure create_oscillator
  end interface oscillator

contains

  !===================================================================!
  ! Returns the unknown parameters, at their values or at the values
  ! given, one for each unknown in order
  !===================================================================!

  function model_design(this, at) result(unknowns)

    class(scalar_model), intent(in)           :: this
    real(dp)           , intent(in), optional :: at(:)
    type(parameter)    , allocatable          :: unknowns(:)

    integer :: k

    unknowns = pack(this % parameters, this % unknown)
    if (present(at)) then
       if (size(at) /= size(unknowns)) error stop 'oscillator_models: a value for each unknown of a model'
       do k = 1, size(unknowns)
          unknowns(k) % value = at(k)
       end do
    end if

  end function model_design

  !===================================================================!
  ! Connects the model to the manifold: each known parameter a constant
  ! field of its number, each unknown one the coordinate of the design
  ! factor of its name; the manifold is the model's, for a formula that
  ! states fields on it
  !===================================================================!

  subroutine model_connect(this, on)

    class(scalar_model)      , intent(inout) :: this
    class(continuous_manifold), intent(inout) :: on

    integer :: k

    if (allocated(this % coefficient)) deallocate(this % coefficient)
    this % on = on
    allocate(this % coefficient(size(this % parameters)))
    do k = 1, size(this % parameters)
       if (this % unknown(k)) then
          this % coefficient(k) = on % coordinate(this % parameters(k) % name)
       else
          this % coefficient(k) = continuous_field(on, [this % parameters(k) % value])
       end if
    end do

  end subroutine model_connect

  !===================================================================!
  ! Returns the scalar at the state (q, p)
  !===================================================================!

  function model_value(this, q, p) result(f)

    class(scalar_model)   , intent(in) :: this
    type(continuous_field), intent(in) :: q, p
    type(continuous_field)             :: f

    if (.not. allocated(this % coefficient)) error stop 'oscillator_models: a model is read once connected'
    f = this % formula(q, p)

  end function model_value

  !===================================================================!
  ! Returns the partial of the scalar in the rate along the motion
  !===================================================================!

  function model_slope(this, q, p) result(slope)

    class(scalar_model)   , intent(in) :: this
    type(continuous_field), intent(in) :: q, p
    type(continuous_field)             :: slope

    slope = this % value(q, p)
    slope = slope % partial(p)

  end function model_slope

  !===================================================================!
  ! Returns the unknown fields the slope is stated by, and the law of
  ! each along the motion: none for a model read by its formula
  !===================================================================!

  function model_activation(this) result(activation)

    class(scalar_model)   , intent(in)  :: this
    type(continuous_field), allocatable :: activation(:)

    associate (unread => this % unknown); end associate

    allocate(activation(0))

  end function model_activation

  !===================================================================!
  ! Returns the laws of the unknown fields the slope is stated by, along
  ! the motion: none for a model read by its formula
  !===================================================================!

  function model_layer(this, q, p) result(layer)

    class(scalar_model)   , intent(in)  :: this
    type(continuous_field), intent(in)  :: q, p
    type(continuous_field), allocatable :: layer(:)

    associate (unread => this % unknown, unread_state => [q, p]); end associate

    allocate(layer(0))

  end function model_layer

  !===================================================================!
  ! Returns no law: every value of the unknowns keeps the slot's
  ! property, unless a concretion states otherwise
  !===================================================================!

  function model_admissibility(this) result(laws)

    class(scalar_model)   , intent(in)  :: this
    type(continuous_field), allocatable :: laws(:)

    associate (unread => this % unknown); end associate
    allocate(laws(0))

  end function model_admissibility

  !===================================================================!
  ! Creates a model on a basis, of no term, its members drawn from the
  ! families of the pool given
  !===================================================================!

  function create_basis_model(pool, label) result(this)

    type(pooled_family), intent(in) :: pool(:)
    character(len=*)   , intent(in) :: label
    type(basis_model)               :: this

    this % pool  = pool
    this % label = label
    allocate(this % parameters(0), this % unknown(0), this % family_of(0), this % member_of(0))

  end function create_basis_model

  !===================================================================!
  ! Adds the member of a family of the pool as a term, its coefficient
  ! at the value given, known or unknown
  !===================================================================!

  subroutine basis_add(this, member, of, value, unknown)

    class(basis_model), intent(inout) :: this
    integer           , intent(in)    :: member, of
    real(dp)          , intent(in)    :: value
    logical           , intent(in)    :: unknown

    if (of < 1 .or. of > size(this % pool)) error stop 'oscillator_models: a term is of a family of the pool'
    if (member < 1 .or. member > this % pool(of) % family % num_members()) then
       error stop 'oscillator_models: a term is a member of its family'
    end if
    if (.not. this % pool(of) % family % offered(member)) then
       error stop 'oscillator_models: a term is a member its family hands out'
    end if
    if (.not. this % admits(member, of)) error stop 'oscillator_models: a term is a member its model admits'
    this % parameters = [this % parameters, &
         &               parameter(this % label // '_' // this % pool(of) % family % member_name(member), value)]
    this % unknown    = [this % unknown, unknown]
    this % family_of  = [this % family_of, of]
    this % member_of  = [this % member_of, member]

  end subroutine basis_add

  pure logical function basis_has(this, member, of) result(has)

    class(basis_model), intent(in) :: this
    integer           , intent(in) :: member, of

    has = any(this % family_of == of .and. this % member_of == member)

  end function basis_has

  !===================================================================!
  ! Returns whether the member of a family may be a term: every member
  ! of a basis that keeps no property
  !===================================================================!

  pure logical function basis_admits(this, member, of) result(admits)

    class(basis_model), intent(in) :: this
    integer           , intent(in) :: member, of

    admits = of >= 1 .and. of <= size(this % pool) .and. member >= 1

  end function basis_admits

  pure integer function basis_num_terms(this) result(n)

    class(basis_model), intent(in) :: this

    n = size(this % parameters)

  end function basis_num_terms

  !===================================================================!
  ! Returns the sum of each coefficient times its member, zero where
  ! the model has no term
  !===================================================================!

  function basis_formula(this, q, p) result(f)

    class(basis_model)    , intent(in) :: this
    type(continuous_field), intent(in) :: q, p
    type(continuous_field)             :: f

    integer :: k

    if (this % num_terms() == 0) then
       f = 0.0_dp * p
       return
    end if
    f = this % coefficient(1) * this % pool(this % family_of(1)) % family % member(this % member_of(1), q, p)
    do k = 2, this % num_terms()
       f = f + this % coefficient(k) * this % pool(this % family_of(k)) % family % member(this % member_of(k), q, p)
    end do

  end function basis_formula

  !===================================================================!
  ! Creates the cone of dissipation functions, of no term, its members
  ! drawn from the families of the pool given
  !===================================================================!

  function create_dissipation_cone(pool, label) result(this)

    type(pooled_family), intent(in) :: pool(:)
    character(len=*)   , intent(in) :: label
    type(dissipation_cone)          :: this

    this % basis_model = basis_model(pool, label)

  end function create_dissipation_cone

  !===================================================================!
  ! Adds a member of the cone as a term, its coefficient at a value not
  ! negative, known or unknown
  !===================================================================!

  subroutine cone_add(this, member, of, value, unknown)

    class(dissipation_cone), intent(inout) :: this
    integer                , intent(in)    :: member, of
    real(dp)               , intent(in)    :: value
    logical                , intent(in)    :: unknown

    if (value < 0.0_dp) error stop 'oscillator_models: a coefficient of the cone of dissipation functions is nonnegative'
    call this % basis_model % add(member, of, value, unknown)

  end subroutine cone_add

  !===================================================================!
  ! Returns whether the member of a family is a member of the cone: a
  ! monomial q^a p^b of even powers, b two at least, or a patch
  !===================================================================!

  pure logical function cone_admits(this, member, of) result(admits)

    class(dissipation_cone), intent(in) :: this
    integer                , intent(in) :: member, of

    integer :: powers(2)

    admits = .false.
    if (of < 1 .or. of > size(this % pool) .or. member < 1) return
    select type (family => this % pool(of) % family)
    type is (polynomial_family)
       powers = family % powers(member)
       admits = mod(powers(1), 2) == 0 .and. mod(powers(2), 2) == 0 .and. powers(2) >= 2
    type is (patch_family)
       admits = member <= family % num_members()
    end select

  end function cone_admits

  !===================================================================!
  ! Returns the laws -c_k <= 0 of the unknown coefficients
  !===================================================================!

  function cone_admissibility(this) result(laws)

    class(dissipation_cone), intent(in)  :: this
    type(continuous_field) , allocatable :: laws(:)

    integer :: k

    if (.not. allocated(this % coefficient)) error stop 'oscillator_models: a model states its admissibility once connected'
    allocate(laws(0))
    do k = 1, size(this % parameters)
       if (this % unknown(k)) laws = [laws, (-1.0_dp) * this % coefficient(k)]
    end do

  end function cone_admissibility

  !===================================================================!
  ! Creates the dissipation function of Van der Pol of the parameter
  ! given, known. Invalid input: mu negative, where it is concave.
  !===================================================================!

  function create_van_der_pol_dissipation(mu) result(this)

    real(dp), intent(in)          :: mu
    type(van_der_pol_dissipation) :: this

    if (mu < 0.0_dp) error stop 'oscillator_models: the dissipation of Van der Pol is convex for mu >= 0'
    this % parameters = [parameter('mu', mu)]
    this % unknown    = [.false.]

  end function create_van_der_pol_dissipation

  function van_der_pol_dissipation_formula(this, q, p) result(f)

    class(van_der_pol_dissipation), intent(in) :: this
    type(continuous_field)        , intent(in) :: q, p
    type(continuous_field)                     :: f

    associate (mu => this % coefficient(1))
      f = mu * q*q * p*p / 2.0_dp
    end associate

  end function van_der_pol_dissipation_formula

  !===================================================================!
  ! Creates the pumping of Van der Pol of the parameters given, both
  ! known
  !===================================================================!

  function create_van_der_pol_pumping(mu, a) result(this)

    real(dp), intent(in)      :: mu, a
    type(van_der_pol_pumping) :: this

    this % parameters = [parameter('mu', mu), parameter('a', a)]
    this % unknown    = [.false., .false.]

  end function create_van_der_pol_pumping

  function van_der_pol_pumping_formula(this, q, p) result(f)

    class(van_der_pol_pumping), intent(in) :: this
    type(continuous_field)    , intent(in) :: q, p
    type(continuous_field)                 :: f

    associate (unread => q); end associate
    associate (mu => this % coefficient(1), a => this % coefficient(2))
      f = mu * a*a * p
    end associate

  end function van_der_pol_pumping_formula

  !===================================================================!
  ! Creates the oscillator of the slots given, the source where one is
  ! declared. Invalid input: a source with an unknown parameter, since
  ! a source is declared, never learned.
  !===================================================================!

  function create_oscillator(kinetic, potential, dissipation, source) result(this)

    class(scalar_model), intent(in)           :: kinetic, potential, dissipation
    class(scalar_model), intent(in), optional :: source
    type(oscillator)                          :: this

    allocate(this % kinetic    , source=kinetic)
    allocate(this % potential  , source=potential)
    allocate(this % dissipation, source=dissipation)
    if (present(source)) then
       if (any(source % unknown)) error stop 'oscillator_models: a source is declared, every parameter of it known'
       allocate(this % source, source=source)
    end if

  end function create_oscillator

  function oscillator_design(this, at) result(unknowns)

    class(oscillator), intent(in)           :: this
    real(dp)         , intent(in), optional :: at(:)
    type(parameter)  , allocatable          :: unknowns(:)

    integer :: k

    unknowns = [this % kinetic % design(), this % potential % design(), this % dissipation % design()]
    if (present(at)) then
       if (size(at) /= size(unknowns)) error stop 'oscillator_models: a value for each unknown of an oscillator'
       do k = 1, size(unknowns)
          unknowns(k) % value = at(k)
       end do
    end if

  end function oscillator_design

  !===================================================================!
  ! Connects the slots and the time to the manifold, which the law is
  ! then stated on: after every unknown of the manifold is declared
  !===================================================================!

  subroutine oscillator_connect(this, on)

    class(oscillator)         , intent(inout) :: this
    class(continuous_manifold), intent(inout) :: on

    call this % kinetic     % connect(on)
    call this % potential   % connect(on)
    call this % dissipation % connect(on)
    if (allocated(this % source)) call this % source % connect(on)
    this % t  = on % coordinate('t')
    this % on = on

  end subroutine oscillator_connect

  !===================================================================!
  ! Returns the law of a motion q, its rate p = q_t,
  !
  !      - (d(T - V)/dq - d/dt d(T - V)/dp) + dR/dp - F,
  !
  ! the stationarity of T - V in q along t, negated, plus the partial
  ! of the dissipation function in the rate, less the source
  !===================================================================!

  function oscillator_law(this, q) result(law)

    class(oscillator)     , intent(in) :: this
    type(continuous_field), intent(in) :: q
    type(continuous_field)             :: law

    type(continuous_field) :: p, lagrangian

    if (.not. allocated(this % on)) error stop 'oscillator_models: an oscillator states its law once connected'

    p          = q % derivative([this % t])
    lagrangian = this % kinetic % value(q, p) - this % potential % value(q, p)

    ! the stationarity of T - V, the dissipation's slope, and the source
    law = (-1.0_dp) * lagrangian % stationarity(q, this % t) + this % dissipation % slope(q, p)

    if (allocated(this % source)) law = law - this % source % value(q, p)

  end function oscillator_law

  function oscillator_residual(this, q) result(r)

    class(oscillator)     , intent(in) :: this
    type(continuous_field), intent(in) :: q
    type(continuous_residual)          :: r

    r = continuous_residual(this % on, [this % law(q)])

  end function oscillator_residual

  function oscillator_layer(this, q) result(layer)

    class(oscillator)     , intent(in)  :: this
    type(continuous_field), intent(in)  :: q
    type(continuous_field), allocatable :: layer(:)

    if (.not. allocated(this % on)) error stop 'oscillator_models: an oscillator states its layer once connected'

    layer = this % dissipation % layer(q, q % derivative([this % t]))

  end function oscillator_layer

  !===================================================================!
  ! Returns the weights of the energy along a motion q, of rate p: the
  ! stiffness d2V/dq2 and the mass d2T/dp2, so that a change of state
  ! (dq, dp) has the norm (k dq^2 + m dp^2)^(1/2), the energy's own for
  ! T(p) + V(q)
  !===================================================================!

  function oscillator_metric(this, q) result(weights)

    class(oscillator)     , intent(in) :: this
    type(continuous_field), intent(in) :: q
    type(continuous_field)             :: weights(2)

    type(continuous_field) :: p, slope

    if (.not. allocated(this % on)) error stop 'oscillator_models: an oscillator states its energy once connected'
    p          = q % derivative([this % t])
    slope      = this % potential % value(q, p)
    slope      = slope % partial(q)
    weights(1) = slope % partial(q)
    slope      = this % kinetic % value(q, p)
    slope      = slope % partial(p)
    weights(2) = slope % partial(p)

  end function oscillator_metric

  !===================================================================!
  ! Returns the laws of the admissibility of every slot, each c(w) <= 0
  !===================================================================!

  function oscillator_admissibility(this) result(laws)

    class(oscillator)     , intent(in)  :: this
    type(continuous_field), allocatable :: laws(:)

    laws = [this % kinetic % admissibility(), this % potential % admissibility(), this % dissipation % admissibility()]

  end function oscillator_admissibility

  !===================================================================!
  ! Returns the energy E = p dT/dp - T + V along a motion q
  !===================================================================!

  function oscillator_energy(this, q) result(e)

    class(oscillator)     , intent(in) :: this
    type(continuous_field), intent(in) :: q
    type(continuous_field)             :: e

    type(continuous_field) :: p, kinetic

    if (.not. allocated(this % on)) error stop 'oscillator_models: an oscillator states its energy once connected'
    p       = q % derivative([this % t])
    kinetic = this % kinetic % value(q, p)
    e       = p * kinetic % partial(p) - kinetic + this % potential % value(q, p)

  end function oscillator_energy

  !===================================================================!
  ! Returns the power p F the source supplies along a motion q, zero
  ! where no source is declared
  !===================================================================!

  function oscillator_supplied_power(this, q) result(power)

    class(oscillator)     , intent(in) :: this
    type(continuous_field), intent(in) :: q
    type(continuous_field)             :: power

    type(continuous_field) :: p

    if (.not. allocated(this % on)) error stop 'oscillator_models: an oscillator states its power once connected'
    p = q % derivative([this % t])
    if (allocated(this % source)) then
       power = p * this % source % value(q, p)
    else
       power = 0.0_dp * p
    end if

  end function oscillator_supplied_power

  !===================================================================!
  ! Returns the power p dR/dp the dissipation removes along a motion q
  !===================================================================!

  function oscillator_dissipated_power(this, q) result(power)

    class(oscillator)     , intent(in) :: this
    type(continuous_field), intent(in) :: q
    type(continuous_field)             :: power

    type(continuous_field) :: p, dissipation

    if (.not. allocated(this % on)) error stop 'oscillator_models: an oscillator states its power once connected'
    p           = q % derivative([this % t])
    dissipation = this % dissipation % value(q, p)
    power       = p * dissipation % partial(p)

  end function oscillator_dissipated_power

  !===================================================================!
  ! Creates the sum of the models given, at least one
  !===================================================================!

  function create_model_sum(parts) result(this)

    type(summand), intent(in) :: parts(:)
    type(model_sum)           :: this

    if (size(parts) < 1) error stop 'oscillator_models: a sum of one model at least'
    this % parts = parts
    allocate(this % parameters(0), this % unknown(0))

  end function create_model_sum

  !===================================================================!
  ! Returns the unknowns of the parts, in order, at their values or at
  ! the values given
  !===================================================================!

  function sum_design(this, at) result(unknowns)

    class(model_sum), intent(in)           :: this
    real(dp)        , intent(in), optional :: at(:)
    type(parameter) , allocatable          :: unknowns(:)

    integer :: k

    allocate(unknowns(0))
    do k = 1, size(this % parts)
       unknowns = [unknowns, this % parts(k) % model % design()]
    end do
    if (present(at)) then
       if (size(at) /= size(unknowns)) error stop 'oscillator_models: a value for each unknown of a sum'
       do k = 1, size(unknowns)
          unknowns(k) % value = at(k)
       end do
    end if

  end function sum_design

  !===================================================================!
  ! Connects each part to the manifold, and the sum, which has no
  ! parameter of its own
  !===================================================================!

  subroutine sum_connect(this, on)

    class(model_sum)          , intent(inout) :: this
    class(continuous_manifold), intent(inout) :: on

    integer :: k

    do k = 1, size(this % parts)
       call this % parts(k) % model % connect(on)
    end do
    call model_connect(this, on)

  end subroutine sum_connect

  function sum_formula(this, q, p) result(f)

    class(model_sum)      , intent(in) :: this
    type(continuous_field), intent(in) :: q, p
    type(continuous_field)             :: f

    integer :: k

    f = this % parts(1) % model % value(q, p)
    do k = 2, size(this % parts)
       f = f + this % parts(k) % model % value(q, p)
    end do

  end function sum_formula

  function sum_admissibility(this) result(laws)

    class(model_sum)      , intent(in)  :: this
    type(continuous_field), allocatable :: laws(:)

    integer :: k

    allocate(laws(0))
    do k = 1, size(this % parts)
       laws = [laws, this % parts(k) % model % admissibility()]
    end do

  end function sum_admissibility

end module oscillator_models
