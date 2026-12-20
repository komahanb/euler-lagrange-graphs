!=====================================================================!
! THE DISSIPATION OF AN OSCILLATOR AS A PERCEPTRON
!
! The second model of the dissipation slot (oscillator_models), beside
! the cone of monomials: the library's dense network (operation_network)
! of one hidden layer of H units, read as a dissipation function. The
! network N reads the displacement q, the rate p and the constant one,
!
!      N(q, p) = sum over k of c_k l(a_k q + b_k p + d_k),
!      l(z) = cosh z - 1,
!
! with no biases of its own (biased=.false.), so that d_k, the weight
! of the constant, is the bias of the unit k, and the output has none
! that would leave R unread. Its dissipation function is the even part
! of N in the rate less its value at rest,
!
!      R(q, p) = (N(q, p) + N(q, -p)) / 2 - N(q, 0),
!
! the network connected three times, at the rates p, -p and zero, its
! weights the same coordinates of the design. The part of the unit k,
!
!      c_k (l(z_k + b_k p) + l(z_k - b_k p) - 2 l(z_k)) / 2,
!      z_k = a_k q + d_k,
!
! is convex in p where c_k >= 0, l being convex, and even in p and zero
! at rest, so that R is least at rest. For l = cosh - 1 it is
! c_k cosh(z_k) (cosh(b_k p) - 1), and its force
!
!      -dR/dp = - sum over k of c_k b_k cosh(z_k) sinh(b_k p)
!
! is monotone in p, its power never positive, and unbounded, growing
! with |q| through cosh(z_k). The laws -c_k <= 0 are the perceptron's
! admissibility, which the program pairs with multipliers: the rule of
! the cone's nonnegative coefficients, its members now learned with
! their weights. Its layer is eliminated: the activations are
! substituted into the output, so that the law of motion reads one
! field.
!
! THE UNIT. The rule makes every dissipation remove energy. It does not
! make a dissipation remove as much as the declared source supplies.
! The pumping's power mu a^2 p^2 grows with the rate, so a dissipation
! whose force is bounded cannot contain it beyond some amplitude.
! l = log cosh, whose derivative is the library's tanh, gives such a
! force, bounded by the sum of c_k |b_k|, whereas l = cosh - 1 does
! not. Against the teacher from (2, 0), at width 4 and after 100 design
! iterates, with neither training converged, log cosh reached J =
! 1.1e-1 and cosh - 1 reached J = 3.8e-3; from (0.5, 0), their J were
! 4.8 and 3.0e-2.
!
! THE NORMALIZED UNIT. The unit c_k cosh(z_k) (cosh(b_k p) - 1) =
! c_k cosh(z_k) (b_k^2 p^2 / 2 + b_k^4 p^4 / 24 + ...) reaches the
! teacher's p^2 only as b_k -> 0 with c_k b_k^2 fixed, c_k -> infinity,
! so that the class of the units is not closed along the route the
! training takes, and its best member lies at infinite weights. The
! normalized unit, unit=normalized, is therefore a scale times a
! normalized basis function of the rate,
!
!      c_k cosh(a_k q + d_k) phi(b_k, p),
!      phi(b, p) = (cosh(b p) - 1) / b^2 = p^2 S(b p) / 2,
!
! S the library's normalized cosh 2 (cosh x - 1) / x^2, one at zero and
! the sum of its series at every x, so that phi(0, p) = p^2 / 2 is a
! member at finite weights, and the p^2 coefficient of each unit is
! c_k cosh(z_k) / 2 whatever b_k. The unit is convex in p where c_k >=
! 0, even in p, zero and least at rest, and the laws -c_k <= 0 are the
! perceptron's. Where b_k /= 0 the unit is the cosh - 1 unit of output
! weight c_k / b_k^2, so that the two classes differ by their closure
! at b_k = 0 alone, and the normalized perceptron starts from the
! function the other starts from, its scale c_k = c b_k^2 for the
! output weight c of perceptron_start. The route d_k -> infinity with
! c_k cosh(d_k) fixed, along which cosh(a_k q + d_k) becomes the one-
! sided exponential of a_k q, is not closed by it. unit=cosh states the
! network of cosh - 1 units instead.
!
! THE PRODUCT UNIT. The position factor cosh(a_k q + d_k) of either
! unit is at least one, and every nonnegative sum of such factors is
! log-convex in q, f(1)^2 <= f(0) f(2), whereas the teacher's q^2 is
! not. As b_k -> 0 the damping of either perceptron is f(q) p, and no
! weights, finite or infinite, bring f closer than mu/6 to mu q^2 at
! q = 0, 1 and 2 together: (mu/6) 5^q, a limit of infinite bias,
! reaches mu/6 there exactly. unit=product normalizes the position as
! the rate,
!
!      c_k phi(a_k, q) phi(b_k, p),
!
! so that phi(0, q) phi(0, p) = q^2 p^2 / 4, and the teacher's
! (mu/2) q^2 p^2 is the member a_k = b_k = 0 with the c_k summing to
! 2 mu. The unit is convex in p where c_k >= 0, even in q and in p,
! zero and least at rest, and it has no bias, which an even teacher
! does not need. Its weights, a1 b1 c1 | ... | aH bH cH, 3 H of them,
! are named w1_k_1, w1_k_2 and w2_1_k, and it starts from the
! normalized perceptron's start with the biases dropped. Against the
! teacher from (2, 0), at width 4 with no bound, it meets the
! conditions of Karush, Kuhn and Tucker at iterate 353 at J = 1.0e-7,
! where the normalized unit meets them at iterate 100 at J = 1.6e-3.
!
! THE UNIT NORMALIZED AT A REFERENCE. The factors of the product unit
! are normalized at zero, so that the size of a unit at the states the
! motion visits is in its amplitude and in its shapes both, and the
! training trades the one against the other. unit=reference divides
! each shape by its value at unit distance instead,
!
!      c_k psi(a_k, q - d_k) psi(b_k, p),
!      psi(a, x) = (cosh(a x) - 1) / (cosh a - 1) = x^2 S(a x) / S(a),
!
! one at |x| = 1 for every a, so that c_k is the dissipation of the unit
! at one from its centre and at the rate one, and all of its size is in
! c_k: the scales of the shapes are pinned, and the shift d_k of the
! position is free, whereas the rate has none, since a shift of p would
! not leave rest the least. psi(0, x) = x^2, and the teacher's
! (mu/2) q^2 p^2 is the member a_k = b_k = d_k = 0 with the c_k summing
! to mu/2. The unit is convex in p where c_k >= 0, even in p, zero and
! least at rest. Its weights are a1 b1 d1 c1 | ... in the order of the
! normalized units, from perceptron_start, the amplitude c_k the output
! weight there as it is.
!
! psi is even in a, so that J is even in a_k and in b_k about the
! teacher, where its second derivatives along them are zero: Newton's
! step there takes a third of the distance, and the convergence is
! linear. unit=squares, the default of the perceptron and of the
! program, states the same class by the squares of the scales,
! psi(sqrt(s_k), q - d_k) psi(sqrt(t_k), p), S read as the series
! sum over i of 2 (s x^2)^i / (2i + 2)!, so that the derivatives along
! s_k and t_k at zero are not zero. Its law -t_k <= 0 states the rate's
! scale as a square, under which the unit is convex in p, and s_k is
! free, the cosine of a negative s_k included. The scales themselves
! are the weights only where unit=reference, squares=.false. of the
! constructor, asks for them.
!
! Against the teacher from (2, 0), at width 1 with no bound, unit=reference
! meets the conditions of Karush, Kuhn and Tucker at iterate 46 at J =
! 8.5e-14 and reads mu to 9.4e-7, and unit=squares at iterate 12 at J =
! 2.3e-20, mu to 3.3e-10, the last three |F| 3.5e-3, 1.6e-5 and 1.9e-9.
! At width 4 neither meets them in 400 iterates, at J = 3.4e-6 and
! 1.6e-6: every split of mu/2 among the units is the teacher, so that the
! hessian there is singular. These are without the split law of the
! units (operation_split_law), under which the two meet them at iterate
! 6 and 7, mu/2 shared equally and every scale and centre zero.
!
! The cubic damping w_1 p + w_2 q^2 p of the earlier program is gone:
! the pumping and the dissipation it mixed are two slots of the
! oscillator, the pumping declared and the dissipation learned.
!
! THE UNIT OF UNKNOWN POTENTIAL. The units above differ by the function
! chosen for them. unit=potential chooses none: unit k is the rise of a
! convex potential of its own along the rate (operation_potential),
!
!      int over [0, p] of (p - s) P_k(q + b_k s)^2 ds,
!
! P_k a polynomial whose coefficients are weights beside b_k. It is
! convex in p, zero and least at rest for every value of the weights, so
! that there is no amplitude and no law -c_k <= 0, and a scale or a
! shift of the position is a change of P_k, so that there is none. The
! unit's force is its activation, an unknown field of the motion,
!
!      a_k - int over [0, p] of P_k(q + b_k s)^2 ds = 0,
!
! its law paired with a multiplier in the one Lagrangian, and the law of
! motion reads sum over k of a_k, which at stationarity is dR/dp. The
! teacher's (mu/2) q^2 p^2 is the member b_k = 0 of P_k linear in q with
! the squares of their slopes summing to mu. The degree of P_k is not
! chosen either: the program raises it from zero.
!
! The weights of width H are numbered unit by unit in the library's
! order,
!
!      a1 b1 d1 c1 | a2 b2 d2 c2 | ... | aH bH dH cH,
!
! 4 H of them, named w1_k_1, w1_k_2, w1_k_3 and w2_1_k by the library,
! and the normalized units take the same names in the same order.
! They start from fixed values, small and nonzero (perceptron_start),
! the output weights positive, so that the start is admissible, every
! weight of every unit has a nonzero derivative of J at the start, and
! no unit is saturated.
!=====================================================================!

module network_closure

  use util_precision    , only : dp
  use operation_manifold, only : continuous_manifold, parameter
  use operation_field   , only : continuous_field, exp, normalized_cosh, operator(+), operator(-), operator(*), operator(/)
  use operation_network , only : dense_network
  use operation_potential, only : convex_potential
  use oscillator_models , only : scalar_model, model_connect

  implicit none

  private
  public :: perceptron_dissipation, normalized_perceptron_dissipation, product_perceptron_dissipation
  public :: reference_perceptron_dissipation, potential_perceptron_dissipation

  !-------------------------------------------------------------------!
  ! Type that models the dissipation function of a perceptron: the
  ! library's dense network of one layer of cosh - 1 units, and its
  ! width; once connected, the network is connected on the model's
  ! manifold at each reading
  !-------------------------------------------------------------------!

  type, extends(scalar_model) :: perceptron_dissipation
     type(dense_network) :: network
     integer             :: width = 0
   contains
     procedure :: formula       => perceptron_formula
     procedure :: admissibility => perceptron_admissibility
     procedure :: amplitudes    => perceptron_amplitudes
     procedure :: units         => perceptron_units
  end type perceptron_dissipation

  interface perceptron_dissipation
     module procedure create_perceptron_dissipation
  end interface perceptron_dissipation

  !-------------------------------------------------------------------!
  ! Type that models the dissipation function of the perceptron of
  ! normalized units, each c_k cosh(a_k q + d_k) phi(b_k, p): the
  ! perceptron's width, weights and admissibility, its network unread
  !-------------------------------------------------------------------!

  type, extends(perceptron_dissipation) :: normalized_perceptron_dissipation
   contains
     procedure :: formula => normalized_perceptron_formula
  end type normalized_perceptron_dissipation

  interface normalized_perceptron_dissipation
     module procedure create_normalized_perceptron_dissipation
  end interface normalized_perceptron_dissipation

  !-------------------------------------------------------------------!
  ! Type that models the dissipation function of the perceptron of
  ! product units, each c_k phi(a_k, q) phi(b_k, p): the perceptron's
  ! width and admissibility, three weights a unit, its network unread
  !-------------------------------------------------------------------!

  type, extends(perceptron_dissipation) :: product_perceptron_dissipation
   contains
     procedure :: formula => product_perceptron_formula
  end type product_perceptron_dissipation

  interface product_perceptron_dissipation
     module procedure create_product_perceptron_dissipation
  end interface product_perceptron_dissipation

  !-------------------------------------------------------------------!
  ! Type that models the dissipation function of the perceptron of
  ! units normalized at a reference, each c_k psi(a_k, q - d_k)
  ! psi(b_k, p), its shapes one at unit distance, stated by the squares
  ! of their scales, the default, or without squares by the scales: four
  ! weights a unit, its network unread
  !-------------------------------------------------------------------!

  type, extends(perceptron_dissipation) :: reference_perceptron_dissipation
     logical :: squares = .true.
   contains
     procedure :: formula       => reference_perceptron_formula
     procedure :: admissibility => reference_perceptron_admissibility
  end type reference_perceptron_dissipation

  interface reference_perceptron_dissipation
     module procedure create_reference_perceptron_dissipation
  end interface reference_perceptron_dissipation

  !-------------------------------------------------------------------!
  ! Type that models the dissipation function of units of unknown
  ! potential, each the rise of its own along the rate, and once
  ! connected, the activation of each, an unknown of the manifold
  !-------------------------------------------------------------------!

  type, extends(scalar_model) :: potential_perceptron_dissipation
     type(convex_potential), allocatable :: potential(:)
     type(continuous_field), allocatable :: output(:)
   contains
     procedure :: connect    => potential_perceptron_connect
     procedure :: formula    => potential_perceptron_formula
     procedure :: slope      => potential_perceptron_slope
     procedure :: activation => potential_perceptron_activation
     procedure :: layer      => potential_perceptron_layer
     procedure :: rate_weight
  end type potential_perceptron_dissipation

  interface potential_perceptron_dissipation
     module procedure create_potential_perceptron_dissipation
  end interface potential_perceptron_dissipation

contains

  !===================================================================!
  ! Creates the units of unknown potential by their weights, a column a
  ! unit: b_k, then the coefficients of P_k. Without weights, the start
  ! of the width given, each P_k a number: small, nonzero and no two
  ! alike. Invalid input: no unit.
  !===================================================================!

  function create_potential_perceptron_dissipation(width, weights) result(this)

    integer , intent(in), optional         :: width
    real(dp), intent(in), optional         :: weights(:,:)
    type(potential_perceptron_dissipation) :: this

    real(dp), allocatable :: w(:,:)
    character(len=32)     :: name
    integer               :: k, i

    if (present(weights)) then
       w = weights
    else if (present(width)) then
       w = reshape([(0.6_dp / sqrt(real(width, dp)) * sin(2.1_dp*i + 0.3_dp), i = 1, 2*width)], [2, width])
    else
       error stop 'network_closure: the units are stated by their number or by their weights'
    end if

    if (size(w, 2) < 1 .or. size(w, 1) < 2) error stop 'network_closure: a perceptron has one unit at least'

    ! each unit: its b_k, then the coefficients of its potential
    allocate(this % parameters(0), this % potential(size(w, 2)))

    do k = 1, size(w, 2)

       write(name, '(a, i0, a)') 'p', k, '_'
       this % potential(k) = convex_potential(w(2:, k), label=trim(name))

       write(name, '(a, i0)') 'b', k
       this % parameters = [this % parameters, parameter(trim(name), w(1, k)), this % potential(k) % start]

    end do

    ! every weight free
    allocate(this % unknown(size(this % parameters)), source=.true.)

  end function create_potential_perceptron_dissipation

  !===================================================================!
  ! Connects the units to the manifold: their weights, coordinates of
  ! its design, and their activations, unknowns of it
  !===================================================================!

  subroutine potential_perceptron_connect(this, on)

    class(potential_perceptron_dissipation), intent(inout) :: this
    class(continuous_manifold)             , intent(inout) :: on

    character(len=32) :: name
    integer           :: k

    if (allocated(this % output)) deallocate(this % output)
    allocate(this % output(size(this % potential)))

    ! each unit's activation, and its potential's coefficients
    do k = 1, size(this % potential)

       write(name, '(a, i0)') 'h', k
       this % output(k) = on % unknown(trim(name))

       call this % potential(k) % connect(on)

    end do

    ! the weights b_k, as every model's
    call model_connect(this, on)

  end subroutine potential_perceptron_connect

  !===================================================================!
  ! Returns R(q, p), the sum of the rises of the units
  !===================================================================!

  function potential_perceptron_formula(this, q, p) result(f)

    class(potential_perceptron_dissipation), intent(in) :: this
    type(continuous_field)                 , intent(in) :: q, p
    type(continuous_field)                              :: f

    integer :: k

    if (.not. allocated(this % coefficient)) error stop 'network_closure: a perceptron is read once connected'

    f = this % potential(1) % rise(p, from=q, by=this % coefficient(1))

    do k = 2, size(this % potential)
       f = f + this % potential(k) % rise(p, from=q, by=this % coefficient(this % rate_weight(k)))
    end do

  end function potential_perceptron_formula

  !===================================================================!
  ! Returns dR/dp along the motion, the sum of the activations
  !===================================================================!

  function potential_perceptron_slope(this, q, p) result(slope)

    class(potential_perceptron_dissipation), intent(in) :: this
    type(continuous_field)                 , intent(in) :: q, p
    type(continuous_field)                              :: slope

    integer :: k

    if (.not. allocated(this % output)) error stop 'network_closure: a perceptron is read once connected'

    associate (unread => [q, p]); end associate

    slope = this % output(1)

    do k = 2, size(this % output)
       slope = slope + this % output(k)
    end do

  end function potential_perceptron_slope

  !===================================================================!
  ! Returns the activations, the unknowns of the units
  !===================================================================!

  function potential_perceptron_activation(this) result(activation)

    class(potential_perceptron_dissipation), intent(in)  :: this
    type(continuous_field)                 , allocatable :: activation(:)

    activation = this % output

  end function potential_perceptron_activation

  !===================================================================!
  ! Returns the law of each activation along the motion
  !===================================================================!

  function potential_perceptron_layer(this, q, p) result(layer)

    class(potential_perceptron_dissipation), intent(in)  :: this
    type(continuous_field)                 , intent(in)  :: q, p
    type(continuous_field)                 , allocatable :: layer(:)

    integer :: k

    if (.not. allocated(this % output)) error stop 'network_closure: a perceptron is read once connected'

    allocate(layer(size(this % output)))

    ! a_k - int over [0, p] of P_k(q + b_k s)^2 ds
    do k = 1, size(layer)
       layer(k) = this % output(k) - this % potential(k) % slope(p, from=q, by=this % coefficient(this % rate_weight(k)))
    end do

  end function potential_perceptron_layer

  !===================================================================!
  ! Returns the number of b_k among the weights
  !===================================================================!

  pure integer function rate_weight(this, k)

    class(potential_perceptron_dissipation), intent(in) :: this
    integer                                , intent(in) :: k

    rate_weight = (k - 1) * (this % potential(k) % degree() + 2) + 1

  end function rate_weight

  !===================================================================!
  ! Creates the perceptron of the width given, its weights unknown and
  ! at the start. Invalid input: a width below one.
  !===================================================================!

  function create_perceptron_dissipation(width) result(this)

    integer, intent(in)          :: width
    type(perceptron_dissipation) :: this

    if (width < 1) error stop 'network_closure: a perceptron has one unit at least'
    this % width   = width
    this % network = dense_network(from=3, through=[width], to=1, by=perceptron_start(width), nonlinearity=cosh_less_one, &
         &                         stated=.false., biased=.false.)
    this % parameters = this % network % start
    allocate(this % unknown(size(this % parameters)), source=.true.)

  end function create_perceptron_dissipation

  !===================================================================!
  ! Creates the perceptron of normalized units of the width given, its
  ! weights unknown, named and ordered as the network's, at the start
  ! of the network of cosh - 1 units with each output weight c read as
  ! the scale c b_k^2, so that the two perceptrons start from one
  ! function. Invalid input: a width below one.
  !===================================================================!

  function create_normalized_perceptron_dissipation(width) result(this)

    integer, intent(in)                     :: width
    type(normalized_perceptron_dissipation) :: this

    character(len=32) :: name(4)
    real(dp)          :: start(4*width)
    integer           :: k, j, i

    if (width < 1) error stop 'network_closure: a perceptron has one unit at least'
    this % width = width
    start        = perceptron_start(width)
    allocate(this % parameters(4*width))
    do k = 1, width
       j = 4*(k - 1)
       start(j + 4) = start(j + 4) * start(j + 2)**2
       write(name(1), '(a, i0, a)') 'w1_', k, '_1'
       write(name(2), '(a, i0, a)') 'w1_', k, '_2'
       write(name(3), '(a, i0, a)') 'w1_', k, '_3'
       write(name(4), '(a, i0)') 'w2_1_', k
       do i = 1, 4
          this % parameters(j + i) = parameter(trim(name(i)), start(j + i))
       end do
    end do
    allocate(this % unknown(size(this % parameters)), source=.true.)

  end function create_normalized_perceptron_dissipation

  !===================================================================!
  ! Creates the perceptron of product units of the width given, each
  ! c_k phi(a_k, q) phi(b_k, p), its weights unknown and named w1_k_1,
  ! w1_k_2 and w2_1_k, at the normalized perceptron's start with its
  ! biases dropped. Invalid input: a width below one.
  !===================================================================!

  function create_product_perceptron_dissipation(width) result(this)

    integer, intent(in)                  :: width
    type(product_perceptron_dissipation) :: this

    character(len=32) :: name(3)
    real(dp)          :: start(4*width), weight(3)
    integer           :: k, j, i

    if (width < 1) error stop 'network_closure: a perceptron has one unit at least'
    this % width = width
    start        = perceptron_start(width)
    allocate(this % parameters(3*width))
    do k = 1, width
       j      = 4*(k - 1)
       weight = [start(j + 1), start(j + 2), start(j + 4) * start(j + 2)**2]
       write(name(1), '(a, i0, a)') 'w1_', k, '_1'
       write(name(2), '(a, i0, a)') 'w1_', k, '_2'
       write(name(3), '(a, i0)') 'w2_1_', k
       do i = 1, 3
          this % parameters(3*(k - 1) + i) = parameter(trim(name(i)), weight(i))
       end do
    end do
    allocate(this % unknown(size(this % parameters)), source=.true.)

  end function create_product_perceptron_dissipation

  !===================================================================!
  ! Creates the perceptron of units normalized at a reference, of the
  ! width given, its weights unknown and named and ordered as the
  ! normalized units', at the squares of the scales of
  ! perceptron_start, or with squares=.false. at the scales. Invalid
  ! input: a width below one.
  !===================================================================!

  function create_reference_perceptron_dissipation(width, squares) result(this)

    integer, intent(in)                    :: width
    logical, intent(in), optional          :: squares
    type(reference_perceptron_dissipation) :: this

    character(len=32) :: name(4)
    real(dp)          :: start(4*width)
    integer           :: k, j, i

    if (width < 1) error stop 'network_closure: a perceptron has one unit at least'
    if (present(squares)) this % squares = squares
    this % width = width
    start        = perceptron_start(width)
    allocate(this % parameters(4*width))
    do k = 1, width
       j = 4*(k - 1)
       if (this % squares) start(j + 1:j + 2) = start(j + 1:j + 2)**2
       write(name(1), '(a, i0, a)') 'w1_', k, '_1'
       write(name(2), '(a, i0, a)') 'w1_', k, '_2'
       write(name(3), '(a, i0, a)') 'w1_', k, '_3'
       write(name(4), '(a, i0)') 'w2_1_', k
       do i = 1, 4
          this % parameters(j + i) = parameter(trim(name(i)), start(j + i))
       end do
    end do
    allocate(this % unknown(size(this % parameters)), source=.true.)

  end function create_reference_perceptron_dissipation

  !===================================================================!
  ! Returns R(q, p) = (N(q, p) + N(q, -p)) / 2 - N(q, 0)
  !===================================================================!

  function perceptron_formula(this, q, p) result(f)

    class(perceptron_dissipation), intent(in) :: this
    type(continuous_field)       , intent(in) :: q, p
    type(continuous_field)                    :: f

    type(dense_network)       :: forward, backward, rest
    type(continuous_manifold) :: omega
    type(continuous_field)    :: one, zero

    if (.not. allocated(this % on)) error stop 'network_closure: a perceptron is read once connected'
    omega    = this % on
    one      = continuous_field(omega, [1.0_dp])
    zero     = continuous_field(omega, [0.0_dp])
    forward  = this % network
    backward = this % network
    rest     = this % network
    call forward  % connect(from=[q, p, one], on=omega)
    call backward % connect(from=[q, (-1.0_dp)*p, one], on=omega)
    call rest     % connect(from=[q, zero, one], on=omega)
    f = (forward % output(1) + backward % output(1)) / 2.0_dp - rest % output(1)

  end function perceptron_formula

  !===================================================================!
  ! Returns R(q, p) = sum over k of c_k cosh(a_k q + d_k) phi(b_k, p),
  ! phi(b, p) = (cosh(b p) - 1) / b^2 = p^2 S(b p) / 2, S the normalized
  ! cosh, so that b_k = 0 reads c_k cosh(a_k q + d_k) p^2 / 2
  !===================================================================!

  function normalized_perceptron_formula(this, q, p) result(f)

    class(normalized_perceptron_dissipation), intent(in) :: this
    type(continuous_field)                  , intent(in) :: q, p
    type(continuous_field)                               :: f

    type(continuous_field) :: z, unit
    integer                :: k, j

    if (.not. allocated(this % coefficient)) error stop 'network_closure: a perceptron is read once connected'
    associate (w => this % coefficient)
      do k = 1, this % width
         j    = 4*(k - 1)
         z    = w(j + 1) * q + w(j + 3)
         unit = w(j + 4) * ((exp(z) + exp((-1.0_dp)*z)) / 2.0_dp) * (p * p) * normalized_cosh(w(j + 2) * p) / 2.0_dp
         if (k == 1) then
            f = unit
         else
            f = f + unit
         end if
      end do
    end associate

  end function normalized_perceptron_formula

  !===================================================================!
  ! Returns R(q, p) = sum over k of c_k phi(a_k, q) phi(b_k, p),
  ! phi(a, x) = (cosh(a x) - 1) / a^2 = x^2 S(a x) / 2, S the normalized
  ! cosh, so that a_k = b_k = 0 reads c_k q^2 p^2 / 4
  !===================================================================!

  function product_perceptron_formula(this, q, p) result(f)

    class(product_perceptron_dissipation), intent(in) :: this
    type(continuous_field)               , intent(in) :: q, p
    type(continuous_field)                            :: f

    type(continuous_field) :: unit
    integer                :: k, j

    if (.not. allocated(this % coefficient)) error stop 'network_closure: a perceptron is read once connected'
    associate (w => this % coefficient)
      do k = 1, this % width
         j    = 3*(k - 1)
         unit = w(j + 3) * ((q * q) * normalized_cosh(w(j + 1) * q) / 2.0_dp) * ((p * p) * normalized_cosh(w(j + 2) * p) / 2.0_dp)
         if (k == 1) then
            f = unit
         else
            f = f + unit
         end if
      end do
    end associate

  end function product_perceptron_formula

  !===================================================================!
  ! Returns R(q, p) = sum over k of c_k psi(a_k, q - d_k) psi(b_k, p),
  ! psi(a, x) = x^2 S(a x) / S(a), S the normalized cosh, or with squares
  ! psi(sqrt(s_k), q - d_k) psi(sqrt(t_k), p), S by its series in s x^2
  !===================================================================!

  function reference_perceptron_formula(this, q, p) result(f)

    class(reference_perceptron_dissipation), intent(in) :: this
    type(continuous_field)                 , intent(in) :: q, p
    type(continuous_field)                              :: f

    type(continuous_field) :: x, unit
    integer                :: k, j

    if (.not. allocated(this % coefficient)) error stop 'network_closure: a perceptron is read once connected'
    associate (w => this % coefficient)
      do k = 1, this % width
         j = 4*(k - 1)
         x = q - w(j + 3)
         if (this % squares) then
            unit = w(j + 4) * ((x * x) * cosh_series(w(j + 1) * (x * x)) / cosh_series(w(j + 1))) &
                 & * ((p * p) * cosh_series(w(j + 2) * (p * p)) / cosh_series(w(j + 2)))
         else
            unit = w(j + 4) * ((x * x) * normalized_cosh(w(j + 1) * x) / normalized_cosh(w(j + 1))) &
                 & * ((p * p) * normalized_cosh(w(j + 2) * p) / normalized_cosh(w(j + 2)))
         end if
         if (k == 1) then
            f = unit
         else
            f = f + unit
         end if
      end do
    end associate

  end function reference_perceptron_formula

  !===================================================================!
  ! Returns the series of the normalized cosh in the square y of its
  ! argument, sum over i of 2 y^i / (2i + 2)!, to i = 14, by Horner: at
  ! y = 25 its first term left out is below 1e-13 of the sum
  !===================================================================!

  function cosh_series(y) result(s)

    type(continuous_field), intent(in) :: y
    type(continuous_field)             :: s

    integer :: i

    s = y / real(30 * 29, dp) + 1.0_dp
    do i = 13, 1, -1
       s = s * y / real((2*i + 2) * (2*i + 1), dp) + 1.0_dp
    end do

  end function cosh_series

  !===================================================================!
  ! Returns the names of the amplitudes, the output weights, in which R
  ! and the law of motion are linear
  !===================================================================!

  function perceptron_amplitudes(this) result(names)

    class(perceptron_dissipation), intent(in) :: this
    character(len=32)           , allocatable :: names(:)

    integer :: k

    allocate(names(this % width))
    do k = 1, this % width
       write(names(k), '(a, i0)') 'w2_1_', k
    end do

  end function perceptron_amplitudes

  !===================================================================!
  ! Returns the weights of each unit by their numbers in a list of
  ! names, those of unit k in column k: its input weights w1_k_i and its
  ! amplitude w2_1_k, zero below the last
  !===================================================================!

  function perceptron_units(this, among) result(units)

    class(perceptron_dissipation), intent(in) :: this
    character(len=*)             , intent(in) :: among(:)
    integer, allocatable                      :: units(:,:)

    character(len=32)    :: inputs, output
    integer, allocatable :: own(:)
    integer              :: k, i

    allocate(units(size(among), this % width), source=0)
    do k = 1, this % width
       write(inputs, '(a, i0, a)') 'w1_', k, '_'
       write(output, '(a, i0)') 'w2_1_', k
       own = pack([(i, i = 1, size(among))], &
            & [(index(among(i), trim(inputs)) == 1 .or. among(i) == output, i = 1, size(among))])
       units(1:size(own), k) = own
    end do

  end function perceptron_units

  !===================================================================!
  ! Returns the laws -c_k <= 0 of the amplitudes, and with squares the
  ! laws -t_k <= 0 of the squares of the rate's scales
  !===================================================================!

  function reference_perceptron_admissibility(this) result(laws)

    class(reference_perceptron_dissipation), intent(in)  :: this
    type(continuous_field)                 , allocatable :: laws(:)

    integer :: k

    laws = this % perceptron_dissipation % admissibility()
    if (this % squares) laws = [laws, ((-1.0_dp) * this % coefficient(4*(k - 1) + 2), k = 1, this % width)]

  end function reference_perceptron_admissibility

  !===================================================================!
  ! Returns the laws -c_k <= 0 of the output weights
  !===================================================================!

  function perceptron_admissibility(this) result(laws)

    class(perceptron_dissipation), intent(in)  :: this
    type(continuous_field)       , allocatable :: laws(:)

    character(len=32) :: name
    integer           :: k, j, i

    if (.not. allocated(this % coefficient)) error stop 'network_closure: a perceptron states its admissibility once connected'
    allocate(laws(this % width))
    do k = 1, this % width
       write(name, '(a, i0)') 'w2_1_', k
       j = findloc([(this % parameters(i) % name == trim(name), i = 1, size(this % parameters))], .true., dim=1)
       if (j == 0) error stop 'network_closure: an output weight of the perceptron is named w2_1_k'
       laws(k) = (-1.0_dp) * this % coefficient(j)
    end do

  end function perceptron_admissibility

  !===================================================================!
  ! Returns the weights at the start of a perceptron of the width given,
  ! in the library's order: input weights of magnitude at most 0.6,
  ! biases at most 0.2, output weights positive and at most 0.3
  !===================================================================!

  pure function perceptron_start(width) result(start)

    integer, intent(in) :: width
    real(dp)            :: start(4*width)

    integer :: k, j

    do k = 1, width
       j = 4*(k - 1)
       start(j + 1) = 0.6_dp * sin(2.1_dp * k + 0.3_dp)
       start(j + 2) = 0.6_dp * cos(1.7_dp * k + 0.5_dp)
       start(j + 3) = 0.2_dp * sin(3.3_dp * k)
       start(j + 4) = 0.3_dp * abs(cos(2.9_dp * k + 0.1_dp))
    end do

  end function perceptron_start

  !===================================================================!
  ! Returns l(z) = cosh z - 1 = (e^z + e^-z) / 2 - 1, convex and least
  ! at zero, whose derivative sinh z grows without bound
  !===================================================================!

  function cosh_less_one(z) result(l)

    type(continuous_field), intent(in) :: z
    type(continuous_field)             :: l

    l = (exp(z) + exp((-1.0_dp)*z)) / 2.0_dp - 1.0_dp

  end function cosh_less_one

end module network_closure
