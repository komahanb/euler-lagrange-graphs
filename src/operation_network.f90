!=====================================================================!
! Module that states the network: a Lagrangian whose laws are layers.
!
! A network is a Lagrangian, so its training and the check of its
! gradient are minimizations already stated by the library, and a
! network adds to the Lagrangian of a physics by +. What a network
! names, and what it is here:
!
!      weights                coordinates of the design factor, weight
!      activations            unknown fields, activation
!      layer                  a residual, h - sigma(...) = 0, layer
!      backpropagated error   the multiplier of that residual, multiplier
!      loss                   the objective of the Lagrangian, objective,
!                             or of the Lagrangian the network adds to
!      training               minimize L, the weights free
!      check of the gradient  minimize L + reaction * pin, the weights
!                             pinned: reaction = -dJ/dw
!
!      L = J + sum over l of lambda_l . (h_l - sigma(W_l h_(l-1) + b_l))
!
!             dL/dlambda_l = 0   the layer             forward sweep
!             dL/dh_l      = 0   backpropagation       reverse sweep
!             dL/dw        = 0   the weights trained
!
! The two minimizations differ by the pin alone:
!
!      L   = J + lambda_u*r_u + net                    trained
!      L_p = L + net % reaction * net % pin            checked
!
! The order of construction. The weights are coordinates, so that they
! precede the manifold; the activations are unknowns on it, so that
! they follow it:
!
!      net   = dense_network(from=2, through=[4], to=1)
!      omega = continuous_manifold(time=interval(0, T), design=net % design())
!      u     = omega % unknown('u')
!      call net % connect(from=[u, u_t], on=omega)
!      r_u   = continuous_residual(omega, [u_tt - net % output(1) + u])
!
! The multiplier of each layer declares the activations its law
! determines (operation_pairing, row_of), so that the network is added
! to the Lagrangian of the physics in any place, before r_u or after.
!
! Kinds of network. network is the base: its constructor composes any
! layers, stated as residuals on any manifold, so that a kind with no
! type of its own is stated directly. A kind whose layers would be
! stated twice is a type that extends it, with its own connect:
!
!      network               the layers given
!      +-- dense_network     every unit reads every unit before it
!
! An extension states what its layers couple. The nonlinearity, the
! loss and the manifold are choices independent of the kind, arguments
! and never kinds.
!
! A network as the start of a block. network_extension extends the
! history of a march (operation_start) by the polynomial through its
! last instants and the correction a dense network of no width states,
! trained at each block on the steps the march has already made:
!
!      c_i = x(t_i) - E(x; t_i) = W z_i ,   z_i = (x(t_(i-k)), c_(i-k))
!
! each component times the power of the step that makes it a
! displacement, h^a x^(a); k the instants of a block, W the weights.
! The training is the one minimize of a Lagrangian, the weights its
! design and the misfit of the steps its unknown, with its law:
!
!      L = int l dt + lambda (l - 1/2 sum_i |W z_i - c_i|^2 - 1/2 eps |W|^2)
!
! eps the rounding of the sums of products of the inputs scaled to one,
! the precision times their count: at the precision alone the training
! of two masses on a stiff spring under dirk(3) stopped short of its
! tolerance at 12 of 41 blocks, at the count times it at none. Before
! the march has made a step to train on, or where the training does not
! converge, the start is the polynomial's.
!
!      discrete_minimizer(R_h, start=history_start(of_time=network_extension()))
!
! The oscillator of van der Pol, nu = 1, steps of 0.05 over 10 units of
! time: begun by the polynomial, 458 to 461 Newton steps to an absolute
! 1e-9 under dirk(2), dirk(3) and dirk(4), 402 under bdf(2); begun by
! the network, 207 and 210, one a block from the twelfth instant on
! (test/graph-scheme/network_start). The training costs more than the
! steps it saves on a problem of one unknown, 14 s against 0.13 s
! unoptimised under dirk(2); it pays where a block's solve is dearer
! than a training of 18 weights.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_network

  use util_precision      , only : dp
  use util_verbosity      , only : set_verbosity, verbosity
  use operation_start     , only : history_extension, polynomial_extension
  use operation_field     , only : continuous_field, discrete_field, tanh, integral
  use operation_field     , only : operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_manifold  , only : continuous_manifold, discrete_manifold, parameter, interval, points
  use operation_expansion , only : expansion
  use operation_family    , only : dirk, chain
  use operation_functional, only : functional_sum
  use operation_lagrangian, only : continuous_lagrangian, continuous_residual, discrete_lagrangian
  use operation_lagrangian, only : restriction, operator(+), operator(*)

  implicit none

  private
  public :: network, dense_network, scalar_function, network_extension

  ! The longest name of a design coordinate that is an argument of an
  ! unknown
  integer, parameter :: MAX_NAME = 8

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the nonlinearity sigma of a layer, a scalar field
     ! of a scalar field
     !----------------------------------------------------------------!

     function scalar_function(z) result(sigma)
       import :: continuous_field
       type(continuous_field), intent(in) :: z
       type(continuous_field)             :: sigma
     end function scalar_function

  end interface

  !-------------------------------------------------------------------!
  ! Type that models a network: the Lagrangian of its layers, each
  ! paired with its multiplier, and the loss where it is the network's
  ! own (objective, of the parent). Its weights precede its manifold
  ! (start); every other component is formed when the network is
  ! connected to its inputs.
  !-------------------------------------------------------------------!

  type, extends(continuous_lagrangian) :: network
     ! the names of the weights and their values at the start, the
     ! design of the manifold
     type(parameter)          , allocatable :: start(:)
     ! the fields the first layer reads, and those the network returns
     type(continuous_field)   , allocatable :: input(:), output(:)
     ! the weights, coordinates of the design factor
     type(continuous_field)   , allocatable :: weight(:)
     ! the activations that are unknowns of the manifold: none where
     ! the layers are eliminated into the output
     type(continuous_field)   , allocatable :: activation(:)
     ! the layers, and the multiplier of each, one component a unit:
     ! the errors backpropagated to its activations
     type(continuous_residual), allocatable :: layer(:)
     type(continuous_field)   , allocatable :: multiplier(:)
     ! the pin of the weights at the design of the manifold, w - w_0,
     ! and its multiplier, -dJ/dw; neither is a term of the network
     type(continuous_residual), allocatable :: pin
     type(continuous_field)   , allocatable :: reaction
     ! the word before every name the network declares, so that two
     ! networks are stated on one manifold
     character(len=MAX_NAME)                :: label = ''
   contains
     procedure :: design      => network_design
     procedure :: num_weights => network_num_weights
     procedure :: squared_length => network_squared_length
     procedure :: bound       => network_bound
     procedure :: connect     => network_connect
     procedure, non_overridable :: compose => network_compose
  end type network

  interface network
     module procedure network_of_layers
  end interface network

  !-------------------------------------------------------------------!
  ! Type that models the weights of a layer by their numbers among the
  ! network's: matrix(i, j) from unit j before it to its unit i, and
  ! bias(i), zero where the network has none
  !-------------------------------------------------------------------!

  type :: affine_numbers
     integer, allocatable :: matrix(:,:), bias(:)
  end type affine_numbers

  !-------------------------------------------------------------------!
  ! Type that models the dense network, every unit reading every unit
  ! of the layer before it and the output affine in the last layer,
  !
  !      h_0 = input,  h_l = sigma(W_l h_(l-1) + b_l),  output = W h + b
  !
  ! in either of two forms, one Lagrangian before and after the
  ! elimination of its layers:
  !
  !      stated       each activation an unknown with its own law, whose
  !                   multiplier is the error backpropagated to it
  !      eliminated   the activations substituted into the output, so
  !                   that the multiplier of the law that reads the
  !                   output contains them
  !-------------------------------------------------------------------!

  type, extends(network) :: dense_network
     ! the units of the input, of each layer in turn and of the output
     integer                                        :: num_inputs = 0, num_outputs = 0
     integer                          , allocatable :: width(:)
     logical                                        :: stated = .true.
     ! whether each unit and each output adds a bias to its sum
     logical                                        :: biased = .true.
     procedure(scalar_function), pointer, nopass    :: nonlinearity => hyperbolic_tangent
     type(affine_numbers), private    , allocatable :: affine(:)
   contains
     procedure :: connect => dense_connect
  end type dense_network

  interface dense_network
     module procedure create_dense_network
  end interface dense_network

  !-------------------------------------------------------------------!
  ! Type that extends a history by the polynomial and the correction a
  ! network trained on its last steps states
  !-------------------------------------------------------------------!

  type, extends(history_extension) :: network_extension
     private
     type(polynomial_extension) :: polynomial
   contains
     procedure :: instants_read => network_instants
     procedure :: extended      => network_extended
     procedure :: reads_stages  => network_reads_stages
     procedure, private :: correction
  end type network_extension

  interface network_extension
     module procedure create_network_extension
  end interface network_extension

contains

  !===================================================================!
  ! Creates the network of the layers given, on the manifold given,
  ! from its inputs, through its activations, to its outputs, by its
  ! weights, coordinates of the manifold. Each layer is a residual of
  ! one condition. The loss is optional, the objective of the network
  ! where no other Lagrangian states it. The multipliers of the layers
  ! are named lambda_h, or lambda_h1, lambda_h2 and so on where they are
  ! several, after the label.
  !===================================================================!

  function network_of_layers(of, on, from, through, to, by, loss, label) result(this)

    type(continuous_residual) , intent(in)           :: of(:)
    class(continuous_manifold), intent(in)           :: on
    type(continuous_field)    , intent(in)           :: from(:), through(:), to(:), by(:)
    type(continuous_field)    , intent(in), optional :: loss
    character(len=*)          , intent(in), optional :: label
    type(network)                                    :: this

    integer :: k, j

    if (present(label)) this % label = label
    allocate(this % start(size(by)))
    do k = 1, size(by)
       if (.not. by(k) % design_coordinate) then
          error stop 'operation_network: a weight is a coordinate of the design factor'
       end if
       do j = 1, size(on % design_parameter)
          if (trim(on % design_parameter(j) % name) == by(k) % name) this % start(k) = on % design_parameter(j)
       end do
    end do
    this % input      = from
    this % activation = through
    this % output     = to
    call this % compose(of, on)
    if (present(loss)) this % objective = functional_sum([loss])

  end function network_of_layers

  !===================================================================!
  ! Returns the design of the network's manifold: one parameter a
  ! weight, at the values given or else at the start
  !===================================================================!

  function network_design(this, at) result(design)

    class(network), intent(in)           :: this
    real(dp)      , intent(in), optional :: at(:)
    type(parameter), allocatable         :: design(:)

    integer :: k

    design = this % start
    if (present(at)) then
       if (size(at) /= size(design)) error stop 'operation_network: one value is required per weight'
       do k = 1, size(at)
          design(k) % value = at(k)
       end do
    end if

  end function network_design

  !===================================================================!
  ! Returns the number of weights
  !===================================================================!

  pure integer function network_num_weights(this)

    class(network), intent(in) :: this

    network_num_weights = size(this % start)

  end function network_num_weights

  !===================================================================!
  ! Returns |w|^2, the squared length of the weights, a field of the
  ! design of the manifold given: the objective of the network of least
  ! weights, where the misfit is a law within a tolerance
  !===================================================================!

  function network_squared_length(this, on) result(square)

    class(network)            , intent(in)    :: this
    class(continuous_manifold), intent(inout) :: on
    type(continuous_field)                    :: square

    type(continuous_field) :: w
    integer                :: k

    w      = on % coordinate(trim(this % start(1) % name))
    square = w**2
    do k = 2, size(this % start)
       w      = on % coordinate(trim(this % start(k) % name))
       square = square + w**2
    end do

  end function network_squared_length

  !===================================================================!
  ! Returns the bound of the weights by a radius, |w|^2 - R^2 <= 0, an
  ! inequality on the design of the manifold given, paired with a
  ! multiplier where the weights are trained: the network may be
  ! connected on several manifolds, and its bound is stated on one
  !===================================================================!

  function network_bound(this, by, on) result(bound)

    class(network)            , intent(in)    :: this
    real(dp)                  , intent(in)    :: by
    class(continuous_manifold), intent(inout) :: on
    type(continuous_residual)                 :: bound

    bound = continuous_residual(on % design(), [this % squared_length(on) - by**2], inequality=.true.)

  end function network_bound

  !===================================================================!
  ! Connects the network to its inputs on the manifold, where its
  ! activations are declared, functions of the coordinates given or
  ! else of every one of the manifold. A kind states here what its
  ! layers couple. Invalid input: the network of layers given, which
  ! its constructor has connected.
  !===================================================================!

  subroutine network_connect(this, from, on, along)

    class(network)            , intent(inout)        :: this
    type(continuous_field)    , intent(in)           :: from(:)
    class(continuous_manifold), intent(inout)        :: on
    type(continuous_field)    , intent(in), optional :: along(:)

    associate (unread => [from]); end associate
    associate (unread => on % identity); end associate
    if (present(along)) then
       associate (unread => [along]); end associate
    end if
    error stop 'operation_network: the network ' // trim(this % label) // ' of layers given is connected by its constructor'

  end subroutine network_connect

  !===================================================================!
  ! Composes the network's Lagrangian of its layers on the manifold:
  ! the weights from their names, each layer paired with its
  ! multiplier, which declares the activations the layer determines, the
  ! layers' equations in the order of the activations, and the pin of the weights at the
  ! design of the manifold with its reaction
  !===================================================================!

  subroutine network_compose(this, of, on)

    class(network)            , intent(inout) :: this
    type(continuous_residual) , intent(in)    :: of(:)
    class(continuous_manifold), intent(in)    :: on

    type(continuous_lagrangian)         :: paired
    type(continuous_field), allocatable :: pinned(:)
    character(len=8)                    :: digits
    integer                             :: k, j, n

    if (size(this % start) == 0) error stop 'operation_network: a network has one weight at least'
    if (allocated(this % weight)) deallocate(this % weight)
    allocate(this % weight(size(this % start)), pinned(size(this % start)))
    do k = 1, size(this % start)
       this % weight(k) = on % coordinate(trim(this % start(k) % name))
       do j = 1, size(on % design_parameter)
          if (on % design_parameter(j) % name /= this % start(k) % name) cycle
          pinned(k) = this % weight(k) - on % design_parameter(j) % value
       end do
    end do

    if (allocated(this % pair))       deallocate(this % pair)
    if (allocated(this % multiplier)) deallocate(this % multiplier)
    this % layer = of
    allocate(this % pair(0), this % multiplier(size(of)))
    if (sum([(size(of(k) % term(1) % equation), k = 1, size(of))]) /= size(this % activation)) then
       error stop 'operation_network: the layers state one equation for each activation'
    end if
    n = 0
    do k = 1, size(of)
       digits = ''
       if (size(of) > 1) write(digits, '(i0)') k
       associate (m => size(of(k) % term(1) % equation))
         this % multiplier(k) = of(k) % multiplier('lambda_' // trim(this % label) // 'h' // trim(digits), &
              & row_of=this % activation(n + 1:n + m))
         n = n + m
       end associate
       paired      = this % multiplier(k)*of(k)
       this % pair = [this % pair, paired % pair]
    end do

    this % pin      = continuous_residual(on % design(), pinned)
    this % reaction = this % pin % multiplier('kappa' // trim(this % label))

  end subroutine network_compose

  !===================================================================!
  ! Creates the dense network from a number of inputs, through layers of
  ! the widths given, to a number of outputs, by the weights given at
  ! the start. No width, through=[integer ::], is an affine map, and
  ! without biases, biased=.false., the linear combination of its
  ! inputs, a law linear in its weights such as w_1 r + w_2 r^3 from
  ! the inputs r and r^3.
  !
  ! The weights are numbered layer by layer and unit by unit, the
  ! weights into a unit and then its bias; a unit of the last layer is
  ! followed by its weights to the outputs, and the biases of the
  ! outputs are last. With one layer of H units from inputs q and p to
  ! one output,
  !
  !      w1_1_1 w1_1_2 b1_1 w2_1_1 | w1_2_1 w1_2_2 b1_2 w2_1_2 | ... | b2_1
  !
  ! w2_1_3 the weight of layer 2 into its unit 1 from unit 3 before it.
  ! Without a start the values are fixed, nonzero and within 0.6 over
  ! the square root of the units read, and the biases of the outputs
  ! zero, so that no unit is saturated and no two units are equal.
  ! Invalid input: a width below one; a start of another number of
  ! values; a name longer than a design coordinate's.
  !===================================================================!

  function create_dense_network(from, through, to, by, nonlinearity, stated, biased, label) result(this)

    integer                   , intent(in)           :: from, through(:), to
    real(dp)                  , intent(in), optional :: by(:)
    procedure(scalar_function)            , optional :: nonlinearity
    logical                   , intent(in), optional :: stated, biased
    character(len=*)          , intent(in), optional :: label
    type(dense_network)                              :: this

    integer, allocatable :: units(:)
    integer              :: l, i, j, n, last

    if (from < 1 .or. to < 1 .or. any(through < 1)) then
       error stop 'operation_network: a dense network has one input, one unit a layer and one output at least'
    end if
    if (present(label))        this % label        =  label
    if (present(stated))       this % stated       =  stated
    if (present(biased))       this % biased       =  biased
    if (present(nonlinearity)) this % nonlinearity => nonlinearity
    this % num_inputs  = from
    this % num_outputs = to
    this % width       = through
    units = [from, through, to]
    last  = size(through)
    allocate(this % affine(last + 1))
    do l = 1, last + 1
       allocate(this % affine(l) % matrix(units(l + 1), units(l)), this % affine(l) % bias(units(l + 1)), source=0)
    end do
    n = sum([(units(l + 1)*(units(l) + merge(1, 0, this % biased)), l = 1, last + 1)])
    allocate(this % start(n))

    n = 0
    do l = 1, last
       do i = 1, units(l + 1)
          do j = 1, units(l)
             call number(this % affine(l) % matrix(i, j), l, 'w', i, j, 0.6_dp/sqrt(real(units(l), dp)))
          end do
          if (this % biased) call number(this % affine(l) % bias(i), l, 'b', i, 0, 0.2_dp)
          if (l == last) then
             do j = 1, to
                call number(this % affine(l + 1) % matrix(j, i), l + 1, 'w', j, i, 0.6_dp/sqrt(real(units(l + 1), dp)))
             end do
          end if
       end do
    end do
    do i = 1, to
       if (last == 0) then
          do j = 1, from
             call number(this % affine(1) % matrix(i, j), 1, 'w', i, j, 0.6_dp/sqrt(real(from, dp)))
          end do
       end if
       if (this % biased) call number(this % affine(last + 1) % bias(i), last + 1, 'b', i, 0, 0.0_dp)
    end do
    if (present(by)) then
       if (size(by) /= n) error stop 'operation_network: one value is required per weight'
       do i = 1, n
          this % start(i) % value = by(i)
       end do
    end if

  contains

    ! Numbers the next weight, letter w of layer l into unit i from unit
    ! j, or b its bias, and names it, its start of the magnitude given
    subroutine number(entry, l, letter, i, j, magnitude)
      integer     , intent(out) :: entry
      integer     , intent(in)  :: l, i, j
      character   , intent(in)  :: letter
      real(dp)    , intent(in)  :: magnitude
      character(len=64) :: name
      n     = n + 1
      entry = n
      if (j > 0) then
         write(name, '(a, a, i0, a, i0, a, i0)') trim(this % label), letter, l, '_', i, '_', j
      else
         write(name, '(a, a, i0, a, i0)') trim(this % label), letter, l, '_', i
      end if
      if (len_trim(name) > MAX_NAME) then
         error stop 'operation_network: the name of the weight ' // trim(name) // ' is longer than a design coordinate''s'
      end if
      this % start(n) = parameter(trim(name), magnitude*sin(2.1_dp*n + 0.3_dp))
    end subroutine number

  end function create_dense_network

  !===================================================================!
  ! Connects the dense network to its inputs on the manifold: the
  ! activations of each layer in turn, unknowns h1, h2 and so on, or
  ! h1_1, h1_2 where the layers are several, with the layer's law where
  ! the network is stated, and substituted where it is eliminated; and
  ! the outputs
  !===================================================================!

  subroutine dense_connect(this, from, on, along)

    class(dense_network)      , intent(inout)        :: this
    type(continuous_field)    , intent(in)           :: from(:)
    class(continuous_manifold), intent(inout)        :: on
    type(continuous_field)    , intent(in), optional :: along(:)

    type(continuous_field)   , allocatable :: before(:), after(:), law(:), w(:)
    type(continuous_residual), allocatable :: layers(:)
    character(len=32)                      :: name
    integer                                :: l, i, k

    if (size(from) /= this % num_inputs) error stop 'operation_network: one field is required per input'
    allocate(w(size(this % start)), layers(0))
    do k = 1, size(w)
       w(k) = on % coordinate(trim(this % start(k) % name))
    end do
    this % input = from
    if (allocated(this % activation)) deallocate(this % activation)
    allocate(this % activation(0))

    before = from
    do l = 1, size(this % width)
       allocate(after(this % width(l)), law(this % width(l)))
       if (this % stated) then
          do i = 1, size(after)
             if (size(this % width) == 1) then
                write(name, '(a, a, i0)') trim(this % label), 'h', i
             else
                write(name, '(a, a, i0, a, i0)') trim(this % label), 'h', l, '_', i
             end if
             after(i) = on % unknown(trim(name), along)
          end do
          this % activation = [this % activation, after]
       end if
       do i = 1, size(after)
          law(i) = this % nonlinearity(sum_into(this % affine(l), i))
          if (this % stated) then
             law(i) = after(i) - law(i)
          else
             after(i) = law(i)
          end if
       end do
       if (this % stated) layers = [layers, continuous_residual(on, law)]
       call move_alloc(after, before)
       deallocate(law)
    end do

    if (allocated(this % output)) deallocate(this % output)
    allocate(this % output(this % num_outputs))
    associate (last => this % affine(size(this % affine)))
      do i = 1, this % num_outputs
         if (this % biased) then
            this % output(i) = w(last % bias(i)) + w(last % matrix(i, 1))*before(1)
         else
            this % output(i) = w(last % matrix(i, 1))*before(1)
         end if
         do k = 2, size(before)
            this % output(i) = this % output(i) + w(last % matrix(i, k))*before(k)
         end do
      end do
    end associate
    call this % compose(layers, on)

  contains

    ! The sum into unit i of a layer: the weights times the units before
    ! it, and its bias
    function sum_into(affine, i) result(z)
      type(affine_numbers), intent(in) :: affine
      integer             , intent(in) :: i
      type(continuous_field)           :: z
      integer :: j
      z = w(affine % matrix(i, 1))*before(1)
      do j = 2, size(before)
         z = z + w(affine % matrix(i, j))*before(j)
      end do
      if (this % biased) z = z + w(affine % bias(i))
    end function sum_into

  end subroutine dense_connect

  !===================================================================!
  ! Returns tanh(z), the nonlinearity of a layer where none is given
  !===================================================================!

  function hyperbolic_tangent(z) result(sigma)

    type(continuous_field), intent(in) :: z
    type(continuous_field)             :: sigma

    sigma = tanh(z)

  end function hyperbolic_tangent

  !===================================================================!
  ! Creates the extension by a network, the polynomial its start
  !===================================================================!

  function create_network_extension() result(this)

    type(network_extension) :: this

    this % polynomial = polynomial_extension()

  end function create_network_extension

  !===================================================================!
  ! Returns the instants the extension reads: those of the steps that
  ! determine the weights of an unknown of the second degree, with the
  ! polynomial's before the first of them
  !===================================================================!

  pure integer function network_instants(this, depth) result(count)

    class(network_extension), intent(in) :: this
    integer                 , intent(in) :: depth

    integer, parameter :: components = 3

    associate (unread => depth); end associate

    count = 2 * components + 2 + this % polynomial % instants_read(3)

  end function network_instants

  !===================================================================!
  ! Returns true: a stage's correction, as an instant's, is learned
  ! from its own past
  !===================================================================!

  pure logical function network_reads_stages(this) result(reads)

    class(network_extension), intent(in) :: this

    associate (unread => this); end associate

    reads = .true.

  end function network_reads_stages

  !===================================================================!
  ! Extends the history to the instant at: the polynomial's extension
  ! and the correction the network states there, trained on the last
  ! steps of the history, every cell's alike
  !===================================================================!

  subroutine network_extended(this, history, times, at, x)

    class(network_extension), intent(in)    :: this
    real(dp)                , intent(in)    :: history(:,:,:)
    real(dp)                , intent(in)    :: times(:)
    real(dp)                , intent(in)    :: at
    real(dp)                , intent(inout) :: x(:,:)

    ! the samples: what the network reads, z, and the corrections it
    ! states, c, a column each
    real(dp), allocatable :: z(:,:), c(:,:)
    real(dp), allocatable :: read(:,:), step(:,:)

    ! the scale of each input and of each correction
    real(dp), allocatable :: of_read(:), of_c(:)

    ! the weights, and the correction they state at the instant at
    real(dp), allocatable :: w(:,:), state(:,:), change(:,:)

    real(dp) :: h
    integer  :: n, na, nc, k, first, samples, i, j, s, a

    na = size(x, 1)
    nc = size(x, 2)
    n  = size(times)

    ! a history of one instant has no step to train on
    if (n < 2) then
       call this % polynomial % extended(history, times, at, x)
       return
    end if

    ! the instants of a block, from the length of the last step
    h = at - times(n)
    k = max(1, nint(h / (times(n) - times(n - 1))))

    ! the steps made whose correction, and the one before, the history
    ! states; the last of them, as many as determine the weights
    first   = 2 * k + 2
    samples = min(n - first + 1, 2 * na)

    if (samples < 1) then
       call this % polynomial % extended(history(:, :, max(1, n - 2):), times(max(1, n - 2):), at, x)
       return
    end if

    ! the samples of every cell
    allocate(z(2 * na, samples * nc), c(na, samples * nc))

    s = 0
    do i = n - samples + 1, n

       read = inputs(i - k, times(i) - times(i - k))
       step = scaled(this % correction(history, times, i, k), times(i) - times(i - k))

       do j = 1, nc
          s       = s + 1
          z(:, s) = read(:, j)
          c(:, s) = step(:, j)
       end do

    end do

    ! each input and each component of the correction scaled to one
    of_read = maxval(abs(z), dim=2)
    of_c    = maxval(abs(c), dim=2)

    where (of_read <= 0.0_dp) of_read = 1.0_dp
    where (of_c    <= 0.0_dp) of_c    = 1.0_dp

    ! the weights trained on the samples
    w = trained(z / spread(of_read, 2, size(z, 2)), &
         &      c / spread(of_c   , 2, size(c, 2)))

    ! the correction the network states at the instant at
    state  = inputs(n, h)
    change = matmul(w, state / spread(of_read, 2, nc)) * spread(of_c, 2, nc)

    ! the polynomial's extension, corrected
    call this % polynomial % extended(history(:, :, max(1, n - 2):), times(max(1, n - 2):), at, x)

    do a = 1, na
       x(a, :) = x(a, :) + change(a, :) / h**(a - 1)
    end do

  contains

    !-----------------------------------------------------------------!
    ! Returns what the network reads to state the correction a step h
    ! ahead of instant i: the state there and its own correction
    !-----------------------------------------------------------------!

    function inputs(i, h) result(read)

      integer , intent(in)  :: i
      real(dp), intent(in)  :: h
      real(dp), allocatable :: read(:,:)

      real(dp), allocatable :: of_state(:,:), of_correction(:,:)

      of_state      = scaled(history(:, :, i), h)
      of_correction = scaled(this % correction(history, times, i, k), h)

      ! a cell a column: its state, then its correction
      read = transpose(reshape([transpose(of_state), transpose(of_correction)], [nc, 2 * na]))

    end function inputs

  end subroutine network_extended

  !===================================================================!
  ! Returns the correction of instant i: its state less the polynomial's
  ! extension to it from the instants up to k before it
  !===================================================================!

  function correction(this, history, times, i, k) result(c)

    class(network_extension), intent(in) :: this
    real(dp)                , intent(in) :: history(:,:,:)
    real(dp)                , intent(in) :: times(:)
    integer                 , intent(in) :: i, k
    real(dp), allocatable                :: c(:,:)

    integer :: from

    from = max(1, i - k - 2)
    c    = history(:, :, i - k)

    call this % polynomial % extended(history(:, :, from:i - k), times(from:i - k), times(i), c)

    c = history(:, :, i) - c

  end function correction

  !===================================================================!
  ! Returns the components each times the power of the step of its
  ! order, h^a x^(a): a displacement each
  !===================================================================!

  pure function scaled(x, h) result(displacement)

    real(dp), intent(in)  :: x(:,:)
    real(dp), intent(in)  :: h
    real(dp), allocatable :: displacement(:,:)

    integer :: a

    displacement = x

    do a = 2, size(x, 1)
       displacement(a, :) = x(a, :) * h**(a - 1)
    end do

  end function scaled

  !===================================================================!
  ! Returns the weights of the linear network from the inputs z to the
  ! outputs c, a sample a column, at the minimum of its Lagrangian; zero
  ! where its minimization does not converge
  !===================================================================!

  function trained(z, c) result(w)

    real(dp), intent(in)  :: z(:,:)
    real(dp), intent(in)  :: c(:,:)
    real(dp), allocatable :: w(:,:)

    type(dense_network)         :: net
    type(continuous_manifold)   :: omega
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: t, loss, misfit
    type(continuous_field)      :: inputs(size(z, 1))
    type(continuous_residual)   :: law
    type(continuous_lagrangian) :: L
    type(discrete_lagrangian)   :: L_h
    type(discrete_field)        :: solution, weights
    integer                     :: s, i, j, k, printed

    ! the network, its weights the design of its manifold
    net   = dense_network(from=size(z, 1), through=[integer ::], to=size(c, 1), biased=.false.)
    omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), design=net % design())
    t     = omega % coordinate('t')
    loss  = omega % unknown('loss', [t])

    ! the misfit of every sample, and the least weights at the rounding
    misfit = real(size(z), dp) * epsilon(1.0_dp) * net % squared_length(omega)

    do s = 1, size(z, 2)

       do i = 1, size(inputs)
          inputs(i) = continuous_field(omega, [z(i, s)])
       end do

       call net % connect(from=inputs, on=omega)

       do i = 1, size(c, 1)
          misfit = misfit + (net % output(i) - c(i, s))**2
       end do

    end do

    ! the Lagrangian: the loss an unknown, its law paired with its
    ! multiplier
    law = continuous_residual(omega, [loss - misfit / 2.0_dp])
    L   = integral(loss, over=omega % time()) + law % multiplier('lambda')*law

    omega_h = omega % discretize(time=points(2), design=expansion(order=1), scheme=chain([dirk(2)], from=[1]))
    L_h     = restriction(L, onto=omega_h)

    ! trained by the one minimize, silently
    printed = verbosity
    call set_verbosity(0)
    call L_h % minimize(solution)
    call set_verbosity(printed)

    allocate(w(size(c, 1), size(z, 1)), source=0.0_dp)
    if (.not. solution % outcome % converged) return

    ! the weights, an output a row
    weights = solution % fields([(net % start(k) % name, k = 1, net % num_weights())])

    k = 0
    do i = 1, size(w, 1)
       do j = 1, size(w, 2)
          k       = k + 1
          w(i, j) = weights % value(1, k)
       end do
    end do

  end function trained

end module operation_network
