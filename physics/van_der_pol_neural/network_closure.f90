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
! The cubic damping w_1 p + w_2 q^2 p of the earlier program is gone:
! the pumping and the dissipation it mixed are two slots of the
! oscillator, the pumping declared and the dissipation learned.
!
! The weights of width H are numbered unit by unit in the library's
! order,
!
!      a1 b1 d1 c1 | a2 b2 d2 c2 | ... | aH bH dH cH,
!
! 4 H of them, named w1_k_1, w1_k_2, w1_k_3 and w2_1_k by the library.
! They start from fixed values, small and nonzero (perceptron_start),
! the output weights positive, so that the start is admissible, every
! weight of every unit has a nonzero derivative of J at the start, and
! no unit is saturated.
!=====================================================================!

module network_closure

  use util_precision    , only : dp
  use operation_manifold, only : continuous_manifold
  use operation_field   , only : continuous_field, exp, operator(+), operator(-), operator(*), operator(/)
  use operation_network , only : dense_network
  use oscillator_models , only : scalar_model

  implicit none

  private
  public :: perceptron_dissipation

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
  end type perceptron_dissipation

  interface perceptron_dissipation
     module procedure create_perceptron_dissipation
  end interface perceptron_dissipation

contains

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
