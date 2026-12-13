!=====================================================================!
! THE DAMPING OF AN OSCILLATOR AS A CLOSURE OF ITS WEIGHTS
!
! A closure states the force N(q, p; w) that a learned law of motion
! reads, of the displacement q, the velocity p and the weights w, the
! coordinates of the design factor. Each closure names its weights and
! their start, and forms the force from the fields q and p and the
! coordinate fields of its weights:
!
!      cubic_damping   N = w_1 p + w_2 q^2 p, the family of Van der
!                      Pol's damping nu (1 - q^2) p, which it is at
!                      w = (nu, -nu)
!      perceptron      N = sum over k of c_k tanh(a_k q + b_k p + d_k)
!                      + e, one hidden layer of tanh units
!
! The layers of the perceptron are laws, in either of two forms:
!
!      eliminated   the hidden activations h_k = tanh(a_k q + b_k p
!                   + d_k) substituted into N, so that the law of
!                   motion reads one field and the reverse sweep of
!                   that law is backpropagation through them;
!      stated       each h_k an unknown of time with its own law,
!                   h_k - tanh(a_k q + b_k p + d_k) = 0, paired with
!                   its multiplier, and N = c . h + e. The multiplier
!                   of the k-th law is the error backpropagated to the
!                   k-th hidden unit at each instant.
!
! The two forms are one Lagrangian, the second before and the first
! after the elimination of the hidden laws. The library's fields have
! no tanh; it is composed of the exponential,
!
!      tanh(z) = 1 - 2 / (exp(2 z) + 1),
!
! whose jets the library tabulates, so that every derivative in q, p,
! h and w is exact.
!
! The weights of a perceptron of width H are numbered unit by unit,
!
!      a1 b1 d1 c1 | a2 b2 d2 c2 | ... | aH bH dH cH | e,
!
! 4 H + 1 of them, and start from fixed values, small and nonzero, so
! that every weight of every hidden unit has a nonzero derivative of J
! at the start, no unit is saturated, and the trust region of the
! design's first step, a quarter of the start's length, is bounded.
!=====================================================================!

module network_closure

  use util_precision    , only : dp
  use operation_manifold, only : parameter
  use operation_field   , only : continuous_field, exp, operator(+), operator(-), operator(*), operator(/)

  implicit none

  private
  public :: closure, cubic_damping, perceptron

  !-------------------------------------------------------------------!
  ! Type that models a closure: the names of its weights, the design
  ! coordinates, their start, and the number of hidden activations it
  ! states as unknowns of time, none where its layers are eliminated
  !-------------------------------------------------------------------!

  type, abstract :: closure
     character(len=8), allocatable :: name(:)
     real(dp)        , allocatable :: start(:)
     integer                       :: hidden = 0
   contains
     procedure(force_interface), deferred :: force
     procedure :: hidden_laws => closure_hidden_laws
     procedure :: design      => closure_design
     procedure :: num_weights => closure_num_weights
  end type closure

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the force of the closure, of the displacement q,
     ! the velocity p, the coordinate fields w of its weights and the
     ! hidden activations h it states as unknowns
     !----------------------------------------------------------------!

     function force_interface(this, q, p, w, h) result(force)
       import :: closure, continuous_field
       class(closure)        , intent(in) :: this
       type(continuous_field), intent(in) :: q, p, w(:), h(:)
       type(continuous_field)             :: force
     end function force_interface

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the cubic damping w_1 p + w_2 q^2 p
  !-------------------------------------------------------------------!

  type, extends(closure) :: cubic_damping
   contains
     procedure :: force => cubic_force
  end type cubic_damping

  interface cubic_damping
     module procedure create_cubic_damping
  end interface cubic_damping

  !-------------------------------------------------------------------!
  ! Type that models the perceptron of one hidden layer of tanh units
  !-------------------------------------------------------------------!

  type, extends(closure) :: perceptron
     integer :: width = 0
   contains
     procedure :: force       => perceptron_force
     procedure :: hidden_laws => perceptron_hidden_laws
  end type perceptron

  interface perceptron
     module procedure create_perceptron
  end interface perceptron

contains

  !===================================================================!
  ! Creates the cubic damping, its weights from the start given
  !===================================================================!

  function create_cubic_damping(start) result(this)

    real(dp), intent(in) :: start(2)
    type(cubic_damping)  :: this

    this % name  = ['w1', 'w2']
    this % start = start

  end function create_cubic_damping

  !===================================================================!
  ! Creates the perceptron of the width given, its hidden activations
  ! stated as unknowns when stated is true and eliminated otherwise,
  ! its weights from fixed values: input weights of magnitude at most
  ! 0.6, biases at most 0.2, output weights at most 0.3, and the output
  ! bias zero
  !===================================================================!

  function create_perceptron(width, stated) result(this)

    integer, intent(in) :: width
    logical, intent(in) :: stated
    type(perceptron)    :: this

    integer          :: k, j
    character(len=8) :: digits

    if (width < 1) error stop 'network_closure: a perceptron has one hidden unit at least'
    this % width = width
    if (stated) this % hidden = width
    allocate(this % name(4*width + 1), this % start(4*width + 1))
    do k = 1, width
       j = 4*(k - 1)
       write(digits, '(i0)') k
       this % name(j + 1) = 'a' // trim(digits)
       this % name(j + 2) = 'b' // trim(digits)
       this % name(j + 3) = 'd' // trim(digits)
       this % name(j + 4) = 'c' // trim(digits)
       this % start(j + 1) = 0.6_dp * sin(2.1_dp * k + 0.3_dp)
       this % start(j + 2) = 0.6_dp * cos(1.7_dp * k + 0.5_dp)
       this % start(j + 3) = 0.2_dp * sin(3.3_dp * k)
       this % start(j + 4) = 0.3_dp * cos(2.9_dp * k + 0.1_dp)
    end do
    this % name(4*width + 1)  = 'e'
    this % start(4*width + 1) = 0.0_dp

  end function create_perceptron

  !===================================================================!
  ! Returns the design coordinates of the closure at the values given:
  ! one parameter per weight, for the manifold's design factor
  !===================================================================!

  function closure_design(this, values) result(design)

    class(closure), intent(in)   :: this
    real(dp)      , intent(in)   :: values(:)
    type(parameter), allocatable :: design(:)

    integer :: k

    if (size(values) /= size(this % name)) error stop 'network_closure: one value per weight'
    allocate(design(size(values)))
    do k = 1, size(values)
       design(k) = parameter(trim(this % name(k)), values(k))
    end do

  end function closure_design

  !===================================================================!
  ! Returns the number of weights
  !===================================================================!

  pure integer function closure_num_weights(this)
    class(closure), intent(in) :: this
    closure_num_weights = size(this % name)
  end function closure_num_weights

  !===================================================================!
  ! Returns the laws of the hidden activations: none for a closure
  ! that states no activation as an unknown
  !===================================================================!

  function closure_hidden_laws(this, q, p, w, h) result(laws)

    class(closure)        , intent(in) :: this
    type(continuous_field), intent(in) :: q, p, w(:), h(:)
    type(continuous_field), allocatable :: laws(:)

    associate (unread => [q, p, w, h]); end associate
    if (this % hidden /= 0) error stop 'network_closure: a closure that states hidden activations states their laws'
    allocate(laws(0))

  end function closure_hidden_laws

  !===================================================================!
  ! Returns the cubic damping w_1 p + w_2 q^2 p
  !===================================================================!

  function cubic_force(this, q, p, w, h) result(force)

    class(cubic_damping)  , intent(in) :: this
    type(continuous_field), intent(in) :: q, p, w(:), h(:)
    type(continuous_field)             :: force

    if (size(w) /= this % num_weights() .or. size(h) /= 0) error stop 'network_closure: one coordinate per weight'
    force = w(1)*p + w(2)*q*q*p

  end function cubic_force

  !===================================================================!
  ! Returns the perceptron's output, the sum over k of c_k h_k + e,
  ! each h_k the hidden unknown where the activations are stated and
  ! tanh(a_k q + b_k p + d_k) where they are eliminated
  !===================================================================!

  function perceptron_force(this, q, p, w, h) result(force)

    class(perceptron)     , intent(in) :: this
    type(continuous_field), intent(in) :: q, p, w(:), h(:)
    type(continuous_field)             :: force

    integer :: k, j

    if (size(w) /= this % num_weights()) error stop 'network_closure: one coordinate per weight'
    if (size(h) /= this % hidden) error stop 'network_closure: one unknown per hidden activation stated'
    force = w(4*this % width + 1)
    do k = 1, this % width
       j = 4*(k - 1)
       if (this % hidden > 0) then
          force = force + w(j + 4)*h(k)
       else
          force = force + w(j + 4)*hyperbolic_tangent(w(j + 1)*q + w(j + 2)*p + w(j + 3))
       end if
    end do

  end function perceptron_force

  !===================================================================!
  ! Returns the laws of the hidden activations stated as unknowns,
  ! h_k - tanh(a_k q + b_k p + d_k) = 0, one per unit
  !===================================================================!

  function perceptron_hidden_laws(this, q, p, w, h) result(laws)

    class(perceptron)     , intent(in)  :: this
    type(continuous_field), intent(in)  :: q, p, w(:), h(:)
    type(continuous_field), allocatable :: laws(:)

    integer :: k, j

    if (size(h) /= this % hidden) error stop 'network_closure: one unknown per hidden activation stated'
    allocate(laws(this % hidden))
    do k = 1, this % hidden
       j = 4*(k - 1)
       laws(k) = h(k) - hyperbolic_tangent(w(j + 1)*q + w(j + 2)*p + w(j + 3))
    end do

  end function perceptron_hidden_laws

  !===================================================================!
  ! Returns tanh(z) = 1 - 2 / (exp(2 z) + 1)
  !===================================================================!

  function hyperbolic_tangent(z) result(tanh_z)

    type(continuous_field), intent(in) :: z
    type(continuous_field)             :: tanh_z

    tanh_z = 1.0_dp - 2.0_dp/(exp(2.0_dp*z) + 1.0_dp)

  end function hyperbolic_tangent

end module network_closure
