!=====================================================================!
! THE DAMPING OF AN OSCILLATOR AS A NETWORK OF ITS WEIGHTS
!
! A closure is a network (operation_network) that returns the force
! N(q, p; w) a learned law of motion reads, from the displacement q and
! the velocity p, by the weights w, the coordinates of the design
! factor. Two networks state it:
!
!      cubic_damping   N = w_1 p + w_2 q^2 p, the family of Van der
!                      Pol's damping nu (1 - q^2) p, which it is at
!                      w = (nu, -nu); a network of no layer, its output
!                      a formula of the oscillator, stated here
!      dense_network   N = sum over k of c_k tanh(a_k q + b_k p + d_k)
!                      + e, one hidden layer of tanh units, the
!                      library's, from the start perceptron_start
!
! The layer of the dense network is stated or eliminated, one
! Lagrangian before and after the elimination of its laws:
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
! The weights of a dense network of width H are numbered unit by unit,
!
!      a1 b1 d1 c1 | a2 b2 d2 c2 | ... | aH bH dH cH | e,
!
! 4 H + 1 of them, named w1_k_1, w1_k_2, b1_k, w2_1_k and b2_1 by the
! library. They start from fixed values, small and nonzero, so that
! every weight of every hidden unit has a nonzero derivative of J at
! the start, no unit is saturated, and the trust region of the design's
! first step, a quarter of the start's length, is bounded.
!=====================================================================!

module network_closure

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold, parameter
  use operation_field     , only : continuous_field, operator(+), operator(*)
  use operation_lagrangian, only : continuous_residual
  use operation_network   , only : network

  implicit none

  private
  public :: cubic_damping, perceptron_start

  !-------------------------------------------------------------------!
  ! Type that models the cubic damping w_1 p + w_2 q^2 p, a network of
  ! no layer
  !-------------------------------------------------------------------!

  type, extends(network) :: cubic_damping
   contains
     procedure :: connect => cubic_connect
  end type cubic_damping

  interface cubic_damping
     module procedure create_cubic_damping
  end interface cubic_damping

contains

  !===================================================================!
  ! Creates the cubic damping, its weights from the start given
  !===================================================================!

  function create_cubic_damping(start) result(this)

    real(dp), intent(in) :: start(2)
    type(cubic_damping)  :: this

    this % start = [parameter('w1', start(1)), parameter('w2', start(2))]

  end function create_cubic_damping

  !===================================================================!
  ! Connects the cubic damping to the displacement and the velocity,
  ! from = [q, p], on the manifold: its output w_1 p + w_2 q^2 p
  !===================================================================!

  subroutine cubic_connect(this, from, on, along)

    class(cubic_damping)      , intent(inout)        :: this
    type(continuous_field)    , intent(in)           :: from(:)
    class(continuous_manifold), intent(inout)        :: on
    type(continuous_field)    , intent(in), optional :: along(:)

    if (size(from) /= 2) error stop 'network_closure: the cubic damping reads the displacement and the velocity'
    if (present(along)) then
       associate (unread => [along]); end associate
    end if
    this % input = from
    if (.not. allocated(this % activation)) allocate(this % activation(0))
    this % output = [on % coordinate('w1')*from(2) + on % coordinate('w2')*from(1)*from(1)*from(2)]
    call this % compose([continuous_residual ::], on)

  end subroutine cubic_connect

  !===================================================================!
  ! Returns the weights at the start of a dense network of one layer
  ! of the width given, in the library's order: input weights of
  ! magnitude at most 0.6, biases at most 0.2, output weights at most
  ! 0.3, and the output bias zero
  !===================================================================!

  pure function perceptron_start(width) result(start)

    integer, intent(in) :: width
    real(dp)            :: start(4*width + 1)

    integer :: k, j

    do k = 1, width
       j = 4*(k - 1)
       start(j + 1) = 0.6_dp * sin(2.1_dp * k + 0.3_dp)
       start(j + 2) = 0.6_dp * cos(1.7_dp * k + 0.5_dp)
       start(j + 3) = 0.2_dp * sin(3.3_dp * k)
       start(j + 4) = 0.3_dp * cos(2.9_dp * k + 0.1_dp)
    end do
    start(4*width + 1) = 0.0_dp

  end function perceptron_start

end module network_closure
