!=====================================================================!
! The laws of a network, a Lagrangian whose laws are layers
! (operation_network).
!
! THE SETTING. A motion u of [0, 1] whose law reads a network of its
! weights w,
!
!      u_t + u - N(u; w) = 0,  u(0) = 1,  J = int (u - (1 - t))^2 / 2 dt
!
! marched by bdf(2) from dirk(2) on 21 instants.
!
! THE PROPOSITIONS:
!
!      the members: a stated network of widths 3 and 2 from one input to
!         one output has 17 weights, 5 activations and 2 layers, one
!         multiplier a layer, and an eliminated one has no layer
!      the gradient: the reaction of the pin is -dJ/dw, by central
!         differences of J
!      the two forms: the layers stated and the layers eliminated give
!         one J and one gradient
!      the layers given: network(of=...), its layer written out here,
!         gives the J and the gradient of the dense network
!      the linear combination: without a layer and without biases the
!         network is w_1 u + w_2 u^3, written out here
!      the weights shared: one network connected to two equal motions
!         has twice the J and twice the gradient of one
!      the training: the pin removed and the bound attached, J falls,
!         and the reaction at the weights found is zero to the
!         tolerance, the bound inactive, for the linear combination,
!         whose optimum is one point
!      the misfit within a tolerance: J alone leaves the weights of a
!         layer of tanh units free along a valley; the least |w|^2/2
!         with J <= epsilon selects a point of it, its conditions met
!         and J at epsilon. The tolerance is a coordinate of the design
!         pinned at its value: the reaction of its pin, kappa_epsilon =
!         -d(|w|^2/2)/d epsilon by central differences, is mu_J /
!         epsilon, mu_J the multiplier of J/epsilon - 1 <= 0; and
!         Newton's iteration on the expansion's hessian, begun from the
!         least weights moved and from mu_J, finds them again, in fewer
!         iterates with its model convex along the law of the misfit
!         than shifted
!      the split of two units: a spring whose force is a sum of two
!         units c_k (q + a_k q^3), trained on the motion of q + q^3/5,
!         reads c_1 + c_2 and c_1 a_1 + c_2 a_2 alone. The split law of
!         its slot leaves one split of the weights, the smallest: the
!         units alike, from either of two starts and by either rule of
!         the rank. Two units alike at the start are one: the second is
!         removed, and the first takes its amplitude
!      the law learned from its residual: the network states the rate,
!         u_t = N(t; w), and J = int (u_t + u)^2 / 2 dt, so that u is
!         e^(-t) to 1e-2, with no sample of it given
!
! Given an argument, the program makes one refused call: start, a start
! of another number of values; inputs, a field missing; width, a layer
! of no unit; name, a name longer than a design coordinate's; given, the
! network of layers given connected a second time.
!=====================================================================!

program test_network

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, restriction, tanh, cos, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             restriction, operator(+), operator(*)
  use operation_network     , only : network, dense_network
  use operation_functional  , only : functional_sum
  use operation_family      , only : dirk, bdf, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer, CONVEXITY_ALONG_LAWS, TRUST_BY_CURVATURE
  use operation_split_law   , only : split_law, SPLIT_RANK_BY_PRECISION, SPLIT_RANK_BY_CHANGE

  implicit none

  integer, parameter :: instants = 21

  type(dense_network)   :: deep, deep_eliminated, shallow, linear
  type(network)         :: composed
  type(continuous_manifold) :: omega
  type(continuous_field)    :: u, loss_density
  real(dp), allocatable :: g(:), g_other(:), differences(:), w(:), w_found(:)
  real(dp)              :: J, J_other, J_side(2), J_found, reaction, pin_reaction, error, epsilon_side(2)
  real(dp), allocatable :: w_least(:)
  character(len=16)     :: refused
  integer               :: num_failures, k
  logical               :: converged

  num_failures = 0
  refused = ''
  if (command_argument_count() > 0) then
     call get_command_argument(1, refused)
     call refusal(trim(refused))
     error stop 'test_network: an invalid network was accepted'
  end if
  call set_verbosity(0)

  deep            = dense_network(from=1, through=[3, 2], to=1)
  deep_eliminated = dense_network(from=1, through=[3, 2], to=1, stated=.false.)
  shallow         = dense_network(from=1, through=[2], to=1)
  linear          = dense_network(from=2, through=[integer ::], to=1, by=[0.3_dp, -0.2_dp], biased=.false.)

  ! the members
  omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), design=deep % design())
  u     = omega % unknown('u', [omega % coordinate('t')])
  call deep % connect(from=[u], on=omega)
  call report(deep % num_weights() == 17 .and. size(deep % weight) == 17 .and. size(deep % activation) == 5 .and. &
       &      size(deep % layer) == 2 .and. size(deep % multiplier) == 2 .and. size(deep % input) == 1 .and. &
       &      size(deep % output) == 1 .and. allocated(deep % pin) .and. allocated(deep % reaction), &
       & 'a stated network of widths 3 and 2 has 17 weights, 5 activations, and a multiplier for each of 2 layers')
  omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), design=deep_eliminated % design())
  u     = omega % unknown('u', [omega % coordinate('t')])
  call deep_eliminated % connect(from=[u], on=omega)
  call report(size(deep_eliminated % layer) == 0 .and. size(deep_eliminated % activation) == 0 .and. &
       &      size(deep_eliminated % weight) == 17, 'an eliminated network has no layer and the same weights')

  ! the gradient
  w = deep % start % value
  call solve(deep, w, 1, J, g)
  allocate(differences(size(w)))
  do k = 1, size(w)
     w(k) = w(k) - 1.0e-5_dp
     call solve(deep, w, 1, J_side(1), g_other)
     w(k) = w(k) + 2.0e-5_dp
     call solve(deep, w, 1, J_side(2), g_other)
     w(k) = w(k) - 1.0e-5_dp
     differences(k) = (J_side(2) - J_side(1))/2.0e-5_dp
  end do
  call compare('the reaction of the pin against central differences of J', &
       &       maxval(abs(g - differences))/maxval(abs(g)), 1.0e-8_dp)

  ! the network added before the law that reads it
  call solve(deep, w, 1, J_other, g_other, net_first=.true.)
  call compare('J with the network added before r_u against after', abs(J_other/J - 1.0_dp), 1.0e-12_dp)
  call compare('the gradient with the network added before r_u against after', maxval(abs(g - g_other))/maxval(abs(g)), &
       &       1.0e-12_dp)

  ! the two forms
  call solve(deep_eliminated, w, 1, J_other, g_other)
  call compare('J with the layers eliminated against J with them stated', abs(J_other/J - 1.0_dp), 1.0e-11_dp)
  call compare('the gradient with the layers eliminated against stated', maxval(abs(g - g_other))/maxval(abs(g)), &
       &       1.0e-11_dp)

  ! the layers given
  w = shallow % start % value
  call solve(shallow, w, 1, J, g)
  call solve(composed, w, 1, J_other, g_other, design_of=shallow)
  call compare('J of the layers given against the dense network', abs(J_other/J - 1.0_dp), 1.0e-12_dp)
  call compare('the gradient of the layers given against the dense network', &
       &       maxval(abs(g - g_other))/maxval(abs(g)), 1.0e-11_dp)

  ! the linear combination
  call report(linear % num_weights() == 2, 'the linear combination of two inputs has two weights')
  w = linear % start % value
  call solve(linear, w, 1, J, g)
  call solve(composed, w, 1, J_other, g_other, design_of=linear)
  call compare('J of the linear combination against w_1 u + w_2 u^3', abs(J_other/J - 1.0_dp), 1.0e-12_dp)
  call compare('the gradient of the linear combination against w_1 u + w_2 u^3', &
       &       maxval(abs(g - g_other))/maxval(abs(g)), 1.0e-11_dp)

  ! the weights shared
  w = deep_eliminated % start % value
  call solve(deep_eliminated, w, 1, J, g)
  call solve(deep_eliminated, w, 2, J_other, g_other)
  call compare('J of two equal motions that share a network against twice one', abs(J_other/(2.0_dp*J) - 1.0_dp), &
       &       1.0e-12_dp)
  call compare('the gradient of the two against twice one', maxval(abs(g_other - 2.0_dp*g))/maxval(abs(g)), 1.0e-11_dp)

  ! the training
  w = linear % start % value
  call solve(linear, w, 1, J, g)
  call train(linear, w, 10.0_dp, J_found, w_found, converged)
  call solve(linear, w_found, 1, J_other, g_other)
  print '(a, es11.4, a, es11.4)', ' trained from J = ', J, ' to ', J_found
  call report(converged .and. J_found < J, 'the training of the linear combination meets its conditions and lowers J')
  call compare('J pinned at the weights found against J trained', abs(J_other - J_found)/J, 1.0e-12_dp)
  call compare('the gradient at the weights found against that at the start', maxval(abs(g_other))/maxval(abs(g)), &
       &       1.0e-5_dp)

  ! the misfit within a tolerance, the tolerance a coordinate of the
  ! design pinned at its value
  w = shallow % start % value
  call train(shallow, w, 10.0_dp, J_found, w_found, converged, misfit=1.0e-4_dp, reaction=reaction, &
       &     pin_reaction=pin_reaction)
  print '(a, es11.4, a, es11.4, a, es11.4)', ' the tanh network of least weights with J = ', J_found, ', mu_J ', &
       & reaction, ', kappa_epsilon ', pin_reaction
  call report(converged, 'the least weights of a layer of two tanh units, J within 1e-4, meet their conditions')
  call compare('J at the least weights against its tolerance', abs(J_found/1.0e-4_dp - 1.0_dp), 1.0e-8_dp)
  call compare('epsilon times the reaction of its pin against the multiplier of J / epsilon - 1 <= 0', &
       &       abs(1.0e-4_dp*pin_reaction/reaction - 1.0_dp), 1.0e-8_dp)
  w_least = w_found
  do k = 1, 2
     epsilon_side(k) = 1.0e-4_dp*exp((2*k - 3)*1.0e-3_dp)
     call train(shallow, w_least, 10.0_dp, J_found, w_found, converged, misfit=epsilon_side(k))
     J_side(k) = sum(w_found**2)/2.0_dp
  end do
  call compare('the reaction of the pinned tolerance against differences of |w|^2/2 in it', &
       &       abs(-(J_side(2) - J_side(1))/((epsilon_side(2) - epsilon_side(1))*pin_reaction) - 1.0_dp), 1.0e-5_dp)
  ! Newton's iteration on the expansion's hessian, begun from the least
  ! weights moved and from their multiplier
  w = w_least*1.01_dp
  call train(shallow, w, 10.0_dp, J_found, w_found, converged, misfit=1.0e-4_dp, order=1, iterations=8, &
       &     multipliers=[reaction])
  call report(converged .and. maxval(abs(w_found - w_least)) < 1.0e-6_dp, 'Newton''s iteration begun from the least &
       &weights moved by one per cent and from their multiplier finds them again in eight iterates')
  ! the retired rule of convexity along the laws stated, the convexity
  ! every step of the design now has
  w = w_least*1.01_dp
  call train(shallow, w, 10.0_dp, J_found, w_found, converged, misfit=1.0e-4_dp, order=1, iterations=6, &
       &     multipliers=[reaction], convexity=CONVEXITY_ALONG_LAWS)
  call report(converged .and. maxval(abs(w_found - w_least)) < 1.0e-6_dp, 'with the retired rule of convexity along &
       &the law of the misfit stated, the convexity every step now has, in six iterates')
  ! the retired rule of the trust radius by curvature stated besides,
  ! which chooses nothing
  w = w_least*1.01_dp
  call train(shallow, w, 10.0_dp, J_found, w_found, converged, misfit=1.0e-4_dp, order=1, iterations=6, &
       &     multipliers=[reaction], convexity=CONVEXITY_ALONG_LAWS, trust=TRUST_BY_CURVATURE)
  call report(converged .and. maxval(abs(w_found - w_least)) < 1.0e-6_dp, 'with the retired rule of the trust &
       &radius by curvature stated besides, which chooses nothing, in six iterates')

  ! the split of two units, of a spring that is not a network
  call split_units([0.9_dp, 0.2_dp, 0.3_dp, 0.7_dp], SPLIT_RANK_BY_PRECISION, w, converged, cubic=0.2_dp)
  call report(converged, 'a spring of two units trained under the split law of its slot meets its conditions')
  call compare('the units alike at the weights found', maxval(abs(w(1:2) - w(3:4))), 1.0e-8_dp)
  call compare('their sum against the stiffnesses 1 and 1/5 of the motion given', &
       &       max(abs(w(1) + w(3) - 1.0_dp), abs(w(1)*w(2) + w(3)*w(4) - 0.2_dp)), 1.0e-2_dp)
  call split_units([0.3_dp, 0.9_dp, 0.8_dp, -0.1_dp], SPLIT_RANK_BY_PRECISION, w_found, converged, cubic=0.2_dp)
  call report(converged, 'the same spring, from another split')
  call compare('the weights found from the two splits', maxval(abs(w_found - w)), 1.0e-8_dp)
  call split_units([0.3_dp, 0.9_dp, 0.8_dp, -0.1_dp], SPLIT_RANK_BY_CHANGE, w_found, converged, cubic=0.2_dp)
  call report(converged, 'the same spring, the rank of the law by the change of the rates')
  call compare('the weights found by the two rules', maxval(abs(w_found - w)), 1.0e-8_dp)
  call split_units([0.9_dp, 0.2_dp, 0.3_dp, 0.2_dp], SPLIT_RANK_BY_PRECISION, w_found, converged, cubic=0.2_dp)
  call report(converged, 'the same spring, its units alike at the start')
  call compare('one unit removed, its weights zero', min(maxval(abs(w_found(1:2))), maxval(abs(w_found(3:4)))), 0.0_dp)
  call compare('the force of the unit left against that of the two', &
       &       max(abs(w_found(1) + w_found(3) - w(1) - w(3)), &
       &           abs(w_found(1)*w_found(2) + w_found(3)*w_found(4) - w(1)*w(2) - w(3)*w(4))), 1.0e-8_dp)

  ! the law learned from its residual
  call learned_law(error, converged)
  call compare('the law u_t + u = 0 learned from its residual against e^(-t)', error, 1.0e-2_dp)

  if (num_failures > 0) then
     print '(i0, a)', num_failures, ' propositions failed'
     error stop 'test_network: a proposition failed'
  end if
  print '(a)', 'test_network: a network is a Lagrangian of its layers, its gradient the reaction of its pinned weights'

contains

  !===================================================================!
  ! States the motions that share the network, with the weights at the
  ! values given; design_of gives the design where the network is
  ! composed here of its layers, written out
  !===================================================================!

  subroutine state(net, w, motions, L, J, omega, design_of, epsilon, net_first)

    class(network)             , intent(inout)        :: net
    real(dp)                   , intent(in)           :: w(:)
    integer                    , intent(in)           :: motions
    type(continuous_lagrangian), intent(out)          :: L
    type(continuous_field)     , intent(out)          :: J
    type(continuous_manifold)  , intent(out)          :: omega
    class(dense_network)       , intent(in), optional :: design_of
    real(dp)                   , intent(in), optional :: epsilon
    logical                    , intent(in), optional :: net_first

    logical                             :: first
    type(continuous_field)              :: t, density
    type(continuous_field), allocatable :: u(:), N(:)
    type(continuous_residual)           :: r, g
    character(len=8)                    :: name
    integer                             :: i

    if (present(design_of)) then
       omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), design=design_of % design(at=w))
    else if (present(epsilon)) then
       omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), design=[net % design(at=w), parameter('epsilon', epsilon)])
    else
       omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), design=net % design(at=w))
    end if
    t = omega % coordinate('t')
    allocate(u(motions), N(motions))
    do i = 1, motions
       write(name, '(a, i0)') 'u', i
       u(i) = omega % unknown(trim(name), [t])
       if (present(design_of)) then
          call by_layers(design_of, u(i), omega, net)
       else if (size(net % start) == 2) then
          call net % connect(from=[u(i), u(i)*u(i)*u(i)], on=omega)
       else
          call net % connect(from=[u(i)], on=omega)
       end if
       N(i) = net % output(1)
    end do
    density = (u(1) - (1.0_dp - t))**2/2.0_dp
    do i = 2, motions
       density = density + (u(i) - (1.0_dp - t))**2/2.0_dp
    end do
    loss_density = density
    J = integral(density, over=omega % time())
    r = continuous_residual(omega, [(u(i) % derivative([t]) + u(i) - N(i), i = 1, motions)])
    g = continuous_residual(omega % boundary(t, 0.0_dp), [(u(i) - 1.0_dp, i = 1, motions)])
    first = .false.
    if (present(net_first)) first = net_first
    L = J + r % multiplier('lambda_u')*r
    if (first) then
       L = net + L
    else
       L = L + net
    end if
    L = L + g % multiplier('lambda_0')*g

  end subroutine state

  !===================================================================!
  ! The network of the design given, composed of its layers as residuals
  ! written out: one layer of two units tanh, or the combination
  ! w_1 u + w_2 u^3
  !===================================================================!

  subroutine by_layers(design_of, u, omega, net)

    class(dense_network)     , intent(in)    :: design_of
    type(continuous_field)   , intent(in)    :: u
    type(continuous_manifold), intent(inout) :: omega
    class(network)           , intent(inout) :: net

    type(continuous_field)    :: w(size(design_of % start)), h(2)
    type(continuous_residual) :: layer
    integer                   :: k

    w = [(omega % coordinate(trim(design_of % start(k) % name)), k = 1, size(w))]
    select type (net)
    type is (network)
       if (size(w) == 2) then
          net = network(of=[continuous_residual ::], on=omega, from=[u], through=[continuous_field ::], &
               &        to=[w(1)*u + w(2)*u*u*u], by=w)
       else
          h     = [omega % unknown('h1'), omega % unknown('h2')]
          layer = continuous_residual(omega, [h(1) - tanh(w(1)*u + w(2)), h(2) - tanh(w(4)*u + w(5))])
          net   = network(of=[layer], on=omega, from=[u], through=h, to=[w(3)*h(1) + w(6)*h(2) + w(7)], by=w)
       end if
    end select

  end subroutine by_layers

  !===================================================================!
  ! Restricts the Lagrangian to the instants and minimizes it, the
  ! weights pinned or within a bound by the terms it contains
  !===================================================================!

  subroutine minimized(L, omega, motions, rows, solution, iterations, order, multipliers, convexity, trust)

    class(continuous_lagrangian), intent(in)           :: L
    type(continuous_manifold)   , intent(in)           :: omega
    integer                     , intent(in)           :: motions, rows
    type(discrete_field)        , intent(out)          :: solution
    integer                     , intent(in), optional :: iterations, order, convexity, trust
    real(dp)                    , intent(in), optional :: multipliers(:)

    type(discrete_manifold)   :: omega_h
    type(discrete_lagrangian) :: L_h
    type(discrete_minimizer)  :: M_h
    type(continuous_field)    :: rest
    type(discrete_field)      :: estimate
    integer                   :: k

    k = 0
    if (present(order)) k = order
    omega_h  = omega % discretize(time=points(instants), design=expansion(order=k), &
         &                        scheme=chain([dirk(2), dirk(2), (bdf(2), k = 3, instants)], from=[(k, k = 1, instants)]))
    L_h      = restriction(L, onto=omega_h)
    rest     = continuous_field(omega, [(merge(1.0_dp, 0.0_dp, k <= motions), k = 1, rows)])
    estimate = restriction(rest, onto=omega_h)
    if (present(multipliers)) then
       M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
            &                   design_iterations=iterations, design_tolerance=1.0e-8_dp, design_multipliers=multipliers, &
            &                   design_convexity=convexity, design_trust=trust)
       call M_h % minimize(L_h, solution, from=estimate)
    else if (present(iterations)) then
       M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
            &                   design_iterations=iterations, design_tolerance=1.0e-8_dp)
       call M_h % minimize(L_h, solution, from=estimate)
    else
       call L_h % minimize(solution, from=estimate)
    end if

  end subroutine minimized

  !===================================================================!
  ! The check: the weights pinned; J and its gradient, the pin's
  ! reaction with its sign changed
  !===================================================================!

  subroutine solve(net, w, motions, J, gradient, design_of, net_first)

    class(network)       , intent(inout)        :: net
    real(dp)             , intent(in)           :: w(:)
    integer              , intent(in)           :: motions
    real(dp)             , intent(out)          :: J
    real(dp), allocatable, intent(out)          :: gradient(:)
    class(dense_network) , intent(in), optional :: design_of
    logical              , intent(in), optional :: net_first

    type(continuous_lagrangian) :: L
    type(continuous_manifold)   :: omega
    type(continuous_field)      :: loss
    type(discrete_field)        :: solution, value

    call state(net, w, motions, L, loss, omega, design_of, net_first=net_first)
    L = L + net % reaction*net % pin
    call minimized(L, omega, motions, motions + size(net % activation), solution)
    if (.not. solution % outcome % converged) error stop 'test_network: the motion did not converge'
    value    = loss % at(solution)
    J        = value % value(1, 1)
    value    = solution % fields(['kappa'])
    gradient = -value % value(1, 1:size(w))

  end subroutine solve

  !===================================================================!
  ! The training: the pin removed and the bound attached; or, with a
  ! misfit, the least |w|^2 / 2 whose J is at most it: the tolerance a
  ! coordinate of the design, epsilon - misfit = 0 its pin paired with
  ! kappa_epsilon, and J / epsilon - 1 <= 0 a law paired with mu_J, the
  ! two returned; by the expansion of the order given, 0 where absent,
  ! from the multipliers given
  !===================================================================!

  subroutine train(net, w, radius, J, w_found, converged, misfit, reaction, pin_reaction, order, iterations, multipliers, &
       &           convexity, trust)

    class(network)       , intent(inout) :: net
    real(dp)             , intent(in)    :: w(:), radius
    real(dp)             , intent(out)   :: J
    real(dp), allocatable, intent(out)   :: w_found(:)
    logical              , intent(out)   :: converged
    real(dp), optional   , intent(in)    :: misfit
    real(dp), optional   , intent(out)   :: reaction, pin_reaction
    integer , optional   , intent(in)    :: order, iterations, convexity, trust
    real(dp), optional   , intent(in)    :: multipliers(:)

    type(continuous_lagrangian) :: L
    type(continuous_residual)   :: bound, met, pin
    type(continuous_field)      :: epsilon
    integer                     :: most
    type(continuous_manifold)   :: omega
    type(continuous_field)      :: loss
    type(discrete_field)        :: solution, value

    if (present(misfit)) then
       call state(net, w, 1, L, loss, omega, epsilon=misfit)
       epsilon = omega % coordinate('epsilon')
       met = continuous_residual(omega % design(), [integral(loss_density/epsilon - 1.0_dp, over=omega)], inequality=.true.)
       pin = continuous_residual(omega % design(), [epsilon - misfit])
       L % objective = functional_sum([integral(net % squared_length(on=omega)/2.0_dp, over=omega % time())])
       L = L + met % multiplier('mu_J')*met
       L = L + pin % multiplier('kappa_epsilon')*pin
    else
       call state(net, w, 1, L, loss, omega)
       bound = net % bound(by=radius, on=omega)
       L     = L + bound % multiplier('mu')*bound
    end if
    most = 2000
    if (present(iterations)) most = iterations
    call minimized(L, omega, 1, 1 + size(net % activation), solution, iterations=most, order=order, &
         &         multipliers=multipliers, convexity=convexity, trust=trust)
    converged = solution % outcome % converged
    value   = loss % at(solution)
    J       = value % value(1, 1)
    value   = solution % fields(net % start % name)
    w_found = value % value(1, :)
    if (present(reaction)) then
       value    = solution % fields(['mu_J'])
       reaction = value % value(1, 1)
    end if
    if (present(pin_reaction)) then
       value        = solution % fields(['kappa_epsilon'])
       pin_reaction = value % value(1, 1)
    end if

  end subroutine train

  !===================================================================!
  ! The spring of two units trained from the weights w, (c_1, a_1, c_2,
  ! a_2), on the motion cos(t) of q_tt + q + b q^3 = b cos(t)^3,
  !
  !      q_tt + c_1 (q + a_1 q^3) + c_2 (q + a_2 q^3) = b cos(t)^3,
  !      J = int (q - cos(t))^2 / 2 dt,      q(0) = 1,  q_t(0) = 0,
  !
  ! under the split law of the slot of its stored energy
  !===================================================================!

  subroutine split_units(w, rank, w_found, converged, cubic)

    real(dp)             , intent(in)  :: w(4), cubic
    integer              , intent(in)  :: rank
    real(dp), allocatable, intent(out) :: w_found(:)
    logical              , intent(out) :: converged

    type(continuous_manifold)   :: omega
    type(continuous_field)      :: t, q, c(2), a(2), loss, rest
    type(continuous_residual)   :: r, g
    type(continuous_lagrangian) :: L
    type(discrete_manifold)     :: omega_h
    type(discrete_lagrangian)   :: L_h
    type(discrete_minimizer)    :: M_h
    type(discrete_field)        :: solution, value
    integer                     :: k

    omega = continuous_manifold(time=interval(0.0_dp, 3.0_dp), design=[parameter('c1', w(1)), parameter('a1', w(2)), &
         &                                                             parameter('c2', w(3)), parameter('a2', w(4))])
    t = omega % coordinate('t')
    q = omega % unknown('q', [t])
    c = [omega % coordinate('c1'), omega % coordinate('c2')]
    a = [omega % coordinate('a1'), omega % coordinate('a2')]
    r = continuous_residual(omega, [q % derivative([t, t]) + c(1)*(q + a(1)*q*q*q) + c(2)*(q + a(2)*q*q*q) &
         &                          - cubic*cos(t)*cos(t)*cos(t)])
    g = continuous_residual(omega % boundary(t, 0.0_dp), [q - 1.0_dp, q % derivative([t])])
    loss = integral((q - cos(t))**2/2.0_dp, over=omega % time())
    L    = loss + r % multiplier('lambda_q')*r + g % multiplier('lambda_0')*g

    omega_h = omega % discretize(time=points(61), design=expansion(order=1), &
         &                       scheme=chain([dirk(2), dirk(2), (bdf(2), k = 3, 61)], from=[(k, k = 1, 61)]))
    L_h     = restriction(L, onto=omega_h)
    M_h     = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
         &                       design_iterations=60, design_tolerance=1.0e-10_dp, &
         &                       design_splits=[split_law(units=reshape([1, 2, 3, 4], [2, 2]), amplitudes=[1, 3], rank=rank)])
    rest    = continuous_field(omega, [1.0_dp])
    call M_h % minimize(L_h, solution, from=restriction(rest, onto=omega_h))
    converged = solution % outcome % converged
    value   = solution % fields(['c1', 'a1', 'c2', 'a2'])
    w_found = value % value(1, :)
    print '(a, 4f12.8)', ' the spring of two units, c_1, a_1, c_2, a_2: ', w_found

  end subroutine split_units

  !===================================================================!
  ! The law u_t + u = 0, u(0) = 1 learned from its residual alone: the
  ! network states the rate, u_t - N(t; w) = 0, and the square of the
  ! residual is the loss. A network that stated u itself would leave
  ! u_t at the first instant without a law, and is refused
  !===================================================================!

  subroutine learned_law(error, converged)

    real(dp), intent(out) :: error
    logical , intent(out) :: converged

    type(dense_network)         :: net
    type(continuous_manifold)   :: omega
    type(continuous_field)      :: t, u, loss
    type(continuous_residual)   :: r, g, bound
    type(continuous_lagrangian) :: L
    type(discrete_field)        :: solution
    integer                     :: k

    net   = dense_network(from=1, through=[3], to=1, stated=.false.)
    omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), design=net % design())
    t     = omega % coordinate('t')
    u     = omega % unknown('u', [t])
    call net % connect(from=[t], on=omega)
    r     = continuous_residual(omega, [u % derivative([t]) - net % output(1)])
    loss  = integral((u % derivative([t]) + u)**2/2.0_dp, over=omega % time())
    g     = continuous_residual(omega % boundary(t, 0.0_dp), [u - 1.0_dp])
    bound = net % bound(by=10.0_dp, on=omega)
    L     = loss + r % multiplier('lambda_u')*r + g % multiplier('lambda_0')*g + bound % multiplier('mu')*bound
    call minimized(L, omega, 1, 1, solution, iterations=200)
    converged = solution % outcome % converged
    print '(a, 5es11.3)', ' learned u less e^(-t): ', (solution % value(k, 1) - exp(-real(k - 1, dp)/real(instants - 1, dp)), &
         & k = 1, instants, 5)
    error = maxval([(abs(solution % value(k, 1) - exp(-real(k - 1, dp)/real(instants - 1, dp))), k = 1, instants)])

  end subroutine learned_law

  !===================================================================!
  ! Makes the one invalid call named
  !===================================================================!

  subroutine refusal(name)

    character(len=*), intent(in) :: name

    type(dense_network)       :: net
    type(network)             :: given
    type(continuous_manifold) :: omega
    type(continuous_field)    :: u

    select case (name)
    case ('start')
       net = dense_network(from=1, through=[2], to=1, by=[1.0_dp, 2.0_dp])
    case ('width')
       net = dense_network(from=1, through=[2, 0], to=1)
    case ('name')
       net = dense_network(from=1, through=[2], to=1, label='closure')
    case default
       net   = dense_network(from=2, through=[2], to=1)
       omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), design=net % design())
       u     = omega % unknown('u')
       if (name == 'inputs') then
          call net % connect(from=[u], on=omega)
       else
          call net % connect(from=[u, u], on=omega)
          given = network(of=net % layer, on=omega, from=[u, u], through=net % activation, to=net % output, by=net % weight)
          call given % connect(from=[u, u], on=omega)
       end if
    end select

  end subroutine refusal

  !===================================================================!
  ! Reports a difference against its tolerance, then a proposition
  !===================================================================!

  subroutine compare(message, difference, tolerance)
    character(len=*), intent(in) :: message
    real(dp)        , intent(in) :: difference, tolerance
    character(len=160) :: line
    write(line, '(a, a, es9.2)') message, ', ', difference
    call report(difference <= tolerance, trim(line))
  end subroutine compare

  subroutine report(passed, message)
    logical         , intent(in) :: passed
    character(len=*), intent(in) :: message
    if (passed) then
       print '(a, a)', ' PASS : ', message
    else
       print '(a, a)', ' FAIL : ', message
       num_failures = num_failures + 1
    end if
  end subroutine report

end program test_network
