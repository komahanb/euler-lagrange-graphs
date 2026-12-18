!=====================================================================!
! THE CONTINUOUS ADJOINT OF THE LEARNER, against the discrete one. The
! learner of van_der_pol_neural, its dissipation the perceptron of
! cosh - 1 units, of their normalization (cosh - 1)/b^2, of products
! of two normalized factors or of products of shapes one at unit
! distance, by their scales or by the squares of their scales
! (network_closure), obeys
!
!      r_u = u_tt + u + dR_N/dp (u, u_t; w) - F(u_t) = 0,
!
! that is u_tt - N(u, u_t; w) + u = 0 with N = F - dR_N/dp, and the
! teacher v obeys the same law with the dissipation of van der Pol in
! the slot. The misfit between the motions,
!
!      J(w) = integral over [0, T] of (u - v)^2 / 2,
!
! and the Lagrangian L = J + integral of lambda r_u + ... have two
! stationarities in u. Taken before the discretization, with the
! integral by parts, it is the continuous adjoint equation and its
! natural conditions at T, formed here by the library from the density
! (u - v)^2/2 + lambda r_u: its stationarity in u along t, and the
! boundary terms of the integration by parts. The learner and the
! teacher with their data at 0, and the adjoint with its conditions at
! T, are one two-point problem on [0, T], solved as one block over
! every instant by dirk(2). The sensitivity to each weight is then
!
!      dJ/dw_k = integral of lambda (dr_u/dw_k),
!
! dr_u/dw_k the partial of the law in the weight, formed by the
! library too.
!
! Taken after the discretization, the stationarity of L_h in u_h is the
! discrete adjoint: the multipliers of the discrete rows, which minimize
! forms by the reverse sweep, and kappa = -dJ_h/dw exactly, the
! multiplier of the pin of the weights, on the chain of
! van_der_pol_neural. The two are second-order approximations of the
! same gradient, so their difference falls as the instants are
! refined, by four at each halving of the step.
!
! The terminal conditions occupy the rows of lambda's components at the
! first instant, which no family determines, their columns at T. The
! condition on lambda_t reads lambda through the coefficient of the
! learner's damping, evaluated at zero state in its row; with lambda(T)
! = 0 by the other condition the row is exact.
!
! Over [0, 2], the default, the largest difference relative to the
! largest dJ/dw falls at order two:
!
!      instants   difference   order
!         21       5.50E-03
!         41       1.57E-03     1.81
!         81       4.21E-04     1.90
!        161       1.08E-04     1.96
!
! The normalized units, (cosh - 1)/b^2, start as the same function of
! the state, their outer weights c b^2, so that J is the same, whereas
! dJ/dw differs in the outer and the rate weights. Their difference
! falls as 3.34E-03, 1.08E-03, 2.98E-04 and 7.71E-05 over the same
! levels, the order 1.95 at the last. The product units,
! phi(a, q) phi(b, p), start from another function, their biases
! dropped, and their difference falls as 4.13E-03, 4.04E-04, 9.72E-05
! and 2.79E-05 over the same levels, the order 1.80 at the last, and
! 7.13E-06 at a fifth level of 321 instants, the order 1.97.
!
! and over the training horizon of van_der_pol_neural, [0, 6.6], from
! 41 instants to 641: 5.42E-03, 9.57E-04, 1.73E-04, 3.83E-05 and
! 9.03E-06, the order 2.08 at the last. There the discrete J at 161
! instants, 38.36137661346444, is the J of the first iterate of the
! training (g) of van_der_pol_neural to every digit, so that the
! discrete side is that program's statement.
!
! The command line sets the count of instants of the coarsest level
! (21), the count of levels (4), each with twice the steps of the one
! before, the perceptron's units (4) and the horizon T (2).
!=====================================================================!

program learner_continuous_adjoint

  use util_precision     , only : dp
  use util_verbosity     , only : set_verbosity
  use operation_manifold , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion, only : expansion
  use operation_field    , only : continuous_field, discrete_field, integral, &
       &                          operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, discrete_residual, continuous_lagrangian, &
       &                             discrete_lagrangian, operator(+), operator(*)
  use operation_family      , only : dirk, bdf, adams, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer
  use state_families        , only : pooled_family, polynomial_family
  use oscillator_models     , only : basis_model, van_der_pol_dissipation, van_der_pol_pumping, oscillator
  use network_closure       , only : perceptron_dissipation, normalized_perceptron_dissipation, &
       &                             product_perceptron_dissipation, reference_perceptron_dissipation

  implicit none

  ! the teacher's parameters and the start of both motions, on the
  ! limit cycle
  real(dp), parameter :: mu = 1.0_dp, a = 1.0_dp, start(2) = [2.0_dp, 0.0_dp]

  type(polynomial_family)      :: monomials
  type(basis_model)            :: T_P, V_P
  type(van_der_pol_dissipation):: R_P
  type(van_der_pol_pumping)    :: F_P
  type(oscillator)             :: teacher, learner
  type(parameter), allocatable :: weights(:)
  real(dp)       , allocatable :: s(:), continuous(:), discrete(:)
  real(dp)                     :: horizon, J_continuous, J_discrete, difference, difference_before, scale
  integer                      :: first, levels, width, level, n, k, unit
  logical                      :: falls, agree
  character(len=36), parameter :: units(5) = [character(len=36) :: 'cosh - 1', '(cosh - 1)/b^2', 'phi(a, q) phi(b, p)', &
       &                                      'psi(a, q - d) psi(b, p)', 'psi(sqrt(s), q - d) psi(sqrt(t), p)']

  first   = nint(argument(1, 21.0_dp))
  levels  = nint(argument(2, 4.0_dp))
  width   = nint(argument(3, 4.0_dp))
  horizon = argument(4, 2.0_dp)
  if (first < 8) error stop 'learner_continuous_adjoint: eight instants at least, the chain of van_der_pol_neural'
  call set_verbosity(0)

  ! the slots of van_der_pol_neural: the kinetic energy p^2/2 and the
  ! potential q^2/2 of both, the pumping mu a^2 p declared, the
  ! teacher's dissipation (mu/2) q^2 p^2 and the learner's the
  ! perceptron, its weights at their start
  monomials = polynomial_family(degree=4, even=.true.)
  T_P = basis_model([pooled_family(monomials)], label='t')
  call T_P % add(monomials % member_of([0, 2]), of=1, value=0.5_dp, unknown=.false.)
  V_P = basis_model([pooled_family(monomials)], label='v')
  call V_P % add(monomials % member_of([2, 0]), of=1, value=0.5_dp, unknown=.false.)
  R_P     = van_der_pol_dissipation(mu=mu)
  F_P     = van_der_pol_pumping(mu=mu, a=a)
  teacher = oscillator(T_P, V_P, R_P, F_P)
  ! the units of the perceptron in turn: cosh - 1, their normalization
  ! (cosh - 1)/b^2, whose p^2 coefficient is one half at every b, and the
  ! product phi(a, q) phi(b, p) of two normalized factors, and the
  ! product of shapes psi one at unit distance, by their scales and by
  ! the squares of their scales, each learner with its weights at their
  ! start
  agree = .true.
  do unit = 1, size(units)
     select case (unit)
     case (1)
        learner = oscillator(T_P, V_P, perceptron_dissipation(width), F_P)
     case (2)
        learner = oscillator(T_P, V_P, normalized_perceptron_dissipation(width), F_P)
     case (3)
        learner = oscillator(T_P, V_P, product_perceptron_dissipation(width), F_P)
     case default
        learner = oscillator(T_P, V_P, reference_perceptron_dissipation(width, squares=unit == 5), F_P)
     end select
     weights = learner % design()
     s       = [(weights(k) % value, k = 1, size(weights))]

     print '(a, i0, a, f6.3, a, i0, a)', 'the learner of a perceptron of width ', width, ' on [0, ', horizon, &
          & '], its ', size(s), ' weights at their start'
     print '(a)', 'its units ' // trim(units(unit))
     print '(a)', ' instants   J continuous            J discrete              max |dJ/dw continuous - discrete| / max |dJ/dw|'

     ! the levels: the steps halved from one to the next
     difference_before = huge(1.0_dp)
     falls = .true.
     do level = 1, levels
        n = (first - 1) * 2**(level - 1) + 1
        call continuous_sensitivity(n, continuous, J_continuous)
        call discrete_sensitivity(n, discrete, J_discrete)
        scale      = maxval(abs(discrete))
        difference = maxval(abs(continuous - discrete)) / scale
        if (level == 1) then
           print '(i9, 2es24.15, es14.4)', n, J_continuous, J_discrete, difference
        else
           print '(i9, 2es24.15, es14.4, a, f6.2)', n, J_continuous, J_discrete, difference, '   order ', &
                & log(difference_before / difference) / log(2.0_dp)
           falls = falls .and. difference < difference_before / 3.0_dp
        end if
        difference_before = difference
     end do

     ! the gradient at the finest level, weight by weight
     print '(a, i0, a)', 'dJ/dw at ', n, ' instants:'
     print '(a)', ' weight              continuous adjoint      discrete adjoint, -kappa'
     do k = 1, size(s)
        print '(1x, a12, 2es24.15)', weights(k) % name, continuous(k), discrete(k)
     end do
     if (falls) then
        print '(a)', ' PASS : with the units ' // trim(units(unit)) // ', the continuous and the discrete adjoints &
             &agree under refinement, their difference falling by more than three at each halving of the step'
     else
        print '(a)', ' FAIL : with the units ' // trim(units(unit)) // ', the difference of the continuous and the &
             &discrete adjoints does not fall by three at each halving of the step'
     end if
     agree = agree .and. falls
  end do
  if (.not. agree) error stop 1

contains

  !===================================================================!
  ! THE CONTINUOUS ADJOINT on n instants: the learner, the teacher and
  ! the adjoint as one two-point block by dirk(2), then the integral of
  ! lambda dr_u/dw_k for each weight, and the misfit J
  !===================================================================!

  subroutine continuous_sensitivity(n, g, J_value)

    integer              , intent(in)  :: n
    real(dp), allocatable, intent(out) :: g(:)
    real(dp)             , intent(out) :: J_value

    type(oscillator)                    :: physics, network
    type(continuous_manifold)           :: omega
    type(discrete_manifold)             :: omega_h
    type(continuous_field)              :: t, u, v, lambda, r_u, density, adjoint, rest, sensitivity, misfit
    type(continuous_field), allocatable :: w(:), terminal(:)
    type(continuous_residual)           :: system, g_0, g_T, g_w, two_point
    type(discrete_residual)             :: two_point_h
    type(discrete_field)                :: estimate, solution, value
    integer                             :: k

    ! [0, T] x W, W the weights pinned at their start; the learner u
    ! and its adjoint lambda read the weights, the teacher v time alone
    physics = teacher
    network = learner
    omega   = continuous_manifold(time=interval(0.0_dp, horizon), design=weights)
    t       = omega % coordinate('t')
    u       = omega % unknown('u')
    v       = omega % unknown('v', [t])
    lambda  = omega % unknown('lambda')
    w       = [(omega % coordinate(weights(k) % name), k = 1, size(weights))]
    call network % connect(on=omega)
    call physics % connect(on=omega)

    ! the learner's law, the density of the Lagrangian, and its
    ! stationarity in u: the adjoint equation, with the boundary terms
    ! of the integration by parts as the conditions at T
    r_u      = network % law(u)
    density  = (u - v)**2/2.0_dp + lambda*r_u
    adjoint  = density % stationarity(u, t)
    terminal = density % boundary_terms(u, t)

    ! the two-point system: the three laws on Omega, the data of both
    ! motions at 0, the natural conditions of lambda at T and the pin
    ! of the weights
    system    = continuous_residual(omega, [r_u, physics % law(v), adjoint])
    g_0       = continuous_residual(omega % boundary(t, 0.0_dp), [u - start(1), u % derivative([t]) - start(2), &
         &                                                     v - start(1), v % derivative([t]) - start(2)])
    g_T       = continuous_residual(omega % boundary(t, horizon), terminal)
    g_w       = continuous_residual(omega % design(), [(w(k) - s(k), k = 1, size(w))])
    two_point = system + g_0 + g_T + g_w

    ! one block over every instant by dirk(2): the motions march from
    ! their data at 0, the adjoint from its conditions at T, together
    omega_h     = omega % discretize(time=points(n), design=expansion(order=0))
    two_point_h = two_point % discretize(omega_h, time=chain([dirk(2)], from=[1]))
    rest        = continuous_field(omega, [start(1), start(1), 0.0_dp])
    estimate    = rest % discretize(omega_h)
    call two_point_h % minimize(estimate, solution)

    ! dJ/dw_k by the continuous adjoint, and the misfit
    allocate(g(size(w)))
    do k = 1, size(w)
       sensitivity = integral(lambda * r_u % partial(w(k)), over=omega)
       value       = sensitivity % at(solution)
       g(k)        = value % value(1, 1)
    end do
    misfit  = integral((u - v)**2/2.0_dp, over=omega % time())
    value   = misfit % at(solution)
    J_value = value % value(1, 1)

  end subroutine continuous_sensitivity

  !===================================================================!
  ! THE DISCRETE ADJOINT on n instants: the Lagrangian of
  ! van_der_pol_neural with the weights pinned, on its chain, and
  ! -kappa, the multiplier of the pin negated, for each weight, and the
  ! misfit J
  !===================================================================!

  subroutine discrete_sensitivity(n, g, J_value)

    integer              , intent(in)  :: n
    real(dp), allocatable, intent(out) :: g(:)
    real(dp)             , intent(out) :: J_value

    type(oscillator)                    :: physics, network
    type(continuous_manifold)           :: omega
    type(discrete_manifold)             :: omega_h
    type(continuous_field)              :: t, u, v, J, rest
    type(continuous_field), allocatable :: w(:)
    type(continuous_residual)           :: r_u, r_v, r_ic, pin
    type(continuous_lagrangian)         :: L
    type(discrete_lagrangian)           :: L_h
    type(discrete_minimizer)            :: M_h
    type(discrete_field)                :: estimate, solution, kappa_h, value
    integer                             :: k

    physics = teacher
    network = learner
    omega   = continuous_manifold(time=interval(0.0_dp, horizon), design=weights)
    t       = omega % coordinate('t')
    u       = omega % unknown('u')
    v       = omega % unknown('v', [t])
    w       = [(omega % coordinate(weights(k) % name), k = 1, size(weights))]
    call network % connect(on=omega)
    call physics % connect(on=omega)

    ! the misfit, each law paired with its multiplier, and the pin of
    ! the weights with kappa
    r_u  = network % residual(u)
    r_v  = physics % residual(v)
    r_ic = continuous_residual(omega % boundary(t, 0.0_dp), [u - start(1), u % derivative([t]) - start(2), &
         &                                                v - start(1), v % derivative([t]) - start(2)])
    pin  = continuous_residual(omega % design(), [(w(k) - s(k), k = 1, size(w))])
    J    = integral((u - v)**2/2.0_dp, over=omega % time())
    L    = J + r_u % multiplier('lambda_u')*r_u
    L    = L + r_v % multiplier('lambda_v')*r_v
    L    = L + r_ic % multiplier('lambda_ic')*r_ic
    L    = L + pin % multiplier('kappa')*pin

    ! the chain of van_der_pol_neural over the same instants
    omega_h  = omega % discretize(time=points(n), design=expansion(order=0))
    L_h      = L % discretize(omega_h, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), &
         &                                     (adams(2), k = 8, n)], from=[(k, k = 1, n)]))
    rest     = continuous_field(omega, [start(1), start(1)])
    estimate = rest % discretize(omega_h)
    M_h      = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
    call L_h % minimize(estimate, solution, by=M_h)

    kappa_h = solution % fields(['kappa'])
    g       = [(-kappa_h % value(1, k), k = 1, size(w))]
    value   = J % at(solution)
    J_value = value % value(1, 1)

  end subroutine discrete_sensitivity

  !===================================================================!
  ! Returns the command line's argument at the position given, or the
  ! value given where it is absent
  !===================================================================!

  function argument(position, absent) result(value)

    integer , intent(in) :: position
    real(dp), intent(in) :: absent
    real(dp)             :: value

    character(len=64) :: item

    value = absent
    if (command_argument_count() < position) return
    call get_command_argument(position, item)
    read(item, *) value

  end function argument

end program learner_continuous_adjoint
