!=====================================================================!
! THE DAMPING OF THE VAN DER POL OSCILLATOR LEARNED BY A NETWORK
!
! A teacher, the Van der Pol oscillator of physics/van_der_pol,
!
!      v_tt - nu (1 - v^2) v_t + v = 0,     v = q_0, v_t = p_0 at t = 0,
!
! and a learner whose damping is a network N(q, p; w) of its weights w
! (operation_network, network_closure),
!
!      u_tt - N(u, u_t; w) + u = 0,         u = q_0, u_t = p_0 at t = 0,
!
! start together. The weights are the coordinates of the design factor
! W, so that the domain is [0, T] x W, and the learner is trained by
! making the misfit between the two motions stationary,
!
!      J(w) = integral over [0, T] of (u - v)^2 / 2.
!
! Each law is paired with its multiplier, as every law of the
! oscillator is:
!
!      L = J + lambda_u . r_u [ + lambda_h . r_h ] + lambda_v . r_v
!            + lambda_ic . r_ic
!            [ + kappa . (w - w_0) ]     the pin of the weights
!            [ + mu (|w|^2 - R^2) ]      the bound on their length
!
! r_h are the laws of the hidden activations, h_k - tanh(a_k u + b_k
! u_t + d_k) = 0, where the perceptron states them as unknowns of
! time; lambda_h is then the error backpropagated to each hidden unit
! at each instant. Where the activations are eliminated into the force,
! r_h and lambda_h are absent and lambda_u contains the same
! information.
!
! The teacher's motion is the data, in either of two forms:
!
!      data=teacher   v an unknown of the same Lagrangian, its law
!                     marched on the learner's instants by the
!                     learner's chain, so that the cubic damping at
!                     w = (nu, -nu) meets it to the tolerance of
!                     Newton's method;
!      data=samples   v marched alone on refinement times as many
!                     instants, sampled at the learner's instants, and
!                     stated as the piecewise linear field through the
!                     samples, of t alone,
!
!                     y(t) = y_1 + s_1 t + sum over k of
!                            (s_k - s_(k-1)) max(0, t - t_k),
!
!                     s_k the slope from t_k to t_(k+1), so that the
!                     misfit is J = integral of (u - y)^2 / 2 and the
!                     learner's march no longer shares the data's
!                     error.
!
! The library has no field formed from samples of a motion, and a face
! of time is at an end of its interval alone, so that a misfit at
! interior instants cannot be stated by faces; the positive part of
! the library's fields states the interpolant instead, by one vertex
! per sample.
!
! (a) The statement. The program prints L as formulas and as a tree,
! and the minimizer of its discrete image.
!
! (b) The gradient. With the pin, stationarity in w gives the reaction
! of the pin, kappa = -dJ/dw, by one forward and one reverse sweep:
! the adjoint of the learner's law is backpropagation through its
! layers and through time. The expansion of order one along each weight
! gives dJ/dw a second way, by the tangent of the state, and kappa's
! own expansion gives the hessian, -d kappa / dw. Both are checked
! against central differences of J and of kappa, each the statement
! restated on the manifold of w_0 +- delta along one weight.
!
! Recorded at 161 instants on [0, 6.6] from (2, 0), with differences
! of step 1e-5, each comparison relative to the largest component:
!
!      closure       weights  J at w_0    adjoint less  adjoint less  H less  H less the
!                                         tangent       differences   H^T     differences
!      cubic            2     0.76224698  5.9e-16       3.1e-10       4.1e-16  4.0e-10
!      perceptron 4    17     3.87884089  7.9e-16       7.8e-11       8.6e-16  1.7e-10
!      perceptron 8    33     3.00679159  1.2e-15       6.4e-11       1.2e-15  1.2e-10
!
! the differences less exact by their own truncation. With its hidden
! activations stated (layers=stated), the perceptron of width 4 gave
! J, kappa and the hessian to 5.3e-14, 3.1e-14 and 4.8e-14 of the
! eliminated form's. One solve of order one took 0.17, 0.44 and 1.72 s
! for 2, 17 and 33 weights (0.65 s stated), and one of order zero, the
! cost of a gradient, about 0.15 s.
!
! (c) The training. Removing the pin, minimize finds the weights
! where dJ/dw = 0 by the design iteration of the library: the damped
! BFGS update of the reverse sweeps' gradients at order zero, or
! Newton's step on the hessian of the expansion at order one. The
! BFGS iterates have their trust region, merit and shift with or
! without a law on the design; Newton's iterates have them only under
! one, and without it take the full step on the hessian, positive
! definite or not. The bound |w|^2 <= R^2, paired with mu >= 0, is
! that law; inactive, mu = 0, it only globalises the Newton iterates,
! and active it is a constraint on the capacity of the network, mu
! the rate at which the least J falls with R^2. With scenarios=2 the
! learner is trained
! on two motions at once, from (2, 0) and from (0.5, 0), two
! Lagrangians on one design whose misfits are summed
! (minimize_together), as a batch of two trajectories.
!
! Recorded, from the same start. The cubic damping was found at
! (1.0000000002, -1.0000000001), J = 7.8e-20, in 15 BFGS iterates
! (2.1 s), and at (0.9999999996, -0.9999999998) in 10 Newton iterates
! (1.8 s), mu = 0. With data=samples it was found at (0.99965,
! -0.99972), J = 1.4e-6: the learner's coarser march absorbs its own
! error against data that do not share it. The perceptron of width 4
! fell from J = 3.88 to 1.7e-5 in 400 BFGS iterates (64 s), to 1.1e-6
! in 1500 (241 s, 0.16 s an iterate), and to 7.7e-6 in 200 Newton
! iterates (100 s, 0.50 s an iterate); none met the tolerance, |dJ/dw|
! ending at 6.0e-3, 2.9e-4 and 2.2e-5. The Newton iterates are shifted
! again wherever the hessian is indefinite, and progress slowly. With
! data=samples, 400 BFGS iterates reached J = 1.1e-4 (59 s). On both
! motions with R = 10 the BFGS iterates reached the bound, mu = 1.4e-5,
! and crept along it to J = 1.6e-2 in 600 iterates; with R = 40 they
! reached J = 1.0e-3 (180 s, |w| = 23, the bound inactive), and the
! Newton iterates with R = 10 J = 1.3e-3 in 250 (283 s). Without the
! bound (radius=0), Newton's full steps grew |w| from 1.3 to 5.5, 17.5
! and 48.3, and the fifth march overflowed exp(2 z) and stopped in a
! block's linear solve.
!
! The misfit within a tolerance. J alone does not select the weights of
! the perceptron: they are free along a valley, on which 3000 BFGS
! iterates ended at J = 2.8e-7 with |dJ/dw| = 2.8e-4, three thousand
! times their tolerance. With misfit=epsilon the training is stated as
! the least weights whose misfit is within a tolerance,
!
!      L = |w|^2 / 2 + mu_J (J / epsilon - 1) + kappa_epsilon (epsilon - epsilon_0) + the laws,
!
! mu_J >= 0, the misfit a law among the others, and the tolerance a
! coordinate of the design pinned at its value. The pin's multiplier
! is the reaction of the tolerance, kappa_epsilon = -d(|w|^2 / 2) /
! d epsilon, and at the optimum epsilon kappa_epsilon = mu_J, the
! printed check of the two multipliers. With multiplier=m the design
! iteration begins with mu_J = m: Newton's iteration (order=1) begun
! from weights near the optimum and from their multiplier takes the
! Lagrangian's step at once, where from mu_J = 0 its first hessian is
! that of |w|^2 / 2 alone. Recorded, with
! radius=0, the conditions met at the tolerance 1e-8:
!
!      epsilon   iterates   |w|^2 / 2   mu_J     the stationarity
!      1.00e-2     748      5.8316      2.1021   2.4e-9
!      0.99e-2    1082      5.8527      2.0973   4.2e-9
!      1.00e-4     710     11.7325      0.8265   3.1e-9
!
! The first two differ by -2.099 in |w|^2 / 2 for each unit of ln
! epsilon, mu_J between them 2.100. In each the four weights of one
! hidden unit are zero to 1e-10: three units state the damping. The
! optimum is a local one: at 1.01e-2 the iterates ended, their
! conditions met, at another, |w|^2 / 2 = 5.8980. Newton's iterates
! (order=1) with the model shifted did not converge from this start;
! with convexity=laws and multiplier=2.1 they met the conditions at
! epsilon = 1e-2 in 192 iterates, at the same optimum, |w|^2 / 2 =
! 5.83158600519962 and mu_J = 2.10213155580, the last two
! stationarities 9.9e-6 and 7.9e-12, the hessian made convex along the
! misfit's law at 16 of them.
!
! (d) The trained learner, its weights pinned, against the teacher: on
! the training instants, on four times as many, from the starts
! (0.5, 0) and (-1, 1.5), and over three times the interval; each
! beside the learner at the start weights.
!
! Recorded, the largest |u - v| of the perceptron of width 4, against
! 2.0, 2.0, 1.5, 1.5 and 3.2 at its start weights:
!
!      trained on               training  four times  from      from        three times
!                               instants  as many     (0.5, 0)  (-1, 1.5)   the interval
!      (2, 0), 1500 BFGS        2.4e-3    6.7e-3      3.1       0.23        0.11
!      (2, 0), 200 Newton       4.0e-3    7.6e-3      2.6       -           0.16
!      both, 600 BFGS, R = 40   2.2e-2    2.2e-2      2.9e-2    0.29        0.29
!      both, 250 Newton         5.1e-2    5.2e-2      3.4e-2    0.47        0.66
!
! A closure trained on the limit cycle alone is wrong inside it, which
! its motion never visits; trained on both motions it meets the second,
! but not a third start, in 600 iterates of four hidden units.
!
! The arguments, each key=value in any order:
!
!      closure=cubic|perceptron   the closure, cubic by default
!      width=H                    the perceptron's hidden units, 4
!      layers=eliminated|stated   the perceptron's hidden activations
!                                 substituted into the force, or
!                                 unknowns of time with their laws
!      instants=n                 the instants of the training, 161
!      horizon=T                  the interval of the training, 6.6
!      order=0|1                  the expansion of the training, 0
!      iterations=k               the most design iterates, 100
!      tolerance=e                the design's relative tolerance, 1e-8
!      radius=R                   the bound on |w|, 10; none at 0
!      misfit=epsilon             the least weights with J at most
!                                 epsilon; none at 0, the least J
!      multiplier=m               with misfit, mu_J of each motion at
!                                 the first iterate, 0
!      convexity=shift|laws       the model of a step whose hessian is
!                                 not positive definite: shifted, or
!                                 made convex along the active laws
!      trust=doubling|curvature   the trust radius of a step: halved
!                                 and doubled, or measured from the
!                                 change of the curvature each step
!                                 reads
!      scenarios=1|2              the motions trained on, 1
!      data=teacher|samples       the data of the training, teacher
!      refinement=r               the instants of the samples' march
!                                 per instant of the training, 16
!      delta=d                    the step of the differences, 1e-5
!      check=0|1                  (b), 1
!      train=0|1                  (c) and (d), 1
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_neural

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, max, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             discrete_residual, operator(+), operator(*), minimize_together
  use operation_family      , only : dirk, bdf, adams, chain
  use view_residual         , only : formula, tree
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer, CONVEXITY_BY_SHIFT, CONVEXITY_ALONG_LAWS, TRUST_BY_DOUBLING, &
       & TRUST_BY_CURVATURE
  use operation_network     , only : network, dense_network
  use network_closure       , only : cubic_damping, perceptron_start

  implicit none

  ! the teacher's damping, and the starts of the motions trained on:
  ! on the limit cycle, and inside it
  real(dp), parameter :: nu = 1.0_dp
  real(dp), parameter :: starts(2, 2) = reshape([2.0_dp, 0.0_dp, 0.5_dp, 0.0_dp], [2, 2])

  ! the arguments and their defaults
  character(len=16) :: kind = 'cubic', layers = 'eliminated', data = 'teacher', convexity = 'shift', &
       &               trust = 'doubling'
  integer           :: width = 4, instants = 161, order = 0, most = 100, scenarios = 1, refinement = 16
  real(dp)          :: horizon = 6.6_dp, radius = 10.0_dp, tolerance = 1.0e-8_dp, misfit = 0.0_dp, delta = 1.0e-5_dp, &
       &               multiplier = 0.0_dp
  logical           :: check = .true., train = .true.

  class(network), allocatable         :: net
  type(continuous_lagrangian)         :: L
  type(discrete_lagrangian)           :: L_h, L_hs(2)
  type(discrete_minimizer)            :: M_h
  type(continuous_field)              :: J, J_s(2)
  type(continuous_field), allocatable :: w(:)
  type(discrete_field)                :: estimate, solution, J_h, kappa_h, column, s_h, estimates(2), solutions(2)
  real(dp), allocatable :: s_0(:), s(:), s_star(:), gradient(:), tangent(:), differences(:), hessian(:,:), &
       &                   hessian_differences(:,:), kappa_moved(:,:), samples(:,:)
  real(dp)  :: J_moved(-1:1), clock_rate, error_max, J_start, error_start, J_sum
  real(dp)  :: tests(4, 5)
  integer   :: n, k, i, side, test_instants, hidden = 0
  integer(8):: count_rate, clock_start, clock_end
  logical   :: converged
  character(len=40) :: test_names(5)

  call read_arguments()
  select case (trim(kind))
  case ('cubic')
     ! the family of the teacher's damping, from half of it
     allocate(net, source=cubic_damping([0.5_dp*nu, -0.5_dp*nu]))
  case ('perceptron')
     allocate(net, source=dense_network(from=2, through=[width], to=1, by=perceptron_start(width), &
          &                             stated=trim(layers) == 'stated'))
     if (trim(layers) == 'stated') hidden = width
  case default
     error stop 'van_der_pol_neural: closure=cubic or closure=perceptron'
  end select
  n   = net % num_weights()
  s_0 = net % start % value
  call system_clock(count_rate=count_rate)
  clock_rate = real(count_rate, dp)

  print '(a, a, a, i0, a, i0, a, i0, a, f8.4, a, i0, a, i0)', 'closure ', trim(kind), ' of ', n, ' weights and ', &
       & hidden, ' hidden unknowns, ', instants, ' instants on [0, ', horizon, '], training of order ', order, &
       & ' on scenarios ', scenarios

  !===================================================================!
  ! (a) THE STATEMENT, pinned at the start, expanded to order one
  !===================================================================!

  call stated(s_0, horizon, starts(:, 1), instants, 1, .true., .false., L, L_h, J, w, estimate)
  M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
  print '(a)', '(a) the Lagrangian, pinned:'
  print '(a)', formula(L)
  print '(a)', tree(L)
  print '(a)', 'its minimizer:'
  print '(a)', tree(M_h)

  !===================================================================!
  ! (b) THE GRADIENT AND THE HESSIAN at the start: kappa by the reverse
  ! sweep, dJ/dw by the expansion of the state, the hessian by the
  ! expansion of kappa, and the central differences of J and kappa
  !===================================================================!

  if (check) then
     call system_clock(clock_start)
     call L_h % minimize(estimate, solution, by=M_h)
     call system_clock(clock_end)
     print '(a, f10.3, a)', '(b) one solve pinned, of order one: ', (clock_end - clock_start) / clock_rate, ' s'
     J_h     = J % at(solution)
     kappa_h = solution % fields(['kappa'])
     allocate(gradient(n), tangent(n), hessian(n, n))
     do k = 1, n
        gradient(k) = -kappa_h % value(1, k)
        tangent(k)  = J_h % value(1, 1 + k)
        column      = kappa_h % derivative([w(k)])
        do i = 1, n
           hessian(i, k) = -column % value(1, i)
        end do
     end do
     print '(a, es24.16)', 'J at the start            = ', J_h % value(1, 1)

     ! the differences, each the statement restated at w_0 +- delta e_k,
     ! pinned there, of order zero
     call system_clock(clock_start)
     allocate(differences(n), hessian_differences(n, n), kappa_moved(n, -1:1))
     do k = 1, n
        do side = -1, 1, 2
           s    = s_0
           s(k) = s(k) + side * delta
           call solved_at(s, horizon, starts(:, 1), instants, J_moved(side), kappa_moved(:, side), error_max)
        end do
        differences(k)            = (J_moved(1) - J_moved(-1)) / (2.0_dp * delta)
        hessian_differences(:, k) = -(kappa_moved(:, 1) - kappa_moved(:, -1)) / (2.0_dp * delta)
     end do
     call system_clock(clock_end)
     print '(a, i0, a, f10.3, a)', '(b) the ', 2*n, ' solves of the differences: ', &
          & (clock_end - clock_start) / clock_rate, ' s'
     print '(a)', '  k        -kappa_k (adjoint)       dJ/dw_k (tangent)      central difference    adj-tan    adj-diff'
     do k = 1, n
        print '(i3, 3es24.15, 2es11.2)', k, gradient(k), tangent(k), differences(k), gradient(k) - tangent(k), &
             & gradient(k) - differences(k)
     end do
     print '(a, es10.2)', 'max |adjoint - tangent| / max |gradient|     = ', &
          & maxval(abs(gradient - tangent)) / maxval(abs(gradient))
     print '(a, es10.2)', 'max |adjoint - difference| / max |gradient|  = ', &
          & maxval(abs(gradient - differences)) / maxval(abs(gradient))
     print '(a, es10.2)', 'max |H - H^T| / max |H|                      = ', &
          & maxval(abs(hessian - transpose(hessian))) / maxval(abs(hessian))
     print '(a, es10.2)', 'max |H - differences of kappa| / max |H|     = ', &
          & maxval(abs(hessian - hessian_differences)) / maxval(abs(hessian))
     print '(a, 2es24.16)', 'H(1, 1), H(1, n)          = ', hessian(1, 1), hessian(1, n)
     if (n <= 4) then
        print '(a)', 'the hessian by the expansion of kappa, and by the differences of kappa:'
        do i = 1, n
           print '(4x, *(es24.15))', hessian(i, :), hessian_differences(i, :)
        end do
     end if
  end if

  !===================================================================!
  ! (c) THE TRAINING. The pin removed and the bound added, the design
  ! iteration from the start, over one motion or two
  !===================================================================!

  if (.not. train) stop
  if (trim(data) == 'samples') then
     ! the data, the teacher marched alone on the finer instants and
     ! sampled at the learner's
     allocate(samples(instants, scenarios))
     call system_clock(clock_start)
     do i = 1, scenarios
        call teacher_sampled(horizon, starts(:, i), instants, refinement, samples(:, i))
     end do
     call system_clock(clock_end)
     print '(a, i0, a, f10.3, a)', '(c) the data: the teacher on ', refinement*(instants - 1) + 1, &
          & ' instants, sampled at the learner''s, ', (clock_end - clock_start) / clock_rate, ' s'
     do i = 1, scenarios
        call stated(s_0, horizon, starts(:, i), instants, order, .false., i == 1 .and. radius > 0.0_dp, L, L_hs(i), &
             &      J_s(i), w, estimates(i), &
             &      samples=samples(:, i))
     end do
  else
     do i = 1, scenarios
        call stated(s_0, horizon, starts(:, i), instants, order, .false., i == 1 .and. radius > 0.0_dp, L, L_hs(i), &
             &      J_s(i), w, estimates(i))
     end do
  end if
  if (misfit > 0.0_dp .and. multiplier > 0.0_dp) then
     M_h = discrete_minimizer(L_hs(1), newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
          &                   design_iterations=most, design_tolerance=tolerance, &
          &                   design_multipliers=spread(multiplier, 1, scenarios), &
          &                   design_convexity=merge(CONVEXITY_ALONG_LAWS, CONVEXITY_BY_SHIFT, trim(convexity) == 'laws'), &
          &                   design_trust=merge(TRUST_BY_CURVATURE, TRUST_BY_DOUBLING, trim(trust) == 'curvature'))
  else
     M_h = discrete_minimizer(L_hs(1), newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
          &                   design_iterations=most, design_tolerance=tolerance, &
          &                   design_convexity=merge(CONVEXITY_ALONG_LAWS, CONVEXITY_BY_SHIFT, trim(convexity) == 'laws'), &
          &                   design_trust=merge(TRUST_BY_CURVATURE, TRUST_BY_DOUBLING, trim(trust) == 'curvature'))
  end if
  print '(a)', '(c) the Lagrangian of the training, of the first motion:'
  print '(a)', formula(L)
  print '(a)', tree(M_h)
  call set_verbosity(1)
  call system_clock(clock_start)
  if (scenarios == 1) then
     call L_hs(1) % minimize(estimates(1), solutions(1), by=M_h, converged=converged)
  else
     call minimize_together(L_hs(1:scenarios), estimates(1:scenarios), solutions(1:scenarios), by=M_h, &
          &                 converged=converged)
  end if
  call system_clock(clock_end)
  call set_verbosity(0)
  print '(a, f10.3, a, l2)', '(c) the training: ', (clock_end - clock_start) / clock_rate, ' s, converged ', converged
  s_h = solutions(1) % fields(net % start % name)
  allocate(s_star(n))
  do k = 1, n
     s_star(k) = s_h % value(1, k)
  end do
  J_sum = 0.0_dp
  do i = 1, scenarios
     J_h   = J_s(i) % at(solutions(i))
     J_sum = J_sum + J_h % value(1, 1)
  end do
  print '(a, es24.16)', 'J trained, summed over the motions = ', J_sum
  if (misfit > 0.0_dp) then
     ! each motion's multiplier of its misfit and its share of the
     ! reaction of the pinned tolerance, epsilon kappa_epsilon = mu_J
     do i = 1, scenarios
        J_h     = solutions(i) % fields(['mu_J'])
        kappa_h = solutions(i) % fields(['kappa_epsilon'])
        print '(a, i0, a, es24.16, a, es24.16, a, es10.3)', 'motion ', i, ': mu_J = ', J_h % value(1, 1), &
             & ', kappa_epsilon = ', kappa_h % value(1, 1), ', epsilon kappa_epsilon / mu_J - 1 = ', &
             & misfit*kappa_h % value(1, 1)/J_h % value(1, 1) - 1.0_dp
     end do
  end if
  print '(a)', 'the weights, at the start and trained:'
  do k = 1, n
     print '(4x, a8, 2es24.15)', net % start(k) % name, s_0(k), s_star(k)
  end do

  !===================================================================!
  ! (d) THE LEARNER TRAINED against the teacher, its weights pinned,
  ! beside the learner at the start weights
  !===================================================================!

  ! each test: its start q_0, p_0, its interval and its instants
  test_names = [character(len=40) :: 'from (2, 0), the training instants', 'from (2, 0), four times the instants', &
       &        'from (0.5, 0)', 'from (-1, 1.5)', 'from (2, 0), three times the interval']
  tests(:, 1) = [2.0_dp, 0.0_dp, horizon, real(instants, dp)]
  tests(:, 2) = [2.0_dp, 0.0_dp, horizon, real(4*(instants - 1) + 1, dp)]
  tests(:, 3) = [0.5_dp, 0.0_dp, horizon, real(instants, dp)]
  tests(:, 4) = [-1.0_dp, 1.5_dp, horizon, real(instants, dp)]
  tests(:, 5) = [2.0_dp, 0.0_dp, 3.0_dp*horizon, real(3*(instants - 1) + 1, dp)]
  if (.not. allocated(kappa_moved)) allocate(kappa_moved(n, -1:1), source=0.0_dp)
  print '(a)', '(d) the learner against the teacher       trained: J     max |u - v|      start: J     max |u - v|'
  do i = 1, size(tests, 2)
     test_instants = nint(tests(4, i))
     call solved_at(s_star, tests(3, i), tests(1:2, i), test_instants, J_moved(0), kappa_moved(:, 0), error_max)
     call solved_at(s_0, tests(3, i), tests(1:2, i), test_instants, J_start, kappa_moved(:, 1), error_start)
     print '(a40, 4es14.5)', test_names(i), J_moved(0), error_max, J_start, error_start
  end do

contains

  !===================================================================!
  ! THE TEACHER AND THE LEARNER on [0, final] x W, from the start
  ! (q_0, p_0) = start, the weights at s: the Lagrangian, its discrete
  ! image on the instants given with the expansion of the order given,
  ! the misfit J, the coordinate fields of the weights and the
  ! estimate. With pinned, w - s = 0 is paired with kappa; with
  ! bounded, |w|^2 - R^2 <= 0 with mu >= 0. With samples, the data are
  ! the piecewise linear field through them, at the instants, and the
  ! teacher is no unknown of the Lagrangian.
  !===================================================================!

  subroutine stated(s, final, start, instants, order, pinned, bounded, L, L_h, J, w, estimate, samples)

    real(dp)                           , intent(in)  :: s(:), final, start(2)
    integer                            , intent(in)  :: instants, order
    logical                            , intent(in)  :: pinned, bounded
    type(continuous_lagrangian)        , intent(out) :: L
    type(discrete_lagrangian)          , intent(out) :: L_h
    type(continuous_field)             , intent(out) :: J
    type(continuous_field), allocatable, intent(out) :: w(:)
    type(discrete_field)               , intent(out) :: estimate
    real(dp)                 , optional, intent(in)  :: samples(:)

    type(continuous_manifold)           :: omega
    type(discrete_manifold)             :: omega_h
    type(continuous_field)              :: t, u, v, rest, density, epsilon
    type(continuous_residual)           :: r_u, r_v, r_ic, bound, met, pin
    logical                             :: within
    integer                             :: k

    ! [0, final] x W, its time, its weights; the learner u, its hidden
    ! activations h where they are unknowns, and the teacher v where it
    ! is one
    ! with a tolerance of the misfit, the tolerance a coordinate of the
    ! design, pinned at its value
    within = misfit > 0.0_dp .and. .not. pinned
    if (within) then
       omega = continuous_manifold(time=interval(0.0_dp, final), design=[net % design(at=s), parameter('epsilon', misfit)])
    else
       omega = continuous_manifold(time=interval(0.0_dp, final), design=net % design(at=s))
    end if
    t     = omega % coordinate('t')
    u     = omega % unknown('u')
    call net % connect(from=[u, u % derivative([t])], on=omega, along=[t])
    w     = net % weight
    if (.not. present(samples)) v = omega % unknown('v', [t])

    ! the learner's law and its start; the misfit, and each law paired
    ! with its multiplier, in the order the unknowns are declared
    r_u = continuous_residual(omega, [u % derivative([t, t]) - net % output(1) + u])
    if (present(samples)) then
       r_ic = continuous_residual(omega % boundary(t, 0.0_dp), [u - start(1), u % derivative([t]) - start(2)])
       density = (u - sampled_motion(t, final, samples))**2/2.0_dp
    else
       r_ic = continuous_residual(omega % boundary(t, 0.0_dp), [u - start(1), u % derivative([t]) - start(2), &
            &                                                   v - start(1), v % derivative([t]) - start(2)])
       density = (u - v)**2/2.0_dp
    end if
    J = integral(density, over=omega % time())
    ! the objective is the misfit, or with a tolerance of the misfit
    ! the least weights, each motion's misfit a law within it
    if (within) then
       L = integral(net % squared_length(on=omega)/(2.0_dp*final*scenarios), over=omega % time()) + r_u % multiplier('lambda_u')*r_u
    else
       L = J + r_u % multiplier('lambda_u')*r_u
    end if
    L = L + net
    if (.not. present(samples)) then
       r_v = continuous_residual(omega, [v % derivative([t, t]) - nu*(1.0_dp - v*v)*v % derivative([t]) + v])
       L   = L + r_v % multiplier('lambda_v')*r_v
    end if
    L = L + r_ic % multiplier('lambda_ic')*r_ic
    if (pinned) L = L + net % reaction*net % pin
    if (bounded) then
       bound = net % bound(by=radius, on=omega)
       L     = L + bound % multiplier('mu')*bound
    end if
    if (within) then
       epsilon = omega % coordinate('epsilon')
       met = continuous_residual(omega % design(), [integral(density/epsilon - 1.0_dp/final, over=omega)], &
            &                    inequality=.true.)
       pin = continuous_residual(omega % design(), [epsilon - misfit])
       L   = L + met % multiplier('mu_J')*met
       L   = L + pin % multiplier('kappa_epsilon')*pin
    end if

    ! the instants, the chain of physics/van_der_pol, and the estimate:
    ! the start for the motions, the activations zero
    omega_h = omega % discretize(time=points(instants), design=expansion(order=order))
    L_h     = L % discretize(omega_h, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), &
         &                                       (adams(2), k = 8, instants)], from=[(k, k = 1, instants)]))
    if (present(samples)) then
       rest = continuous_field(omega, [start(1), [(0.0_dp, k = 1, size(net % activation))]])
    else
       rest = continuous_field(omega, [start(1), [(0.0_dp, k = 1, size(net % activation))], start(1)])
    end if
    estimate = rest % discretize(omega_h)

  end subroutine stated

  !===================================================================!
  ! THE TEACHER ALONE on [0, final], from the start given, marched on
  ! refinement times as many instants as given by the same chain, and
  ! its motion sampled at the instants given
  !===================================================================!

  subroutine teacher_sampled(final, start, instants, refinement, samples)

    real(dp), intent(in)  :: final, start(2)
    integer , intent(in)  :: instants, refinement
    real(dp), intent(out) :: samples(:)

    type(continuous_manifold) :: omega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, v, rest
    type(continuous_residual) :: R
    type(discrete_residual)   :: R_h
    type(discrete_minimizer)  :: M_R_h
    type(discrete_field)      :: guess, found, v_h
    integer                   :: k, fine

    fine    = refinement*(instants - 1) + 1
    omega   = continuous_manifold(time=interval(0.0_dp, final))
    t       = omega % coordinate('t')
    v       = omega % unknown('v')
    R       = continuous_residual(omega, [v % derivative([t, t]) - nu*(1.0_dp - v*v)*v % derivative([t]) + v]) &
         &  + continuous_residual(omega % boundary(t, 0.0_dp), [v - start(1), v % derivative([t]) - start(2)])
    omega_h = omega % discretize(time=points(fine))
    R_h     = R % discretize(omega_h, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, fine)], &
         &                                      from=[(k, k = 1, fine)]))
    rest    = continuous_field(omega, [start(1)])
    guess   = rest % discretize(omega_h)
    M_R_h   = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
    call R_h % minimize(guess, found, by=M_R_h)
    v_h = found % fields(['v'])
    do k = 1, instants
       samples(k) = v_h % value(refinement*(k - 1) + 1, 1)
    end do

  end subroutine teacher_sampled

  !===================================================================!
  ! Returns the piecewise linear field of t through the samples at the
  ! equally spaced instants of [0, final],
  !
  !      y(t) = y_1 + s_1 t + sum over k = 2 .. m - 1 of
  !             (s_k - s_(k-1)) max(0, t - t_k),
  !
  ! s_k = (y_(k+1) - y_k) / (t_(k+1) - t_k) the slope of the k-th step
  !===================================================================!

  function sampled_motion(t, final, samples) result(y)

    type(continuous_field), intent(in) :: t
    real(dp)              , intent(in) :: final, samples(:)
    type(continuous_field)             :: y

    real(dp) :: step, slope(size(samples) - 1)
    integer  :: k, m

    m     = size(samples)
    step  = final / real(m - 1, dp)
    slope = (samples(2:m) - samples(1:m - 1)) / step
    y     = samples(1) + slope(1)*t
    do k = 2, m - 1
       y = y + (slope(k) - slope(k - 1))*max(0.0_dp, t - real(k - 1, dp)*step)
    end do

  end function sampled_motion

  !===================================================================!
  ! THE LEARNER AT THE WEIGHTS s, pinned there, of order zero: J,
  ! kappa = -dJ/dw, and the largest |u - v| at the instants
  !===================================================================!

  subroutine solved_at(s, final, start, instants, J_value, kappa, error_max)

    real(dp), intent(in)  :: s(:), final, start(2)
    integer , intent(in)  :: instants
    real(dp), intent(out) :: J_value, kappa(:), error_max

    type(continuous_lagrangian)         :: L_s
    type(discrete_lagrangian)           :: L_s_h
    type(discrete_minimizer)            :: M_s_h
    type(continuous_field)              :: J_s
    type(continuous_field), allocatable :: w_s(:)
    type(discrete_field)                :: guess, found, J_found, kappa_found, u_h, v_h
    integer                             :: k

    call stated(s, final, start, instants, 0, .true., .false., L_s, L_s_h, J_s, w_s, guess)
    M_s_h = discrete_minimizer(L_s_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
    call L_s_h % minimize(guess, found, by=M_s_h)
    J_found     = J_s % at(found)
    J_value     = J_found % value(1, 1)
    kappa_found = found % fields(['kappa'])
    do k = 1, size(kappa)
       kappa(k) = kappa_found % value(1, k)
    end do
    u_h = found % fields(['u'])
    v_h = found % fields(['v'])
    error_max = 0.0_dp
    do k = 1, instants
       error_max = max(error_max, abs(u_h % value(k, 1) - v_h % value(k, 1)))
    end do

  end subroutine solved_at

  !===================================================================!
  ! Reads the arguments, each key=value
  !===================================================================!

  subroutine read_arguments()

    character(len=64) :: item, key, value
    integer           :: a, at

    do a = 1, command_argument_count()
       call get_command_argument(a, item)
       at = index(item, '=')
       if (at < 2) error stop 'van_der_pol_neural: each argument is key=value'
       key   = item(1:at - 1)
       value = item(at + 1:)
       select case (trim(key))
       case ('closure')   ; kind = value
       case ('width')     ; read(value, *) width
       case ('layers')    ; layers = value
       case ('instants')  ; read(value, *) instants
       case ('horizon')   ; read(value, *) horizon
       case ('order')     ; read(value, *) order
       case ('iterations'); read(value, *) most
       case ('tolerance') ; read(value, *) tolerance
       case ('radius')    ; read(value, *) radius
       case ('misfit')    ; read(value, *) misfit
       case ('multiplier'); read(value, *) multiplier
       case ('convexity') ; convexity = value
       case ('trust')     ; trust = value
       case ('scenarios') ; read(value, *) scenarios
       case ('data')      ; data = value
       case ('refinement'); read(value, *) refinement
       case ('delta')     ; read(value, *) delta
       case ('check')     ; check = trim(value) == '1'
       case ('train')     ; train = trim(value) == '1'
       case default
          error stop 'van_der_pol_neural: an argument not known: ' // trim(key)
       end select
    end do
    if (scenarios < 1 .or. scenarios > 2) error stop 'van_der_pol_neural: scenarios=1 or scenarios=2'
    if (trim(layers) /= 'eliminated' .and. trim(layers) /= 'stated') then
       error stop 'van_der_pol_neural: layers=eliminated or layers=stated'
    end if
    if (trim(data) /= 'teacher' .and. trim(data) /= 'samples') error stop 'van_der_pol_neural: data=teacher or data=samples'
    if (refinement < 1) error stop 'van_der_pol_neural: refinement=r of one at least'

  end subroutine read_arguments

end program van_der_pol_neural
