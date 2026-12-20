!=====================================================================!
! THE DISSIPATION OF THE VAN DER POL OSCILLATOR, IDENTIFIED IN ITS
! SLOT
!
! Physics and network are peers. Each is an oscillator (oscillator_models)
! of one degree of freedom q, of rate p = q_t, in the slots of a
! mechanical system: a kinetic energy T, a potential V, a dissipation
! function R and a declared source F, under one law,
!
!      d/dt dT/dp - dT/dq + dV/dq + dR/dp - F = 0,
!
! and the two differ only in the dissipation plugged in:
!
!      physics, v    T = p^2/2,  V = q^2/2,  R_P = (mu/2) q^2 p^2,
!                    F = mu a^2 p, the pumping; mu and a known
!      network, u    T, V and F the physics',  R_N learned
!
! For Van der Pol the law of the physics is v_tt - mu (a^2 - v^2) v_t
! + v = 0: the pumping mu a^2 p feeds the energy in, and the
! dissipation (mu/2) q^2 p^2, convex in the rate and least at rest,
! takes it out. The pumping is declared, never learned. The learned
! term has no category of its own: it corrects the dissipation slot and
! keeps that slot's property, convex in p and least at rest, by the
! laws of its admissibility, so that along every motion of the network
! the energy E = p^2/2 + q^2/2 changes by
!
!      dE/dt = mu a^2 p^2 - p dR_N/dp,   p dR_N/dp >= 0,
!
! the source's power less a dissipation never negative, at every design
! the training visits (oscillator_models, the books). The two motions
! start together, and the misfit between them is the objective,
!
!      J(w) = integral over [0, T] of (u - v)^2 / 2,
!
! each law paired with its multiplier:
!
!      L = J + lambda_u . r_u + lambda_v . r_v + lambda_ic . r_ic
!            [ + nu . c(w) ]             the admissibility, c(w) <= 0
!            [ + kappa . (w - w_0) ]     the pin of the coefficients
!            [ + mu (|w|^2 - R^2) ]      the bound on their length
!
! THE CONE. R_N is written on the monomials of even powers that read
! the rate (state_families, oscillator_models: dissipation_cone), each
! coefficient readable: w_q2p2 is the coefficient of q^2 p^2. Every
! member q^(2i) p^(2j), j >= 1, is convex in p and zero and least at
! rest, so that every nonnegative sum of them is a dissipation
! function: the admissibility is -w_k <= 0, one law a coefficient.
!
! THE PERCEPTRON. The second dissipation model (network_closure) is a
! perceptron of one layer read as a dissipation function, its output
! weights nonnegative. With unit=normalized its units are
! c_k cosh(a_k q + d_k) (cosh(b_k p) - 1) / b_k^2, whose p^2 coefficient
! is c_k cosh(a_k q + d_k) / 2 at every b_k, so that b_k = 0 is an
! ordinary member and a law of p^2 alone needs no infinite weight. With
! unit=cosh it is the library's dense network of one layer of cosh - 1
! units instead, the even part of its output in the rate less its value
! at rest, which reaches p^2 alone only as b_k -> 0 with c_k b_k^2
! fixed. With unit=product each unit is c_k phi(a_k, q) phi(b_k, p),
! phi(a, x) = (cosh(a x) - 1) / a^2, the position normalized as the
! rate, so that the teacher's (mu/2) q^2 p^2 is the member a_k = b_k =
! 0 with the c_k summing to 2 mu. With unit=reference each shape is
! divided by its value at unit distance, c_k psi(a_k, q - d_k)
! psi(b_k, p), psi(a, x) = (cosh(a x) - 1) / (cosh a - 1), so that the
! size of a unit is in its amplitude alone and twice the sum of the
! amplitudes is mu at the teacher, and unit=squares, the default,
! states the same units by the squares of their scales, about which the
! convergence of Newton at the teacher is quadratic at width 1
! (network_closure). At the default width of 4 the units share one
! slot, and the hessian at the teacher is singular along every change of
! the split that leaves their sum. The split law of the slot
! (operation_split_law) states those directions, Z^T w = 0, and the
! design iteration meets its conditions at its seventh iterate: every
! amplitude mu / 8, every scale and centre zero. With split=none, and
! with split=precision, which reads as zero the singular values of
! round-off alone, it ends at its hundredth iterate short of its
! tolerance, at J = 6.0e-6: until the units are alike no singular value
! is so small. split=none is the default of unit=normalized and
! unit=cosh, whose weights split=change draws to zero scales, where J is
! even in them and stationary, at J = 1.4 for the first. For both units
! normalized at a reference the program prints J and its hessian at the
! teacher's member first. It is trained against the same teacher.
!
! THE AMPLITUDES ELIMINATED. The law of the learner is linear in the
! amplitudes c_k, and elimination=linear or nonlinear declares them to
! the design's Newton (operation_newton, unknown_elimination): the complement of
! their rows gives the step, and with nonlinear they are solved at every
! iterate for the shapes there, so that Newton steps the shapes alone.
! The misfit of the motions is not quadratic in them, since u depends on
! them through the law's solution, so that each solve for them repeats
! Newton's on their own rows until they are zero, four times at the
! start and once or twice after it, where a misfit of the law along a
! given motion would need one. At width 1 with no bound, Newton's steps
! fall from 45 to 16 with unit=reference and from 11 to 6 with
! unit=squares, and the marches go from 55 to 44 and from 15 to 20, all
! with split=none. Where the amplitudes' own block is singular, as the
! split law makes it, the step is of every weight.
!
! THE ENRICHMENT (adjoint_enrichment). Each round adds every candidate
! the cone admits at zero coefficient and pins every coordinate. One
! solve of order one then gives dJ/dw of every coordinate, from one
! adjoint, and the hessian. A candidate at zero may only grow, so its
! indicator is the decrease it can make, max(0, -dJ/dw) / n, n the size
! of the member over the visited states, and the candidates are marked
! by Doerfler's bulk on it. A marked candidate is accepted where the
! scaled Gauss-Newton block shows a direction the data distinguishes.
! Each marked candidate earns the members of one level of its family,
! n: its family hands out round(sigma n) of them, the nearest it first,
! and the rest are piecewise patches at the peaks of its sensitivity,
! sigma the support fraction of that sensitivity along the path of the
! state, over the windows the adjoint's backward growth gives. The
! coefficients are then trained under their admissibility, and the
! round repeats. In the cone the target is (mu/2) q^2 p^2 alone.
!
! THE CATCH AND ITS SUPPORT. With catch=c, the teacher's dissipation is
! R_P plus a joint patch, a catch at q* that drags on the mass only
! when it passes there fast, c exp(-(q - q*)^2 / (2 w^2)) s(p / v), s(x)
! = cosh(x) - 1 - x^2/2: a patch of the state (state_families), convex
! in p and zero and least at rest, so that the sum is a dissipation
! function. With support=centroid or support=entropy the learner's pool
! adds the same patches, of the same w and v, and a marked candidate
! that earns patches hands out one, at the centre of the support of its
! density (adjoint_enrichment, Section VII.F): with entropy, beta the
! multiplier of the level of the expected density; with centroid, beta
! zero. The default, support=none, leaves the patches out.
!
! With support=residual the support is the residual's, the mirror of
! the trust region: the trust region bounds where a local model of the
! misfit is trusted in the design's space, and a patch's support bounds
! where a local correction acts in the state's space. Once the global
! basis is exhausted, a round that accepts no candidate and grows no
! family, a patch is handed out at the peak of the law's residual on the
! teacher's motion, the force the learner lacks, unless a patch's
! support covers that peak: centred on the residual's basin about the
! peak, of the width support_width, or else the residual's spread in q
! over that basin. With support_size=ratio each patch's support grows
! or shrinks after each round by the ratio a trust region reads,
! here of the reduction of the law's residual
! inside the support, actual to predicted: below a tenth it halves, at
! three quarters or more it grows to at least twice the extent of the
! patch's own correction, and at most to the spread of the teacher's q.
! A round after a support resized trains its terms again. The speed v
! of every patch is the teacher's.
!
! Where the pumping was a part of a free dissipation, (mu/2)(q^2 - a^2)
! p^2, the enrichment began against it read at q = 0, the negative
! damping of the linearization about rest. With the pumping declared,
! that start is R_P = 0 at q = 0, which the empty basis matches
! exactly, so the enrichment trains against the whole teacher from its
! first round.
!
! (a) The statement at the anchor, R = c_1 p^2 + c_2 q^2 p^2 in the
!     cone: the laws as formulas.
! (b) The gradient and the hessian at the anchor: kappa by the reverse
!     sweep, dJ/dc by the expansion of the state, the hessian by the
!     expansion of kappa, and the central differences of J and kappa;
!     the change of the hessian along a direction d, T, by the
!     expansion of order two along d, against the central difference
!     of H d, as the design iteration measures it before each step.
! (c) The anchor trained from its start, under its admissibility and
!     the bound R/2 on |c|: c = (0, mu/2) is the teacher, its first
!     coefficient on its bound.
! (d) The enrichment, against the teacher.
! (e) The dissipation identified, against the teacher, from other
!     starts.
! (f) The books of the dissipation identified, from the training's
!     start: the least power it removes at an instant, and the energy
!     less its first value against the work of the source less the
!     dissipation, by the trapezoid rule over the instants.
! (g) The perceptron trained against the teacher, its tests and its
!     books.
!
! Arguments, each key=value: closure=cone (the rule), unsigned (the
! cone's members without their admissibility) or free (every monomial
! of the polynomial family without admissibility, the pumping still
! declared); families=polynomial or families=polynomial,harmonic, the
! waves admitted by the free closure alone; degree (the first
! frontier, two at least in the cone), levels (the highest), rounds,
! bulk, distinct, fit (J of the training below fit times J of its
! first round ends the enrichment), order (the training's expansion;
! 1 is Newton's method), scenarios (1 or 2: the start (0.5, 0) inside
! the cycle added), instants, horizon, iterations, tolerance, radius,
! convexity and trust (rules the design iteration retired when it
! became newton on its stationarity: accepted, they choose nothing),
! delta, width
! (the perceptron's units, 4; 0 leaves it out), unit (squares, the
! default, the units normalized at a reference by the squares of their
! scales, reference, the same by their scales, normalized, each unit
! c_k cosh(a_k q + d_k) (cosh(b_k p) - 1) / b_k^2, cosh, the network of
! cosh - 1 units, product, each unit c_k phi(a_k, q) phi(b_k, p), or
! potential, the form of each unit unknown and found with its weights),
! elimination (none, the default, linear or
! nonlinear, of the perceptron's amplitudes), split (the rule of the
! split law's rank: change, the default of unit=squares, reference and
! product, precision, or none, without the law, the default of the two
! others), check, anchor, adapt;
! catch (the coefficient of the catch, 0, none, the default), catch_at,
! catch_width, catch_speed (q*, w and v: -1, 0.3 and 1), support (none,
! centroid, entropy or residual), support_width (a residual patch's
! width when handed out; 0, the default, its basin's spread),
! support_size (fixed, the default, or ratio), patch_at (an oracle's
! patch at the q given,
! handed out before the first round where a support is on), entry (bulk,
! the marking, selection and training of each round, or events, the
! path of entry of adjoint_enrichment, each candidate at its crossing).
!=====================================================================!

program van_der_pol_neural

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, restriction, max, log, sqrt, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             assembly, restriction, operator(+), operator(*)
  use operation_family      , only : dirk, bdf, adams, chain
  use view_residual         , only : formula
  use operation_split_law   , only : split_law, SPLIT_RANK_BY_CHANGE, SPLIT_RANK_BY_PRECISION
  use operation_newton      , only : newton, unknown_elimination, linear_elimination, &
       &                             nonlinear_elimination
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer, CONVEXITY_BY_SHIFT, CONVEXITY_ALONG_LAWS, TRUST_BY_DOUBLING, &
       &                             TRUST_BY_CURVATURE
  use state_families        , only : pooled_family, polynomial_family, harmonic_family, patch_family
  use oscillator_models     , only : basis_model, dissipation_cone, van_der_pol_dissipation, van_der_pol_pumping, &
       &                             oscillator, summand, model_sum
  use network_closure       , only : perceptron_dissipation, normalized_perceptron_dissipation, &
       &                             product_perceptron_dissipation, reference_perceptron_dissipation, &
       &                             potential_perceptron_dissipation
  use adjoint_enrichment    , only : basis_enrichment, local_support, entry_path

  implicit none

  ! the teacher's parameters, and the starts of the motions trained on:
  ! on the limit cycle, and inside it
  real(dp), parameter :: mu = 1.0_dp, a = 1.0_dp
  real(dp), parameter :: starts(2, 2) = reshape([2.0_dp, 0.0_dp, 0.5_dp, 0.0_dp], [2, 2])

  ! below this, the square of a density reads as this in its logarithm
  real(dp), parameter :: LEAST_SQUARE = 1.0e-300_dp

  !-------------------------------------------------------------------!
  ! One statement: the manifold, the Lagrangian and its discrete image,
  ! the misfit, the design coordinates, the estimate, for the densities
  ! the learner, its rate, its multiplier and its law, and for the books
  ! the learner's energy, the power its source supplies and the power
  ! its dissipation removes
  !-------------------------------------------------------------------!

  type :: statement
     type(continuous_manifold)           :: omega
     type(continuous_lagrangian)         :: L
     type(discrete_lagrangian)           :: L_h
     type(continuous_field)              :: J, u, rate, lambda_u, law_u
     ! the teacher's rate, and the residual of the learner's law on the
     ! teacher's motion: the force its dissipation lacks there
     type(continuous_field)              :: v, v_rate, residual_v
     type(continuous_field)              :: energy, supplied, dissipated
     ! the time, and the weights of the physics' energy along u
     type(continuous_field)              :: time, metric(2)
     type(continuous_field), allocatable :: w(:)
     type(discrete_field)                :: estimate
  end type statement

  ! the arguments and their defaults
  character(len=32) :: families = 'polynomial', convexity = 'shift', trust = 'curvature', closure = 'cone', &
       &               support = 'none', entry = 'bulk', support_size = 'fixed', unit = 'squares', &
       &               eliminate = 'none', split = ''
  ! the evaluations of the paths of entry, over the rounds
  integer           :: path_solves = 0
  integer           :: instants = 161, order = 1, most = 100, scenarios = 1, rounds = 8, degree = 2, levels = 6, &
       &               width = 4
  real(dp)          :: horizon = 6.6_dp, radius = 10.0_dp, tolerance = 1.0e-8_dp, delta = 1.0e-5_dp, &
       &               fit = 1.0e-12_dp, bulk = 0.5_dp, distinct = 1.0e-6_dp, &
       &               catch = 0.0_dp, catch_at = -1.0_dp, catch_width = 0.3_dp, catch_speed = 1.0_dp, &
       &               patch_at = huge(1.0_dp), support_width = 0.0_dp
  logical           :: check = .true., anchor = .true., adapt = .true.
  ! whether the learned dissipation is paired with its admissibility
  logical           :: signed

  type(basis_enrichment)           :: enrichment
  type(polynomial_family)          :: monomials
  type(basis_model)                :: T_P, V_P
  type(dissipation_cone)           :: R_anchor
  class(basis_model), allocatable  :: R_N
  type(van_der_pol_dissipation)    :: R_P
  type(van_der_pol_pumping)        :: F_P
  type(patch_family)               :: catches
  type(dissipation_cone)           :: R_catch
  type(oscillator)                 :: physics, network
  type(pooled_family), allocatable :: pool(:)
  type(statement)                  :: st
  type(discrete_minimizer)         :: M_h
  type(discrete_field)             :: solution, J_h, kappa_h, column, s_h
  real(dp), allocatable :: s_0(:), s(:), s_star(:), gradient(:), tangent(:), differences(:), hessian(:,:), &
       &                   hessian_differences(:,:), kappa_moved(:,:), target(:)
  real(dp)              :: J_moved(-1:1), clock_rate, error_max
  integer               :: n, k, i, side
  integer(8)            :: count_rate, clock_start, clock_end

  call read_arguments()
  signed = trim(closure) == 'cone'
  call system_clock(count_rate=count_rate)
  clock_rate = real(count_rate, dp)
  enrichment = basis_enrichment(bulk=bulk, distinct=distinct)

  !===================================================================!
  ! THE SLOTS. The kinetic energy p^2/2 and the potential q^2/2 of both,
  ! on the monomials of even powers to degree four, their coefficients
  ! known; the pumping of both, declared; the dissipation of the physics
  !===================================================================!

  monomials = polynomial_family(degree=4, even=.true.)
  T_P = basis_model([pooled_family(monomials)], label='t')
  call T_P % add(monomials % member_of([0, 2]), of=1, value=0.5_dp, unknown=.false.)
  V_P = basis_model([pooled_family(monomials)], label='v')
  call V_P % add(monomials % member_of([2, 0]), of=1, value=0.5_dp, unknown=.false.)
  R_P     = van_der_pol_dissipation(mu=mu)
  F_P     = van_der_pol_pumping(mu=mu, a=a)
  if (catch > 0.0_dp) then
     ! the joint patch: a catch at catch_at that drags only at speed, a
     ! member of the cone, of the patches the learner may draw on
     catches = patch_family(width=catch_width, speed=catch_speed)
     call catches % hand_out(at=catch_at, member=k)
     R_catch = dissipation_cone([pooled_family(catches)], label='k')
     call R_catch % add(k, of=1, value=catch, unknown=.false.)
     physics = oscillator(T_P, V_P, model_sum([summand(R_P), summand(R_catch)]), F_P)
  else
     physics = oscillator(T_P, V_P, R_P, F_P)
  end if

  ! the anchor, R = c_1 p^2 + c_2 q^2 p^2 in the cone, from c = (mu/4,
  ! mu/4), within the cone and half the teacher's c_2
  R_anchor = dissipation_cone([pooled_family(monomials)], label='w')
  call R_anchor % add(monomials % member_of([0, 2]), of=1, value=0.25_dp*mu, unknown=.true.)
  call R_anchor % add(monomials % member_of([2, 2]), of=1, value=0.25_dp*mu, unknown=.true.)
  network = oscillator(T_P, V_P, R_anchor, F_P)
  s_0     = [0.25_dp*mu, 0.25_dp*mu]
  n       = size(s_0)

  print '(a, i0, a, f8.4, a, i0, a, a)', 'van der Pol on an adaptive basis: ', instants, ' instants on [0, ', &
       & horizon, '], scenarios ', scenarios, ', families ', trim(families)
  if (catch > 0.0_dp) print '(a, f8.4, a, f8.4, a, f8.4, a, f8.4)', 'the teacher''s catch: c = ', catch, ' at q = ', &
       & catch_at, ', width ', catch_width, ', speed ', catch_speed
  if (trim(support) /= 'none') print '(a, a)', 'the learner''s patches, on their support: ', trim(support)

  !===================================================================!
  ! (a) THE STATEMENT at the anchor, pinned at its start
  !===================================================================!

  call stated(physics, network, s_0, horizon, starts(:, 1), instants, 1, .true., .false., st)
  print '(a)', '(a) the Lagrangian at the anchor, pinned:'
  print '(a)', formula(st % L)

  !===================================================================!
  ! (b) THE GRADIENT AND THE HESSIAN at the anchor
  !===================================================================!

  if (check) then
     call system_clock(clock_start)
     call st % L_h % minimize(solution, from=st % estimate)
     call system_clock(clock_end)
     print '(a, f10.3, a)', '(b) one solve pinned, of order one: ', (clock_end - clock_start) / clock_rate, ' s'
     J_h     = st % J % at(solution)
     kappa_h = solution % fields(['kappa'])
     allocate(gradient(n), tangent(n), hessian(n, n))
     do k = 1, n
        gradient(k) = -kappa_h % value(1, k)
        tangent(k)  = J_h % value(1, 1 + k)
        column      = kappa_h % derivative([st % w(k)])
        do i = 1, n
           hessian(i, k) = -column % value(1, i)
        end do
     end do
     print '(a, es24.16)', 'J at the anchor            = ', J_h % value(1, 1)

     ! the differences, each the statement restated at c_0 +- delta e_k
     allocate(differences(n), hessian_differences(n, n), kappa_moved(n, -1:1))
     do k = 1, n
        do side = -1, 1, 2
           s    = s_0
           s(k) = s(k) + side * delta
           call solved_at(physics, network, s, horizon, starts(:, 1), instants, J_moved(side), kappa_moved(:, side), &
                &         error_max)
        end do
        differences(k)            = (J_moved(1) - J_moved(-1)) / (2.0_dp * delta)
        hessian_differences(:, k) = -(kappa_moved(:, 1) - kappa_moved(:, -1)) / (2.0_dp * delta)
     end do
     print '(a)', '  k        -kappa_k (adjoint)       dJ/dc_k (tangent)      central difference    adj-tan    adj-diff'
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

     ! the change of the hessian along a direction d, which the retired
     ! rule TRUST_BY_CURVATURE measured before each step: the
     ! expansion of order two along d, minus the second column of kappa
     ! along it, T = d^2 g(c_0 + e d)/de^2, against the central
     ! difference of H d along d
     block
       type(statement)       :: st_d
       type(continuous_field):: along_d
       real(dp)              :: direction(n), change(n), change_differences(n), hessian_moved(n, n, -1:1)
       real(dp)              :: J_side, kappa_side(n), error_side
       direction = [(merge(0.6_dp, 0.8_dp, k == 1), k = 1, n)]
       direction = direction / norm2(direction)
       call stated(physics, network, s_0, horizon, starts(:, 1), instants, 2, .true., .false., st_d, along=direction)
       call st_d % L_h % minimize(solution, from=st_d % estimate)
       kappa_h = solution % fields(['kappa'])
       along_d = st_d % omega % direction(direction)
       column  = kappa_h % derivative([along_d, along_d])
       change  = [(-column % value(1, i), i = 1, n)]
       do side = -1, 1, 2
          call solved_at(physics, network, s_0 + side * delta * direction, horizon, starts(:, 1), instants, J_side, &
               &         kappa_side, error_side, hessian_moved(:, :, side))
       end do
       change_differences = matmul(hessian_moved(:, :, 1) - hessian_moved(:, :, -1), direction) / (2.0_dp * delta)
       print '(a, *(es24.15))', 'T along d, order two       = ', change
       print '(a, *(es24.15))', 'differences of H d along d = ', change_differences
       print '(a, es10.2)', 'max |T - differences of H d| / max |T|       = ', &
            & maxval(abs(change - change_differences)) / maxval(abs(change))
     end block
  end if

  !===================================================================!
  ! (c) THE ANCHOR TRAINED, the pin removed, its admissibility and the
  ! bound added
  !===================================================================!

  if (anchor) then
     call stated(physics, network, s_0, horizon, starts(:, 1), instants, order, .false., radius > 0.0_dp, st, &
          &      radius / 2.0_dp, admissible=signed)
     M_h = trainer(st % L_h)
     call set_verbosity(1)
     call system_clock(clock_start)
     call M_h % minimize(st % L_h, solution, from=st % estimate)
     call system_clock(clock_end)
     call set_verbosity(0)
     s_h = solution % fields(names_of(network))
     s_star = [(s_h % value(1, k), k = 1, n)]
     J_h = st % J % at(solution)
     print '(a, f10.3, a, l2, a, es12.4)', '(c) the anchor trained: ', (clock_end - clock_start) / clock_rate, &
          & ' s, converged', solution % outcome % converged, ', J = ', J_h % value(1, 1)
     print '(a, 2es24.15)', '    c trained             = ', s_star
     print '(a, 2es24.15)', '    the teacher, c        = ', 0.0_dp, mu / 2.0_dp
  end if

  !===================================================================!
  ! (d) THE ENRICHMENT against the teacher, in the cone, or in its
  ! members unsigned, or in the free monomials
  !===================================================================!

  if (adapt) then
     allocate(pool(1))
     if (trim(closure) == 'free') then
        pool(1) = pooled_family(polynomial_family(degree=degree))
     else
        pool(1) = pooled_family(polynomial_family(degree=degree, even=.true.))
     end if
     if (index(families, 'harmonic') > 0) pool = [pool, pooled_family(harmonic_family([1.0_dp, 1.0_dp], 1))]
     if (trim(support) /= 'none') then
        block
          type(patch_family) :: patches
          integer            :: first
          patches = patch_family(width=catch_width, speed=catch_speed)
          ! an oracle's patch, handed out before the first round
          if (patch_at < huge(1.0_dp)) then
             call patches % hand_out(at=patch_at, member=first)
             print '(a, f9.4)', '(d) an oracle''s patch handed out before the first round at q = ', patch_at
          end if
          pool = [pool, pooled_family(patches)]
        end block
     end if
     if (trim(closure) == 'free') then
        allocate(R_N, source=basis_model(pool, label='w'))
     else
        allocate(R_N, source=dissipation_cone(pool, label='w'))
     end if
     s = [real(dp) ::]
     call enriched(physics, R_N, s, 'training')
     if (trim(entry) == 'events') print '(a, i0, a)', '(d) the paths of entry: ', path_solves, ' solves in all'

     ! the dissipation identified, against R_P in the monomials
     network = oscillator(T_P, V_P, R_N, F_P)
     allocate(target(R_N % num_terms()), source=0.0_dp)
     do k = 1, R_N % num_terms()
        if (R_N % parameters(k) % name == 'w_q2p2') target(k) = mu / 2.0_dp
     end do
     print '(a)', '(d) the dissipation identified, against R_P = (mu/2) q^2 p^2:'
     do k = 1, R_N % num_terms()
        print '(4x, a12, 2es24.15, es11.2)', R_N % parameters(k) % name, s(k), target(k), s(k) - target(k)
     end do
     if (R_N % num_terms() > 0) print '(a, es10.2)', 'max |identified - R_P| = ', maxval(abs(s - target))
     if (trim(support) /= 'none') then
        select type (patches => R_N % pool(size(R_N % pool)) % family)
        type is (patch_family)
           print '(a, i0, a)', '(d) the patches handed out: ', patches % num_members(), ', the terms among them:'
           do k = 1, R_N % num_terms()
              if (R_N % family_of(k) /= size(R_N % pool)) cycle
              print '(4x, a12, a, f9.4, a, f9.4, a, es24.15)', R_N % parameters(k) % name, ' at q = ', &
                   & patches % centre(R_N % member_of(k)), ', width ', patches % widths(R_N % member_of(k)), ', c = ', s(k)
           end do
           if (catch > 0.0_dp) print '(4x, a12, a, f9.4, a, f9.4, a, es24.15)', 'the catch', ' at q = ', catch_at, &
                & ', width ', catch_width, ', c = ', catch
        end select
     end if

     !================================================================!
     ! (e) THE DISSIPATION IDENTIFIED against the teacher, from other
     ! starts, and (f) ITS BOOKS
     !================================================================!

     print '(a)', '(e) the dissipation identified against the teacher        J     max |u - v|'
     call tested(network, s)
     print '(a)', '(f) the books of the dissipation identified, from the training''s start:'
     call booked(network, s)
  end if

  !===================================================================!
  ! (g) THE PERCEPTRON trained against the teacher, under its
  ! admissibility and the bound, then tested and booked
  !===================================================================!

  if (width > 0 .and. trim(unit) == 'potential') then
     call raised()
  else if (width > 0) then
     block
       type(oscillator)             :: perceptron
       type(parameter), allocatable :: weights(:)
       real(dp)       , allocatable :: s_p(:), kappa_member(:), hessian_member(:,:)
       real(dp)                     :: J_member
       integer        , allocatable :: amplitudes(:), units(:,:)
       type(split_law), allocatable :: splits(:)
       select case (trim(unit))
       case ('reference', 'squares')
          perceptron = oscillator(T_P, V_P, reference_perceptron_dissipation(width, squares=trim(unit) == 'squares'), F_P)
       case ('cosh')
          perceptron = oscillator(T_P, V_P, perceptron_dissipation(width), F_P)
       case ('product')
          perceptron = oscillator(T_P, V_P, product_perceptron_dissipation(width), F_P)
       case default
          perceptron = oscillator(T_P, V_P, normalized_perceptron_dissipation(width), F_P)
       end select
       print '(a)', '(g) the units of the perceptron: ' // trim(unit)
       weights    = perceptron % design()
       s_p        = [(weights(k) % value, k = 1, size(weights))]
       ! the amplitudes, declared to an elimination by their numbers
       select type (R => perceptron % dissipation)
       class is (perceptron_dissipation)
          amplitudes = pack([(k, k = 1, size(weights))], [(any(R % amplitudes() == weights(k) % name), k = 1, size(weights))])
          units      = R % units(names_of(perceptron))
       end select
       ! the split law of the dissipation's slot, the sum of the units
       if (trim(split) /= 'none') splits = [split_law(units, amplitudes, &
            & rank=merge(SPLIT_RANK_BY_CHANGE, SPLIT_RANK_BY_PRECISION, trim(split) == 'change'))]
       ! the teacher's member of the units normalized at a reference, and
       ! the hessian there, whose zero rows make Newton's convergence
       ! linear
       if (trim(unit) == 'reference' .or. trim(unit) == 'squares') then
          allocate(kappa_member(size(s_p)), hessian_member(size(s_p), size(s_p)))
          call solved_at(physics, perceptron, merge(mu / 2.0_dp / width, 0.0_dp, [(any(amplitudes == k), k = 1, size(s_p))]), &
               &         horizon, starts(:, 1), instants, J_member, kappa_member, error_max, hessian_member)
          print '(a, 2es12.4)', '(g) at the teacher''s member, J and max |dJ/dw| = ', J_member, maxval(abs(kappa_member))
          print '(a)', '(g) the hessian of J at the teacher''s member:'
          do k = 1, size(s_p)
             print '(8x, a12, *(es12.4))', weights(k) % name, hessian_member(k, :)
          end do
       end if
       call stated(physics, perceptron, s_p, horizon, starts(:, 1), instants, order, .false., radius > 0.0_dp, st, &
            &      admissible=.true.)
       select case (trim(eliminate))
       case ('linear')
          M_h = trainer(st % L_h, linear_elimination(amplitudes), splits)
       case ('nonlinear')
          M_h = trainer(st % L_h, nonlinear_elimination(amplitudes), splits)
       case default
          M_h = trainer(st % L_h, splits=splits)
       end select
       print '(a)', '(g) the split law of the units, its rank by: ' // trim(split)
       if (trim(eliminate) /= 'none') print '(a)', '(g) the elimination of the amplitudes: ' // trim(eliminate)
       call set_verbosity(1)
       call system_clock(clock_start)
       call M_h % minimize(st % L_h, solution, from=st % estimate)
       call system_clock(clock_end)
       call set_verbosity(0)
       s_h = solution % fields(names_of(perceptron))
       s_p = [(s_h % value(1, k), k = 1, size(s_p))]
       J_h = st % J % at(solution)
       print '(a, i0, a, f10.3, a, l2, a, es12.4)', '(g) the perceptron of width ', width, ' trained: ', &
            & (clock_end - clock_start) / clock_rate, ' s, converged', solution % outcome % converged, ', J = ', &
            & J_h % value(1, 1)
       do k = 1, size(s_p)
          print '(8x, a12, es24.15)', weights(k) % name, s_p(k)
       end do
       if (trim(unit) == 'reference' .or. trim(unit) == 'squares') print '(a, es24.15, a, es10.2)', &
            & '(g) mu by twice the sum of the amplitudes = ', 2.0_dp * sum(s_p(amplitudes)), ', less the teacher''s ', &
            & 2.0_dp * sum(s_p(amplitudes)) - mu
       print '(a)', '(g) the perceptron against the teacher                   J     max |u - v|'
       call tested(perceptron, s_p)
       print '(a)', '(g) the books of the perceptron, from the training''s start:'
       call booked(perceptron, s_p)
     end block
  end if

contains

  !===================================================================!
  ! THE TEACHER AND THE LEARNER on [0, final] x W, from the start
  ! (q_0, p_0), the learner's unknown coefficients at s: the
  ! Lagrangian, its discrete image on the instants with the expansion
  ! of the order given, and the fields the densities read. With
  ! pinned, w - s = 0 is paired with kappa; with bounded, |w|^2 - R^2
  ! <= 0 with mu >= 0, R the radius given or the argument's.
  !===================================================================!

  subroutine stated(teacher, learner, s, final, start, instants, order, pinned, bounded, st, bound_radius, along, &
       &            admissible)

    type(oscillator), intent(in)           :: teacher, learner
    real(dp)        , intent(in)           :: s(:), final, start(2)
    integer         , intent(in)           :: instants, order
    logical         , intent(in)           :: pinned, bounded
    type(statement) , intent(out)          :: st
    real(dp)        , intent(in), optional :: bound_radius, along(:)
    logical         , intent(in), optional :: admissible

    type(oscillator)                    :: physics, network
    type(parameter)       , allocatable :: design(:)
    type(continuous_field), allocatable :: laws(:), layers(:)
    type(discrete_manifold)             :: omega_h
    type(chain)                         :: schemes
    type(continuous_field)              :: t, v, rest, length, lacking, excess
    type(continuous_residual)           :: r_u, r_v, r_h, r_ic, pin, bound, admissibility
    real(dp)                     :: largest
    integer                      :: k

    ! [0, final] x W, W the learner's unknown coefficients at s; the
    ! time, the learner u and the teacher v, a motion of time alone
    physics  = teacher
    network  = learner
    design   = network % design(at=s)
    st % omega = continuous_manifold(time=interval(0.0_dp, final), design=design)
    t        = st % omega % coordinate('t')
    st % time = t
    st % u   = st % omega % unknown('u')
    v        = st % omega % unknown('v', [t])
    st % w   = [(st % omega % coordinate(design(k) % name), k = 1, size(design))]
    st % rate = st % u % derivative([t])

    ! each oscillator connected to the manifold, and its residual: one
    ! law, two instances
    call network % connect(on=st % omega)
    call physics % connect(on=st % omega)
    st % metric = physics % metric(st % u)
    r_u = network % residual(st % u)
    r_v = physics % residual(v)
    st % law_u      = network % law(st % u)

    ! the residual of the learner's law on the teacher's motion, the
    ! force its dissipation lacks there: T, V and F are shared, and the
    ! teacher's law holds on its own motion
    st % v          = v
    st % v_rate     = v % derivative([t])
    lacking         = network % dissipation % value(v, st % v_rate)
    excess          = physics % dissipation % value(v, st % v_rate)
    st % residual_v = lacking % partial(st % v_rate) - excess % partial(st % v_rate)
    st % energy     = network % energy(st % u)
    st % supplied   = network % supplied_power(st % u)
    st % dissipated = network % dissipated_power(st % u)
    r_ic = continuous_residual(st % omega % boundary(t, 0.0_dp), [st % u - start(1), st % rate - start(2), &
         &                                                        v - start(1), v % derivative([t]) - start(2)])

    ! the misfit, and each law paired with its multiplier
    st % J        = integral((st % u - v)**2/2.0_dp, over=st % omega % time())
    st % lambda_u = r_u % multiplier('lambda_u')
    st % L        = st % J + st % lambda_u*r_u
    ! the activations of the learner's units, each an unknown with its law
    layers = network % layer(st % u)

    if (size(layers) > 0) then
       r_h    = continuous_residual(st % omega, layers)
       st % L = st % L + r_h % multiplier('lambda_h', row_of=network % dissipation % activation())*r_h
    end if
    st % L        = st % L + r_v % multiplier('lambda_v')*r_v
    st % L        = st % L + r_ic % multiplier('lambda_ic')*r_ic
    if (pinned) then
       pin  = continuous_residual(st % omega % design(), [(st % w(k) - s(k), k = 1, size(s))])
       st % L = st % L + pin % multiplier('kappa')*pin
    else if (present(admissible)) then
       ! the laws that keep the learned slot's property, c(w) <= 0
       if (admissible) then
          laws = network % admissibility()
          if (size(laws) > 0) then
             admissibility = continuous_residual(st % omega % design(), laws, inequality=.true.)
             st % L = st % L + admissibility % multiplier('nu')*admissibility
          end if
       end if
    end if
    if (bounded) then
       largest = radius
       if (present(bound_radius)) largest = bound_radius
       length = st % w(1)*st % w(1)
       do k = 2, size(st % w)
          length = length + st % w(k)*st % w(k)
       end do
       bound  = continuous_residual(st % omega % design(), [length - largest**2], inequality=.true.)
       st % L = st % L + bound % multiplier('mu')*bound
    end if

    ! the instants, the chain of physics/van_der_pol, and the estimate:
    ! both motions at the start's displacement, at rest, the activations
    ! zero there
    ! the expansion along each weight, or along the direction given
    schemes       = chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, instants)], &
         &                from=[(k, k = 1, instants)])
    if (present(along)) then
       omega_h    = st % omega % discretize(time=points(instants), design=expansion(order, along), scheme=schemes)
    else
       omega_h    = st % omega % discretize(time=points(instants), design=expansion(order=order), scheme=schemes)
    end if
    st % L_h      = restriction(st % L, onto=omega_h)
    rest          = continuous_field(st % omega, [start(1), start(1), (0.0_dp, k = 1, size(layers))])
    st % estimate = restriction(rest, onto=omega_h)

  end subroutine stated

  !===================================================================!
  ! THE ROUNDS OF ENRICHMENT of the model against the teacher, from the
  ! coefficients s, until the misfit trained falls below fit of its
  ! first, or no candidate is accepted and no family grows
  !===================================================================!

  subroutine enriched(teacher, model, s, phase)

    type(oscillator)     , intent(in)    :: teacher
    class(basis_model)   , intent(inout) :: model
    real(dp), allocatable, intent(inout) :: s(:)
    character(len=*)     , intent(in)    :: phase

    class(basis_model), allocatable :: trial
    type(oscillator)         :: learner
    type(statement)          :: sts(2)
    type(discrete_lagrangian):: L_hs(2)
    type(discrete_field)     :: estimates(2), solutions(2), J_h, kappa_h, column, s_h
    type(discrete_field)     :: lambda_h, d_h, u_h, rate_h, time_h, stiffness_h, mass_h
    type(discrete_minimizer) :: minimizer
    type(assembly)           :: motions
    type(continuous_field)   :: phi, partial_k, functional
    integer , allocatable    :: family_of(:), member_of(:), marks(:), accepted(:), peaks(:)
    real(dp), allocatable    :: g(:), H(:,:), information(:,:), squared(:), size_of(:), integrated(:), eta(:), &
         &                      scaled(:,:), ratio(:), pair(:), sigma(:), sigma_time(:), sigma_path(:)
    ! at the points of each motion: its time, its state (u, u_t), the
    ! weights of the physics' energy, the adjoint lambda_u, the shares of
    ! the measure, each coordinate's density, and the sensitivity of u
    real(dp), allocatable    :: times(:,:), states(:,:,:), weights(:,:,:), adjoint(:,:), shares(:,:), &
         &                      densities(:,:,:), sensitivity(:,:)
    ! at the steps of each motion: its duration and its length along the
    ! path; a density's mass over each step; the norm of a change of
    ! state; the middle of each step
    real(dp), allocatable    :: durations(:,:), lengths(:,:), mass(:), metric(:,:), midpoint(:,:)
    ! the frontier of each family as the round finds it
    integer , allocatable    :: frontiers(:)
    real(dp)                 :: growth(2), centre(2), width(2), J_pinned, J_trained, J_first, whole, fraction
    integer                  :: round, f, k, i, j, m, c, na, nc, nn, np, point, earned, globals, added, basin(2)
    logical                  :: accepted_here, grew, energetic(2)
    ! where the support is the residual's: the law's residual on the
    ! teacher's motion at the round's start, at its end, and as the last
    ! round predicted it; the teacher's q; the force of each coordinate
    ! there; and the coefficients the round begins and ends at
    real(dp), allocatable    :: r_before(:), r_after(:), r_predicted(:), q_teacher(:), forces(:,:), x_before(:), &
         &                      x_after(:)
    type(discrete_field)     :: residual_h, v_h, f_h
    type(continuous_field)   :: force
    logical                  :: resized, retrain, added_patch

    J_first = -1.0_dp
    resized = .false.
    do round = 1, rounds

       ! a round after a support resized trains its terms again
       retrain = resized
       resized = .false.

       ! Each round evaluates its pool once, and once more where a family
       ! grows, so that the members handed out compete with those that
       ! earned them before any candidate is accepted
       grew = .false.
       evaluation: do
          ! THE CANDIDATES: every member each family hands out that the
          ! model admits and is not yet a term, added at zero
          if (allocated(trial)) deallocate(trial)
          allocate(trial, source=model)
          na    = model % num_terms()
          allocate(family_of(0), member_of(0))
          do f = 1, size(model % pool)
             do k = 1, model % pool(f) % family % num_members()
                if (.not. model % pool(f) % family % offered(k)) cycle
                if (.not. model % admits(k, of=f)) cycle
                if (model % has(k, of=f)) cycle
                call trial % add(k, of=f, value=0.0_dp, unknown=.true.)
                family_of = [family_of, f]
                member_of = [member_of, k]
             end do
          end do
          nc = size(family_of)
          nn = na + nc
          if (nc == 0) then
             print '(a, a, a)', '(d) ', phase, ': no candidate left'
             exit evaluation
          end if
          learner = oscillator(T_P, V_P, trial, F_P)

          ! ONE SOLVE PINNED of order one for each motion: the gradient,
          ! the hessian and its Gauss-Newton block, the size of each member
          ! over the visited states, and the sensitivity density of each
          allocate(g(nn), H(nn, nn), information(nn, nn), squared(nn), integrated(nn), source=0.0_dp)
          J_pinned = 0.0_dp
          do i = 1, scenarios
             call stated(teacher, learner, [s, (0.0_dp, k = 1, nc)], horizon, starts(:, i), instants, 1, .true., &
                  &      .false., sts(i))
             call sts(i) % L_h % minimize(solutions(i), from=sts(i) % estimate)
             J_h      = sts(i) % J % at(solutions(i))
             J_pinned = J_pinned + J_h % value(1, 1)

             ! the motion at its points: its time, its state, the weights
             ! of the physics' energy, the adjoint, the measure's shares
             kappa_h     = solutions(i) % fields(['kappa'])
             lambda_h    = solutions(i) % fields(['lambda_u'])
             u_h         = solutions(i) % fields(['u'])
             rate_h      = sts(i) % rate % at(solutions(i))
             time_h      = sts(i) % time % at(solutions(i))
             stiffness_h = sts(i) % metric(1) % at(solutions(i))
             mass_h      = sts(i) % metric(2) % at(solutions(i))
             np = size(u_h % value, 1)
             if (i == 1) allocate(times(np, scenarios), states(np, 2, scenarios), weights(np, 2, scenarios), &
                  &                adjoint(np, scenarios), shares(np, scenarios), densities(np, nn, scenarios), &
                  &                sensitivity(np, nn))
             times(:, i)      = time_h % value(:, 1)
             states(:, 1, i)  = u_h % value(:, 1)
             states(:, 2, i)  = rate_h % value(:, 1)
             weights(:, 1, i) = stiffness_h % value(:, 1)
             weights(:, 2, i) = mass_h % value(:, 1)
             adjoint(:, i)    = lambda_h % value(:, 1)
             shares(:, i)     = [(solutions(i) % on % measure(point), point = 1, np)]

             ! the sensitivity of u along each coordinate, S = du/dw, and
             ! the Gauss-Newton block, the integral of S_m S_k
             do k = 1, nn
                column = u_h % derivative([sts(i) % w(k)])
                sensitivity(:, k) = column % value(:, 1)
             end do
             do k = 1, nn
                do m = 1, nn
                   information(m, k) = information(m, k) + sum(shares(:, i) * sensitivity(:, m) * sensitivity(:, k))
                end do
             end do

             do k = 1, nn
                g(k)    = g(k) - kappa_h % value(1, k)
                column  = kappa_h % derivative([sts(i) % w(k)])
                H(:, k) = H(:, k) - [(column % value(1, m), m = 1, nn)]

                ! the member over the learner's states, and its square's
                ! integral by the march's own quadrature
                phi = trial % pool(trial % family_of(k)) % family % member(trial % member_of(k), sts(i) % u, sts(i) % rate)
                functional = integral(phi*phi, over=sts(i) % omega % time())
                J_h = functional % at(solutions(i))
                squared(k) = squared(k) + J_h % value(1, 1)

                ! the sensitivity density s = lambda_u dr_u/dw_k at each
                ! point, per unit time; its integral is dJ/dw_k. The
                ! multiplier is stored at the points alone, so the
                ! quadrature is the points' shares of the measure, the
                ! trapezoid of the instants
                partial_k = sts(i) % law_u % partial(sts(i) % w(k))
                d_h       = partial_k % at(solutions(i))
                densities(:, k, i) = adjoint(:, i) * d_h % value(:, 1)
                integrated(k)      = integrated(k) + sum(shares(:, i) * densities(:, k, i))
             end do
          end do
          if (J_first < 0.0_dp) J_first = J_pinned

          ! THE PATH of each motion, step by step (adjoint_enrichment): the
          ! duration of a step, and its length, the norm of the change of
          ! state across it, in the physics' energy where its weights are
          ! positive at every point, else D^-1, D the root mean square of
          ! each component; and the adjoint's backward growth
          allocate(durations(np - 1, scenarios), lengths(np - 1, scenarios), mass(np - 1), metric(np, 2), &
               &   midpoint(np - 1, 2))
          do i = 1, scenarios
             energetic(i) = all(weights(:, :, i) > 0.0_dp)
             if (energetic(i)) then
                metric = weights(:, :, i)
             else
                metric = enrichment % scaling(states(:, :, i), shares(:, i))
             end if
             durations(:, i) = times(2:np, i) - times(1:np-1, i)
             lengths(:, i)   = enrichment % lengths(states(:, :, i), metric)
             growth(i)       = enrichment % backward_rate(times(:, i), adjoint(:, i), shares(:, i))
             print '(a, i0, a, a, a, es11.3, a)', '    motion ', i, ': the path in ', &
                  & trim(merge('the energy of the physics', 'D^-1 of the motion       ', energetic(i))), &
                  & ', the adjoint''s backward growth', growth(i), &
                  & trim(merge(': windows of 1/lambda   ', ': the whole horizon     ', &
                  &            growth(i) > 0.0_dp .and. growth(i) * horizon > 1.0_dp))
          end do

          ! THE SUPPORT FRACTION of each density, the mean over the
          ! motions: along the time and along the path, for comparison,
          ! and along the path in the windows of the adjoint's e-folding
          ! time, the one the blend reads
          allocate(sigma(nn), sigma_time(nn), sigma_path(nn), source=0.0_dp)
          do i = 1, scenarios
             do k = 1, nn
                mass          = durations(:, i) * (abs(densities(1:np-1, k, i)) + abs(densities(2:np, k, i))) / 2.0_dp
                fraction      = enrichment % support_fraction(mass, lengths(:, i), durations(:, i))
                sigma_path(k) = sigma_path(k) + fraction / scenarios
                sigma_time(k) = sigma_time(k) + &
                     &          enrichment % support_fraction(mass, durations(:, i), durations(:, i)) / scenarios
                if (growth(i) > 0.0_dp) fraction = enrichment % support_fraction(mass, lengths(:, i), durations(:, i), &
                     &                                                          window=1.0_dp / growth(i))
                sigma(k) = sigma(k) + fraction / scenarios
             end do
          end do

          ! the size of each member over the learner's states
          size_of = sqrt(squared / (scenarios * horizon))

          ! MARK: the indicator of each candidate, the decrease of J it can
          ! make per unit of its size: max(0, -g) / n where its coefficient
          ! may only grow from zero, |g| / n where it is free
          allocate(eta(nc), source=0.0_dp)
          do c = 1, nc
             if (size_of(na + c) <= 0.0_dp) cycle
             if (signed) then
                eta(c) = max(0.0_dp, -g(na + c)) / size_of(na + c)
             else
                eta(c) = abs(g(na + c)) / size_of(na + c)
             end if
          end do
          marks = enrichment % marked(eta)

          ! GROW: each marked candidate earns the members of one level of
          ! its family, n, the size of the frontier as the round finds it,
          ! so that no member is offered above a level not yet read by an
          ! adjoint. Its family hands out round(sigma n) of them, those of
          ! that level nearest it, as many as the level has left (at the
          ! highest level, none), and the other n - round(sigma n) are piecewise
          ! patches at the peaks of its density along the path, which no
          ! family states yet: each patch's place and width are printed,
          ! the centre of its peak's basin and the spread of the state
          ! under the density there. A round grows once, then evaluates
          ! its pool again.
          if (grew) exit evaluation
          frontiers = [(model % pool(f) % family % frontier(), f = 1, size(model % pool))]
          do m = 1, size(marks)
             c = marks(m)
             k = na + c
             f = family_of(c)
             earned  = model % pool(f) % family % level_size(frontiers(f))
             globals = enrichment % global_terms(sigma(k), earned)
             added  = 0
             if (frontiers(f) <= levels) call model % pool(f) % family % grow(near=member_of(c), by=globals, &
                  &                                                           level=frontiers(f), added=added)
             if (added > 0) grew = .true.
             print '(4x, a, a, i0, a, i0, a, f6.3, a, i0, a, i0, a)', trim(trial % parameters(k) % name), ' earns ', &
                  & earned, ' terms of level ', frontiers(f), ' at sigma', sigma(k), ': ', added, &
                  & ' handed out by its family, ', earned - globals, ' patches'
             if (earned > globals .and. trim(support) == 'none') then
                do i = 1, scenarios
                   mass  = durations(:, i) * (abs(densities(1:np-1, k, i)) + abs(densities(2:np, k, i))) / 2.0_dp
                   midpoint = (states(1:np-1, :, i) + states(2:np, :, i)) / 2.0_dp
                   peaks = enrichment % peaks(mass, lengths(:, i), earned - globals)
                   do j = 1, size(peaks)
                      basin  = enrichment % basin(mass, lengths(:, i), peaks(j))
                      whole  = sum(mass(basin(1):basin(2)))
                      do point = 1, 2
                         centre(point) = sum(mass(basin(1):basin(2)) * midpoint(basin(1):basin(2), point)) / whole
                         width(point)  = sqrt(sum(mass(basin(1):basin(2)) &
                              &                   * (midpoint(basin(1):basin(2), point) - centre(point))**2) / whole)
                      end do
                      print '(8x, a, i0, a, f8.4, a, 2f9.4, a, 2f9.4, a)', 'patch, motion ', i, ': peak at t = ', &
                           & (times(peaks(j), i) + times(peaks(j) + 1, i)) / 2.0_dp, ', (q, p) = (', centre, &
                           & ') +- (', width, ')'
                   end do
                end do
             end if

             ! THE SUPPORT of its density (Section VII.F): one patch,
             ! handed out at the centre of the support; beside it, where
             ! the residual of the learner's law on the teacher's motion
             ! is largest, the force the learner lacks
             if (earned > globals .and. (trim(support) == 'centroid' .or. trim(support) == 'entropy')) then
                block
                  type(local_support)  :: region, centroid, lacking
                  type(discrete_field) :: residual_h, v_h, v_rate_h
                  real(dp)             :: teacher_states(np, 2)
                  integer              :: largest, patch
                  region   = enrichment % support(densities(:, k, 1), states(:, :, 1), shares(:, 1), &
                       &                          tempered=trim(support) == 'entropy')
                  centroid = enrichment % support(densities(:, k, 1), states(:, :, 1), shares(:, 1), tempered=.false.)
                  residual_h = sts(1) % residual_v % at(solutions(1))
                  v_h        = solutions(1) % fields(['v'])
                  v_rate_h   = sts(1) % v_rate % at(solutions(1))
                  teacher_states(:, 1) = v_h % value(:, 1)
                  teacher_states(:, 2) = v_rate_h % value(:, 1)
                  lacking = enrichment % support(residual_h % value(:, 1), teacher_states, shares(:, 1), tempered=.true.)
                  largest = maxloc(abs(residual_h % value(:, 1)), dim=1)
                  patch   = 0
                  select type (patches => model % pool(size(model % pool)) % family)
                  type is (patch_family)
                     call patches % hand_out(at=region % centre(1), member=patch)
                  end select
                  grew = .true.
                  print '(8x, a, f8.3, a, f6.3, a, 2f9.4, a, 2f9.4, a, 2f9.4, a)', 'its support: beta max|g| ', &
                       & region % scaled_beta, ', covering ', region % covered, ' of the motion, centre (q, p) = (', &
                       & region % centre, ') +- (', region % spread, '); at beta zero (', centroid % centre, ')'
                  print '(8x, a, f8.4, a, 2f9.4, a, 2f9.4, a, f8.3)', 'the law''s residual on the teacher''s ' // &
                       & 'motion: largest at t = ', times(largest, 1), ', (q, p) = (', teacher_states(largest, :), &
                       & '); its support''s centre (', lacking % centre, '), beta max|r| ', lacking % scaled_beta
                  if (catch > 0.0_dp) then
                     print '(8x, a, i0, a, f9.4, a, f9.4)', 'patch ', patch, ' handed out at q = ', region % centre(1), &
                          & ', the catch at ', catch_at
                  else
                     print '(8x, a, i0, a, f9.4, a)', 'patch ', patch, ' handed out at q = ', region % centre(1), &
                          & ', no catch in the teacher'
                  end if
                end block
             end if
          end do
          if (.not. grew) exit evaluation
          print '(a)', '    the pool evaluated again'
          deallocate(family_of, member_of, g, H, information, squared, integrated, size_of, eta, sigma, sigma_time, &
               &     sigma_path, times, states, weights, adjoint, shares, densities, sensitivity, durations, lengths, &
               &     mass, metric, midpoint)
       end do evaluation
       if (nc == 0) exit

       ! THE LAW'S RESIDUAL on the teacher's motion, where the support is
       ! the residual's, and the force of each coordinate there: on the
       ! teacher's motion the residual at the coefficients x is
       ! r = F x - R_T,p, linear in x
       x_before = [s, (0.0_dp, k = 1, nc)]
       if (trim(support) == 'residual') then
          residual_h = sts(1) % residual_v % at(solutions(1))
          v_h        = solutions(1) % fields(['v'])
          r_before   = residual_h % value(:, 1)
          q_teacher  = v_h % value(:, 1)
          if (allocated(forces)) deallocate(forces)
          allocate(forces(np, nn))
          do k = 1, nn
             phi   = trial % pool(trial % family_of(k)) % family % member(trial % member_of(k), sts(1) % v, &
                  &                                                    sts(1) % v_rate)
             force = phi % partial(sts(1) % v_rate)
             f_h   = force % at(solutions(1))
             forces(:, k) = f_h % value(:, 1)
          end do
          print '(a, es12.4, a, f9.4, a, f9.4)', '    the law''s residual on the teacher''s motion: largest ', &
               & maxval(abs(r_before)), ' at t = ', times(maxloc(abs(r_before), dim=1), 1), ', q = ', &
               & q_teacher(maxloc(abs(r_before), dim=1))
          if (allocated(r_predicted)) then
             if (size(r_predicted) == size(r_before)) print '(a, es10.2)', '    against the last round''s ' // &
                  & 'prediction, linear in the coefficients: max |r - r predicted| = ', maxval(abs(r_before - r_predicted))
          end if
       end if

       ! SELECT in the scaled coordinates, against the active ones, on
       ! the hessian's Gauss-Newton block (adjoint_enrichment)
       allocate(scaled(nn, nn))
       do k = 1, nn
          do m = 1, nn
             scaled(m, k) = information(m, k) / max(size_of(m) * size_of(k), tiny(1.0_dp))
          end do
       end do
       allocate(ratio(size(marks)), pair(size(marks)))
       accepted = enrichment % selected(scaled, active=[(k, k = 1, na)], marked=na + marks, ratio=ratio, pair=pair)

       ! the round's candidates
       print '(a, a, a, i0, a, es12.4, a, i0, a, i0, a)', '(d) ', phase, ', round ', round, ': J pinned ', J_pinned, &
            & ', ', na, ' terms, ', nc, ' candidates'
       print '(a)', '    candidate     level   dJ/dw (adjoint)   int s dt / dJ/dw   size n     |dJ/dw|/n  ' // &
            & ' sigma t sigma s   sigma    marked  schur      pair       accepted   H/G'
       do c = 1, nc
          k = na + c
          m = findloc(marks, c, dim=1)
          associate (family => model % pool(family_of(c)) % family)
            if (m > 0) then
               print '(4x, a12, i6, es18.8, f17.12, 2es11.3, 3f8.3, a9, 2es11.3, l6, es11.3)', &
                    & trial % parameters(k) % name, family % level(member_of(c)), g(k), &
                    & integrated(k) / merge(g(k), 1.0_dp, g(k) /= 0.0_dp), size_of(k), eta(c), sigma_time(k), &
                    & sigma_path(k), sigma(k), '   yes', ratio(m), pair(m), any(accepted == k), H(k, k) / information(k, k)
            else
               print '(4x, a12, i6, es18.8, f17.12, 2es11.3, 3f8.3)', trial % parameters(k) % name, &
                    & family % level(member_of(c)), g(k), integrated(k) / merge(g(k), 1.0_dp, g(k) /= 0.0_dp), &
                    & size_of(k), eta(c), sigma_time(k), sigma_path(k), sigma(k)
            end if
          end associate
       end do

       ! THE PATH OF ENTRY (adjoint_enrichment): each candidate enters
       ! at its own crossing, in place of the marking's selection, the
       ! addition and the training; the marks above decide only which
       ! families grow
       if (trim(entry) == 'events') then
          block
            type(entry_path)      :: path
            real(dp)              :: J_at
            real(dp), allocatable :: gradient_at(:), hessian_at(:,:), information_at(:,:)
            logical               :: found
            print '(a, a, a, i0, a, es12.4, a, i0, a, i0, a)', '(d) ', phase, ', round ', round, ': J pinned ', J_pinned, &
                 & ', ', na, ' terms, ', nc, ' candidates, the path of entry:'
            print '(8x, a)', 'candidate      -g/n, the level  -g/sqrt(G_kk), the least angle'
            do k = na + 1, nn
               print '(8x, a12, 2es18.6)', trial % parameters(k) % name, -g(k) / max(size_of(k), tiny(1.0_dp)), &
                    & -g(k) / sqrt(max(information(k, k), tiny(1.0_dp)))
            end do
            path = entry_path(enrichment, na, [s, (0.0_dp, k = 1, nc)], size_of, &
                 &            [character(len=32) :: (trial % parameters(k) % name, k = 1, nn)], J_pinned, g, &
                 &            H, information, tolerance)
            allocate(gradient_at(nn), hessian_at(nn, nn), information_at(nn, nn))
            do while (.not. path % done)
               call pointed(teacher, trial, path % x_next, J_at, gradient_at, hessian_at, information_at, found)
               call path % advance(J_at, gradient_at, hessian_at, information_at, found)
            end do
            call rebuilt(model, trial, path % active, path % x, s)
            x_after = path % x
            J_trained     = path % J
            accepted_here = path % entries > 0
            path_solves   = path_solves + path % evaluations
            print '(a, i0, a, i0, a, i0, a, i0, a, i0, a, i0, a, es12.4)', '    the path of entry: ', &
                 & path % evaluations, ' solves, ', path % entries, ' entries, ', path % exits, ' exits, ', &
                 & path % steps, ' steps, ', path % newton_steps, ' Newton steps, ', path % halvings, &
                 & ' halvings, J = ', path % J
            do k = 1, model % num_terms()
               print '(8x, a12, es24.15)', model % parameters(k) % name, s(k)
            end do
          end block
       else

       ! ADD the accepted, at zero, and TRAIN every coefficient
       accepted_here = size(accepted) > 0
       do m = 1, size(accepted)
          c = accepted(m) - na
          call model % add(member_of(c), of=family_of(c), value=0.0_dp, unknown=.true.)
          s = [s, 0.0_dp]
       end do
       J_trained = J_pinned
       if (accepted_here .or. retrain) then
          if (.not. accepted_here) print '(a)', '    a support resized: its terms trained again'
          learner = oscillator(T_P, V_P, model, F_P)
          do i = 1, scenarios
             call stated(teacher, learner, s, horizon, starts(:, i), instants, order, .false., &
                  &      i == 1 .and. radius > 0.0_dp, sts(i), admissible=signed .and. i == 1)
             L_hs(i)      = sts(i) % L_h
             estimates(i) = sts(i) % estimate
          end do
          minimizer = trainer(L_hs(1))
          call set_verbosity(1)
          if (scenarios == 1) then
             call minimizer % minimize(L_hs(1), solutions(1), from=estimates(1))
          else
             motions = assembly(L_hs(1:scenarios))
             call minimizer % minimize(motions, solutions(1:scenarios), from=estimates(1:scenarios))
          end if
          call set_verbosity(0)
          s_h = solutions(1) % fields(names_of(learner))
          s   = [(s_h % value(1, k), k = 1, size(s))]
          J_trained = 0.0_dp
          do i = 1, scenarios
             J_h = sts(i) % J % at(solutions(i))
             J_trained = J_trained + J_h % value(1, 1)
          end do
          print '(a, es12.4, a, l2)', '    trained: J = ', J_trained, ', converged', &
               & solutions(1) % outcome % converged
          do k = 1, model % num_terms()
             print '(8x, a12, es24.15)', model % parameters(k) % name, s(k)
          end do
       end if
       end if

       ! where the support is the residual's: the coefficients the round
       ! ends at and the law's residual there, linear in them; each
       ! patch's support grown or shrunk by its ratio; and, once the
       ! global basis is exhausted, a patch at the residual's peak
       added_patch = .false.
       if (trim(support) == 'residual') then
          if (trim(entry) /= 'events') then
             x_after = [s(1:na), (0.0_dp, k = 1, nc)]
             do m = 1, size(accepted)
                x_after(accepted(m)) = s(na + m)
             end do
          end if
          r_after = r_before + matmul(forces, x_after - x_before)
          if (trim(support_size) == 'ratio' .and. (accepted_here .or. retrain)) then
             call supported(model, trial, forces, r_before, x_before, x_after, q_teacher, shares(:, 1), resized)
          end if
          if (.not. accepted_here .and. .not. grew .and. .not. resized) then
             call patched(model, r_after, q_teacher, durations(:, 1), lengths(:, 1), added_patch)
          end if
          if (resized) then
             if (allocated(r_predicted)) deallocate(r_predicted)
          else
             r_predicted = r_after
          end if
       end if

       deallocate(family_of, member_of, g, H, information, squared, integrated, size_of, eta, sigma, sigma_time, &
            &     sigma_path, times, states, weights, adjoint, shares, densities, sensitivity, durations, lengths, &
            &     mass, metric, midpoint, scaled, ratio, pair)
       if (J_trained <= fit * J_first) then
          print '(a, a, a, es10.2, a)', '(d) ', phase, ': J trained below ', fit, ' of its first'
          exit
       end if
       if (.not. accepted_here .and. .not. grew .and. .not. resized .and. .not. added_patch) then
          print '(a, a, a)', '(d) ', phase, ': no candidate accepted and no family grown'
          exit
       end if
    end do

  end subroutine enriched

  !===================================================================!
  ! ONE POINT OF A PATH OF ENTRY: the trial at the coefficients x,
  ! pinned there, of order one, summed over the motions: J, its
  ! gradient g = -kappa from the pin's multiplier, its reduced hessian
  ! H = -dkappa/dw, and the hessian's Gauss-Newton block, the integral
  ! of (du/dw_m)(du/dw_k) by the shares of the measure; or that a march
  ! does not converge there
  !===================================================================!

  subroutine pointed(teacher, trial, x, J_value, gradient, hessian, information, found)

    type(oscillator)  , intent(in)  :: teacher
    class(basis_model), intent(in)  :: trial
    real(dp)          , intent(in)  :: x(:)
    real(dp)          , intent(out) :: J_value, gradient(:), hessian(:,:), information(:,:)
    logical           , intent(out) :: found

    type(statement)          :: st_p
    type(oscillator)         :: learner
    type(discrete_field)     :: point_found, J_h, kappa_h, u_h, column
    real(dp), allocatable    :: sensitivity(:,:), shares(:)
    integer                  :: i, k, m, np, point

    J_value     = 0.0_dp
    gradient    = 0.0_dp
    hessian     = 0.0_dp
    information = 0.0_dp
    learner = oscillator(T_P, V_P, trial, F_P)
    do i = 1, scenarios

       ! the motion from the i-th start, pinned at x
       call stated(teacher, learner, x, horizon, starts(:, i), instants, 1, .true., .false., st_p)
       call st_p % L_h % minimize(point_found, from=st_p % estimate)
       found = point_found % outcome % converged
       if (.not. found) then
          J_value = huge(1.0_dp)
          return
       end if
       J_h     = st_p % J % at(point_found)
       J_value = J_value + J_h % value(1, 1)

       ! the gradient and the hessian from the pin's multiplier, and
       ! the sensitivity of the motion along each coordinate
       kappa_h = point_found % fields(['kappa'])
       u_h     = point_found % fields(['u'])
       np      = size(u_h % value, 1)
       shares  = [(point_found % on % measure(point), point = 1, np)]
       if (allocated(sensitivity)) deallocate(sensitivity)
       allocate(sensitivity(np, size(x)))
       do k = 1, size(x)
          gradient(k)       = gradient(k) - kappa_h % value(1, k)
          column            = kappa_h % derivative([st_p % w(k)])
          hessian(:, k)     = hessian(:, k) - [(column % value(1, m), m = 1, size(x))]
          column            = u_h % derivative([st_p % w(k)])
          sensitivity(:, k) = column % value(:, 1)
       end do

       ! the Gauss-Newton block, the integral of S_m S_k
       do k = 1, size(x)
          do m = 1, size(x)
             information(m, k) = information(m, k) + sum(shares * sensitivity(:, m) * sensitivity(:, k))
          end do
       end do
    end do

  end subroutine pointed

  !===================================================================!
  ! Rebuilds the model's terms from the coordinates of the trial active
  ! at the end of a path, each at its coefficient there, and returns
  ! the coefficients
  !===================================================================!

  subroutine rebuilt(model, trial, active, x, s)

    class(basis_model)   , intent(inout) :: model
    class(basis_model)   , intent(in)    :: trial
    logical              , intent(in)    :: active(:)
    real(dp)             , intent(in)    :: x(:)
    real(dp), allocatable, intent(out)   :: s(:)

    integer :: k

    deallocate(model % parameters, model % unknown, model % family_of, model % member_of)
    allocate(model % parameters(0), model % unknown(0), model % family_of(0), model % member_of(0), s(0))
    do k = 1, size(x)
       if (.not. active(k)) cycle
       call model % add(trial % member_of(k), of=trial % family_of(k), value=max(0.0_dp, x(k)), unknown=.true.)
       s = [s, max(0.0_dp, x(k))]
    end do

  end subroutine rebuilt

  !===================================================================!
  ! THE PATCH AT THE PEAK OF THE LAW'S RESIDUAL on the teacher's motion:
  ! where no patch's support covers the peak, one patch handed out at
  ! the centre in q of the residual's basin about it, of the width
  ! support_width, or else the residual's spread in q over that basin
  !===================================================================!

  subroutine patched(model, residual, q, durations, lengths, added)

    class(basis_model), intent(inout) :: model
    real(dp)          , intent(in)    :: residual(:), q(:), durations(:), lengths(:)
    logical           , intent(out)   :: added

    real(dp), allocatable :: mass(:), middle(:)
    integer , allocatable :: peaks(:)
    real(dp)              :: centre, spread, whole, given
    integer               :: basin(2), member, k, np

    ! the residual's mass over each step, its largest peak and its basin
    added = .false.
    np     = size(residual)
    mass   = durations * (abs(residual(1:np - 1)) + abs(residual(2:np))) / 2.0_dp
    middle = (q(1:np - 1) + q(2:np)) / 2.0_dp
    peaks  = enrichment % peaks(mass, lengths, 1)
    if (size(peaks) == 0) return
    basin  = enrichment % basin(mass, lengths, peaks(1))
    whole  = sum(mass(basin(1):basin(2)))
    if (whole <= 0.0_dp) return
    centre = sum(mass(basin(1):basin(2)) * middle(basin(1):basin(2))) / whole
    spread = sqrt(sum(mass(basin(1):basin(2)) * (middle(basin(1):basin(2)) - centre)**2) / whole)
    given  = merge(support_width, spread, support_width > 0.0_dp)
    if (given <= 0.0_dp) given = max(abs(q(peaks(1) + 1) - q(peaks(1))), epsilon(1.0_dp))

    ! a peak inside a patch's support is that patch's
    select type (patches => model % pool(size(model % pool)) % family)
    type is (patch_family)
       do k = 1, patches % num_members()
          if (abs(middle(peaks(1)) - patches % centre(k)) <= patches % widths(k)) then
             print '(8x, a, f9.4, a, i0, a, f9.4, a, f9.4, a)', 'the peak of the law''s residual at q = ', &
                  & middle(peaks(1)), ' lies in the support of patch ', k, ' (', patches % centre(k), ' +- ', &
                  & patches % widths(k), '): none handed out'
             return
          end if
       end do
       call patches % hand_out(at=centre, member=member, width=given)
       added = .true.
       print '(a, i0, a, f9.4, a, f9.4, a, f9.4, a, f9.4, a, f6.3, a)', '(d) the global basis exhausted: patch ', &
            & member, ' handed out at the peak of the law''s residual, q = ', centre, ', width ', given, &
            & ' (the basin''s spread ', spread, '), the speed ', patches % speed, ' (the teacher''s, ', catch_speed, ')'
    end select

  end subroutine patched

  !===================================================================!
  ! THE SUPPORT OF EACH PATCH grown or shrunk, as the trust radius of a
  ! design's step by doubling: for each patch term at the coefficients
  ! the round ends at, inside its support, chi its bump on the teacher's
  ! q, the reduction of the law's residual its model predicted, the
  ! patch alone at its least-squares coefficient on the residual r the
  ! round began at,
  !
  !    predicted = (sum m chi r f)^2 / sum m chi f^2,   f its force,
  !
  ! and the reduction the round achieved, all its coefficients changed,
  !
  !    actual = sum m chi (r^2 - r_after^2),   r_after = r + F (x_after - x),
  !
  ! r linear in the coefficients on the teacher's motion. Their ratio
  ! refuses the support below a tenth, which halves it, and grows it at
  ! three quarters or more, to at least twice the extent of the patch's
  ! own correction, the spread in q about its centre of the reduction
  ! its change made; a width at most the spread of the teacher's q over
  ! the motion, the scale of a global term
  !===================================================================!

  subroutine supported(model, trial, forces, residual, before, after, q, shares, resized)

    class(basis_model), intent(inout) :: model
    class(basis_model), intent(in)    :: trial
    real(dp)          , intent(in)    :: forces(:,:), residual(:), before(:), after(:), q(:), shares(:)
    logical           , intent(out)   :: resized

    real(dp), allocatable :: chi(:), r_after(:), reduction(:)
    real(dp)              :: predicted, actual, ratio, extent, width, grown, largest, mean, along, overlap
    character(len=40)     :: note
    integer               :: k, j

    resized = .false.
    r_after = residual + matmul(forces, after - before)
    mean    = sum(shares * q) / sum(shares)
    largest = sqrt(sum(shares * (q - mean)**2) / sum(shares))
    do k = 1, size(after)
       if (after(k) <= 0.0_dp) cycle
       j = trial % member_of(k)
       select type (patches => model % pool(trial % family_of(k)) % family)
       type is (patch_family)

          ! the reduction inside the support, predicted and actual
          width   = patches % widths(j)
          chi     = exp(-((q - patches % centre(j))**2) / (2.0_dp * width**2))
          along   = sum(shares * chi * forces(:, k)**2)
          overlap = sum(shares * chi * residual * forces(:, k))
          if (along <= 0.0_dp .or. overlap >= 0.0_dp) then
             print '(8x, a, i0, a)', 'the support of patch ', j, ': no reduction predicted inside it, unchanged'
             cycle
          end if
          predicted = overlap**2 / along
          actual    = sum(shares * chi * (residual**2 - r_after**2))
          ratio     = actual / predicted

          ! the extent of the patch's own correction
          reduction = max(0.0_dp, residual**2 - (residual + (after(k) - before(k)) * forces(:, k))**2)
          extent    = 0.0_dp
          if (sum(shares * reduction) > 0.0_dp) then
             extent = sqrt(sum(shares * reduction * (q - patches % centre(j))**2) / sum(shares * reduction))
          end if

          ! refused below a tenth, grown at three quarters
          grown = width
          if (ratio < 0.1_dp) then
             grown = width / 2.0_dp
          else if (ratio >= 0.75_dp) then
             grown = max(width, 2.0_dp * extent)
          end if
          grown = min(grown, largest)
          note  = ''
          if (grown >= largest) note = ' (at the spread of the teacher''s q)'
          print '(8x, a, i0, a, f9.4, a, f9.4, a, f9.4, a, es11.3, a, es11.3, a, f8.4, a, f9.4, a)', &
               & 'the support of patch ', j, ' at q = ', patches % centre(j), ': width ', width, ' -> ', grown, &
               & ', predicted ', predicted, ', actual ', actual, ', ratio ', ratio, ', extent ', extent, trim(note)
          if (grown /= width) then
             call patches % resize(j, to=grown)
             resized = .true.
          end if
       end select
    end do

  end subroutine supported

  !===================================================================!
  ! THE UNITS OF UNKNOWN POTENTIAL TRAINED, the degree of their P_k
  ! raised from zero, each from the weights the one before it found with
  ! a zero coefficient more, until the misfit is below what the instants
  ! leave in the motion itself (distance_left), or a degree does not
  ! lower it. A degree whose iteration does not meet its conditions is
  ! left, and the weights are those of the degree before it; then tested
  ! and booked
  !===================================================================!

  subroutine raised()

    type(oscillator)             :: perceptron
    type(statement)              :: st_r
    type(discrete_minimizer)     :: M_r
    type(discrete_field)         :: found, J_found, s_found
    type(parameter), allocatable :: weights(:)
    real(dp)       , allocatable :: w(:,:), s(:), s_before(:)
    type(oscillator)             :: before
    real(dp)                     :: J_value, J_before, J_instants
    integer                      :: p, k

    print '(a)', '(g) the units of the perceptron: of unknown potential, psi'''' = P**2'

    perceptron = oscillator(T_P, V_P, potential_perceptron_dissipation(width), F_P)
    J_before   = huge(1.0_dp)
    p          = 0

    do

       ! the training at degree p, from the weights the degree before
       ! found
       weights = perceptron % design()
       s       = [(weights(k) % value, k = 1, size(weights))]

       call stated(physics, perceptron, s, horizon, starts(:, 1), instants, order, .false., radius > 0.0_dp, st_r)

       M_r = trainer(st_r % L_h)

       call set_verbosity(1)
       call system_clock(clock_start)
       call M_r % minimize(st_r % L_h, found, from=st_r % estimate)
       call system_clock(clock_end)
       call set_verbosity(0)

       ! the weights found, the misfit, and the misfit the instants leave
       s_found    = found % fields(names_of(perceptron))
       s          = [(s_found % value(1, k), k = 1, size(s))]
       J_found    = st_r % J % at(found)
       J_value    = J_found % value(1, 1)
       J_instants = distance_left(perceptron, s, found % fields(['u']))

       print '(a, i0, a, i0, a, f10.3, a, l2, a, es12.4, a, es12.4)', '(g) width ', width, ', P of degree ', p, ' trained: ', &
            & (clock_end - clock_start) / clock_rate, ' s, converged', found % outcome % converged, ', J = ', J_value, &
            & ', the instants leave ', J_instants
       do k = 1, size(s)
          print '(8x, a12, es24.15)', weights(k) % name, s(k)
       end do

       ! a degree that does not converge or does not lower the misfit is
       ! left
       if (.not. found % outcome % converged .or. J_value >= J_before) then
          if (.not. allocated(s_before)) error stop 'van_der_pol_neural: the first degree of the units did not converge'
          print '(a, i0, a, i0)', '(g) the degree ', p, ' is left; the weights are those of degree ', p - 1
          perceptron = before
          s          = s_before
          exit
       end if

       ! a misfit at the one the instants leave is the end
       if (J_value <= J_instants) exit

       ! the next degree, from these weights with a zero coefficient more
       J_before = J_value
       before   = perceptron
       s_before = s

       w = reshape(s, [p + 2, width])
       p = p + 1
       w = reshape([([w(:, k), 0.0_dp], k = 1, width)], [p + 2, width])

       perceptron = oscillator(T_P, V_P, potential_perceptron_dissipation(weights=w), F_P)

    end do

    print '(a)', '(g) the perceptron against the teacher                   J     max |u - v|'
    call tested(perceptron, s)

    print '(a)', '(g) the books of the perceptron, from the training''s start:'
    call booked(perceptron, s)

  end subroutine raised

  !===================================================================!
  ! Returns half the squared distance over the interval between the
  ! learner's motion on the training's instants and its motion on twice
  ! their steps' number, by the trapezoid rule: the misfit that the
  ! instants leave between two motions of one law
  !===================================================================!

  real(dp) function distance_left(learner, s, u_h) result(left)

    type(oscillator)    , intent(in) :: learner
    real(dp)            , intent(in) :: s(:)
    type(discrete_field), intent(in) :: u_h

    type(statement)      :: st_f
    type(discrete_field) :: found, u_f
    real(dp)             :: gap(instants)
    integer              :: k

    ! the motion on twice the steps
    call stated(physics, learner, s, horizon, starts(:, 1), 2*(instants - 1) + 1, 0, .true., .false., st_f)
    call st_f % L_h % minimize(found, from=st_f % estimate)

    ! the gap at the training's instants, by the trapezoid rule
    u_f  = found % fields(['u'])
    gap  = [(u_f % value(2*k - 1, 1) - u_h % value(k, 1), k = 1, instants)]**2 / 2.0_dp
    left = horizon / real(instants - 1, dp) * (sum(gap) - (gap(1) + gap(instants)) / 2.0_dp)

  end function distance_left

  !===================================================================!
  ! Returns the design minimizer of the training: Newton's method on
  ! the state, the design iteration of the order of the expansion
  !===================================================================!

  function trainer(L_h, eliminating, splits) result(M)

    type(discrete_lagrangian) , intent(in)           :: L_h
    class(unknown_elimination), intent(in), optional :: eliminating
    type(split_law)           , intent(in), optional :: splits(:)
    type(discrete_minimizer)                         :: M

    M = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
         &                 design_iterations=most, design_tolerance=tolerance, &
         &                 design_convexity=merge(CONVEXITY_ALONG_LAWS, CONVEXITY_BY_SHIFT, trim(convexity) == 'laws'), &
         &                 design_trust=merge(TRUST_BY_CURVATURE, TRUST_BY_DOUBLING, trim(trust) == 'curvature'), &
         &                 design_elimination=eliminating, design_splits=splits)

  end function trainer

  !===================================================================!
  ! Returns the names of the unknown coefficients of an oscillator
  !===================================================================!

  function names_of(model) result(names)

    type(oscillator), intent(in)   :: model
    character(len=32), allocatable :: names(:)

    type(parameter), allocatable :: design(:)
    integer                      :: k

    design = model % design()
    names  = [character(len=32) :: (design(k) % name, k = 1, size(design))]

  end function names_of

  !===================================================================!
  ! THE LEARNER AT THE COEFFICIENTS s, pinned there, of order zero: J,
  ! kappa = -dJ/dw, and the largest |u - v| at the instants; of order
  ! one where the hessian is asked, H = -dkappa/dw
  !===================================================================!

  subroutine solved_at(teacher, learner, s, final, start, instants, J_value, kappa, error_max, hessian, solved)

    type(oscillator), intent(in)            :: teacher, learner
    real(dp)        , intent(in)            :: s(:), final, start(2)
    integer         , intent(in)            :: instants
    real(dp)        , intent(out)           :: J_value, kappa(:), error_max
    real(dp)        , intent(out), optional :: hessian(:,:)
    logical         , intent(out), optional :: solved

    type(statement)          :: st_s
    type(discrete_field)     :: found, J_found, kappa_found, u_h, v_h, column
    integer                  :: k, i

    call stated(teacher, learner, s, final, start, instants, merge(1, 0, present(hessian)), .true., .false., st_s)
    call st_s % L_h % minimize(found, from=st_s % estimate)
    if (present(solved)) then
       ! a motion whose march does not converge is reported, not stopped on
       solved = found % outcome % converged
       if (.not. solved) then
          J_value   = huge(1.0_dp)
          kappa     = 0.0_dp
          error_max = huge(1.0_dp)
          return
       end if
    end if
    J_found     = st_s % J % at(found)
    J_value     = J_found % value(1, 1)
    kappa_found = found % fields(['kappa'])
    do k = 1, size(kappa)
       kappa(k) = kappa_found % value(1, k)
    end do
    if (present(hessian)) then
       do k = 1, size(kappa)
          column = kappa_found % derivative([st_s % w(k)])
          do i = 1, size(kappa)
             hessian(i, k) = -column % value(1, i)
          end do
       end do
    end if
    u_h = found % fields(['u'])
    v_h = found % fields(['v'])
    error_max = 0.0_dp
    do k = 1, instants
       error_max = max(error_max, abs(u_h % value(k, 1) - v_h % value(k, 1)))
    end do

  end subroutine solved_at

  !===================================================================!
  ! THE LEARNER TESTED at the coefficients s against the teacher, from
  ! other starts, on other instants and a longer interval: J and the
  ! largest |u - v| of each, or that the learner's march does not
  ! converge there
  !===================================================================!

  subroutine tested(learner, s)

    type(oscillator), intent(in) :: learner
    real(dp)        , intent(in) :: s(:)

    character(len=40)     :: names(5)
    real(dp)              :: cases(4, 5), J_value, largest
    real(dp), allocatable :: kappa(:)
    integer               :: i
    logical               :: solved

    names = [character(len=40) :: 'from (2, 0), the training instants', 'from (2, 0), four times the instants', &
         &   'from (0.5, 0)', 'from (-1, 1.5)', 'from (2, 0), three times the interval']
    cases(:, 1) = [2.0_dp, 0.0_dp, horizon, real(instants, dp)]
    cases(:, 2) = [2.0_dp, 0.0_dp, horizon, real(4*(instants - 1) + 1, dp)]
    cases(:, 3) = [0.5_dp, 0.0_dp, horizon, real(instants, dp)]
    cases(:, 4) = [-1.0_dp, 1.5_dp, horizon, real(instants, dp)]
    cases(:, 5) = [2.0_dp, 0.0_dp, 3.0_dp*horizon, real(3*(instants - 1) + 1, dp)]
    allocate(kappa(size(s)))
    do i = 1, size(cases, 2)
       call solved_at(physics, learner, s, cases(3, i), cases(1:2, i), nint(cases(4, i)), J_value, kappa, largest, &
            &         solved=solved)
       if (solved) then
          print '(a40, 2es14.5)', names(i), J_value, largest
       else
          print '(a40, a)', names(i), '    the learner''s march does not converge'
       end if
    end do

  end subroutine tested

  !===================================================================!
  ! THE BOOKS of the learner at the coefficients s, from the training's
  ! start: along its motion, the least power its dissipation removes at
  ! an instant, never negative where the slot's property holds; and its
  ! energy less its first value against the work of its source less its
  ! dissipation, by the trapezoid rule over the instants, which differ
  ! by the error of the march and of the rule
  !===================================================================!

  subroutine booked(learner, s)

    type(oscillator), intent(in) :: learner
    real(dp)        , intent(in) :: s(:)

    type(statement)          :: st_b
    type(discrete_field)     :: found, time_h, energy_h, supplied_h, dissipated_h, u_h, rate_h
    real(dp), allocatable    :: times(:), net(:)
    real(dp)                 :: work
    integer                  :: np

    call stated(physics, learner, s, horizon, starts(:, 1), instants, 0, .true., .false., st_b)
    call st_b % L_h % minimize(found, from=st_b % estimate)
    time_h       = st_b % time % at(found)
    energy_h     = st_b % energy % at(found)
    supplied_h   = st_b % supplied % at(found)
    dissipated_h = st_b % dissipated % at(found)
    u_h          = found % fields(['u'])
    rate_h       = st_b % rate % at(found)
    np    = size(time_h % value, 1)
    times = time_h % value(:, 1)
    net   = supplied_h % value(:, 1) - dissipated_h % value(:, 1)
    work  = sum((times(2:np) - times(1:np-1)) * (net(2:np) + net(1:np-1))) / 2.0_dp
    print '(a, es14.5)', '    the least power dissipated at an instant          ', minval(dissipated_h % value(:, 1))
    print '(a, es14.5)', '    E(T) - E(0)                                       ', &
         & energy_h % value(np, 1) - energy_h % value(1, 1)
    print '(a, es14.5)', '    the work of the source less the dissipation       ', work
    print '(a, es14.5)', '    the difference                                    ', &
         & energy_h % value(np, 1) - energy_h % value(1, 1) - work
    print '(a, 2es14.5)', '    the largest |u| and |u_t|                         ', maxval(abs(u_h % value(:, 1))), &
         & maxval(abs(rate_h % value(:, 1)))

  end subroutine booked

  !===================================================================!
  ! Reads the arguments, each key=value
  !===================================================================!

  subroutine read_arguments()

    character(len=32) :: item, key, value
    integer           :: a, at

    do a = 1, command_argument_count()
       call get_command_argument(a, item)
       at = index(item, '=')
       if (at < 2) error stop 'van_der_pol_neural: each argument is key=value'
       key   = item(1:at - 1)
       value = item(at + 1:)
       select case (trim(key))
       case ('closure')   ; closure  = value
       case ('width')     ; read(value, *) width
       case ('families')  ; families = value
       case ('degree')    ; read(value, *) degree
       case ('levels')    ; read(value, *) levels
       case ('rounds')    ; read(value, *) rounds
       case ('bulk')      ; read(value, *) bulk
       case ('distinct')  ; read(value, *) distinct
       case ('fit')       ; read(value, *) fit
       case ('instants')  ; read(value, *) instants
       case ('horizon')   ; read(value, *) horizon
       case ('order')     ; read(value, *) order
       case ('iterations'); read(value, *) most
       case ('tolerance') ; read(value, *) tolerance
       case ('radius')    ; read(value, *) radius
       case ('convexity') ; convexity = value
       case ('trust')     ; trust = value
       case ('scenarios') ; read(value, *) scenarios
       case ('delta')     ; read(value, *) delta
       case ('check')     ; check  = trim(value) == '1'
       case ('anchor')    ; anchor = trim(value) == '1'
       case ('adapt')     ; adapt  = trim(value) == '1'
       case ('catch')      ; read(value, *) catch
       case ('catch_at')   ; read(value, *) catch_at
       case ('catch_width'); read(value, *) catch_width
       case ('catch_speed'); read(value, *) catch_speed
       case ('support')    ; support = value
       case ('patch_at')   ; read(value, *) patch_at
       case ('entry')      ; entry = value
       case ('unit')
          unit = value
       case ('elimination')
          eliminate = value
       case ('split')
          split = value
       case ('support_width'); read(value, *) support_width
       case ('support_size') ; support_size = value
       case default
          error stop 'van_der_pol_neural: an argument not known: ' // trim(key)
       end select
    end do
    if (scenarios < 1 .or. scenarios > 2) error stop 'van_der_pol_neural: scenarios=1 or scenarios=2'
    if (degree < 1 .or. levels < degree) error stop 'van_der_pol_neural: 1 <= degree <= levels'
    if (trim(closure) /= 'cone' .and. trim(closure) /= 'unsigned' .and. trim(closure) /= 'free') then
       error stop 'van_der_pol_neural: closure=cone, closure=unsigned or closure=free'
    end if
    if (trim(closure) /= 'free' .and. degree < 2) then
       error stop 'van_der_pol_neural: the members of the cone start at degree two'
    end if
    if (width < 0) error stop 'van_der_pol_neural: width=0 or more'
    if (trim(unit) /= 'normalized' .and. trim(unit) /= 'cosh' .and. trim(unit) /= 'product' &
         & .and. trim(unit) /= 'reference' .and. trim(unit) /= 'squares' .and. trim(unit) /= 'potential') then
       error stop 'van_der_pol_neural: unit=squares, reference, normalized, cosh, product or potential'
    end if
    if (trim(eliminate) /= 'none' .and. trim(eliminate) /= 'linear' .and. trim(eliminate) /= 'nonlinear') then
       error stop 'van_der_pol_neural: elimination=none, elimination=linear or elimination=nonlinear'
    end if
    if (len_trim(split) == 0) split = merge('change', 'none  ', trim(unit) == 'squares' .or. trim(unit) == 'reference' &
         & .or. trim(unit) == 'product')
    if (trim(split) /= 'change' .and. trim(split) /= 'precision' .and. trim(split) /= 'none') then
       error stop 'van_der_pol_neural: split=change, split=precision or split=none'
    end if
    if (catch < 0.0_dp) error stop 'van_der_pol_neural: catch=0 or more, the coefficient of a dissipation'
    if (catch_width <= 0.0_dp .or. catch_speed <= 0.0_dp) then
       error stop 'van_der_pol_neural: catch_width and catch_speed positive'
    end if
    if (trim(support) /= 'none' .and. trim(support) /= 'centroid' .and. trim(support) /= 'entropy' &
         & .and. trim(support) /= 'residual') then
       error stop 'van_der_pol_neural: support=none, support=centroid, support=entropy or support=residual'
    end if
    if (trim(support_size) /= 'fixed' .and. trim(support_size) /= 'ratio') then
       error stop 'van_der_pol_neural: support_size=fixed or support_size=ratio'
    end if
    if (support_width < 0.0_dp) error stop 'van_der_pol_neural: support_width not negative'
    if (trim(entry) /= 'bulk' .and. trim(entry) /= 'events') error stop 'van_der_pol_neural: entry=bulk or entry=events'
    if (trim(entry) == 'events' .and. trim(closure) /= 'cone') then
       error stop 'van_der_pol_neural: the path of entry keeps the cone, entry=events with closure=cone'
    end if

  end subroutine read_arguments

end program van_der_pol_neural
