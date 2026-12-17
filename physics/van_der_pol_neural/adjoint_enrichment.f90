!=====================================================================!
! THE ENRICHMENT OF A BASIS BY THE ADJOINT
!
! One round of the selection loop reads one solve, pinned at the
! current coefficients with every candidate pinned at zero and expanded
! to order one in the design:
!
!      g_k  = -kappa_k   dJ/dw_k of every coordinate, active and
!                        candidate, from one adjoint: the dual-weighted
!                        residual
!      G_ik              the Gauss-Newton block of the hessian, the
!                        integral of (du/dw_i)(du/dw_k)
!
! with the size of each member over the states the motion visits,
!
!      n_k = ( integral over [0, T] of phi_k^2 dt / T )^(1/2),
!
! by the quadrature of the march itself. The decisions of the round are
! stated here, on those numbers alone:
!
!   mark     The indicator of a candidate is the gradient of its
!            coefficient once its member is scaled to size one,
!            eta_k = |g_k| / n_k: with phi = n phi~ and w~ = n w,
!            dJ/dw~ = g / n. A large polynomial thus does not outrank
!            a wave by its size alone. Doerfler's bulk marks the fewest
!            candidates whose eta^2 sum to theta of the whole.
!
!   select   The Gauss-Newton block is read in the scaled coordinates,
!            G~_ik = G_ik / (n_i n_k): the information of the data, and
!            the exact hessian at a perfect fit. Away from the fit the
!            exact hessian adds the misfit times the curvature of the
!            motion, (u - v) d2u/dw2, which tells nothing of what the
!            data distinguish and can make a direction they distinguish
!            read as negative. A marked candidate is accepted where it
!            adds a direction the data distinguish: its Schur complement
!            against the coordinates accepted before it, relative to its
!            own curvature,
!
!               (G~_cc - G~_cA G~_AA^-1 G~_Ac) / G~_cc  >=  tau.
!
!            Two candidates that are near duplicates, whose 2 x 2 block
!            has a least eigenvalue, the curvature along w_i - w_j,
!            small against its largest, fail this test for the second
!            of them: the Schur complement of j against i alone is
!            G~_jj (1 - C_ij^2), C_ij their correlation.
!
!   grow     The sensitivity density of a candidate, s(t) the integrand
!            of g, is read along the path of the state rather than along
!            the time, so that a motion that crawls and then snaps does
!            not read as concentrated where it crawls. On each step k of
!            the march its mass is the quadrature of |s| over the step,
!            p_k that mass over the whole, and its length the norm of
!            the change of state across it, ds_k = |D^-1 dx_k|, D the
!            root mean square of each component of the state over the
!            motion, or the energy's norm where the physics states one:
!
!               H = - sum_k p_k log(p_k / ds_k),   S = sum_k ds_k,
!               sigma = exp(H) / S,
!
!            in [0, 1], one for a density uniform along the path. A step
!            of no length that bears mass is a rest point bearing
!            sensitivity at one state: a point mass, so that H is minus
!            infinity and sigma zero, a local candidate. No floor and no
!            tolerance enter.
!
!            The window. Where the adjoint grows backward, at a rate
!            lambda > 0 fitted to log |a(t)|, a the adjoint's state
!            (lambda_u, its rate) each scaled by its root mean square,
!            sigma is the mean of its values over the windows of length
!            1/lambda, the e-folding time, that slide along the motion.
!            Where lambda is not positive the window is the whole
!            horizon. The density itself is never smoothed, since the
!            patches are placed at its peaks. The adjoint fitted is the
!            one the misfit forces, zero at the end of the horizon, so
!            its slope carries that forcing and that end as well as the
!            growth of the motion: on Van der Pol it reads positive even
!            where the learner is neutral, which the expectation of a
!            whole-horizon window for a limit cycle does not foresee.
!
!            The blend. A marked candidate earns the members of one level
!            of its family, n, the frontier as the round finds it, so
!            that every member handed out has been read by an adjoint
!            before the level above it is offered. Of them round(sigma n)
!            grow its global family, the members of that level nearest
!            it, as many as the level has left, and the
!            other n - round(sigma n) are piecewise patches at the peaks
!            of its density along the path, each as wide as the spread
!            of its peak. Sigma near one gives every term to the global
!            family, near zero every term to patches, and a small change
!            of sigma moves at most one term: no threshold flips the
!            decision.
!
!   support  Where a candidate earns patches, the support of its density
!            gives the centre of one (Section VII.F of the closure
!            paper): the weights pi_i of the points of the motion that
!            maximize their entropy relative to the shares m_i of the
!            measure, under two laws, their sum one and the expected
!            density at its level gbar,
!
!               pi_i = m_i exp(beta |g_i|) / sum_j m_j exp(beta |g_j|),
!
!            beta the multiplier of the level, and the centre the state
!            under the weights, x_c = sum pi_i x_i, with its spread. The
!            paper leaves gbar open. Here it is the expected density
!            under the density's own measure, sum m |g|^2 / sum m |g|,
!            so that beta is zero for a uniform density and grows as it
!            concentrates, and no unit of g enters. Without the support,
!            beta is zero and the centre is the motion's centroid. The
!            density is read at the round's solve, so that the centre is
!            fixed within the round: the adjoint does not move it with
!            the design.
!
!   entry    In place of the bulk marking, the selection and the
!            training, a round may follow the path of entry (entry_path):
!            each candidate enters the basis at its own crossing, one at
!            a time. Along the path the coefficients keep the
!            stationarity of J + l sum_k n_k c_k over the active ones,
!            the penalty on the round's entrants alone, as the level l
!            falls from the largest scaled rate to zero,
!
!               g_A + l P_A = 0,   P_k = n_k for an entrant, 0 for a term.
!
!            A candidate's switching surface is its scaled rate
!            -g_k / n_k reaching the level, the multiplier of a bound on
!            the scaled sum of the entrants, the l1 relaxation of their
!            count. Its crossing, the level where that happens, is solved
!            as an unknown with the coefficients, by Newton's method on
!            the bordered system
!
!               [ H_AA  P_A ] [ dc_A ]     [ g_A + l P_A ]
!               [ H_kA  n_k ] [  dl  ] = - [ g_k + l n_k ],
!
!            H the reduced hessian, -dkappa/dw of the pinned solve, or
!            its Gauss-Newton block where that system is singular. The
!            jump is the reduced hessian bordered by the entrant: it
!            enters where its Schur complement against the active
!            coordinates in the Gauss-Newton block, relative to its own
!            curvature, is at least the distinction, the test of the
!            bulk's selection. The mirror event is an exit: an active
!            coefficient that reaches zero, its bound, leaves at the
!            level solved the same way. A predictor along the tangent
!            dc_A / d(-l) = H_AA^-1 P_A finds the next event within a
!            step of the coefficients, which doubles after an easy
!            correction and halves after a failed one, and within half
!            the level while the level is above a thousandth of its
!            first, so that the crossings are looked for between the
!            points accepted: a candidate whose rate has passed the level
!            there enters at the crossing solved back. At l = 0 the
!            stationarity is J's own, met as the training meets it,
!            below the tolerance times the larger of one and its first
!            value; a candidate whose rate is still positive there
!            enters late. A crossing below the tolerance times the first
!            level is the error of the stationarity, not an event. A
!            correction that would take a coefficient below zero stops
!            where the first reaches zero, and that coefficient leaves,
!            as in the active set of Lawson and Hanson (1974); an entry
!            or an exit whose level is solved below zero does not happen
!            within the path, and the event becomes its end. This is the homotopy of the
!            lasso (Osborne, Presnell and Turlach, 2000) and least angle
!            regression (Efron, Hastie, Johnstone and Tibshirani, 2004),
!            on the misfit of a motion rather than on a linear model.
!=====================================================================!

module adjoint_enrichment

  use util_precision    , only : dp
  use util_factorisation, only : dense_factorisation

  implicit none

  private
  public :: basis_enrichment, local_support, entry_path

  !-------------------------------------------------------------------!
  ! Type that models the support of a density along the points of a
  ! motion (Section VII.F): the weights of the points, the multiplier
  ! beta of the level of the expected density, the centre and the
  ! spread of the state under the weights, and the share of the points
  ! the weights cover
  !-------------------------------------------------------------------!

  type :: local_support
     ! the multiplier of the level, and the same times the largest
     ! density, of no unit
     real(dp)              :: beta = 0.0_dp, scaled_beta = 0.0_dp
     ! the level of the expected density
     real(dp)              :: level = 0.0_dp
     ! the share of the points the weights cover, exp(H(pi)) / exp(H(m))
     real(dp)              :: covered = 1.0_dp
     ! the weight of each point, and the centre and the spread of each
     ! component of the state under the weights
     real(dp), allocatable :: weights(:), centre(:), spread(:)
  end type local_support

  ! the events of the path of entry
  integer, parameter :: PATH_STEP = 1, PATH_ENTRY = 2, PATH_EXIT = 3, PATH_END = 4

  !-------------------------------------------------------------------!
  ! Type that models the decisions of one round of enrichment: the bulk
  ! of the marking, the distinction of the selection, and the reading
  ! of a density along a path that blends global growth with patches
  !-------------------------------------------------------------------!

  type :: basis_enrichment
     ! the share of the sum of the squared indicators the marked bear
     real(dp) :: bulk     = 0.5_dp
     ! the least share of its own curvature a candidate retains against
     ! the coordinates before it
     real(dp) :: distinct = 1.0e-6_dp
   contains
     ! the candidates marked by Doerfler's bulk
     procedure :: marked           => enrichment_marked
     ! the marked candidates the data distinguish
     procedure :: selected         => enrichment_selected
     ! the support fraction of a density along a path of steps
     procedure :: support_fraction => enrichment_support_fraction
     ! the support of a density along the points of a motion
     procedure :: support          => enrichment_support
     ! the backward growth rate of an adjoint
     procedure :: backward_rate    => enrichment_backward_rate
     ! the weights of D^-1, D the root mean square of each component
     procedure :: scaling          => enrichment_scaling
     ! the length of each step of a path in a norm of the state
     procedure :: lengths          => enrichment_lengths
     ! how many of the terms a candidate earns grow its global family
     procedure :: global_terms     => enrichment_global_terms
     ! the peaks of a density along a path, the largest first
     procedure :: peaks            => enrichment_peaks
     ! the steps of the basin of a peak
     procedure :: basin            => enrichment_basin
     ! whether one step of a density along a path is denser than another
     procedure :: denser           => enrichment_denser
  end type basis_enrichment

  !-------------------------------------------------------------------!
  ! Type that models the path of entry of one round: the coefficients,
  ! which are active, which are entrants of the path and which are
  ! excluded as duplicates; the level; the misfit, its gradient and its
  ! Gauss-Newton block at the last point accepted and at the point
  ! evaluated next; the event corrected. The program evaluates the
  ! misfit where the path asks, x_next, and the path advances on each
  ! evaluation until it is done.
  !-------------------------------------------------------------------!

  type :: entry_path
     ! the distinction an entrant must keep
     type(basis_enrichment)         :: rules
     ! the coefficients and the level at the last point accepted and at
     ! the point next, and the level where the path started
     real(dp), allocatable          :: x(:), x_next(:)
     real(dp)                       :: level = 0.0_dp, level_next = 0.0_dp, level_first = 0.0_dp
     ! the misfit, its gradient, its reduced hessian and the hessian's
     ! Gauss-Newton block, at each
     real(dp)                       :: J = 0.0_dp, J_next = 0.0_dp
     real(dp), allocatable          :: gradient(:), hessian(:,:), information(:,:)
     real(dp), allocatable          :: gradient_next(:), hessian_next(:,:), information_next(:,:)
     ! the size and the name of each coordinate
     real(dp), allocatable          :: sizes(:)
     character(len=32), allocatable :: names(:)
     ! whether each coordinate is active, an entrant, or excluded
     logical , allocatable          :: active(:), penalized(:), excluded(:)
     ! the event corrected, and its coordinate
     integer                        :: event = PATH_STEP, at = 0
     ! the step of the coefficients, the tolerance of the stationarity
     ! at the end, relative to its first value there, the residual of
     ! the last correction and the first stationarity of the event
     real(dp)                       :: step = 0.1_dp, tolerance = 0.0_dp, residual = huge(1.0_dp), first = 0.0_dp
     ! the corrections of the event; the evaluations, the entries, the
     ! exits, the events accepted, the steps among them, the Newton
     ! steps and the halvings of the step, over the path; and whether
     ! the path is done
     integer                        :: corrections = 0, evaluations = 0, entries = 0, exits = 0, events = 0
     integer                        :: steps = 0, newton_steps = 0, halvings = 0
     logical                        :: done = .false.
   contains
     ! takes the evaluation at x_next, and asks for the next
     procedure :: advance   => path_advance
     ! the point of the next event, along the tangent
     procedure :: predict   => path_predict
     ! Newton's step on the laws of the event, or its acceptance
     procedure :: correct   => path_correct
     ! adds a coordinate to the basis where the data distinguish it
     procedure :: join      => path_join
     ! the candidate of the largest scaled rate above the level given
     procedure :: strongest => path_strongest
  end type entry_path

  interface entry_path
     module procedure create_entry_path
  end interface entry_path

contains

  !===================================================================!
  ! Returns the candidates marked by Doerfler's bulk, the largest
  ! indicator first: the fewest whose squares sum to the bulk of the
  ! sum of all the squares; none where every indicator is zero
  !===================================================================!

  function enrichment_marked(this, indicator) result(marks)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: indicator(:)
    integer, allocatable                :: marks(:)

    integer, allocatable :: order(:)
    real(dp)             :: total, accumulated
    integer              :: k, j, m

    ! the candidates by their indicators, the largest first
    order = [(k, k = 1, size(indicator))]
    do k = 2, size(order)
       j = order(k)
       m = k - 1
       do while (m >= 1)
          if (indicator(order(m)) >= indicator(j)) exit
          order(m + 1) = order(m)
          m = m - 1
       end do
       order(m + 1) = j
    end do

    total = sum(indicator**2)
    allocate(marks(0))
    if (total <= 0.0_dp) return
    accumulated = 0.0_dp
    do k = 1, size(order)
       marks   = [marks, order(k)]
       accumulated = accumulated + indicator(order(k))**2
       if (accumulated >= this % bulk * total) exit
    end do

  end function enrichment_marked

  !===================================================================!
  ! Returns the marked coordinates accepted, in the order marked, each
  ! against the active coordinates and those accepted before it: its
  ! Schur complement relative to its own curvature, at least the
  ! distinction. For each marked coordinate, ratio is that relative
  ! Schur complement (minus one where its own curvature is not
  ! positive), and pair the least relative eigenvalue of its 2 x 2
  ! block with the coordinate before it of the largest correlation.
  !===================================================================!

  function enrichment_selected(this, curvature, active, marked, ratio, pair) result(accepted)

    class(basis_enrichment), intent(in)  :: this
    real(dp)               , intent(in)  :: curvature(:,:)
    integer                , intent(in)  :: active(:), marked(:)
    real(dp)               , intent(out) :: ratio(:), pair(:)
    integer, allocatable                 :: accepted(:)

    type(dense_factorisation) :: factors
    integer , allocatable     :: before(:)
    real(dp), allocatable     :: x(:)
    real(dp)                  :: h(size(curvature, 1), size(curvature, 2)), own, schur, correlation, nearest
    real(dp)                  :: mean, half_gap
    integer                   :: m, c, i, closest

    h = (curvature + transpose(curvature)) / 2.0_dp
    before = active
    allocate(accepted(0))
    do m = 1, size(marked)
       c   = marked(m)
       own = h(c, c)
       ratio(m) = -1.0_dp
       pair(m)  = 1.0_dp
       if (own <= 0.0_dp) cycle

       ! against the coordinates before it
       if (size(before) == 0) then
          schur = own
       else
          call factors % factorise(h(before, before), threshold=1.0e-14_dp)
          if (factors % singular()) then
             schur = 0.0_dp
          else
             call factors % substitute(h(before, c), x, transposed=.false.)
             schur = own - dot_product(h(c, before), x)
          end if
       end if
       ratio(m) = schur / own

       ! the coordinate before it of the largest correlation, and the
       ! least eigenvalue of their block relative to its largest
       nearest = -1.0_dp
       closest = 0
       do i = 1, size(before)
          if (h(before(i), before(i)) <= 0.0_dp) cycle
          correlation = abs(h(before(i), c)) / sqrt(h(before(i), before(i)) * own)
          if (correlation > nearest) then
             nearest = correlation
             closest = before(i)
          end if
       end do
       if (closest > 0) then
          mean     = (h(closest, closest) + own) / 2.0_dp
          half_gap = sqrt(((h(closest, closest) - own) / 2.0_dp)**2 + h(closest, c)**2)
          pair(m)  = (mean - half_gap) / (mean + half_gap)
       end if

       if (ratio(m) >= this % distinct) then
          accepted = [accepted, c]
          before   = [before, c]
       end if
    end do

  end function enrichment_selected

  !===================================================================!
  ! Returns the support fraction of a density along a path of steps,
  ! each of its mass, its length and its duration: exp(H) / S over the
  ! whole path, or, where a window shorter than the path is given, the
  ! mean of exp(H) / S over the windows of that duration that slide
  ! along it, one starting at each step and weighted by its duration. A
  ! window of no mass has no density and is left out of the mean, and a
  ! step of no length that bears mass makes its window's fraction zero.
  !===================================================================!

  pure real(dp) function enrichment_support_fraction(this, mass, length, duration, window) result(sigma)

    class(basis_enrichment), intent(in)           :: this
    real(dp)               , intent(in)           :: mass(:), length(:), duration(:)
    real(dp)               , intent(in), optional :: window

    real(dp) :: total, span
    integer  :: first, last, n

    n     = size(mass)
    sigma = fraction_over(1, n)
    if (.not. present(window)) return
    if (window >= sum(duration)) return

    sigma = 0.0_dp
    total = 0.0_dp
    do first = 1, n
       ! the steps of the window that starts at this step
       last = first
       span = duration(first)
       do while (span < window .and. last < n)
          last = last + 1
          span = span + duration(last)
       end do
       if (span < window) exit
       if (sum(mass(first:last)) <= 0.0_dp) cycle
       sigma = sigma + duration(first) * fraction_over(first, last)
       total = total + duration(first)
    end do
    if (total > 0.0_dp) sigma = sigma / total

  contains

    ! exp(H) / S over the steps from to to
    pure real(dp) function fraction_over(from, to) result(fraction)
      integer, intent(in) :: from, to
      real(dp) :: whole, p, entropy
      integer  :: k
      fraction = 0.0_dp
      whole    = sum(mass(from:to))
      if (whole <= 0.0_dp) return
      entropy = 0.0_dp
      do k = from, to
         if (mass(k) <= 0.0_dp) cycle
         ! a point mass: the entropy is minus infinity, the fraction zero
         if (length(k) <= 0.0_dp) return
         p       = mass(k) / whole
         entropy = entropy - p * log(p / length(k))
      end do
      fraction = min(1.0_dp, exp(entropy) / sum(length(from:to)))
    end function fraction_over

  end function enrichment_support_fraction

  !===================================================================!
  ! Returns the backward growth rate of an adjoint from its values at
  ! the points of a motion: minus the slope of the line of least
  ! squares through log |a(t)|, a the adjoint's state, its value and
  ! its rate (the differences of the points' values), each scaled by
  ! its root mean square, and each point weighted by its share of the
  ! measure. A point where the adjoint's state is zero has no logarithm
  ! and is left out; the rate is zero where fewer than two points
  ! remain.
  !===================================================================!

  pure real(dp) function enrichment_backward_rate(this, times, adjoint, weights) result(rate)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: times(:), adjoint(:), weights(:)

    real(dp) :: change(size(adjoint)), norms(size(adjoint)), logarithm(size(adjoint))
    real(dp) :: scale(2), total, mean_t, mean_y, across, along
    logical  :: positive(size(adjoint))
    integer  :: n, np

    rate = 0.0_dp
    np   = size(adjoint)
    if (np < 3) return

    ! the adjoint's rate, by the differences of its values
    change(1)      = (adjoint(2) - adjoint(1)) / (times(2) - times(1))
    change(np)     = (adjoint(np) - adjoint(np - 1)) / (times(np) - times(np - 1))
    change(2:np-1) = (adjoint(3:np) - adjoint(1:np-2)) / (times(3:np) - times(1:np-2))

    ! the norm of its state, each part scaled by its root mean square
    scale(1) = sqrt(sum(weights * adjoint**2) / sum(weights))
    scale(2) = sqrt(sum(weights * change**2) / sum(weights))
    norms = 0.0_dp
    if (scale(1) > 0.0_dp) norms = norms + (adjoint / scale(1))**2
    if (scale(2) > 0.0_dp) norms = norms + (change / scale(2))**2
    norms = sqrt(norms)

    ! the line of least squares through its logarithm
    positive = norms > 0.0_dp
    if (count(positive) < 2) return
    logarithm = 0.0_dp
    do n = 1, np
       if (positive(n)) logarithm(n) = log(norms(n))
    end do
    total = sum(weights, mask=positive)
    if (total <= 0.0_dp) return
    mean_t = sum(weights * times, mask=positive) / total
    mean_y = sum(weights * logarithm, mask=positive) / total
    across = sum(weights * (times - mean_t)**2, mask=positive)
    along  = sum(weights * (times - mean_t) * (logarithm - mean_y), mask=positive)
    if (across > 0.0_dp) rate = -along / across

  end function enrichment_backward_rate

  !===================================================================!
  ! Returns the weights of the norm D^-1 at each point of a motion, D
  ! the root mean square of each component of its state, each point
  ! weighted by its share of the measure: 1/D^2, or zero for a
  ! component that is zero throughout
  !===================================================================!

  pure function enrichment_scaling(this, states, weights) result(metric)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: states(:,:), weights(:)
    real(dp)                            :: metric(size(states, 1), size(states, 2))

    real(dp) :: scale
    integer  :: j

    do j = 1, size(states, 2)
       scale = sqrt(sum(weights * states(:, j)**2) / sum(weights))
       metric(:, j) = 0.0_dp
       if (scale > 0.0_dp) metric(:, j) = 1.0_dp / scale**2
    end do

  end function enrichment_scaling

  !===================================================================!
  ! Returns the length of each step of a path, the norm of the change
  ! of state across it, (sum_j m_j dx_j^2)^(1/2), each weight m_j the
  ! mean of its values at the two ends of the step
  !===================================================================!

  pure function enrichment_lengths(this, states, metric) result(lengths)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: states(:,:), metric(:,:)
    real(dp)                            :: lengths(size(states, 1) - 1)

    integer :: np

    np      = size(states, 1)
    lengths = sqrt(sum((metric(1:np-1, :) + metric(2:np, :)) / 2.0_dp * (states(2:np, :) - states(1:np-1, :))**2, &
         &             dim=2))

  end function enrichment_lengths

  !===================================================================!
  ! Returns how many of the terms a marked candidate earns grow its
  ! global family, round(sigma n); the rest are piecewise patches
  !===================================================================!

  pure integer function enrichment_global_terms(this, sigma, earned) result(terms)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: sigma
    integer                , intent(in) :: earned

    terms = nint(sigma * earned)

  end function enrichment_global_terms

  !===================================================================!
  ! Returns whether step i of a density along a path is denser than
  ! step j: a point mass, a step of no length that bears mass, is
  ! denser than any step of length, the heavier of two point masses
  ! the denser, and otherwise the larger mass per length
  !===================================================================!

  pure logical function enrichment_denser(this, mass, length, i, j) result(denser)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: mass(:), length(:)
    integer                , intent(in) :: i, j

    logical :: point_i, point_j

    point_i = length(i) <= 0.0_dp .and. mass(i) > 0.0_dp
    point_j = length(j) <= 0.0_dp .and. mass(j) > 0.0_dp
    if (point_i .or. point_j) then
       if (point_i .and. point_j) then
          denser = mass(i) > mass(j)
       else
          denser = point_i
       end if
    else if (length(i) <= 0.0_dp) then
       denser = .false.
    else if (length(j) <= 0.0_dp) then
       denser = mass(i) > 0.0_dp
    else
       denser = mass(i) * length(j) > mass(j) * length(i)
    end if

  end function enrichment_denser

  !===================================================================!
  ! Returns the steps at the peaks of a density along a path, at most
  ! the count given, the densest first: the steps that bear mass and
  ! that neither neighbour is denser than
  !===================================================================!

  pure function enrichment_peaks(this, mass, length, count) result(at)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: mass(:), length(:)
    integer                , intent(in) :: count
    integer, allocatable                :: at(:)

    integer, allocatable :: order(:)
    integer              :: n, k, j, m

    n = size(mass)
    allocate(order(0))
    do k = 1, n
       if (mass(k) <= 0.0_dp) cycle
       if (k > 1) then
          if (this % denser(mass, length, k - 1, k)) cycle
       end if
       if (k < n) then
          if (this % denser(mass, length, k + 1, k)) cycle
       end if
       order = [order, k]
    end do

    ! the densest first
    do k = 2, size(order)
       j = order(k)
       m = k - 1
       do while (m >= 1)
          if (.not. this % denser(mass, length, j, order(m))) exit
          order(m + 1) = order(m)
          m = m - 1
       end do
       order(m + 1) = j
    end do
    at = order(1:min(count, size(order)))

  end function enrichment_peaks

  !===================================================================!
  ! Returns the first and the last step of the basin of a peak: from
  ! the peak down to the nearest step on either side beyond which the
  ! density rises again
  !===================================================================!

  pure function enrichment_basin(this, mass, length, peak) result(steps)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: mass(:), length(:)
    integer                , intent(in) :: peak
    integer                             :: steps(2)

    steps = peak
    do while (steps(1) > 1)
       if (this % denser(mass, length, steps(1) - 1, steps(1))) exit
       steps(1) = steps(1) - 1
    end do
    do while (steps(2) < size(mass))
       if (this % denser(mass, length, steps(2) + 1, steps(2))) exit
       steps(2) = steps(2) + 1
    end do

  end function enrichment_basin

  !===================================================================!
  ! Returns the support of a density along the points of a motion, of
  ! its states at those points and the shares of the measure: the
  ! weights pi_i = m_i exp(beta |g_i|) / Z that maximize the entropy
  ! relative to the shares m_i under their sum one and the expected
  ! density at its level, the expected density under the density's own
  ! measure, sum m |g|^2 / sum m |g|. Untempered, beta is zero and the
  ! weights are the shares. Beta is found by bisection, the expected
  ! density rising with it, on the density scaled to its largest value
  ! one, so that no exponent is positive.
  !===================================================================!

  pure function enrichment_support(this, density, states, shares, tempered) result(region)

    class(basis_enrichment), intent(in) :: this
    real(dp)               , intent(in) :: density(:), states(:,:), shares(:)
    logical                , intent(in) :: tempered
    type(local_support)                 :: region

    real(dp) :: scaled(size(density)), prior(size(density)), largest, low, high, beta, level
    integer  :: j, step

    largest = maxval(abs(density))
    prior   = shares / sum(shares)
    scaled  = 0.0_dp
    if (largest > 0.0_dp) scaled = abs(density) / largest

    ! the level, the expected density under its own measure, scaled
    level = 0.0_dp
    if (sum(prior * scaled) > 0.0_dp) level = sum(prior * scaled**2) / sum(prior * scaled)
    region % level = largest * level

    ! beta, where the expected density under the weights meets the level
    beta = 0.0_dp
    if (tempered .and. largest > 0.0_dp) then
       if (expected(0.0_dp) < level) then
          low  = 0.0_dp
          high = 1.0_dp
          do while (expected(high) < level .and. high < 1.0e6_dp)
             low  = high
             high = 2.0_dp * high
          end do
          do step = 1, 200
             beta = (low + high) / 2.0_dp
             if (expected(beta) < level) then
                low  = beta
             else
                high = beta
             end if
             if (high - low <= 1.0e-12_dp * high) exit
          end do
          beta = (low + high) / 2.0_dp
       end if
    end if
    region % scaled_beta = beta
    region % beta        = 0.0_dp
    if (largest > 0.0_dp) region % beta = beta / largest

    ! the weights, the centre and the spread, and the share covered
    region % weights = weighted(beta)
    allocate(region % centre(size(states, 2)), region % spread(size(states, 2)))
    do j = 1, size(states, 2)
       region % centre(j) = sum(region % weights * states(:, j))
       region % spread(j) = sqrt(sum(region % weights * (states(:, j) - region % centre(j))**2))
    end do
    region % covered = exp(entropy(region % weights) - entropy(prior))

  contains

    ! the weights at b, each exponent shifted by -b so none is positive
    pure function weighted(b) result(w)
      real(dp), intent(in) :: b
      real(dp)             :: w(size(scaled))
      w = prior * exp(b * (scaled - 1.0_dp))
      w = w / sum(w)
    end function weighted

    ! the expected scaled density under the weights at b
    pure real(dp) function expected(b)
      real(dp), intent(in) :: b
      expected = sum(weighted(b) * scaled)
    end function expected

    ! the entropy of weights, - sum w log w over those not zero
    pure real(dp) function entropy(w)
      real(dp), intent(in) :: w(:)
      integer :: i
      entropy = 0.0_dp
      do i = 1, size(w)
         if (w(i) > 0.0_dp) entropy = entropy - w(i) * log(w(i))
      end do
    end function entropy

  end function enrichment_support

  !===================================================================!
  ! Creates the path of entry of a round from its first evaluation: the
  ! first terms coordinates the model's terms, the others its
  ! candidates at zero. The candidate of the largest scaled rate enters
  ! first, at that rate, the level the path starts at.
  !===================================================================!

  function create_entry_path(rules, terms, x, sizes, names, J, gradient, hessian, information, tolerance) &
       & result(this)

    type(basis_enrichment), intent(in) :: rules
    integer               , intent(in) :: terms
    real(dp)              , intent(in) :: x(:), sizes(:), J, gradient(:), hessian(:,:), information(:,:), tolerance
    character(len=*)      , intent(in) :: names(:)
    type(entry_path)                   :: this

    integer :: k, n

    n = size(x)
    this % rules       = rules
    this % x           = x
    this % x_next      = x
    this % sizes       = sizes
    this % names       = [character(len=32) :: (names(k), k = 1, n)]
    this % J           = J
    this % gradient    = gradient
    this % hessian     = hessian
    this % information = information
    this % tolerance   = tolerance
    allocate(this % active(n), this % penalized(n), this % excluded(n))
    this % active          = .false.
    this % active(1:terms) = x(1:terms) > 0.0_dp
    this % penalized       = .false.
    this % excluded        = .false.

    ! the first crossing, at the largest scaled rate
    do
       k = this % strongest(0.0_dp)
       if (k == 0) then
          this % done = .true.
          print '(8x, a)', 'the path of entry: no candidate has a positive rate'
          return
       end if
       this % level       = -this % gradient(k) / this % sizes(k)
       this % level_first = this % level
       call this % join(k, 'entry')
       if (this % active(k)) exit
    end do
    call this % predict()

  end function create_entry_path

  !===================================================================!
  ! Returns the candidate, inactive and not excluded, of the largest
  ! scaled rate -g_k / n_k above the level given; zero where none is
  !===================================================================!

  pure integer function path_strongest(this, above) result(strongest)

    class(entry_path), intent(in) :: this
    real(dp)         , intent(in) :: above

    real(dp) :: largest
    integer  :: k

    strongest = 0
    largest   = above
    do k = 1, size(this % x)
       if (this % active(k) .or. this % excluded(k) .or. this % sizes(k) <= 0.0_dp) cycle
       if (-this % gradient(k) / this % sizes(k) > largest) then
          largest   = -this % gradient(k) / this % sizes(k)
          strongest = k
       end if
    end do

  end function path_strongest

  !===================================================================!
  ! Adds the coordinate k to the basis, an entrant, where its Schur
  ! complement against the active coordinates in the Gauss-Newton
  ! block, relative to its own curvature, is at least the distinction:
  ! the jump of the reduced block. The ratio does not change with the
  ! scale of the coordinates, so the block is read at unit diagonal.
  ! Otherwise k is excluded for the rest of the path.
  !===================================================================!

  subroutine path_join(this, k, how)

    class(entry_path), intent(inout) :: this
    integer          , intent(in)    :: k
    character(len=*) , intent(in)    :: how

    real(dp)             :: scaled(size(this % x), size(this % x)), ratio(1), pair(1)
    integer, allocatable :: accepted(:)
    integer              :: i, m, n

    n = size(this % x)
    do i = 1, n
       do m = 1, n
          scaled(m, i) = this % information(m, i) &
               &       / max(sqrt(abs(this % information(m, m) * this % information(i, i))), tiny(1.0_dp))
       end do
    end do
    accepted = this % rules % selected(scaled, active=pack([(i, i = 1, n)], this % active), marked=[k], &
         &                             ratio=ratio, pair=pair)
    if (size(accepted) > 0) then
       this % active(k)    = .true.
       this % penalized(k) = .true.
       this % entries      = this % entries + 1
       print '(8x, a, 1x, a12, a, es12.4, a, es12.4, a, es10.3, a, i0, a)', how, this % names(k), ' at the level ', &
            & this % level, ', J ', this % J, ', its Schur ratio ', ratio(1), ', ', this % evaluations, ' solves'
    else
       this % excluded(k) = .true.
       print '(8x, a, 1x, a12, a, es12.4, a, es10.3, a)', 'no entry for', this % names(k), ' at the level ', &
            & this % level, ', its Schur ratio ', ratio(1), ' below the distinction'
    end if

  end subroutine path_join

  !===================================================================!
  ! Predicts the point of the next event from the last point accepted,
  ! along the tangent of the active coefficients as the level falls,
  ! G_AA^-1 P_A: the end at zero, the crossing of a candidate, whose
  ! rate changes by G_kA along the tangent, or the exit of an active
  ! coefficient at zero, the first of them, within the step. A point
  ! already evaluated, where the level does not move, is corrected at
  ! once.
  !===================================================================!

  recursive subroutine path_predict(this)

    class(entry_path), intent(inout) :: this

    type(dense_factorisation) :: factors, fallback
    real(dp), allocatable     :: tangent(:), penalty(:)
    real(dp)                  :: fall, slope, rate, reach, noise
    integer , allocatable     :: active(:)
    integer                   :: n, k, i

    n       = size(this % x)
    noise   = this % tolerance * this % level_first
    active  = pack([(i, i = 1, n)], this % active)
    penalty = merge(this % sizes, 0.0_dp, this % penalized)
    allocate(tangent(size(active)), source=0.0_dp)
    if (size(active) > 0) then
       call factors % factorise(this % hessian(active, active), threshold=1.0e-14_dp)
       if (factors % singular()) then
          call fallback % factorise(this % information(active, active), threshold=1.0e-14_dp)
          if (.not. fallback % singular()) call fallback % substitute(penalty(active), tangent, transposed=.false.)
       else
          call factors % substitute(penalty(active), tangent, transposed=.false.)
       end if
    end if

    ! the first event as the level falls
    fall         = this % level
    this % event = PATH_END
    this % at    = 0
    do k = 1, n
       if (this % active(k) .or. this % excluded(k) .or. this % sizes(k) <= 0.0_dp) cycle
       rate  = -this % gradient(k) / this % sizes(k)
       slope = 1.0_dp
       if (size(active) > 0) slope = 1.0_dp - dot_product(this % hessian(k, active), tangent) / this % sizes(k)
       if (slope <= 0.0_dp) cycle
       reach = max(0.0_dp, (this % level - rate) / slope)
       if (this % level - reach < noise) cycle
       if (reach < fall) then
          fall         = reach
          this % event = PATH_ENTRY
          this % at    = k
       end if
    end do
    do i = 1, size(active)
       k = active(i)
       if (tangent(i) >= 0.0_dp .or. this % x(k) <= 0.0_dp) cycle
       reach = -this % x(k) / tangent(i)
       if (reach < fall) then
          fall         = reach
          this % event = PATH_EXIT
          this % at    = k
       end if
    end do
    if (size(active) > 0) then
       if (maxval(abs(tangent)) * fall > this % step) then
          fall         = this % step / maxval(abs(tangent))
          this % event = PATH_STEP
          this % at    = 0
       end if
    end if

    ! the level falls by half at most above its floor, a thousandth of
    ! its first
    if (this % level > 1.0e-3_dp * this % level_first .and. fall > this % level / 2.0_dp) then
       fall         = this % level / 2.0_dp
       this % event = PATH_STEP
       this % at    = 0
    end if

    ! the point predicted
    this % x_next = this % x
    if (size(active) > 0) this % x_next(active) = this % x(active) + fall * tangent
    if (this % event == PATH_EXIT) this % x_next(this % at) = 0.0_dp
    this % x_next      = max(0.0_dp, this % x_next)
    this % level_next  = max(0.0_dp, this % level - fall)
    this % corrections = 0
    this % residual    = huge(1.0_dp)
    if (fall <= 0.0_dp) then
       this % J_next           = this % J
       this % gradient_next    = this % gradient
       this % hessian_next     = this % hessian
       this % information_next = this % information
       call this % correct()
    end if

  end subroutine path_predict

  !===================================================================!
  ! Takes the evaluation at x_next: the misfit, its gradient, its
  ! reduced hessian and the hessian's Gauss-Newton block, or that the
  ! motion was not found there, which halves the step and predicts
  ! again
  !===================================================================!

  subroutine path_advance(this, J, gradient, hessian, information, found)

    class(entry_path), intent(inout) :: this
    real(dp)         , intent(in)    :: J, gradient(:), hessian(:,:), information(:,:)
    logical          , intent(in)    :: found

    this % evaluations = this % evaluations + 1
    if (.not. found) then
       this % step     = this % step / 2.0_dp
       this % halvings = this % halvings + 1
       if (this % step < 1.0e-10_dp) then
          this % done = .true.
          print '(8x, a)', 'the path stops: no motion is found within a step'
          return
       end if
       call this % predict()
       return
    end if
    this % J_next           = J
    this % gradient_next    = gradient
    this % hessian_next     = hessian
    this % information_next = information
    call this % correct()

  end subroutine path_advance

  !===================================================================!
  ! Corrects the point next toward the laws of its event: the
  ! stationarity g_A + l P_A = 0, with the crossing g_k + l n_k = 0 of
  ! an entry and its level an unknown, or with the exit's coefficient
  ! at zero and its level an unknown, or at the level fixed for a step
  ! and for the end. A settled event is accepted and applied and the
  ! next predicted; a correction that grows tenfold, or the thirtieth,
  ! halves the step and predicts again. Each Newton step, by the
  ! reduced hessian or by its Gauss-Newton block where the hessian's
  ! system is singular, is limited to the step of the coefficients.
  !===================================================================!

  recursive subroutine path_correct(this)

    class(entry_path), intent(inout) :: this

    type(dense_factorisation) :: factors, fallback
    real(dp), allocatable     :: penalty(:), stationarity(:), right(:), change(:)
    real(dp)                  :: crossing, residual, largest, fraction
    integer , allocatable     :: active(:), free(:), moved(:)
    integer                   :: n, i, k, m, late, blocking
    logical                   :: settled

    n            = size(this % x)
    active       = pack([(i, i = 1, n)], this % active)
    m            = size(active)
    penalty      = merge(this % sizes, 0.0_dp, this % penalized)
    stationarity = this % gradient_next(active) + this % level_next * penalty(active)

    ! the residual of the event's laws, each scaled by its size, and the
    ! first stationarity of the event
    residual = 0.0_dp
    if (m > 0) residual = maxval(abs(stationarity) / this % sizes(active))
    if (this % corrections == 0) then
       this % first = 0.0_dp
       if (m > 0) this % first = maxval(abs(stationarity))
    end if
    crossing = 0.0_dp
    if (this % event == PATH_ENTRY) then
       crossing = this % gradient_next(this % at) + this % level_next * this % sizes(this % at)
       residual = max(residual, abs(crossing) / this % sizes(this % at))
    end if
    select case (this % event)
    case (PATH_END)
       settled = .true.
       if (m > 0) settled = maxval(abs(stationarity)) <= this % tolerance * max(1.0_dp, this % first)
    case (PATH_STEP)
       settled = residual <= 1.0e-3_dp * max(this % level_next, 1.0e-3_dp * this % level_first)
    case default
       settled = residual <= 1.0e-6_dp * this % level_first
    end select

    ! THE EVENT SETTLED: the point accepted and the event applied
    if (settled) then
       this % x           = this % x_next
       this % level       = this % level_next
       this % J           = this % J_next
       this % gradient    = this % gradient_next
       this % hessian     = this % hessian_next
       this % information = this % information_next
       this % events      = this % events + 1
       if (this % corrections <= 3) this % step = min(4.0_dp, 2.0_dp * this % step)
       select case (this % event)
       case (PATH_STEP)
          this % steps = this % steps + 1
          k = this % strongest(-huge(1.0_dp))
          if (k > 0) print '(8x, a, es12.4, a, es12.4, a, a12, a, es12.4, a, i0, a)', 'step to the level ', &
               & this % level, ', J ', this % J, ', the strongest candidate ', this % names(k), ' at its rate ', &
               & -this % gradient(k) / this % sizes(k), ', ', this % evaluations, ' solves'
       case (PATH_ENTRY)
          call this % join(this % at, 'entry')
       case (PATH_EXIT)
          call left(this % at)
       case (PATH_END)
          ! a coefficient at its bound whose rate is not positive leaves,
          ! and a candidate whose rate is still positive enters, late
          do i = 1, m
             k = active(i)
             if (this % x(k) <= 0.0_dp .and. this % gradient(k) >= 0.0_dp) call left(k)
          end do
          late = this % strongest(this % tolerance * this % level_first)
          if (late > 0) then
             call this % join(late, 'late entry')
          else
             this % done = .true.
             print '(8x, a, es12.4, a, i0, a, i0, a, i0, a, i0, a, i0, a, i0, a)', 'the end of the path: J ', &
                  & this % J, ', ', this % evaluations, ' solves, ', this % entries, ' entries, ', this % exits, &
                  & ' exits, ', this % steps, ' steps, ', this % newton_steps, ' Newton steps, ', this % halvings, &
                  & ' halvings'
             return
          end if
       end select
       if (this % events >= 200) then
          this % done = .true.
          print '(8x, a)', 'the path stops at its two hundredth event'
          return
       end if
       call this % predict()
       return
    end if

    ! A FAILED CORRECTION: the step halved, the event predicted again
    if (this % corrections >= 30 .or. residual > 10.0_dp * this % residual) then
       call halved()
       return
    end if

    ! the step doubles after a correction that halves the residual
    if (this % corrections > 0 .and. residual <= 0.5_dp * this % residual) then
       this % step = min(4.0_dp, 2.0_dp * this % step)
    end if

    ! NEWTON'S STEP on the event's laws, by the reduced hessian, or by
    ! its Gauss-Newton block where the hessian's system is singular
    right = -stationarity
    if (this % event == PATH_ENTRY) right = -[stationarity, crossing]
    if (this % event == PATH_EXIT) free = pack(active, active /= this % at)
    call factors % factorise(bordered(this % hessian_next), threshold=1.0e-14_dp)
    if (factors % singular()) then
       call fallback % factorise(bordered(this % information_next), threshold=1.0e-14_dp)
       if (fallback % singular()) then
          call halved()
          return
       end if
       call fallback % substitute(right, change, transposed=.false.)
    else
       call factors % substitute(right, change, transposed=.false.)
    end if
    this % newton_steps = this % newton_steps + 1

    ! the change of the coefficients within the step
    select case (this % event)
    case (PATH_EXIT)
       moved   = free
       largest = maxval(abs(change(1:m - 1)), mask=[(.true., i = 1, m - 1)])
    case default
       moved   = active
       largest = 0.0_dp
       if (m > 0) largest = maxval(abs(change(1:m)))
    end select
    if (largest > this % step) change = change * (this % step / largest)

    ! a change that would take a coefficient below zero stops where the
    ! first reaches zero, and that coefficient leaves
    blocking = 0
    fraction = 1.0_dp
    do i = 1, size(moved)
       if (change(i) >= 0.0_dp) cycle
       if (this % x_next(moved(i)) + change(i) >= 0.0_dp) cycle
       if (this % x_next(moved(i)) / (-change(i)) < fraction) then
          fraction = this % x_next(moved(i)) / (-change(i))
          blocking = moved(i)
       end if
    end do
    change = fraction * change
    select case (this % event)
    case (PATH_ENTRY)
       this % x_next(active) = this % x_next(active) + change(1:m)
       this % level_next     = this % level_next + change(m + 1)
    case (PATH_EXIT)
       this % x_next(free)   = this % x_next(free) + change(1:m - 1)
       this % level_next     = this % level_next + change(m)
    case default
       this % x_next(active) = this % x_next(active) + change
    end select
    if (blocking > 0) then
       this % x_next(blocking) = 0.0_dp
       call left(blocking)
       residual = huge(1.0_dp)
    end if
    this % x_next     = max(0.0_dp, this % x_next)
    this % level_next = max(0.0_dp, this % level_next)

    ! an entry or an exit whose level falls to zero does not happen
    ! within the path: the event becomes its end
    if ((this % event == PATH_ENTRY .or. this % event == PATH_EXIT) .and. this % level_next <= 0.0_dp) then
       this % event = PATH_END
       this % at    = 0
       residual     = huge(1.0_dp)
    end if
    this % corrections = this % corrections + 1
    this % residual    = residual

  contains

    ! the system of the event's laws on the curvature given: the active
    ! block, bordered by the entrant's row and the level's column for an
    ! entry, and by the level's column in place of the exit's own
    function bordered(curvature) result(matrix)
      real(dp), intent(in)  :: curvature(:,:)
      real(dp), allocatable :: matrix(:,:)
      select case (this % event)
      case (PATH_ENTRY)
         allocate(matrix(m + 1, m + 1))
         matrix(1:m, 1:m)     = curvature(active, active)
         matrix(1:m, m + 1)   = penalty(active)
         matrix(m + 1, 1:m)   = curvature(this % at, active)
         matrix(m + 1, m + 1) = this % sizes(this % at)
      case (PATH_EXIT)
         allocate(matrix(m, m))
         matrix(:, 1:m - 1) = curvature(active, free)
         matrix(:, m)       = penalty(active)
      case default
         allocate(matrix(m, m))
         matrix = curvature(active, active)
      end select
    end function bordered

    ! the coordinate k leaves the basis, its coefficient at zero
    subroutine left(k)
      integer, intent(in) :: k
      this % active(k)    = .false.
      this % penalized(k) = .false.
      this % x(k)         = 0.0_dp
      this % exits        = this % exits + 1
      print '(8x, a, 1x, a12, a, es12.4, a, es12.4, a, i0, a)', 'exit ', this % names(k), ' at the level ', &
           & this % level_next, ', J ', this % J_next, ', ', this % evaluations, ' solves'
    end subroutine left

    ! the step halved, and the event predicted again from the last
    ! point accepted
    subroutine halved()
      this % step     = this % step / 2.0_dp
      this % halvings = this % halvings + 1
      if (this % step < 1.0e-10_dp) then
         this % done = .true.
         print '(8x, a)', 'the path stops: its step vanishes'
         return
      end if
      call this % predict()
    end subroutine halved

  end subroutine path_correct

end module adjoint_enrichment
