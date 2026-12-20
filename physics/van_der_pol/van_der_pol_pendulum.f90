!=====================================================================!
! THE VAN DER POL PENDULUM AGAINST A STOP
!
! A mass on a circle under gravity, in Cartesian coordinates: the
! circle is a holonomic law whose multiplier is the tension, the
! damping of Van der Pol acts along the arc, and a stop bounds the
! arc, a contact whose force is the multiplier of an inequality. Unit
! mass, length and gravity, q = (x, y), x = sin theta, y = -cos theta,
! theta from the lowest point, in the first-order form of
! constraint_tiers with the circle at its three tiers:
!
!      q' - v + q mu                     = 0      kinematics
!      v' - a + q nu                     = 0      rates
!      a + g e_y + q lam + kappa e_x - d = 0      motion
!
!      c = (|q|^2 - 1) / 2 = 0,   q . v = 0,   |v|^2 + q . a = 0,
!
! lam the multiplier of the top tier, mu and nu those of the lower
! two. The damping is the force of Van der Pol along the unit tangent
! e_t = (-y, x), zero along the radius,
!
!      d = epsilon (1 - (x / w)^2) (e_t . v) e_t,
!
! which feeds a swing narrower than w and damps a wider one, so that
! the swing grows towards a cycle near 2 w in x. Here epsilon = 0.2,
! w = 0.25 and the release theta_0 = 0.05, so that the swing grows by
! near e^(epsilon pi) a period and nears the stop late in the horizon.
! The stop is at x = b = 0.4, inside that cycle, and the contact is
! one row of Fischer and Burmeister, no penalty and no barrier:
!
!      gap = b - x >= 0,   kappa >= 0,   kappa gap = 0,
!      phi(kappa, gap) = kappa + gap - sqrt(kappa^2 + gap^2) = 0.
!
! Each instant's rows are solved by newton, the rows of the motion,
! the tiers and the contact algebraic at the instant. Dotting the
! motion with q, with |q| = 1, q . d = 0 and the top tier, gives the
! tension at every instant, whatever the step:
!
!      lam = |v|^2 - g y - kappa x,
!
! the centripetal need of the swing and the radial part of gravity,
! less the stop's share along the radius. The program checks that
! the circle is met, that the multiplier is that tension, that the
! stop is met with a force that is never negative and is zero off the
! stop, that the stop bears a force, and that the damping widens the
! swing from its release before the stop is reached.
!
!      van_der_pol_pendulum [N]
!
! N: the instants on [0, T], T = 40, 2001 by default.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_pendulum

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field       , only : continuous_field, discrete_field, restriction, sqrt, operator(+), operator(-), &
       &                             operator(*), operator(/)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*), restriction
  use operation_family      , only : family, dirk, bdf, chain
  use operation_minimization, only : discrete_minimizer
  use operation_minimization, only : history_start

  implicit none

  ! gravity, the damping, the width of the swing it settles near, the
  ! stop and the release
  real(dp), parameter :: T_final = 40.0_dp, gravity = 1.0_dp, strength = 0.2_dp, swing = 0.25_dp, stop_at = 0.4_dp
  real(dp), parameter :: released = 0.05_dp
  ! the least force read as contact, above the round-off of a force
  ! that is zero off the stop
  real(dp), parameter :: pressed = 1.0e-10_dp

  type(continuous_manifold)   :: manifold
  type(discrete_manifold)     :: manifold_bar
  type(continuous_field)      :: t, x, y, vx, vy, ax, ay, lam, mu, nu, kappa, gap, tangent, damping, c, rate, top
  type(continuous_field)      :: tension, rest
  type(continuous_residual)   :: r_kinematics, r_rates, r_motion, r_tiers, r_contact, r_initial
  type(continuous_lagrangian) :: L
  type(discrete_lagrangian)   :: L_bar
  type(discrete_minimizer)    :: M_bar
  type(discrete_field)        :: estimate, solution
  type(family), allocatable   :: families(:)
  real(dp), allocatable       :: xs(:), lams(:), kappas(:), gaps(:), tensions(:), circle(:), times(:)
  real(dp)                    :: first_contact, widest_early, period
  integer                     :: n, k, failures
  character(len=16)           :: word

  n = 2001
  if (command_argument_count() >= 1) then
     call get_command_argument(1, word)
     read(word, *) n
  end if
  call set_verbosity(0)

  ! the unknowns: the place, the velocity and the acceleration, the
  ! multipliers of the circle's three tiers and the contact force
  manifold = continuous_manifold(time=interval(0.0_dp, T_final))
  t     = manifold % coordinate('t')
  x     = manifold % unknown('x', [t])
  y     = manifold % unknown('y', [t])
  vx    = manifold % unknown('vx', [t])
  vy    = manifold % unknown('vy', [t])
  ax    = manifold % unknown('ax', [t])
  ay    = manifold % unknown('ay', [t])
  lam   = manifold % unknown('lam', [t])
  mu    = manifold % unknown('mu', [t])
  nu    = manifold % unknown('nu', [t])
  kappa = manifold % unknown('kappa', [t])

  ! the damping along the arc, the gap to the stop and the tiers of the
  ! circle
  tangent = (-1.0_dp) * y * vx + x * vy
  damping = strength * (1.0_dp - (x / swing) * (x / swing)) * tangent
  gap     = stop_at - x
  c       = 0.5_dp * (x * x + y * y - 1.0_dp)
  rate    = x * vx + y * vy
  top     = vx * vx + vy * vy + x * ax + y * ay

  ! the rows, each paired with its multiplier
  r_kinematics = continuous_residual(manifold, [x % derivative([t]) - vx + x * mu, y % derivative([t]) - vy + y * mu])
  r_rates      = continuous_residual(manifold, [vx % derivative([t]) - ax + x * nu, vy % derivative([t]) - ay + y * nu])
  r_motion     = continuous_residual(manifold, [ax + x * lam + kappa + damping * y, &
       &                                        ay + gravity + y * lam - damping * x])
  r_tiers      = continuous_residual(manifold, [top, rate, c])
  r_contact    = continuous_residual(manifold, [kappa + gap - sqrt(kappa * kappa + gap * gap)])
  r_initial    = continuous_residual(manifold % boundary(t, 0.0_dp), [x - sin(released), y + cos(released), vx, vy, &
       &                                                               mu, nu])
  L = r_kinematics % multiplier('lambda_kinematics', [t]) * r_kinematics &
       & + r_rates % multiplier('lambda_rates', [t]) * r_rates &
       & + r_motion % multiplier('lambda_motion', [t]) * r_motion &
       & + r_tiers % multiplier('lambda_tiers', [t]) * r_tiers &
       & + r_contact % multiplier('lambda_contact', [t]) * r_contact &
       & + r_initial % multiplier('lambda_initial') * r_initial

  ! the march: dirk(2) at the first two instants, bdf(2) after them,
  ! each block one instant, from the state released at rest, its
  ! tension g cos theta_0
  allocate(families(n))
  families(1:2) = dirk(2)
  do k = 3, n
     families(k) = bdf(2)
  end do
  manifold_bar = manifold % discretize(time=points(n), scheme=chain(families, from=[(k, k = 1, n)]))
  L_bar        = restriction(L, onto=manifold_bar)
  rest         = continuous_field(manifold, [sin(released), -cos(released), 0.0_dp, 0.0_dp, &
       &                                     -sin(released) * gravity * cos(released), &
       &                                     -gravity + cos(released) * gravity * cos(released), &
       &                                     gravity * cos(released), 0.0_dp, 0.0_dp, 0.0_dp])
  estimate     = restriction(rest, onto=manifold_bar)
  ! each block begins from the history behind it, which the program
  ! states; the minimizer of a block is the library's own choice
  M_bar        = discrete_minimizer(L_bar, start=history_start())
  call M_bar % minimize(L_bar, solution, from=estimate)

  ! the readings at every instant
  tension  = vx * vx + vy * vy - gravity * y - kappa * x
  xs       = values(x, solution)
  lams     = values(lam, solution)
  kappas   = values(kappa, solution)
  gaps     = values(gap, solution)
  tensions = values(tension, solution)
  circle   = values(c, solution)
  times    = [(T_final * (k - 1) / (n - 1), k = 1, n)]

  ! the first instant the stop bears a force, and the widest swing over
  ! the first period of the small swing, 2 pi
  period        = 8.0_dp * atan(1.0_dp)
  first_contact = huge(1.0_dp)
  if (any(kappas > pressed)) first_contact = times(findloc(kappas > pressed, .true., dim=1))
  widest_early  = maxval(abs(xs), mask=times <= period)
  print '(a, es24.16)', 'the largest |c|                             ', maxval(abs(circle))
  print '(a, es24.16)', 'the largest |lam - (|v|^2 - g y - kappa x)|  ', maxval(abs(lams - tensions))
  print '(a, es24.16)', 'the largest tension                         ', maxval(lams)
  print '(a, es24.16)', 'the least gap                               ', minval(gaps)
  print '(a, es24.16)', 'the least kappa                             ', minval(kappas)
  print '(a, es24.16)', 'the largest |kappa gap|                     ', maxval(abs(kappas * gaps))
  print '(a, es24.16)', 'the largest kappa                           ', maxval(kappas)
  print '(a, es24.16)', 'the first instant at the stop               ', first_contact
  print '(a, es24.16)', 'the widest swing over the first period      ', widest_early
  print '(a, i0)'     , 'the instants at the stop                    ', count(kappas > pressed)

  ! the propositions
  failures = 0
  call report(maxval(abs(circle)) <= 1.0e-10_dp, 'the circle is met at every instant, |c| below 1e-10')
  call report(maxval(abs(lams - tensions)) <= 1.0e-9_dp * max(1.0_dp, maxval(abs(lams))), &
       & 'the multiplier of the circle is the tension |v|^2 - g y - kappa x at every instant')
  call report(minval(gaps) >= -1.0e-10_dp .and. minval(kappas) >= -1.0e-10_dp .and. &
       & maxval(abs(kappas * gaps)) <= 1.0e-10_dp, 'the stop is met at every instant, its force never negative and &
       &zero off the stop')
  call report(maxval(kappas) > 1.0e4_dp * pressed, 'the stop bears a force')
  call report(widest_early > sin(released) .and. widest_early < stop_at .and. first_contact > period, 'the damping of &
       &Van der Pol widens the swing from its release, and to the stop only after the first period')
  if (failures > 0) then
     print '(i0, a)', failures, ' propositions failed'
     error stop 1
  end if

contains

  ! a field's values at the instants of a solution
  function values(field, solution) result(es)
    type(continuous_field), intent(in) :: field
    type(discrete_field)  , intent(in) :: solution
    real(dp), allocatable              :: es(:)
    type(discrete_field) :: f_h
    f_h = field % at(solution)
    allocate(es(f_h % num_points()))
    call f_h % values(es)
  end function values

  ! a proposition, printed with its verdict and counted where it fails
  subroutine report(met, statement)
    logical         , intent(in) :: met
    character(len=*), intent(in) :: statement
    if (met) then
       print '(a)', ' PASS : ' // statement
    else
       print '(a)', ' FAIL : ' // statement
       failures = failures + 1
    end if
  end subroutine report

end program van_der_pol_pendulum
