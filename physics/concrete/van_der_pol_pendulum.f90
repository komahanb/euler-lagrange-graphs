!=====================================================================!
! The pendulum of Van der Pol against a stop: a mass on a circle of the
! radius 1 under the gravity 1, damped along the circle, which swings
! from rest at the angle -0.6 up to a stop at x = b:
!
!      x'' + m x + D y = 0,   y'' + m y + 1 - D x = 0,
!      (x ** 2 + y ** 2 - 1) / 2 = 0,
!      D = e (1 - (x / w) ** 2) (x y' - y x').
!
! D feeds a swing narrower than w and damps a wider one. The circle is
! imposed as its second derivative in time, as in mass_on_circle.
!
! The stop is a contact: the mass stays at the stop until it is pulled
! away. Its velocity jumps there, so the force is an impulse, and no
! force that is a function of time states it. The duration d of the
! approach is an unknown instead, and the law that fixes it is that the
! mass is at the stop at its end. The time is t = d s, with s from 0 to
! 1. The impulse is what stops the mass: its velocity x' at the contact.
! At rest at the stop the gravity pulls the mass back, so the contact
! lasts one instant, and a new approach starts from rest at x = b.
!
! The multiplier of the law of the stop is dJ/db with its sign changed,
! for J the integral of the kinetic energy. The motion in the angle
! alone, by the method of Runge and Kutta, is the reference.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_pendulum

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: strength    = 0.2_dp      ! e, of the damping
  real(dp)                 , parameter           :: swing       = 0.25_dp     ! w, the width that the damping feeds
  real(dp)                 , parameter           :: stop_place  = 0.4_dp      ! b, where the stop is
  real(dp)                 , parameter           :: first_angle = -0.6_dp     ! from the lowest point
  real(dp)                 , parameter           :: increment   = 1.0e-3_dp   ! of the difference in b
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: positive, omega, first, last
  class(field)             , allocatable         :: instant, x, y, reaction, duration, x_rate, y_rate, damping, circle, kappa
  class(field)             , allocatable         :: objective, impulse, solution, amount, guess
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: degree, level
  real(dp)                                       :: exact(3), slope, error(4, 3), values(1)

  ! The line of s, and its two ends
  instant  = time % coordinate('s')
  positive = time % slice(time % inequality(-instant))
  omega    = positive % slice(positive % inequality(instant - 1.0_dp))
  first    = omega % slice(instant)
  last     = omega % slice(instant - 1.0_dp)

  ! The unknowns, and the rates in time
  x        = omega % unknown('x')
  y        = omega % unknown('y')
  reaction = omega % unknown('m')
  duration = design % unknown('d')
  kappa    = last % unknown('kappa')
  x_rate   = x % derivative(instant) / duration
  y_rate   = y % derivative(instant) / duration

  ! The objective, the impulse, and the laws of the approach
  damping   = strength * (1.0_dp - (x / swing) ** 2) * (x * y_rate - y * x_rate)
  circle    = (x ** 2 + y ** 2 - 1.0_dp) / 2.0_dp
  objective = integral(duration * (x_rate ** 2 + y_rate ** 2) / 2.0_dp, omega)
  impulse   = integral(x_rate, last)

  problem = objective + omega % unknown('lambda_x') * omega % residual(x % derivative(instant, instant) / duration ** 2 + reaction * x + damping * y) &
       & + omega % unknown('lambda_y') * omega % residual(y % derivative(instant, instant) / duration ** 2 + reaction * y + 1.0_dp - damping * x) &
       & + omega % unknown('lambda_m') * omega % residual(circle % derivative(instant, instant)) &
       & + first % unknown('nu_x') * first % residual(x - sin(first_angle)) + first % unknown('nu_y') * first % residual(y + cos(first_angle)) &
       & + first % unknown('mu_x') * first % residual(x % derivative(instant)) + first % unknown('mu_y') * first % residual(y % derivative(instant)) &
       & + kappa * last % residual(x - stop_place)

  ! The first guess goes from the release to the stop, from rest
  guess = omega % residual(x - sin(first_angle) - (stop_place - sin(first_angle)) * instant ** 2) + omega % residual(y + 1.0_dp) &
       & + omega % residual(reaction - 1.0_dp) + design % residual(duration - 2.0_dp)

  exact = approach(stop_place)
  slope = (8 * (kinetic(stop_place + increment) - kinetic(stop_place - increment)) - kinetic(stop_place + 2 * increment) + kinetic(stop_place - 2 * increment)) / (12 * increment)

  print '(a, 4es22.14)', ' the pendulum of Van der Pol against a stop, the reference of J, the instant, the impulse and dJ/db', exact, slope

  degrees: do degree = 3, 5
     levels: do level = 1, 3

        if (allocated(omega % basis)) deallocate(omega % basis)

        allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 4 * 2 ** level, degree, 0))
        solution = problem % unknowns()
        call problem % minimize(solution, guess = guess)

        amount = objective % value(solution)
        values = amount % values()
        error(1, level) = abs(values(1) - exact(1))
        amount = duration % value(solution)
        values = amount % values()
        error(2, level) = abs(values(1) - exact(2))
        amount = impulse % value(solution)
        values = amount % values()
        error(3, level) = abs(values(1) - exact(3))
        amount = kappa % value(solution)
        values = amount % values()
        error(4, level) = abs(-values(1) - slope)

     end do levels

     print '(a, i2, 4(a, 3es10.2))', '  degree', degree, '  J', error(1, :), '  instant', error(2, :), '  impulse', error(3, :), '  dJ/db', error(4, :)

     ! The errors fall with the length of a cell to the power of twice
     ! the degree less 1, until they are at the rounding of the solve
     if (any(log(error(:, 2) / error(:, 3)) / log(2.0_dp) < 2 * (degree - 1) - 0.4_dp .and. error(:, 3) > 5.0e-9_dp)) &
          & error stop ' FAIL : the orders of the pendulum against a stop'

  end do degrees

  if (any(error(:, 3) > 1.0e-8_dp)) error stop ' FAIL : the pendulum against a stop'

  print '(a)', ' PASS : the pendulum of Van der Pol against a stop by the contract'

contains

  !=====================================================================!
  ! The integral of the kinetic energy, the instant and the velocity x'
  ! at the contact, by the angle, for a stop at a place. The last step
  ! has the length that ends at the stop.
  !=====================================================================!

  pure function approach(place) result(contact)

    real(dp), intent(in) :: place
    integer , parameter  :: num_corrections = 6   ! of the length of the last step
    real(dp)             :: contact(3), state(3), trial(3), step, instant
    integer              :: item

    state   = [first_angle, 0.0_dp, 0.0_dp]
    step    = 1.0e-3_dp
    instant = 0.0_dp

    steps: do

       trial = advanced(state, step)

       if (sin(trial(1)) >= place) exit steps

       state   = trial
       instant = instant + step

    end do steps

    corrections: do item = 1, num_corrections

       step  = step - (sin(trial(1)) - place) / (cos(trial(1)) * trial(2))
       trial = advanced(state, step)

    end do corrections

    contact = [trial(3), instant + step, cos(trial(1)) * trial(2)]

  end function approach

  !=====================================================================!
  ! The integral of the kinetic energy alone.
  !=====================================================================!

  pure real(dp) function kinetic(place)

    real(dp), intent(in) :: place
    real(dp)             :: contact(3)

    contact = approach(place)
    kinetic = contact(1)

  end function kinetic

  !=====================================================================!
  ! The angle, its rate and the integral after one step of Runge and
  ! Kutta.
  !=====================================================================!

  pure function advanced(state, step) result(next)

    real(dp), intent(in) :: state(3), step
    real(dp), parameter  :: stage_time(4)   = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp]       ! of a step, where a stage is
    real(dp), parameter  :: stage_weight(4) = [1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp] / 6   ! of a stage
    real(dp)             :: next(3), stage_state(3), stage_slope(3)
    integer              :: stage

    next        = state
    stage_slope = 0.0_dp

    stages: do stage = 1, 4

       stage_state = state + stage_time(stage) * step * stage_slope
       stage_slope = [stage_state(2), -sin(stage_state(1)) + strength * (1.0_dp - (sin(stage_state(1)) / swing) ** 2) * stage_state(2), stage_state(2) ** 2 / 2]
       next        = next + stage_weight(stage) * step * stage_slope

    end do stages

  end function advanced

end program van_der_pol_pendulum
