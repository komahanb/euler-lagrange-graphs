!=====================================================================!
! The oscillator of Van der Pol, alone and joined to a second one:
!
!      u'' - e (1 - u ** 2) u' + u = 0,   u(0) = 2,   u'(0) = 0.
!
! The line of time is from 0 to 2, and the objective is the integral of
! (u ** 2 + u' ** 2) / 2. The damping e is the design. Three questions
! are asked of the one statement:
!
!      the motion at e = 1, its objective J and dJ/de;
!      the damping of least J, once the law that fixes e is removed;
!      the motion of two oscillators, joined by a spring of stiffness k
!      whose force is an unknown, with J and dJ/dk.
!
! The references are an integration by the method of Runge and Kutta
! over many short times, and the numbers that the programs of the
! first library recorded: J = 3.0969362409469, and the damping of
! least J, 1.4837523856.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: final_time       = 2.0_dp               ! where the line of time ends
  real(dp)                 , parameter           :: start(2)         = [2.0_dp, 1.0_dp]     ! where the two oscillators start
  real(dp)                 , parameter           :: given_damping    = 1.0_dp               ! e, where it is fixed
  real(dp)                 , parameter           :: given_stiffness  = 0.5_dp               ! k, of the spring
  real(dp)                 , parameter           :: increment        = 1.0e-3_dp            ! of the differences in e and in k
  real(dp)                 , parameter           :: recorded_energy  = 3.0969362409469_dp   ! J of the first library
  real(dp)                 , parameter           :: recorded_damping = 1.4837523856_dp      ! its damping of least J
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: positive, omega, first
  class(field)             , allocatable         :: instant, u, damping, lambda, nu, mu, kappa, objective, solution, amount, rest, given_motion
  class(field)             , allocatable         :: second, force, stiffness, lambda_second, lambda_force, nu_second, mu_second, kappa_stiffness, energy_sum
  class(lagrangian)        , allocatable         :: motion, problem
  integer                                        :: degree, level
  real(dp)                                       :: error(3), slope_error(3), exact, slope, values(1)

  ! The line of time, and its first instant
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  omega    = positive % slice(positive % inequality(instant - final_time))
  first    = omega % slice(instant)

  ! The unknowns: the motion, the damping, and the multipliers
  u       = omega % unknown('u')
  damping = design % unknown('e')
  lambda  = omega % unknown('lambda')
  nu      = first % unknown('nu')
  mu      = first % unknown('mu')
  kappa   = design % unknown('kappa')

  ! The objective, and the laws of the motion
  objective = integral((u ** 2 + u % derivative(instant) ** 2) / 2.0_dp, omega)
  motion    = objective + lambda * omega % residual(u % derivative(instant, instant) - damping * (1.0_dp - u ** 2) * u % derivative(instant) + u) &
       & + nu * first % residual(u - start(1)) + mu * first % residual(u % derivative(instant))

  ! The first guess is the oscillator at rest where it starts
  rest = omega % residual(u - start(1)) + design % residual(damping - given_damping)

  exact = energy(given_damping, 0.0_dp, [start(1), 0.0_dp])
  slope = (8 * (energy(given_damping + increment, 0.0_dp, [start(1), 0.0_dp]) - energy(given_damping - increment, 0.0_dp, [start(1), 0.0_dp])) &
       & - energy(given_damping + 2 * increment, 0.0_dp, [start(1), 0.0_dp]) + energy(given_damping - 2 * increment, 0.0_dp, [start(1), 0.0_dp])) / (12 * increment)

  if (abs(exact - recorded_energy) > 1.0e-11_dp) error stop ' FAIL : the reference differs from the number recorded'

  print '(a, 2es22.14)', ' the oscillator of Van der Pol, the reference of J and of dJ/de', exact, slope

  problem = motion + kappa * design % residual(damping - given_damping)

  degrees: do degree = 3, 5
     levels: do level = 1, 3

        if (allocated(omega % basis)) deallocate(omega % basis)

        allocate(omega % basis, source = polynomial(0.0_dp, final_time, 4 * 2 ** level, degree, 0))
        solution = problem % unknowns()
        call problem % minimize(solution, guess = rest)

        amount = objective % value(solution)
        values = amount % values()
        error(level)       = abs(values(1) - exact)
        amount             = kappa % value(solution)
        values             = amount % values()
        slope_error(level) = abs(-values(1) - slope)

     end do levels

     print '(a, i2, 2(3es10.2, a, f5.2, a))', '  degree', degree, error, ' order', log(error(2) / error(3)) / log(2.0_dp), '  |', &
          & slope_error, ' order', log(slope_error(2) / slope_error(3)) / log(2.0_dp), ''

     if (log(error(2) / error(3)) / log(2.0_dp) < 2 * (degree - 1) - 0.3_dp .and. error(3) > 1.0e-11_dp) error stop ' FAIL : the order of J'

     if (slope_error(3) > 1.0e-5_dp) error stop ' FAIL : dJ/de'

  end do degrees

  ! The damping of least J: the law that fixed the damping is removed.
  ! The first guess is the motion at the damping it fixed, since at rest
  ! the law does not read the damping
  problem      = motion
  given_motion = solution
  solution     = problem % unknowns()
  call problem % minimize(solution, guess = given_motion)
  amount = damping % value(solution)
  values = amount % values()

  print '(a, f14.10, es10.2)', ' the damping of least J, and its difference from the one recorded', values, values(1) - recorded_damping

  if (abs(values(1) - recorded_damping) > 1.0e-8_dp) error stop ' FAIL : the damping of least J'

  ! The second oscillator, and the spring, whose force both laws read
  second          = omega % unknown('w')
  force           = omega % unknown('f')
  stiffness       = design % unknown('k')
  lambda_second   = omega % unknown('lambda_w')
  lambda_force    = omega % unknown('lambda_f')
  nu_second       = first % unknown('nu_w')
  mu_second       = first % unknown('mu_w')
  kappa_stiffness = design % unknown('kappa_k')

  energy_sum = objective + integral((second ** 2 + second % derivative(instant) ** 2) / 2.0_dp, omega)
  problem         = energy_sum + lambda * omega % residual(u % derivative(instant, instant) - given_damping * (1.0_dp - u ** 2) * u % derivative(instant) + u + force) &
       & + nu * first % residual(u - start(1)) + mu * first % residual(u % derivative(instant)) &
       & + lambda_second * omega % residual(second % derivative(instant, instant) - given_damping * (1.0_dp - second ** 2) * second % derivative(instant) + second - force) &
       & + nu_second * first % residual(second - start(2)) + mu_second * first % residual(second % derivative(instant)) &
       & + lambda_force * omega % residual(force - stiffness * (u - second)) + kappa_stiffness * design % residual(stiffness - given_stiffness)

  rest = omega % residual(u - start(1)) + omega % residual(second - start(2)) + omega % residual(force - given_stiffness * (start(1) - start(2))) &
       & + design % residual(stiffness - given_stiffness)

  solution = problem % unknowns()
  call problem % minimize(solution, guess = rest)

  exact = energy(given_damping, given_stiffness, start)
  slope = (8 * (energy(given_damping, given_stiffness + increment, start) - energy(given_damping, given_stiffness - increment, start)) &
       & - energy(given_damping, given_stiffness + 2 * increment, start) + energy(given_damping, given_stiffness - 2 * increment, start)) / (12 * increment)

  amount = energy_sum % value(solution)
  values = amount % values()
  error(1)       = abs(values(1) - exact)
  amount         = kappa_stiffness % value(solution)
  values         = amount % values()
  slope_error(1) = abs(-values(1) - slope)

  print '(a, 2es22.14)', ' two oscillators and a spring, the reference of J and of dJ/dk', exact, slope
  print '(a, 2es10.2)', '  the errors of both', error(1), slope_error(1)

  if (error(1) > 1.0e-9_dp .or. slope_error(1) > 1.0e-8_dp) error stop ' FAIL : two oscillators and a spring'

  print '(a)', ' PASS : the oscillator of Van der Pol by the contract'

contains

  !=====================================================================!
  ! The objective of two oscillators joined by a spring, by the method
  ! of Runge and Kutta. A second oscillator that starts at zero without
  ! a spring stays there, so the same integration serves one alone.
  !=====================================================================!

  pure real(dp) function energy(damping_value, stiffness_value, start_values)

    real(dp), intent(in) :: damping_value, stiffness_value, start_values(2)
    integer , parameter  :: num_intervals = 4000   ! of the integration in time
    real(dp)             :: state(5), rate(5, 4), interval
    integer              :: item, stage

    interval = final_time / num_intervals
    state    = [start_values(1), 0.0_dp, start_values(2), 0.0_dp, 0.0_dp]
    rate     = 0.0_dp

    intervals: do item = 1, num_intervals
       stages: do stage = 1, 4

          associate (stage_state => state + merge(0.0_dp, merge(1.0_dp, 0.5_dp, stage == 4), stage == 1) * interval * rate(:, max(stage - 1, 1)))
            rate(:, stage) = [stage_state(2), damping_value * (1.0_dp - stage_state(1) ** 2) * stage_state(2) - stage_state(1) - stiffness_value * (stage_state(1) - stage_state(3)), &
                 &            stage_state(4), damping_value * (1.0_dp - stage_state(3) ** 2) * stage_state(4) - stage_state(3) + stiffness_value * (stage_state(1) - stage_state(3)), &
                 &            sum(stage_state(:4) ** 2) / 2]
          end associate

       end do stages

       state = state + interval * matmul(rate, [1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp]) / 6

    end do intervals

    energy = state(5)

  end function energy

end program van_der_pol
