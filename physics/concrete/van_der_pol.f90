!=====================================================================!
! The oscillator of Van der Pol, alone and joined to a second one:
!
!      u'' - e (1 - u ** 2) u' + u = 0,   u(0) = 2,   u'(0) = 0.
!
! The line of time is from 0 to 2, and the objective is the integral of
! (u ** 2 + u' ** 2) / 2. The damping e is the design. Four questions
! are asked of the one statement:
!
!      the motion at e = 1, its objective J and dJ/de;
!      the damping of least J, once the law that fixes e is removed;
!      the motion of two oscillators, joined by a spring of stiffness k
!      whose force is an unknown, with J and dJ/dk;
!      the motions of a family of eight dampings, on a line of time to
!      6, first from rest and then with a network beside the motion.
!
! The motion and the network are two parts of one Lagrangian, and are
! found together. The network is a sum of ten units, each a function of
! time and of e, times a weight. Its law is that it equals the motion,
! against each of its units, and the multiplier of this law is a network
! too. Nothing in the objective reads the weights, so the multiplier is
! zero, and the motion and dJ/de are those without the network.
!
! The motion teaches the network, and the network helps the next motion:
! its value at the next e is the first guess of Newton. It keeps the
! motions before by the products of its units, so it learns from all of
! them and not from the last alone. The steps of Newton fall from 638 to
! 77, of which 33 are those of the first motion, where there is nothing
! learned yet, and the time from 11 s to 5 s. On a line of time to 4 the
! steps fall from 133 to 48, but the time rises from 1.5 s to 2.5 s: a
! step with ten weights costs more, and a start from rest is not far.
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
  use operation_field_functions , only : integral, hyperbolic_tangent => tanh
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: start(2)         = [2.0_dp, 1.0_dp]                                                   ! where the two oscillators start
  real(dp)                 , parameter           :: given_damping    = 1.0_dp                                                             ! e, where it is fixed
  real(dp)                 , parameter           :: given_stiffness  = 0.5_dp                                                             ! k, of the spring
  real(dp)                 , parameter           :: increment        = 1.0e-3_dp                                                          ! of the differences in e and in k
  real(dp)                 , parameter           :: recorded_energy  = 3.0969362409469_dp                                                 ! J of the first library
  real(dp)                 , parameter           :: recorded_damping = 1.4837523856_dp                                                    ! its damping of least J
  integer                  , parameter           :: num_units        = 10                                                                 ! of the network
  real(dp)                 , parameter           :: dampings(8)      = [0.5_dp, 2.7_dp, 1.3_dp, 3.5_dp, 2.1_dp, 0.8_dp, 3.0_dp, 1.6_dp]   ! e of the family
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: omega, first
  class(field)             , allocatable         :: instant, u, damping, lambda, nu, mu, kappa, objective, solution, rest, given_motion
  class(field)             , allocatable         :: remembered, second, force, stiffness, lambda_second, lambda_force, nu_second, mu_second, kappa_stiffness, energy_sum
  class(lagrangian)        , allocatable         :: motion, fixed_motion, problem
  integer                                        :: degree, level
  integer                                        :: trial, member, item, other
  logical                                        :: is_learning                                                                           ! whether the network is beside the motion
  real(dp)                                       :: final_time                                                                            ! where the line of time ends
  real(dp)                                       :: error(3), slope_error(3), exact, slope, least_damping
  real(dp)                                       :: slopes(size(dampings), 2)                                                             ! dJ/de of the family, from rest and with the network
  real(dp)                                       :: weights(num_units)                                                                    ! of the network, after the last motion
  real(dp)                                       :: products(num_units, num_units)                                                        ! of its units, summed over the motions before

  call state_motion(2.0_dp)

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

        error(level)       = abs(total(objective) - exact)
        slope_error(level) = abs(-total(kappa) - slope)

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
  least_damping = total(damping)

  print '(a, f14.10, es10.2)', ' the damping of least J, and its difference from the one recorded', least_damping, least_damping - recorded_damping

  if (abs(least_damping - recorded_damping) > 1.0e-8_dp) error stop ' FAIL : the damping of least J'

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

  error(1)       = abs(total(energy_sum) - exact)
  slope_error(1) = abs(-total(kappa_stiffness) - slope)

  print '(a, 2es22.14)', ' two oscillators and a spring, the reference of J and of dJ/dk', exact, slope
  print '(a, 2es10.2)', '  the errors of both', error(1), slope_error(1)

  if (error(1) > 1.0e-9_dp .or. slope_error(1) > 1.0e-8_dp) error stop ' FAIL : two oscillators and a spring'

  ! A family of dampings on a longer line of time, from rest and then
  ! with a network beside the motion
  call state_motion(6.0_dp)

  allocate(omega % basis, source = polynomial(0.0_dp, final_time, 40, 5, 0))

  trials: do trial = 1, 2

     is_learning = trial == 2
     weights     = 0.0_dp
     products    = 0.0_dp

     family: do member = 1, size(dampings)

        fixed_motion = motion + kappa * design % residual(damping - dampings(member))
        problem      = fixed_motion
        rest         = omega % residual(u - start(1)) + design % residual(damping - dampings(member))

        if (is_learning) call add_network()

        solution = problem % unknowns()
        call problem % minimize(solution, guess = rest)

        exact = energy(dampings(member), 0.0_dp, [start(1), 0.0_dp])
        error(1)              = abs(total(objective) - exact)
        slopes(member, trial) = -total(kappa)

        print '(a, f5.1, f14.9, es10.1, f14.9)', merge(' with the network, e, J, its error and dJ/de', ' from rest, e, J, its error and dJ/de       ', is_learning), &
             & dampings(member), total(objective), error(1), slopes(member, trial)

        if (error(1) > 1.0e-5_dp) error stop ' FAIL : a motion of the family'

        if (is_learning) call read_network()

     end do family
  end do trials

  ! The network is one of the unknowns, and changes no derivative
  if (any(abs(slopes(:, 2) - slopes(:, 1)) > 1.0e-6_dp)) error stop ' FAIL : dJ/de beside the network'

  print '(a)', ' PASS : the oscillator of Van der Pol by the contract'

contains

  !=====================================================================!
  ! States the motion on a line of time: its unknowns, its objective and
  ! its laws.
  !=====================================================================!

  impure subroutine state_motion(last_instant)

    real(dp), intent(in) :: last_instant   ! where the line of time ends

    final_time = last_instant

    ! The line of time, and its first instant
    instant = time % coordinate('t')
    omega   = time % slice(time % inequality(-instant) + time % inequality(instant - final_time))
    first   = omega % slice(instant)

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

  end subroutine state_motion

  !=====================================================================!
  ! The integral of a quantity at the solution, or its number.
  !=====================================================================!

  impure real(dp) function total(quantity)

    class(field), intent(in)  :: quantity
    class(field), allocatable :: amount

    amount = quantity % value(solution)
    total  = sum(amount % values())

  end function total

  !=====================================================================!
  ! Adds the network to the problem and to its first guess.
  !=====================================================================!

  impure subroutine add_network()

    ! The network is the motion, against each of its own units
    problem = integral(network('multiplier_', dampings(member)) * (start(1) + network('weight_', dampings(member)) - u), omega) + fixed_motion

    ! It keeps what it learned of the motions before
    memories: do item = 1, num_units

       remembered = 1.0e-6_dp * (unit_unknown('weight_', item) - weights(item))

       others: do other = 1, num_units
          call remembered % add(products(item, other) * (unit_unknown('weight_', other) - weights(other)))
       end do others

       call problem % add(unit_unknown('multiplier_', item) * design % residual(remembered))

    end do memories

    if (member == 1) return

    ! The first guess is what it tells of this damping
    rest = omega % residual(u - start(1) - network('weight_', dampings(member))) + design % residual(damping - dampings(member))

    guesses: do item = 1, num_units
       call rest % add(design % residual(unit_unknown('weight_', item) - weights(item)))
    end do guesses

  end subroutine add_network

  !=====================================================================!
  ! Reads the weights of the network, and adds the products of its units
  ! at this damping to those before.
  !=====================================================================!

  impure subroutine read_network()

    all_units: do item = 1, num_units

       weights(item) = total(unit_unknown('weight_', item))

       others: do other = 1, item

          products(item, other) = products(item, other) + omega % inner_product(unit(item, dampings(member)), unit(other, dampings(member)))
          products(other, item) = products(item, other)

       end do others
    end do all_units

    print '(a, es9.1, a, es9.1)', '   its distance from the motion', sqrt(total(integral((start(1) + network('weight_', dampings(member)) - u) ** 2, omega))), &
         & ', its multiplier', maxval([(abs(total(unit_unknown('multiplier_', item))), item = 1, num_units)])

  end subroutine read_network

  !=====================================================================!
  ! A unit of the network at a damping: a step in time, whose place
  ! moves with the damping. It is zero with its slope at the start.
  !=====================================================================!

  impure function unit(item, damping_value) result(response)

    integer     , intent(in)  :: item
    real(dp)    , intent(in)  :: damping_value
    class(field), allocatable :: response
    real(dp)                  :: steepness, shift, drift

    ! The three numbers of each unit are spread evenly, and not trained
    steepness = 12 * modulo(item * 0.7549_dp, 1.0_dp) - 6
    drift     = (3 * modulo(item * 0.5698_dp, 1.0_dp) - 1.5_dp) / 3.5_dp
    shift     = -steepness * modulo(item * 0.4386_dp, 1.0_dp)
    response  = (instant / final_time) ** 2 * hyperbolic_tangent(steepness * instant / final_time + (shift + drift * (damping_value - 0.5_dp)))

  end function unit

  !=====================================================================!
  ! The units at a damping, each times its unknown of this name, summed.
  !=====================================================================!

  impure function network(name, damping_value) result(response)

    character(len=*), intent(in)  :: name
    real(dp)        , intent(in)  :: damping_value
    class(field)    , allocatable :: response
    integer                       :: item

    response = 0.0_dp * instant

    units: do item = 1, num_units
       call response % add(unit_unknown(name, item) * unit(item, damping_value))
    end do units

  end function network

  !=====================================================================!
  ! The unknown of a unit, of the weights or of their multipliers.
  !=====================================================================!

  impure function unit_unknown(name, item) result(unknown)

    character(len=*), intent(in)  :: name
    integer         , intent(in)  :: item
    class(field)    , allocatable :: unknown
    character(len=2)              :: digits

    write(digits, '(i0)') item
    unknown = design % unknown(name // trim(digits))

  end function unit_unknown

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
