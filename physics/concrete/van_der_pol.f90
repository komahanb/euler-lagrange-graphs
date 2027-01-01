!=====================================================================!
! The oscillator of Van der Pol, alone and joined to a second one:
!
!      u'' - e (1 - u ** 2) u' + u = 0,   u(0) = 2,   u'(0) = 0.
!
! The line of time is from 0 to 2, and the objective is the integral of
! (u ** 2 + u' ** 2) / 2. The damping e is the design. Five questions
! are asked of the one statement:
!
!      the motion at e = 1, its objective J and dJ/de;
!      the motion, the laws and the Lagrangian on the unisolvent points
!      of the basis, each restricted onto them and prolonged;
!      the damping of least J, once the law that fixes e is removed;
!      the motion of two oscillators, joined by a spring of stiffness k
!      whose force is a field, with J and dJ/dk;
!      the motions of a family of eight dampings, on a line of time to
!      6, first from the solution before and then with a network.
!
! The network learns the motion beside it, in one Lagrangian, and gives
! Newton the first guess of the next motion. It is a sum of ten units,
! each a function of time and of the damping that the law gives, times a
! weight. It keeps the products of its units with every motion before,
! so it learns from all of them and not from the last alone. The motion
! does not read the weights, so J and dJ/de do not change.
!
! From rest the eight motions take 638 steps of Newton and 12 s, from
! the solution before 152 steps and 2.6 s, and with the network 96 steps
! and 5 s. The first motion takes 33 of them, since nothing is learned
! yet, and the last three 5 each. So the network has the fewest steps,
! and the solution before the least time, since a step with ten weights
! costs more. A family of streams of a gas (gas_stream) takes 3 or 4
! steps from any start, so a network gained nothing there. It is not the
! default.
!
! The two oscillators have a network too, which learns three fields.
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
  use operation_lagrangian      , only : lagrangian, network, assignment(=)

  implicit none

  real(dp)                 , parameter           :: start(2)         = [2.0_dp, 1.0_dp]                                                   ! where the two oscillators start
  real(dp)                 , parameter           :: given_damping    = 1.0_dp                                                             ! e, where it is fixed
  real(dp)                 , parameter           :: given_stiffness  = 0.5_dp                                                             ! k, of the spring
  real(dp)                 , parameter           :: increment        = 1.0e-3_dp                                                          ! of the differences in e and in k
  real(dp)                 , parameter           :: recorded_energy  = 3.0969362409469_dp                                                 ! J of the first library
  real(dp)                 , parameter           :: recorded_damping = 1.4837523856_dp                                                    ! its damping of least J
  real(dp)                 , parameter           :: dampings(8)      = [0.5_dp, 2.7_dp, 1.3_dp, 3.5_dp, 2.1_dp, 0.8_dp, 3.0_dp, 1.6_dp]   ! e of the family
  type(continuous_manifold)                      :: time, design
  type(network)                                  :: learner, spring_learner
  class(manifold)          , allocatable, target :: omega, first, points
  class(field)             , allocatable         :: instant, u, damping, lambda, nu, mu, kappa, objective, solution, rest, given_motion, difference
  class(field)             , allocatable         :: second, force, stiffness, lambda_second, lambda_force, nu_second, mu_second, kappa_stiffness, energy_sum
  class(field)             , allocatable         :: nodal_solution, nodal_laws, amount, action
  class(lagrangian)        , allocatable         :: motion, problem, nodal_problem
  integer                                        :: degree, level
  integer                                        :: trial, member
  logical                                        :: is_learning                                                                           ! whether the network is beside the motion
  real(dp)                                       :: final_time                                                                            ! where the line of time ends
  real(dp)                                       :: error(3), slope_error(3), exact, slope, least_damping, distance
  real(dp)                                       :: slopes(size(dampings), 2)                                                             ! dJ/de of the family, from the solution before and with the network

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

        allocate(omega % basis, source = polynomial(0.0_dp, final_time, 4 * 2 ** level, degree, 0, is_locked = .true.))
        solution = problem % fields()
        call problem % minimize(solution, guess = rest)

        error(level)       = abs(total(objective) - exact)
        slope_error(level) = abs(-total(kappa) - slope)

     end do levels

     print '(a, i2, 2(3es10.2, a, f5.2, a))', '  degree', degree, error, ' order', log(error(2) / error(3)) / log(2.0_dp), '  |', &
          & slope_error, ' order', log(slope_error(2) / slope_error(3)) / log(2.0_dp), ''

     if (log(error(2) / error(3)) / log(2.0_dp) < 2 * (degree - 1) - 0.3_dp .and. error(3) > 1.0e-11_dp) error stop ' FAIL : the order of J'

     if (slope_error(3) > 1.0e-5_dp) error stop ' FAIL : dJ/de'

  end do degrees

  ! The motion on the unisolvent points of the basis, and back: the
  ! numbers are the same, and the errors of restriction and prolongation
  ! are zero
  points         = omega % basis % unisolvent_points(omega)
  nodal_solution = solution % restriction(points)
  difference     = nodal_solution % prolongation(omega)

  call difference % multiply(-1.0_dp)
  call difference % add(solution)

  print '(a, 4es10.2)', ' the motion on the points and back, its difference and the inverse, projection and adjoint errors', &
       & maxval(abs(difference % values())), omega % inverse_error(nodal_solution), omega % projection_error(solution), omega % adjoint_error(solution, nodal_solution)

  if (maxval(abs(difference % values())) > 0.0_dp) error stop ' FAIL : the motion, restricted and prolonged'

  if (omega % inverse_error(nodal_solution) > 0.0_dp) error stop ' FAIL : the inverse error of the motion'

  if (omega % projection_error(solution) > 0.0_dp) error stop ' FAIL : the projection error of the motion'

  if (omega % adjoint_error(solution, nodal_solution) > 1.0e-12_dp * omega % inner_product(solution, solution)) error stop ' FAIL : the adjoint error of the motion'

  ! The laws of the first guess on the points, and back: each gives the
  ! values that the laws give
  amount = problem % fields()
  call rest % provide_values(amount)

  nodal_laws = rest % restriction(points)
  action     = amount % restriction(points)
  call action % multiply(0.0_dp)
  call nodal_laws % provide_values(action)

  if (maxval(abs(action % values() - amount % values())) > 0.0_dp) error stop ' FAIL : the values that the laws give on the points'

  difference = nodal_laws % prolongation(omega)
  action     = problem % fields()
  call difference % provide_values(action)

  if (maxval(abs(action % values() - amount % values())) > 0.0_dp) error stop ' FAIL : the laws, restricted and prolonged'

  ! The Lagrangian on the points, and back: its value, its partial, its
  ! projection error and its minimum are those of the Lagrangian
  nodal_problem = problem % restriction(points)
  amount        = problem % value(solution)
  action        = nodal_problem % value(nodal_solution)

  if (abs(sum(action % values()) - sum(amount % values())) > 0.0_dp) error stop ' FAIL : the value of the Lagrangian on the points'

  amount = problem % partial(solution)
  action = nodal_problem % partial(nodal_solution)

  if (any(abs(action % values() - amount % values()) > 0.0_dp)) error stop ' FAIL : the partial of the Lagrangian on the points'

  if (abs(nodal_problem % projection_error(nodal_solution) - problem % projection_error(solution)) > 0.0_dp) error stop ' FAIL : the projection error on the points'

  action = nodal_problem % fields()
  call nodal_problem % minimize(action, guess = nodal_solution)

  if (maxval(abs(action % values() - nodal_solution % values())) > 1.0e-10_dp) error stop ' FAIL : the minimization on the points'

  difference = nodal_problem % prolongation(omega)
  action     = difference % partial(solution)

  if (any(abs(action % values() - amount % values()) > 0.0_dp)) error stop ' FAIL : the Lagrangian, restricted and prolonged'

  ! The damping of least J: the law that fixed the damping is removed.
  ! The first guess is the motion at the damping it fixed, since at rest
  ! the law does not read the damping
  problem      = motion
  given_motion = solution
  solution     = problem % fields()
  call problem % minimize(solution, guess = given_motion)
  least_damping = total(damping)

  print '(a, f14.10, es10.2)', ' the damping of least J, and its difference from the one recorded', least_damping, least_damping - recorded_damping

  if (abs(least_damping - recorded_damping) > 1.0e-8_dp) error stop ' FAIL : the damping of least J'

  ! The second oscillator, and the spring, whose force both laws read
  second          = omega % field('w')
  force           = omega % field('f')
  stiffness       = design % field('k')
  lambda_second   = omega % field('lambda_w')
  lambda_force    = omega % field('lambda_f')
  nu_second       = first % field('nu_w')
  mu_second       = first % field('mu_w')
  kappa_stiffness = design % field('kappa_k')

  energy_sum = objective + integral((second ** 2 + second % derivative(instant) ** 2) / 2.0_dp, omega)
  problem         = energy_sum + lambda * omega % residual(u % derivative(instant, instant) - given_damping * (1.0_dp - u ** 2) * u % derivative(instant) + u + force) &
       & + nu * first % residual(u - start(1)) + mu * first % residual(u % derivative(instant)) &
       & + lambda_second * omega % residual(second % derivative(instant, instant) - given_damping * (1.0_dp - second ** 2) * second % derivative(instant) + second - force) &
       & + nu_second * first % residual(second - start(2)) + mu_second * first % residual(second % derivative(instant)) &
       & + lambda_force * omega % residual(force - stiffness * (u - second)) + kappa_stiffness * design % residual(stiffness - given_stiffness)

  rest = omega % residual(u - start(1)) + omega % residual(second - start(2)) + omega % residual(force - given_stiffness * (start(1) - start(2))) &
       & + design % residual(stiffness - given_stiffness)

  solution = problem % fields()
  call problem % minimize(solution, guess = rest, given_network = spring_learner)
  call test_weights(spring_learner)

  exact = energy(given_damping, given_stiffness, start)
  slope = (8 * (energy(given_damping, given_stiffness + increment, start) - energy(given_damping, given_stiffness - increment, start)) &
       & - energy(given_damping, given_stiffness + 2 * increment, start) + energy(given_damping, given_stiffness - 2 * increment, start)) / (12 * increment)

  error(1)       = abs(total(energy_sum) - exact)
  slope_error(1) = abs(-total(kappa_stiffness) - slope)

  print '(a, 2es22.14)', ' two oscillators and a spring, the reference of J and of dJ/dk', exact, slope
  print '(a, 2es10.2)', '  the errors of both', error(1), slope_error(1)

  if (error(1) > 1.0e-9_dp .or. slope_error(1) > 1.0e-8_dp) error stop ' FAIL : two oscillators and a spring'

  ! A family of dampings on a longer line of time, from the solution
  ! before and then with a network beside the motion
  call state_motion(6.0_dp)

  allocate(omega % basis, source = polynomial(0.0_dp, final_time, 40, 5, 0, is_locked = .true.))

  trials: do trial = 1, 2

     is_learning = trial == 2

     family: do member = 1, size(dampings)

        problem = motion + kappa * design % residual(damping - dampings(member))

        ! The first motion of both starts from rest
        deallocate(given_motion)

        if (member == 1) allocate(given_motion, source = omega % residual(u - start(1)) + design % residual(damping - dampings(member)))
        if (member > 1)  allocate(given_motion, source = solution)

        solution = problem % fields()

        if (is_learning)       call problem % minimize(solution, guess = given_motion, given_network = learner)
        if (.not. is_learning) call problem % minimize(solution, guess = given_motion)

        ! The law of the weights, where one motion alone is learned
        if (is_learning .and. member == 1) call test_weights(learner)

        exact = energy(dampings(member), 0.0_dp, [start(1), 0.0_dp])
        error(1)              = abs(total(objective) - exact)
        slopes(member, trial) = -total(kappa)

        print '(a, f5.1, f14.9, es10.1, f14.9)', merge(' with the network, e, J, its error and dJ/de        ', ' from the solution before, e, J, its error and dJ/de', is_learning), &
             & dampings(member), total(objective), error(1), slopes(member, trial)

        if (error(1) > 1.0e-5_dp) error stop ' FAIL : a motion of the family'

     end do family
  end do trials

  ! The network beside the motion changes no derivative. Each solve ends
  ! where it is within the error of J, so what is allowed is as above
  if (any(abs(slopes(:, 2) - slopes(:, 1)) > 1.0e-5_dp)) error stop ' FAIL : dJ/de beside the network'

  ! What it learned: how far its output is from the last motion. Its ten
  ! weights fit all eight motions together, to 12 per cent of this one
  difference = learner % output(1) - u
  distance   = sqrt(total(integral(difference ** 2, omega)) / total(integral(u ** 2, omega)))

  print '(a, es10.2)', ' the network, its distance from the last motion over the motion', distance

  if (distance > 0.2_dp) error stop ' FAIL : what the network learned'

  print '(a)', ' PASS : the oscillator of Van der Pol by the contract'

contains

  !=====================================================================!
  ! States the motion on a line of time: its fields, its objective and
  ! its laws.
  !=====================================================================!

  impure subroutine state_motion(last_instant)

    real(dp), intent(in) :: last_instant   ! where the line of time ends

    final_time = last_instant

    ! The line of time, and its first instant
    instant = time % coordinate('t')
    omega   = time % slice(time % inequality(-instant) + time % inequality(instant - final_time))
    first   = omega % slice(instant)

    ! The fields: the motion, the damping, and the multipliers
    u       = omega % field('u')
    damping = design % field('e')
    lambda  = omega % field('lambda')
    nu      = first % field('nu')
    mu      = first % field('mu')
    kappa   = design % field('kappa')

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
  ! Tests the law of the weights of a network that learned this solution
  ! alone: against each unit, its output is each state that it learned.
  !=====================================================================!

  impure subroutine test_weights(tested)

    type(network), intent(in), target :: tested
    class(field) , allocatable        :: distance_field, response, product
    real(dp)                          :: largest_error
    integer                           :: state, item

    largest_error = 0.0_dp

    states: do state = 1, tested % states % num_laws()

       response = tested % output(state)

       associate (law => tested % states % law(state))

         if (allocated(distance_field)) deallocate(distance_field)

         distance_field = response - law % equation
       end associate

       units: do item = 1, tested % num_units

          if (allocated(product)) deallocate(product)

          response      = tested % unit(item)
          product       = response * distance_field
          largest_error = max(largest_error, abs(total(integral(product, omega)) + tested % least_product * tested % weights(item, state)))

       end do units
    end do states

    print '(a, i2, a, es10.2)', ' the law of the weights of a network,', tested % states % num_laws(), ' states, its largest error', largest_error

    if (largest_error > 1.0e-10_dp) error stop ' FAIL : the law of the weights'

  end subroutine test_weights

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
