!=====================================================================!
! A rotor with four blades in forward flight, at its trim. The rotor and
! the flight are those of the wind tunnel test HART-II: the radius is
! 2 m, the speed is 0.15 of that of the tip, the shaft is tilted aft by
! 5.3 degrees and the thrust is 3300 N.
!
! A blade is rigid. It flaps on a hinge at the axis with a spring, and
! with the azimuth as the time its flap obeys:
!
!      flap'' + 1.125 ** 2 flap = the moment of the lift.
!
! The azimuth is zero where the blade is aft. The motion is steady, so
! after one turn the flap and its rate are again those of the start,
! which are two free numbers. All blades have the same motion, one
! after another, so one blade is enough.
!
! The air passes a section in its plane and across it, and the angle of
! the lift is the pitch less the ratio of the two, which is small. The
! inflow is that of Glauert for the thrust, and it grows from the front
! of the disk to its rear as Drees states it. The drag is a square
! function of the angle.
!
! The pitch is that of the section, plus a part with the cosine of the
! azimuth and a part with its sine. These parts and the pitch of the
! whole blade are fixed by the trim: the thrust is as given, and the
! springs of the four blades have no moment on the hub. Two questions
! are asked of the one statement:
!
!      the mean power of a blade with a twist of -8 degrees from the
!          axis to the tip, and its derivatives in the speed of the
!          flight and in the twist;
!      the pitch at every place of the blade that needs the least
!          power, and the derivative of that power in the speed.
!
! The least power is 0.7 per cent below the first. The trim of the test
! was 3.80 degrees at three quarters of the radius, and 1.92 and -1.34
! degrees with the cosine and the sine. Here it is 3.90, 1.42 and -1.70.
!
! The reference is a separate computation, by a series of 8 cosines and
! sines in the azimuth and 30 points of Gauss along the blade. The
! second derivative of the power is positive there in every change that
! the laws permit, so the power is a least one.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program rotor_flight

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn      = acos(-1.0_dp)                                                                                            ! pi
  real(dp)                 , parameter           :: radius         = 2.0_dp                                                                                                   ! of the rotor, in m
  real(dp)                 , parameter           :: root_ratio     = 0.22_dp                                                                                                  ! where the airfoil starts, over the radius
  real(dp)                 , parameter           :: chord          = 0.121_dp                                                                                                 ! in m
  real(dp)                 , parameter           :: tip_speed      = 109.12_dp * radius                                                                                       ! in m/s
  real(dp)                 , parameter           :: air_density    = 1.225_dp                                                                                                 ! in kg/m^3
  real(dp)                 , parameter           :: lift_slope     = 5.73_dp                                                                                                  ! of a section, in its angle
  real(dp)                 , parameter           :: drag_factor(3) = [0.0081_dp, -0.0216_dp, 0.4_dp]                                                                          ! of a section, of the powers 0, 1 and 2 of its angle
  real(dp)                 , parameter           :: tilt           = 5.3_dp * half_turn / 180                                                                                 ! of the shaft, aft
  real(dp)                 , parameter           :: thrust         = 3300.0_dp                                                                                                ! of the four blades, in N
  real(dp)                 , parameter           :: flap_frequency = 1.125_dp                                                                                                 ! of a blade, in a turn
  real(dp)                 , parameter           :: flap_inertia   = 2.53_dp                                                                                                  ! of a blade about the axis, in kg m^2
  real(dp)                 , parameter           :: force_unit     = 2 * air_density * chord * lift_slope * radius * tip_speed ** 2                                           ! of the four blades, in N
  real(dp)                 , parameter           :: power_unit     = force_unit * tip_speed / lift_slope / 1000                                                               ! of the four blades, in kW
  real(dp)                 , parameter           :: moment_unit    = force_unit * radius ** 3 / (4 * flap_inertia * tip_speed ** 2)                                           ! of one blade, over its inertia
  real(dp)                 , parameter           :: given_advance  = 0.15_dp                                                                                                  ! the speed of the flight over that of the tip
  real(dp)                 , parameter           :: given_twist    = -8.0_dp * half_turn / 180                                                                                ! from the axis to the tip
  real(dp)                 , parameter           :: tolerance      = 1.0e-6_dp                                                                                                ! of each number, relative
  integer                  , parameter           :: num_numbers(2) = [6, 4]                                                                                                   ! of each question
  character(len=*)         , parameter           :: number_name(6) = ['power        ', 'kappa_advance', 'cosine_pitch ', 'sine_pitch   ', 'kappa_twist  ', 'collective   ']   ! of each result
  type(continuous_manifold)                      :: circle, line, design
  class(manifold)          , allocatable, target :: turn, blade, omega, first, last
  class(field)             , allocatable         :: azimuth, place, flap, flap_rate, start_flap, start_rate, advance, inflow, collective, twist, section_pitch
  class(field)             , allocatable         :: level_speed, axial_speed, total_speed, downwash, tangential, normal, incidence, lift, torque
  class(field)             , allocatable         :: objective, solution, amount, quantity, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: question, item
  real(dp)                                       :: reference(6, 2), stationary_values(6)

  ! The power in kW, its derivative in the speed, the pitch with the
  ! cosine and with the sine, the derivative in the twist, and the pitch
  ! at three quarters of the radius
  reference(:, 1) = [14.2785801927_dp, -132.0789445046_dp, 0.0247524828_dp, -0.0297385727_dp, -2.5880033317_dp, 0.0680786058_dp]
  reference(:, 2) = [14.1723130774_dp, -133.261285197_dp, 0.0250590477_dp, -0.0298027004_dp, 0.0_dp, 0.0_dp]

  ! The turn, the blade, their product, and the two ends of the turn
  azimuth = circle % coordinate('azimuth')
  turn    = circle % slice(circle % inequality(-azimuth) + circle % inequality(azimuth - 2 * half_turn))
  place   = line % coordinate('place')
  blade   = line % slice(line % inequality(root_ratio - place) + line % inequality(place - 1.0_dp))
  omega   = turn * blade
  first   = turn % slice(azimuth)
  last    = turn % slice(azimuth - 2 * half_turn)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 7, 0))

  flap       = turn % unknown('flap')
  flap_rate  = flap % derivative(azimuth)
  start_flap = design % unknown('start_flap')
  start_rate = design % unknown('start_rate')
  advance    = design % unknown('advance')
  inflow     = design % unknown('inflow')
  collective = design % unknown('collective')
  twist      = design % unknown('twist')

  ! The stream in the plane of the disk and through it, and the air that
  ! comes down at each place, over the speed of the tip
  level_speed = cos(tilt) * advance
  axial_speed = inflow - sin(tilt) * advance
  total_speed = root(level_speed ** 2 + axial_speed ** 2)
  downwash    = axial_speed + inflow * place * (4.0_dp / 3 * (total_speed - axial_speed - 1.8_dp * level_speed ** 2 * total_speed) / level_speed * cosine(azimuth) &
       &      - 2.0_dp * level_speed * sine(azimuth))

  ! The air past a section, in its plane and across it
  tangential = place + level_speed * sine(azimuth)
  normal     = downwash + place * flap_rate + level_speed * cosine(azimuth) * flap

  questions: do question = 1, 2

     if (allocated(laws)) deallocate(laws, problem, solution, rest, section_pitch, incidence, lift, torque, objective)

     if (question == 1) section_pitch = collective + twist * (place - 0.75_dp)
     if (question == 2) section_pitch = blade % unknown('section_pitch')

     ! The angle of the lift times the first speed, and the loads
     incidence = (section_pitch + design % unknown('cosine_pitch') * cosine(azimuth) + design % unknown('sine_pitch') * sine(azimuth)) * tangential - normal
     lift      = incidence * tangential
     torque    = place * (drag_factor(1) * tangential ** 2 + drag_factor(2) * lift + drag_factor(3) * incidence ** 2 + lift_slope * incidence * normal)
     objective = integral(power_unit / (2 * half_turn) * torque, omega)

     ! The flight, the inflow, and the flap that returns to its start
     laws = design % unknown('kappa_advance') * design % residual(advance - given_advance) &
          & + design % unknown('kappa_inflow') * design % residual(inflow * total_speed - thrust / (2 * half_turn * air_density * radius ** 2 * tip_speed ** 2)) &
          & + turn % unknown('lambda_flap') * omega % residual(flap_rate % derivative(azimuth) + flap_frequency ** 2 * flap - moment_unit * (1.0_dp - root_ratio) * place * lift) &
          & + first % unknown('first_flap') * first % residual(flap - start_flap) + first % unknown('first_rate') * first % residual(flap_rate - start_rate) &
          & + last % unknown('last_flap') * last % residual(flap - start_flap) + last % unknown('last_rate') * last % residual(flap_rate - start_rate)
     rest = design % residual(advance - given_advance) + design % residual(inflow - 0.015_dp)

     ! The given twist, or the pitch that is free at every place
     blades: if (question == 1) then

        call laws % add(design % unknown('kappa_twist') * design % residual(twist - given_twist))
        call rest % add(design % residual(twist - given_twist) + design % residual(collective - 0.07_dp))

     else
        call rest % add(blade % residual(section_pitch - 0.07_dp))
     end if blades

     ! The trim: the thrust, and no moment on the hub about its two axes
     problem = objective + laws
     call problem % add(integral(design % unknown('kappa_thrust') * (lift - thrust / (force_unit * (1.0_dp - root_ratio))) &
          & + (design % unknown('kappa_cosine') * cosine(azimuth) + design % unknown('kappa_sine') * sine(azimuth)) * flap, omega))

     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())

     ! A derivative is the multiplier of its law, with its sign changed
     numbers: do item = 2, num_numbers(question)

        if (allocated(quantity)) deallocate(quantity)

        quantity                = design % unknown(trim(number_name(item)))
        amount                  = quantity % value(solution)
        stationary_values(item) = merge(-1.0_dp, 1.0_dp, number_name(item)(1:5) == 'kappa') * sum(amount % values())

     end do numbers

     lines: do item = 1, num_numbers(question)
        print '(a, i2, 2x, a, f17.10, a, es9.1)', ' rotor in flight, question', question, number_name(item), stationary_values(item), '   relative error', abs(stationary_values(item) / reference(item, question) - 1.0_dp)
     end do lines

     if (any(abs(stationary_values - reference(:, question)) > tolerance * abs(reference(:, question)) .and. [(item <= num_numbers(question), item = 1, 6)])) error stop ' FAIL : the rotor in flight'

  end do questions

  print '(a)', ' PASS : the rotor in forward flight by the contract'

end program rotor_flight
