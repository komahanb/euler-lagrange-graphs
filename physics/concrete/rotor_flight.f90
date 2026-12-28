!=====================================================================!
! A rotor with four blades in steady forward flight, at its trim. A
! blade bends and twists in the loads of the air. The rotor and the
! flight are those of the wind tunnel test HART-II: the radius is 2 m,
! the speed is 0.15 of that of the tip, the shaft is tilted aft by 4.5
! degrees and the thrust is 3300 N.
!
! A blade has two pieces, the arm from the pitch bearing to the root of
! the airfoil, and the airfoil. The airfoil is uniform, as measured. The
! arm is uniform with the two stiffnesses that give the first
! frequencies in bending and in twist of the measured table, 1.117 and
! 3.454 in a turn, and it bends by one cubic and twists linearly. The
! bearing holds the blade fixed in bending, and in twist by the spring
! of the control. These forms join by themselves, so no law is needed at
! an end of a piece.
!
! The laws of the blade are one statement, that the work in a virtual
! motion is zero over a turn. The work has the inertia, the tension of
! the turning blade, its pull on a section that is section_twist, the
! stiffnesses, the mass centre of a section away from its axis, and the
! air. The rate of every motion, integrated over the turn, is zero, so
! the motion repeats. The azimuth is zero where the blade is aft.
!
! The angle of the lift is that of the section less the ratio of the air
! across it to that in its plane, which is small. The lift rises with
! the speed of the air as Prandtl and Glauert state it. The inflow is
! that of Glauert for the thrust, and it grows from the front of the
! disk to its rear as Drees states it. The drag is a square function of
! the angle.
!
! The pitch is that of the section, plus a part with the cosine of the
! azimuth and a part with its sine. The trim fixes them: the thrust is
! as given, and the lift has no mean moment on the hub about its two
! axes. Two questions are asked, and they differ by one law:
!
!  the mean power of a blade that is section_twist by -8 degrees from
! the
!          axis to the tip, and its derivatives in the speed of the
!          flight and in that twist;
!      the pitch at every place of the airfoil that needs the least
!          power, and the derivative of that power in the speed.
!
! The least power is 0.6 per cent below the first. The trim of the test
! was 3.80 degrees at three quarters of the radius, and 1.92 and -1.34
! degrees with the cosine and the sine. Here it is 3.92, 0.88 and -0.50.
! The blade does not move in the plane of the disk here, and the wake is
! only the mean inflow.
!
! The reference is a separate computation of the same model, by 12
! cosines and sines in the azimuth and polynomials of the degree 11
! along the airfoil. The second derivative of the power is positive
! there in every change that the laws permit, so the power is a least
! one. The basis has 2 cells of the degree 6 in each coordinate. The
! power, its derivatives and the trim agree within 2.2e-4, and within
! 3e-5 with the degree 7, which takes twice the time. The twist of the
! tip at the least power agrees within 7.8e-4 only, for the power is
! almost the same with other twists near it.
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

  ! The units are the radius, the rate of the turn, and the mass of a
  ! metre of the airfoil. Of two values the first is that of the arm and
  ! the second that of the airfoil
  real(dp)                 , parameter           :: half_turn            = acos(-1.0_dp)                                                                                                              ! pi
  real(dp)                 , parameter           :: radius               = 2.0_dp                                                                                                                     ! of the rotor, in m
  real(dp)                 , parameter           :: turn_rate            = 109.0_dp                                                                                                                   ! in radians a second
  real(dp)                 , parameter           :: mass_unit            = 0.95_dp                                                                                                                    ! in kg/m
  real(dp)                 , parameter           :: stiffness_unit       = mass_unit * turn_rate ** 2 * radius ** 4                                                                                   ! in N m^2
  real(dp)                 , parameter           :: root_ratio           = 0.22_dp                                                                                                                    ! where the airfoil starts, over the radius
  real(dp)                 , parameter           :: arm_length           = root_ratio - 0.0375_dp                                                                                                     ! from the bearing, over the radius
  real(dp)                 , parameter           :: chord                = 0.121_dp / radius                                                                                                          ! over the radius
  real(dp)                 , parameter           :: mass(2)              = [1.6_dp, 0.95_dp] / mass_unit                                                                                              ! of a unit of length
  real(dp)                 , parameter           :: mass_moment(2)       = mass * [0.0015_dp, -0.0055_dp] / radius                                                                                    ! about the axis of a section, forward
  real(dp)                 , parameter           :: flat_inertia(2)      = [5.0e-5_dp, 1.7e-5_dp] / (mass_unit * radius ** 2)                                                                         ! of a section, of the places across its chord
  real(dp)                 , parameter           :: chord_inertia(2)     = [4.2e-4_dp, 7.3e-4_dp] / (mass_unit * radius ** 2)                                                                         ! of a section, of the places along its chord
  real(dp)                 , parameter           :: bending_stiffness(2) = [975.0_dp, 250.0_dp] / stiffness_unit                                                                                      ! across the chord
  real(dp)                 , parameter           :: twist_stiffness(2)   = [375.0_dp, 160.0_dp] / stiffness_unit                                                                                      ! about the axis
  real(dp)                 , parameter           :: pull_factor(2)       = [2.6e-4_dp, 4.65811965811966e-4_dp] / radius ** 2                                                                          ! the second moment of a section over its area
  real(dp)                 , parameter           :: control_stiffness    = 400.0_dp * radius / stiffness_unit                                                                                         ! of the spring at the bearing
  real(dp)                 , parameter           :: air_density          = 1.225_dp                                                                                                                   ! in kg/m^3
  real(dp)                 , parameter           :: air_factor           = air_density * chord * radius ** 2 / (2 * mass_unit)                                                                        ! of every load of the air
  real(dp)                 , parameter           :: tip_mach             = turn_rate * radius / 340.1_dp                                                                                              ! the speed of the tip over that of sound
  real(dp)                 , parameter           :: lift_slope           = 6.9146_dp * sqrt(1.0_dp - 0.4808_dp ** 2)                                                                                  ! of a section, in air at rest
  real(dp)                 , parameter           :: zero_lift            = -1.1_dp * half_turn / 180                                                                                                  ! the angle without lift
  real(dp)                 , parameter           :: moment_factor        = -0.0078_dp * chord                                                                                                         ! of a section, about a quarter of its chord
  real(dp)                 , parameter           :: axis_lead            = 0.00535_dp / radius                                                                                                        ! of the axis, before a quarter of the chord
  real(dp)                 , parameter           :: drag_factor(3)       = [0.01017_dp, -0.00252_dp, 0.2509_dp]                                                                                       ! of a section, of the powers 0, 1 and 2 of its angle
  real(dp)                 , parameter           :: tilt                 = 4.5_dp * half_turn / 180                                                                                                   ! of the shaft, aft
  real(dp)                 , parameter           :: thrust               = 3300.0_dp / (mass_unit * turn_rate ** 2 * radius ** 2)                                                                     ! of the four blades
  real(dp)                 , parameter           :: given_advance        = 0.15_dp                                                                                                                    ! the speed of the flight over that of the tip
  real(dp)                 , parameter           :: given_twist          = -8.0_dp * half_turn / 180                                                                                                  ! from the axis to the tip
  real(dp)                 , parameter           :: power_unit           = 4 * mass_unit * (turn_rate * radius) ** 3 / 1000                                                                           ! of the four blades, in kW
  real(dp)                 , parameter           :: tolerance            = 1.0e-3_dp                                                                                                                  ! of each number, relative
  integer                  , parameter           :: num_numbers(2)       = [7, 5]                                                                                                                     ! of each question
  character(len=*)         , parameter           :: number_name(7)       = ['power        ', 'tip_twist    ', 'kappa_advance', 'cosine_pitch ', 'sine_pitch   ', 'kappa_twist  ', 'collective   ']    ! as printed
  character(len=*)         , parameter           :: motion_name(6)       = ['joint_deflection', 'joint_slope     ', 'joint_twist     ', 'bearing_twist   ', 'blade_bend      ', 'blade_twist     ']   ! the last two along the airfoil too
  type(continuous_manifold)                      :: circle, line, design
  class(manifold)          , allocatable, target :: turn, blade, omega, start, tip
  class(field)             , allocatable         :: azimuth, place, advance, inflow, collective, twist, arm_pitch, section_pitch, control_pitch
  class(field)             , allocatable         :: level_speed, axial_speed, total_speed, downwash, tangential, normal, slope, incidence, lift, torque
  class(field)             , allocatable         :: movement, tip_twist, objective, solution, amount, quantity, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: question, item
  real(dp)                                       :: reference(7, 2), stationary_values(7)

  ! The power in kW, the mean twist of the tip in degrees, the
  ! derivative in the speed, the pitch with the cosine and with the
  ! sine, the derivative in the twist, and the pitch at three quarters
  ! of the radius
  reference(:, 1) = [19.156041901_dp, -1.654593867_dp, -118.717055_dp, 0.0153221896_dp, -0.0087234631_dp, -1.954566055_dp, 0.0684536891_dp]
  reference(:, 2) = [19.036106807_dp, -0.796216866_dp, -120.259464_dp, 0.0227527109_dp, -0.0159034373_dp, 0.0_dp, 0.0_dp]

  ! The turn, the airfoil, their product, and the ends of the airfoil
  azimuth = circle % coordinate('azimuth')
  turn    = circle % slice(circle % inequality(-azimuth) + circle % inequality(azimuth - 2 * half_turn))
  place   = line % coordinate('place')
  blade   = line % slice(line % inequality(root_ratio - place) + line % inequality(place - 1.0_dp))
  omega   = turn * blade
  start   = blade % slice(place - root_ratio)
  tip     = omega % slice(place - 1.0_dp)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0))

  advance       = design % unknown('advance')
  inflow        = design % unknown('inflow')
  collective    = design % unknown('collective')
  twist         = design % unknown('twist')
  arm_pitch     = design % unknown('arm_pitch')
  section_pitch = blade % unknown('section_pitch')
  control_pitch = design % unknown('cosine_pitch') * cosine(azimuth) + design % unknown('sine_pitch') * sine(azimuth)

  ! The stream in the plane of the disk and through it, and the air that
  ! comes down at each place, over the speed of the tip
  level_speed = cos(tilt) * advance
  axial_speed = inflow - sin(tilt) * advance
  total_speed = root(level_speed ** 2 + axial_speed ** 2)
  downwash    = axial_speed + inflow * place * (4.0_dp / 3 * (total_speed - axial_speed - 1.8_dp * level_speed ** 2 * total_speed) / level_speed * cosine(azimuth) &
       &      - 2.0_dp * level_speed * sine(azimuth))

  ! The air past a section, in its plane and across it
  movement   = deflection(2, '')
  tangential = place + level_speed * sine(azimuth)
  normal     = downwash + movement % derivative(azimuth) + level_speed * cosine(azimuth) * movement % derivative(place)

  ! The angle of the lift times the first speed, and the loads
  slope     = lift_slope / root(1.0_dp - (tip_mach * tangential) ** 2)
  incidence = (section_pitch + control_pitch + rotation(2, '') - zero_lift) * tangential - normal
  lift      = slope * incidence * tangential
  torque    = place * (drag_factor(1) * tangential ** 2 + drag_factor(2) * tangential * (incidence + zero_lift * tangential) &
       &    + drag_factor(3) * (incidence + zero_lift * tangential) ** 2 + slope * incidence * normal)
  objective = integral(power_unit * air_factor / (2 * half_turn) * torque, omega)
  tip_twist = integral(90 / half_turn ** 2 * rotation(2, ''), tip)

  ! The flight, the inflow, the pitch of the arm, and the motion that
  ! repeats after a turn
  laws = design % unknown('kappa_advance') * design % residual(advance - given_advance) &
       & + design % unknown('kappa_inflow') * design % residual(inflow * total_speed - thrust * mass_unit / (2 * half_turn * air_density * radius ** 2)) &
       & + start % unknown('lambda_arm') * start % residual(section_pitch - arm_pitch)

  motions: do item = 1, size(motion_name)

     call add_period(trim(motion_name(item)))
     call add_period('virtual_' // trim(motion_name(item)))

  end do motions

  questions: do question = 1, 2

     if (allocated(problem)) deallocate(problem, solution, rest)

     problem = objective + laws
     rest    = design % residual(advance - given_advance) + design % residual(inflow - 0.015_dp) + design % residual(arm_pitch - 0.07_dp) + blade % residual(section_pitch - 0.07_dp)

     ! The work of the two pieces and of the control in a virtual motion
     call problem % add(integral(virtual_work(1) + virtual_work(2), omega))
     call problem % add(integral(control_stiffness * motion('bearing_twist') * motion('virtual_bearing_twist'), turn))

     ! The trim: the thrust, and no moment on the hub about its two axes
     call problem % add(integral(design % unknown('kappa_thrust') * (lift - thrust / (4 * air_factor * (1.0_dp - root_ratio))) &
          & + (design % unknown('kappa_cosine') * cosine(azimuth) + design % unknown('kappa_sine') * sine(azimuth)) * place * lift, omega))

     ! The pitch of the first question; that of the second is free
     given_pitch: if (question == 1) then

        call problem % add(blade % unknown('lambda_pitch') * blade % residual(section_pitch - collective - twist * (place - 0.75_dp)))
        call problem % add(design % unknown('kappa_twist') * design % residual(twist - given_twist))
        call rest % add(design % residual(twist - given_twist) + design % residual(collective - 0.07_dp))

     end if given_pitch

     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     ! A derivative is the multiplier of its law, with its sign changed
     stationary_values = 0.0_dp

     numbers: do item = 1, num_numbers(question)

        if (allocated(quantity)) deallocate(quantity)

        if (item == 1) quantity = objective
        if (item == 2) quantity = tip_twist
        if (item > 2)  quantity = design % unknown(number_name(item))

        amount                  = quantity % value(solution)
        stationary_values(item) = merge(-1.0_dp, 1.0_dp, number_name(item)(1:5) == 'kappa') * sum(amount % values())

        print '(a, i2, 2x, a, f16.9, a, es9.1)', ' rotor in flight, question', question, number_name(item), stationary_values(item), '   relative error', abs(stationary_values(item) / reference(item, question) - 1.0_dp)

     end do numbers

     if (any(abs(stationary_values - reference(:, question)) > tolerance * abs(reference(:, question)))) error stop ' FAIL : the rotor in flight'

  end do questions

  print '(a)', ' PASS : the rotor in forward flight by the contract'

contains

  !=====================================================================!
  ! A part of the motion by its name: a field of the azimuth, and for
  ! the airfoil of the place too.
  !=====================================================================!

  impure function motion(name) result(amount)

    character(len=*), intent(in)  :: name
    class(field)    , allocatable :: amount

    parts: if (index(name, 'blade') > 0) then
       amount = omega % unknown(name)
    else
       amount = turn % unknown(name)
    end if parts

  end function motion

  !=====================================================================!
  ! Adds the law that a part of the motion repeats after a turn: its
  ! rate, integrated over the turn, is zero.
  !=====================================================================!

  impure subroutine add_period(name)

    character(len=*), intent(in)  :: name
    class(field)    , allocatable :: state

    state = motion(name)

    parts: if (index(name, 'blade') > 0) then
       call laws % add(blade % unknown('period_' // name) * omega % residual(state % derivative(azimuth)))
    else
       call laws % add(design % unknown('period_' // name) * turn % residual(state % derivative(azimuth)))
    end if parts

  end subroutine add_period

  !=====================================================================!
  ! The deflection of a piece. That of the arm is the cubic that starts
  ! at the bearing without a slope, and that of the airfoil goes on from
  ! the joint.
  !=====================================================================!

  impure function deflection(piece, prefix) result(amount)

    integer         , intent(in)  :: piece
    character(len=*), intent(in)  :: prefix
    class(field)    , allocatable :: amount, reach

    pieces: if (piece == 1) then

       reach  = (place - root_ratio) / (1.0_dp - root_ratio)
       amount = reach ** 2 * (3.0_dp - 2.0_dp * reach) * motion(prefix // 'joint_deflection') + arm_length * reach ** 2 * (reach - 1.0_dp) * motion(prefix // 'joint_slope')

    else

       reach  = place - root_ratio
       amount = motion(prefix // 'joint_deflection') + reach * motion(prefix // 'joint_slope') + reach ** 2 * motion(prefix // 'blade_bend')

    end if pieces

  end function deflection

  !=====================================================================!
  ! The angle by which the sections of a piece twist. That of the arm is
  ! linear, and that of the airfoil goes on from the joint.
  !=====================================================================!

  impure function rotation(piece, prefix) result(amount)

    integer         , intent(in)  :: piece
    character(len=*), intent(in)  :: prefix
    class(field)    , allocatable :: amount

    pieces: if (piece == 1) then
       amount = motion(prefix // 'bearing_twist') + (place - root_ratio) / (1.0_dp - root_ratio) * (motion(prefix // 'joint_twist') - motion(prefix // 'bearing_twist'))
    else
       amount = motion(prefix // 'joint_twist') + (place - root_ratio) * motion(prefix // 'blade_twist')
    end if pieces

  end function rotation

  !=====================================================================!
  ! The work of a piece in the virtual motion, for a unit of the place.
  ! The arm is read along the same place, from the bearing to the joint.
  !=====================================================================!

  impure function virtual_work(piece) result(work)

    integer     , intent(in)  :: piece
    class(field), allocatable :: work, position, tension, angle, state, section_twist, virtual_state, virtual_twist
    real(dp)                  :: scale

    ! The place of a section over the radius, the tension there, and the
    ! whole angle of the section
    pieces: if (piece == 1) then

       scale    = (1.0_dp - root_ratio) / arm_length
       position = root_ratio - arm_length + (place - root_ratio) / scale
       tension  = mass(2) * (1.0_dp - root_ratio ** 2) / 2 + mass(1) / 2 * (root_ratio ** 2 - position ** 2)
       angle    = arm_pitch + control_pitch + rotation(piece, '')

    else

       scale    = 1.0_dp
       position = place
       tension  = mass(2) / 2 * (1.0_dp - position ** 2)
       angle    = section_pitch + control_pitch + rotation(piece, '')

    end if pieces

    state         = deflection(piece, '')
    section_twist = rotation(piece, '')
    virtual_state = deflection(piece, 'virtual_')
    virtual_twist = rotation(piece, 'virtual_')

    ! The inertia
    work = -mass(piece) / scale * state % derivative(azimuth) * virtual_state % derivative(azimuth) &
         & - (chord_inertia(piece) + flat_inertia(piece)) / scale * angle % derivative(azimuth) * virtual_twist % derivative(azimuth) &
         & - mass_moment(piece) / scale * (angle % derivative(azimuth) * virtual_state % derivative(azimuth) + state % derivative(azimuth) * virtual_twist % derivative(azimuth))

    ! The turn of the rotor, which pulls the blade straight and the
    ! sections flat
    call work % add(scale * tension * state % derivative(place) * virtual_state % derivative(place) &
         & + (chord_inertia(piece) - flat_inertia(piece)) / scale * angle * virtual_twist &
         & + mass_moment(piece) * position * (state % derivative(place) * virtual_twist + angle * virtual_state % derivative(place)) &
         & + scale * pull_factor(piece) * tension * angle % derivative(place) * virtual_twist % derivative(place))

    ! The stiffnesses
    call work % add(scale ** 3 * bending_stiffness(piece) * state % derivative(place, place) * virtual_state % derivative(place, place) &
         & + scale * twist_stiffness(piece) * section_twist % derivative(place) * virtual_twist % derivative(place))

    ! The air, whose lift acts behind the axis
    if (piece == 2) call work % add(-air_factor * (lift * virtual_state + (moment_factor * tangential ** 2 - axis_lead * lift) * virtual_twist))

  end function virtual_work

end program rotor_flight
