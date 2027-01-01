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
! The blade bends out of the plane of the disk, and in it, which is its
! lag. The arm bends in the plane by a stiffness that gives the
! published first frequency, 0.782 in a turn. The second is then 4.64,
! and the published one is 4.59. The blade is set up from the disk by
! 2.5 degrees.
!
! The laws of the blade are one statement, that the work in a virtual
! motion is zero over a turn. The work has the inertia, the tension of
! the turning blade, its pull on a section that is twisted, the
! stiffnesses about the two axes of a section, which turn with its
! pitch, the mass centre of a section away from its axis, and the air.
! A blade that moves forward in the plane turns faster, so its tension
! grows by twice the momentum outboard. The rate of every motion,
! integrated over the turn, is zero, so the motion repeats. The azimuth
! is zero where the blade is aft.
!
! The angle of the lift is that of the section less the ratio of the air
! across it to that in its plane, which is small. A section that turns
! about its axis meets the air as at three quarters of its chord, and
! the air that moves with the section loads it too, both as Theodorsen
! states them. The inclined blade turns its sections about their axes,
! since the rotor turns. The lift follows the motion at once: the delay
! by the wake of a section is left out. The lift rises with the speed of
! the air as Prandtl and Glauert state it. The drag is a square function
! of the angle.
!
! The wake brings air down through the disk. This is the mean flow of a
! loaded disk, as Peters and He state it: the lift has a moment by each
! of fifteen shapes, polynomials in the place times a cosine or a sine
! of up to twice the azimuth, and the flow is a sum of the same shapes.
! The wake is carried by the stream, whose part through the disk is the
! inflow of Glauert for the thrust, and its inclination joins shapes of
! unlike harmonics. Each moment is a number with a law. For a given load
! this flow was compared with that of rings of vortices behind light
! blades. At 0.35 of the radius its part with the cosine is 0.72 of the
! one here for 8 blades, and 0.88 for 16.
!
! The pitch is that of the section, plus a part with the cosine of the
! azimuth and a part with its sine. The trim fixes them: the thrust is
! as given, and the lift has the mean moments on the hub to which the
! test was trimmed, 20 N m with the cosine and -20 N m with the sine.
! Two questions are asked:
!
!      the mean power of a blade that is twisted by -8 degrees from the
!          axis to the tip, and its derivatives in the speed of the
!          flight and in that twist;
!      the pitch at every place of the airfoil that needs the least
!          power, and the derivative of that power in the speed. The
!          arm keeps its pitch of the first question, in that derivative
!          too. With the pitch of the arm tied to that of the airfoil,
!          there is no least power at a pitch of a few degrees: the
!          pitch beside the arm grows with every degree of the basis.
!
! The power is 19.05 kW, and the least one 18.39 kW. The second is a
! test of the statement and not a blade to build, since it depends on
! the number of shapes: other sets give 18.07 to 18.73 kW. The mean flow
! leaves out the passing of the four blades. In the separate computation
! this adds 0.9 to 1.0 kW with the largest sets of shapes, and 0.5 to
! 3.4 kW with smaller ones, so it is not settled. The derivative in the
! twist changes with it from -6 to about -2.5, and the best twist of a
! blade that is twisted evenly from 4 to about -6 degrees.
!
! Against the test: the trim was 3.80 degrees at three quarters of the
! radius, and 1.92 and -1.34 degrees with the cosine and the sine. Here
! it is 3.86, 1.76 and -0.95. An inflow that grows evenly from the front
! of the disk to its rear, as Drees states it, gives 0.79 with the
! cosine. The part once in a turn of the bend at the tip is 11.3 mm,
! highest at 250 degrees. In the test it was 16.0 mm at 281, and with
! the inflow of Drees it is 19.2 mm at 289, so here the wake does not
! bring it closer. That of the lag is 7.3 mm, most aft at 195 degrees.
! The four blades of the test had 8.6 to 10.2 mm at 195 to 198 degrees.
! The mean lag does not agree: it is 3.9 mm forward here, and about 37
! mm aft in the test. Other computations of this test have a like
! offset, of a third of the chord.
!
! The work leaves out small loads of the mass centre and of the inertia
! of a section in the lag, and the inertia of the air that turns with a
! section. The air is that at the radius of a level blade. By the places
! of all particles of the blade, with the air at those places, the power
! is 9e-4 smaller, relative, and the pitch differs by 0.01 degrees. The
! weight is left out too: it would change the pitch by 0.03 degrees. The
! power leaves out the torque about the shaft of the moment of an
! inclined section, of the lift in the lag, and of the lift tilted by
! the turn of a section: together 1.7e-3 of it.
!
! The reference is a separate computation, whose loads of the blade are
! the slopes of one energy. The first question has 12 cosines and sines
! in the azimuth, and polynomials of the degree 11 along the airfoil.
! The second has 8 of them, the same polynomials, and a pitch of the
! degree 9. The second derivative of the power is positive there in
! every change that the laws permit, so the power is a least one. With
! 91 numbers in place of 15 it has 18.83 kW, and 3.90, 1.74 and -0.91
! degrees.
!
! The basis has 2 cells of the degree 6 in each coordinate. The power
! agrees with the reference within 2e-4, and every other number that is
! tested within 7e-3. A second minimization that starts from the
! solution changes them by 3e-3 at most and does not bring them closer,
! so the basis is the likely cause. Finer ones were not run. The twist
! of the tip at the least power is not tested, since the reference still
! moves by 3e-3.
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
  real(dp)                 , parameter           :: half_turn                  = acos(-1.0_dp)                                                                                                                                                                                                              ! pi
  real(dp)                 , parameter           :: radius                     = 2.0_dp                                                                                                                                                                                                                     ! of the rotor, in m
  real(dp)                 , parameter           :: turn_rate                  = 109.0_dp                                                                                                                                                                                                                   ! in radians a second
  real(dp)                 , parameter           :: mass_unit                  = 0.95_dp                                                                                                                                                                                                                    ! in kg/m
  real(dp)                 , parameter           :: stiffness_unit             = mass_unit * turn_rate ** 2 * radius ** 4                                                                                                                                                                                   ! in N m^2
  real(dp)                 , parameter           :: root_ratio                 = 0.22_dp                                                                                                                                                                                                                    ! where the airfoil starts, over the radius
  real(dp)                 , parameter           :: arm_length                 = root_ratio - 0.0375_dp                                                                                                                                                                                                     ! from the bearing, over the radius
  real(dp)                 , parameter           :: chord                      = 0.121_dp / radius                                                                                                                                                                                                          ! over the radius
  real(dp)                 , parameter           :: mass(2)                    = [1.6_dp, 0.95_dp] / mass_unit                                                                                                                                                                                              ! of a unit of length
  real(dp)                 , parameter           :: mass_moment(2)             = mass * [0.0015_dp, -0.0055_dp] / radius                                                                                                                                                                                    ! about the axis of a section, forward
  real(dp)                 , parameter           :: flat_inertia(2)            = [5.0e-5_dp, 1.7e-5_dp] / (mass_unit * radius ** 2)                                                                                                                                                                         ! of a section, of the places across its chord
  real(dp)                 , parameter           :: chord_inertia(2)           = [4.2e-4_dp, 7.3e-4_dp] / (mass_unit * radius ** 2)                                                                                                                                                                         ! of a section, of the places along its chord
  real(dp)                 , parameter           :: bending_stiffness(2)       = [975.0_dp, 250.0_dp] / stiffness_unit                                                                                                                                                                                      ! across the chord
  real(dp)                 , parameter           :: lag_stiffness(2)           = [4760.0_dp, 5200.0_dp] / stiffness_unit                                                                                                                                                                                    ! along the chord
  real(dp)                 , parameter           :: twist_stiffness(2)         = [375.0_dp, 160.0_dp] / stiffness_unit                                                                                                                                                                                      ! about the axis
  real(dp)                 , parameter           :: pull_factor(2)             = [2.6e-4_dp, 4.65811965811966e-4_dp] / radius ** 2                                                                                                                                                                          ! the second moment of a section over its area
  real(dp)                 , parameter           :: control_stiffness          = 400.0_dp * radius / stiffness_unit                                                                                                                                                                                         ! of the spring at the bearing
  real(dp)                 , parameter           :: air_density                = 1.225_dp                                                                                                                                                                                                                   ! in kg/m^3
  real(dp)                 , parameter           :: air_factor                 = air_density * chord * radius ** 2 / (2 * mass_unit)                                                                                                                                                                        ! of every load of the air
  real(dp)                 , parameter           :: tip_mach                   = turn_rate * radius / 340.1_dp                                                                                                                                                                                              ! the speed of the tip over that of sound
  real(dp)                 , parameter           :: lift_slope                 = 6.9146_dp * sqrt(1.0_dp - 0.4808_dp ** 2)                                                                                                                                                                                  ! of a section, in air at rest
  real(dp)                 , parameter           :: zero_lift                  = -1.1_dp * half_turn / 180                                                                                                                                                                                                  ! the angle without lift
  real(dp)                 , parameter           :: moment_factor              = -0.0078_dp * chord                                                                                                                                                                                                         ! of a section, about a quarter of its chord
  real(dp)                 , parameter           :: axis_lead                  = 0.00535_dp / radius                                                                                                                                                                                                        ! of the axis, before a quarter of the chord
  real(dp)                 , parameter           :: axis_middle                = axis_lead + chord / 4                                                                                                                                                                                                      ! of the axis, before the middle of the chord
  real(dp)                 , parameter           :: air_mass                   = half_turn * chord / 2                                                                                                                                                                                                      ! that moves with a section, over the factor of the loads
  real(dp)                 , parameter           :: drag_factor(3)             = [0.01017_dp, -0.00252_dp, 0.2509_dp]                                                                                                                                                                                       ! of a section, of the powers 0, 1 and 2 of its angle
  real(dp)                 , parameter           :: precone                    = 2.5_dp * half_turn / 180                                                                                                                                                                                                   ! by which the blade is set up from the disk
  real(dp)                 , parameter           :: tilt                       = 4.5_dp * half_turn / 180                                                                                                                                                                                                   ! of the shaft, aft
  real(dp)                 , parameter           :: thrust                     = 3300.0_dp / (mass_unit * turn_rate ** 2 * radius ** 2)                                                                                                                                                                     ! of the four blades
  real(dp)                 , parameter           :: hub_moment(2)              = [20.0_dp, -20.0_dp] / (mass_unit * turn_rate ** 2 * radius ** 3)                                                                                                                                                           ! of the lift at its place, by the cosine and by the sine
  real(dp)                 , parameter           :: given_advance              = 0.15_dp                                                                                                                                                                                                                    ! the speed of the flight over that of the tip
  real(dp)                 , parameter           :: given_twist                = -8.0_dp * half_turn / 180                                                                                                                                                                                                  ! from the axis to the tip
  real(dp)                 , parameter           :: power_unit                 = 4 * mass_unit * (turn_rate * radius) ** 3 / 1000                                                                                                                                                                           ! of the four blades, in kW
  real(dp)                 , parameter           :: tolerance(10)              = [1.0e-3_dp, spread(1.0e-2_dp, 1, 9)]                                                                                                                                                                                       ! of the power, and of the other numbers
  integer                  , parameter           :: num_numbers(2)             = [10, 7]                                                                                                                                                                                                                    ! of each question
  character(len=*)         , parameter           :: number_name(10)            = ['power        ', 'tip_lag      ', 'cosine_lag   ', 'sine_lag     ', 'kappa_advance', 'cosine_pitch ', 'sine_pitch   ', 'tip_twist    ', 'kappa_twist  ', 'collective   ']                                                 ! as printed
  integer                  , parameter           :: num_shapes                 = 15                                                                                                                                                                                                                         ! of the flow of the wake
  integer                  , parameter           :: num_cosine_shapes          = 9                                                                                                                                                                                                                          ! the first of them, the others have a sine
  integer                  , parameter           :: shape_harmonic(num_shapes) = [0, 0, 0, 1, 1, 1, 2, 2, 2, 1, 1, 1, 2, 2, 2]                                                                                                                                                                              ! in the azimuth
  integer                  , parameter           :: shape_order(num_shapes)    = [1, 3, 5, 2, 4, 6, 3, 5, 7, 2, 4, 6, 3, 5, 7]                                                                                                                                                                              ! one more than the degree in the place
  character(len=*)         , parameter           :: motion_name(9)             = ['joint_deflection    ', 'joint_slope         ', 'blade_bend          ', 'lag_joint_deflection', 'lag_joint_slope     ', 'lag_blade_bend      ', 'joint_twist         ', 'bearing_twist       ', 'blade_twist         ']   ! those of the blade along the airfoil too
  type(continuous_manifold)                      :: circle, line, design
  class(manifold)          , allocatable, target :: turn, blade, omega, start, tip
  class(field)             , allocatable         :: azimuth, place, advance, inflow, collective, twist, arm_pitch, section_pitch, control_pitch
  class(field)             , allocatable         :: level_speed, axial_speed, total_speed, downwash, tangential, normal, slope, incidence, lift, drag, section_angle, section_rate, air_momentum, moment_arm
  class(field)             , allocatable         :: movement, lag, objective, solution, amount, quantity, rest
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: question, item
  real(dp)                                       :: reference(10, 2), stationary_values(10, 2), given_arm_pitch

  ! The power in kW; the lag of the tip over the radius, forward, by
  ! its mean and by its parts with the cosine and the sine; the
  ! derivative in the speed; the pitch with the cosine and with the
  ! sine; the mean twist of the tip in degrees; the derivative in the
  ! twist; and the pitch at three quarters of the radius
  reference(:, 1)  = [19.0419883352_dp, 0.0019654859_dp, 0.0035389618_dp, 0.0009799946_dp, -123.2641709_dp, 0.0307440131_dp, -0.0165810392_dp, -1.634993389_dp, -5.95547144_dp, 0.0674484511_dp]
  reference(:7, 2) = [18.3910228724_dp, 0.0018211201_dp, 0.0034533257_dp, 0.0005861410_dp, -145.7254667_dp, 0.0312932081_dp, -0.0104481864_dp]
  reference(8:, 2) = 0.0_dp

  ! The turn, the airfoil, their product, and the ends of the airfoil
  azimuth = circle % coordinate('azimuth')
  turn    = circle % slice(circle % inequality(-azimuth) + circle % inequality(azimuth - 2 * half_turn))
  place   = line % coordinate('place')
  blade   = line % slice(line % inequality(root_ratio - place) + line % inequality(place - 1.0_dp))
  omega   = turn * blade
  start   = blade % slice(place - root_ratio)
  tip     = omega % slice(place - 1.0_dp)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0, is_locked = .true.))

  advance       = design % field('advance')
  inflow        = design % field('inflow')
  collective    = design % field('collective')
  twist         = design % field('twist')
  arm_pitch     = design % field('arm_pitch')
  section_pitch = blade % field('section_pitch')
  control_pitch = design % field('cosine_pitch') * cosine(azimuth) + design % field('sine_pitch') * sine(azimuth)

  ! The mean stream in the plane of the disk and through it, which
  ! carries the wake, and the air that comes down at each place, over
  ! the speed of the tip
  level_speed = cos(tilt) * advance
  axial_speed = inflow - sin(tilt) * advance
  total_speed = root(level_speed ** 2 + axial_speed ** 2)
  downwash    = wake_downwash() - sin(tilt) * advance

  ! The air past a section, in its plane and across it
  movement   = deflection(2, '')
  lag        = deflection(2, 'lag_')
  tangential = place + level_speed * sine(azimuth) + lag % derivative(azimuth) + level_speed * cosine(azimuth) * lag % derivative(place)
  normal     = downwash + movement % derivative(azimuth) + level_speed * cosine(azimuth) * (precone + movement % derivative(place))

  ! The angle of a section, and the rate at which it turns about its
  ! axis, which has a part of the turn of the rotor where the blade is
  ! inclined
  section_angle = section_pitch + control_pitch + rotation(2, '')
  section_rate  = section_angle % derivative(azimuth) + precone + movement % derivative(place)

  ! The angle of the lift times the first speed, which is that at three
  ! quarters of the chord, and the loads
  slope     = lift_slope / root(1.0_dp - (tip_mach * tangential) ** 2)
  incidence = (section_angle - zero_lift) * tangential - normal + (axis_lead + chord / 2) * section_rate
  lift      = slope * incidence * tangential
  drag      = drag_factor(1) * tangential ** 2 + drag_factor(2) * tangential * (incidence + zero_lift * tangential) &
       &    + drag_factor(3) * (incidence + zero_lift * tangential) ** 2 + slope * incidence * normal

  ! The momentum of the air that moves with a section, by the flow at
  ! the middle of the chord. Its rate is a load across the chord, whose
  ! work is that of the momentum in the rate of the motion, with its
  ! sign changed, since the motion repeats after a turn
  air_momentum = air_mass * ((section_angle - zero_lift) * tangential - normal + axis_middle * section_rate)
  objective    = integral(power_unit * air_factor / (2 * half_turn) * place * (drag - air_momentum * section_angle % derivative(azimuth)), omega)

  stationary_values = 0.0_dp

  questions: do question = 1, 2

     if (allocated(problem)) deallocate(problem, solution, rest)

     ! The flight, the inflow, the pitch of the arm, and the motion that
     ! repeats after a turn
     problem = objective + design % field('kappa_advance') * design % residual(given_advance - advance) &
          & + design % field('kappa_inflow') * design % residual(inflow * total_speed - thrust * mass_unit / (2 * half_turn * air_density * radius ** 2))

     motions: do item = 1, size(motion_name)

        call add_period(trim(motion_name(item)))
        call add_period('virtual_' // trim(motion_name(item)))

     end do motions

     call add_tip('lag_')
     call add_tip('virtual_lag_')

     rest = design % residual(advance - given_advance) + design % residual(inflow - 0.015_dp) + design % residual(arm_pitch - 0.07_dp) + blade % residual(section_pitch - 0.07_dp)

     ! The work of the two pieces and of the control in a virtual motion
     call problem % add(integral(virtual_work(1) + virtual_work(2), omega))
     call problem % add(integral(control_stiffness * motion('bearing_twist') * motion('virtual_bearing_twist'), turn))

     ! The trim: the thrust, and the moments on the hub about its two
     ! axes. The moments of the lift that the wake reads
     moment_arm = (design % field('kappa_cosine') * cosine(azimuth) + design % field('kappa_sine') * sine(azimuth)) * place

     call problem % add(integral(design % field('kappa_thrust') * (lift - thrust / (4 * air_factor * (1.0_dp - root_ratio))) &
          & - (design % field('kappa_cosine') * hub_moment(1) + design % field('kappa_sine') * hub_moment(2)) / (4 * air_factor * (1.0_dp - root_ratio)) &
          & + moment_arm * lift - air_momentum * moment_arm % derivative(azimuth), omega))

     call add_wake()

     ! The pitch of the first question. The second keeps that of the
     ! arm, and the pitch of the airfoil is free
     given_pitch: if (question == 1) then

        call problem % add(blade % field('lambda_pitch') * blade % residual(section_pitch - collective - twist * (place - 0.75_dp)))
        call problem % add(start % field('lambda_arm') * start % residual(section_pitch - arm_pitch))
        call problem % add(design % field('kappa_twist') * design % residual(given_twist - twist))
        call rest % add(design % residual(twist - given_twist) + design % residual(collective - 0.07_dp))

     else
        call problem % add(design % field('kappa_arm') * design % residual(given_arm_pitch - arm_pitch))
     end if given_pitch

     solution = problem % fields()
     call problem % minimize(solution, guess = rest)

     ! A derivative is the multiplier of its law
     numbers: do item = 1, num_numbers(question)

        if (allocated(quantity)) deallocate(quantity)

        if (item == 1) quantity = objective
        if (item == 2) quantity = integral(lag / (2 * half_turn), tip)
        if (item == 3) quantity = integral(cosine(azimuth) * lag / half_turn, tip)
        if (item == 4) quantity = integral(sine(azimuth) * lag / half_turn, tip)
        if (item == 8) quantity = integral(90 / half_turn ** 2 * rotation(2, ''), tip)
        if (.not. allocated(quantity)) quantity = design % field(number_name(item))

        amount                            = quantity % value(solution)
        stationary_values(item, question) = sum(amount % values())

        print '(a, i2, 2x, a, f16.9, a, es9.1)', ' rotor in flight, question', question, number_name(item), stationary_values(item, question), '   relative error', abs(stationary_values(item, question) / reference(item, question) - 1.0_dp)

     end do numbers

     if (question == 1) amount = arm_pitch % value(solution)
     if (question == 1) given_arm_pitch = sum(amount % values())

  end do questions

  if (any(abs(stationary_values - reference) > spread(tolerance, 2, 2) * abs(reference))) error stop ' FAIL : the rotor in flight'

  print '(a)', ' PASS : the rotor in forward flight by the contract'

contains

  !=====================================================================!
  ! The product of a whole number with every second one below it, down
  ! to 1 or 2. That of zero, or of less, is 1.
  !=====================================================================!

  pure real(dp) function double_factorial(number)

    integer, intent(in) :: number
    integer             :: factor

    double_factorial = product([(real(factor, dp), factor = number, 1, -2)])

  end function double_factorial

  !=====================================================================!
  ! The number by which Peters and He scale a shape.
  !=====================================================================!

  pure real(dp) function shape_scale(item)

    integer, intent(in) :: item

    associate (order => shape_order(item), harmonic => shape_harmonic(item))

      shape_scale = double_factorial(order + harmonic - 1) * double_factorial(order - harmonic - 1) / (double_factorial(order + harmonic) * double_factorial(order - harmonic))

    end associate

  end function shape_scale

  !=====================================================================!
  ! A shape of the flow through a loaded disk: a polynomial in the
  ! place, times a cosine or a sine of the azimuth.
  !=====================================================================!

  impure function disk_shape(item) result(shape)

    integer     , intent(in)  :: item
    class(field), allocatable :: shape
    integer                   :: degree
    real(dp)                  :: factor

    associate (order => shape_order(item), harmonic => shape_harmonic(item))

      shape = 0.0_dp * place

      degrees: do degree = harmonic, order - 1, 2

         factor = (-1) ** ((degree - harmonic) / 2) * sqrt((2 * order + 1) * shape_scale(item)) * double_factorial(order + degree) &
              & / (double_factorial(degree - harmonic) * double_factorial(degree + harmonic) * double_factorial(order - degree - 1))

         call shape % add(factor * place ** degree)

      end do degrees

      if (item <= num_cosine_shapes) call shape % multiply_field(cosine(real(harmonic, dp) * azimuth))
      if (item > num_cosine_shapes)  call shape % multiply_field(sine(real(harmonic, dp) * azimuth))

    end associate

  end function disk_shape

  !=====================================================================!
  ! How much of a shape a moment of the load gives to the flow, where
  ! the wake leaves the disk along its axis.
  !=====================================================================!

  pure real(dp) function flow_ratio(item, load_item)

    integer, intent(in) :: item, load_item

    associate (order => shape_order(item), harmonic => shape_harmonic(item), load_order => shape_order(load_item), load_harmonic => shape_harmonic(load_item))

      parities: if (mod(harmonic + load_harmonic, 2) == 0) then
         flow_ratio = (-1) ** ((order + load_order - 2 * harmonic) / 2) * 2.0_dp * sqrt(real((2 * order + 1) * (2 * load_order + 1), dp)) &
              &     / ((order + load_order) * (order + load_order + 2) * ((order - load_order) ** 2 - 1))
      else if (abs(order - load_order) == 1) then
         flow_ratio = sign(half_turn / 2, real(harmonic - load_harmonic, dp)) / sqrt(real((2 * order + 1) * (2 * load_order + 1), dp))
      else
         flow_ratio = 0.0_dp
      end if parities

      flow_ratio = flow_ratio / sqrt(shape_scale(item) * shape_scale(load_item))

    end associate

  end function flow_ratio

  !=====================================================================!
  ! A moment of the lift by a shape, a number of the design, or the
  ! multiplier of its law.
  !=====================================================================!

  impure function load_moment(prefix, item) result(moment)

    character(len=*), intent(in)  :: prefix
    integer         , intent(in)  :: item
    class(field)    , allocatable :: moment
    character(len=2)              :: digits

    write(digits, '(i2.2)') item
    moment = design % field(prefix // digits)

  end function load_moment

  !=====================================================================!
  ! The air that the wake brings down at each place, over the speed of
  ! the tip: the shapes, each by all moments of the lift. The wake is
  ! inclined to the axis of the disk, and the tangent of half that angle
  ! joins shapes of unlike harmonics.
  !=====================================================================!

  impure function wake_downwash() result(amount)

    class(field), allocatable :: amount, skew, part, skew_factor
    integer                   :: item, load_item, parity
    real(dp)                  :: ratio

    skew   = level_speed / (total_speed + axial_speed)
    amount = 0.0_dp * place

    shapes: do item = 1, num_shapes

       part = 0.0_dp * advance

       load_items: do load_item = merge(1, num_cosine_shapes + 1, item <= num_cosine_shapes), merge(num_cosine_shapes, num_shapes, item <= num_cosine_shapes)

          associate (harmonic => shape_harmonic(item), load_harmonic => shape_harmonic(load_item))

            ratio  = flow_ratio(item, load_item) * merge(0.5_dp, 1.0_dp, harmonic == 0)
            parity = (-1) ** min(harmonic, load_harmonic) * merge(1, -1, item <= num_cosine_shapes)

            if (ratio == 0.0_dp) cycle load_items

            skew_factor = skew ** abs(harmonic - load_harmonic) + real(parity, dp) * skew ** (harmonic + load_harmonic)
            call part % add(ratio * skew_factor * load_moment('load_moment_', load_item))

          end associate

       end do load_items

       call amount % add(part * disk_shape(item) / (2.0_dp * total_speed))

    end do shapes

  end function wake_downwash

  !=====================================================================!
  ! Adds the laws of the moments of the lift that the wake reads.
  !=====================================================================!

  impure subroutine add_wake()

    class(field), allocatable :: weight, moments
    integer                   :: item

    weight  = 0.0_dp * place
    moments = 0.0_dp * advance

    shapes: do item = 1, num_shapes

       call weight % add(chord / (2 * half_turn ** 2) * merge(1.0_dp, 2.0_dp, shape_harmonic(item) == 0) * load_moment('kappa_moment_', item) * disk_shape(item))
       call moments % add(load_moment('kappa_moment_', item) * load_moment('load_moment_', item))

    end do shapes

    call problem % add(integral(moments / (2 * half_turn * (1.0_dp - root_ratio)) - weight * lift, omega))

  end subroutine add_wake

  !=====================================================================!
  ! A part of the motion by its name: a field of the azimuth, and for
  ! the airfoil of the place too.
  !=====================================================================!

  impure function motion(name) result(amount)

    character(len=*), intent(in)  :: name
    class(field)    , allocatable :: amount

    parts: if (index(name, 'blade') > 0) then
       amount = omega % field(name)
    else
       amount = turn % field(name)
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
       call problem % add(blade % field('period_' // name) * omega % residual(state % derivative(azimuth)))
    else
       call problem % add(design % field('period_' // name) * turn % residual(state % derivative(azimuth)))
    end if parts

  end subroutine add_period

  !=====================================================================!
  ! Adds the law that gives the bend of a motion at the tip to a field
  ! of the azimuth alone.
  !=====================================================================!

  impure subroutine add_tip(prefix)

    character(len=*), intent(in)  :: prefix
    class(field)    , allocatable :: bend

    bend = motion(prefix // 'blade_bend')

    call problem % add(tip % field('lambda_' // prefix // 'tip_bend') * tip % residual(bend - motion(prefix // 'tip_bend')))

  end subroutine add_tip

  !=====================================================================!
  ! The deflection of a piece, out of the plane of the disk, or in it
  ! with the prefix of the lag. That of the arm is the cubic that starts
  ! at the bearing without a slope, and that of the airfoil goes on from
  ! the joint. The bend enters as the slope of a product, so the sum of
  ! the deflection along the airfoil needs no integral.
  !=====================================================================!

  impure function deflection(piece, prefix) result(amount)

    integer         , intent(in)  :: piece
    character(len=*), intent(in)  :: prefix
    class(field)    , allocatable :: amount, reach, bend

    pieces: if (piece == 1) then

       reach  = (place - root_ratio) / (1.0_dp - root_ratio)
       amount = reach ** 2 * (3.0_dp - 2.0_dp * reach) * motion(prefix // 'joint_deflection') + arm_length * reach ** 2 * (reach - 1.0_dp) * motion(prefix // 'joint_slope')

    else

       reach  = place - root_ratio
       bend   = reach ** 3 * motion(prefix // 'blade_bend')
       amount = motion(prefix // 'joint_deflection') + reach * motion(prefix // 'joint_slope') + bend % derivative(place)

    end if pieces

  end function deflection

  !=====================================================================!
  ! The deflection times the mass, summed from a section of a piece to
  ! the tip.
  !=====================================================================!

  impure function outboard_moment(piece, prefix) result(amount)

    integer         , intent(in)  :: piece
    character(len=*), intent(in)  :: prefix
    class(field)    , allocatable :: amount, reach
    real(dp)        , parameter   :: length = 1.0_dp - root_ratio   ! of the airfoil

    ! The whole airfoil
    amount = mass(2) * length * (motion(prefix // 'joint_deflection') + length / 2 * motion(prefix // 'joint_slope') + length ** 2 * motion(prefix // 'tip_bend'))

    pieces: if (piece == 1) then

       reach = (place - root_ratio) / length
       call amount % add(mass(1) * arm_length * ((0.5_dp - reach ** 3 + reach ** 4 / 2.0_dp) * motion(prefix // 'joint_deflection') &
            & + arm_length / 12 * (4.0_dp * reach ** 3 - 3.0_dp * reach ** 4 - 1.0_dp) * motion(prefix // 'joint_slope')))

    else

       reach = place - root_ratio
       call amount % add(-mass(2) * reach * (motion(prefix // 'joint_deflection') + reach / 2.0_dp * motion(prefix // 'joint_slope') + reach ** 2 * motion(prefix // 'blade_bend')))

    end if pieces

  end function outboard_moment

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
  ! The arm is read along the same place, from the bearing to the joint,
  ! so a slope along the radius is the scale times that in the place.
  !=====================================================================!

  impure function virtual_work(piece) result(amount)

    integer     , intent(in)  :: piece
    class(field), allocatable :: amount, work, position, tension, angle, state, lag_state, section_twist, flap_slope, lag_slope, outboard
    class(field), allocatable :: virtual_state, virtual_lag, virtual_twist, virtual_flap_slope, virtual_lag_slope, virtual_outboard, air_motion
    class(field), allocatable :: flat_curvature, chord_curvature, flap_curvature, lag_curvature, virtual_flap_curvature, virtual_lag_curvature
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
       angle    = section_angle

    end if pieces

    state         = deflection(piece, '')
    lag_state     = deflection(piece, 'lag_')
    section_twist = rotation(piece, '')
    virtual_state = deflection(piece, 'virtual_')
    virtual_lag   = deflection(piece, 'virtual_lag_')
    virtual_twist = rotation(piece, 'virtual_')

    ! The slopes along the radius
    flap_slope         = precone + scale * state % derivative(place)
    lag_slope          = scale * lag_state % derivative(place)
    virtual_flap_slope = scale * virtual_state % derivative(place)
    virtual_lag_slope  = scale * virtual_lag % derivative(place)

    ! The inertia
    work = -mass(piece) * (state % derivative(azimuth) * virtual_state % derivative(azimuth) + lag_state % derivative(azimuth) * virtual_lag % derivative(azimuth)) &
         & - (chord_inertia(piece) + flat_inertia(piece)) * angle % derivative(azimuth) * virtual_twist % derivative(azimuth) &
         & - mass_moment(piece) * (angle % derivative(azimuth) * virtual_state % derivative(azimuth) + state % derivative(azimuth) * virtual_twist % derivative(azimuth))

    ! The turn of the rotor, which pulls the blade straight and the
    ! sections flat, and pushes them out from the axis
    call work % add(tension * (flap_slope * virtual_flap_slope + lag_slope * virtual_lag_slope) - mass(piece) * lag_state * virtual_lag &
         & + (chord_inertia(piece) - flat_inertia(piece)) * angle * virtual_twist &
         & + mass_moment(piece) * (position * (flap_slope * virtual_twist + angle * virtual_flap_slope + virtual_lag_slope) - virtual_lag) &
         & + scale ** 2 * pull_factor(piece) * tension * angle % derivative(place) * virtual_twist % derivative(place))

    ! The turn and the rate of the lag, which change that tension
    outboard         = outboard_moment(piece, 'lag_')
    virtual_outboard = outboard_moment(piece, 'virtual_lag_')

    call work % add(2.0_dp * outboard % derivative(azimuth) * (flap_slope * virtual_flap_slope + lag_slope * virtual_lag_slope) &
         & + (flap_slope ** 2 + lag_slope ** 2) * virtual_outboard % derivative(azimuth))

    ! The curvatures across the chord and along it, and the stiffnesses
    flap_curvature         = scale ** 2 * state % derivative(place, place)
    lag_curvature          = scale ** 2 * lag_state % derivative(place, place)
    virtual_flap_curvature = scale ** 2 * virtual_state % derivative(place, place)
    virtual_lag_curvature  = scale ** 2 * virtual_lag % derivative(place, place)
    flat_curvature         = flap_curvature * cosine(angle) - lag_curvature * sine(angle)
    chord_curvature        = lag_curvature * cosine(angle) + flap_curvature * sine(angle)

    call work % add(bending_stiffness(piece) * flat_curvature * (virtual_flap_curvature * cosine(angle) - virtual_lag_curvature * sine(angle) - chord_curvature * virtual_twist) &
         & + lag_stiffness(piece) * chord_curvature * (virtual_lag_curvature * cosine(angle) + virtual_flap_curvature * sine(angle) + flat_curvature * virtual_twist) &
         & + scale ** 2 * twist_stiffness(piece) * section_twist % derivative(place) * virtual_twist % derivative(place))

    ! The air, whose lift acts behind the axis, and slows the turn of a
    ! section
    air: if (piece == 2) then

       air_motion = virtual_state - axis_middle * virtual_twist - angle * virtual_lag

       call work % add(-air_factor * (lift * virtual_state - drag * virtual_lag - air_momentum * air_motion % derivative(azimuth) &
            & + (moment_factor * tangential ** 2 - axis_lead * lift - air_mass * chord / 4 * tangential * section_rate) * virtual_twist))

    end if air

    amount = work / scale

  end function virtual_work

end program rotor_flight
