!=====================================================================!
! A thin section of an airfoil on a spring in a stream of air, and the
! wake that it sheds. The section is turned by a small angle, and its
! plunge, positive downward, obeys:
!
!      plunge'' + mobility (stiffness plunge + speed circulation) = 0.
!
! A prime is a derivative in time, and speed * circulation is the
! lift. The mobility is the inverse of the mass, so a section that does
! not plunge is the one whose mobility is zero.
!
! Each change of the circulation leaves the trailing edge as a vortex
! that travels with the air. The wake turns the air at the section:
!
!      circulation = pi chord (speed angle + plunge')
!          + the integral over the wake, in the distance a, of
!            (chord / 2) shed_a / (chord / 4 + a).
!
! Here shed is the circulation that the section had when the air now at
! the distance a left its edge. In the distance, shed has a kink where
! the wake ends. In the time, the circulation has a singular point a
! little before the start, at -chord / (4 speed), where the wake would
! end on the point a quarter of the chord before the edge. What the wake
! does to the section has one at the distance a = -chord / 4. So the
! time is taken by its stage, and the place in the wake by a ratio that
! reads the distances from both points by their logarithms:
!
!      t = chord / 4 (exp(stage) - 1)
!      a = speed chord / 4 (exp(stage) - E) / (1 + E)
!      E = exp(stage (1 - 2 ratio)).
!
! E is chord / 4 + t - a over chord / 4 + a, for the speed 1. These are
! for a speed near 1, which fixes the stages alone. In the stage and the
! ratio, shed is smooth, and it travels by:
!
!      2 stage shed_stage + ((1 + E) exp(stage) / (1 + exp(stage))
!          + 1 - 2 ratio) shed_ratio = 0.
!
! Two sections turn by sin(t) / 10 from rest. The objective is the
! integral of circulation ** 2 / 2 over the time from 0 to 4. The
! multiplier of the law that fixes the speed is the derivative of the
! objective in it. The air that moves with the section is left out here.
!
! The third section takes energy from the stream. It is free to turn
! too, on a second spring, about an axis 0.35 chord behind its nose. The
! lift acts at a quarter of the chord, and the stream meets the section
! at three quarters, so with the angle positive where the nose is up:
!
!      mass plunge'' + coupling angle'' + damping plunge'
!          + plunge_stiffness plunge + lift + air_mass speed angle' = 0
!      coupling plunge'' + inertia angle''
!          + turn_stiffness angle - (0.35 - 0.25) chord lift
!          + air_mass (0.75 - 0.35) chord speed angle' = 0
!      circulation = pi chord (speed angle + plunge'
!          + (0.75 - 0.35) chord angle') + the integral over the wake.
!
! The air that moves with the section has the mass pi chord ** 2 / 4. It
! is a part of the mass, the coupling and the inertia, and its two loads
! in angle' are those of Theodorsen. They count: without this air the
! damper would take 2.2 times the energy.
!
! The section is released at a plunge of a tenth of the chord. Its
! damper takes the energy damping plunge' ** 2 in a unit of time. The
! damping is the design, and no law fixes it, so the energy over the
! time from 0 to 20 is the most that a damper takes. It is 1.6 times the
! energy of the spring at the release, so the stream feeds the motion.
! With no motion the energy does not read the damping, so a motion with
! a given damping is solved first.
!
! The lift is that of one vortex at a quarter of the chord. With the
! lift of Wagner, by the two exponentials of Jones, the best damping and
! its energy are 1.2 and 1.1 per cent larger.
!
! The reference is a separate computation, by polynomials of the degree
! 36 in time and with no field for the wake, whose integral is taken
! over the instants at which its air was shed. For the third section
! they are polynomials of the degree 100 in the stage.
!
! The basis has 4 cells of the degree 7 in each coordinate. The
! relative errors are at most 8e-8 for the first two sections, and 3e-4
! for the third.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program airfoil_wake

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, exponential => exp, sine => sin
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn       = acos(-1.0_dp)          ! pi
  real(dp)                 , parameter           :: chord           = 1.0_dp                 ! of the section
  real(dp)                 , parameter           :: stiffness       = 2.0_dp                 ! of the spring
  real(dp)                 , parameter           :: amplitude       = 0.1_dp                 ! of the angle
  real(dp)                 , parameter           :: given_speed     = 1.0_dp                 ! which the law fixes
  real(dp)                 , parameter           :: mobility(2)     = [0.0_dp, 0.5_dp]       ! of the section that is locked, and of the free one
  character(len=*)         , parameter           :: section_name(2) = ['locked', 'free  ']   ! as printed
  type(continuous_manifold)                      :: time, stretch, design
  class(manifold)          , allocatable, target :: duration, wake, omega, first, edge, start
  class(field)             , allocatable         :: stage, ratio, instant, pace, circulation, speed, angle
  class(field)             , allocatable         :: objective, solution, rest
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: section
  real(dp)                                       :: reference(2, 2)

  ! The objective of each section, and its derivative in the speed
  reference(:, 1) = [0.0381552321340_dp, 0.0925778860035_dp]
  reference(:, 2) = [0.0113236152133_dp, 0.0148320548213_dp]

  stage = time % coordinate('stage')
  ratio = stretch % coordinate('ratio')
  wake  = stretch % slice(stretch % inequality(-ratio) + stretch % inequality(ratio - 1.0_dp))
  speed = design % field('speed')
  rest  = design % residual(given_speed - speed)

  ! The time and its derivative in the stage
  instant = chord / 4 * (exponential(stage) - 1.0_dp)
  pace    = chord / 4 * exponential(stage)

  call state_duration(4.0_dp)

  angle     = amplitude * sine(instant)
  objective = integral(pace * circulation ** 2 / 2.0_dp, omega)

  sections: do section = 1, 2

     if (allocated(problem)) deallocate(problem, solution)

     problem = objective + design % field('kappa') * design % residual(given_speed - speed)

     call add_wake(speed * angle + duration % field('velocity'))
     call add_motion('plunge', 'velocity', mobility(section) * (stiffness * duration % field('plunge') + speed * circulation), 0.0_dp)

     solution = problem % fields()
     call problem % minimize(solution, guess = rest)

     call test_quantity(trim(section_name(section)) // ' section, the integral of the circulation ** 2 / 2', objective, reference(1, section), 1.0e-6_dp)
     call test_quantity(trim(section_name(section)) // ' section, its derivative in the speed', design % field('kappa'), reference(2, section), 1.0e-6_dp)

  end do sections

  call test_harvester()

  print '(a)', ' PASS : the airfoil and its wake by the contract'

contains

  !=====================================================================!
  ! States the time and the wake, up to a final time: their product, its
  ! first instant and its edge.
  !=====================================================================!

  impure subroutine state_duration(final_time)

    real(dp), intent(in) :: final_time

    if (allocated(omega)) deallocate(duration, omega, first, edge, start)

    duration = time % slice(time % inequality(-stage) + time % inequality(stage - log(1.0_dp + 4 * final_time / chord)))
    omega    = duration * wake
    first    = omega % slice(stage)
    edge     = omega % slice(ratio)
    start    = duration % slice(stage)

    allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 7, 0, is_locked = .true.))

    circulation = duration % field('circulation')

  end subroutine state_duration

  !=====================================================================!
  ! Adds the laws of the wake and of the circulation, for the speed of
  ! the air across the section by its own motion.
  !=====================================================================!

  impure subroutine add_wake(upwash)

    class(field), intent(in)  :: upwash
    class(field), allocatable :: shed, distance_ratio, distance, inflow

    ! The place in the wake, by the ratio of its distances from the two
    ! singular points, and how the wake turns the air
    distance_ratio = exponential(stage * (1.0_dp - 2.0_dp * ratio))
    distance       = chord / 4 * speed * (exponential(stage) - distance_ratio) / (1.0_dp + distance_ratio)

    shed   = omega % field('shed')
    inflow = chord / 2 * shed % derivative(ratio) / (chord / 4 + distance)

    ! The wake, which leaves the edge with the circulation of the
    ! section and has no length at the first instant
    call problem % add(omega % field('lambda_shed') * omega % residual(2.0_dp * stage * shed % derivative(stage) &
         & + ((1.0_dp + distance_ratio) * exponential(stage) / (1.0_dp + exponential(stage)) + 1.0_dp - 2.0_dp * ratio) * shed % derivative(ratio)))
    call problem % add(edge % field('edge_shed') * edge % residual(shed - circulation))
    call problem % add(first % field('first_shed') * first % residual(shed % derivative(ratio)))

    call problem % add(duration % field('lambda_circulation') * omega % residual(circulation - half_turn * chord * upwash - inflow))

  end subroutine add_wake

  !=====================================================================!
  ! Adds the laws of a motion: its rate, its deceleration by a load, and
  ! its start from a given place at rest.
  !=====================================================================!

  impure subroutine add_motion(name, rate_name, load, first_place)

    character(len=*), intent(in)  :: name, rate_name
    class(field)    , intent(in)  :: load
    real(dp)        , intent(in)  :: first_place
    class(field)    , allocatable :: place, rate

    place = duration % field(name)
    rate  = duration % field(rate_name)

    call problem % add(duration % field('lambda_' // name) * duration % residual(place % derivative(stage) - pace * rate))
    call problem % add(duration % field('lambda_' // rate_name) * duration % residual(rate % derivative(stage) + pace * load))
    call problem % add(start % field('first_' // name) * start % residual(place - first_place))
    call problem % add(start % field('first_' // rate_name) * start % residual(rate))

  end subroutine add_motion

  !=====================================================================!
  ! Tests a quantity of the solution by its relative error.
  !=====================================================================!

  impure subroutine test_quantity(name, quantity, expected, bound)

    character(len=*) , intent(in)  :: name
    class(field)     , intent(in)  :: quantity
    real(dp)         , intent(in)  :: expected, bound
    class(field)     , allocatable :: amount
    character(len=58)              :: label
    real(dp)                       :: error

    amount = quantity % value(solution)
    error  = abs(sum(amount % values()) / expected - 1.0_dp)
    label = name

    print '(a, a, f16.11, a, es10.2)', ' ', label, sum(amount % values()), '   relative error', error

    if (error > bound) error stop ' FAIL : the airfoil and its wake'

  end subroutine test_quantity

  !=====================================================================!
  ! Tests the section that takes energy from the stream: the damping
  ! with which it takes the most, this energy, and its derivative in the
  ! speed.
  !=====================================================================!

  impure subroutine test_harvester()

    real(dp)    , parameter   :: axis             = 0.35_dp                                                                 ! where the section turns, in chords behind its nose
    real(dp)    , parameter   :: air_mass         = half_turn * chord ** 2 / 4                                              ! which moves with the section, about its middle
    real(dp)    , parameter   :: mass             = 16.0_dp + air_mass                                                      ! of the section and this air
    real(dp)    , parameter   :: coupling         = 1.6_dp + air_mass * (0.5_dp - axis) * chord                             ! the mass times how far its centre is behind the axis
    real(dp)    , parameter   :: inertia          = 2.0_dp + air_mass * ((0.5_dp - axis) ** 2 + 1.0_dp / 32) * chord ** 2   ! about the axis
    real(dp)    , parameter   :: plunge_stiffness = 1.0_dp                                                                  ! of the first spring
    real(dp)    , parameter   :: turn_stiffness   = 0.5_dp                                                                  ! of the second spring
    real(dp)    , parameter   :: first_plunge     = 0.1_dp                                                                  ! at the release
    class(field), allocatable :: plunge, velocity, turning, damping, plunge_load, turn_load, first_guess
    integer                   :: solve

    deallocate(problem, solution, angle, objective)

    call state_duration(20.0_dp)

    plunge   = duration % field('plunge')
    velocity = duration % field('velocity')
    angle    = duration % field('angle')
    turning  = duration % field('turning')
    damping  = design % field('damping')

    ! The energy that the damper takes
    objective = integral(pace * damping * velocity ** 2, omega)

    ! The loads of the springs, the damper and the lift, that of the air
    ! which moves with the section, by the rate of the angle, and those
    ! by which each motion slows the other
    plunge_load = (damping * velocity + plunge_stiffness * plunge + speed * circulation + air_mass * speed * turning &
         & + coupling / pace * turning % derivative(stage)) / mass
    turn_load   = (turn_stiffness * angle - (axis - 0.25_dp) * chord * speed * circulation + air_mass * (0.75_dp - axis) * chord * speed * turning &
         & + coupling / pace * velocity % derivative(stage)) / inertia

    ! The damping is given first, since a section at rest does not read
    ! it, and is free from that motion on
    allocate(first_guess, source = rest + design % residual(damping - 1.0_dp))

    dampings: do solve = 1, 2

       if (allocated(problem)) deallocate(problem)

       problem = objective + design % field('kappa') * design % residual(given_speed - speed)

       if (solve == 1) call problem % add(design % field('kappa_damping') * design % residual(damping - 1.0_dp))

       call add_wake(speed * angle + velocity + (0.75_dp - axis) * chord * turning)
       call add_motion('plunge', 'velocity', plunge_load, first_plunge)
       call add_motion('angle', 'turning', turn_load, 0.0_dp)

       if (allocated(solution)) deallocate(solution)

       solution = problem % fields()
       call problem % minimize(solution, guess = first_guess)

       deallocate(first_guess)
       allocate(first_guess, source = solution)

    end do dampings

    call test_quantity('third section, the damping that takes the most energy', damping, 1.66510124_dp, 1.0e-3_dp)
    call test_quantity('third section, the energy that it takes', objective, 0.0082247679_dp, 1.0e-3_dp)
    call test_quantity('third section, its derivative in the speed', design % field('kappa'), 0.04094334_dp, 1.0e-3_dp)

  end subroutine test_harvester

end program airfoil_wake
