!=====================================================================!
! An airplane in steady flight, held by its wing, its tail and its fin,
! with both engines or with one, with a rigid wing or one that bends,
! and the place of the wing and the span of the tail for the least
! drag. The numbers are those of the plain airplane of the first
! library, which flies at 150 m/s. The place runs aft from the nose,
! lengths are in m, and a span is that of one side. Forces are divided
! by the density of the air times the square of the speed.
!
! Each surface is a lifting line. At the place cos(q) of its span, from
! 1 at the starboard tip to -1 at the port tip, its circulation is a sum
! over m, and this turns the air down by the angle:
!
!      lift = sum of l_m sin(m q),
!      downwash = sum of m l_m sin(m q) / (4 span sin(q)).
!
! In a symmetric flight the m are odd and one side is computed, twice.
! In the others all m are used and each side is computed. The fin has
! its mirror behind its root, so its m are odd.
!
! The tail is in the wake of the wing, whose downwash there is twice
! that at the wing. The circulation is the one of the angle of each
! section to this air:
!
!      lift = pi chord cosine (angle - downwash).
!
! Here cosine is that of the sweep. The elevator turns the whole tail,
! the ailerons turn the outer wing, one side up and the other down, and
! the rudder adds half its angle to the fin. The l_m are numbers, and so
! the law has one multiplier for each: it is stated times a sum of the
! same sines, summed along the span.
!
! The forces of the air, of the friction, of the weight and of the
! engines add to zero, and so do their moments. In a symmetric flight
! these are three laws, which fix the angle of attack, the elevator and
! the thrust. In the others they are six, which fix the bank, the
! ailerons and the rudder too. The drag is the part of the thrust along
! the flight.
!
! In a symmetric flight a second set of l_m is the change of the first
! with the angle of attack. It gives the stability: how far the lift of
! such a change acts behind the centre of the mass, over the mean chord.
!
! The wing that bends is a beam of its own skin, held in the
! middle of the airplane, with its axis at 3/8 of the chord. The shear,
! the moment and the torque are summed from the tip, and from them the
! angles from the middle:
!
!      moment = bending stiffness tilt',
!      torque = twisting stiffness twist'.
!
! The lift is ahead of the axis and turns the sections up. A wing that
! runs aft turns them down where it bends up. Both change the lift that
! bends it, and all is found at once. The load is that on the wing
! before it bends, and the deflections are small.
!
! The stress of the skin is that of the bending where a section is
! highest, with the torsion. In a wing of one thickness it is largest in
! the middle of the airplane, as the separate computation finds at each
! place, so it is bounded there.
!
! Nine questions are asked of the one statement:
!
!      1  the drag of the given airplane, and its derivatives by the
!         places and the spans of the surfaces, and by the thickness of
!         the skin of the wing;
!      2  the same with the port engine alone;
!      3  the same with both, and the air 5 degrees from the side;
!      4  the span of the fin at which the port engine alone needs a
!         rudder of 0.05 radians;
!      5  the place of the wing at which the stability is 0.2, with a
!         span of the tail of 3 m;
!      6  the place of the wing and the span of the tail of the least
!         drag, with a stability of at least 0.2;
!      7  the first, with the wing that bends;
!      8  the skin with which such a wing, of a span of 21 m, bears the
!         largest stress allowed;
!      9  the skin and the span of the wing of the least drag, with at
!         most this stress.
!
! The ninth starts from the eighth. From the seventh it took Newton 88
! steps, in place of 34 for both. The sixth starts from the fifth. From
! the first Newton found no solution. The first library asks for a
! stability of 0.05. With that the span of the tail of least drag is
! 0.79 m, so 0.2 is asked. It is then 2.66 m, still less than its chord.
! A lifting line is a rough model of so short a surface, and nothing
! here limits the angle of the elevator, so the sixth answer is that of
! this statement and not yet a tail to build. With more sines Newton
! gave the fourth question a second answer, of less drag, which was not
! the fin of the reference.
!
! The references are a separate computation, with 60 and 120 sines whose
! law holds at as many places, and a sequence of quadratic problems for
! the sixth question. With the few sines here the drag, the attack, the
! thrust and the shapes are within 0.2 per cent of it, the other angles
! within 6e-4 radians and the derivatives within 4 per cent. For the
! wing that bends it sums the load on 20000 parts of the span, and turns
! the sections and finds the lift again until both agree.
!
! The fuselage gives friction and weight and no lift. Not included are
! the pylons, the skin of the engines, the round tips of the surfaces
! and what the fuselage covers of the wing. The first library has them,
! so its drag is another number.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program airplane_balance

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: quarter_turn                = acos(-1.0_dp) / 2                                                                      ! pi / 2
  real(dp)                 , parameter           :: pressure                    = 0.9_dp * 150.0_dp ** 2                                                                 ! the density of the air times the square of the speed, in N / m ** 2
  real(dp)                 , parameter           :: gravity                     = 9.81e3_dp / pressure                                                                   ! the weight of a tonne, over the pressure
  real(dp)                 , parameter           :: friction                    = 0.003_dp / 2                                                                           ! the coefficient of the skin, over the pressure
  real(dp)                 , parameter           :: skin_mass                   = 2.7_dp * 6.0e-3_dp                                                                     ! of the unit of area, in t / m ** 2, with the skin of 6 mm
  real(dp)                 , parameter           :: payload(2)                  = [45.0_dp, 16.2_dp]                                                                     ! its mass in t and its place, at the height 0
  real(dp)                 , parameter           :: engines(4)                  = [5.0_dp, 13.6_dp, 5.9_dp, -2.3_dp]                                                     ! the mass of both, their place, their distance from the middle and their height
  real(dp)                 , parameter           :: fuselage(2)                 = [370.270550_dp, 16.425856_dp]                                                          ! the area of its skin and the place of the centre
  real(dp)                 , parameter           :: fin_front                   = 27.6_dp                                                                                ! in m
  real(dp)                 , parameter           :: level(3)                    = [-1.0_dp, 0.8_dp, 0.7_dp]                                                              ! the height of the root of each surface
  real(dp)                 , parameter           :: chord(3)                    = [7.2_dp, 4.0_dp, 6.0_dp]                                                               ! of the root
  real(dp)                 , parameter           :: taper(3)                    = [0.24_dp, 0.35_dp, 0.35_dp]                                                            ! the chord of the tip over that of the root
  real(dp)                 , parameter           :: sweep(3)                    = [0.52_dp, 0.62_dp, 0.8_dp]                                                             ! how far aft the front runs for a unit of the span
  real(dp)                 , parameter           :: across(3)                   = [1.0_dp, 1.0_dp, 0.0_dp]                                                               ! how far to the side it runs
  real(dp)                 , parameter           :: rise(3)                     = [0.09_dp, 0.1_dp, 1.0_dp]                                                              ! how far up it runs
  real(dp)                 , parameter           :: incline(3)                  = sqrt(across ** 2 + rise ** 2)                                                          ! the length across the flight for a unit of the span
  real(dp)                 , parameter           :: least_stability             = 0.2_dp                                                                                 ! over the mean chord of the wing
  real(dp)                 , parameter           :: given_rudder                = 0.05_dp                                                                                ! in radians, with one engine
  character(len=4)         , parameter           :: names(3)                    = ['wing', 'tail', 'fin ']                                                               ! of the surfaces
  character(len=10)        , parameter           :: numbers(6)                  = ['wing_front', 'tail_front', 'wing_span ', 'tail_span ', 'fin_span  ', 'wing_skin ']   ! of the shape
  character(len=8)         , parameter           :: balance(6)                  = ['attack  ', 'elevator', 'thrust  ', 'bank    ', 'aileron ', 'rudder  ']               ! the unknowns of the balance
  integer                  , parameter           :: num_questions               = 9                                                                                      ! asked below
  logical                  , parameter           :: is_symmetric(num_questions) = [.true., .false., .false., .false., .true., .true., .true., .true., .true.]            ! about the middle
  real(dp)                 , parameter           :: thrust_arm(num_questions)   = [0.0_dp, engines(3), 0.0_dp, engines(3), 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]       ! of the engines that run, to port
  real(dp)                 , parameter           :: sideslip(num_questions)     = [0.0_dp, 0.0_dp, quarter_turn / 18, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]    ! in radians
  logical                  , parameter           :: is_elastic(num_questions)   = [.false., .false., .false., .false., .false., .false., .true., .true., .true.]         ! the wing
  real(dp)                 , parameter           :: stiffness                   = 70.0e9_dp / pressure                                                                   ! the modulus of Young
  real(dp)                 , parameter           :: poisson                     = 0.33_dp                                                                                ! the ratio of the skin
  real(dp)                 , parameter           :: largest_stress              = 350.0e6_dp / 3.75_dp                                                                   ! allowed in the skin of the wing, in N / m ** 2
  real(dp)                 , parameter           :: torsion_ratio               = 64 * (1.0_dp + poisson) / (40 * quarter_turn ** 2)                                     ! the stiffness that bends over that which twists
  real(dp)                 , parameter           :: thickness                   = 0.2_dp                                                                                 ! of a section of the wing, over its chord
  type(continuous_manifold)                      :: along, design
  class(manifold)          , allocatable, target :: beyond, omega, root_section, tip_section
  class(field)             , allocatable         :: x, place, sine_place, attack, elevator, thrust, mass, mass_aft, mass_up, forward_change, upward_change, pitching_change
  class(field)             , allocatable         :: flow_aft, flow_up, weight_aft, weight_side, weight_up
  class(field)             , allocatable         :: skin, skin_aft, skin_up, shell, shell_aft, shell_up, forward, sideways, upward, rolling, pitching, yawing, forward_slope, upward_slope, pitching_slope, circulation_laws
  class(field)             , allocatable         :: drag, density, stability, number, amount, guess, solution, given_solution, tip_deflection, tip_twist
  class(lagrangian)        , allocatable         :: problem, beam_laws
  integer                                        :: question, item
  logical                                        :: is_free(6, num_questions)
  real(dp)                                       :: shape(6, num_questions), found(13), reference(13, num_questions), tolerance(13, num_questions), tip_reference(3, 7:num_questions)

  ! The span of a surface: the place is 0 at its root and 1 at its tip
  x            = along % coordinate('x')
  beyond       = along % slice(along % inequality(-x))
  omega        = beyond % slice(beyond % inequality(x - 1.0_dp))
  place        = cosine(quarter_turn * x)
  sine_place   = sine(quarter_turn * x)
  root_section = omega % slice(x - 1.0_dp)
  tip_section  = omega % slice(x)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0))

  ! The unknowns that every flight has, with the mass in t
  attack          = design % unknown('attack')
  elevator        = design % unknown('elevator')
  thrust          = design % unknown('thrust')
  mass            = design % unknown('mass')
  mass_aft        = design % unknown('mass_aft')
  mass_up         = design % unknown('mass_up')
  forward_change  = design % unknown('forward_change')
  upward_change   = design % unknown('upward_change')
  pitching_change = design % unknown('pitching_change')

  ! What the stability lacks, times the change of the lift
  stability = least_stability * chord(1) * (1.0_dp + taper(1)) / 2 * upward_change + pitching_change - (mass_up * forward_change - mass_aft * upward_change) / mass

  ! The shape of each question, and the numbers that it leaves free
  shape          = spread([11.4_dp, 30.2_dp, 17.0_dp, 6.2_dp, 7.0_dp, 6.0_dp], 2, num_questions)
  shape(4, 5:6)  = 3.0_dp
  shape(3, 8)    = 21.0_dp
  is_free        = .false.
  is_free(5, 4)  = .true.
  is_free(1, 5)  = .true.
  is_free(1, 6)  = .true.
  is_free(4, 6)  = .true.
  is_free(6, 8:) = .true.
  is_free(3, 9)  = .true.

  ! The first guess, of the given airplane
  guess = design % residual(attack - 0.08_dp) + design % residual(thrust - 1.6_dp) + design % residual(mass - 62.0_dp) + design % residual(mass_aft - 1017.0_dp)
  call guess % add(design % residual(upward_change - 380.0_dp) + design % residual(design % unknown('wing_lift_1') - 1.0_dp) + design % residual(design % unknown('wing_change_1') - 12.0_dp))

  given_numbers: do item = 1, 6

     number = design % unknown(trim(numbers(item)))
     call guess % add(design % residual(number - shape(item, 1)))
     deallocate(number)

  end do given_numbers

  ! The references: the drag, the balance, and the derivatives of the
  ! drag or the shape
  reference(:, 1)     = [34.91922766_dp, 0.08483130_dp, -0.02859427_dp, 1.73062968_dp, 0.00000000_dp, 0.00000000_dp, 0.00000000_dp, -0.5115274_dp, -0.0083978_dp, -0.6800059_dp, 0.3538782_dp, 0.3134770_dp, 0.2827651_dp]
  reference(:, 2)     = [34.98851157_dp, 0.08480658_dp, -0.02853240_dp, 1.73405981_dp, -0.02249408_dp, 0.00445297_dp, 0.03011919_dp, -0.5128790_dp, -0.0083463_dp, -0.6830317_dp, 0.3554991_dp, 0.2918483_dp, 0.2840878_dp]
  reference(:, 3)     = [35.07377478_dp, 0.08550052_dp, -0.02870153_dp, 1.74502886_dp, -0.00587827_dp, 0.04006062_dp, -0.17099297_dp, -0.5241805_dp, -0.0086235_dp, -0.6856678_dp, 0.3612651_dp, 0.3142042_dp, 0.2849198_dp]
  reference(:, 4)     = [34.40641329_dp, 0.08488164_dp, -0.03093989_dp, 1.70522142_dp, -0.02344033_dp, 0.00353458_dp, 0.05000000_dp, 11.4000000_dp, 30.2000000_dp, 17.0000000_dp, 6.2000000_dp, 4.8610684_dp, 6.0000000_dp]
  reference(:, 5)     = [33.42601549_dp, 0.08854970_dp, -0.06367141_dp, 1.65716013_dp, 0.00000000_dp, 0.00000000_dp, 0.00000000_dp, 12.1099821_dp, 30.2000000_dp, 17.0000000_dp, 3.0000000_dp, 7.0000000_dp, 6.0000000_dp]
  reference(:, 6)     = [33.37990495_dp, 0.08898344_dp, -0.07609255_dp, 1.65493799_dp, 0.00000000_dp, 0.00000000_dp, 0.00000000_dp, 12.1842083_dp, 30.2000000_dp, 17.0000000_dp, 2.6557292_dp, 7.0000000_dp, 6.0000000_dp]
  reference(:, 7)     = [35.15140574_dp, 0.09105590_dp, -0.02973161_dp, 1.74309304_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.6310094_dp, -0.0127903_dp, -0.6521501_dp, 0.3337028_dp, 0.3200917_dp, 0.2431897_dp]
  reference(:, 8)     = [34.49418360_dp, 0.08127246_dp, -0.04647185_dp, 1.70905771_dp, 0.0_dp, 0.0_dp, 0.0_dp, 11.4_dp, 30.2_dp, 21.0_dp, 6.2_dp, 7.0_dp, 9.45356619_dp]
  reference(:, 9)     = [34.49271149_dp, 0.08095673_dp, -0.04726419_dp, 1.70894091_dp, 0.0_dp, 0.0_dp, 0.0_dp, 11.4_dp, 30.2_dp, 21.18136511_dp, 6.2_dp, 7.0_dp, 9.55269890_dp]
  tip_reference(:, 7) = [0.47943389_dp, 0.00403516_dp, 1.21439066_dp]
  tip_reference(:, 8) = [0.60800663_dp, 0.00352541_dp, 1.0_dp]
  tip_reference(:, 9) = [0.61862342_dp, 0.00353284_dp, 1.0_dp]

  ! What is allowed of each: of the drag, the attack, the thrust and
  ! the shape a part, of the other angles and of the derivatives a value
  tolerance         = 2.0e-3_dp * abs(reference)
  tolerance(3, :)   = 6.0e-4_dp
  tolerance(5:7, :) = 6.0e-4_dp
  tolerance(8:, :3) = 1.5e-2_dp
  tolerance(8:, 7)  = 1.5e-2_dp

  questions: do question = 1, num_questions

     call state_laws()

     problem = integral(density, omega) + design % unknown('kappa_tail_front') * design % residual(design % unknown('tail_front') - shape(2, question))

     ! The other numbers that a question fixes
     pins: do item = 1, 6

        if (item == 2 .or. is_free(item, question)) cycle pins

        number = design % unknown(trim(numbers(item)))
        call problem % add(design % unknown('kappa_' // trim(numbers(item))) * design % residual(number - shape(item, question)))
        deallocate(number)

     end do pins

     if (question == 4) call problem % add(design % unknown('rudder_multiplier') * design % residual(design % unknown('rudder') - given_rudder))
     if (question == 5) call problem % add(design % unknown('stability_multiplier') * design % residual(stability))
     if (question == 6) call problem % add(design % unknown('stability_multiplier') * design % inequality(stability))
     if (is_elastic(question)) call problem % add(beam_laws)
     if (question == 8) call problem % add(design % unknown('stress_multiplier') * design % residual(design % unknown('stress_square') - 1.0_dp))
     if (question == 9) call problem % add(design % unknown('stress_multiplier') * design % inequality(design % unknown('stress_square') - 1.0_dp))

     solution = problem % unknowns()
     call problem % minimize(solution, guess = guess)

     call report()

     ! The next question starts from this answer, or from the first
     if (question == 1) given_solution = 1.0_dp * solution

     deallocate(guess)

     if (question == 4 .or. question == 6) allocate(guess, source = given_solution)
     if (question /= 4 .and. question /= 6) allocate(guess, source = solution)

     deallocate(problem, solution, density, drag)

  end do questions

  print '(a)', ' PASS : the balance of an airplane by the contract'

contains

  !=====================================================================!
  ! States the drag in kN, and the laws of the circulation, of the
  ! masses and of the balance of one question, summed along the span.
  !=====================================================================!

  impure subroutine state_laws()

    integer                   :: item
    class(field), allocatable :: bank

    ! The air that meets the airplane
    flow_aft = cos(sideslip(question)) * cosine(attack)
    flow_up  = cos(sideslip(question)) * sine(attack)

    surfaces: do item = 1, 3

       call add_skin(item)

       if (item < 3 .or. .not. is_symmetric(question)) call add_lift(item, 1.0_dp)
       if (item < 3 .and. .not. is_symmetric(question)) call add_lift(item, -1.0_dp)

    end do surfaces

    drag    = 1.0e-3_dp * pressure * thrust * flow_aft
    density = drag + circulation_laws

    call density % add(design % unknown('nu_mass') * (mass - payload(1) - engines(1) - skin_mass * (shell + fuselage(1))))
    call density % add(design % unknown('nu_aft') * (mass_aft - payload(1) * payload(2) - engines(1) * engines(2) - skin_mass * (shell_aft + fuselage(1) * fuselage(2))))
    call density % add(design % unknown('nu_up') * (mass_up - engines(1) * engines(4) - skin_mass * shell_up))

    ! The direction of the weight
    planes: if (is_symmetric(question)) then

       weight_aft = 1.0_dp * flow_up
       weight_up  = -1.0_dp * flow_aft

    else

       bank        = design % unknown('bank')
       weight_aft  = cosine(bank) * sine(attack) - sin(sideslip(question)) * sine(bank) * cosine(attack)
       weight_side = cos(sideslip(question)) * sine(bank)
       weight_up   = -1.0_dp * cosine(bank) * cosine(attack) - sin(sideslip(question)) * sine(bank) * sine(attack)

    end if planes

    ! The forces aft and up, and the moment that lifts the nose
    call density % add(design % unknown('nu_forward') * (forward + friction * (skin + fuselage(1)) * flow_aft + gravity * mass * weight_aft - thrust))
    call density % add(design % unknown('nu_upward') * (upward + friction * (skin + fuselage(1)) * flow_up + gravity * mass * weight_up))
    call density % add(design % unknown('nu_pitching') * (pitching + friction * (skin_up * flow_aft - (skin_aft + fuselage(1) * fuselage(2)) * flow_up) &
         & + gravity * (mass_up * weight_aft - mass_aft * weight_up) - engines(4) * thrust))

    changes: if (is_symmetric(question)) then

       ! Their change with the angle of attack
       call density % add(design % unknown('mu_forward') * (forward_change - forward_slope + friction * (skin + fuselage(1)) * flow_up))
       call density % add(design % unknown('mu_upward') * (upward_change - upward_slope - friction * (skin + fuselage(1)) * flow_aft))
       call density % add(design % unknown('mu_pitching') * (pitching_change - pitching_slope + friction * (skin_up * flow_up + (skin_aft + fuselage(1) * fuselage(2)) * flow_aft)))
       deallocate(forward_slope, upward_slope, pitching_slope)

    else

       ! The force to starboard, and the moments that roll and yaw
       call density % add(design % unknown('nu_sideways') * (sideways + friction * sin(sideslip(question)) * (skin + fuselage(1)) + gravity * mass * weight_side))
       call density % add(design % unknown('nu_rolling') * (rolling - friction * sin(sideslip(question)) * skin_up - gravity * mass_up * weight_side))
       call density % add(design % unknown('nu_yawing') * (yawing + friction * sin(sideslip(question)) * (skin_aft + fuselage(1) * fuselage(2)) &
            & + gravity * mass_aft * weight_side - thrust_arm(question) * thrust))
       deallocate(sideways, rolling, yawing, weight_side)

    end if changes

    deallocate(skin, skin_aft, skin_up, shell, shell_aft, shell_up, forward, upward, pitching, circulation_laws, flow_aft, flow_up, weight_aft, weight_up)

  end subroutine state_laws

  !=====================================================================!
  ! Adds the skin of a surface and its moments: four faces of a surface
  ! with two sides, and two of the fin.
  !=====================================================================!

  impure subroutine add_skin(item)

    integer     , intent(in)  :: item
    class(field), allocatable :: front, span, local_chord, measure, aft, up, relative

    if (item < 3) front = design % unknown(names(item) // '_front')
    if (item == 3) front = fin_front * place ** 0

    span        = design % unknown(trim(names(item)) // '_span')
    local_chord = chord(item) * (1.0_dp - (1.0_dp - taper(item)) * place)
    measure     = 2 * quarter_turn * (1.0_dp + across(item)) * span * sine_place * local_chord

    aft = front + sweep(item) * span * place + 0.5_dp * local_chord
    up  = level(item) + rise(item) * span * place

    call collect(skin, measure)
    call collect(skin_aft, measure * aft)
    call collect(skin_up, measure * up)

    ! The same for the masses, where the skin of the wing may be thicker
    relative = design % unknown('wing_skin') / 6.0_dp

    if (item > 1) relative = place ** 0

    call collect(shell, relative * measure)
    call collect(shell_aft, relative * measure * aft)
    call collect(shell_up, relative * measure * up)

  end subroutine add_skin

  !=====================================================================!
  ! Adds the law of the circulation of one side of a surface, and the
  ! force of the air on it with its moments. In a symmetric flight the
  ! side counts twice, and the changes with the attack are added.
  !=====================================================================!

  impure subroutine add_lift(item, side)

    integer         , intent(in)  :: item
    real(dp)        , intent(in)  :: side            ! 1 to starboard, -1 to port
    character(len=:), allocatable :: name            ! of the surface
    integer                       :: largest, step   ! of the sines
    real(dp)                      :: normal(2:3)     ! the direction of the lift, to starboard and up
    real(dp)                      :: line(2:3)       ! of the points at a quarter of the chord, for a unit of the span
    class(field)    , allocatable :: front, span, wing_span, slope, local_chord, aft, up, angle, resistance, wake, measure
    class(field)    , allocatable :: lift, lift_change, downwash, downwash_change, air_side, air_up, force_aft, force_side, force_up

    name    = trim(names(item))
    largest = merge(11, 8, is_symmetric(question))
    step    = merge(2, 1, is_symmetric(question) .or. item == 3)
    normal  = [-side * rise(item), across(item)] / incline(item)
    line    = [across(item), side * rise(item)]

    if (item == 3) normal = [1.0_dp, 0.0_dp]
    if (item == 3) line = [0.0_dp, -1.0_dp]

    if (item < 3) front = design % unknown(name // '_front')
    if (item == 3) front = fin_front * place ** 0

    span        = design % unknown(name // '_span')
    local_chord = chord(item) * (1.0_dp - (1.0_dp - taper(item)) * place)
    slope       = sweep(item) - 0.25_dp * chord(item) * (1.0_dp - taper(item)) / span
    aft         = front + 0.25_dp * chord(item) + slope * span * place
    up          = level(item) + rise(item) * span * place

    ! The circulation, its downwash, and the angle to the air
    lift     = sine_place * series(name // '_lift_', 0, side * place, largest, step)
    downwash = series(name // '_lift_', 1, side * place, largest, step) / (4.0_dp * span)
    angle    = normal(3) * flow_up + normal(2) * sin(sideslip(question))

    ! The controls, and the wake of the wing at the tail
    controls: select case (item)
    case (1)

       if (.not. is_symmetric(question)) call angle % add(side * design % unknown('aileron') * place ** 2 * (1.5_dp - place))
       if (is_elastic(question)) call add_beam(span, slope, local_chord, lift, angle)

    case (2)

       wing_span = design % unknown('wing_span')
       wake      = side * span / wing_span * place
       call angle % add(elevator)
       call downwash % add(series('wing_lift_', 1, wake, largest, step) / (2.0_dp * wing_span))

    case (3)
       call angle % add(0.5_dp * design % unknown('rudder'))
    end select controls

    ! The circulation is that of the angle of the section to the air
    resistance = root(slope ** 2 + incline(item) ** 2) / (2 * quarter_turn * incline(item) * local_chord)
    call collect(circulation_laws, sine_place ** 2 * series(name // '_lambda_', 0, side * place, largest, step) * (resistance * lift + downwash - angle))

    ! The force, across the air and the line
    measure   = merge(2, 1, is_symmetric(question)) * quarter_turn * span * sine_place
    air_side  = sin(sideslip(question)) - normal(2) * downwash
    air_up    = flow_up - normal(3) * downwash
    force_aft = measure * lift * (line(3) * air_side - line(2) * air_up)

    if (item < 3) force_up = measure * lift * (line(2) * flow_aft - side * slope * air_side)
    if (item == 3) force_up = measure * lift * slope * air_side

    call collect(forward, force_aft)
    call collect(upward, force_up)
    call collect(pitching, up * force_aft - aft * force_up)

    planes: if (is_symmetric(question)) then

       ! The change of all this with the angle of attack
       lift_change     = sine_place * series(name // '_change_', 0, place, largest, step)
       downwash_change = series(name // '_change_', 1, place, largest, step) / (4.0_dp * span)

       if (item == 2) call downwash_change % add(series('wing_change_', 1, wake, largest, step) / (2.0_dp * wing_span))

       call circulation_laws % add(sine_place ** 2 * series(name // '_mu_', 0, place, largest, step) * (resistance * lift_change + downwash_change - normal(3) * flow_aft))

       deallocate(force_aft, force_up)
       force_aft = measure * (lift_change * (line(3) * air_side - line(2) * air_up) - lift * (line(3) * normal(2) * downwash_change + line(2) * (flow_aft - normal(3) * downwash_change)))
       force_up  = measure * (lift_change * (line(2) * flow_aft - slope * air_side) + lift * (slope * normal(2) * downwash_change - line(2) * flow_up))
       call collect(forward_slope, force_aft)
       call collect(upward_slope, force_up)
       call collect(pitching_slope, up * force_aft - aft * force_up)

    else

       ! The force to starboard, and the moments that roll and yaw
       if (item < 3) force_side = measure * lift * (side * slope * air_up - line(3) * flow_aft)
       if (item == 3) force_side = measure * lift * (flow_aft - slope * air_up)

       call collect(sideways, force_side)
       call collect(rolling, side * across(item) * span * place * force_up - up * force_side)
       call collect(yawing, aft * force_side - side * across(item) * span * place * force_aft)

    end if planes

  end subroutine add_lift

  !=====================================================================!
  ! States the laws of the wing as a beam of its own skin, held in the
  ! middle of the airplane, and adds to the angle of each section what
  ! the beam turns it. The deflections are small, and the load is that
  ! on the wing before it bends.
  !=====================================================================!

  impure subroutine add_beam(span, slope, local_chord, lift, angle)

    class(field), intent(in)    :: span          ! of the wing
    class(field), intent(in)    :: slope         ! how far aft the line of the lift runs
    class(field), intent(in)    :: local_chord   ! of each section
    class(field), intent(in)    :: lift          ! the circulation
    class(field), intent(inout) :: angle         ! of each section to the air
    class(field), allocatable   :: aft_run, length, measure, stretch, bending, air, load, shear, moment, torque, tilt, twist, skin_thickness

    ! The axis, at 3/8 of the chord, and the stiffness that bends
    aft_run        = sweep(1) * span - 0.375_dp * chord(1) * (1.0_dp - taper(1))
    length         = root(aft_run ** 2 + (incline(1) * span) ** 2)
    skin_thickness = design % unknown('wing_skin')
    bending        = stiffness * 1.0e-3_dp * thickness ** 2 / 10 * skin_thickness * local_chord ** 3 * span / length
    stretch        = quarter_turn * sine_place * length
    measure        = quarter_turn * sine_place * span

    ! The load along the normal: the air, less the weight of two skins,
    ! whose thickness is in mm
    air  = lift * (incline(1) * flow_aft - rise(1) / incline(1) * slope * flow_up)
    load = air - 2 * skin_mass / 6 * gravity / incline(1) * skin_thickness * local_chord * flow_aft

    shear  = omega % unknown('shear')
    moment = omega % unknown('moment')
    torque = omega % unknown('torque')
    tilt   = omega % unknown('tilt')
    twist  = omega % unknown('twist')

    ! From the tip, where x is 0: the load, summed
    beam_laws = omega % unknown('lambda_shear') * omega % residual(shear % derivative(x) - measure * load) &
         & + omega % unknown('lambda_moment') * omega % residual(moment % derivative(x) - stretch * shear) &
         & + omega % unknown('lambda_torque') * omega % residual(torque % derivative(x) - measure * air * local_chord / 8.0_dp * span / length)
    call beam_laws % add(tip_section % unknown('tip_shear') * tip_section % residual(shear))
    call beam_laws % add(tip_section % unknown('tip_moment') * tip_section % residual(moment))
    call beam_laws % add(tip_section % unknown('tip_torque') * tip_section % residual(torque))

    ! From the middle, where x is 1: the angles
    call beam_laws % add(omega % unknown('lambda_tilt') * omega % residual(tilt % derivative(x) + stretch * moment / bending))
    call beam_laws % add(omega % unknown('lambda_twist') * omega % residual(twist % derivative(x) + torsion_ratio * stretch * torque / bending))
    call beam_laws % add(root_section % unknown('root_tilt') * root_section % residual(tilt))
    call beam_laws % add(root_section % unknown('root_twist') * root_section % residual(twist))

    ! The square of the stress in the middle, over that of the largest
    ! allowed: the bending where a section is highest, and the torsion
    call beam_laws % add(root_section % unknown('root_stress') * root_section % residual(design % unknown('stress_square') &
         & - (70.0e9_dp / largest_stress * 0.32476_dp * thickness * local_chord * moment / bending) ** 2 &
         & - 3.0_dp * (70.0e9_dp / largest_stress * 2 * quarter_turn / (16 * (1.0_dp + poisson)) * torsion_ratio * thickness * local_chord * torque / bending) ** 2))

    tip_deflection = integral(stretch * tilt, omega)
    tip_twist      = integral(torsion_ratio * stretch * torque / bending, omega)

    ! A wing that runs aft turns down where it bends up
    call angle % add(span / length * twist - aft_run / length * tilt)

  end subroutine add_beam

  !=====================================================================!
  ! Prints the answer to a question, and stops where it is not that of
  ! the reference.
  !=====================================================================!

  impure subroutine report()

    integer  :: item
    logical  :: is_given   ! the shape, so that the derivatives of the drag are asked
    real(dp) :: tip(3)     ! its rise in m, its turn in radians, and the stress in the middle

    is_given = .not. any(is_free(:, question))
    found    = 0.0_dp
    number   = integral(drag, omega)
    amount   = number % value(solution)
    found(1) = sum(amount % values())
    deallocate(number)

    values: do item = 1, 12

       if (is_symmetric(question) .and. item > 3 .and. item < 7) cycle values

       if (item < 7) number = design % unknown(trim(balance(min(item, 6))))
       if (item > 6) number = design % unknown(trim(merge('kappa_', '      ', is_given)) // trim(numbers(max(item, 7) - 6)))

       amount = number % value(solution)
       found(item + 1) = sum(amount % values()) * merge(-1, 1, is_given .and. item > 6)
       deallocate(number)

    end do values

    print '(a, i0, a, f13.8, a, 3f12.8)', ' question ', question, '   drag', found(1), '   attack, elevator and thrust', found(2:4)
    print '(a, 3f12.8)', '   bank, aileron and rudder    ', found(5:7)
    print '(a, 6f14.8)', merge('   the derivatives of the drag ', '   the places and the spans    ', is_given), found(8:)

    ! How far the tip of the wing goes up, how much it turns, and the
    ! stress in the middle over the largest allowed
    deflections: if (is_elastic(question)) then

       amount = tip_deflection % value(solution)
       tip(1) = sum(amount % values())
       amount = tip_twist % value(solution)
       tip(2) = sum(amount % values())
       number = design % unknown('stress_square')
       amount = number % value(solution)
       tip(3) = sqrt(sum(amount % values()))
       deallocate(number)
       print '(a, 3f12.8)', '   the tip goes up and turns by, and the stress', tip

       if (any(abs(tip / tip_reference(:, question) - 1) > 1.0e-2_dp)) error stop ' FAIL : the bending of the wing'

    end if deflections

    if (any(abs(found - reference(:, question)) > tolerance(:, question))) error stop ' FAIL : the balance of the airplane'

  end subroutine report

  !=====================================================================!
  ! The sum over the modes of a surface, each a function of the place
  ! cos(q): sin(m q) / sin(q), times m where the power is 1. With the
  ! step 2 the m are odd, and the two sides are alike.
  !=====================================================================!

  impure function series(name, power, given_place, largest, step) result(total)

    character(len=*), intent(in)  :: name      ! of the unknowns, before the number of the mode
    integer         , intent(in)  :: power     ! of m
    class(field)    , intent(in)  :: given_place
    integer         , intent(in)  :: largest   ! m
    integer         , intent(in)  :: step      ! of m
    class(field)    , allocatable :: total
    class(field)    , allocatable :: coefficient
    real(dp)                      :: factor(-1:largest, 0:largest)
    character(len=2)              :: digits
    integer                       :: mode, term

    ! Each function by the powers of 2 cos(q)
    factor       = 0.0_dp
    factor(0, 1) = 1.0_dp

    recurrence: do mode = 2, largest
       factor(0:, mode) = factor(:largest - 1, mode - 1) - factor(0:, mode - 2)
    end do recurrence

    powers: do term = 0, largest - 1, step
       modes: do mode = term + 1, largest, 2

          write(digits, '(i0)') mode
          call collect(coefficient, factor(term, mode) * real(mode, dp) ** power * design % unknown(name // trim(digits)))

       end do modes

       call collect(total, coefficient * (2.0_dp * given_place) ** term)
       deallocate(coefficient)

    end do powers

  end function series

  !=====================================================================!
  ! Adds a part to a sum, which starts with its first part.
  !=====================================================================!

  impure subroutine collect(total, part)

    class(field), allocatable, intent(inout) :: total
    class(field), intent(in)                 :: part

    parts: if (allocated(total)) then
       call total % add(part)
    else
       allocate(total, source = part)
    end if parts

  end subroutine collect

end program airplane_balance
