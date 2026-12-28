!=====================================================================!
! An airplane in level flight, held by its wing and its tail, and the
! place of the wing and the span of the tail for the least drag. The
! numbers are those of the plain airplane of the first library, which
! flies at 150 m/s. x runs aft from the nose and z up, lengths are in m
! and a span is that of one side. Forces are divided by the density of
! the air times the square of the speed.
!
! Each surface is a lifting line. At the place y = cos(q) of its span,
! from 0 at the root to 1 at the tip, its circulation is a sum over the
! odd m, and this turns the air down by the angle:
!
!      lift = sum of l_m sin(m q),
!      downwash = sum of m l_m sin(m q) / (4 span sin(q)).
!
! The tail is in the wake of the wing, whose downwash there is twice
! that at the wing. The circulation is the one of the angle of each
! section to this air:
!
!      lift = pi chord cosine (angle - downwash).
!
! Here cosine is that of the sweep. The elevator turns the whole tail.
! The l_m are numbers, and so the law has one multiplier for each: it
! is stated times a sum of the same sines, summed along the span.
!
! The balance has three laws: the forces of the air, of the friction,
! of the weight and of the engines add to zero along x and along z, and
! so do their moments. They fix the angle of attack, the elevator and
! the thrust. A second set of l_m is the change of the first with the
! angle of attack. It gives the stability: how far the lift of such a
! change acts behind the centre of the mass, over the mean chord. The
! drag is the part of the thrust along the flight.
!
! Three questions are asked of the one statement:
!
!      1  the drag of the given airplane, and its derivatives by the
!         places and the spans of the wing and of the tail;
!      2  the place of the wing at which the stability is 0.2, with a
!         span of the tail of 3 m;
!      3  the place of the wing and the span of the tail of the least
!         drag, with a stability of at least 0.2.
!
! The third starts from the second. From the first Newton found no
! solution. The first library asks for a stability of 0.05. With that
! the span of the tail of least drag is 0.84 m, so 0.2 is asked. It is
! then 2.64 m, still less than its chord. A lifting line is a rough
! model of so short a surface, and nothing here limits the angle of the
! elevator, so the third answer is that of this statement and not yet a
! tail to build.
!
! The references are a separate computation, with 100 sines whose law
! holds at 100 places, and a sequence of quadratic problems for the last
! question. With the 6 sines here the drag, the attack, the thrust and
! the shapes are within 0.2 per cent of it, the elevator within 0.6 and
! the derivative by the place of the wing within 1.6. With 8 sines this
! last is within 0.3 per cent, at four times the cost.
!
! The fuselage gives friction and weight and no lift. Not included are
! the fin, the pylons, the skin of the engines, the round tips of the
! surfaces and what the fuselage covers of the wing. The first library
! has them, so its drag is another number.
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

  real(dp)                 , parameter           :: quarter_turn    = acos(-1.0_dp) / 2                                          ! pi / 2
  real(dp)                 , parameter           :: pressure        = 0.9_dp * 150.0_dp ** 2                                     ! the density of the air times the square of the speed, in N / m ** 2
  real(dp)                 , parameter           :: gravity         = 9.81e3_dp / pressure                                       ! the weight of a tonne, over the pressure
  real(dp)                 , parameter           :: friction        = 0.003_dp / 2                                               ! the coefficient of the skin, over the pressure
  real(dp)                 , parameter           :: skin_mass       = 2.7_dp * 6.0e-3_dp                                         ! of the unit of area, in t / m ** 2
  real(dp)                 , parameter           :: payload(2)      = [45.0_dp, 16.2_dp]                                         ! its mass in t and its place, at the height 0
  real(dp)                 , parameter           :: engines(3)      = [5.0_dp, 13.6_dp, -2.3_dp]                                 ! the mass of both, their place and their height
  real(dp)                 , parameter           :: fuselage(2)     = [370.270550_dp, 16.425856_dp]                              ! the area of its skin and the place of the centre
  real(dp)                 , parameter           :: level(2)        = [-1.0_dp, 0.8_dp]                                          ! the height of the root of the wing and of the tail
  real(dp)                 , parameter           :: chord(2)        = [7.2_dp, 4.0_dp]                                           ! of the root
  real(dp)                 , parameter           :: taper(2)        = [0.24_dp, 0.35_dp]                                         ! the chord of the tip over that of the root
  real(dp)                 , parameter           :: sweep(2)        = [0.52_dp, 0.62_dp]                                         ! how far aft the front runs for a unit of the span
  real(dp)                 , parameter           :: dihedral(2)     = [0.09_dp, 0.1_dp]                                          ! how far up it runs
  real(dp)                 , parameter           :: incline(2)      = sqrt(1.0_dp + dihedral ** 2)                               ! the length across the flight for a unit of the span
  real(dp)                 , parameter           :: least_stability = 0.2_dp                                                     ! over the mean chord of the wing
  integer                  , parameter           :: num_modes       = 6                                                          ! the sines of each surface
  character(len=4)         , parameter           :: names(2)        = ['wing', 'tail']                                           ! of the surfaces
  character(len=10)        , parameter           :: numbers(4)      = ['wing_front', 'tail_front', 'wing_span ', 'tail_span ']   ! of the shape
  character(len=10)        , parameter           :: balance(3)      = ['attack    ', 'elevator  ', 'thrust    ']                 ! the unknowns of the balance
  type(continuous_manifold)                      :: along, design
  class(manifold)          , allocatable, target :: beyond, omega
  class(field)             , allocatable         :: x, place, sine_place, attack, elevator, thrust, sine_attack, cosine_attack, mass, mass_aft, mass_up, forward_change, upward_change, pitching_change
  class(field)             , allocatable         :: front, span, wing_span, slope, local_chord, aft, up, centre, measure, angle, resistance, lift, lift_change, downwash, downwash_change, wake
  class(field)             , allocatable         :: skin, skin_aft, skin_up, forward, upward, pitching, forward_slope, upward_slope, pitching_slope, force_x, force_z, circulation_laws
  class(field)             , allocatable         :: drag, density, stability, number, amount, guess, solution
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: item, entry
  logical                                        :: is_fixed
  real(dp)                                       :: given_shape(4, 3), found(8), reference(8, 3), tolerance(8, 3)

  ! The span of a surface: the place is 0 at its root and 1 at its tip
  x          = along % coordinate('x')
  beyond     = along % slice(along % inequality(-x))
  omega      = beyond % slice(beyond % inequality(x - 1.0_dp))
  place      = cosine(quarter_turn * x)
  sine_place = sine(quarter_turn * x)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0))

  ! The unknowns of the balance, and the numbers of the stability, with
  ! the mass in t
  attack          = design % unknown('attack')
  elevator        = design % unknown('elevator')
  thrust          = design % unknown('thrust')
  wing_span       = design % unknown('wing_span')
  mass            = design % unknown('mass')
  mass_aft        = design % unknown('mass_aft')
  mass_up         = design % unknown('mass_up')
  forward_change  = design % unknown('forward_change')
  upward_change   = design % unknown('upward_change')
  pitching_change = design % unknown('pitching_change')
  sine_attack     = sine(attack)
  cosine_attack   = cosine(attack)

  surfaces: do item = 1, 2

     if (item == 2) deallocate(front, span, slope, local_chord, aft, up, centre, measure, angle, lift, lift_change, downwash, downwash_change, resistance, force_x, force_z)

     ! The chord, the line at a quarter of it, and the middle of it
     front       = design % unknown(names(item) // '_front')
     span        = design % unknown(names(item) // '_span')
     local_chord = chord(item) * (1.0_dp - (1.0_dp - taper(item)) * place)
     slope       = sweep(item) - 0.25_dp * chord(item) * (1.0_dp - taper(item)) / span
     aft         = front + 0.25_dp * chord(item) + slope * span * place
     up          = level(item) + dihedral(item) * span * place
     centre      = front + sweep(item) * span * place + 0.5_dp * local_chord

     ! The circulation, its change with the attack, and their downwash
     lift            = sine_place * series(names(item) // '_lift_', 0, place)
     lift_change     = sine_place * series(names(item) // '_change_', 0, place)
     downwash        = series(names(item) // '_lift_', 1, place) / (4.0_dp * span)
     downwash_change = series(names(item) // '_change_', 1, place) / (4.0_dp * span)
     angle           = sine_attack / incline(item)

     ! The tail turns, and is in the wake of the wing
     tails: if (item == 2) then

        wake = span / wing_span * place
        call angle % add(elevator)
        call downwash % add(series('wing_lift_', 1, wake) / (2.0_dp * wing_span))
        call downwash_change % add(series('wing_change_', 1, wake) / (2.0_dp * wing_span))

     end if tails

     ! The circulation is that of the angle of the section to the air
     resistance = root(slope ** 2 + incline(item) ** 2) / (2 * quarter_turn * incline(item) * local_chord)

     if (item == 1) circulation_laws = sine_place ** 2 * series('wing_lambda_', 0, place) * (resistance * lift + downwash - angle)
     if (item == 2) call circulation_laws % add(sine_place ** 2 * series('tail_lambda_', 0, place) * (resistance * lift + downwash - angle))

     call circulation_laws % add(sine_place ** 2 * series(names(item) // '_mu_', 0, place) * (resistance * lift_change + downwash_change - cosine_attack / incline(item)))

     ! The skin on the four faces, and its moments
     measure = 4 * quarter_turn * span * sine_place * local_chord
     call collect(skin, measure)
     call collect(skin_aft, measure * centre)
     call collect(skin_up, measure * up)

     ! The force of the air on both sides, and its moment
     deallocate(measure)
     measure = 2 * quarter_turn * span * sine_place
     force_x = measure * lift * (incline(item) * downwash - sine_attack)
     force_z = measure * lift * (cosine_attack - dihedral(item) / incline(item) * slope * downwash)
     call collect(forward, force_x)
     call collect(upward, force_z)
     call collect(pitching, up * force_x - aft * force_z)

     ! Their change with the angle of attack
     deallocate(force_x, force_z)
     force_x = measure * (lift * (incline(item) * downwash_change - cosine_attack) + lift_change * (incline(item) * downwash - sine_attack))
     force_z = measure * (lift_change * (cosine_attack - dihedral(item) / incline(item) * slope * downwash) &
          & - lift * (sine_attack + dihedral(item) / incline(item) * slope * downwash_change))
     call collect(forward_slope, force_x)
     call collect(upward_slope, force_z)
     call collect(pitching_slope, up * force_x - aft * force_z)

  end do surfaces

  ! The skin of the fuselage
  call skin % add(fuselage(1) * place ** 0)
  call skin_aft % add(fuselage(1) * fuselage(2) * place ** 0)

  ! The drag in kN, and the laws of the circulation, of the masses, of
  ! the balance and of its change, each summed along the span
  drag    = 1.0e-3_dp * pressure * thrust * cosine_attack
  density = drag + circulation_laws
  call density % add(design % unknown('nu_mass') * (mass - payload(1) - engines(1) - skin_mass * skin))
  call density % add(design % unknown('nu_aft') * (mass_aft - payload(1) * payload(2) - engines(1) * engines(2) - skin_mass * skin_aft))
  call density % add(design % unknown('nu_up') * (mass_up - engines(1) * engines(3) - skin_mass * skin_up))
  call density % add(design % unknown('nu_forward') * (forward + friction * skin * cosine_attack + gravity * mass * sine_attack - thrust))
  call density % add(design % unknown('nu_upward') * (upward + friction * skin * sine_attack - gravity * mass * cosine_attack))
  call density % add(design % unknown('nu_pitching') * (pitching + friction * (skin_up * cosine_attack - skin_aft * sine_attack) &
       & + gravity * (mass_up * sine_attack + mass_aft * cosine_attack) - engines(3) * thrust))
  call density % add(design % unknown('mu_forward') * (forward_change - forward_slope + friction * skin * sine_attack))
  call density % add(design % unknown('mu_upward') * (upward_change - upward_slope - friction * skin * cosine_attack))
  call density % add(design % unknown('mu_pitching') * (pitching_change - pitching_slope + friction * (skin_up * sine_attack + skin_aft * cosine_attack)))

  ! What the stability lacks, times the change of the lift
  stability = least_stability * chord(1) * (1.0_dp + taper(1)) / 2 * upward_change + pitching_change - (mass_up * forward_change - mass_aft * upward_change) / mass

  ! The first guess, of the given airplane
  given_shape(:, 1) = [11.4_dp, 30.2_dp, 17.0_dp, 6.2_dp]
  given_shape(:, 2) = [11.4_dp, 30.2_dp, 17.0_dp, 3.0_dp]
  given_shape(:, 3) = given_shape(:, 2)
  guess             = design % residual(design % unknown('tail_front') - given_shape(2, 1)) + design % residual(attack - 0.08_dp) + design % residual(thrust - 1.6_dp) + design % residual(mass - 62.0_dp) + design % residual(mass_aft - 1017.0_dp)
  call guess % add(design % residual(upward_change - 380.0_dp) + design % residual(design % unknown('wing_lift_1') - 1.0_dp) + design % residual(design % unknown('wing_change_1') - 12.0_dp))

  ! The references, in the order in which the numbers are printed
  reference(:, 1) = [32.769479670_dp, 0.084917313_dp, -0.035650247_dp, 1.624098037_dp, -0.401755283_dp, 0.000348121_dp, -0.622675820_dp, 0.379943389_dp]
  reference(:, 2) = [31.410126586_dp, 0.087256558_dp, -0.062665363_dp, 1.557041029_dp, 11.841792633_dp, 30.200000000_dp, 17.000000000_dp, 3.000000000_dp]
  reference(:, 3) = [31.361159012_dp, 0.087698328_dp, -0.075443850_dp, 1.554673876_dp, 11.919962400_dp, 30.200000000_dp, 17.000000000_dp, 2.642205260_dp]

  ! Of the elevator and of the derivatives, less is asked
  tolerance       = 2.0e-3_dp * abs(reference)
  tolerance(3, :) = 6.0e-3_dp * abs(reference(3, :))
  tolerance(5, 1) = 2.0e-2_dp * abs(reference(5, 1))
  tolerance(6, 1) = 1.0e-4_dp
  tolerance(7, 1) = 4.0e-3_dp * abs(reference(7, 1))

  questions: do item = 1, 3

     problem = integral(density, omega) + design % unknown('kappa_tail_front') * design % residual(design % unknown('tail_front') - given_shape(2, item))

     ! The other numbers that a question fixes
     pins: do entry = 1, 4

        if (entry == 2) cycle pins

        is_fixed = item == 1 .or. entry == 3 .or. (item == 2 .and. entry == 4)
        number   = design % unknown(trim(numbers(entry)))

        if (item == 1) call guess % add(design % residual(number - given_shape(entry, 1)))
        if (is_fixed) call problem % add(design % unknown('kappa_' // trim(numbers(entry))) * design % residual(number - given_shape(entry, item)))

        deallocate(number)

     end do pins

     if (item == 2) call problem % add(design % unknown('stability_multiplier') * design % residual(stability))
     if (item == 3) call problem % add(design % unknown('stability_multiplier') * design % inequality(stability))

     solution = problem % unknowns()
     call problem % minimize(solution, guess = guess)

     ! The drag, the balance, the shape and the multipliers
     found    = 0.0_dp
     number   = integral(drag, omega)
     amount   = number % value(solution)
     found(1) = sum(amount % values())
     deallocate(number)

     balances: do entry = 1, 3

        number = design % unknown(trim(balance(entry)))
        amount = number % value(solution)
        found(1 + entry) = sum(amount % values())
        deallocate(number)

     end do balances

     shapes: do entry = 1, 4

        if (item == 1) number = design % unknown('kappa_' // trim(numbers(entry)))
        if (item > 1) number = design % unknown(trim(numbers(entry)))

        amount = number % value(solution)
        found(4 + entry) = sum(amount % values()) * merge(-1, 1, item == 1)
        deallocate(number)

     end do shapes

     print '(a, i0, a, f13.8, a, 3f13.9)', ' question ', item, '   drag', found(1), '   attack, elevator and thrust', found(2:4)
     print '(a, 4f14.8)', merge('   the derivatives of the drag', '   the places and the spans   ', item == 1), found(5:8)

     if (any(abs(found - reference(:, item)) > tolerance(:, item))) error stop ' FAIL : the balance of the airplane'

     deallocate(guess, problem)
     allocate(guess, source = solution)
     deallocate(solution)

  end do questions

  print '(a)', ' PASS : the balance of an airplane by the contract'

contains

  !=====================================================================!
  ! The sum over the modes of a surface, each a function of the place
  ! cos(q): sin(m q) / sin(q) with m odd, times m where the power is 1.
  !=====================================================================!

  impure function series(name, power, given_place) result(total)

    character(len=*), intent(in)  :: name    ! of the unknowns, before the number of the mode
    integer         , intent(in)  :: power   ! of m
    class(field)    , intent(in)  :: given_place
    class(field)    , allocatable :: total
    class(field)    , allocatable :: coefficient
    real(dp)                      :: factor(-1:num_modes, 0:num_modes)
    character(len=1)              :: digit
    integer                       :: mode, term

    ! Each function by the powers of (2 cos(q)) ** 2
    factor       = 0.0_dp
    factor(0, 0) = -1.0_dp
    factor(0, 1) = 1.0_dp

    recurrence: do mode = 2, num_modes
       factor(0:, mode) = factor(:num_modes - 1, mode - 1) - 2 * factor(0:, mode - 1) - factor(0:, mode - 2)
    end do recurrence

    powers: do term = 0, num_modes - 1
       modes: do mode = term + 1, num_modes

          write(digit, '(i1)') mode
          call collect(coefficient, factor(term, mode) * real(2 * mode - 1, dp) ** power * design % unknown(name // digit))

       end do modes

       call collect(total, coefficient * (2.0_dp * given_place) ** (2 * term))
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
