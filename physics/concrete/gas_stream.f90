!=====================================================================!
! The stream of a perfect gas past a section, at a speed below that of
! sound. The gas has no rotation, so its velocity is the gradient of a
! potential, and no viscosity but in the last flow. The first sections
! are elliptic, without a lift. Those after them are of a wing, with a
! sharp tail. The last flow has a shock.
!
! The integral of the pressure over the plane is stationary at the
! flow, by the rule of Bateman, in every change of the potential. The
! conservation of the mass follows from it, and so does the condition
! that no gas passes the wall. So the potential is one field,
! and no law is stated for it. In units of the stream's speed and
! density, with q the speed and M the Mach number of the stream, the
! pressure less that of the stream is:
!
!      ((1 + 0.2 M ** 2 (1 - q ** 2)) ** 3.5 - 1) / (1.4 M ** 2).
!
! The plane about the section is that about a circle of the radius 1,
! where the point z goes to z + slenderness / z. The section has the
! half length 1 + slenderness along the stream, and the half height
! 1 - slenderness. The distance r from the middle is taken by its
! inverse, nearness = 1 / r, so the plane is a rectangle.
!
! The potential is that of a gas of constant density, plus nearness
! times the field change. The integral of the first part is known, and
! it is pi (1 - slenderness) ** 2 / 8 for a quarter of the plane. A
! quarter is enough, since the flow is the same behind the section as
! before it, and below it as above. The change is zero over the middle
! of the section.
!
! The Mach number and the slenderness are the designs. The derivative
! in the slenderness is the work of the pressure on the wall as it
! moves. In three flows the section is given. In the fourth it is
! elastic: a spring holds it round, and the energy of the spring is
! taken off the integral. Its slenderness is then one more number at
! which the same integral is stationary, and the pressure makes the
! section higher than it is long.
!
! The references are a separate computation, by the conservation of the
! mass at the points of Chebyshev in the nearness, with cosines in the
! angle. Its speed at the top of a circle grows by 7 / 6 of the square
! of the Mach number, as is known. That speed has 0.66 of the speed of
! sound in the first flow, and 0.83 in the third. It is a derivative at
! one point, so its errors are up to 7e-6, and those of the others 2e-8.
!
! The section of the wing is that of Joukowski. Its plane is that about
! a circle of the radius scale through the point 1, whose middle is at
! -thickness + i camber, where the point z goes to z + 1 / z. The gas
! also turns round this section, by a number, the circulation:
!
!      lift = 2 pi scale circulation.
!
! Its potential then grows with every turn, so the integral of the
! pressure is not stationary in the circulation. So the conservation of
! the mass is stated here, against a multiplier at every place:
!
!      integral of flux . gradient of (multiplier) = 0.
!
! The gas of constant density that leaves the tail smoothly obeys it
! too, and is taken off the flux, which makes the integral finite far
! away. The multiplier is a field, plus a free number times:
!
!      -2 sin(angle) / (1 - 2 nearness cos(angle) + nearness ** 2).
!
! This part has no slope across the section, and is singular at the
! tail, so its integral vanishes for the one circulation with which the
! gas leaves the tail smoothly. No other law is stated for the tail.
!
! The multipliers of the laws that give the Mach number, the thickness,
! the camber and the angle of attack are the derivatives of the lift,
! all from one solution. No law of these wings reads the pressure on
! the section. It gives the same lift, and no drag, both to 1 per cent
! of the lift.
!
! The last wing is elastic. A spring holds it at the place -0.4, its
! lift and its area are given, and the thickness, the camber and the
! angle follow from three laws. The camber is the objective, and its
! derivatives in the lift and in the area are again two multipliers.
!
! The references of the wing are the same statement with the degree 16,
! in a separate program, whose lift agrees to 5e-5 with waves in the
! angle in place of polynomials. Those of the elastic wing settle there
! to 1 per cent for the derivatives. With 2 cells of the degree 6 the
! lift is right to 8e-4 and its derivatives to 2.3 per cent. The camber
! of the elastic wing is right to 0.7 per cent, and its derivatives in
! the lift and in the area to 4 and 11 per cent, since they read the
! pressure near the tail. Each multiplier is equal to a difference of
! the program's own numbers to 5 digits, so these are the errors of the
! cells. With the degree 10 those are 1 and 5 per cent.
!
! In the last flow the stream at the Mach number 0.83 passes an ellipse
! of 12 per cent. Beside it the gas reaches 1.25 times the speed of
! sound, and comes back below it by a shock, near nine tenths of the
! length. Without a viscosity the equation has no smooth flow there. So
! the gas resists the change of its volume, by the number viscosity,
! and its temperature is lowered by the divergence of the velocity:
!
!      1 + 0.2 M ** 2 (1 - q ** 2 + 2 viscosity divergence).
!
! The divergence is one more field, by one more law. The drag is the
! integral of the pressure along the section, less the part that the
! viscosity takes. It is 0.01053, and by its derivative in the viscosity
! 0.0063 of it remains without one: that is the drag of the shock.
! Smaller viscosities give 0.0066.
!
! The mass and the total energy are kept across this shock, and so is
! the entropy, while the momentum is not, where in a true shock the
! entropy grows. The two agree while the shock is weak, up to about 1.3
! times the speed of sound. A stronger one is too strong here, and lies
! too far back. The angle is a function of the coordinate station, by
! which the points are close together near the shock.
!
! The references of this flow are the same statement on a finer mesh in
! a separate program. They test the cells and the derivatives, not the
! model of the shock. The four numbers are right to 1 per cent.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program gas_stream

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, root => sqrt, exponential => exp
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: quarter_turn         = acos(0.0_dp)                                           ! pi / 2
  real(dp)                 , parameter           :: stiffness            = 10.0_dp                                                ! of the spring in the last elliptic section
  real(dp)                 , parameter           :: given_mach(4)        = [0.3_dp, 0.5_dp, 0.7_dp, 0.3_dp]                       ! of each stream
  real(dp)                 , parameter           :: given_slenderness(4) = [0.0_dp, 0.6_dp, 0.8_dp, 0.0_dp]                       ! of each section, the last with no load
  character(len=*)         , parameter           :: design_name(4)       = ['mach     ', 'thickness', 'camber   ', 'attack   ']   ! of the numbers that give a wing in a stream
  real(dp)                 , parameter           :: given_design(4)      = [0.3_dp, 0.08_dp, 0.1_dp, quarter_turn / 45]           ! the angle is 2 degrees
  real(dp)                 , parameter           :: wing_mach(2)         = [0.3_dp, 0.5_dp]                                       ! of the two streams, the second of the elastic wing too
  type(continuous_manifold)                      :: ray, turn, design
  class(manifold)          , allocatable, target :: reach, quarter, omega, middle, crest, plane, surface
  class(field)             , allocatable         :: nearness, angle, change, mach, slenderness, radial, circular, stretch, excess, ellipse_pressure, top_speed
  class(field)             , allocatable         :: objective, solution, rest
  class(field)             , allocatable         :: thickness, camber, attack, circulation, scale, stream_cosine, stream_sine, section_x, section_y, lambda, lambda_tail, station, conservation
  class(field)             , allocatable         :: lift, wing_pressure, x_slope, y_slope
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: flow
  real(dp)                                       :: reference(4, 4)

  ! The integral of the pressure, its derivatives in the Mach number
  ! and in the slenderness, and the speed at the top. For the elastic
  ! section the third is its slenderness
  reference(:, 1) = [0.4159100974_dp, 0.1752684460_dp, -0.8412222947_dp, 2.1339481672_dp]
  reference(:, 2) = [0.0732233772_dp, 0.0538345369_dp, -0.3688926245_dp, 1.3046259480_dp]
  reference(:, 3) = [0.0223348925_dp, 0.0338887862_dp, -0.2260727953_dp, 1.1679450954_dp]
  reference(:, 4) = [0.4975360597_dp, 0.2212599469_dp, -0.0924692358_dp, 2.4012248524_dp]

  ! The nearness and the angle, their product, the line over the middle
  ! of the section, and the top of the section
  nearness = ray % coordinate('nearness')
  reach    = ray % slice(ray % inequality(-nearness) + ray % inequality(nearness - 1.0_dp))
  angle    = turn % coordinate('angle')
  quarter  = turn % slice(turn % inequality(-angle) + turn % inequality(angle - quarter_turn))
  omega    = reach * quarter
  middle   = omega % slice(angle - quarter_turn)
  crest    = middle % slice(nearness - 1.0_dp)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 8, 0, is_locked = .true.))

  change      = omega % field('change')
  mach        = design % field('mach')
  slenderness = design % field('slenderness')

  ! The velocity along the ray and across it is that of the stream, plus
  ! nearness ** 2 times these two
  radial   = -1.0_dp * (cosine(angle) + change + nearness * change % derivative(nearness))
  circular = change % derivative(angle) - sine(angle)

  ! The plane about the section over that about the circle, and the
  ! square of the speed less 1, over nearness ** 2 and with that ratio
  stretch = elliptic_stretch()
  excess  = 2.0_dp * (cosine(angle) * radial - sine(angle) * circular) + 2.0_dp * slenderness * cosine(2.0_dp * angle) &
       &  + nearness ** 2 * (radial ** 2 + circular ** 2 - slenderness ** 2)

  ellipse_pressure = pressure(nearness ** 2 * excess / stretch)

  objective = integral(((stretch * ellipse_pressure + nearness ** 2 * excess / 2.0_dp) / nearness ** 4 &
       &    - ((change + nearness * change % derivative(nearness)) ** 2 + change % derivative(angle) ** 2) / 2.0_dp) * nearness &
       &    + (1.0_dp - slenderness) ** 2 / 4.0_dp, omega)
  top_speed = integral((2.0_dp - change % derivative(angle)) / (1.0_dp + slenderness), crest)

  flows: do flow = 1, 4

     if (allocated(problem)) deallocate(problem, solution, rest)

     problem = objective + design % field('kappa_mach') * design % residual(given_mach(flow) - mach) + middle % field('nu') * middle % residual(change)
     rest    = design % residual(mach - given_mach(flow)) + design % residual(slenderness - given_slenderness(flow))

     ! The section is given, or it is a spring
     section: if (flow < 4) then
        call problem % add(design % field('kappa_slenderness') * design % residual(given_slenderness(flow) - slenderness))
     else
        call problem % add(integral(slenderness ** 2 * (-stiffness / (2 * quarter_turn)), omega))
     end if section

     solution = problem % fields()
     call problem % minimize(solution, guess = rest)

     print '(a, 2f5.1)', ' a stream past an ellipse, the Mach number and the slenderness', given_mach(flow), given_slenderness(flow)

     call test_quantity('the integral of the pressure', objective, reference(1, flow), 1.0e-7_dp)
     call test_quantity('its derivative in the Mach number', design % field('kappa_mach'), reference(2, flow), 1.0e-7_dp)

     if (flow < 4) call test_quantity('its derivative in the slenderness', design % field('kappa_slenderness'), reference(3, flow), 1.0e-6_dp)
     if (flow == 4) call test_quantity('the slenderness', slenderness, reference(3, flow), 1.0e-6_dp)

     call test_quantity('the speed at the top', top_speed, reference(4, flow), 1.0e-4_dp)

  end do flows

  call test_wings()
  call test_shock()

  print '(a)', ' PASS : the stream of a gas past a section by the contract'

contains

  !=====================================================================!
  ! The plane about the ellipse over that about the circle.
  !=====================================================================!

  impure function elliptic_stretch() result(ratio)

    class(field), allocatable :: ratio

    ratio = 1.0_dp - 2.0_dp * slenderness * cosine(2.0_dp * angle) * nearness ** 2 + slenderness ** 2 * nearness ** 4

  end function elliptic_stretch

  !=====================================================================!
  ! The temperature of the gas over that of the stream, where the square
  ! of the speed is that of the stream plus this excess.
  !=====================================================================!

  impure function temperature(excess) result(ratio)

    class(field), intent(in)  :: excess
    class(field), allocatable :: ratio

    ratio = 1.0_dp - 0.2_dp * mach ** 2 * excess

  end function temperature

  !=====================================================================!
  ! The pressure of the gas less that of the stream. The root to the
  ! power 7 is the power 3.5.
  !=====================================================================!

  impure function pressure(excess) result(rise)

    class(field), intent(in)  :: excess
    class(field), allocatable :: rise

    rise = (root(temperature(excess)) ** 7 - 1.0_dp) / (1.4_dp * mach ** 2)

  end function pressure

  !=====================================================================!
  ! Tests one quantity of the solution against its reference.
  !=====================================================================!

  impure subroutine test_quantity(name, quantity, expected, bound)

    character(len=*) , intent(in)  :: name
    class(field)     , intent(in)  :: quantity
    real(dp)         , intent(in)  :: expected, bound
    class(field)     , allocatable :: amount
    character(len=54)              :: label
    real(dp)                       :: error

    amount = quantity % value(solution)
    error  = abs(sum(amount % values()) - expected)
    label = name

    print '(a, a, f14.9, a, es9.1)', '    ', label, sum(amount % values()), '   error', error

    if (error > bound) error stop ' FAIL : the stream of a gas past a section'

  end subroutine test_quantity

  !=====================================================================!
  ! States the section of a wing: the direction of the stream in the
  ! plane about its circle, the points of the section, and the plane
  ! about it over that about the circle.
  !=====================================================================!

  impure subroutine state_section()

    class(field), allocatable :: half_length, x, y

    thickness = design % field('thickness')
    camber    = design % field('camber')
    attack    = design % field('attack')

    half_length   = 1.0_dp + thickness
    scale         = root(half_length ** 2 + camber ** 2)
    stream_cosine = (half_length * cosine(attack) - camber * sine(attack)) / scale
    stream_sine   = (half_length * sine(attack) + camber * cosine(attack)) / scale

    ! The point z times the nearness, and the point z + 1 / z of the
    ! section, where the nearness is one
    x         = nearness + half_length * (cosine(angle) - nearness) + camber * sine(angle)
    y         = half_length * sine(angle) - camber * (cosine(angle) - nearness)
    section_x = x * (1.0_dp + 1.0_dp / (x ** 2 + y ** 2))
    section_y = y * (1.0_dp - 1.0_dp / (x ** 2 + y ** 2))

    ! It is zero at the tail
    stretch = scale ** 2 * (1.0_dp - 2.0_dp * nearness * cosine(angle) + nearness ** 2) * ((x + nearness) ** 2 + y ** 2) / (x ** 2 + y ** 2) ** 2

  end subroutine state_section

  !=====================================================================!
  ! States the flow about a section: the square of its speed, and the
  ! conservation of the mass. The flux beside that of the flow of
  ! constant density that leaves the tail smoothly is taken against the
  ! gradient of the multiplier. A gas may resist the change of its
  ! volume; its temperature is then that of a higher speed.
  !=====================================================================!

  impure subroutine state_flow(resistance)

    class(field), intent(in) , optional :: resistance
    class(field), allocatable           :: wind_cosine, wind_sine, smooth_radial, smooth_circular, turning, density_rise, radial_flux, circular_flux, multiplier

    change = plane % field('change')
    lambda = plane % field('lambda')

    ! The smooth flow, along the ray and across it
    wind_cosine     = cosine(angle) * stream_cosine + sine(angle) * stream_sine
    wind_sine       = sine(angle) * stream_cosine - cosine(angle) * stream_sine
    smooth_radial   = (1.0_dp - nearness ** 2) * wind_cosine
    smooth_circular = -1.0_dp * (1.0_dp + nearness ** 2) * wind_sine - 2.0_dp * nearness * stream_sine

    ! What the velocity has beside it. Far away the gas turns as in a
    ! stream at this Mach number
    turning  = root(1.0_dp - mach ** 2) / (1.0_dp - mach ** 2 * wind_sine ** 2)
    radial   = -1.0_dp * nearness ** 2 * (change + nearness * change % derivative(nearness))
    circular = 2.0_dp * nearness * stream_sine - nearness * circulation * turning + nearness ** 2 * change % derivative(angle)

    ! The square of the speed less 1, and the density less 1
    excess = ((smooth_radial + radial) ** 2 + (smooth_circular + circular) ** 2) / stretch - 1.0_dp

    if (present(resistance)) call excess % add(-2.0_dp * resistance)

    density_rise = root(temperature(excess)) ** 5 - 1.0_dp

    radial_flux   = density_rise * (smooth_radial + radial) + radial
    circular_flux = density_rise * (smooth_circular + circular) + circular
    multiplier    = lambda - lambda_tail * (2.0_dp * sine(angle) / (1.0_dp - 2.0_dp * nearness * cosine(angle) + nearness ** 2))

    conservation = integral((circular_flux * multiplier % derivative(angle) - radial_flux * (multiplier + nearness * multiplier % derivative(nearness))) / nearness * angle % derivative(station), plane)

  end subroutine state_flow

  !=====================================================================!
  ! Tests three wings: two that are given, and an elastic one. The
  ! second and the third start from the solution before.
  !=====================================================================!

  impure subroutine test_wings()

    class(manifold), allocatable :: round
    integer                      :: wing, item

    ! The whole plane about the circle, from the tail round to the tail,
    ! and the section
    round   = turn % slice(turn % inequality(-angle) + turn % inequality(angle - 4 * quarter_turn))
    plane   = reach * round
    surface = plane % slice(nearness - 1.0_dp)

    allocate(plane % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0, is_locked = .true.))

    station     = angle
    circulation = design % field('circulation')
    lambda_tail = design % field('lambda_tail')

    call state_section()
    call state_flow()

    lift          = integral(scale * circulation, plane)
    wing_pressure = pressure(excess)
    x_slope       = section_x % derivative(angle)
    y_slope       = section_y % derivative(angle)

    ! The first guess of the first wing
    deallocate(rest)
    allocate(rest, source = design % residual(circulation - 0.25_dp) + design % residual(mach - wing_mach(1)))

    guesses: do item = 2, 4
       call rest % add(design % residual(design % field(trim(design_name(item))) - given_design(item)))
    end do guesses

    wings: do wing = 1, 2
       call test_given_wing(wing)
    end do wings

    call test_elastic_wing()

  end subroutine test_wings

  !=====================================================================!
  ! States the Lagrangian of a wing: its objective, the conservation of
  ! the mass, and that the flow and the multiplier repeat after a turn.
  !=====================================================================!

  impure subroutine state_wing(wing_objective)

    class(field), intent(in) :: wing_objective

    deallocate(problem)

    problem = wing_objective + reach % field('period_change') * plane % residual(change % derivative(angle)) &
         &  + reach % field('period_lambda') * plane % residual(lambda % derivative(angle))
    call problem % add(conservation)

  end subroutine state_wing

  !=====================================================================!
  ! Solves for a wing. Its solution is the first guess of the next one.
  !=====================================================================!

  impure subroutine solve_wing()

    deallocate(solution)

    solution = problem % fields()
    call problem % minimize(solution, guess = rest)

    deallocate(rest)
    allocate(rest, source = solution)

  end subroutine solve_wing

  !=====================================================================!
  ! Tests the force of the pressure on the wing: across the stream it is
  ! the lift, and along it there is none.
  !=====================================================================!

  impure subroutine test_pressure(expected_lift, bound)

    real(dp), intent(in) :: expected_lift, bound

    call test_quantity('the lift by the pressure', integral(wing_pressure * (cosine(attack) * x_slope + sine(attack) * y_slope), surface), expected_lift, bound)
    call test_quantity('the drag by the pressure', integral(wing_pressure * (sine(attack) * x_slope - cosine(attack) * y_slope), surface), 0.0_dp, bound)

  end subroutine test_pressure

  !=====================================================================!
  ! Tests a wing whose numbers are given: its lift, and the derivatives
  ! of the lift in the Mach number, the thickness, the camber and the
  ! angle.
  !=====================================================================!

  impure subroutine test_given_wing(wing)

    integer , intent(in) :: wing
    real(dp), parameter  :: wing_lift(2)       = [1.82355_dp, 2.05296_dp]                                                                                            ! of each stream
    real(dp), parameter  :: lift_slope(4, 2)   = reshape([0.69029_dp, 0.55462_dp, 13.2795_dp, 14.2973_dp, 1.81851_dp, 1.00228_dp, 15.1992_dp, 16.3607_dp], [4, 2])   ! in each number
    real(dp), parameter  :: slope_tolerance(4) = [2.0e-2_dp, 3.0e-2_dp, 5.0e-3_dp, 5.0e-2_dp]                                                                        ! of each derivative
    real(dp)             :: given(4)
    integer              :: item

    given = [wing_mach(wing), given_design(2:)]

    call state_wing(lift)

    laws: do item = 1, 4
       call problem % add(design % field('kappa_' // trim(design_name(item))) * design % residual(given(item) - design % field(trim(design_name(item)))))
    end do laws

    call solve_wing()

    print '(a, 4f8.4)', ' a stream past a wing, the Mach number, the thickness, the camber and the angle', given

    call test_quantity('the lift', lift, wing_lift(wing), 2.0e-3_dp)

    slopes: do item = 1, 4
       call test_quantity('its derivative in the ' // design_name(item), design % field('kappa_' // trim(design_name(item))), lift_slope(item, wing), slope_tolerance(item))
    end do slopes

    call test_pressure(wing_lift(wing), 1.0e-2_dp)

  end subroutine test_given_wing

  !=====================================================================!
  ! Tests the elastic wing. Its lift and its area are given, and the
  ! moment of the pressure about the axis turns the spring. The moment
  ! is positive where it turns the nose up. The objective is the camber.
  !=====================================================================!

  impure subroutine test_elastic_wing()

    real(dp)    , parameter   :: given_lift     = 2.0_dp         ! in the units of the stream, as every lift here
    real(dp)    , parameter   :: given_area     = 0.9492107_dp   ! that of the two wings that are given
    real(dp)    , parameter   :: axis           = -0.4_dp        ! where the spring holds the wing, whose tail is at 2
    real(dp)    , parameter   :: turn_stiffness = 40.0_dp        ! of this spring
    class(field), allocatable :: moment, area

    moment = -1.0_dp * wing_pressure * ((section_x - axis) * x_slope + section_y * y_slope)
    area   = (section_x * y_slope - section_y * x_slope) / 2.0_dp

    call state_wing(integral(camber / (4 * quarter_turn), plane))

    ! The Mach number, the lift, the area and the spring
    call problem % add(design % field('kappa_mach') * design % residual(wing_mach(2) - mach))
    call problem % add(design % field('kappa_lift') * design % residual(given_lift - 4 * quarter_turn * scale * circulation))
    call problem % add(integral(design % field('kappa_area') * (given_area / (4 * quarter_turn) - area), surface))
    call problem % add(integral(design % field('kappa_spring') * (turn_stiffness / (4 * quarter_turn) * attack - moment), surface))

    call solve_wing()

    print '(a, 2f8.4)', ' a stream past an elastic wing, the Mach number and the lift', wing_mach(2), given_lift

    call test_quantity('the camber', camber, 0.15949_dp, 2.0e-3_dp)
    call test_quantity('its derivative in the lift', design % field('kappa_lift'), 0.0780_dp, 4.0e-3_dp)
    call test_quantity('its derivative in the area', design % field('kappa_area'), -0.0091_dp, 2.0e-3_dp)
    call test_quantity('the thickness', thickness, 0.078902_dp, 1.0e-4_dp)
    call test_quantity('the angle', attack, -0.02374_dp, 2.0e-3_dp)
    call test_pressure(given_lift, 2.0e-2_dp)

  end subroutine test_elastic_wing

  !=====================================================================!
  ! Tests an ellipse in a stream so fast that the gas passes the speed
  ! of sound beside it, and comes back below it by a shock: its drag,
  ! and the derivatives of the drag in the three designs. The laws are
  ! solved first, at a viscosity made smaller in steps, each solution
  ! the first guess of the next. Then the drag is added.
  !=====================================================================!

  impure subroutine test_shock()

    real(dp)       , parameter   :: shock_mach        = 0.83_dp                                     ! of the stream
    real(dp)       , parameter   :: shock_slenderness = 0.786_dp                                    ! a section of 12 per cent
    real(dp)       , parameter   :: path(3)           = [0.1_dp, 0.04_dp, 0.02_dp]                  ! the viscosities
    real(dp)       , parameter   :: place             = 0.72_dp                                     ! the angle near the shock, about which the points are close
    real(dp)       , parameter   :: width             = 0.15_dp                                     ! of the angles where they are
    real(dp)       , parameter   :: first_station     = -asinh(place / width)                       ! that of the tail, at the angle 0
    real(dp)       , parameter   :: last_station      = asinh((2 * quarter_turn - place) / width)   ! that of the nose, at the angle pi
    class(manifold), allocatable :: layer, upper
    class(field)   , allocatable :: viscosity, divergence, mu, resistance, drag
    integer                      :: step

    ! The upper half of the plane, from the tail to the nose. The angle
    ! is a function of the station
    station = turn % coordinate('station')
    layer   = reach
    upper   = turn % slice(turn % inequality(first_station - station) + turn % inequality(station - last_station))
    angle   = place + width / 2.0_dp * (exponential(station) - exponential(-station))

    allocate(layer % basis, source = polynomial(0.0_dp, 1.0_dp, 1, 8, 0, is_locked = .true.))
    allocate(upper % basis, source = polynomial(0.0_dp, 1.0_dp, 6, 7, 0, is_locked = .true.))

    plane   = layer * upper
    surface = plane % slice(nearness - 1.0_dp)

    ! The stream comes along the ellipse, and does not turn round it
    circulation   = 0.0_dp * nearness
    lambda_tail   = 0.0_dp * nearness
    stream_sine   = 0.0_dp * nearness
    stream_cosine = 1.0_dp + 0.0_dp * nearness
    stretch       = elliptic_stretch()

    ! The divergence of the velocity over nearness ** 3
    viscosity  = design % field('viscosity')
    divergence = plane % field('divergence')
    mu         = plane % field('mu')
    resistance = viscosity * nearness ** 3 * divergence

    call state_flow(resistance)

    drag = integral((1.0_dp - slenderness) / (1.0_dp + slenderness) * (-2.0_dp) * cosine(angle) &
         &        * (pressure(excess) - root(temperature(excess)) ** 5 * resistance) * angle % derivative(station), surface)

    steps: do step = 1, size(path)

       deallocate(problem)

       problem = design % field('kappa_mach') * design % residual(shock_mach - mach) &
            &  + design % field('kappa_slenderness') * design % residual(shock_slenderness - slenderness) &
            &  + design % field('kappa_viscosity') * design % residual(path(step) - viscosity)
       call problem % add(conservation)
       call problem % add(integral((stretch * divergence * mu + (circular * mu % derivative(angle) / nearness - radial * mu % derivative(nearness)) / nearness) &
            &                      * angle % derivative(station), plane))

       first: if (step == 1) then

          deallocate(rest)
          allocate(rest, source = design % residual(mach - shock_mach) + design % residual(slenderness - shock_slenderness) &
               &                + design % residual(viscosity - path(1)))

       end if first

       call solve_wing()

    end do steps

    ! The drag, whose derivatives are the multipliers
    call problem % add(drag)
    call solve_wing()

    print '(a, 3f8.4)', ' a stream past an ellipse with a shock, the Mach number, the slenderness and the viscosity', shock_mach, shock_slenderness, path(3)

    call test_quantity('the drag', drag, 0.0105365_dp, 5.0e-5_dp)
    call test_quantity('its derivative in the Mach number', design % field('kappa_mach'), 0.700353_dp, 1.0e-2_dp)
    call test_quantity('its derivative in the slenderness', design % field('kappa_slenderness'), -0.428985_dp, 1.0e-2_dp)
    call test_quantity('its derivative in the viscosity', design % field('kappa_viscosity'), 0.214772_dp, 5.0e-3_dp)

  end subroutine test_shock

end program gas_stream
