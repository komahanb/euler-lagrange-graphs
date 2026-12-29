!=====================================================================!
! The stream of a perfect gas past a section, at a speed below that of
! sound. The gas has no viscosity and no rotation, so its velocity is
! the gradient of a potential. The first sections are elliptic, without
! a lift. The last ones are those of a wing, with a sharp tail.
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
! pressure near the tail. With the degree 10 those are 1 and 5 per cent.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program gas_stream

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold, residual, assignment(=)
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: quarter_turn         = acos(0.0_dp)                                   ! pi / 2
  real(dp)                 , parameter           :: stiffness            = 10.0_dp                                        ! of the spring in the last elliptic section
  real(dp)                 , parameter           :: given_mach(4)        = [0.3_dp, 0.5_dp, 0.7_dp, 0.3_dp]               ! of each stream
  real(dp)                 , parameter           :: given_slenderness(4) = [0.0_dp, 0.6_dp, 0.8_dp, 0.0_dp]               ! of each section, the last with no load
  real(dp)                 , parameter           :: tolerance(4)         = [1.0e-7_dp, 1.0e-7_dp, 1.0e-6_dp, 1.0e-4_dp]   ! of each result
  character(len=*)         , parameter           :: number_name(2)       = ['kappa_slenderness', 'slenderness      ']     ! of the third result, for a given section and for the spring
  type(continuous_manifold)                      :: ray, turn, design
  class(manifold)          , allocatable, target :: reach, quarter, omega, middle, crest, plane, surface
  class(field)             , allocatable         :: nearness, angle, change, mach, slenderness, radial, circular, stretch, excess, ellipse_pressure, top_speed
  class(field)             , allocatable         :: objective, solution, rest
  class(field)             , allocatable         :: thickness, camber, attack, circulation, scale, stream_cosine, stream_sine, section_x, section_y, lambda, conservation
  class(lagrangian)        , allocatable         :: problem
  class(residual)          , allocatable, target :: quantities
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

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 8, 0))

  change      = omega % field('change')
  mach        = design % field('mach')
  slenderness = design % field('slenderness')

  ! The velocity along the ray and across it is that of the stream, plus
  ! nearness ** 2 times these two
  radial   = -1.0_dp * (cosine(angle) + change + nearness * change % derivative(nearness))
  circular = change % derivative(angle) - sine(angle)

  ! The plane about the section over that about the circle, and the
  ! square of the speed less 1, over nearness ** 2 and with that ratio
  stretch = 1.0_dp - 2.0_dp * slenderness * cosine(2.0_dp * angle) * nearness ** 2 + slenderness ** 2 * nearness ** 4
  excess  = 2.0_dp * (cosine(angle) * radial - sine(angle) * circular) + 2.0_dp * slenderness * cosine(2.0_dp * angle) &
       &  + nearness ** 2 * (radial ** 2 + circular ** 2 - slenderness ** 2)

  ellipse_pressure = pressure(nearness ** 2 * excess / stretch)

  objective = integral(((stretch * ellipse_pressure + nearness ** 2 * excess / 2.0_dp) / nearness ** 4 &
       &    - ((change + nearness * change % derivative(nearness)) ** 2 + change % derivative(angle) ** 2) / 2.0_dp) * nearness &
       &    + (1.0_dp - slenderness) ** 2 / 4.0_dp, omega)
  top_speed = integral((2.0_dp - change % derivative(angle)) / (1.0_dp + slenderness), crest)

  flows: do flow = 1, 4

     if (allocated(problem)) deallocate(problem, solution, rest, quantities)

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

     quantities = design % residual(objective) + design % residual(design % field('kappa_mach')) &
          &     + design % residual(design % field(trim(number_name(merge(1, 2, flow < 4))))) + design % residual(top_speed)

     call test_quantities(' stream of a gas', [given_mach(flow), given_slenderness(flow)], reference(:, flow), tolerance)

  end do flows

  call test_wings()

  print '(a)', ' PASS : the stream of a gas past a section by the contract'

contains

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
  ! Tests the quantities of a solution against the references.
  !=====================================================================!

  impure subroutine test_quantities(name, given, expected, bound)

    character(len=*) , intent(in)  :: name
    real(dp)         , intent(in)  :: given(2), expected(:), bound(:)
    class(residual)  , pointer     :: quantity
    class(field)     , allocatable :: amount
    character(len=48)              :: layout
    real(dp)                       :: stationary_values(size(expected))
    integer                        :: item

    values: do item = 1, size(expected)

       quantity => quantities % law(item)
       amount                  = quantity % equation % value(solution)
       stationary_values(item) = sum(amount % values())

    end do values

    write(layout, '(a, i0, a, i0, a)') '(a, 2f5.1, a, ', size(expected), 'f14.9, a, ', size(expected), 'es9.1)'
    print layout, name, given, '  ', stationary_values, '   errors', abs(stationary_values - expected)

    if (any(abs(stationary_values - expected) > bound)) error stop ' FAIL : the stream of a gas past a section'

  end subroutine test_quantities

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
  ! States the flow about the wing: the square of its speed, and the
  ! conservation of the mass. The flux beside that of the flow of
  ! constant density that leaves the tail smoothly is taken against the
  ! gradient of the multiplier.
  !=====================================================================!

  impure subroutine state_flow()

    class(field), allocatable :: wind_cosine, wind_sine, smooth_radial, smooth_circular, turning, density_rise, radial_flux, circular_flux, multiplier

    change      = plane % field('change')
    lambda      = plane % field('lambda')
    circulation = design % field('circulation')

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
    excess       = ((smooth_radial + radial) ** 2 + (smooth_circular + circular) ** 2) / stretch - 1.0_dp
    density_rise = root(temperature(excess)) ** 5 - 1.0_dp

    radial_flux   = density_rise * (smooth_radial + radial) + radial
    circular_flux = density_rise * (smooth_circular + circular) + circular
    multiplier    = lambda - design % field('lambda_tail') * (2.0_dp * sine(angle) / (1.0_dp - 2.0_dp * nearness * cosine(angle) + nearness ** 2))

    conservation = integral((circular_flux * multiplier % derivative(angle) - radial_flux * (multiplier + nearness * multiplier % derivative(nearness))) / nearness, plane)

  end subroutine state_flow

  !=====================================================================!
  ! Tests three wings: two that are given, for the lift and its
  ! derivatives, and an elastic one, for its camber. The pressure on
  ! each gives the lift too, and no drag.
  !=====================================================================!

  impure subroutine test_wings()

    character(len=*), parameter   :: design_name(3)  = ['thickness', 'camber   ', 'attack   ']   ! of the numbers of a wing
    real(dp)        , parameter   :: wing_mach(3)    = [0.3_dp, 0.5_dp, 0.5_dp]                  ! of each stream
    real(dp)        , parameter   :: given_design(3) = [0.08_dp, 0.1_dp, quarter_turn / 45]      ! the angle is 2 degrees
    real(dp)        , parameter   :: given_lift      = 2.0_dp                                    ! of the elastic wing
    real(dp)        , parameter   :: given_area      = 0.9492107_dp                              ! that of the wing that is given
    real(dp)        , parameter   :: axis            = -0.4_dp                                   ! where the spring holds the wing, whose tail is at 2
    real(dp)        , parameter   :: turn_stiffness  = 40.0_dp                                   ! of this spring
    class(manifold) , allocatable :: round
    class(field)    , allocatable :: lift, wing_pressure, x_slope, y_slope, moment, area
    real(dp)                      :: wing_reference(7, 3), wing_tolerance(7, 3)
    integer                       :: wing, item

    ! The lift, its derivatives in the Mach number, the thickness, the
    ! camber and the angle, and the lift and the drag by the pressure.
    ! For the elastic wing, the camber, its derivatives in the lift and
    ! in the area, the thickness, the angle, and the same two
    wing_reference(:, 1) = [1.82355_dp, 0.69029_dp, 0.55462_dp, 13.2795_dp, 14.2973_dp, 1.82355_dp, 0.0_dp]
    wing_reference(:, 2) = [2.05296_dp, 1.81851_dp, 1.00228_dp, 15.1992_dp, 16.3607_dp, 2.05296_dp, 0.0_dp]
    wing_reference(:, 3) = [0.15949_dp, 0.0780_dp, -0.0091_dp, 0.078902_dp, -0.02374_dp, given_lift, 0.0_dp]
    wing_tolerance(:, 1) = [2.0e-3_dp, 2.0e-2_dp, 3.0e-2_dp, 5.0e-3_dp, 5.0e-2_dp, 1.0e-2_dp, 1.0e-2_dp]
    wing_tolerance(:, 2) = wing_tolerance(:, 1)
    wing_tolerance(:, 3) = [2.0e-3_dp, 4.0e-3_dp, 2.0e-3_dp, 1.0e-4_dp, 2.0e-3_dp, 2.0e-2_dp, 2.0e-2_dp]

    ! The whole plane about the circle, from the tail round to the tail,
    ! and the section
    round   = turn % slice(turn % inequality(-angle) + turn % inequality(angle - 4 * quarter_turn))
    plane   = reach * round
    surface = plane % slice(nearness - 1.0_dp)

    allocate(plane % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0))

    call state_section()
    call state_flow()

    ! The lift, and the pressure with its moment about the axis, which
    ! is positive where it turns the nose up
    lift          = integral(scale * circulation, plane)
    wing_pressure = pressure(excess)
    x_slope       = section_x % derivative(angle)
    y_slope       = section_y % derivative(angle)
    moment        = -1.0_dp * wing_pressure * ((section_x - axis) * x_slope + section_y * y_slope)
    area          = (section_x * y_slope - section_y * x_slope) / 2.0_dp

    ! The first guess of the first wing. Every other starts from the
    ! solution before
    deallocate(rest)
    allocate(rest, source = design % residual(circulation - 0.25_dp) + design % residual(mach - wing_mach(1)))

    guesses: do item = 1, 3
       call rest % add(design % residual(design % field(trim(design_name(item))) - given_design(item)))
    end do guesses

    wings: do wing = 1, 3

       deallocate(problem, solution, quantities, objective)

       if (wing < 3) allocate(objective, source = lift)
       if (wing > 2) allocate(objective, source = integral(camber / (4 * quarter_turn), plane))

       ! The Mach number, the mass, and that all repeats after a turn
       problem = objective + design % field('kappa_mach') * design % residual(wing_mach(wing) - mach) &
            &  + reach % field('period_change') * plane % residual(change % derivative(angle)) &
            &  + reach % field('period_lambda') * plane % residual(lambda % derivative(angle))
       call problem % add(conservation)

       quantities = design % residual(objective)

       ! The numbers of the wing are given, or the lift, the area and
       ! the spring give them
       section: if (wing < 3) then

          call quantities % add(design % residual(design % field('kappa_mach')))

          numbers: do item = 1, 3

             call problem % add(design % field('kappa_' // trim(design_name(item))) * design % residual(given_design(item) - design % field(trim(design_name(item)))))
             call quantities % add(design % residual(design % field('kappa_' // trim(design_name(item)))))

          end do numbers

       else

          call problem % add(design % field('kappa_lift') * design % residual(given_lift - 4 * quarter_turn * scale * circulation))
          call problem % add(integral(design % field('kappa_area') * (given_area / (4 * quarter_turn) - area), surface))
          call problem % add(integral(design % field('kappa_spring') * (turn_stiffness / (4 * quarter_turn) * attack - moment), surface))

          quantities = design % residual(objective) + design % residual(design % field('kappa_lift')) + design % residual(design % field('kappa_area')) &
               &     + design % residual(thickness) + design % residual(attack)

       end if section

       ! The force of the pressure across the stream and along it
       call quantities % add(design % residual(integral(wing_pressure * (cosine(attack) * x_slope + sine(attack) * y_slope), surface)))
       call quantities % add(design % residual(integral(wing_pressure * (sine(attack) * x_slope - cosine(attack) * y_slope), surface)))

       solution = problem % fields()
       call problem % minimize(solution, guess = rest)

       call test_quantities(' stream of a gas past a wing', [wing_mach(wing), given_design(2)], wing_reference(:, wing), wing_tolerance(:, wing))

       deallocate(rest)
       allocate(rest, source = solution)

    end do wings

  end subroutine test_wings

end program gas_stream
