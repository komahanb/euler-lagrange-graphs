!=====================================================================!
! Three elastic beams, each stated by the places of its particles. A
! particle has the place x along the beam and y across it. The beam has
! the deflection w, and its sections turn:
!
!      (x - y w_x, w)     the beam of Rayleigh: the sections stay at a
!                         right angle to the beam. It is damped, by a
!                         stress in proportion to the rate of strain;
!      (x - y turn, w)    the beam of Timoshenko: the turn is free, and
!                         its difference from w_x is a shear;
!      (radius + x, w)    a blade on a hub that turns by an angle, in
!                         the axes of the hub, where a torque turns it
!                         against a spring.
!
! The density of the action is that of a particle: its momentum times
! the rate of its place, less half the momentum times the velocity,
! less the energy of its strain. The velocities are unknowns of their
! own, so each law has one derivative in time.
!
! The law of an unknown is the partial of the density in it. It is
! integrated over every coordinate that the unknown does not have, by
! the multiplier, which has the coordinates of the unknown: over y for
! the deflection, and over the blade for the angle of the hub. So the
! inertia of the section, and that of the blade about the hub, are
! computed and entered nowhere. A multiplier has one law, so the energy
! of the hub is spread evenly over the blade.
!
! The first two beams are supported at both ends, where they turn
! freely, and start from sin(pi x / L) at rest. The third is fixed to
! the hub at one end, and starts straight and at rest.
!
! The objective is the integral of w ** 2 / 2. The multipliers of the
! laws that fix the viscosity, the modulus and the inertia of the hub
! give its derivatives in them. The references are separate
! computations: the exact shape of the first two beams, whose motions in
! time are integrated by a method of Runge and Kutta, and 8 polynomials
! along the blade.
!
! The basis has 2 cells and the degree 6. The deflection of the first
! beam has four derivatives in x in its law, so its degree there is at
! least 7, whatever lower degree is asked for. Its relative error, about
! 7e-5, is the largest of the three. It falls to 8e-6 with 3 cells.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program elastic_beams

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn       = acos(-1.0_dp)                                ! pi
  real(dp)                 , parameter           :: length          = 2.0_dp                                       ! of every beam
  real(dp)                 , parameter           :: depth           = 1.0_dp                                       ! of the section of the first two, whose density is 1
  real(dp)                 , parameter           :: shear_modulus   = 5.0_dp / 12                                  ! of the second, with the factor of a rectangle
  real(dp)                 , parameter           :: blade_mass      = 1.5_dp                                       ! of the unit of length
  real(dp)                 , parameter           :: blade_stiffness = 2.0_dp                                       ! in bending
  real(dp)                 , parameter           :: radius          = 0.5_dp                                       ! of the hub
  real(dp)                 , parameter           :: spring          = 4.0_dp                                       ! of the hub
  character(len=*)         , parameter           :: design_name(3)  = ['viscosity', 'modulus  ', 'inertia  ']      ! the one of each beam
  character(len=*)         , parameter           :: beam_name(3)    = ['Rayleigh  ', 'Timoshenko', 'on a hub  ']   ! as printed
  real(dp)                 , parameter           :: design_value(3) = [1.0_dp, 1.0_dp, 3.0_dp]                     ! of the design of each beam
  type(continuous_manifold)                      :: time, space, thickness, design
  class(manifold)          , allocatable, target :: positive, duration, beyond, span, above, section, plane, material, first, left, right, hub_start
  class(field)             , allocatable         :: instant, x, y, deflection, velocity, turn, spin, angle, rate, variable, shape, density, work, across
  class(field)             , allocatable         :: objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: beam
  real(dp)                                       :: reference(2, 3), stationary_values(2)

  ! The objective of each beam, and its derivative in its design
  reference(:, 1) = [0.650209235397_dp, 0.0465708923245_dp]
  reference(:, 2) = [0.738747561081_dp, -0.165701523844_dp]
  reference(:, 3) = [0.390519446226_dp, -0.104846153275_dp]

  ! The time, the beam and its section, and their products
  instant   = time % coordinate('t')
  positive  = time % slice(time % inequality(-instant))
  duration  = positive % slice(positive % inequality(instant - 2.0_dp))
  x         = space % coordinate('x')
  beyond    = space % slice(space % inequality(-x))
  span      = beyond % slice(beyond % inequality(x - length))
  y         = thickness % coordinate('y')
  above     = thickness % slice(thickness % inequality(-y - depth / 2))
  section   = above % slice(above % inequality(y - depth / 2))
  plane     = duration * span
  material  = plane * section
  first     = plane % slice(instant)
  left      = plane % slice(x)
  right     = plane % slice(x - length)
  hub_start = duration % slice(instant)

  allocate(material % basis, plane % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0))

  ! The deflection, the turn of the sections and the angle of the hub,
  ! each with its rate
  deflection = plane % unknown('deflection')
  velocity   = plane % unknown('velocity')
  turn       = plane % unknown('turn')
  spin       = plane % unknown('spin')
  angle      = duration % unknown('angle')
  rate       = duration % unknown('rate')
  shape      = sine(half_turn / length * x)

  beams: do beam = 1, 3

     if (allocated(laws)) deallocate(laws, problem, solution, rest, density, objective, variable, multiplier)

     variable = design % unknown(trim(design_name(beam)))
     laws     = design % unknown('kappa') * design % residual(variable - design_value(beam))
     rest     = design % residual(variable - design_value(beam))

     statement: select case (beam)
     case (1)

        density = velocity * deflection % derivative(instant) - velocity ** 2 / 2.0_dp &
             & + y ** 2 * (velocity % derivative(x) * deflection % derivative(instant, x) - velocity % derivative(x) ** 2 / 2.0_dp) &
             & - y ** 2 * deflection % derivative(x, x) ** 2 / 2.0_dp
        work = -1.0_dp * variable * y ** 2 * velocity % derivative(x, x) * deflection % derivative(x, x)

        call add_state('deflection', material, density % partial(velocity), shape)
        call add_state('velocity', material, density % partial(deflection) + work % partial(deflection), 0.0_dp * shape)
        call add_end('left_deflection', left, deflection)
        call add_end('left_moment', left, deflection % derivative(x, x))
        call add_end('left_velocity', left, velocity)
        call add_end('right_deflection', right, deflection)
        call add_end('right_moment', right, deflection % derivative(x, x))
        call add_end('right_velocity', right, velocity)

     case (2)

        density = velocity * deflection % derivative(instant) - velocity ** 2 / 2.0_dp &
             & + y ** 2 * (spin * turn % derivative(instant) - spin ** 2 / 2.0_dp) &
             & - variable * y ** 2 * turn % derivative(x) ** 2 / 2.0_dp - shear_modulus * (deflection % derivative(x) - turn) ** 2 / 2.0_dp

        call add_state('deflection', material, density % partial(velocity), shape)
        call add_state('velocity', material, density % partial(deflection), 0.0_dp * shape)
        call add_state('turn', material, density % partial(spin), shape % derivative(x))
        call add_state('spin', material, density % partial(turn), 0.0_dp * shape)
        call add_end('left_deflection', left, deflection)
        call add_end('left_moment', left, turn % derivative(x))
        call add_end('right_deflection', right, deflection)
        call add_end('right_moment', right, turn % derivative(x))

     case (3)

        ! The velocity across the blade, and along it by the turn of w
        across = velocity + rate * (radius + x)
        density = blade_mass * (across * (deflection % derivative(instant) + angle % derivative(instant) * (radius + x)) - across ** 2 / 2.0_dp &
             & + deflection ** 2 * (rate * angle % derivative(instant) - rate ** 2 / 2.0_dp)) - blade_stiffness * deflection % derivative(x, x) ** 2 / 2.0_dp &
             & + (variable * (rate * angle % derivative(instant) - rate ** 2 / 2.0_dp) - spring * angle ** 2 / 2.0_dp &
             & + 5.0_dp * sine(half_turn / 2 * instant) ** 2 * angle) / length

        call add_state('deflection', plane, density % partial(velocity), 0.0_dp * shape)
        call add_state('velocity', plane, density % partial(deflection), 0.0_dp * shape)
        call add_hub_state('angle', density % partial(rate))
        call add_hub_state('rate', density % partial(angle))
        call add_end('left_deflection', left, deflection)
        call add_end('left_slope', left, deflection % derivative(x))
        call add_end('right_moment', right, deflection % derivative(x, x))
        call add_end('right_shear', right, deflection % derivative(x, x, x))

     end select statement

     ! The guess of a beam on its supports, and the objective
     supported: if (beam < 3) then

        call rest % add(plane % residual(deflection - shape * cosine(instant)))
        objective = integral(deflection ** 2 / (2 * depth), material)

     else
        objective = integral(deflection ** 2 / 2.0_dp, plane)
     end if supported

     problem  = objective + laws
     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())
     multiplier           = design % unknown('kappa')
     amount               = multiplier % value(solution)
     stationary_values(2) = -sum(amount % values())

     print '(a, a, 2es20.11, a, 2es10.2)', ' elastic beam, ', beam_name(beam), stationary_values, '   errors', abs(stationary_values - reference(:, beam))

     if (any(abs(stationary_values - reference(:, beam)) > 2.0e-4_dp * abs(reference(:, beam)))) error stop ' FAIL : the elastic beams'

  end do beams

  print '(a)', ' PASS : the elastic beams by the contract'

contains

  !=====================================================================!
  ! Adds the law that fixes one unknown of time and the beam, on the
  ! manifold it is integrated over, and its value at the first instant.
  !=====================================================================!

  impure subroutine add_state(name, region, equation, start)

    character(len=*), intent(in) :: name
    class(manifold) , intent(in) :: region
    class(field)    , intent(in) :: equation, start

    call laws % add(plane % unknown('lambda_' // name) * region % residual(equation) + first % unknown('nu_' // name) * first % residual(plane % unknown(name) - start))

  end subroutine add_state

  !=====================================================================!
  ! Adds the law that fixes one unknown of time alone, which starts from
  ! zero.
  !=====================================================================!

  impure subroutine add_hub_state(name, equation)

    character(len=*), intent(in) :: name
    class(field)    , intent(in) :: equation

    call laws % add(duration % unknown('lambda_' // name) * plane % residual(equation) + hub_start % unknown('nu_' // name) * hub_start % residual(duration % unknown(name)))

  end subroutine add_hub_state

  !=====================================================================!
  ! Adds the law that one amount stays as it starts at an end.
  !=====================================================================!

  impure subroutine add_end(name, edge, amount)

    character(len=*), intent(in)         :: name
    class(manifold) , intent(in), target :: edge
    class(field)    , intent(in)         :: amount

    call laws % add(edge % unknown(name) * edge % residual(amount % derivative(instant)))

  end subroutine add_end

end program elastic_beams
