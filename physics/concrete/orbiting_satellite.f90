!=====================================================================!
! A satellite in the gravity of a planet, over the time 2 pi. The unit
! of length is the radius of the circular orbit, and the unit of time
! makes the period of that orbit 2 pi. The planet is flat at its poles,
! as its oblateness J2 tells, and its radius R is that of the Earth
! beside an orbit of 7000 km. The action has the density:
!
!      |v|^2 / 2 + (1 - J2 R^2 (3 height^2 / r^2 - 1) / (2 r^2)) / r.
!
! The laws of the three coordinates are its partials in them, with the
! push of the engine added where there is one. The orbit starts at the
! distance 1, at the speed of the circular orbit times the root of
! 1 + eccentricity. There are five flights of it:
!
!      1  a round planet, and the turn of the orbit's plane;
!      2  the same with the oblateness of the Earth;
!      3  a long body on the circular orbit, that swings about the
!         line to the planet by the difference of gravity along it;
!      4  the least push, the integral of its square by 2, that raises
!         the energy from -0.6 to -0.5 in this time;
!      5  the fall in thin air, which turns with the planet and thins
!         out by the factor e in each 60 km upwards.
!
! The plane is inclined at 51.6 degrees in the first two and the last.
! Its node is the angle at which the orbit crosses the equator, by its
! tangent. The objective of the first two is its change, and the
! derivative in the oblateness, at a round planet, is exactly
! -3 pi R^2 cos(51.6 degrees).
!
! The body has the moments of inertia 1, moment and 2.5, as small
! beside the orbit as one likes, so the orbit does not read its turn.
! The objective is the integral of the square of the pitch by 2, where
! the pitch is the turn less that of the circular orbit.
!
! The push has no law: it is a design at every instant, and L is
! stationary in it. No shape in time is chosen for it.
!
! The drag is against the velocity in the axes that turn with the air,
! and in proportion to its square. The objective is the change of the
! energy over the revolution, and the design is the drag at the height
! of the start. It is far larger here than at the height of 622 km, so
! that one revolution shows the fall.
!
! The other references are separate computations, by a method of Runge
! and Kutta of order 8, and for the push by shooting besides.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program orbiting_satellite

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, root => sqrt, exponential => exp
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  integer                  , parameter           :: SWING             = 3                                                                                  ! the flight of the long body
  integer                  , parameter           :: BURN              = 4                                                                                  ! the flight with the engine
  integer                  , parameter           :: AIR               = 5                                                                                  ! the flight in the thin air
  real(dp)                 , parameter           :: half_turn         = acos(-1.0_dp)                                                                      ! pi
  real(dp)                 , parameter           :: final_time        = 2 * half_turn                                                                      ! the period of the circular orbit
  real(dp)                 , parameter           :: radius            = 6378.137_dp / 7000.0_dp                                                            ! of the planet, at its equator
  real(dp)                 , parameter           :: earth_oblateness  = 1.08262668e-3_dp                                                                   ! J2 of the Earth
  real(dp)                 , parameter           :: planet_rate       = 7.2921159e-5_dp * sqrt(7.0e6_dp ** 3 / 3.986004418e14_dp)                          ! of the turn of the Earth and its air
  real(dp)                 , parameter           :: thinning          = 60.0_dp / 7000.0_dp                                                                ! the height in which the air thins by e
  real(dp)                 , parameter           :: inclination(5)    = [51.6_dp, 51.6_dp, 0.0_dp, 0.0_dp, 51.6_dp] * half_turn / 180                      ! of each flight
  real(dp)                 , parameter           :: start(3)          = [1.0_dp, 0.0_dp, 0.0_dp]                                                           ! the place at the first instant
  character(len=*)         , parameter           :: place_name(3)     = ['x     ', 'y     ', 'height']                                                     ! of the coordinates
  character(len=*)         , parameter           :: design_name(4)    = ['oblateness  ', 'eccentricity', 'moment      ', 'drag        ']                   ! of the numbers fixed by laws
  character(len=*)         , parameter           :: flight_name(5)    = ['round planet', 'flat planet ', 'swing       ', 'least push  ', 'thin air    ']   ! as printed
  character(len=*)         , parameter           :: differentiated(5) = ['oblateness  ', 'oblateness  ', 'moment      ', 'eccentricity', 'drag        ']   ! the design whose derivative is checked
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: omega, first, last
  class(field)             , allocatable         :: instant, x, y, height, oblateness, eccentricity, moment, turn, axial, lateral
  class(field)             , allocatable         :: distance, squared_speed, energy, density, turn_density, air_speed, slowing, place, force, push, node
  class(field)             , allocatable         :: objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: flight, item
  real(dp)                                       :: design_value(4, 5), reference(2, 5), rate(3), stationary_values(2), error(2)

  ! The designs of each flight, in the order of their names
  design_value(:, 1) = [0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp]
  design_value(:, 2) = [earth_oblateness, 0.0_dp, 2.0_dp, 0.0_dp]
  design_value(:, 3) = [0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp]
  design_value(:, 4) = [0.0_dp, -0.2_dp, 2.0_dp, 0.0_dp]
  design_value(:, 5) = [0.0_dp, 0.0_dp, 2.0_dp, 1.0e-4_dp]

  ! The objective of each flight, and its derivative
  reference(:, 1) = [0.0_dp, -3 * half_turn * radius ** 2 * cos(inclination(1))]
  reference(:, 2) = [-5.272856271870e-3_dp, -4.880670291673_dp]
  reference(:, 3) = [0.344976347089_dp, -0.552987557421_dp]
  reference(:, 4) = [7.564716509724e-4_dp, -7.500126743e-3_dp]
  reference(:, 5) = [-6.199657315402e-4_dp, -6.666865856412_dp]

  ! The line of time, with its first and its last instant
  instant = time % coordinate('t')
  omega   = time % slice(time % inequality(-instant) + time % inequality(instant - final_time))
  first   = omega % slice(instant)
  last    = omega % slice(instant - final_time)

  allocate(omega % basis, source = polynomial(0.0_dp, final_time, 8, 8, 0))

  ! The unknowns that every flight has, and the turn of the long body
  x            = omega % unknown('x')
  y            = omega % unknown('y')
  height       = omega % unknown('height')
  turn         = omega % unknown('turn')
  oblateness   = design % unknown('oblateness')
  eccentricity = design % unknown('eccentricity')
  moment       = design % unknown('moment')

  ! The densities of the action, of the orbit and of the turn
  distance      = root(x ** 2 + y ** 2 + height ** 2)
  squared_speed = x % derivative(instant) ** 2 + y % derivative(instant) ** 2 + height % derivative(instant) ** 2
  density       = squared_speed / 2.0_dp + (1.0_dp - oblateness * radius ** 2 * (3.0_dp * height ** 2 / distance ** 2 - 1.0_dp) / (2.0_dp * distance ** 2)) / distance
  axial         = x * cosine(turn) + y * sine(turn)
  lateral       = y * cosine(turn) - x * sine(turn)
  turn_density  = 2.5_dp * turn % derivative(instant) ** 2 / 2.0_dp - 3.0_dp * (axial ** 2 + moment * lateral ** 2) / (2.0_dp * distance ** 5)

  ! The energy of the orbit about a round planet, and the drag by the
  ! speed in the air
  energy    = squared_speed / 2.0_dp - 1.0_dp / distance
  air_speed = root((x % derivative(instant) + planet_rate * y) ** 2 + (y % derivative(instant) - planet_rate * x) ** 2 + height % derivative(instant) ** 2)
  slowing   = design % unknown('drag') * exponential((1.0_dp - distance) / thinning) * air_speed

  flights: do flight = 1, 5

     if (allocated(laws)) deallocate(laws, rest, objective, problem, solution)

     ! The designs, each fixed by a law
     numbers: do item = 1, 4

        amount = design % unknown(trim(design_name(item))) - design_value(item, flight)

        first_number: if (item == 1) then

           laws = design % unknown('kappa_' // trim(design_name(item))) * design % residual(amount)
           rest = design % residual(amount)

        else

           call laws % add(design % unknown('kappa_' // trim(design_name(item))) * design % residual(amount))
           call rest % add(design % residual(amount))

        end if first_number

     end do numbers

     ! The three coordinates, each with its law and its start. The guess
     ! is the circular orbit
     rate = [0.0_dp, cos(inclination(flight)), sin(inclination(flight))]

     places: do item = 1, 3

        if (allocated(force)) deallocate(force)

        place = omega % unknown(trim(place_name(item)))
        force = density % partial(place)

        if (flight == BURN) call force % add(omega % unknown('push_' // trim(place_name(item))))
        if (flight == AIR) call force % add(-1.0_dp * slowing * place % derivative(instant))
        if (flight == AIR .and. item == 1) call force % add(-1.0_dp * slowing * planet_rate * y)
        if (flight == AIR .and. item == 2) call force % add(slowing * planet_rate * x)

        call laws % add(omega % unknown('lambda_' // trim(place_name(item))) * omega % residual(force) &
             & + first % unknown('nu_' // trim(place_name(item))) * first % residual(place - start(item)) &
             & + first % unknown('mu_' // trim(place_name(item))) * first % residual(place % derivative(instant) - rate(item) * root(1.0_dp + eccentricity)))
        call rest % add(omega % residual(place - start(item) * cosine(instant) - rate(item) * sine(instant)))

     end do places

     objectives: select case (flight)
     case (SWING)

        call laws % add(omega % unknown('lambda_turn') * omega % residual(turn_density % partial(turn)) &
             & + first % unknown('nu_turn') * first % residual(turn) &
             & + first % unknown('mu_turn') * first % residual(turn % derivative(instant) - 1.5_dp))
        call rest % add(omega % residual(turn - instant))
        objective = integral((turn - instant) ** 2 / 2.0_dp, omega)

     case (BURN)

        call laws % add(last % unknown('price') * last % residual(energy + 0.5_dp))
        push      = omega % unknown('push_x') ** 2 + omega % unknown('push_y') ** 2 + omega % unknown('push_height') ** 2
        objective = integral(push / 2.0_dp, omega)

     case (AIR)
        objective = integral(energy % derivative(instant), omega)
     case default

        node      = (y * height % derivative(instant) - height * y % derivative(instant)) / (x * height % derivative(instant) - height * x % derivative(instant))
        objective = integral(node % derivative(instant), omega)

     end select objectives

     problem  = objective + laws
     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     if (allocated(multiplier)) deallocate(multiplier)

     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())
     multiplier           = design % unknown('kappa_' // trim(differentiated(flight)))
     amount               = multiplier % value(solution)
     stationary_values(2) = -sum(amount % values())
     error      = abs(stationary_values - reference(:, flight))

     print '(a, a, 2es20.11, a, 2es10.2)', ' satellite, ', flight_name(flight), stationary_values, '   errors', error

     if (any(error > [1.0e-9_dp, 1.0e-8_dp])) error stop ' FAIL : the satellite in the gravity of a planet'

  end do flights

  print '(a)', ' PASS : the satellite in the gravity of a planet by the contract'

end program orbiting_satellite
