!=====================================================================!
! The flight of a rigid aircraft in the vertical plane. The aircraft is
! a light one of 611 kg, with a wing, a tailplane, a fin and a
! fuselage, and the numbers are those of the first library.
!
! The air's load is a sum over strips of the three surfaces. A strip
! moves at the velocity of its own point, so the damping of the pitch
! follows. Its lift has the angle of attack and the deflection of the
! elevator, and its drag grows with the square of the lift. The air
! along the span does no work on it, so its speed is that of the air
! along the chord and along the normal.
!
! The density of the action, for a unit of mass, is the kinetic energy
! less the potential energy, and the load is added to its partials. The
! same load states the trim: at the start nothing accelerates, which
! fixes the pitch, the elevator and the thrust. There are three cases:
!
!      1  the trim at 50 m/s, and the derivative of its thrust;
!      2  the same with the speed free, so the least thrust;
!      3  the flight of 4 s from the trim at 50 m/s, where the elevator
!         moves by 0.02 sin(pi t)^2 in the first second.
!
! The objective of the last is the integral of the square of the climb
! by 2. Its derivative in the speed passes through the trim, since the
! trim and the flight are in one Lagrangian. A missing acceleration
! along the flight costs the mass times as much thrust, so the guess of
! its price is minus the mass.
!
! The references are a separate computation, by a method of Runge and
! Kutta of order 8. The first library has the trim -8.98999e-3 rad,
! 5.014535e-2 rad and 732.28302 N.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program rigid_aircraft

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, heaviside, sine => sin, cosine => cos, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn        = acos(-1.0_dp)                                                        ! pi
  real(dp)                 , parameter           :: final_time       = 4.0_dp                                                               ! of the flight, in s
  real(dp)                 , parameter           :: initial_speed    = 50.0_dp                                                              ! in m/s
  real(dp)                 , parameter           :: gravity          = 9.81_dp                                                              ! in m/s^2
  real(dp)                 , parameter           :: mass             = 611.480249761943_dp                                                  ! of the skins and of the engine, the pilot and the fuel, in kg
  real(dp)                 , parameter           :: mass_centre(3)   = [-0.29729950724942_dp, 0.0_dp, 0.03564277027484_dp]                  ! in m, forward, to port and up
  real(dp)                 , parameter           :: pitch_inertia    = 1528.208150845291_dp / mass                                          ! about the centre of mass, for a unit of mass
  real(dp)                 , parameter           :: half_air         = 1.225_dp / (2 * mass)                                                ! half the density of the air, for a unit of mass
  real(dp)                 , parameter           :: profile_drag     = 0.01_dp                                                              ! of every section
  real(dp)                 , parameter           :: fuselage_drag    = 0.25_dp                                                              ! its area, in m^2
  real(dp)                 , parameter           :: aspect_ratio(3)  = [7.733938447152497_dp, 4.435391063432676_dp, 1.551113360323887_dp]   ! of the wing, the tailplane and the fin
  real(dp)                 , parameter           :: section_angle(3) = [0.035_dp, 0.0_dp, 0.0_dp]                                           ! at which the lift is zero, with its sign changed
  real(dp)                 , parameter           :: effectiveness(3) = [0.0_dp, 0.5_dp, 0.0_dp]                                             ! of the elevator, on the lift of each
  character(len=*)         , parameter           :: case_name(3)     = ['trim at 50 m/s', 'least thrust  ', 'flight        ']               ! as printed
  real(dp)                 , parameter           :: tolerance        = 1.0e-8_dp                                                            ! of each number, relative
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: positive, omega, first
  class(field)             , allocatable         :: instant, x, height, pitch, speed, pulse, density, trim_pitch, trim_elevator, trim_thrust
  class(field)             , allocatable         :: forward_load, upward_load, pitching_load, objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  real(dp)                                       :: leading(3, 5, 3), trailing(3, 5, 3), reference(2, 3), stationary_values(2)
  integer                                        :: num_stations(3)
  integer                                        :: item

  num_stations = [5, 3, 2]

  ! The edges of the surfaces, station after station: the distances
  ! forward, to port and up, in m
  leading(:, 1, 1)  = [0.0_dp, -5.0_dp, 0.15_dp]
  leading(:, 2, 1)  = [0.0_dp, -2.5_dp, 0.075_dp]
  leading(:, 3, 1)  = [0.0_dp, 0.0_dp, 0.0_dp]
  leading(:, 4, 1)  = [0.0_dp, 2.5_dp, 0.075_dp]
  leading(:, 5, 1)  = [0.0_dp, 5.0_dp, 0.15_dp]
  trailing(:, 1, 1) = [-1.0_dp, -5.0_dp, 0.115_dp]
  trailing(:, 2, 1) = [-1.3_dp, -2.5_dp, 0.0295_dp]
  trailing(:, 3, 1) = [-1.6_dp, 0.0_dp, -0.056_dp]
  trailing(:, 4, 1) = [-1.3_dp, 2.5_dp, 0.0295_dp]
  trailing(:, 5, 1) = [-1.0_dp, 5.0_dp, 0.115_dp]
  leading(:, 1, 2)  = [-4.6_dp, -1.7_dp, 0.25_dp]
  leading(:, 2, 2)  = [-4.6_dp, 0.0_dp, 0.25_dp]
  leading(:, 3, 2)  = [-4.6_dp, 1.7_dp, 0.25_dp]
  trailing(:, 1, 2) = [-5.3_dp, -1.7_dp, 0.262_dp]
  trailing(:, 2, 2) = [-5.5_dp, 0.0_dp, 0.266_dp]
  trailing(:, 3, 2) = [-5.3_dp, 1.7_dp, 0.262_dp]
  leading(:, 1, 3)  = [-4.4_dp, 0.0_dp, 0.3_dp]
  leading(:, 2, 3)  = [-5.0_dp, 0.0_dp, 1.6_dp]
  trailing(:, 1, 3) = [-5.6_dp, 0.0_dp, 0.3_dp]
  trailing(:, 2, 3) = [-5.7_dp, 0.0_dp, 1.6_dp]

  ! The thrust and its derivative in the speed, the least thrust and its
  ! speed, and the objective of the flight and its derivative
  reference(:, 1) = [732.283134662_dp, 21.8276726464_dp]
  reference(:, 2) = [489.1134555225_dp, 30.9471738712_dp]
  reference(:, 3) = [2.039749594081_dp, 0.18128440366_dp]

  ! The line of time, and its first instant
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  omega    = positive % slice(positive % inequality(instant - final_time))
  first    = omega % slice(instant)

  allocate(omega % basis, source = polynomial(0.0_dp, final_time, 8, 7, 0))

  ! The unknowns: the motion, the speed at the start, and the trim, with
  ! the thrust for a unit of mass
  x             = omega % unknown('x')
  height        = omega % unknown('height')
  pitch         = omega % unknown('pitch')
  speed         = design % unknown('speed')
  trim_pitch    = design % unknown('trim_pitch')
  trim_elevator = design % unknown('trim_elevator')
  trim_thrust   = design % unknown('trim_thrust')

  density = (x % derivative(instant) ** 2 + height % derivative(instant) ** 2 + pitch_inertia * pitch % derivative(instant) ** 2) / 2.0_dp - gravity * height
  pulse   = 0.02_dp * (1.0_dp - heaviside(instant - 1.0_dp)) * sine(half_turn * instant) ** 2

  cases: do item = 1, 3

     if (allocated(laws)) deallocate(laws, rest, objective, problem, solution)

     ! The trim: nothing accelerates at the start
     call add_load(speed, 0.0_dp * speed, trim_pitch, 0.0_dp * speed, trim_elevator, trim_thrust)
     laws = design % unknown('forward_price') * design % residual(forward_load) &
          & + design % unknown('upward_price') * design % residual(upward_load - gravity) &
          & + design % unknown('pitching_price') * design % residual(pitching_load)
     rest = design % residual(speed - merge(30.0_dp, initial_speed, item == 2)) + design % residual(trim_thrust - 1.2_dp) &
          & + design % residual(design % unknown('forward_price') + mass)

     if (item /= 2) call laws % add(design % unknown('kappa') * design % residual(speed - initial_speed))

     ! The thrust in N, or the flight from the trim
     motion: if (item < 3) then
        objective = integral(mass * trim_thrust / final_time, omega)
     else

        call add_load(x % derivative(instant), height % derivative(instant), pitch, pitch % derivative(instant), trim_elevator + pulse, trim_thrust)
        call add_motion('x', forward_load, 0.0_dp * speed, speed)
        call add_motion('height', upward_load, 0.0_dp * speed, 0.0_dp * speed)
        call add_motion('pitch', pitching_load, trim_pitch, 0.0_dp * speed)
        call rest % add(omega % residual(x - initial_speed * instant))
        objective = integral(height ** 2 / 2.0_dp, omega)

     end if motion

     problem  = objective + laws
     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     if (allocated(multiplier)) deallocate(multiplier)

     ! The second number is the derivative in the speed, or the speed
     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())
     multiplier           = design % unknown(merge('speed', 'kappa', item == 2))
     amount               = multiplier % value(solution)
     stationary_values(2) = merge(1.0_dp, -1.0_dp, item == 2) * sum(amount % values())

     print '(a, a, 2es20.11, a, 2es10.2)', ' rigid aircraft, ', case_name(item), stationary_values, '   errors', abs(stationary_values - reference(:, item))

     if (any(abs(stationary_values - reference(:, item)) > tolerance * abs(reference(:, item)))) error stop ' FAIL : the flight of a rigid aircraft'

  end do cases

  print '(a)', ' PASS : the flight of a rigid aircraft by the contract'

contains

  !=====================================================================!
  ! Adds the law of one coordinate of the motion, the partial of the
  ! action with its load, and its two values at the first instant.
  !=====================================================================!

  impure subroutine add_motion(name, load, start, rate)

    character(len=*), intent(in)  :: name
    class(field)    , intent(in)  :: load, start, rate
    class(field)    , allocatable :: place

    place = omega % unknown(name)
    call laws % add(omega % unknown('lambda_' // name) * omega % residual(density % partial(place) + load) &
         & + first % unknown('nu_' // name) * first % residual(place - start) &
         & + first % unknown('mu_' // name) * first % residual(place % derivative(instant) - rate))

  end subroutine add_motion

  !=====================================================================!
  ! The load of the air and of the engine for a unit of mass: forward
  ! and upward on the ground, and the moment that lifts the nose. The
  ! aircraft moves along the ground and rises, at a pitch that turns.
  ! The wing has two equal halves, of which one is summed twice.
  !=====================================================================!

  impure subroutine add_load(along, rise, attitude, turning, elevator, thrust)

    class(field), intent(in)  :: along, rise, attitude, turning, elevator, thrust
    real(dp)    , parameter   :: cell_start(4)   = [0.0_dp, 1.0_dp / 3, 0.0_dp, 0.0_dp]                 ! on the span of its surface, from 0 to 1
    real(dp)    , parameter   :: cell_length(4)  = [1.0_dp / 3, 1.0_dp / 6, 1.0_dp, 1.0_dp]             ! on the same span
    real(dp)    , parameter   :: num_equals(4)   = [2.0_dp, 2.0_dp, 1.0_dp, 1.0_dp]                     ! of the cell, by symmetry
    real(dp)    , parameter   :: gauss_point(3)  = 0.5_dp + sqrt(0.15_dp) * [-1.0_dp, 0.0_dp, 1.0_dp]   ! of a cell
    real(dp)    , parameter   :: gauss_weight(3) = [5.0_dp, 8.0_dp, 5.0_dp] / 18                        ! of a cell
    class(field), allocatable :: forward, upward, airspeed, chordwise, normalwise, lift, drag, strip_forward, strip_upward, total_forward, total_upward
    real(dp)                  :: front(3, 2), back(3, 2), arm(3), span(3), chord(3), normal(3), scale
    integer                   :: cell, node, surface

    if (allocated(forward_load)) deallocate(forward_load, upward_load, pitching_load)

    ! The velocity of the mass centre in the axes of the aircraft, the
    ! drag of the fuselage, and the thrust at the height of the engine
    forward       = cosine(attitude) * along + sine(attitude) * rise
    upward        = cosine(attitude) * rise - sine(attitude) * along
    airspeed      = root(forward ** 2 + upward ** 2)
    total_forward = thrust - half_air * fuselage_drag * airspeed * forward
    total_upward  = -half_air * fuselage_drag * airspeed * upward
    pitching_load = mass_centre(3) * thrust

    ! Two cells on the half of the wing, and one on each other surface
    cells: do cell = 1, 4

       surface = max(1, cell - 1)

       strips: do node = 1, 3

          ! The strip: its quarter point, its span, its normal and its
          ! chord at a right angle to the span
          front  = section(leading(:, :num_stations(surface), surface), cell_start(cell) + cell_length(cell) * gauss_point(node))
          back   = section(trailing(:, :num_stations(surface), surface), cell_start(cell) + cell_length(cell) * gauss_point(node))
          arm    = 0.75_dp * front(:, 1) + 0.25_dp * back(:, 1) - mass_centre
          span   = 0.75_dp * front(:, 2) + 0.25_dp * back(:, 2)
          chord  = back(:, 1) - front(:, 1)
          scale  = half_air * norm2(chord) * norm2(span) * num_equals(cell) * cell_length(cell) * gauss_weight(node)
          span   = span / norm2(span)
          normal = cross(span, chord)
          normal = normal / norm2(normal)
          chord  = cross(normal, span)

          ! The velocity of its point, along the chord and the normal
          chordwise  = chord(1) * (forward - arm(3) * turning) + chord(3) * (upward + arm(1) * turning)
          normalwise = normal(1) * (forward - arm(3) * turning) + normal(3) * (upward + arm(1) * turning)

          if (allocated(airspeed)) deallocate(airspeed)

          airspeed = root(chordwise ** 2 + normalwise ** 2)

          ! The coefficients, and the force at a right angle to the
          ! velocity and against it
          lift          = 2 * half_turn / (1.0_dp + 2 / aspect_ratio(surface)) * (section_angle(surface) + effectiveness(surface) * elevator - normalwise / airspeed)
          drag          = profile_drag + lift ** 2 / (0.8_dp * half_turn * aspect_ratio(surface))
          strip_forward = scale * airspeed * (lift * (chord(1) * normalwise - normal(1) * chordwise) - drag * (chord(1) * chordwise + normal(1) * normalwise))
          strip_upward  = scale * airspeed * (lift * (chord(3) * normalwise - normal(3) * chordwise) - drag * (chord(3) * chordwise + normal(3) * normalwise))
          call total_forward % add(strip_forward)
          call total_upward % add(strip_upward)
          call pitching_load % add(arm(1) * strip_upward - arm(3) * strip_forward)

       end do strips
    end do cells

    ! From the axes of the aircraft to those of the ground
    forward_load = cosine(attitude) * total_forward - sine(attitude) * total_upward
    upward_load  = sine(attitude) * total_forward + cosine(attitude) * total_upward

  end subroutine add_load

  !=====================================================================!
  ! A point of an edge and its derivative along the span: a line through
  ! two stations, or a curve of quadratic pieces on equal cells that is
  ! smooth between them.
  !=====================================================================!

  pure function section(stations, along) result(place)

    real(dp), intent(in) :: stations(:, :), along
    real(dp)             :: place(3, 2), work(3, 3), knot(4)
    integer              :: num_cells, cell

    line: if (size(stations, 2) == 2) then

       place(:, 2) = stations(:, 2) - stations(:, 1)
       place(:, 1) = stations(:, 1) + along * place(:, 2)
       return

    end if line

    num_cells = size(stations, 2) - 2
    cell      = min(int(along * num_cells), num_cells - 1)
    knot      = max(0.0_dp, min(1.0_dp, real([cell - 1, cell, cell + 1, cell + 2], dp) / num_cells))
    work      = stations(:, cell + 1:cell + 3)

    work(:, 1)  = work(:, 1) + (along - knot(1)) / (knot(3) - knot(1)) * (work(:, 2) - work(:, 1))
    work(:, 2)  = work(:, 2) + (along - knot(2)) / (knot(4) - knot(2)) * (work(:, 3) - work(:, 2))
    place(:, 1) = work(:, 1) + (along - knot(2)) / (knot(3) - knot(2)) * (work(:, 2) - work(:, 1))
    place(:, 2) = 2 * (work(:, 2) - work(:, 1)) / (knot(3) - knot(2))

  end function section

  !=====================================================================!
  ! The cross product of two vectors.
  !=====================================================================!

  pure function cross(left, right) result(product)

    real(dp), intent(in) :: left(3), right(3)
    real(dp)             :: product(3)

    product = [left(2) * right(3) - left(3) * right(2), left(3) * right(1) - left(1) * right(3), left(1) * right(2) - left(2) * right(1)]

  end function cross

end program rigid_aircraft
