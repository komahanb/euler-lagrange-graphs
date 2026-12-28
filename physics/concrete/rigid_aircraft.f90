!=====================================================================!
! The flight of a rigid aircraft in space. The aircraft is a light one
! of 611 kg, with a wing, a tailplane, a fin and a fuselage, and the
! numbers are those of the first library.
!
! Its motion has six coordinates: the place of the mass centre forward,
! to the side and up, and the roll, the pitch and the yaw. The yaw turns
! first and the roll last. A positive pitch lifts the nose, and a
! positive yaw turns it to port.
!
! The air's load is a sum over strips of the three surfaces. A strip
! moves at the velocity of its own point, so the damping of the three
! rotations follows. Its lift has the angle of attack and the deflection
! of its control: the ailerons on the wing, the elevator on the
! tailplane and the rudder on the fin. Its drag grows with the square of
! the lift. The air along the span does no work on it, so its speed is
! that of the air along the chord and along the normal.
!
! The multipliers of the six laws are the rates of a virtual motion. The
! power of every load in that motion is one sum, and its partial in a
! multiplier is the load of that coordinate, so no force is turned to
! the ground. The law of a coordinate is the partial of the kinetic
! energy and that load, for a unit of mass. The same power states the
! trim: at the start nothing accelerates, which fixes the pitch, the
! elevator and the thrust. There are three cases:
!
!      1  the trim at 50 m/s, and the derivative of its thrust;
!      2  the same with the speed free, so the least thrust;
!      3  the flight of 4 s from the trim at 50 m/s. In the first second
!         the elevator moves by 0.02 sin(pi t)^2, and the ailerons and
!         the rudder by 0.05 sin(pi t)^2.
!
! The objective of the last is the integral, by 2, of the square of the
! climb and of the square of the path to the side. Its
! derivative in the speed passes through the trim, since the trim and
! the flight are in one Lagrangian. A missing acceleration along the
! flight costs the mass times as much thrust, so the guess of its
! multiplier is minus the mass.
!
! The references are a separate computation by the laws of Newton and
! Euler, by a method of Runge and Kutta of order 8. The first library
! has the trim -8.98999e-3 rad, 5.014535e-2 rad and 732.28302 N.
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

  real(dp)                 , parameter           :: half_turn          = acos(-1.0_dp)                                                                             ! pi
  real(dp)                 , parameter           :: final_time         = 4.0_dp                                                                                    ! of the flight, in s
  real(dp)                 , parameter           :: initial_speed      = 50.0_dp                                                                                   ! in m/s
  real(dp)                 , parameter           :: gravity            = 9.81_dp                                                                                   ! in m/s^2
  real(dp)                 , parameter           :: mass               = 611.480249761943_dp                                                                       ! of the skins and of the engine, the pilot and the fuel, in kg
  real(dp)                 , parameter           :: engine_place(3)    = [1.3_dp, 0.0_dp, 0.0_dp]                                                                  ! in m, forward, to port and up
  real(dp)                 , parameter           :: mass_centre(3)     = [-0.29729950724942_dp, 0.0_dp, 0.03564277027484_dp]                                       ! in m, forward, to port and up
  real(dp)                 , parameter           :: inertia(4)         = [918.49737398236_dp, 1528.208150845291_dp, 2396.1130161215_dp, 66.7355737219_dp] / mass   ! about the axes forward, to port and up, and the product of the first and the last, for a unit of mass
  real(dp)                 , parameter           :: half_air           = 1.225_dp / (2 * mass)                                                                     ! half the density of the air, for a unit of mass
  real(dp)                 , parameter           :: profile_drag       = 0.01_dp                                                                                   ! of every section
  real(dp)                 , parameter           :: fuselage_drag      = 0.25_dp                                                                                   ! its area, in m^2
  real(dp)                 , parameter           :: aspect_ratio(3)    = [7.733938447152497_dp, 4.435391063432676_dp, 1.551113360323887_dp]                        ! of the wing, the tailplane and the fin
  real(dp)                 , parameter           :: section_angle(3)   = [0.035_dp, 0.0_dp, 0.0_dp]                                                                ! at which the lift is zero, with its sign changed
  real(dp)                 , parameter           :: effectiveness(3)   = [0.15_dp, 0.5_dp, 0.5_dp]                                                                 ! of the ailerons, the elevator and the rudder, on the lift of each
  character(len=*)         , parameter           :: coordinate_name(6) = ['x     ', 'side  ', 'height', 'roll  ', 'pitch ', 'yaw   ']                              ! of the motion
  character(len=*)         , parameter           :: case_name(3)       = ['trim at 50 m/s ', 'least thrust   ', 'flight in space']                                 ! as printed
  real(dp)                 , parameter           :: tolerance          = 1.0e-8_dp                                                                                 ! of each number, relative
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: omega, first
  class(field)             , allocatable         :: instant, speed, pulse, density, power, trim_pitch, trim_elevator, trim_thrust
  class(field)             , allocatable         :: objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  real(dp)                                       :: leading(3, 5, 3), trailing(3, 5, 3), reference(2, 3), stationary_values(2)
  integer                                        :: num_stations(3)
  integer                                        :: item, coordinate
  logical                                        :: is_flying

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
  reference(:, 3) = [4.896990735968_dp, 0.31610788505_dp]

  ! The line of time, and its first instant
  instant = time % coordinate('t')
  omega   = time % slice(time % inequality(-instant) + time % inequality(instant - final_time))
  first   = omega % slice(instant)

  allocate(omega % basis, source = polynomial(0.0_dp, final_time, 4, 11, 0))

  ! The numbers: the speed at the start, and the trim, with the thrust
  ! for a unit of mass
  speed         = design % unknown('speed')
  trim_pitch    = design % unknown('trim_pitch')
  trim_elevator = design % unknown('trim_elevator')
  trim_thrust   = design % unknown('trim_thrust')
  pulse         = (1.0_dp - heaviside(instant - 1.0_dp)) * sine(half_turn * instant) ** 2

  ! The kinetic energy for a unit of mass
  is_flying = .true.
  density   = inertia(4) * component(4, .false.) * component(6, .false.)

  energies: do item = 1, 3

     call density % add(rate(trim(coordinate_name(item)), .false.) ** 2 / 2.0_dp)
     call density % add(inertia(item) / 2.0_dp * component(item + 3, .false.) ** 2)

  end do energies

  cases: do item = 1, 3

     if (allocated(laws)) deallocate(laws, rest, objective, problem, solution, power)

     ! The trim: nothing accelerates at the start
     is_flying = .false.
     power     = virtual_power(0.0_dp * speed, trim_elevator, 0.0_dp * speed)
     laws      = design % unknown('kappa_x') * design % residual(power % partial(design % unknown('kappa_x'))) &
          &    + design % unknown('kappa_height') * design % residual(power % partial(design % unknown('kappa_height'))) &
          &    + design % unknown('kappa_pitch') * design % residual(power % partial(design % unknown('kappa_pitch')))
     rest      = design % residual(speed - merge(30.0_dp, initial_speed, item == 2)) + design % residual(trim_thrust - 1.2_dp) &
          &    + design % residual(design % unknown('kappa_x') + mass)

     if (item /= 2) call laws % add(design % unknown('kappa') * design % residual(speed - initial_speed))

     ! The thrust in N, or the flight from the trim
     motion: if (item < 3) then
        objective = integral(mass * trim_thrust / final_time, omega)
     else

        is_flying = .true.
        deallocate(power)
        power     = virtual_power(0.05_dp * pulse, trim_elevator + 0.02_dp * pulse, 0.05_dp * pulse)
        objective = integral((omega % unknown('height') ** 2 + omega % unknown('side') ** 2) / 2.0_dp, omega)

        coordinates: do coordinate = 1, 6
           call add_motion(trim(coordinate_name(coordinate)))
        end do coordinates

        call rest % add(omega % residual(omega % unknown('x') - initial_speed * instant))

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
  ! kinetic energy with its load, and its start from the trim.
  !=====================================================================!

  impure subroutine add_motion(name)

    character(len=*), intent(in)  :: name
    class(field)    , allocatable :: state, load, start, start_rate

    state      = omega % unknown(name)
    load       = power % partial(rate(name, .true.))
    is_flying  = .false.
    start      = angle(name)
    start_rate = rate(name, .false.)
    is_flying  = .true.

    call laws % add(omega % unknown('lambda_' // name) * omega % residual(density % partial(state) + load) &
         & + first % unknown('nu_' // name) * first % residual(state - start) &
         & + first % unknown('mu_' // name) * first % residual(state % derivative(instant) - start_rate))

  end subroutine add_motion

  !=====================================================================!
  ! A coordinate of the motion, in the flight or in the trim.
  !=====================================================================!

  impure function angle(name) result(amount)

    character(len=*), intent(in)  :: name
    class(field)    , allocatable :: amount

    values: if (is_flying) then
       amount = omega % unknown(name)
    else if (name == 'pitch') then
       amount = trim_pitch
    else
       amount = 0.0_dp * speed
    end if values

  end function angle

  !=====================================================================!
  ! The rate of a coordinate, in the flight or in the trim. That of the
  ! virtual motion is the multiplier of the law of the coordinate.
  !=====================================================================!

  impure function rate(name, is_virtual) result(amount)

    character(len=*), intent(in)  :: name
    logical         , intent(in)  :: is_virtual
    class(field)    , allocatable :: amount, state

    values: if (is_virtual .and. is_flying) then
       amount = omega % unknown('lambda_' // name)
    else if (is_virtual) then
       amount = design % unknown('kappa_' // name)
    else if (is_flying) then

       state  = omega % unknown(name)
       amount = state % derivative(instant)

    else
       amount = merge(1.0_dp, 0.0_dp, name == 'x') * speed
    end if values

  end function rate

  !=====================================================================!
  ! A component of the motion in the axes of the aircraft: the velocity
  ! of the mass centre forward, to port and up, and then the rotation
  ! about the same three axes.
  !=====================================================================!

  impure function component(item, is_virtual) result(amount)

    integer     , intent(in)  :: item
    logical     , intent(in)  :: is_virtual
    class(field), allocatable :: amount, advance, level, rise

    ! Forward and to the side after the yaw
    advance = cosine(angle('yaw')) * rate('x', is_virtual) + sine(angle('yaw')) * rate('side', is_virtual)
    level   = cosine(angle('yaw')) * rate('side', is_virtual) - sine(angle('yaw')) * rate('x', is_virtual)
    rise    = cosine(angle('pitch')) * rate('height', is_virtual) - sine(angle('pitch')) * advance

    axes: select case (item)
    case (1)
       amount = cosine(angle('pitch')) * advance + sine(angle('pitch')) * rate('height', is_virtual)
    case (2)
       amount = cosine(angle('roll')) * level + sine(angle('roll')) * rise
    case (3)
       amount = cosine(angle('roll')) * rise - sine(angle('roll')) * level
    case (4)
       amount = rate('roll', is_virtual) + sine(angle('pitch')) * rate('yaw', is_virtual)
    case (5)
       amount = sine(angle('roll')) * cosine(angle('pitch')) * rate('yaw', is_virtual) - cosine(angle('roll')) * rate('pitch', is_virtual)
    case (6)
       amount = cosine(angle('roll')) * cosine(angle('pitch')) * rate('yaw', is_virtual) + sine(angle('roll')) * rate('pitch', is_virtual)
    end select axes

  end function component

  !=====================================================================!
  ! The velocity along a direction of a point at an arm from the mass
  ! centre.
  !=====================================================================!

  impure function velocity(arm, direction, is_virtual) result(total)

    real(dp)    , intent(in)  :: arm(3), direction(3)
    logical     , intent(in)  :: is_virtual
    class(field), allocatable :: total
    real(dp)                  :: factor(6)
    integer                   :: item

    factor = [direction, cross(arm, direction)]
    total  = factor(1) * component(1, is_virtual)

    others: do item = 2, 6
       if (abs(factor(item)) > 0.0_dp) call total % add(factor(item) * component(item, is_virtual))
    end do others

  end function velocity

  !=====================================================================!
  ! The power of the air, the engine and the weight in the virtual
  ! motion, for a unit of mass, by the angles of the three controls.
  !=====================================================================!

  impure function virtual_power(ailerons, elevator, rudder) result(total)

    class(field), intent(in)  :: ailerons, elevator, rudder
    real(dp)    , parameter   :: cell_start(6)   = [0.0_dp, 1.0_dp / 3, 0.5_dp, 2.0_dp / 3, 0.0_dp, 0.0_dp]           ! on the span of its surface, from 0 to 1
    real(dp)    , parameter   :: cell_length(6)  = [1.0_dp / 3, 1.0_dp / 6, 1.0_dp / 6, 1.0_dp / 3, 1.0_dp, 1.0_dp]   ! on the same span
    real(dp)    , parameter   :: gauss_point(3)  = 0.5_dp + sqrt(0.15_dp) * [-1.0_dp, 0.0_dp, 1.0_dp]                 ! of a cell
    real(dp)    , parameter   :: gauss_weight(3) = [5.0_dp, 8.0_dp, 5.0_dp] / 18                                      ! of a cell
    class(field), allocatable :: total, airspeed, chordwise, normalwise, virtual_chordwise, virtual_normalwise, lift, drag
    real(dp)                  :: front(3, 2), back(3, 2), arm(3), span(3), chord(3), normal(3), scale, slope
    integer                   :: cell, node, surface, item

    ! The thrust at the engine, the weight, and the drag of the fuselage
    total    = trim_thrust * velocity(engine_place - mass_centre, [1.0_dp, 0.0_dp, 0.0_dp], .true.) - gravity * rate('height', .true.)
    airspeed = root(rate('x', .false.) ** 2 + rate('side', .false.) ** 2 + rate('height', .false.) ** 2)

    directions: do item = 1, 3
       call total % add(-half_air * fuselage_drag * airspeed * rate(trim(coordinate_name(item)), .false.) * rate(trim(coordinate_name(item)), .true.))
    end do directions

    ! Four cells on the wing, and one on each other surface
    cells: do cell = 1, 6

       surface = max(1, cell - 3)
       slope   = 2 * half_turn / (1.0_dp + 2 / aspect_ratio(surface))

       strips: do node = 1, 3

          ! The strip: its quarter point, its span, its normal and its
          ! chord at a right angle to the span
          front  = section(leading(:, :num_stations(surface), surface), cell_start(cell) + cell_length(cell) * gauss_point(node))
          back   = section(trailing(:, :num_stations(surface), surface), cell_start(cell) + cell_length(cell) * gauss_point(node))
          arm    = 0.75_dp * front(:, 1) + 0.25_dp * back(:, 1) - mass_centre
          span   = 0.75_dp * front(:, 2) + 0.25_dp * back(:, 2)
          chord  = back(:, 1) - front(:, 1)
          scale  = half_air * norm2(chord) * norm2(span) * cell_length(cell) * gauss_weight(node)
          span   = span / norm2(span)
          normal = cross(span, chord)
          normal = normal / norm2(normal)
          chord  = cross(normal, span)

          if (allocated(airspeed)) deallocate(airspeed)
          if (allocated(lift))     deallocate(lift, drag, chordwise, normalwise, virtual_chordwise, virtual_normalwise)

          ! The velocity of its point, along the chord and the normal
          chordwise          = velocity(arm, chord, .false.)
          normalwise         = velocity(arm, normal, .false.)
          virtual_chordwise  = velocity(arm, chord, .true.)
          virtual_normalwise = velocity(arm, normal, .true.)
          airspeed           = root(chordwise ** 2 + normalwise ** 2)

          ! The coefficients of the lift and of the drag
          lift = slope * (section_angle(surface) - normalwise / airspeed)

          if (surface == 1) call lift % add(slope * effectiveness(surface) * sign(1.0_dp, arm(2)) * ailerons)
          if (surface == 2) call lift % add(slope * effectiveness(surface) * elevator)
          if (surface == 3) call lift % add(slope * effectiveness(surface) * rudder)

          drag = profile_drag + lift ** 2 / (0.8_dp * half_turn * aspect_ratio(surface))

          ! The lift is normal to the velocity, and the drag against it
          call total % add(scale * airspeed * (lift * (normalwise * virtual_chordwise - chordwise * virtual_normalwise) &
               & - drag * (chordwise * virtual_chordwise + normalwise * virtual_normalwise)))

       end do strips
    end do cells

  end function virtual_power

  !=====================================================================!
  ! A point of an edge and its derivative along the span: a line through
  ! two stations, or a curve of quadratic pieces on equal cells that is
  ! smooth between them.
  !=====================================================================!

  pure function section(stations, fraction) result(place)

    real(dp), intent(in) :: stations(:, :), fraction
    real(dp)             :: place(3, 2), work(3, 3), knot(4)
    integer              :: num_cells, cell

    line: if (size(stations, 2) == 2) then

       place(:, 2) = stations(:, 2) - stations(:, 1)
       place(:, 1) = stations(:, 1) + fraction * place(:, 2)
       return

    end if line

    num_cells = size(stations, 2) - 2
    cell      = min(int(fraction * num_cells), num_cells - 1)
    knot      = max(0.0_dp, min(1.0_dp, real([cell - 1, cell, cell + 1, cell + 2], dp) / num_cells))
    work      = stations(:, cell + 1:cell + 3)

    work(:, 1)  = work(:, 1) + (fraction - knot(1)) / (knot(3) - knot(1)) * (work(:, 2) - work(:, 1))
    work(:, 2)  = work(:, 2) + (fraction - knot(2)) / (knot(4) - knot(2)) * (work(:, 3) - work(:, 2))
    place(:, 1) = work(:, 1) + (fraction - knot(2)) / (knot(3) - knot(2)) * (work(:, 2) - work(:, 1))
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
