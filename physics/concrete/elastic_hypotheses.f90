!=====================================================================!
! Four elastic bodies at rest, each by a hypothesis on how its points
! move, and all by one strain energy. A point has the places x and y in
! the middle surface, and z = thickness * level across it. Its movement
! is, with w the deflection:
!
!      (-z w_x, -z w_y, w)     the plate of Kirchhoff: its normals stay
!                              normal, and its stress is in the plane;
!      (u, v, w)               the solid, which is free to move;
!      (warping, -z x, x y)    the bar of a rectangular section that is
!                              twisted at a given rate about x, where
!                              the section warps freely;
!      (extension, lag, w)     the blade of a rotor, a beam of which the
!                              sections turn by the slopes of lag and w
!                              and by the twist, to the second order.
!
! The energy is that of the strain, integrated over the volume, less the
! work of the load. The body at rest has the least of it, so this energy
! is the objective, and the only laws are the supports, the symmetries
! and the thickness. The laws of the interior and of the free surfaces
! follow from the minimum, and are not stated.
!
! The strain of the first three is small, and that of the blade has the
! squares of the slopes too. So its tension holds it against bending and
! twisting, and its bending twists it.
!
! The blade is at rest in the axes of a hub that turns steadily. It is
! fixed there at an angle, the pitch. The load is what the turning does,
! its weight, and a lift at a quarter of its breadth from the front. The
! breadth is its unit of length. What the turning does is integrated
! over the section, so the moment that turns the sections flat follows
! and is entered nowhere. The warping is that of a thin strip, and a
! term of the series of Saint-Venant corrects its stiffness in twist.
!
! The plate and the solid are squares of the side 1, supported on their
! edges, under the load cos(pi x) cos(pi y) from the middle. The bar has
! the breadth 1. Each is symmetric about its three middle planes, so an
! eighth of it is computed, for a unit of length of the bar.
!
! The multiplier of the law that fixes the thickness is, with its sign
! changed, the derivative of the least energy in it. The references are
! separate computations: the exact plate, the solid by 24 polynomials
! across the thickness, the series of Saint-Venant for the bar, and 17
! polynomials along the blade for each part of its movement.
!
! The basis of the first three is one cell of the degree 4. Their
! relative errors are 7e-5, 8e-6 and 2e-3, and 7e-7, 5e-8 and 2e-4 with
! the degree 5, which takes four times as long. That of the blade is
! one cell of the degree 10. Its energy is right to 1e-7 and its twist
! to 8e-4, since the warping that the hub holds changes within a
! quarter of the breadth from it.
!
! At this thickness, a fifth of the side, the solid stores a fifth more
! energy than the plate, since the plate has no shear across it. The tip
! of the blade goes 0.7 mm out, 9 mm up and 0.2 mm back. The lift turns
! its front edge up by 0.09 degrees. By the separate computation, the
! turning would turn it down by 0.10 degrees if there were no lift.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program elastic_hypotheses

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, cosine => cos
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn          = acos(-1.0_dp)                                                  ! pi
  real(dp)                 , parameter           :: middle             = 0.5_dp                                                         ! half of each side
  real(dp)                 , parameter           :: amplitude          = 1.0e-2_dp                                                      ! of the load, and of the rate of twist
  real(dp)                 , parameter           :: ratio              = 0.3_dp                                                         ! of Poisson, where the modulus of Young is 1
  real(dp)                 , parameter           :: shear_modulus      = 0.5_dp / (1.0_dp + ratio)                                      ! of every body
  character(len=*)         , parameter           :: part_name(4)       = ['extension', 'lag      ', 'flap     ', 'twist    ']           ! of the movement of the blade
  character(len=*)         , parameter           :: body_name(4)       = ['plate      ', 'solid      ', 'twisted bar', 'blade      ']   ! as printed
  real(dp)                 , parameter           :: chord              = 0.121_dp                                                       ! of the blade, in m, its unit of length
  real(dp)                 , parameter           :: given_thickness(4) = [0.2_dp, 0.2_dp, 0.2_dp, 0.02_dp / chord]                      ! which the law fixes
  real(dp)                 , parameter           :: blade_length       = 1.56_dp / chord                                                ! from the hub to the tip
  real(dp)                 , parameter           :: hub_radius         = 0.44_dp / chord                                                ! where the blade is fixed
  real(dp)                 , parameter           :: pitch              = 8 * half_turn / 180                                            ! of the blade on the hub
  real(dp)                 , parameter           :: modulus            = 7.0e10_dp                                                      ! of Young, in N / m ** 2, the unit of the loads
  real(dp)                 , parameter           :: density            = 2500.0_dp                                                      ! in kg / m ** 3
  real(dp)                 , parameter           :: turning_load       = density * (109.12_dp * chord) ** 2 / modulus                   ! density times the square of the turning
  real(dp)                 , parameter           :: weight             = density * 9.81_dp * chord / modulus                            ! of the unit of volume
  real(dp)                 , parameter           :: lift               = 0.35_dp * 1.225_dp * (109.12_dp * chord) ** 2 / 2 / modulus    ! by the square of the distance from the axis
  type(continuous_manifold)                      :: length, width, depth, design
  class(manifold)          , allocatable, target :: span, breadth, rise, plane, section, volume
  class(manifold)          , allocatable, target :: middle_x, middle_y, middle_z, edge_x, edge_y
  class(manifold)          , allocatable, target :: blade_span, blade_volume, root, tip
  class(field)             , allocatable         :: x, y, level, height, thickness, u, v, deflection, dilatation, energy, load
  class(field)             , allocatable         :: extension, lag, flap, twist, lag_slope, flap_slope, twist_rate, outward, forward, movement_forward
  class(field)             , allocatable         :: objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: body, num_stretches, first, second
  real(dp)                                       :: reference(2, 4), stationary_values(2), tip_movement(4), tip_reference(4)

  ! The least energy of each eighth and of the blade, and its derivative
  ! in the thickness
  reference(:, 1) = [-5.473853819e-6_dp, 8.210778428e-5_dp]
  reference(:, 2) = [-6.646685348e-6_dp, 8.797478778e-5_dp]
  reference(:, 3) = [5.602245273e-9_dp, 7.999364245e-8_dp]
  reference(:, 4) = [-3.3349579249e-7_dp, -1.7693945938e-6_dp]
  tip_reference   = [6.0950932644e-3_dp, -1.8285232112e-3_dp, 7.3939223728e-2_dp, 1.5014236218e-3_dp]

  ! The eighth of the body, and its faces
  x       = length % coordinate('x')
  span    = length % slice(length % inequality(-x) + length % inequality(x - middle))
  y       = width % coordinate('y')
  breadth = width % slice(width % inequality(-y) + width % inequality(y - middle))
  level   = depth % coordinate('level')
  rise    = depth % slice(depth % inequality(-level) + depth % inequality(level - middle))
  plane   = span * breadth
  section = breadth * rise
  volume  = plane * rise

  ! The whole of the blade, and its two ends
  blade_span = length % slice(length % inequality(-x) + length % inequality(x - blade_length))
  blade_volume = blade_span * (width % slice(width % inequality(-y - middle) + width % inequality(y - middle)) &
       &                       * depth % slice(depth % inequality(-level - middle) + depth % inequality(level - middle)))
  root = blade_span % slice(x)
  tip  = blade_span % slice(x - blade_length)

  allocate(volume % basis, source = polynomial(0.0_dp, 1.0_dp, 1, 4, 0, is_locked = .true.))
  allocate(blade_volume % basis, source = polynomial(0.0_dp, 1.0_dp, 1, 10, 0, is_locked = .true.))

  thickness = design % field('thickness')
  height    = thickness * level

  bodies: do body = 1, 4

     if (allocated(problem)) deallocate(problem, solution, objective, multiplier, rest, u, v, deflection, load, dilatation, energy)

     problem = design % field('kappa') * design % residual(thickness - given_thickness(body))
     rest    = design % residual(thickness - given_thickness(body))

     ! The places of the points, and the supports. Where two faces
     ! meet, the law of one is differentiated along the other, so that
     ! the edge they share is stated once. A body is stressed along its
     ! first directions, and free to change its breadth along the others
     hypothesis: select case (body)
     case (1)

        num_stretches = 2

        deflection = plane % field('deflection')
        u          = -1.0_dp * height * deflection % derivative(x)
        v          = -1.0_dp * height * deflection % derivative(y)
        load       = amplitude * cosine(half_turn * x) * cosine(half_turn * y) * deflection
        middle_x   = plane % slice(x)
        middle_y   = plane % slice(y)
        edge_x     = plane % slice(x - middle)
        edge_y     = plane % slice(y - middle)

        call problem % add(middle_x % field('deflection_middle_x') * middle_x % residual(deflection % derivative(x, y)))
        call problem % add(middle_y % field('deflection_middle_y') * middle_y % residual(deflection % derivative(x, x, y)))

     case (2)

        num_stretches = 3

        u          = volume % field('u')
        v          = volume % field('v')
        deflection = volume % field('deflection')
        load       = amplitude * cosine(half_turn * x) * cosine(half_turn * y) * deflection
        middle_x   = volume % slice(x)
        middle_y   = volume % slice(y)
        middle_z   = volume % slice(level)
        edge_x     = volume % slice(x - middle)
        edge_y     = volume % slice(y - middle)

        call problem % add(middle_x % field('u_middle_x') * middle_x % residual(u))
        call problem % add(edge_y % field('u_edge_y') * edge_y % residual(u % derivative(x)))
        call problem % add(middle_z % field('u_middle_z') * middle_z % residual(u % derivative(x, y)))
        call problem % add(middle_y % field('v_middle_y') * middle_y % residual(v))
        call problem % add(edge_x % field('v_edge_x') * edge_x % residual(v % derivative(y)))
        call problem % add(middle_z % field('v_middle_z') * middle_z % residual(v % derivative(x, y)))

     case (3)

        num_stretches = 1

        u          = section % field('warping')
        v          = -1.0_dp * amplitude * height * x
        deflection = amplitude * x * y
        load       = 0.0_dp * deflection
        middle_y   = section % slice(y)
        middle_z   = section % slice(level)

        call problem % add(middle_y % field('u_middle_y') * middle_y % residual(u))
        call problem % add(middle_z % field('u_middle_z') * middle_z % residual(u % derivative(y)))

     case (4)

        num_stretches = 1

        extension  = blade_span % field('extension')
        lag        = blade_span % field('lag')
        flap       = blade_span % field('flap')
        twist      = blade_span % field('twist')
        lag_slope  = lag % derivative(x)
        flap_slope = flap % derivative(x)
        twist_rate = twist % derivative(x)

        ! The section turns by the twist, then by the two slopes, and is
        ! warped by the rate of the twist
        u          = extension - y * lag_slope - height * flap_slope - y * height * twist_rate + twist * (height * lag_slope - y * flap_slope)
        v          = lag - height * twist - y * (twist ** 2 + lag_slope ** 2) / 2.0_dp - height * lag_slope * flap_slope - y * height * twist_rate * lag_slope
        deflection = flap + y * twist - height * (twist ** 2 + flap_slope ** 2) / 2.0_dp - y * height * twist_rate * flap_slope

        ! The turning moves each point away from the axis of the hub.
        ! The weight is down, and the lift at a quarter of the breadth.
        ! The last term is what the edges of the section take off its
        ! stiffness in twist
        outward          = hub_radius + x
        forward          = cos(pitch) * y - sin(pitch) * height
        movement_forward = cos(pitch) * v - sin(pitch) * deflection
        load             = thickness * turning_load * (outward * u + forward * movement_forward + (u ** 2 + movement_forward ** 2) / 2.0_dp) &
             & - thickness * weight * (sin(pitch) * v + cos(pitch) * deflection) + lift * outward ** 2 * (flap + twist / 4.0_dp) &
             & + 0.63_dp * shear_modulus * thickness ** 4 * twist_rate ** 2 / 6.0_dp

        ! The hub holds its root, with the slopes and the warping
        call problem % add(root % field('extension_root') * root % residual(extension))
        call problem % add(root % field('lag_root') * root % residual(lag))
        call problem % add(root % field('flap_root') * root % residual(flap))
        call problem % add(root % field('twist_root') * root % residual(twist))
        call problem % add(root % field('lag_slope_root') * root % residual(lag_slope))
        call problem % add(root % field('flap_slope_root') * root % residual(flap_slope))
        call problem % add(root % field('twist_rate_root') * root % residual(twist_rate))

     end select hypothesis

     ! The plate and the solid rest on their edges alike
     supports: if (body < 3) then

        call problem % add(edge_x % field('deflection_edge_x') * edge_x % residual(deflection))
        call problem % add(edge_y % field('deflection_edge_y') * edge_y % residual(deflection % derivative(x)))

     end if supports

     ! The energy of the strain, one for the four, first that of the
     ! change of volume, where the other stretches are free
     dilatation = strain(1, 1)

     changes: do first = 2, num_stretches
        call dilatation % add(strain(first, first))
     end do changes

     energy = ratio / (1.0_dp + ratio) / (1.0_dp - (num_stretches - 1) * ratio) * dilatation ** 2 / 2.0_dp

     stretches: do first = 1, num_stretches

        call energy % add(shear_modulus * strain(first, first) ** 2)

        shears: do second = first + 1, 3
           call energy % add(2 * shear_modulus * strain(first, second) ** 2)
        end do shears
     end do stretches

     if (body < 4) objective = integral(thickness * energy - load, volume)
     if (body == 4) objective = integral(thickness * energy - load, blade_volume)

     call problem % add(objective)
     solution = problem % fields()
     call problem % minimize(solution, guess = rest)

     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())
     multiplier           = design % field('kappa')
     amount               = multiplier % value(solution)
     stationary_values(2) = -sum(amount % values())

     print '(a, a, 2es17.8, a, 2es10.2)', ' elastic hypothesis, ', body_name(body), stationary_values, '   relative errors', abs(stationary_values / reference(:, body) - 1.0_dp)

     if (any(abs(stationary_values / reference(:, body) - 1.0_dp) > 3.0e-3_dp)) error stop ' FAIL : the elastic hypotheses'

  end do bodies

  ! The movement of the tip of the blade, in its breadth
  parts: do first = 1, 4

     deallocate(objective)
     objective           = integral(blade_span % field(trim(part_name(first))), tip)
     amount              = objective % value(solution)
     tip_movement(first) = sum(amount % values())

  end do parts

  print '(a, 4es15.6)', '   the tip goes out, forward and up, and turns by', tip_movement
  print '(a, 4es10.2)', '   relative errors', abs(tip_movement / tip_reference - 1.0_dp)

  if (any(abs(tip_movement / tip_reference - 1.0_dp) > 1.0e-3_dp)) error stop ' FAIL : the movement of the tip'

  print '(a)', ' PASS : the elastic hypotheses by the contract'

contains

  !=====================================================================!
  ! The strain between two directions, small but for the blade, which
  ! has the products of the slopes too.
  !=====================================================================!

  impure function strain(first_direction, second_direction) result(amount)

    integer     , intent(in)  :: first_direction, second_direction
    class(field), allocatable :: amount
    integer                   :: part

    amount = (slope(first_direction, second_direction) + slope(second_direction, first_direction)) / 2.0_dp

    if (body < 4) return

    movements: do part = 1, 3
       call amount % add(slope(part, first_direction) * slope(part, second_direction) / 2.0_dp)
    end do movements

  end function strain

  !=====================================================================!
  ! The slope of one part of the movement, u, v or the deflection, along
  ! one direction.
  !=====================================================================!

  impure function slope(part, direction) result(rate)

    integer     , intent(in)  :: part, direction
    class(field), allocatable :: movement, rate

    movements: select case (part)
    case (1)
       movement = u
    case (2)
       movement = v
    case (3)
       movement = deflection
    end select movements

    directions: select case (direction)
    case (1)
       rate = movement % derivative(x)
    case (2)
       rate = movement % derivative(y)
    case (3)
       rate = movement % derivative(level) / thickness
    end select directions

  end function slope

end program elastic_hypotheses
