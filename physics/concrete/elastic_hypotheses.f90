!=====================================================================!
! Three elastic bodies at rest, each by a hypothesis on how its points
! move, and all by one strain energy. A point has the places x and y in
! the middle surface, and z = thickness * level across it. Its movement
! is, with w the deflection:
!
!      (-z w_x, -z w_y, w)     the plate of Kirchhoff: its normals stay
!                              normal, and its stress is in the plane;
!      (u, v, w)               the solid, which is free to move;
!      (warping, -z x, x y)    the bar of a rectangular section that is
!                              twisted at a given rate about x, where
!                              the section warps freely.
!
! The energy is that of the small strain, integrated over the volume,
! less the work of the load. The body at rest has the least of it, so
! this energy is the objective, and the only laws are the supports, the
! symmetries and the thickness. The laws of the interior and of the free
! surfaces follow from the minimum, and are not stated.
!
! The plate and the solid are squares of the side 1, supported on their
! edges, under the load cos(pi x) cos(pi y) from the middle. The bar has
! the breadth 1. Each is symmetric about its three middle planes, so an
! eighth of it is computed, for a unit of length of the bar.
!
! The multiplier of the law that fixes the thickness is, with its sign
! changed, the derivative of the least energy in it. The references are
! separate computations: the exact plate, the solid by 24 polynomials
! across the thickness, and the series of Saint-Venant for the bar.
!
! The basis is one cell of the degree 4. The relative errors are 7e-5,
! 8e-6 and 2e-3, and 7e-7, 5e-8 and 2e-4 with the degree 5, which takes
! four times as long.
!
! At this thickness, a fifth of the side, the solid stores a fifth more
! energy than the plate, since the plate has no shear across it.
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

  real(dp)                 , parameter           :: half_turn       = acos(-1.0_dp)                                   ! pi
  real(dp)                 , parameter           :: middle          = 0.5_dp                                          ! half of each side
  real(dp)                 , parameter           :: given_thickness = 0.2_dp                                          ! which the law fixes
  real(dp)                 , parameter           :: amplitude       = 1.0e-2_dp                                       ! of the load, and of the rate of twist
  real(dp)                 , parameter           :: ratio           = 0.3_dp                                          ! of Poisson, and the modulus of Young is 1
  real(dp)                 , parameter           :: shear_modulus   = 0.5_dp / (1.0_dp + ratio)                       ! of every body
  character(len=*)         , parameter           :: body_name(3)    = ['plate      ', 'solid      ', 'twisted bar']   ! as printed
  type(continuous_manifold)                      :: length, width, depth, design
  class(manifold)          , allocatable, target :: ahead, span, sideways, breadth, above, rise, plane, section, volume
  class(manifold)          , allocatable, target :: middle_x, middle_y, middle_z, edge_x, edge_y
  class(field)             , allocatable         :: x, y, level, thickness, u, v, deflection, dilatation, stretches, shears, load
  class(field)             , allocatable         :: objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: body
  real(dp)                                       :: reference(2, 3), dilatation_modulus(3), stationary_values(2)

  ! The least energy of each eighth, and its derivative in the thickness
  reference(:, 1) = [-5.473853819e-6_dp, 8.210778428e-5_dp]
  reference(:, 2) = [-6.646685348e-6_dp, 8.797478778e-5_dp]
  reference(:, 3) = [5.602245273e-9_dp, 7.999364245e-8_dp]

  ! The modulus of the change of volume: with no stress across the
  ! plate, of the solid, and of the bar, whose volume does not change
  dilatation_modulus = [ratio / (1.0_dp - ratio ** 2), ratio / (1.0_dp + ratio) / (1.0_dp - 2 * ratio), 0.0_dp]

  ! The eighth of the body, and its faces
  x        = length % coordinate('x')
  ahead    = length % slice(length % inequality(-x))
  span     = ahead % slice(ahead % inequality(x - middle))
  y        = width % coordinate('y')
  sideways = width % slice(width % inequality(-y))
  breadth  = sideways % slice(sideways % inequality(y - middle))
  level    = depth % coordinate('level')
  above    = depth % slice(depth % inequality(-level))
  rise     = above % slice(above % inequality(level - middle))
  plane    = span * breadth
  section  = breadth * rise
  volume   = plane * rise

  allocate(volume % basis, source = polynomial(0.0_dp, 1.0_dp, 1, 4, 0))

  thickness = design % unknown('thickness')
  rest      = design % residual(thickness - given_thickness)

  bodies: do body = 1, 3

     if (allocated(laws)) deallocate(laws, problem, solution, objective, multiplier, u, v, deflection, load, dilatation, stretches, shears)

     laws = design % unknown('kappa') * design % residual(thickness - given_thickness)

     ! The places of the points, and the supports. Where two faces
     ! meet, the law of one is differentiated along the other, so that
     ! the edge they share is stated once
     hypothesis: select case (body)
     case (1)

        deflection = plane % unknown('deflection')
        u          = -1.0_dp * thickness * level * deflection % derivative(x)
        v          = -1.0_dp * thickness * level * deflection % derivative(y)
        load       = amplitude * cosine(half_turn * x) * cosine(half_turn * y) * deflection
        middle_x   = plane % slice(x)
        middle_y   = plane % slice(y)
        edge_x     = plane % slice(x - middle)
        edge_y     = plane % slice(y - middle)

        call laws % add(edge_x % unknown('deflection_edge_x') * edge_x % residual(deflection))
        call laws % add(edge_y % unknown('deflection_edge_y') * edge_y % residual(deflection % derivative(x)))
        call laws % add(middle_x % unknown('deflection_middle_x') * middle_x % residual(deflection % derivative(x, y)))
        call laws % add(middle_y % unknown('deflection_middle_y') * middle_y % residual(deflection % derivative(x, x, y)))

     case (2)

        u          = volume % unknown('u')
        v          = volume % unknown('v')
        deflection = volume % unknown('deflection')
        load       = amplitude * cosine(half_turn * x) * cosine(half_turn * y) * deflection
        middle_x   = volume % slice(x)
        middle_y   = volume % slice(y)
        middle_z   = volume % slice(level)
        edge_x     = volume % slice(x - middle)
        edge_y     = volume % slice(y - middle)

        call laws % add(edge_x % unknown('deflection_edge_x') * edge_x % residual(deflection))
        call laws % add(edge_y % unknown('deflection_edge_y') * edge_y % residual(deflection % derivative(x)))
        call laws % add(middle_x % unknown('u_middle_x') * middle_x % residual(u))
        call laws % add(edge_y % unknown('u_edge_y') * edge_y % residual(u % derivative(x)))
        call laws % add(middle_z % unknown('u_middle_z') * middle_z % residual(u % derivative(x, y)))
        call laws % add(middle_y % unknown('v_middle_y') * middle_y % residual(v))
        call laws % add(edge_x % unknown('v_edge_x') * edge_x % residual(v % derivative(y)))
        call laws % add(middle_z % unknown('v_middle_z') * middle_z % residual(v % derivative(x, y)))

     case (3)

        u          = section % unknown('warping')
        v          = -1.0_dp * amplitude * thickness * level * x
        deflection = amplitude * x * y
        load       = 0.0_dp * deflection
        middle_y   = section % slice(y)
        middle_z   = section % slice(level)

        call laws % add(middle_y % unknown('u_middle_y') * middle_y % residual(u))
        call laws % add(middle_z % unknown('u_middle_z') * middle_z % residual(u % derivative(y)))

     end select hypothesis

     ! The energy of the strain, one for the three
     dilatation = u % derivative(x) + v % derivative(y) + deflection % derivative(level) / thickness
     stretches  = u % derivative(x) ** 2 + v % derivative(y) ** 2 + (deflection % derivative(level) / thickness) ** 2
     shears     = (u % derivative(y) + v % derivative(x)) ** 2 + (u % derivative(level) / thickness + deflection % derivative(x)) ** 2 &
          & + (v % derivative(level) / thickness + deflection % derivative(y)) ** 2
     objective = integral(thickness * (dilatation_modulus(body) * dilatation ** 2 / 2.0_dp + shear_modulus * (stretches + shears / 2.0_dp)) - load, volume)

     problem  = objective + laws
     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())
     multiplier           = design % unknown('kappa')
     amount               = multiplier % value(solution)
     stationary_values(2) = -sum(amount % values())

     print '(a, a, 2es17.8, a, 2es10.2)', ' elastic hypothesis, ', body_name(body), stationary_values, '   relative errors', abs(stationary_values / reference(:, body) - 1.0_dp)

     if (any(abs(stationary_values / reference(:, body) - 1.0_dp) > 3.0e-3_dp)) error stop ' FAIL : the elastic hypotheses'

  end do bodies

  print '(a)', ' PASS : the elastic hypotheses by the contract'

end program elastic_hypotheses
