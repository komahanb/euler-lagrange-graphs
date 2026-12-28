!=====================================================================!
! A blade of a rotor with four, which turns steadily and carries its
! share of the thrust, and the thickness of the least mass that keeps
! its stress within a limit. The blade is a beam fixed to the hub, and r
! is the distance from the axis of the rotor:
!
!      tension' = -turning ** 2 weight r,
!      deflection' = slope,   stiffness slope' = moment,
!      moment' = shear + tension slope,
!      shear' = lift - gravity weight.
!
! A prime is a derivative in r, and weight is the mass of the unit of
! length. The turning pulls the blade outwards, and the tension holds it
! against the lift. The lift is that of each section in the inflow that
! the thrust of its own ring needs, and the pitch of the blade is found
! by the law that the four blades carry the thrust.
!
! The thickness is d1 + d2 s + d3 s ** 2, with s from 0 at the hub to 1
! at the tip. The stress of a section is that of the tension, with that
! of the moment added on one face and taken off on the other. The peak
! is one number for all of them, fixed by a law: the mean over the blade
! of (stress / peak) ** 8 is 1.
!
! Two questions are asked of the one statement:
!
!      the peak of a given taper, and its derivatives in d1, d2 and d3;
!      the least mass with the peak at most the limit, and the
!          thickness of the tip at least 1 cm.
!
! An inequality that reads the stress at every place is refused, and one
! that reads the peak is not, since the peak is a number. The mean is
! below the largest stress, so the limit is on the mean of the power 8
! and not on every point. In the blade found the largest stress, at the
! hub, is 1.16 times the limit.
!
! The lift and the powers of the stress are summed along the blade by
! unknowns of their own, whose values at the tip fix the pitch and the
! peak, since a law over the whole blade fixes no number.
!
! The references are a separate computation, by an adaptive method for
! the beam and a sequence of quadratic problems for the design. The
! blade found is thinnest, 4.6 mm, at 0.63 of its length. The optimum
! starts from the taper, from which Newton takes 14 steps. From a
! uniform blade it takes more than 150.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program rotor_blade

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn       = acos(-1.0_dp)                          ! pi
  real(dp)                 , parameter           :: hub_radius      = 0.44_dp                                ! in m, where the blade is fixed
  real(dp)                 , parameter           :: tip_radius      = 2.0_dp                                 ! in m
  real(dp)                 , parameter           :: length          = tip_radius - hub_radius                ! of the blade
  real(dp)                 , parameter           :: chord           = 0.121_dp                               ! in m
  real(dp)                 , parameter           :: density         = 2500.0_dp                              ! in kg / m ** 3
  real(dp)                 , parameter           :: young_modulus   = 7.0e10_dp                              ! in N / m ** 2
  real(dp)                 , parameter           :: turning         = 109.12_dp                              ! in radians a second
  real(dp)                 , parameter           :: air_density     = 1.225_dp                               ! in kg / m ** 3
  real(dp)                 , parameter           :: lift_slope      = 2 * half_turn                          ! of a thin section, in its angle
  real(dp)                 , parameter           :: solidity        = 4 * chord / (half_turn * tip_radius)   ! the share of the disk that the blades cover
  real(dp)                 , parameter           :: twist           = -8 * half_turn / 180                   ! from the axis to the tip
  real(dp)                 , parameter           :: thrust          = 3300.0_dp                              ! in N, of the four blades
  real(dp)                 , parameter           :: gravity         = 9.81_dp                                ! in m / s ** 2
  real(dp)                 , parameter           :: limit           = 4.0e7_dp                               ! in N / m ** 2, the unit of the peak
  real(dp)                 , parameter           :: given_design(3) = [2.0_dp, -1.0_dp, 0.0_dp]              ! the taper, in cm
  type(continuous_manifold)                      :: space, design
  class(manifold)          , allocatable, target :: beyond, span, hub, tip
  class(field)             , allocatable         :: radius, place, tension, deflection, slope, moment, shear, thrust_sum, power_sum, pitch, peak
  class(field)             , allocatable         :: thickness, weight, angle, lift, pulled, bent
  class(field)             , allocatable         :: mass, tapered, solution, rest
  class(lagrangian)        , allocatable         :: laws, problem
  character(len=1)                               :: number                                                   ! of the design, in its name
  integer                                        :: item
  real(dp)                                       :: found(6), reference(6)

  ! The blade, and its two ends
  radius = space % coordinate('r')
  beyond = space % slice(space % inequality(hub_radius - radius))
  span   = beyond % slice(beyond % inequality(radius - tip_radius))
  hub    = span % slice(radius - hub_radius)
  tip    = span % slice(radius - tip_radius)
  place  = (radius - hub_radius) / length

  allocate(span % basis, source = polynomial(0.0_dp, 1.0_dp, 5, 5, 0))

  ! The unknowns: the tension in 1e5 N, the moment and the shear in
  ! 1e3 N m and 1e3 N, the thickness in cm
  tension    = span % unknown('tension')
  deflection = span % unknown('deflection')
  slope      = span % unknown('slope')
  moment     = span % unknown('moment')
  shear      = span % unknown('shear')
  thrust_sum = span % unknown('thrust_sum')
  power_sum  = span % unknown('power_sum')
  pitch      = design % unknown('pitch')
  peak       = design % unknown('peak')

  ! The blade, its lift, and the two parts of its stress
  thickness = design % unknown('d1') + design % unknown('d2') * place + design % unknown('d3') * place ** 2
  weight    = density * chord / 100 * thickness
  angle     = pitch + twist * (radius / tip_radius - 0.75_dp)
  lift      = air_density * chord * lift_slope * turning ** 2 / 2 * (radius ** 2 * angle &
       & - solidity * lift_slope / 16 * tip_radius * radius * (root(1.0_dp + 32 / (solidity * lift_slope * tip_radius) * angle * radius) - 1.0_dp))
  pulled = 1.0e5_dp / (chord * 1.0e-2_dp * limit) * tension / thickness
  bent   = 6.0e3_dp / (chord * 1.0e-4_dp * limit) * moment / thickness ** 2
  mass   = integral(weight, span)

  ! The laws, each with the end where its unknown is known
  laws = span % unknown('lambda_tension') * span % residual(tension % derivative(radius) + 1.0e-5_dp * turning ** 2 * weight * radius)
  call laws % add(span % unknown('lambda_deflection') * span % residual(deflection % derivative(radius) - slope))
  call laws % add(span % unknown('lambda_slope') * span % residual(young_modulus * chord * 1.0e-9_dp / 12 * thickness ** 3 * slope % derivative(radius) - moment))
  call laws % add(span % unknown('lambda_moment') * span % residual(moment % derivative(radius) - shear - 100.0_dp * tension * slope))
  call laws % add(span % unknown('lambda_shear') * span % residual(shear % derivative(radius) - 1.0e-3_dp * (lift - gravity * weight)))
  call laws % add(span % unknown('lambda_thrust') * span % residual(thrust_sum % derivative(radius) - 4 / thrust * lift))
  call laws % add(span % unknown('lambda_power') * span % residual(power_sum % derivative(radius) - (((pulled + bent) / peak) ** 8 + ((pulled - bent) / peak) ** 8) / (2 * length)))
  call laws % add(tip % unknown('tip_tension') * tip % residual(tension))
  call laws % add(hub % unknown('hub_deflection') * hub % residual(deflection))
  call laws % add(hub % unknown('hub_slope') * hub % residual(slope))
  call laws % add(tip % unknown('tip_moment') * tip % residual(moment))
  call laws % add(tip % unknown('tip_shear') * tip % residual(shear))
  call laws % add(hub % unknown('hub_thrust') * hub % residual(thrust_sum))
  call laws % add(hub % unknown('hub_power') * hub % residual(power_sum))
  call laws % add(tip % unknown('tip_thrust') * tip % residual(thrust_sum - 1.0_dp))
  call laws % add(tip % unknown('tip_power') * tip % residual(power_sum - 1.0_dp))

  ! The peak of the taper, whose design is fixed by laws
  problem = integral(peak / length, span) + laws
  rest    = design % residual(pitch - 0.1_dp) + design % residual(peak - 1.0_dp) + span % residual(tension - 1.4_dp * (1.0_dp - place ** 2))

  pins: do item = 1, 3

     write(number, '(i1)') item
     call problem % add(design % unknown('kappa' // number) * design % residual(design % unknown('d' // number) - given_design(item)))
     call rest % add(design % residual(design % unknown('d' // number) - given_design(item)))

  end do pins

  tapered = problem % unknowns()
  call problem % minimize(tapered, guess = rest)

  found(1)     = number_value('peak', tapered)
  found(2)     = -number_value('kappa1', tapered)
  found(3)     = -number_value('kappa2', tapered)
  found(4)     = -number_value('kappa3', tapered)
  found(5)     = number_value('pitch', tapered)
  reference(1) = 1.034963317315_dp
  reference(2) = 0.01045604820_dp
  reference(3) = 0.21621880029_dp
  reference(4) = 0.17358969453_dp
  reference(5) = 0.127072227870_dp

  call compare(' the peak of the taper, its derivatives, the pitch', 5)

  ! The least mass, from the taper
  call laws % add(design % unknown('peak_price') * design % inequality(peak - 1.0_dp))
  call laws % add(design % unknown('tip_price') * design % inequality(1.0_dp - design % unknown('d1') - design % unknown('d2') - design % unknown('d3')))

  problem  = mass + laws
  solution = problem % unknowns()
  call problem % minimize(solution, guess = tapered)

  found(1)     = number_value('d1', solution)
  found(2)     = number_value('d2', solution)
  found(3)     = number_value('d3', solution)
  found(4)     = density * chord / 100 * length * (found(1) + found(2) / 2 + found(3) / 3)
  found(5)     = number_value('peak_price', solution)
  found(6)     = number_value('tip_price', solution)
  reference(1) = 1.9856208_dp
  reference(2) = -4.8809325_dp
  reference(3) = 3.8953117_dp
  reference(4) = 3.9809096972_dp
  reference(5) = 6.0126483_dp
  reference(6) = 3.4481788_dp

  call compare(' the design of the least mass, the mass, the two prices', 6)

  print '(a)', ' PASS : the blade of a rotor by the contract'

contains

  !=====================================================================!
  ! The value of one number in a solution.
  !=====================================================================!

  impure function number_value(name, given) result(number)

    character(len=*), intent(in)  :: name
    class(field)    , intent(in)  :: given
    real(dp)                      :: number
    class(field)    , allocatable :: unknown_number, value

    unknown_number = design % unknown(name)
    value          = unknown_number % value(given)
    number         = sum(value % values())

  end function number_value

  !=====================================================================!
  ! Prints the numbers found, and stops where one is not its reference.
  !=====================================================================!

  impure subroutine compare(title, num_values)

    character(len=*), intent(in) :: title
    integer         , intent(in) :: num_values

    print '(a)', title
    print '(6f16.9)', found(:num_values)
    print '(a, es10.2)', '   largest error', maxval(abs(found(:num_values) - reference(:num_values)))

    if (any(abs(found(:num_values) - reference(:num_values)) > 1.0e-5_dp)) error stop ' FAIL : the blade of a rotor'

  end subroutine compare

end program rotor_blade
