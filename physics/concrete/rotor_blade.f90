!=====================================================================!
! A blade of a rotor with four, which turns steadily and carries its
! part of the thrust, and the thickness of the least mass that keeps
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
! The stress of a section is that of the tension, with that of the
! moment added on one face and taken off on the other. Two questions are
! asked of the one statement:
!
!      the peak of a given taper, d1 + d2 s + d3 s ** 2, with s from 0
!          at the hub to 1 at the tip, and its derivatives in the three
!          numbers;
!      the least mass with a thickness that is free at every place, of
!          at least 5 mm, and with both faces within the limit.
!
! The peak is one number for all stresses, fixed by a law: the mean over
! the blade of (stress / peak) ** 8 is 1. It is below the largest
! stress. A least mass with this peak at the limit was tried first, and
! its stress at the hub was 1.16 times the limit.
!
! So the second question keeps each place within the limit. An
! inequality at every place is refused, and the thickness and the
! stress are functions of free fields:
!
!      thickness = 0.5 + exp(extra),
!      stress / limit = 1 - exp(upper_reserve) on one face,
!      stress / limit = 1 - exp(lower_reserve) on the other.
!
! The three fields are the logarithms of the distances from the bounds.
! A margin times their integral is taken off the mass, and is lowered
! from 1 to 0.01, each time from the solution before. The mass found is
! 0.4 per cent above the least.
!
! The laws hold in the mean over each cell and not at every point, so
! the program also measures how far the stress is from what its field
! states: 0.15 per cent of the limit, by the mean of the power 8. On 5
! cells and with the margin 0.001 it was 10 per cent, although the mass
! was close to the least.
!
! The lift and the powers of the stress are summed along the blade by
! unknowns of their own, whose values at the tip fix the pitch and the
! peak, since a law over the whole blade fixes no number.
!
! The references are separate computations: an adaptive method for the
! taper, and for the least mass 49 points with an inequality on each
! face, solved by a sequence of quadratic problems.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program rotor_blade

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, root => sqrt, exponential => exp
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn       = acos(-1.0_dp)                                ! pi
  real(dp)                 , parameter           :: hub_radius      = 0.44_dp                                      ! in m, where the blade is fixed
  real(dp)                 , parameter           :: tip_radius      = 2.0_dp                                       ! in m
  real(dp)                 , parameter           :: length          = tip_radius - hub_radius                      ! of the blade
  real(dp)                 , parameter           :: chord           = 0.121_dp                                     ! in m
  real(dp)                 , parameter           :: density         = 2500.0_dp                                    ! in kg / m ** 3
  real(dp)                 , parameter           :: young_modulus   = 7.0e10_dp                                    ! in N / m ** 2
  real(dp)                 , parameter           :: turning         = 109.12_dp                                    ! in radians a second
  real(dp)                 , parameter           :: air_density     = 1.225_dp                                     ! in kg / m ** 3
  real(dp)                 , parameter           :: lift_slope      = 2 * half_turn                                ! of a thin section, in its angle
  real(dp)                 , parameter           :: solidity        = 4 * chord / (half_turn * tip_radius)         ! the share of the disk that the blades cover
  real(dp)                 , parameter           :: twist           = -8 * half_turn / 180                         ! from the axis to the tip
  real(dp)                 , parameter           :: thrust          = 3300.0_dp                                    ! in N, of the four blades
  real(dp)                 , parameter           :: gravity         = 9.81_dp                                      ! in m / s ** 2
  real(dp)                 , parameter           :: limit           = 4.0e7_dp                                     ! in N / m ** 2, the unit of the peak
  real(dp)                 , parameter           :: given_design(3) = [2.0_dp, -1.0_dp, 0.0_dp]                    ! the taper, in cm
  real(dp)                 , parameter           :: least_thickness = 0.5_dp                                       ! in cm, of the second blade
  real(dp)                 , parameter           :: margin(5)       = [1.0_dp, 0.3_dp, 0.1_dp, 0.03_dp, 0.01_dp]   ! of its bounds
  real(dp)                 , parameter           :: least_mass      = 4.1699_dp                                    ! the reference, in kg
  type(continuous_manifold)                      :: space, design
  class(manifold)          , allocatable, target :: span, hub, tip
  class(field)             , allocatable         :: radius, place, tension, deflection, slope, moment, shear, thrust_sum, power_sum, pitch, peak
  class(field)             , allocatable         :: thickness, weight, angle, lift, pulled, bent, extra, upper_reserve, lower_reserve
  class(field)             , allocatable         :: mass, objective, solution, rest, former
  class(lagrangian)        , allocatable         :: laws, problem
  character(len=1)                               :: number                                                         ! of the design, in its name
  integer                                        :: item, blade, level
  real(dp)                                       :: stationary_values(5), reference(5)

  ! The blade, and its two ends
  radius = space % coordinate('r')
  span   = space % slice(space % inequality(hub_radius - radius) + space % inequality(radius - tip_radius))
  hub    = span % slice(radius - hub_radius)
  tip    = span % slice(radius - tip_radius)
  place  = (radius - hub_radius) / length

  allocate(span % basis, source = polynomial(0.0_dp, 1.0_dp, 8, 5, 0))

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

  extra         = span % unknown('extra')
  upper_reserve = span % unknown('upper_reserve')
  lower_reserve = span % unknown('lower_reserve')

  ! The given taper, and then the blade of the least mass
  blades: do blade = 1, 2

     if (allocated(laws)) deallocate(laws, mass, thickness)

     if (blade == 1) thickness = design % unknown('d1') + design % unknown('d2') * place + design % unknown('d3') * place ** 2
     if (blade == 2) thickness = least_thickness + exponential(extra)

     ! The blade, its lift, and the two parts of its stress
     weight = density * chord / 100 * thickness
     angle  = pitch + twist * (radius / tip_radius - 0.75_dp)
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
     call laws % add(tip % unknown('tip_tension') * tip % residual(tension))
     call laws % add(hub % unknown('hub_deflection') * hub % residual(deflection))
     call laws % add(hub % unknown('hub_slope') * hub % residual(slope))
     call laws % add(tip % unknown('tip_moment') * tip % residual(moment))
     call laws % add(tip % unknown('tip_shear') * tip % residual(shear))
     call laws % add(hub % unknown('hub_thrust') * hub % residual(thrust_sum))
     call laws % add(tip % unknown('tip_thrust') * tip % residual(thrust_sum - 1.0_dp))

     questions: if (blade == 1) then

        ! The peak of the taper, whose design is fixed by laws
        call laws % add(span % unknown('lambda_power') * span % residual(power_sum % derivative(radius) - (((pulled + bent) / peak) ** 8 + ((pulled - bent) / peak) ** 8) / (2 * length)))
        call laws % add(hub % unknown('hub_power') * hub % residual(power_sum))
        call laws % add(tip % unknown('tip_power') * tip % residual(power_sum - 1.0_dp))

        problem = integral(peak / length, span) + laws
        rest    = design % residual(pitch - 0.1_dp) + design % residual(peak - 1.0_dp) + span % residual(tension - 1.4_dp * (1.0_dp - place ** 2))

        pins: do item = 1, 3

           write(number, '(i1)') item
           call problem % add(design % unknown('kappa' // number) * design % residual(design % unknown('d' // number) - given_design(item)))
           call rest % add(design % residual(design % unknown('d' // number) - given_design(item)))

        end do pins

        solution = problem % unknowns()
        call problem % minimize(solution, guess = rest)

        stationary_values(1) = number_value('peak', solution)
        stationary_values(2) = -number_value('kappa1', solution)
        stationary_values(3) = -number_value('kappa2', solution)
        stationary_values(4) = -number_value('kappa3', solution)
        stationary_values(5) = number_value('pitch', solution)
        reference(1)         = 1.034963317315_dp
        reference(2)         = 0.01045604820_dp
        reference(3)         = 0.21621880029_dp
        reference(4)         = 0.17358969453_dp
        reference(5)         = 0.127072227870_dp

        call compare(' the peak of the taper, its derivatives, the pitch', 5)

     else

        ! Both faces within the limit, with the margin lowered in steps
        call laws % add(span % unknown('lambda_upper_reserve') * span % residual(1.0_dp - pulled - bent - exponential(upper_reserve)))
        call laws % add(span % unknown('lambda_lower_reserve') * span % residual(1.0_dp - pulled + bent - exponential(lower_reserve)))

        allocate(former, source = design % residual(pitch - 0.127_dp) + span % residual(tension - 1.4_dp * (1.0_dp - place ** 2)) &
             & + span % residual(extra - 1.0_dp + place) + span % residual(upper_reserve + 1.0_dp) + span % residual(lower_reserve + 0.7_dp))

        margins: do level = 1, size(margin)

           if (allocated(objective)) deallocate(objective)

           deallocate(problem, solution)

           objective = integral(weight - margin(level) * (extra + upper_reserve + lower_reserve), span)
           problem   = objective + laws
           solution  = problem % unknowns()
           call problem % minimize(solution, guess = former)
           deallocate(former)
           allocate(former, source = solution)

           rest                 = mass % value(solution)
           stationary_values(1) = sum(rest % values())
           print '(a, f7.3, a, f12.8)', ' margin', margin(level), '   mass', stationary_values(1)

        end do margins

        ! How far the stress of a face is from its field
        deallocate(objective)
        objective            = integral((1.0_dp - pulled - bent - exponential(upper_reserve)) ** 8 / length, span)
        rest                 = objective % value(solution)
        stationary_values(2) = sum(rest % values()) ** 0.125_dp
        print '(a, f9.6, a, es9.2)', ' the mass over the least', stationary_values(1) / least_mass, '   the stress from its field, over the limit', stationary_values(2)

        if (stationary_values(1) < least_mass .or. stationary_values(1) > 1.005_dp * least_mass) error stop ' FAIL : the least mass of the blade'
        if (stationary_values(2) > 2.0e-3_dp) error stop ' FAIL : the stress of the blade'

     end if questions

  end do blades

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
    print '(6f16.9)', stationary_values(:num_values)
    print '(a, es10.2)', '   largest error', maxval(abs(stationary_values(:num_values) - reference(:num_values)))

    if (any(abs(stationary_values(:num_values) - reference(:num_values)) > 1.0e-5_dp)) error stop ' FAIL : the blade of a rotor'

  end subroutine compare

end program rotor_blade
