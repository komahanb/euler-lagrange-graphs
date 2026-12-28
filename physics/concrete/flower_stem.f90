!=====================================================================!
! The stem of a flower of least volume: a column clamped at the ground
! that bears a head at its top, whose area a changes along the length.
!
! The unknowns are the area a, the slope s of the bent stem, the moment
! M and the weight N that the stem bears, along the place p, from 0 at
! the ground to 1 at the head:
!
!      s' = M / a ** 2,   M' = -c N s,   N' = -w a,
!      s(0) = 0,   M(1) = 0,   N(1) = 1,   M(0) = 1.
!
! The first two laws hold where the stem buckles, at c times its weight,
! and M(0) = 1 fixes the size of the bent shape. The unit of the area is
! that of the uniform stem that buckles at twice the weight of the head,
! with no weight of its own, for which c is pi ** 2 / 4. w is the weight
! of that stem against the weight of the head. The objective is the
! volume, and the stem may not buckle at less than twice its weight:
!
!      c >= pi ** 2 / 4.
!
! This is an inequality on the design c. Its multiplier is the rate at
! which the least volume grows as more is asked of c.
!
! The area falls to zero at the head as the power 2/3 of the distance to
! it, which no polynomial in p follows. The coordinate is therefore z,
! with p = 1 - (1 - z) ** 3, in which every unknown is smooth.
!
! With w = 0 the least volume is sqrt(3) / 2 of that of the uniform
! stem. With the weight of the first library, w = 1.13793, that library
! found 0.219616 saved, with 24 pieces of one radius each. Here the area
! is free at every place, so more is saved.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program flower_stem

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: pi              = acos(-1.0_dp)                                           ! the half of the turn
  real(dp)                 , parameter           :: least_load      = pi ** 2 / 4                                             ! the bound on c
  real(dp)                 , parameter           :: gravity         = 9.81_dp                                                 ! in m/s**2
  real(dp)                 , parameter           :: length          = 0.6_dp                                                  ! of the stem, in m
  real(dp)                 , parameter           :: head_weight     = 0.01_dp * gravity                                       ! in N
  real(dp)                 , parameter           :: modulus         = 1.0e9_dp                                                ! of the stem, in Pa
  real(dp)                 , parameter           :: density         = 1000.0_dp                                               ! of the stem, in kg/m**3
  real(dp)                 , parameter           :: unit_area       = sqrt(32 * head_weight * length ** 2 / (pi * modulus))   ! of the uniform stem, in m**2
  real(dp)                 , parameter           :: stem_weight     = density * gravity * unit_area * length / head_weight    ! w
  real(dp)                 , parameter           :: recorded_saving = 0.219616_dp                                             ! of the first library, with 24 pieces
  type(continuous_manifold)                      :: space, design
  class(manifold)          , allocatable, target :: beyond, omega, ground, head
  class(field)             , allocatable         :: coordinate, place, stretch, area, slope, moment, load, load_factor, mu
  class(field)             , allocatable         :: objective, solution, amount, guess, area_values
  class(lagrangian)        , allocatable         :: stem
  integer                                        :: item
  real(dp)                                       :: volume(5), rate(5), error(3), saving, weight

  ! The length of the stem, with its two ends, by the coordinate z
  coordinate = space % coordinate('z')
  beyond     = space % slice(space % inequality(-coordinate))
  omega      = beyond % slice(beyond % inequality(coordinate - 1.0_dp))
  ground     = omega % slice(coordinate)
  head       = omega % slice(coordinate - 1.0_dp)
  place      = 1.0_dp - (1.0_dp - coordinate) ** 3
  stretch    = 3.0_dp * (1.0_dp - coordinate) ** 2

  ! The unknowns that every stem has
  slope       = omega % unknown('s')
  moment      = omega % unknown('m')
  load        = omega % unknown('n')
  load_factor = design % unknown('c')
  mu          = design % unknown('mu')

  ! The stem of no weight on 2, 4 and 8 cells, and then that of weight,
  ! first with one area for its length and then with one at each place
  cases: do item = 1, 5

     weight = merge(stem_weight, 0.0_dp, item > 3)

     shape_choice: if (item == 4) then

        area        = design % unknown('a')
        area_values = design % residual(area - 1.0_dp)

     else

        area        = omega % unknown('a')
        area_values = omega % residual(area - 1.3_dp * (1.0_dp - 3.0_dp * coordinate ** 2 + 2.0_dp * coordinate ** 3))

     end if shape_choice

     ! The volume, the laws of the stem and the bound on c
     objective = integral(area * stretch, omega)
     stem      = objective + omega % unknown('lambda_s') * omega % residual(slope % derivative(coordinate) - stretch * moment / area ** 2) &
          & + omega % unknown('lambda_m') * omega % residual(moment % derivative(coordinate) + stretch * load_factor * load * slope) &
          & + omega % unknown('lambda_n') * omega % residual(load % derivative(coordinate) + weight * stretch * area) &
          & + ground % unknown('nu_s') * ground % residual(slope) + ground % unknown('nu_m') * ground % residual(moment - 1.0_dp) &
          & + head % unknown('mu_m') * head % residual(moment) + head % unknown('mu_n') * head % residual(load - 1.0_dp) &
          & + mu * design % inequality(least_load - load_factor)

     ! The first guess: the uniform stem as it bends, with the
     ! multipliers that go with it
     guess = area_values + omega % residual(slope - 2 / pi * sine(pi / 2 * place)) + omega % residual(moment - cosine(pi / 2 * place)) &
          & + omega % residual(load - 1.0_dp) + design % residual(load_factor - least_load) + design % residual(mu - 0.3_dp) &
          & + omega % residual(omega % unknown('lambda_s') + cosine(pi / 2 * place)) &
          & + omega % residual(omega % unknown('lambda_m') - 2 / pi * sine(pi / 2 * place))

     if (allocated(omega % basis)) deallocate(omega % basis)

     allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2 ** min(item, 3), 4, 0))
     solution = stem % unknowns()
     call stem % minimize(solution, guess = guess)

     amount       = objective % value(solution)
     volume(item) = sum(amount % values())
     amount       = mu % value(solution)
     rate(item)   = sum(amount % values())

  end do cases

  error = abs(volume(:3) - sqrt(3.0_dp) / 2)
  print '(a, 3es10.2, a, f12.9)', ' the stem of no weight, the errors of its least volume', error, '  multiplier', rate(3)

  if (error(3) > 1.0e-10_dp) error stop ' FAIL : the least volume of a stem of no weight'

  ! That volume goes as the root of c, so its rate is the volume against
  ! twice the bound
  if (abs(rate(3) - volume(3) / (2 * least_load)) > 1.0e-9_dp) error stop ' FAIL : the multiplier of the bound'

  saving = 1 - volume(5) / volume(4)
  print '(a, f8.5, a, 2f12.9, a, f10.7)', ' the stem of weight', stem_weight, ', its volume, uniform and least', volume(4:5), '  saved', saving

  if (saving < recorded_saving .or. saving > recorded_saving + 3.0e-3_dp) error stop ' FAIL : the volume saved by the stem of weight'

  print '(a)', ' PASS : the stem of a flower by the contract'

end program flower_stem
