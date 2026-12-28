!=====================================================================!
! The lift along the span of a wing, for the least drag. Far behind the
! wing the air that its wake leaves turning has an energy, and the drag
! that comes with the lift is this energy for the unit of length flown.
!
! In the plane across the flight the wake is a slit, and the air around
! it is mapped onto a disk, whose edge is the slit. With r the radius
! and a the angle in the disk, a point of the edge has this place:
!
!      place = half_span cos(a).
!
! The potential of the air is r stream, and the circulation of the wing
! at a place is twice its value on the edge. A quarter of the disk is
! computed: the potential is zero on the line of the slit, and the two
! sides of the wing are alike. The objective is the energy:
!
!      drag = (4 / pi) integral of r (((r stream)_r) ** 2
!           + stream_a ** 2).
!
! The air needs no law, since it is stationary in the potential. The
! lift is a law on the edge. All numbers are shares of those of the
! wing of half span 1 with the least drag for its lift. Five wings are
! asked of the one statement:
!
!      1  half span 1;
!      2  half span at most 1.15, with the moments that bend the wing,
!         summed along it, as large as those of the first;
!      3  half span at most 1.15, where the wing carries its own weight
!         too, which is 0.2 times that sum of the moments;
!      4  half span 1, with a given chord, which falls to 0.4 of its
!         root at the tip, and no twist;
!      5  the wing of an airplane, with its span and its chord unknown.
!
! In the fourth the lift of each section is that of its angle to the
! air that the wake turns down. This law is the stationarity of the
! drag plus the integral of the circulation ** 2 / chord, and the angle
! of the wing is minus a quarter of the multiplier of the lift. It is
! the angle for the lift pi density (speed half_span) ** 2, in radians,
! and falls in proportion for the smaller lift of a real wing.
!
! The first three have closed forms, by two sines of the angle a. With
! the span free, the drag of the second has no least value. It falls to
! 8 / 9 at the half span sqrt(3 / 2), the wing of Prandtl, where its
! slope is zero, and it falls on beyond, where the tips push down. The
! same holds for the third. The bound on the span is therefore needed,
! and its multiplier is the rate at which the drag falls with the span.
! The reference of the fourth is the series of Glauert, computed apart.
!
! The fifth has the numbers of the plain airplane of the first library:
! 50 t to be carried at 150 m/s, a half span of 17 m, which is the 1 of
! this statement, and may grow by 6 per cent, a lift coefficient of at
! most 0.6, and a chord that falls to 0.24 at the tip. The drag has the
! friction of the skin added. The skin bears the bending, and its
! thickness at each place is 2 mm and what the largest stress allowed
! asks for there, so that no place exceeds this stress:
!
!      skin = 2 + stress_factor moment / chord ** 2.
!
! The shear, the moment and the weight are summed from the tip, and the
! weight of the skin pulls the wing down where it is. The twist is free,
! so the lift at each place is free. The whole weight of the skin is a
! number, fixed by a law at the root, since an inequality may read a
! number and not a state.
!
! Its reference is a separate computation, by an adaptive method along
! the wing and a sequence of quadratic problems. The span and the lift
! coefficient end at their bounds. Newton takes 9 steps from the chord
! 0.35 and the half span 1. From 0.25 and 1.05, and from 0.42 and 1, it
! found no solution.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program lifting_wing

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: quarter_turn      = acos(-1.0_dp) / 2                                                               ! the angle of the quarter of the disk
  real(dp)                 , parameter           :: largest_half_span = 1.15_dp                                                                         ! of the second and the third wing
  real(dp)                 , parameter           :: weight_ratio(4)   = [0.0_dp, 0.0_dp, 0.2_dp, 0.0_dp]                                                ! of the sum of the moments, for each wing
  real(dp)                 , parameter           :: root_chord        = 0.35_dp                                                                         ! of the fourth wing
  real(dp)                 , parameter           :: tip_ratio         = 0.4_dp                                                                          ! of the chord of the root
  real(dp)                 , parameter           :: speed             = 150.0_dp                                                                        ! of the airplane, in m/s
  real(dp)                 , parameter           :: air_density       = 0.9_dp                                                                          ! in kg/m**3
  real(dp)                 , parameter           :: gravity           = 9.81_dp                                                                         ! in m/s**2
  real(dp)                 , parameter           :: payload           = 50000.0_dp * gravity                                                            ! with the engines, in N
  real(dp)                 , parameter           :: unit_span         = 17.0_dp                                                                         ! the half span 1, in m
  real(dp)                 , parameter           :: thickness         = 0.2_dp                                                                          ! of a section, over its chord
  real(dp)                 , parameter           :: largest_stress    = 350.0e6_dp / 3.75_dp                                                            ! allowed, in Pa
  real(dp)                 , parameter           :: friction          = 0.003_dp                                                                        ! the coefficient of the skin
  real(dp)                 , parameter           :: skin_density      = 2700.0_dp                                                                       ! in kg/m**3
  real(dp)                 , parameter           :: largest_lift      = 0.6_dp                                                                          ! the lift coefficient
  real(dp)                 , parameter           :: longest           = 1.06_dp                                                                         ! the half span of the airplane
  real(dp)                 , parameter           :: taper             = 0.24_dp                                                                         ! its chord at the tip, over that of the root
  real(dp)                 , parameter           :: unit_force        = air_density * (speed * unit_span) ** 2                                          ! in N
  real(dp)                 , parameter           :: unit_potential    = payload / (2 * quarter_turn * unit_force)                                       ! of the stream 1
  real(dp)                 , parameter           :: friction_factor   = 2 * friction / (quarter_turn * unit_potential ** 2)                             ! of the drag of an area
  real(dp)                 , parameter           :: weight_factor     = 4 * skin_density * gravity * unit_span ** 2 * 1.0e-3_dp / payload               ! of an area, for 1 mm
  real(dp)                 , parameter           :: stress_factor     = 3.248_dp * payload / 2 / (1.0e-3_dp * unit_span * thickness * largest_stress)   ! of the skin, in mm
  type(continuous_manifold)                      :: outwards, around, design
  class(manifold)          , allocatable, target :: beyond, reach, above, turn, disk, wing, mirror, tip, root
  class(field)             , allocatable         :: radius, angle, stream, half_span, lift_multiplier, span_multiplier
  class(field)             , allocatable         :: drag, lift, moment, chord, objective, solution, amount, guess
  class(field)             , allocatable         :: shear, bending, weight, skin, skin_weight, area, longest_multiplier, chord_length
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: item
  real(dp)                                       :: stationary_values(3), reference(3, 4), airplane_values(5), square, bending_ratio

  ! The drag, the multiplier of the lift and that of the span. Those of
  ! the second and the third wing are the closed forms.
  square          = 1 / largest_half_span ** 2
  bending_ratio   = weight_ratio(3) * largest_half_span ** 2
  reference       = 0.0_dp
  reference(:, 1) = [1.0_dp, -2.0_dp, 2.0_dp]
  reference(1, 2) = 3 * square ** 3 - 6 * square ** 2 + 4 * square
  reference(3, 2) = 2 * (3 * square - 2) ** 2 / largest_half_span ** 3
  reference(1, 3) = weight_ratio(3) / (bending_ratio - 2 * bending_ratio ** 2 + 4 * bending_ratio ** 3 / 3)
  reference(2, 3) = -2 * reference(1, 3)
  reference(3, 3) = 2 * largest_half_span * reference(1, 3) ** 2 * (1 - 2 * bending_ratio) ** 2
  reference(1, 4) = 1.013319793_dp
  reference(2, 4) = -4 * 2.564926565_dp

  ! The quarter of the disk, the wing on its edge and the line of the
  ! slit outside the wing
  radius = outwards % coordinate('radius')
  beyond = outwards % slice(outwards % inequality(-radius))
  reach  = beyond % slice(beyond % inequality(radius - 1.0_dp))
  angle  = around % coordinate('angle')
  above  = around % slice(around % inequality(-angle))
  turn   = above % slice(above % inequality(angle - quarter_turn))
  disk   = reach * turn
  wing   = disk % slice(radius - 1.0_dp)
  mirror = disk % slice(angle)

  allocate(disk % basis, source = polynomial(0.0_dp, 1.0_dp, 1, 8, 0))

  ! The unknowns, the drag, and the lift and the moment at a place
  stream          = disk % unknown('stream')
  half_span       = design % unknown('half_span')
  lift_multiplier = design % unknown('lift_multiplier')
  span_multiplier = design % unknown('span_multiplier')
  drag            = integral(2 / quarter_turn * radius * ((stream + radius * stream % derivative(radius)) ** 2 + stream % derivative(angle) ** 2), disk)
  lift            = 2 / quarter_turn * half_span * stream * sine(angle)
  moment          = 8 / quarter_turn * half_span ** 3 * stream * cosine(angle) ** 2 * sine(angle)
  chord           = root_chord * (1.0_dp - (1.0_dp - tip_ratio) * cosine(angle))

  wings: do item = 1, 4

     if (allocated(objective)) deallocate(objective, laws, problem, solution, guess)

     ! The drag, and for a given chord the angles of its sections
     objective = drag

     if (item == 4) call objective % add(integral(4 / quarter_turn ** 2 * stream ** 2 * sine(angle) / chord, wing))

     ! The lift, less the weight of the wing, is 1 in all
     laws = lift_multiplier * wing % residual(lift - weight_ratio(item) * moment - 1.0_dp / quarter_turn)
     call laws % add(mirror % unknown('mirror_multiplier') * mirror % residual(stream))

     ! The span, and the moments of the second wing
     if (item == 1 .or. item == 4) call laws % add(span_multiplier * design % residual(half_span - 1.0_dp))
     if (item == 2 .or. item == 3) call laws % add(span_multiplier * design % inequality(half_span - largest_half_span))
     if (item == 2) call laws % add(design % unknown('moment_multiplier') * wing % residual(moment - 1.0_dp / quarter_turn))

     problem  = objective + laws
     guess    = disk % residual(stream - sine(angle)) + design % residual(half_span - 1.0_dp) + design % residual(lift_multiplier + 2.0_dp)
     solution = problem % unknowns()
     call problem % minimize(solution, guess = guess)

     amount               = drag % value(solution)
     stationary_values(1) = sum(amount % values())
     amount               = lift_multiplier % value(solution)
     stationary_values(2) = sum(amount % values())
     amount               = span_multiplier % value(solution)
     stationary_values(3) = sum(amount % values())
     print '(a, i2, a, f12.9, a, 2f14.9)', ' wing', item, '   drag', stationary_values(1), '   multipliers of the lift and the span', stationary_values(2:)

     if (abs(stationary_values(1) - reference(1, item)) > 1.0e-5_dp) error stop ' FAIL : the drag of a wing'
     if (item /= 2 .and. abs(stationary_values(2) - reference(2, item)) > 1.0e-4_dp) error stop ' FAIL : the multiplier of the lift'
     if (item /= 4 .and. abs(stationary_values(3) - reference(3, item)) > 1.0e-4_dp) error stop ' FAIL : the multiplier of the span'

  end do wings

  print '(a, f12.9)', ' the angle of the fourth wing', -stationary_values(2) / 4
  ! The wing of the airplane: its chord, and what is summed from the tip
  deallocate(objective, laws, problem, solution, guess, chord)

  tip          = wing % slice(angle)
  root         = wing % slice(angle - quarter_turn)
  shear        = wing % unknown('shear')
  bending      = wing % unknown('bending')
  weight       = wing % unknown('weight')
  skin_weight  = design % unknown('skin_weight')
  chord_length = design % unknown('chord_length')
  chord        = chord_length * (1.0_dp - (1.0_dp - taper) * cosine(angle))
  area         = (1 + taper) / 2 * chord_length * half_span
  skin         = 2.0_dp + stress_factor * bending / chord ** 2

  objective = drag
  call objective % add(integral(friction_factor * chord * half_span * sine(angle), wing))

  ! The air, and the sums from the tip, each zero there
  laws = mirror % unknown('mirror_multiplier') * mirror % residual(stream)
  call laws % add(wing % unknown('lambda_shear') * wing % residual(shear % derivative(angle) - lift + weight_factor * skin * chord * half_span * sine(angle)))
  call laws % add(wing % unknown('lambda_bending') * wing % residual(bending % derivative(angle) - shear * half_span * sine(angle)))
  call laws % add(wing % unknown('lambda_weight') * wing % residual(weight % derivative(angle) - weight_factor * skin * chord * half_span * sine(angle)))
  call laws % add(tip % unknown('tip_shear') * tip % residual(shear))
  call laws % add(tip % unknown('tip_bending') * tip % residual(bending))
  call laws % add(tip % unknown('tip_weight') * tip % residual(weight))

  ! The airplane carried, the weight of the skin, and the two bounds
  call laws % add(root % unknown('root_shear') * root % residual(shear - 1.0_dp))
  call laws % add(root % unknown('root_weight') * root % residual(weight - skin_weight))
  call laws % add(design % unknown('longest_multiplier') * design % inequality(half_span - longest))
  call laws % add(design % unknown('lift_bound') * design % inequality(2 * quarter_turn * unit_potential * (1.0_dp + skin_weight) - largest_lift * area))

  problem = objective + laws
  guess    = disk % residual(stream - 1.1_dp * sine(angle)) + design % residual(half_span - 1.0_dp) + design % residual(chord_length - 0.35_dp) &
       & + wing % residual(bending - 0.42_dp * (1.0_dp - cosine(angle)) ** 2) + wing % residual(shear - angle / quarter_turn)
  solution = problem % unknowns()
  call problem % minimize(solution, guess = guess)

  ! The drag, the half span, the chord, the weight of the skin, and the
  ! rate of the drag with the bound of the span
  longest_multiplier = design % unknown('longest_multiplier')
  amount             = objective % value(solution)
  airplane_values(1) = sum(amount % values())
  amount             = half_span % value(solution)
  airplane_values(2) = sum(amount % values())
  amount             = chord_length % value(solution)
  airplane_values(3) = sum(amount % values())
  amount             = skin_weight % value(solution)
  airplane_values(4) = sum(amount % values())
  amount             = longest_multiplier % value(solution)
  airplane_values(5) = sum(amount % values())
  print '(a, 5f13.9)', ' wing 5   drag, half span, chord, weight of the skin, rate', airplane_values
  print '(a, f9.1, a)', ' its drag', airplane_values(1) * quarter_turn * unit_potential ** 2 * unit_force, ' N'

  if (any(abs(airplane_values - [2.005692554_dp, 1.06_dp, 0.241119566_dp, 0.134397124_dp, 1.29686_dp]) > 1.0e-5_dp)) error stop ' FAIL : the wing of the airplane'

  print '(a)', ' PASS : the lift along a wing by the contract'

end program lifting_wing
