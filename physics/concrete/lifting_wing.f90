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
! wing of half span 1 with the least drag for its lift. Four wings are
! asked of the one statement:
!
!      1  half span 1;
!      2  half span at most 1.15, with the moments that bend the wing,
!         summed along it, as large as those of the first;
!      3  half span at most 1.15, where the wing carries its own weight
!         too, which is 0.2 times that sum of the moments;
!      4  half span 1, with a given chord, which falls to 0.4 of its
!         root at the tip, and no twist.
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

  real(dp)                 , parameter           :: quarter_turn      = acos(-1.0_dp) / 2                  ! the angle of the quarter of the disk
  real(dp)                 , parameter           :: largest_half_span = 1.15_dp                            ! of the second and the third wing
  real(dp)                 , parameter           :: weight_share(4)   = [0.0_dp, 0.0_dp, 0.2_dp, 0.0_dp]   ! of the sum of the moments, for each wing
  real(dp)                 , parameter           :: root_chord        = 0.35_dp                            ! of the fourth wing
  real(dp)                 , parameter           :: tip_share         = 0.4_dp                             ! of the chord of the root
  type(continuous_manifold)                      :: outwards, around, design
  class(manifold)          , allocatable, target :: beyond, reach, above, turn, disk, wing, mirror
  class(field)             , allocatable         :: radius, angle, stream, half_span, lift_multiplier, span_multiplier
  class(field)             , allocatable         :: drag, lift, moment, chord, objective, solution, amount, guess
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: item
  real(dp)                                       :: found(3), reference(3, 4), square, share

  ! The drag, the multiplier of the lift and that of the span. Those of
  ! the second and the third wing are the closed forms.
  square          = 1 / largest_half_span ** 2
  share           = weight_share(3) * largest_half_span ** 2
  reference       = 0.0_dp
  reference(:, 1) = [1.0_dp, -2.0_dp, 2.0_dp]
  reference(1, 2) = 3 * square ** 3 - 6 * square ** 2 + 4 * square
  reference(3, 2) = 2 * (3 * square - 2) ** 2 / largest_half_span ** 3
  reference(1, 3) = weight_share(3) / (share - 2 * share ** 2 + 4 * share ** 3 / 3)
  reference(2, 3) = -2 * reference(1, 3)
  reference(3, 3) = 2 * largest_half_span * reference(1, 3) ** 2 * (1 - 2 * share) ** 2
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
  chord           = root_chord * (1.0_dp - (1.0_dp - tip_share) * cosine(angle))

  wings: do item = 1, 4

     if (allocated(objective)) deallocate(objective, laws, problem, solution, guess)

     ! The drag, and for a given chord the angles of its sections
     objective = drag

     if (item == 4) call objective % add(integral(4 / quarter_turn ** 2 * stream ** 2 * sine(angle) / chord, wing))

     ! The lift, less the weight of the wing, is 1 in all
     laws = lift_multiplier * wing % residual(lift - weight_share(item) * moment - 1.0_dp / quarter_turn)
     call laws % add(mirror % unknown('mirror_multiplier') * mirror % residual(stream))

     ! The span, and the moments of the second wing
     if (item == 1 .or. item == 4) call laws % add(span_multiplier * design % residual(half_span - 1.0_dp))
     if (item == 2 .or. item == 3) call laws % add(span_multiplier * design % inequality(half_span - largest_half_span))
     if (item == 2) call laws % add(design % unknown('moment_multiplier') * wing % residual(moment - 1.0_dp / quarter_turn))

     problem  = objective + laws
     guess    = disk % residual(stream - sine(angle)) + design % residual(half_span - 1.0_dp) + design % residual(lift_multiplier + 2.0_dp)
     solution = problem % unknowns()
     call problem % minimize(solution, guess = guess)

     amount   = drag % value(solution)
     found(1) = sum(amount % values())
     amount   = lift_multiplier % value(solution)
     found(2) = sum(amount % values())
     amount   = span_multiplier % value(solution)
     found(3) = sum(amount % values())
     print '(a, i2, a, f12.9, a, 2f14.9)', ' wing', item, '   drag', found(1), '   multipliers of the lift and the span', found(2:)

     if (abs(found(1) - reference(1, item)) > 1.0e-5_dp) error stop ' FAIL : the drag of a wing'
     if (item /= 2 .and. abs(found(2) - reference(2, item)) > 1.0e-4_dp) error stop ' FAIL : the multiplier of the lift'
     if (item /= 4 .and. abs(found(3) - reference(3, item)) > 1.0e-4_dp) error stop ' FAIL : the multiplier of the span'

  end do wings

  print '(a, f12.9)', ' the angle of the fourth wing', -found(2) / 4
  print '(a)', ' PASS : the lift along a wing by the contract'

end program lifting_wing
