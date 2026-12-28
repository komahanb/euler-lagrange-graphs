!=====================================================================!
! The shape of an airplane by the numbers of its parts: a fuselage, and
! a wing that ends on its skin. The station s goes from 0 at the nose to
! 1 at the end, and the skin of the fuselage is a circle there, whose
! axis rises toward the end:
!
!      side ** 2 + (height - rise s ** 6) ** 2 = radius ** 2 profile,
!      profile = (1 - (1 - s) ** 12) (1 - s ** 8) ** 3.
!
! A point of the wing is at the distance d along the span, at the angle
! a around the section, and at the part f of its half thickness, from
! -1 below to 1 above:
!
!      station length = front + sweep d + c sin(a) ** 2,
!      height = level + dihedral d + f c thickness sin(a) cos(a) ** 3,
!      c = chord (1 - (1 - taper) d / span).
!
! The joint is the unknown distance d at which the line of a and f comes
! out of the fuselage. Its law is that of the skin of the fuselage, and
! the volume of the airplane is that of the fuselage and of the part of
! the wing beyond the joint. The wing closes at its tip by the root of
! 1 - (d / span) ** 8, which is 1 to 1e-8 at the joint and is left out
! there.
!
! Two questions are asked of the one statement:
!
!      the volume and its derivatives by the eleven numbers, each fixed
!          by a law, whose multiplier is minus the derivative;
!      the length and the radius of the fuselage with the least skin,
!          for the same volume, with the radius at most 2.2 m.
!
! In the second the volume is an integral of numbers and states, so its
! multiplier is an unknown of the objective. The skin is that of the
! whole fuselage, with the part that the wing covers.
!
! The numbers are those of the plain airplane of the first library. The
! reference is a separate computation, which finds the joint at each
! point and takes differences for the derivatives. Newton found the
! second shape from the multiplier -1, and from -0.5 it did not.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program airplane_shape

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn                = acos(-1.0_dp)                                                                                                                    ! pi
  real(dp)                 , parameter           :: widest                   = 2.2_dp                                                                                                                           ! the radius of the fuselage, in m
  integer                  , parameter           :: num_numbers              = 11                                                                                                                               ! of the shape
  character(len=9)         , parameter           :: names(num_numbers)       = [character(len=9) :: 'length', 'radius', 'rise', 'front', 'level', 'span', 'chord', 'taper', 'sweep', 'dihedral', 'thickness']   ! of the numbers
  real(dp)                 , parameter           :: given_shape(num_numbers) = [36.0_dp, 2.0_dp, 1.1_dp, 11.4_dp, -1.0_dp, 17.0_dp, 7.2_dp, 0.24_dp, 0.52_dp, 0.09_dp, 0.2_dp]                                  ! in m and radians
  type(continuous_manifold)                      :: along, across, design
  class(manifold)          , allocatable, target :: beyond, reach, above, turn, square
  class(field)             , allocatable         :: x, y, length, radius, rise, front, level, span, chord, taper, sweep, dihedral, thickness
  class(field)             , allocatable         :: stretch, station, opening, closing, profile, profile_slope, angle, part, joint, local_chord, joint_station, joint_height
  class(field)             , allocatable         :: volume, skin, measure, solution, former, amount, guess, number
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: item
  real(dp)                                       :: found(num_numbers), whole_volume, reference(num_numbers)

  ! The square whose two coordinates cover each part of the airplane
  x      = along % coordinate('x')
  beyond = along % slice(along % inequality(-x))
  reach  = beyond % slice(beyond % inequality(x - 1.0_dp))
  y      = across % coordinate('y')
  above  = across % slice(across % inequality(-y))
  turn   = above % slice(above % inequality(y - 1.0_dp))
  square = reach * turn

  allocate(square % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0))

  ! The unknowns: the eleven numbers and the joint
  length    = design % unknown('length')
  radius    = design % unknown('radius')
  rise      = design % unknown('rise')
  front     = design % unknown('front')
  level     = design % unknown('level')
  span      = design % unknown('span')
  chord     = design % unknown('chord')
  taper     = design % unknown('taper')
  sweep     = design % unknown('sweep')
  dihedral  = design % unknown('dihedral')
  thickness = design % unknown('thickness')
  joint     = square % unknown('joint')

  ! The fuselage. Its stations are closer at the nose and at the end,
  ! where the radius falls to zero as a power below 2 of the distance.
  angle         = half_turn / 2 * x
  station       = cosine(angle) ** 2
  stretch       = half_turn * sine(angle) * cosine(angle)
  closing       = sine(angle) ** 2 * (1.0_dp + station) * (1.0_dp + station ** 2) * (1.0_dp + station ** 4)
  opening       = station * (1.0_dp + sine(angle) ** 2) * (1.0_dp + sine(angle) ** 4) * (1.0_dp + sine(angle) ** 8 + sine(angle) ** 16)
  profile       = opening * closing ** 3
  profile_slope = 12.0_dp * sine(angle) ** 22 * closing ** 3 - 24.0_dp * opening * closing ** 2 * station ** 7

  ! The skin of the fuselage: twice the half from below to above
  angle = half_turn * (y - 0.5_dp)
  skin  = 2 * half_turn * stretch * radius * root(length ** 2 * profile + (radius * profile_slope / 2.0_dp + 6.0_dp * rise * station ** 5 * root(profile) * sine(angle)) ** 2)

  ! The line of the wing at the joint
  angle         = half_turn / 2 * x
  part          = 2.0_dp * y - 1.0_dp
  local_chord   = chord * (1.0_dp - (1.0_dp - taper) * joint / span)
  joint_station = (front + sweep * joint + local_chord * sine(angle) ** 2) / length
  joint_height  = level + dihedral * joint + part * local_chord * thickness * sine(angle) * cosine(angle) ** 3

  ! The volume of the fuselage, and of the two sides of the wing less
  ! what is inside the fuselage
  measure = 2 * half_turn * chord ** 2 * thickness * sine(angle) ** 2 * cosine(angle) ** 4
  volume  = half_turn * stretch * length * radius ** 2 * profile &
       & + half_turn / 4 * chord ** 2 * thickness * span * stretch * (1.0_dp - (1.0_dp - taper) * station) ** 2 * root(closing) &
       & - 2.0_dp * measure * (joint - (1.0_dp - taper) / span * joint ** 2 + ((1.0_dp - taper) / span) ** 2 * joint ** 3 / 3.0_dp)

  laws = square % unknown('lambda') * square % residual(joint ** 2 + (joint_height - rise * joint_station ** 6) ** 2 &
       & - radius ** 2 * (1.0_dp - (1.0_dp - joint_station) ** 12) * (1.0_dp - joint_station ** 8) ** 3)
  guess = square % residual(joint - 1.7_dp)

  ! The derivatives of the volume, all numbers fixed
  problem = integral(volume, square) + laws

  pins: do item = 1, num_numbers

     number = design % unknown(trim(names(item)))
     call guess % add(design % residual(number - given_shape(item)))
     call problem % add(design % unknown('kappa_' // trim(names(item))) * design % residual(number - given_shape(item)))
     deallocate(number)

  end do pins

  former = problem % unknowns()
  call problem % minimize(former, guess = guess)

  number       = integral(volume, square)
  amount       = number % value(former)
  whole_volume = sum(amount % values())
  deallocate(number)
  print '(a, f16.9)', ' the volume', whole_volume

  derivatives: do item = 1, num_numbers

     number      = design % unknown('kappa_' // trim(names(item)))
     amount      = number % value(former)
     found(item) = -sum(amount % values())
     deallocate(number)
     print '(a, f16.9)', '   its derivative by the ' // names(item), found(item)

  end do derivatives

  reference = [9.12046183_dp, 320.47626754_dp, 0.01938403_dp, 0.01136897_dp, -3.50161880_dp, 3.40254712_dp, 12.67678568_dp, 61.61011309_dp, 0.02022440_dp, -6.14829074_dp, 228.65158487_dp]

  if (abs(whole_volume / 374.0192888_dp - 1) > 1.0e-5_dp .or. any(abs(found / reference - 1) > 1.0e-4_dp)) error stop ' FAIL : the volume of the airplane'

  ! The least skin with that volume, the first two numbers free
  deallocate(problem)
  number  = integral(skin + design % unknown('volume_multiplier') * (volume - whole_volume), square)
  problem = number + laws
  deallocate(number)
  call problem % add(design % unknown('radius_multiplier') * design % inequality(radius - widest))

  other_pins: do item = 3, num_numbers

     number = design % unknown(trim(names(item)))
     call problem % add(design % unknown('kappa_' // trim(names(item))) * design % residual(number - given_shape(item)))
     deallocate(number)

  end do other_pins

  call guess % add(design % residual(design % unknown('volume_multiplier') + 1.0_dp))

  solution = problem % unknowns()
  call problem % minimize(solution, guess = guess)

  number   = integral(skin, square)
  amount   = number % value(former)
  found(1) = sum(amount % values())
  amount   = number % value(solution)
  found(2) = sum(amount % values())
  amount   = length % value(solution)
  found(3) = sum(amount % values())
  amount   = radius % value(solution)
  found(4) = sum(amount % values())
  print '(a, 2f15.8, a, 2f14.9)', ' the skin of the fuselage, given and least', found(1:2), '   length and radius', found(3:4)

  if (any(abs(found(:4) / [370.37389209_dp, 340.11197430_dp, 29.88290654_dp, 2.2_dp] - 1) > 1.0e-5_dp)) error stop ' FAIL : the least skin of the fuselage'

  print '(a)', ' PASS : the shape of an airplane by the contract'

end program airplane_shape
