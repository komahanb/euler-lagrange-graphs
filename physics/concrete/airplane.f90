!=====================================================================!
! An airplane: its shape, its steady flight and its least drag, by the
! numbers of its parts. These are two round bodies, the fuselage and the
! engine, and four surfaces, the wing, the tail, the fin and the pylon
! that carries the engine. The station s goes from 0 at the nose of a
! body to 1 at its end, and its skin is a circle there, whose axis may
! rise toward the end:
!
!      sideways ** 2 + (height - rise s ** 6) ** 2 = radius ** 2 e,
!      e = (1 - (1 - s) ** p) (1 - s ** q) ** 3,
!      p = 12 and q = 8 for the fuselage, 24 and 5 for the engine.
!
! A point of a surface is at the distance d along the span, at the angle
! a around the section, and at the part f of its half thickness, from -1
! on one face to 1 on the other. The wing has its span sideways:
!
!      axial = front + sweep d + c sin(a) ** 2,
!      sideways = root + d,
!      height = level + dihedral d + f c thickness sin(a) cos(a) ** 3,
!      c = chord (1 - (1 - taper) d / span).
!
! The fin and the pylon have their span upward, so there the last two
! change places.
!
! The wing of a blended airplane contains the body and has no joint of
! its own. Its section is a part b = exp(-d ** 2 / width ** 2) of the
! body's and a part 1 - b of the wing's, and the distance d in the sweep
! and the dihedral is replaced by root(d ** 2 + width ** 2) - width, so
! the shape is smooth in the middle of the airplane.
!
! At a joint a surface meets the skin of its host. There are five: the
! wing, the tail and the fin start on the fuselage, and the pylon starts
! on the engine and ends below the wing. The joint is the unknown
! distance d at which the line of a and f crosses the skin of the host,
! and its law is that of the skin. The volume of the airplane is that of
! the bodies and of the part of each surface outside its hosts. A
! surface closes at its tip by the root of 1 - (d / span) ** 8. This is
! 1 to 1e-6 where a surface starts, and is left out there. The pylon has
! no tip outside its hosts, so it does not close. In the first library
! it does, and is thinner where it meets the wing.
!
! The skin of a host is a law that is negative inside the host. A joint
! is there only while the end of the surface is inside, so its depth is
! minus this law, at the two edges of the section and on its two faces
! where it is thickest.
!
! The skin is that of the bodies, and of each surface from the edge of
! its joint, less the part of each host that a joint covers. The edge is
! one more unknown distance, at each angle a. An element of the covered
! skin is the element of the section of the surface, times the gradient
! of the law of the host over its slope along the span.
!
! Two questions are asked of the shape:
!
!      the volume, the skin and their derivatives by the 48 numbers,
!          each fixed by a law, whose multiplier is minus the
!          derivative;
!      the length and the radius of the fuselage with the least skin of
!          the airplane, for the same volume, with each joint at least
!          half as deep as the given one, as in the first library.
!
! In the second the volume is an integral of numbers and states, so its
! multiplier is an unknown of the objective. A shorter and wider
! fuselage has less skin, and what stops it is the rear edge of the
! tail, which has to stay inside. From the given airplane Newton left
! the shapes that have a joint, so a first stage states this one bound
! as a law, and the second states all twenty as inequalities.
!
! Some numbers are fixed by the symmetry of the airplane, such as the
! place of the fuselage to the side. Their derivatives are those of one
! side counted twice, and say nothing of an airplane.
!
! The numbers are those of the plain airplane of the first library. The
! first question is then asked of four others: one with a long wing, one
! swept far back, one with a wide fuselage, and the blended one, whose
! three joints are those of the fin and the pylon with the wing, and of
! the pylon with the engine. For these the volume is compared, its
! growth when all numbers grow in proportion, and the skin. The blended
! one has four cells each way in place of two, since on two its volume
! is off by 2 parts in 1,000.
!
! In flight, at 150 m/s, the wing, the tail and the fin are lifting
! lines. Forces are divided by the density of the air times the square
! of the speed. At the place cos(q) of its span, from 1 at the starboard
! tip to -1 at the port tip, its circulation is a sum over m, and this
! turns the air down by the angle:
!
!      lift = sum of l_m sin(m q),
!      downwash = sum of m l_m sin(m q) / (4 span sin(q)).
!
! In a symmetric flight the m are odd and one side is computed, twice.
! In the others all m are used and each side is computed. The fin has
! its mirror behind its root, so its m are odd.
!
! The tail is in the wake of the wing, whose downwash there is twice
! that at the wing. The circulation is the one of the angle of each
! section to this air:
!
!      lift = pi chord cosine (angle - downwash).
!
! Here cosine is that of the sweep. The elevator turns the whole tail,
! the ailerons turn the outer wing, one side up and the other down, and
! the rudder adds half its angle to the fin. The l_m are numbers, and so
! the law has one multiplier for each: it is stated times a sum of the
! same sines, summed along the span.
!
! The friction and the weight of the skin are those of the outer skin
! above, whose area and moments are numbers of the same solution, so a
! change of any number of the shape reaches the drag. The skin has one
! thickness.
!
! The forces of the air, of the friction, of the weight and of the
! engines add to zero, and so do their moments. In a symmetric flight
! these are three laws, which fix the angle of attack, the elevator and
! the thrust. In the others they are six, which fix the bank, the
! ailerons and the rudder too. The drag is the part of the thrust along
! the flight.
!
! In a symmetric flight a second set of l_m is the change of the first
! with the angle of attack. It gives the stability: how far the lift of
! such a change acts behind the centre of the mass, over the mean chord.
!
! The wing that bends is a beam of its own skin, held in the middle of
! the airplane, with its axis at 3/8 of the chord. The shear, the moment
! and the torque are summed from the tip, and from them the angles from
! the middle:
!
!      moment = bending stiffness tilt',
!      torque = twisting stiffness twist'.
!
! The lift is ahead of the axis and turns the sections up. A wing that
! runs aft turns them down where it bends up. Both change the lift that
! bends it, and all is found at once. The load is that on the wing
! before it bends, and the deflections are small.
!
! The stress of the skin is that of the bending where a section is
! highest, with the torsion. In a wing of one thickness it is largest in
! the middle of the airplane, as the separate computation finds, so it
! is bounded there. In the blended wing it is largest halfway along the
! span. The mean of its eighth power is bounded there, which is less
! than the largest, so the largest is printed beside it.
!
! The blended airplane has no tail, so its outer wing is the elevator
! too. Its two fins lean outward and carry a part of the lift, and its
! payload is in the body of the wing. The chord falls fast beside that
! body, so 12 sines are taken in place of 6. It is not stable: the lift
! of a change of the attack acts ahead of the centre of the mass, by
! 0.05 of the mean chord.
!
! The least drag of the blended airplane is asked by ten numbers: the
! span, the sweep, the chord, the taper and the thickness of its wing,
! the length, the width and the depth of the body in it, the thickness
! of the skin, and the place of the payload. The fins, the pylons and
! the engines follow the wing: each keeps its part of the chord and of
! the height of the skin where it starts. The stability is at least
! 0.05, the volume no less than the given one, each joint at least half
! as deep, the stress and the lift coefficient at most those allowed,
! and each number has the bounds of the first library.
!
! The least drag is 52.30 kN, in place of 59.79 kN. Eight bounds are
! reached: those of the chord, the taper, the two thicknesses of the
! wing, the skin, the stability, the volume, and the rear edge of the
! pylon in the engine. The span and the sweep are inside their bounds,
! and the drag changes little by them: at 28.5 m and a sweep of 0.8 it
! is 0.1 per cent more. The largest stress is 0.98 of the one allowed.
!
! Eleven questions are asked of the flight:
!
!      1  the drag, and its derivatives by the 48 numbers of the shape
!         and by the thickness of the skin;
!      2  the same, by six of them, with the air 5 degrees from the
!         side;
!      3  the same with the port engine alone;
!      4  the span of the fin at which the port engine alone needs a
!         rudder of 0.05 radians;
!      5  the place of the wing, with its engines and pylons, and the
!         span of the tail of the least drag, with a stability of at
!         least 0.2;
!      6  the first, with the wing that bends;
!      7  the same in a steady turn, where the lift is 2.5 times the
!         weight and the airplane is banked by arccos(1 / 2.5);
!      8  the second, with the wing that bends;
!      9  the span of such a wing and the thickness of the skin of the
!         least drag, with at most the stress allowed;
!     10  the drag of the blended airplane with a wing that bends, and
!         its derivatives by six numbers;
!     11  the shape of this airplane with the least drag.
!
! In the turn the airplane is alike on both sides, so it is computed as
! a straight flight with a larger weight; the curve of its path is left
! out. The drag is 2.6 times that of the sixth flight. The stress is 3
! times the one allowed: the skin of 6 mm is too thin for this turn.
!
! Where the air is from the side, each half of the wing is a beam of its
! own. With the air 5 degrees from port the tip to starboard goes up by
! 0.497 m, the other by 0.467 m.
!
! After the first only some numbers are unknowns and the others are
! given, for the time. Newton takes four steps from the first guess of
! each. For the numbers that are free it starts near their answers,
! first with the bound as a law: from 18 m in place of 19 m the ninth
! took 44 steps. The eleventh first has all ten numbers fixed, then the
! span and the sweep, with the eight bounds as laws, and then none. From
! 28.5 m and a sweep of 0.8 it ends at the same shape, after 23 steps in
! place of 4.
!
! The first library asks for a stability of 0.05. With 0.2 the tail is
! still shorter than its chord. A lifting line is a rough model of so
! short a surface, and nothing here limits the angle of the elevator, so
! the fifth result is that of this statement and not yet a tail to
! build.
!
! The reference of the shape is a separate computation. It finds the
! joint at each point, cuts the skin into small triangles, and takes
! differences for the derivatives. The basis here is coarse, for its
! time. The length and the radius of the engine, with its blunt nose,
! are off by 7 parts in 10,000 in the volume. In the skin the largest
! error for its size is that of the thickness of the wing, 6.0 in place
! of 4.9 m2, since the skin turns fast at the front edge. On a basis of
! degree 6 it is 4.92.
!
! That of the flight takes the skin of these triangles, 50 sines whose
! law holds at as many places, and for the wing that bends the load on
! 8000 parts of the span. With the few sines here the drag, the attack,
! the thrust and the shapes are within 0.2 per cent of it, the other
! angles within 6e-4 radians times the load factor, and each derivative
! within 1.2 per cent of the largest one of its part. It searches the
! eleventh shape by itself, by quadratic programs from the given
! airplane, and ends within 1 mm of the span here and within 1 N of the
! drag.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program airplane

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, exponential => exp, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp), parameter :: half_turn = acos(-1.0_dp)   ! pi
  integer             :: item

  ! The five airplanes
  integer         , parameter :: num_airplanes                   = 5                                                                                     ! of the first library
  character(len=7), parameter :: airplanes(num_airplanes)        = [character(len=7) :: 'plain', 'long', 'swept', 'wide', 'blended']                     ! their names
  real(dp)        , parameter :: volume_reference(num_airplanes) = [412.1280045_dp, 211.3850657_dp, 296.1103107_dp, 727.5683056_dp, 1356.6988118_dp]     ! in m3, by the separate computation
  real(dp)        , parameter :: skin_reference(num_airplanes)   = [793.8794144_dp, 713.9276523_dp, 788.6149436_dp, 1020.7649756_dp, 1787.2760112_dp]    ! in m2, outside the joints
  real(dp)        , parameter :: growth_reference(num_airplanes) = [1314.9661676_dp, 708.2770989_dp, 991.3999537_dp, 2294.8616416_dp, 5471.6639786_dp]   ! of the volume with all numbers in proportion
  integer                     :: given_airplane                  = 1                                                                                     ! the one that is stated
  logical                     :: is_blended                      = .false.                                                                               ! whether its wing contains the body

  ! The body in the middle of a blended wing
  character(len=11), parameter :: middle_numbers(4) = [character(len=11) :: 'wing_length', 'wing_width', 'wing_depth', 'wing_ahead']   ! the names of its numbers
  real(dp)         , parameter :: given_middle(4)   = [36.0_dp, 6.0_dp, 0.26_dp, 12.0_dp]                                              ! its chord and width in m, its thickness, and how far it is ahead of the wing in m

  ! The two round bodies
  integer         , parameter :: num_bodies                    = 2                                                                                                                                ! the fuselage and the engine
  character(len=8), parameter :: bodies(num_bodies)            = [character(len=8) :: 'fuselage', 'engine']                                                                                       ! their names
  character(len=9), parameter :: body_numbers(6)               = [character(len=9) :: 'front', 'side', 'height', 'length', 'radius', 'rise']                                                      ! the names of their numbers
  integer                     :: nose_power(num_bodies)        = [12, 24]                                                                                                                         ! the power of the profile at the nose
  integer                     :: end_power(num_bodies)         = [8, 5]                                                                                                                           ! and at the end
  real(dp)        , parameter :: body_multiplicity(num_bodies) = [1.0_dp, 2.0_dp]                                                                                                                 ! two, one on each side, or one
  real(dp)        , parameter :: plain_bodies(6, num_bodies)   = reshape([0.0_dp, 0.0_dp, 0.0_dp, 36.0_dp, 2.0_dp, 1.1_dp, 11.2_dp, 5.9_dp, -2.3_dp, 4.8_dp, 1.15_dp, 0.0_dp], [6, num_bodies])   ! in m
  logical                     :: has_body(num_bodies)          = .true.                                                                                                                           ! whether the airplane has each
  real(dp)                    :: given_bodies(6, num_bodies)   = plain_bodies                                                                                                                     ! of the airplane that is stated

  ! The four surfaces
  integer         , parameter :: num_surfaces                       = 4                                                                                                                                                                                                                                                                                                                                               ! the wing, the tail, the fin and the pylon
  character(len=8), parameter :: surfaces(num_surfaces)             = [character(len=8) :: 'wing', 'tail', 'fin', 'pylon']                                                                                                                                                                                                                                                                                            ! their names
  character(len=9), parameter :: surface_numbers(9)                 = [character(len=9) :: 'front', 'root', 'level', 'span', 'chord', 'taper', 'sweep', 'dihedral', 'thickness']                                                                                                                                                                                                                                      ! the names of their numbers
  logical         , parameter :: is_upright(num_surfaces)           = [.false., .false., .true., .true.]                                                                                                                                                                                                                                                                                                              ! whether the span goes up
  real(dp)                    :: surface_multiplicity(num_surfaces) = [2.0_dp, 2.0_dp, 1.0_dp, 2.0_dp]                                                                                                                                                                                                                                                                                                                ! two, one on each side, or one
  real(dp)        , parameter :: plain_surfaces(9, num_surfaces)    = reshape([11.4_dp, 0.0_dp, -1.0_dp, 17.0_dp, 7.2_dp, 0.24_dp, 0.52_dp, 0.09_dp, 0.2_dp, 30.2_dp, 0.0_dp, 0.8_dp, 6.2_dp, 4.0_dp, 0.35_dp, 0.62_dp, 0.1_dp, 0.17_dp, 27.6_dp, 0.7_dp, 0.0_dp, 7.0_dp, 6.0_dp, 0.35_dp, 0.8_dp, 0.0_dp, 0.17_dp, 11.6_dp, -2.1_dp, 5.9_dp, 1.63_dp, 3.4_dp, 1.0_dp, 2.0_dp, 0.0_dp, 0.13_dp], [9, num_surfaces])   ! in m and radians
  logical                     :: has_surface(num_surfaces)          = .true.                                                                                                                                                                                                                                                                                                                                          ! whether the airplane has each
  real(dp)                    :: given_surfaces(9, num_surfaces)    = plain_surfaces                                                                                                                                                                                                                                                                                                                                  ! of the airplane that is stated

  ! The five joints
  integer         , parameter :: most_joints                               = 5                                                                                                                                                                                                                                                   ! of a surface with a host
  integer                     :: num_joints                                = most_joints                                                                                                                                                                                                                                         ! of the airplane that is stated
  integer                     :: joint_surface(most_joints)                = [(min(item, num_surfaces), item = 1, most_joints)]                                                                                                                                                                                                  ! the surface of each, the pylon twice
  character(len=8)            :: joint_host(most_joints)                   = [character(len=8) :: 'fuselage', 'fuselage', 'fuselage', 'engine', 'wing']                                                                                                                                                                          ! and its host
  logical                     :: is_end(most_joints)                       = [.false., .false., .false., .false., .true.]                                                                                                                                                                                                        ! whether the surface ends there
  real(dp)        , parameter :: near_distance(most_joints, num_airplanes) = reshape([1.7_dp, 0.6_dp, 0.7_dp, 0.6_dp, 1.45_dp, 1.2_dp, 0.5_dp, 0.5_dp, 0.5_dp, 1.35_dp, 1.1_dp, 0.5_dp, 0.6_dp, 0.6_dp, 1.0_dp, 1.9_dp, 0.7_dp, 0.7_dp, 0.6_dp, 1.1_dp, 0.4_dp, 0.5_dp, 1.5_dp, 0.0_dp, 0.0_dp], [most_joints, num_airplanes])   ! of the joint along the span, in m
  real(dp)        , parameter :: corner_angles(4)                          = [0.0_dp, 0.5_dp, 1.0_dp / 6.0_dp, -1.0_dp / 6.0_dp] * half_turn                                                                                                                                                                                     ! at the two edges and where it is thickest

  ! The derivatives of the volume and of the skin, by the separate
  ! computation
  real(dp)                 , parameter           :: volume_body_reference(6, num_bodies)      = reshape([-0.5268103_dp, -8.7818032_dp, 1.0164700_dp, 8.6671715_dp, 318.5162547_dp, -0.9848718_dp, -0.2185897_dp, 0.0000000_dp, -0.7431169_dp, 5.4210954_dp, 45.8770057_dp, -0.0635340_dp], [6, num_bodies])                                                                                                                                                                                                                                                                                                                                                    ! in the order of body_numbers
  real(dp)                 , parameter           :: volume_surface_reference(9, num_surfaces) = reshape([0.0793092_dp, 7.0657706_dp, -2.4572029_dp, 3.3956204_dp, 12.6312310_dp, 61.4555284_dp, 0.4212869_dp, 0.0133328_dp, 227.0552835_dp, 0.3283185_dp, 1.5667451_dp, 0.5906019_dp, 1.0051111_dp, 2.4696760_dp, 6.6582991_dp, 0.2735308_dp, 0.5066898_dp, 27.6627413_dp, 0.1871228_dp, 1.8945469_dp, 0.0000000_dp, 1.1297875_dp, 2.0676332_dp, 8.4467484_dp, 0.1735043_dp, 0.0000000_dp, 35.2838058_dp, 0.1506495_dp, -0.3012990_dp, 0.1492875_dp, 0.0000000_dp, 0.5235110_dp, 1.0210259_dp, 0.0535621_dp, 0.1998973_dp, 5.5893072_dp], [9, num_surfaces])   ! in the order of surface_numbers
  real(dp)                 , parameter           :: drag_body_reference(6, num_bodies)        = reshape([0.2577159_dp, -1.4879204_dp, -0.0948431_dp, 0.4087056_dp, 5.2203958_dp, -0.2374209_dp, -0.0607547_dp, 0.0_dp, -0.3081953_dp, 0.3098412_dp, 1.9085321_dp, -0.0402242_dp], [6, num_bodies])                                                                                                                                                                                                                                                                                                                                                             ! in kN and the units of each number
  real(dp)                 , parameter           :: drag_surface_reference(9, num_surfaces)   = reshape([-0.4438285_dp, 0.9235461_dp, 0.0409201_dp, -0.6570817_dp, 1.1243241_dp, 6.2949559_dp, -2.9380914_dp, 3.2083032_dp, 0.1778073_dp, 0.1067278_dp, 0.5015911_dp, 0.1488442_dp, 0.3777354_dp, 0.5670833_dp, 1.9191272_dp, 0.1036992_dp, 0.3984196_dp, 0.0923023_dp, 0.0495774_dp, 0.3944332_dp, 0.0_dp, 0.3157783_dp, 0.3061493_dp, 1.6278268_dp, 0.0946479_dp, 0.0_dp, 0.0520189_dp, 0.0905748_dp, -0.1811584_dp, 0.0627833_dp, 0.0_dp, 0.1445989_dp, 0.2335022_dp, 0.0495017_dp, 0.0805003_dp, -0.3264883_dp], [9, num_surfaces])                        ! in the order of surface_numbers
  real(dp)                 , parameter           :: skin_body_reference(6, num_bodies)        = reshape([-4.190065_dp, -40.901174_dp, -3.069567_dp, 6.395200_dp, 146.523219_dp, -6.295965_dp, -3.082117_dp, 0.000000_dp, -8.027646_dp, 8.132767_dp, 54.188839_dp, -1.135587_dp], [6, num_bodies])                                                                                                                                                                                                                                                                                                                                                              ! in the order of body_numbers
  real(dp)                 , parameter           :: skin_surface_reference(9, num_surfaces)   = reshape([0.656275_dp, 25.908416_dp, 1.837572_dp, 18.114449_dp, 33.866332_dp, 245.241339_dp, 7.653408_dp, 76.236309_dp, 4.870881_dp, 2.946503_dp, 13.230449_dp, 3.889471_dp, 11.026875_dp, 14.902085_dp, 50.396840_dp, 3.201033_dp, 9.011194_dp, 2.423451_dp, 1.153372_dp, 10.402230_dp, 0.000000_dp, 8.231553_dp, 7.997398_dp, 42.444260_dp, 1.939593_dp, 0.000000_dp, 1.339853_dp, 2.516030_dp, -5.032060_dp, 1.762309_dp, 0.000000_dp, 4.041808_dp, 6.516459_dp, 1.360402_dp, 2.259621_dp, -9.170963_dp], [9, num_surfaces])                                 ! in the order of surface_numbers
  type(continuous_manifold)                      :: x_line, y_line, design
  class(manifold)          , allocatable, target :: reach, turn, square
  class(field)             , allocatable         :: x, y, volume, skin, solution, former, guess
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: corner
  integer                                        :: stage                                     = 2                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              ! of a question: how many of its first two free numbers are free
  real(dp)                                       :: body_slope(6, num_bodies), surface_slope(9, num_surfaces)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  ! the derivatives of the volume
  real(dp)                                       :: whole_volume, given_skin, given_depth(4, most_joints), stationary_values(3)

  ! The flight. Forces are divided by the density of the air times the
  ! square of the speed
  real(dp)         , parameter           :: quarter_turn                      = half_turn / 2                                                                                                                                                                                                                                                                                                   ! pi / 2
  real(dp)         , parameter           :: pressure                          = 0.9_dp * 150.0_dp ** 2                                                                                                                                                                                                                                                                                          ! the density of the air times the square of the speed, in N / m ** 2
  real(dp)                               :: gravity                           = 0.0_dp                                                                                                                                                                                                                                                                                                          ! the weight of a tonne over the pressure, times the load factor
  real(dp)         , parameter           :: friction                          = 0.003_dp / 2                                                                                                                                                                                                                                                                                                    ! the coefficient of the skin, over the pressure
  real(dp)         , parameter           :: skin_mass                         = 2.7e-3_dp                                                                                                                                                                                                                                                                                                       ! of the unit of area, in t / m ** 2, for each mm of its thickness
  real(dp)         , parameter           :: payload                           = 45.0_dp                                                                                                                                                                                                                                                                                                         ! its mass in t
  real(dp)         , parameter           :: given_place                       = 0.45_dp                                                                                                                                                                                                                                                                                                         ! of the payload, from the nose, over the length of its body
  real(dp)         , parameter           :: most_lift                         = 0.6_dp                                                                                                                                                                                                                                                                                                          ! the largest lift coefficient of the wing
  real(dp)         , parameter           :: engines                           = 5.0_dp                                                                                                                                                                                                                                                                                                          ! the mass of both in t
  real(dp)                               :: least_stability                   = 0.2_dp                                                                                                                                                                                                                                                                                                          ! allowed, over the mean chord
  real(dp)         , parameter           :: given_rudder                      = 0.05_dp                                                                                                                                                                                                                                                                                                         ! in radians, with one engine
  real(dp)         , parameter           :: stiffness                         = 70.0e9_dp / pressure                                                                                                                                                                                                                                                                                            ! the modulus of Young
  real(dp)         , parameter           :: poisson                           = 0.33_dp                                                                                                                                                                                                                                                                                                         ! the ratio of the skin
  real(dp)         , parameter           :: largest_stress                    = 350.0e6_dp / 3.75_dp                                                                                                                                                                                                                                                                                            ! allowed in the skin of the wing, in N / m ** 2
  real(dp)         , parameter           :: torsion_ratio                     = 64 * (1.0_dp + poisson) / (40 * quarter_turn ** 2)                                                                                                                                                                                                                                                              ! the stiffness that bends over that which twists
  character(len=14)                      :: printed_numbers(6)                = [character(len=14) :: 'wing_front', 'tail_front', 'wing_span', 'tail_span', 'fin_span', 'skin_thickness']                                                                                                                                                                                                       ! of the shape, printed for each flight
  character(len=8) , parameter           :: balance(6)                        = ['attack  ', 'elevator', 'thrust  ', 'bank    ', 'aileron ', 'rudder  ']                                                                                                                                                                                                                                        ! the unknowns of the balance
  character(len=13), parameter           :: guess_names(9)                    = [character(len=13) :: 'attack', 'thrust', 'mass', 'mass_aft', 'wing_lift_1', 'skin_area', 'skin_area_aft', 'upward_change', 'wing_change_1']                                                                                                                                                                    ! the unknowns that need a first guess
  real(dp)         , parameter           :: guess_values(9, 2)                = reshape([0.08_dp, 1.6_dp, 62.0_dp, 1017.0_dp, 1.0_dp, 790.0_dp, 14900.0_dp, 380.0_dp, 12.0_dp, 0.025_dp, 3.0_dp, 79.0_dp, 1480.0_dp, 0.8_dp, 1790.0_dp, 37900.0_dp, 1300.0_dp, 27.0_dp], [9, 2])                                                                                                                ! of the plain airplane and of the blended one
  integer          , parameter           :: num_questions                     = 11                                                                                                                                                                                                                                                                                                              ! of the flight
  logical          , parameter           :: is_symmetric(num_questions)       = [.true., .false., .false., .false., .true., .true., .true., .false., .true., .true., .true.]                                                                                                                                                                                                                    ! about the middle
  integer          , parameter           :: flown_airplane(num_questions)     = [(merge(1, num_airplanes, item < 10), item = 1, num_questions)]                                                                                                                                                                                                                                                 ! of the first library, in each question
  logical          , parameter           :: is_port(num_questions)            = [.false., .false., .true., .true., .false., .false., .false., .false., .false., .false., .false.]                                                                                                                                                                                                               ! whether the port engine runs alone
  logical          , parameter           :: is_elastic(num_questions)         = [.false., .false., .false., .false., .false., .true., .true., .true., .true., .true., .true.]                                                                                                                                                                                                                   ! the wing
  real(dp)         , parameter           :: sideslip(num_questions)           = [0.0_dp, quarter_turn / 18, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, quarter_turn / 18, 0.0_dp, 0.0_dp, 0.0_dp]                                                                                                                                                                                                  ! in radians
  real(dp)         , parameter           :: load_factor(num_questions)        = [(merge(2.5_dp, 1.0_dp, item == 7), item = 1, num_questions)]                                                                                                                                                                                                                                                   ! the lift over the weight
  class(manifold)  , allocatable, target :: omega, root_section, tip_section
  class(field)     , allocatable         :: place, sine_place, attack, elevator, thrust, mass, mass_aft, mass_up, forward_change, upward_change, pitching_change
  class(field)     , allocatable         :: flow_aft, flow_up, weight_aft, weight_side, weight_up, skin_aft, skin_up, skin_area, skin_area_aft, skin_area_up, skin_thickness, skin_laws
  class(field)     , allocatable         :: forward, sideways, upward, rolling, pitching, yawing, forward_slope, upward_slope, pitching_slope, circulation_laws
  class(field)     , allocatable         :: drag, density, stability, mean_chord
  character(len=5) , parameter           :: halves(2)                         = [character(len=5) :: '', '_port']                                                                                                                                                                                                                                                                               ! of the airplane, at the end of the names of their unknowns
  integer                                :: num_early_stages                  = 0                                                                                                                                                                                                                                                                                                               ! of a question, before the last one, with fewer numbers free
  integer                                :: num_fixed(0:2)                    = [(2 - item, item = 0, 2)]                                                                                                                                                                                                                                                                                       ! of the numbers that are free in the end, the first ones, in each stage
  integer                                :: question
  integer          , parameter           :: num_shape_numbers                 = 10                                                                                                                                                                                                                                                                                                              ! of the blended airplane, free in the last question
  character(len=17), parameter           :: shape_names(19)                   = [character(len=17) :: 'wing_span', 'wing_sweep', 'wing_chord', 'wing_taper', 'wing_thickness', 'wing_length', 'wing_width', 'wing_depth', 'skin_thickness', 'payload_place', 'fin_front', 'fin_root', 'fin_chord', 'pylon_front', 'pylon_root', 'pylon_span', 'pylon_chord', 'engine_front', 'engine_height']   ! these, and those that follow the wing
  real(dp)         , parameter           :: shape_values(19)                  = [26.8_dp, 0.85_dp, 6.0_dp, 0.33_dp, 0.16_dp, 35.6_dp, 7.6_dp, 0.26_dp, 2.0_dp, 0.36_dp, 21.4_dp, 0.075_dp, 5.36_dp, 25.2_dp, 0.2_dp, 2.22_dp, 4.06_dp, 25.1_dp, 2.72_dp]                                                                                                                                        ! where Newton starts
  real(dp)         , parameter           :: least_values(num_shape_numbers)   = [0.0_dp, 0.7_dp, 6.0_dp, 0.33_dp, 0.08_dp, 0.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.2_dp]                                                                                                                                                                                                                              ! allowed of each, 0 where there is none
  real(dp)         , parameter           :: largest_values(num_shape_numbers) = [31.8_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.16_dp, 0.0_dp, 0.0_dp, 0.26_dp, 0.0_dp, 0.7_dp]                                                                                                                                                                                                                             ! the same
  character(len=17)                      :: free_numbers(19)                  = ''                                                                                                                                                                                                                                                                                                              ! the names of the numbers that are free
  real(dp)                               :: start_values(19)                  = 0.0_dp                                                                                                                                                                                                                                                                                                          ! where Newton starts for each
  real(dp)                               :: given_sections(4, num_surfaces)                                                                                                                                                                                                                                                                                                                     ! of the wing where the fin and the pylon start: front, level, chord and height
  character(len=17)                      :: unknown_numbers(27)               = ''                                                                                                                                                                                                                                                                                                              ! those of the shape that are unknowns, all of them when blank
  real(dp)         , parameter           :: given_thickness                   = 6.0_dp                                                                                                                                                                                                                                                                                                          ! of the skin, in mm
  real(dp)                               :: flight_values(13), flight_reference(13, num_questions), tolerance(13, num_questions), tip_reference(3, 2, 6:num_questions)

  ! The square whose two coordinates cover each part of the airplane
  x      = x_line % coordinate('x')
  reach  = x_line % slice(x_line % inequality(-x) + x_line % inequality(x - 1.0_dp))
  y      = y_line % coordinate('y')
  turn   = y_line % slice(y_line % inequality(-y) + y_line % inequality(y - 1.0_dp))
  square = reach * turn

  allocate(square % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 4, 0))

  ! The span of a surface in flight: the place is 0 at its root and 1 at
  ! its tip
  omega        = reach
  place        = cosine(quarter_turn * x)
  sine_place   = sine(quarter_turn * x)
  root_section = omega % slice(x - 1.0_dp)
  tip_section  = omega % slice(x)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0))

  ! The unknowns that every flight has, with the mass in t
  attack          = design % unknown('attack')
  elevator        = design % unknown('elevator')
  thrust          = design % unknown('thrust')
  mass            = design % unknown('mass')
  mass_aft        = design % unknown('mass_aft')
  mass_up         = design % unknown('mass_up')
  forward_change  = design % unknown('forward_change')
  upward_change   = design % unknown('upward_change')
  pitching_change = design % unknown('pitching_change')
  skin_area       = design % unknown('skin_area')
  skin_area_aft   = design % unknown('skin_area_aft')
  skin_area_up    = design % unknown('skin_area_up')
  skin_thickness  = design % unknown('skin_thickness')
  mean_chord      = design % unknown('mean_chord')

  ! The references of the flights: the drag, the balance, and the
  ! derivatives of the drag or the shape
  flight_reference(:, 1)  = [34.72093042_dp, 0.08543936_dp, -0.03247858_dp, 1.72089118_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.44407283_dp, 0.10672451_dp, -0.65711172_dp, 0.37767258_dp, 0.31579049_dp, 0.75877174_dp]
  flight_reference(:, 2)  = [34.87324889_dp, 0.08611367_dp, -0.03260575_dp, 1.73514359_dp, -0.00597535_dp, 0.04012188_dp, -0.17079953_dp, -0.45668692_dp, 0.10687112_dp, -0.6627062_dp, 0.38528136_dp, 0.31648952_dp, 0.76501495_dp]
  flight_reference(:, 3)  = [34.78827878_dp, 0.08541514_dp, -0.03241744_dp, 1.72422563_dp, -0.02219947_dp, 0.00441678_dp, 0.02971466_dp, -0.44529524_dp, 0.10732155_dp, -0.65999283_dp, 0.37939694_dp, 0.29483208_dp, 0.76266765_dp]
  flight_reference(:, 4)  = [34.18944487_dp, 0.08549202_dp, -0.0349045_dp, 1.69455654_dp, -0.02313941_dp, 0.00348886_dp, 0.05_dp, 11.4_dp, 30.2_dp, 17.0_dp, 6.2_dp, 4.81225302_dp, 6.0_dp]
  flight_reference(:, 5)  = [33.23757356_dp, 0.08888419_dp, -0.07576402_dp, 1.64786678_dp, 0.0_dp, 0.0_dp, 0.0_dp, 12.10815059_dp, 30.2_dp, 17.0_dp, 2.66061336_dp, 7.0_dp, 6.0_dp]
  flight_reference(:, 6)  = [34.93415025_dp, 0.09172414_dp, -0.03365636_dp, 1.73242584_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.56841775_dp, 0.10521394_dp, -0.63339113_dp, 0.36176775_dp, 0.32255505_dp, 0.74035004_dp]
  flight_reference(:, 7)  = [90.0358674_dp, 0.23049304_dp, -0.08232632_dp, 4.566995_dp, 0.0_dp, 0.0_dp, 0.0_dp, -3.7931839_dp, 0.17682168_dp, -6.59866266_dp, 0.47562646_dp, 0.69624766_dp, 4.48299326_dp]
  flight_reference(:, 8)  = [35.08926939_dp, 0.09239669_dp, -0.03375254_dp, 1.74687381_dp, -0.00582622_dp, 0.0410411_dp, -0.17116666_dp, -0.58020707_dp, 0.10531992_dp, -0.63814335_dp, 0.36895298_dp, 0.32327349_dp, 0.74614814_dp]
  flight_reference(:, 9)  = [35.91561372_dp, 0.09040694_dp, -0.0385731_dp, 1.78088355_dp, 0.0_dp, 0.0_dp, 0.0_dp, 11.4_dp, 30.2_dp, 18.99111816_dp, 6.2_dp, 7.0_dp, 8.88934829_dp]
  flight_reference(:, 10) = [59.79283774_dp, 0.02533575_dp, 0.03823047_dp, 2.95368066_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.81708557_dp, 2.06461608_dp, 0.64090765_dp, 2.68657342_dp, 14.19303496_dp, 0.60640683_dp]
  flight_reference(:, 11) = [52.3041531_dp, 0.03380513_dp, -0.002146_dp, 2.58439771_dp, 0.0_dp, 0.0_dp, 0.0_dp, 26.843853_dp, 6.0_dp, 35.619623_dp, 7.638626_dp, 0.26_dp, 2.0_dp]
  tip_reference(:, 1, 6)  = [0.48315572_dp, 0.00406389_dp, 1.22349903_dp]
  tip_reference(:, 1, 7)  = [1.1744449_dp, 0.0098808_dp, 2.9679668_dp]
  tip_reference(:, 1, 8)  = [0.4971247_dp, 0.0041157_dp, 1.2260125_dp]
  tip_reference(:, 2, 8)  = [0.4667998_dp, 0.0039976_dp, 1.2173397_dp]
  tip_reference(:, 1, 9)  = [0.49657572_dp, 0.00344989_dp, 1.0_dp]
  tip_reference(:, 1, 10) = [0.3565513_dp, 0.0024618_dp, 0.5114900_dp]
  tip_reference(:, 1, 11) = [0.7575612_dp, 0.0143562_dp, 0.9823122_dp]

  ! What is allowed of each: of the drag, the attack, the thrust and the
  ! shape a part, of the other angles and of the derivatives a value,
  ! and so of all in the last flight
  tolerance         = 2.0e-3_dp * abs(flight_reference)
  tolerance(3, :)   = 6.0e-4_dp * load_factor
  tolerance(5:7, :) = 6.0e-4_dp
  tolerance(8:, :3) = 1.0e-2_dp
  tolerance(8:, 6)  = 1.0e-2_dp
  tolerance(8:, 7)  = 1.0e-2_dp * maxval(abs(flight_reference(8:, 7)))
  tolerance(8:, 8)  = 1.0e-2_dp
  tolerance(8:, 10) = 1.0e-2_dp * maxval(abs(flight_reference(8:, 10)))
  tolerance(:, 11)  = [2.0e-3_dp, 1.0e-4_dp, 1.0e-4_dp, 1.0e-3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0e-2_dp, 1.0e-6_dp, 1.0e-2_dp, 1.0e-2_dp, 1.0e-6_dp, 1.0e-6_dp]

  call state_airplane()
  call find_derivatives(volume)

  whole_volume = total(integral(volume, square), former)
  given_skin   = total(integral(skin, square), former)
  print '(a, 2f16.9)', ' the volume and the skin', whole_volume, given_skin

  if (abs(whole_volume / volume_reference(1) - 1) > 2.0e-4_dp) error stop ' FAIL : the volume of the airplane'
  if (abs(given_skin / skin_reference(1) - 1) > 2.0e-4_dp) error stop ' FAIL : the skin of the airplane'

  call print_derivatives('volume')

  if (any(abs(body_slope - volume_body_reference) > 1.0e-3_dp * max(1.0_dp, abs(volume_body_reference)))) error stop ' FAIL : the derivatives of the volume by the bodies'
  if (any(abs(surface_slope - volume_surface_reference) > 2.0e-4_dp * max(1.0_dp, abs(volume_surface_reference)))) error stop ' FAIL : the derivatives of the volume by the surfaces'

  ! The derivatives of the skin, from the same solution. Each is held to
  ! 1 per cent of the largest one of its part
  call find_derivatives(skin)
  call print_derivatives('skin')

  if (any(abs(body_slope - skin_body_reference) > 1.0e-2_dp * spread(maxval(abs(skin_body_reference), 1), 1, 6))) error stop ' FAIL : the derivatives of the skin by the bodies'
  if (any(abs(surface_slope - skin_surface_reference) > 1.0e-2_dp * spread(maxval(abs(skin_surface_reference), 1), 1, 9))) error stop ' FAIL : the derivatives of the skin by the surfaces'

  call read_depths()

  ! The least skin with that volume, the length and the radius free. The
  ! first stage puts the rear edge of the tail at half its depth
  free_numbers(2:3) = [character(len=17) :: 'fuselage_length', 'fuselage_radius']

  stages: do stage = 1, 2

     deallocate(problem)
     problem = integral(skin + design % unknown('volume_multiplier') * (volume - whole_volume), square) + laws
     call fix_numbers()

     call bound_depths(2)

     call find_solution()

  end do stages

  free_numbers = ''

  stationary_values(1) = total(integral(skin, square), former)
  stationary_values(2) = total(design % unknown('fuselage_length'), former)
  stationary_values(3) = total(design % unknown('fuselage_radius'), former)
  print '(a, 2f15.8, a, 2f14.9)', ' the skin, given and least', given_skin, stationary_values(1), '   length and radius', stationary_values(2:)

  if (abs(stationary_values(1) / 792.9277441_dp - 1) > 2.0e-4_dp) error stop ' FAIL : the least skin'
  if (any(abs(stationary_values(2:) / [35.5800808_dp, 2.0114998_dp] - 1) > 1.0e-6_dp)) error stop ' FAIL : the fuselage of the least skin'

  ! The given airplane in flight
  flights: do question = 1, count(flown_airplane == 1)

     call ask_question()

     ! The derivatives of the drag by every number of the shape
     derivatives: if (question == 1) then

        call read_derivatives()
        call print_derivatives('drag')

        if (any(abs(body_slope - drag_body_reference) > 1.0e-2_dp * spread(maxval(abs(drag_body_reference), 1), 1, 6))) error stop ' FAIL : the derivatives of the drag by the bodies'
        if (any(abs(surface_slope - drag_surface_reference) > 1.0e-2_dp * spread(maxval(abs(drag_surface_reference), 1), 1, 9))) error stop ' FAIL : the derivatives of the drag by the surfaces'

     end if derivatives

  end do flights

  unknown_numbers = ''
  free_numbers    = ''

  call check_airplanes()

  ! The blended airplane in flight, as given and with the least drag
  call read_depths()
  call read_sections()

  blended_flights: do question = count(flown_airplane == 1) + 1, num_questions
     call ask_question()
  end do blended_flights

  print '(a)', ' PASS : an airplane by the contract'

contains

  !=====================================================================!
  ! The sum over the airplane of a quantity at a solution.
  !=====================================================================!

  impure function total(quantity, place) result(amount)

    class(field), intent(in)  :: quantity
    class(field), intent(in)  :: place
    class(field), allocatable :: amounts
    real(dp)                  :: amount

    amounts = quantity % value(place)
    amount  = sum(amounts % values())

  end function total

  !=====================================================================!
  ! The name of the depth of a joint at one corner of the section.
  !=====================================================================!

  pure function depth_name(corner, joint) result(name)

    integer         , intent(in) :: corner, joint
    character(len=8)             :: name

    write (name, '(a, 2i1)') 'depth_', joint, corner

  end function depth_name

  !=====================================================================!
  ! Reads the depths of the joints of the airplane as it is given.
  !=====================================================================!

  impure subroutine read_depths()

    integer :: part, edge

    joints: do part = 1, num_joints
       corners: do edge = 1, 4
          given_depth(edge, part) = total(design % unknown(depth_name(edge, part)), former)
       end do corners

       print '(a, 4f12.6)', ' the depth of the ' // surfaces(joint_surface(part)) // ' in the ' // joint_host(part), given_depth(:, part)

    end do joints

  end subroutine read_depths

  !=====================================================================!
  ! Reads the sections of the given wing where the fin and the pylon
  ! start.
  !=====================================================================!

  impure subroutine read_sections()

    class(field), allocatable :: front, level, chord, height
    integer                   :: part

    upright_surfaces: do part = 1, num_surfaces

       if (.not. is_upright(part)) cycle upright_surfaces

       call state_host_section(part, front, level, chord, height)

       given_sections(:, part) = [total(integral(front, omega), former), total(integral(level, omega), former), total(integral(chord, omega), former), total(integral(height, omega), former)]

    end do upright_surfaces

  end subroutine read_sections

  !=====================================================================!
  ! The section of the wing where an upright surface starts, with the
  ! height of its skin.
  !=====================================================================!

  impure subroutine state_host_section(part, front, level, chord, height)

    integer     , intent(in)               :: part
    class(field), allocatable, intent(out) :: front, level, chord, height
    class(field), allocatable              :: distance, thickness, front_slope, level_slope, chord_slope, thickness_slope

    distance = shape_number(trim(surfaces(part)) // '_level')

    call state_section(1, distance, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    height = chord * thickness * root(1.0_dp - (distance / shape_number('wing_span')) ** 8)

  end subroutine state_host_section

  !=====================================================================!
  ! States the volume, the skin and the laws of the joints, with a guess
  ! of each unknown.
  !=====================================================================!

  impure subroutine state_airplane()

    integer :: part

    volume = 0.0_dp * x
    skin   = 0.0_dp * x

    if (allocated(skin_aft)) deallocate(skin_aft, skin_up)

    skin_aft = 0.0_dp * x
    skin_up  = 0.0_dp * x

    round_bodies: do part = 1, num_bodies

       if (.not. has_body(part)) cycle round_bodies

       call add_body(part)
       call add_body_skin(part)

    end do round_bodies

    ! The pylon has no tip: its volume is between its two joints
    closed_surfaces: do part = 1, num_surfaces - 1
       if (has_surface(part)) call add_surface(part)
    end do closed_surfaces

    joints: do part = 1, num_joints

       call add_joint(part)
       call add_edge(part)
       call add_depths(part)
       call add_covered_skin(part)

    end do joints

    ! The pylon goes from its first joint to its second
    skins: do part = 1, num_surfaces
       if (has_surface(part)) call add_surface_skin(part)
    end do skins

  end subroutine state_airplane

  !=====================================================================!
  ! Adds the volume of a round body.
  !=====================================================================!

  impure subroutine add_body(part)

    integer     , intent(in)  :: part
    class(field), allocatable :: angle, station, length, radius

    length  = shape_number(trim(bodies(part)) // '_length')
    radius  = shape_number(trim(bodies(part)) // '_radius')
    angle   = half_turn / 2 * x
    station = cosine(angle) ** 2

    call volume % add(body_multiplicity(part) * half_turn ** 2 * sine(angle) * cosine(angle) * length * radius ** 2 * (1.0_dp - sine(angle) ** (2 * nose_power(part))) * (1.0_dp - station ** end_power(part)) ** 3)

  end subroutine add_body

  !=====================================================================!
  ! Adds the volume of a surface, from its root to its tip. The stations
  ! are closer at the tip, where the thickness falls to zero.
  !=====================================================================!

  impure subroutine add_surface(part)

    integer     , intent(in)  :: part
    class(field), allocatable :: angle, place, closing, span, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope

    span    = shape_number(trim(surfaces(part)) // '_span')
    angle   = half_turn / 2 * x
    place   = cosine(angle) ** 2
    closing = sine(angle) ** 2 * (1.0_dp + place) * (1.0_dp + place ** 2) * (1.0_dp + place ** 4)

    call state_section(part, span * place, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)
    call volume % add(surface_multiplicity(part) * half_turn ** 2 / 8 * sine(angle) * cosine(angle) * chord ** 2 * thickness * span * root(closing))

  end subroutine add_surface

  !=====================================================================!
  ! The section of a surface at a distance along its span: its front
  ! edge, its level, its chord and its thickness, and their slopes along
  ! the span. That of a blended wing is a part of the body and a part of
  ! the wing, and goes smoothly through the middle of the airplane.
  !=====================================================================!

  impure subroutine state_section(part, distance, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    integer         , intent(in)               :: part
    class(field)    , intent(in)               :: distance
    class(field)    , allocatable, intent(out) :: front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope
    character(len=:), allocatable              :: name
    class(field)    , allocatable              :: sweep, dihedral, narrowing, width, root_distance, smooth_distance, blend, blend_slope, wing_chord

    name     = trim(surfaces(part))
    sweep    = shape_number(name // '_sweep')
    dihedral = shape_number(name // '_dihedral')

    kinds: if (is_blended .and. name == 'wing') then

       ! A distance that is smooth in the middle, and the body's part
       width           = shape_number('wing_width')
       root_distance   = root(distance ** 2 + width ** 2)
       smooth_distance = root_distance - width
       blend           = exponential(-1.0_dp * distance ** 2 / width ** 2)
       blend_slope     = -2.0_dp * distance / width ** 2 * blend
       narrowing       = shape_number('wing_chord') * (1.0_dp - shape_number('wing_taper')) / (root(shape_number('wing_span') ** 2 + width ** 2) - width)
       wing_chord      = shape_number('wing_chord') - narrowing * smooth_distance

       front     = shape_number('wing_front') + sweep * smooth_distance + shape_number('wing_ahead') * (1.0_dp - blend)
       level     = shape_number('wing_level') + dihedral * smooth_distance
       chord     = shape_number('wing_length') * blend + wing_chord * (1.0_dp - blend)
       thickness = shape_number('wing_depth') * blend + shape_number('wing_thickness') * (1.0_dp - blend)

       front_slope     = sweep * distance / root_distance - shape_number('wing_ahead') * blend_slope
       level_slope     = dihedral * distance / root_distance
       chord_slope     = (shape_number('wing_length') - wing_chord) * blend_slope - (1.0_dp - blend) * narrowing * distance / root_distance
       thickness_slope = (shape_number('wing_depth') - shape_number('wing_thickness')) * blend_slope

    else

       narrowing = shape_number(name // '_chord') * (1.0_dp - shape_number(name // '_taper')) / shape_number(name // '_span')

       front     = shape_number(name // '_front') + sweep * distance
       level     = shape_number(name // '_level') + dihedral * distance
       chord     = shape_number(name // '_chord') - narrowing * distance
       thickness = shape_number(name // '_thickness')

       front_slope     = 1.0_dp * sweep
       level_slope     = 1.0_dp * dihedral
       chord_slope     = -1.0_dp * narrowing
       thickness_slope = 0.0_dp * sweep

    end if kinds

  end subroutine state_section

  !=====================================================================!
  ! Adds the law of a joint, and takes off the volume of the surface
  ! inside its host. Where a surface ends, what is before the joint is
  ! added.
  !=====================================================================!

  impure subroutine add_joint(part)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: label, surface
    class(field)    , allocatable :: angle, relative, sine_square, joint, law, chord, narrowing, thickness, axial, height, slope_aft, slope_sideways, slope_up

    label       = trim(surfaces(joint_surface(part))) // '_' // trim(joint_host(part))
    joint       = square % unknown(label)
    angle       = half_turn / 2 * x
    sine_square = sine(angle) ** 2
    relative    = (2.0_dp * y - 1.0_dp) * sine(angle) * cosine(angle) ** 3

    call state_law(part, joint, sine_square, relative, axial, height, law, slope_aft, slope_sideways, slope_up)

    ! A sum of laws starts from its first
    sums: if (part == 1) then

       laws  = square % unknown('lambda_' // label) * square % residual(law)
       guess = square % residual(joint - near_distance(part, given_airplane))

    else

       call laws % add(square % unknown('lambda_' // label) * square % residual(law))
       call guess % add(square % residual(joint - near_distance(part, given_airplane)))

    end if sums

    surface   = trim(surfaces(joint_surface(part)))
    chord     = shape_number(surface // '_chord')
    thickness = shape_number(surface // '_thickness')
    narrowing = (1.0_dp - shape_number(surface // '_taper')) / shape_number(surface // '_span')

    call volume % add(merge(1.0_dp, -1.0_dp, is_end(part)) * surface_multiplicity(joint_surface(part)) * 2 * half_turn * chord ** 2 * thickness * sine_square * cosine(angle) ** 4 &
         & * (joint - narrowing * joint ** 2 + narrowing ** 2 * joint ** 3 / 3.0_dp))

  end subroutine add_joint

  !=====================================================================!
  ! Adds the depths of a joint, at the four corners of the end of the
  ! surface. A surface ends just before its tip.
  !=====================================================================!

  impure subroutine add_depths(part)

    integer, intent(in) :: part
    integer             :: edge

    corners: do edge = 1, 4
       call add_depth(part, corner_angles(edge), depth_name(edge, part))
    end do corners

  end subroutine add_depths

  !=====================================================================!
  ! Adds the depth of one corner, the law of the host with its sign
  ! changed.
  !=====================================================================!

  impure subroutine add_depth(part, angle, name)

    integer         , intent(in)  :: part
    real(dp)        , intent(in)  :: angle
    character(len=*), intent(in)  :: name
    class(field)    , allocatable :: span, distance, sine_square, relative, law, axial, height, slope_aft, slope_sideways, slope_up

    span        = shape_number(trim(surfaces(joint_surface(part))) // '_span')
    distance    = merge(0.999_dp, 0.0_dp, is_end(part)) * span
    sine_square = sin(angle) ** 2 * span ** 0
    relative    = sin(angle) * cos(angle) ** 3 * span ** 0

    call state_law(part, distance, sine_square, relative, axial, height, law, slope_aft, slope_sideways, slope_up)
    call laws % add(design % unknown('nu_' // name) * design % residual(design % unknown(name) + law))
    call guess % add(design % residual(design % unknown(name) - 1.0_dp))

  end subroutine add_depth

  !=====================================================================!
  ! The law of the host at a point of the surface, and its gradient. The
  ! point is at a distance along the span, at the square of the sine of
  ! the angle around the section, and at a height relative to its
  ! thickness.
  !=====================================================================!

  impure subroutine state_law(part, distance, sine_square, relative, axial, height, law, slope_aft, slope_sideways, slope_up)

    integer     , intent(in)               :: part
    class(field), intent(in)               :: distance, sine_square, relative
    class(field), allocatable, intent(out) :: axial, height, law, slope_aft, slope_sideways, slope_up
    class(field), allocatable              :: sideways
    integer                                :: body

    call state_point(part, distance, sine_square, relative, axial, sideways, height)

    body = findloc(bodies, joint_host(part), 1)

    if (body > 0) call state_body_law(body, axial, sideways, height, law, slope_aft, slope_sideways, slope_up)
    if (body == 0) call state_wing_law(axial, sideways, height, law, slope_aft, slope_sideways, slope_up)

  end subroutine state_law

  !=====================================================================!
  ! A point of the surface of a joint, in the axes of the airplane.
  !=====================================================================!

  impure subroutine state_point(part, distance, sine_square, relative, axial, sideways, height)

    integer     , intent(in)               :: part
    class(field), intent(in)               :: distance, sine_square, relative
    class(field), allocatable, intent(out) :: axial, sideways, height
    class(field), allocatable              :: base, lateral, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope

    call state_section(joint_surface(part), distance, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    base    = shape_number(trim(surfaces(joint_surface(part))) // '_root')
    axial   = front + chord * sine_square
    lateral = level + chord * thickness * relative

    ! Up and sideways change places for a surface whose span goes up
    directions: if (is_upright(joint_surface(part))) then

       sideways = 1.0_dp * lateral
       height   = base + distance

    else

       sideways = base + distance
       height   = 1.0_dp * lateral

    end if directions

  end subroutine state_point

  !=====================================================================!
  ! The law of the skin of a round body at a point, and its gradient.
  !=====================================================================!

  impure subroutine state_body_law(body, axial, sideways, height, law, slope_aft, slope_sideways, slope_up)

    integer         , intent(in)               :: body
    class(field)    , intent(in)               :: axial, sideways, height
    class(field)    , allocatable, intent(out) :: law, slope_aft, slope_sideways, slope_up
    character(len=:), allocatable              :: name
    class(field)    , allocatable              :: length, radius, rise, station, opening, closing, profile_slope, lateral, upright

    name    = trim(bodies(body))
    length  = shape_number(name // '_length')
    radius  = shape_number(name // '_radius')
    rise    = shape_number(name // '_rise')
    station = (axial - shape_number(name // '_front')) / length
    lateral = sideways - shape_number(name // '_side')
    upright = height - shape_number(name // '_height') - rise * station ** 6
    opening = 1.0_dp - (1.0_dp - station) ** nose_power(body)
    closing = 1.0_dp - station ** end_power(body)

    law = lateral ** 2 + upright ** 2 - radius ** 2 * opening * closing ** 3

    profile_slope = real(nose_power(body), dp) * (1.0_dp - station) ** (nose_power(body) - 1) * closing ** 3 - 3.0_dp * end_power(body) * opening * closing ** 2 * station ** (end_power(body) - 1)

    slope_sideways = 2.0_dp * lateral
    slope_up       = 2.0_dp * upright
    slope_aft      = -1.0_dp * (6.0_dp * rise * station ** 5 * slope_up + radius ** 2 * profile_slope) / length

  end subroutine state_body_law

  !=====================================================================!
  ! The law of the skin of the wing at a point, and its gradient.
  !=====================================================================!

  impure subroutine state_wing_law(axial, sideways, height, law, slope_aft, slope_sideways, slope_up)

    class(field), intent(in)               :: axial, sideways, height
    class(field), allocatable, intent(out) :: law, slope_aft, slope_sideways, slope_up
    class(field), allocatable              :: span, distance, chord_fraction, closing, section_square, section_slope
    class(field), allocatable              :: front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope

    span     = shape_number('wing_span')
    distance = sideways - shape_number('wing_root')

    call state_section(1, distance, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    chord_fraction = (axial - front) / chord
    closing        = 1.0_dp - (distance / span) ** 8
    section_square = chord_fraction * (1.0_dp - chord_fraction) ** 3
    section_slope  = (1.0_dp - chord_fraction) ** 2 * (1.0_dp - 4.0_dp * chord_fraction)

    law = (height - level) ** 2 - (chord * thickness) ** 2 * closing * section_square

    slope_up  = 2.0_dp * (height - level)
    slope_aft = -1.0_dp * chord * thickness ** 2 * closing * section_slope
    slope_sideways = -1.0_dp * level_slope * slope_up - slope_aft * (front_slope + chord_slope * chord_fraction) &
         & - chord * thickness * section_square * (2.0_dp * (chord_slope * thickness + chord * thickness_slope) * closing - 8.0_dp * chord * thickness / span * (distance / span) ** 7)

  end subroutine state_wing_law

  !=====================================================================!
  ! Adds the skin of a round body: twice the half from below to above.
  ! The stations are closer at the nose and at the end, where the radius
  ! falls to zero as a power below 2 of the distance, and the factors of
  ! the profile are written without a difference of close numbers.
  !=====================================================================!

  impure subroutine add_body_skin(part)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: name
    class(field)    , allocatable :: angle, station, remainder, stretch, opening, closing, profile, profile_slope, length, radius, rise, axial, height

    name      = trim(bodies(part))
    length    = shape_number(name // '_length')
    radius    = shape_number(name // '_radius')
    rise      = shape_number(name // '_rise')
    angle     = half_turn / 2 * x
    station   = cosine(angle) ** 2
    remainder = sine(angle) ** 2
    stretch   = half_turn * sine(angle) * cosine(angle)

    ! 1 - (1 - s) ** p and 1 - s ** q, as products with a sum of powers
    call add_powers(remainder, nose_power(part), opening)
    call add_powers(station, end_power(part), closing)

    profile = station * opening * (remainder * closing) ** 3
    profile_slope = real(nose_power(part), dp) * remainder ** (nose_power(part) - 1) * (remainder * closing) ** 3 &
         & - 3.0_dp * end_power(part) * station * opening * (remainder * closing) ** 2 * station ** (end_power(part) - 1)

    deallocate(angle)
    angle = half_turn * (y - 0.5_dp)

    axial  = shape_number(name // '_front') + length * station
    height = shape_number(name // '_height') + rise * station ** 6 + radius * root(profile) * sine(angle)

    call add_element(body_multiplicity(part) * 2 * half_turn * stretch * radius &
         & * root(length ** 2 * profile + (radius * profile_slope / 2.0_dp + 6.0_dp * rise * station ** 5 * root(profile) * sine(angle)) ** 2), axial, height)

  end subroutine add_body_skin

  !=====================================================================!
  ! The sum of the first powers of a field, from the power 0.
  !=====================================================================!

  impure subroutine add_powers(base, num_powers, sum_powers)

    class(field), intent(in)               :: base
    integer     , intent(in)               :: num_powers
    class(field), allocatable, intent(out) :: sum_powers
    integer                                :: power

    sum_powers = 1.0_dp + base

    powers: do power = 2, num_powers - 1
       call sum_powers % add(base ** power)
    end do powers

  end subroutine add_powers

  !=====================================================================!
  ! Adds an element of the skin, with its moments aft and up.
  !=====================================================================!

  impure subroutine add_element(element, axial, height)

    class(field), intent(in) :: element, axial, height

    call skin % add(element)
    call skin_aft % add(element * axial)
    call skin_up % add(element * height)

  end subroutine add_element

  !=====================================================================!
  ! Adds the edge of a joint: the distance along the span at which the
  ! surface meets the skin of its host, at each angle around it.
  !=====================================================================!

  impure subroutine add_edge(part)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: label
    class(field)    , allocatable :: angle, edge, sine_square, relative, axial, height, law, slope_aft, slope_sideways, slope_up

    label       = trim(surfaces(joint_surface(part))) // '_' // trim(joint_host(part)) // '_edge'
    angle       = half_turn * (x - 0.5_dp)
    edge        = reach % unknown(label)
    sine_square = sine(angle) ** 2
    relative    = sine(angle) * cosine(angle) ** 3

    call state_law(part, edge, sine_square, relative, axial, height, law, slope_aft, slope_sideways, slope_up)
    call laws % add(reach % unknown('lambda_' // label) * reach % residual(law))
    call guess % add(reach % residual(edge - near_distance(part, given_airplane)))

  end subroutine add_edge

  !=====================================================================!
  ! Adds the skin of a surface outside its hosts. A surface with a tip
  ! goes from the edge of its joint to the tip, where y is zero and its
  ! thickness falls to zero; the pylon goes from one edge to the other.
  !=====================================================================!

  impure subroutine add_surface_skin(part)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: name
    integer                       :: first, last
    class(field)    , allocatable :: angle, edge, span, distance, stretch, closing, closing_slope, outside, place, relative, axial_turn, lateral_turn, axial_slope, lateral_slope, axial, lateral
    class(field)    , allocatable :: front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope

    name  = trim(surfaces(part))
    span  = shape_number(name // '_span')
    first = findloc(joint_surface(:num_joints), part, 1)
    last  = findloc(joint_surface(:num_joints), part, 1, back = .true.)

    ! A blended wing has no joint, and starts in the middle
    if (first > 0) edge = reach % unknown(name // '_' // trim(joint_host(first)) // '_edge')
    if (first == 0) edge = 0.0_dp * x

    ends: if (first == last) then

       outside       = 1.0_dp - edge / span
       place         = 1.0_dp - 2.0_dp * outside * sine(half_turn / 4 * y) ** 2
       distance      = span * place
       stretch       = half_turn / 2 * span * outside * sine(half_turn / 2 * y)
       closing       = sine(half_turn / 4 * y) * root(2.0_dp * outside * (1.0_dp + place) * (1.0_dp + place ** 2) * (1.0_dp + place ** 4))
       closing_slope = -4.0_dp * half_turn * place ** 7 * outside * cosine(half_turn / 4 * y) / root(2.0_dp * outside * (1.0_dp + place) * (1.0_dp + place ** 2) * (1.0_dp + place ** 4))

    else

       outside       = reach % unknown(name // '_' // trim(joint_host(last)) // '_edge') - edge
       distance      = edge + outside * y
       stretch       = 1.0_dp * outside
       closing       = y ** 0
       closing_slope = 0.0_dp * y

    end if ends

    ! The skin turns with the angle and moves with the distance
    call state_section(part, distance, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    angle         = half_turn * (x - 0.5_dp)
    relative      = sine(angle) * cosine(angle) ** 3
    axial_turn    = 2.0_dp * chord * sine(angle) * cosine(angle)
    lateral_turn  = chord * thickness * closing * (cosine(angle) ** 4 - 3.0_dp * sine(angle) ** 2 * cosine(angle) ** 2)
    axial_slope   = stretch * (front_slope + chord_slope * sine(angle) ** 2)
    lateral_slope = stretch * (level_slope + (chord_slope * thickness + chord * thickness_slope) * relative * closing) + chord * thickness * relative * closing_slope

    axial   = front + chord * sine(angle) ** 2
    lateral = level + chord * thickness * relative * closing

    if (is_upright(part)) lateral = shape_number(name // '_root') + distance

    call add_element(surface_multiplicity(part) * half_turn * root(stretch ** 2 * (axial_turn ** 2 + lateral_turn ** 2) + (axial_turn * lateral_slope - axial_slope * lateral_turn) ** 2), axial, lateral)

  end subroutine add_surface_skin

  !=====================================================================!
  ! Takes off the skin of a host inside the joint. An element of it is
  ! the element of the section of the surface times the gradient of the
  ! law of the host over the slope of this law along the span.
  !=====================================================================!

  impure subroutine add_covered_skin(part)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: name
    class(field)    , allocatable :: angle, sine_square, relative, joint, axial, height, law, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope
    class(field)    , allocatable :: slope_aft, slope_sideways, slope_up, lateral_slope, crossing

    name        = trim(surfaces(joint_surface(part)))
    joint       = square % unknown(name // '_' // trim(joint_host(part)))
    angle       = half_turn / 2 * x
    sine_square = sine(angle) ** 2
    relative    = (2.0_dp * y - 1.0_dp) * sine(angle) * cosine(angle) ** 3

    call state_section(joint_surface(part), joint, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)
    call state_law(part, joint, sine_square, relative, axial, height, law, slope_aft, slope_sideways, slope_up)

    ! The slope of the law along the span, positive on the way out
    lateral_slope = level_slope + (chord_slope * thickness + chord * thickness_slope) * relative
    crossing      = slope_aft * (front_slope + chord_slope * sine_square)

    directions: if (is_upright(joint_surface(part))) then
       call crossing % add(slope_sideways * lateral_slope + slope_up)
    else
       call crossing % add(slope_up * lateral_slope + slope_sideways)
    end if directions

    call add_element(merge(1.0_dp, -1.0_dp, is_end(part)) * surface_multiplicity(joint_surface(part)) * 2 * half_turn * chord ** 2 * thickness * sine_square * cosine(angle) ** 4 &
         & * root(slope_aft ** 2 + slope_sideways ** 2 + slope_up ** 2) / crossing, axial, height)

  end subroutine add_covered_skin

  !=====================================================================!
  ! Fixes the numbers of the airplane at the given ones, by a law each.
  ! The length and the radius of the fuselage may be free.
  !=====================================================================!

  impure subroutine fix_numbers()

    integer :: part, entry

    round_bodies: do part = 1, num_bodies
       body_entries: do entry = 1, 6

          if (.not. has_body(part)) cycle round_bodies

          call fix_number(trim(bodies(part)) // '_' // trim(body_numbers(entry)), given_bodies(entry, part))

       end do body_entries
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       surface_entries: do entry = 1, 9

          if (.not. has_surface(part)) cycle all_surfaces

          call fix_number(trim(surfaces(part)) // '_' // trim(surface_numbers(entry)), given_surfaces(entry, part))

       end do surface_entries
    end do all_surfaces

    if (.not. is_blended) return

    middle: do entry = 1, 4
       call fix_number(trim(middle_numbers(entry)), given_middle(entry))
    end do middle

  end subroutine fix_numbers

  !=====================================================================!
  ! Fixes one number by a law, which is also its guess.
  !=====================================================================!

  impure subroutine fix_number(name, given)

    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: given
    integer                      :: entry

    if (.not. is_unknown(name)) return

    entry = findloc(free_numbers == name, .true., 1)

    ! The guess has the number at its start already
    freedom: if (entry == 0) then

       call guess % add(design % residual(design % unknown(name) - given))
       call problem % add(design % unknown('kappa_' // name) * design % residual(design % unknown(name) - given))

    else if (entry <= num_fixed(stage)) then
       call problem % add(design % unknown('kappa_' // name) * design % residual(design % unknown(name) - start_values(entry)))
    end if freedom

  end subroutine fix_number

  !=====================================================================!
  ! Bounds a quantity, which is at most zero: by an inequality in the
  ! last stage, and by a law in the one before where it is at its bound.
  !=====================================================================!

  impure subroutine add_bound(name, excess, is_active)

    character(len=*), intent(in) :: name
    class(field)    , intent(in) :: excess
    logical         , intent(in) :: is_active

    if (stage == 1 .and. is_active) call problem % add(design % unknown('bound_' // trim(name)) * design % residual(excess))
    if (stage == 2) call problem % add(design % unknown('bound_' // trim(name)) * design % inequality(excess))

  end subroutine add_bound

  !=====================================================================!
  ! Each joint is at least half as deep as the given one. One is at this
  ! bound: the rear edge of its surface.
  !=====================================================================!

  impure subroutine bound_depths(active_part)

    integer, intent(in) :: active_part
    integer             :: part, edge

    joints: do part = 1, num_joints
       corners: do edge = 1, 4
          call add_bound(depth_name(edge, part), 0.5_dp - design % unknown(depth_name(edge, part)) / given_depth(edge, part), part == active_part .and. edge == 2)
       end do corners
    end do joints

  end subroutine bound_depths

  !=====================================================================!
  ! Finds the derivatives of a quantity by the numbers, each fixed by a
  ! law, whose multiplier is minus the derivative.
  !=====================================================================!

  impure subroutine find_derivatives(quantity)

    class(field), intent(in) :: quantity

    if (allocated(problem)) deallocate(problem)

    problem = integral(quantity, square) + laws
    call fix_numbers()

    call find_solution()
    call read_derivatives()

  end subroutine find_derivatives

  !=====================================================================!
  ! Finds the solution of the problem. One that was found before is
  ! nearer than the guess.
  !=====================================================================!

  impure subroutine find_solution()

    class(field), allocatable :: solution

    solution = problem % unknowns()

    if (allocated(former)) call problem % minimize(solution, guess = former)
    if (.not. allocated(former)) call problem % minimize(solution, guess = guess)
    if (allocated(former)) deallocate(former)

    former = solution

  end subroutine find_solution

  !=====================================================================!
  ! Reads the derivatives of the objective from the multipliers of the
  ! numbers.
  !=====================================================================!

  impure subroutine read_derivatives()

    integer :: part, entry

    body_slope    = 0.0_dp
    surface_slope = 0.0_dp

    round_bodies: do part = 1, num_bodies
       body_entries: do entry = 1, 6
          if (has_body(part)) body_slope(entry, part) = -total(design % unknown('kappa_' // trim(bodies(part)) // '_' // trim(body_numbers(entry))), former)
       end do body_entries
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       surface_entries: do entry = 1, 9
          if (has_surface(part)) surface_slope(entry, part) = -total(design % unknown('kappa_' // trim(surfaces(part)) // '_' // trim(surface_numbers(entry))), former)
       end do surface_entries
    end do all_surfaces

  end subroutine read_derivatives

  !=====================================================================!
  ! Prints the derivatives of a quantity, by the numbers of each part.
  !=====================================================================!

  impure subroutine print_derivatives(name)

    character(len=*), intent(in) :: name
    integer                      :: part

    print '(a)', ' the derivatives of the ' // name // ' by the numbers of each part'

    round_bodies: do part = 1, num_bodies
       print '(a, 9f13.7)', '   ' // bodies(part), body_slope(:, part)
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       print '(a, 9f13.7)', '   ' // surfaces(part), surface_slope(:, part)
    end do all_surfaces

  end subroutine print_derivatives

  !=====================================================================!
  ! Asks the first question of each other airplane. The change of its
  ! volume when all numbers grow in proportion is the sum of each number
  ! with its derivative, so one number compares all of them.
  !=====================================================================!

  impure subroutine check_airplanes()

    real(dp) :: growth
    integer  :: entry

    other_airplanes: do given_airplane = 2, num_airplanes

       if (allocated(problem)) deallocate(problem)

       deallocate(laws, guess, volume, former)
       call set_airplane()
       call state_airplane()
       call find_derivatives(volume)

       whole_volume = total(integral(volume, square), former)
       growth       = sum(given_bodies * body_slope) + sum(given_surfaces * surface_slope)

       middle: do entry = 1, 4
          if (is_blended) growth = growth - given_middle(entry) * total(design % unknown('kappa_' // trim(middle_numbers(entry))), former)
       end do middle

       print '(a, 2f16.7)', ' the volume and its growth, ' // airplanes(given_airplane), whole_volume, growth

       given_skin = total(integral(skin, square), former)
       print '(a, f16.7)', ' its skin                            ', given_skin

       if (abs(given_skin / skin_reference(given_airplane) - 1) > 5.0e-4_dp) error stop ' FAIL : the skin of another airplane'
       if (abs(whole_volume / volume_reference(given_airplane) - 1) > 5.0e-4_dp) error stop ' FAIL : the volume of another airplane'
       if (abs(growth / growth_reference(given_airplane) - 1) > 5.0e-4_dp) error stop ' FAIL : the growth of another airplane'

    end do other_airplanes

  end subroutine check_airplanes

  !=====================================================================!
  ! Sets the numbers of another airplane: those of the plain one, with
  ! the changes of the first library.
  !=====================================================================!

  impure subroutine set_airplane()

    given_bodies   = plain_bodies
    given_surfaces = plain_surfaces

    changes: if (airplanes(given_airplane) == 'long') then

       ! A slender fuselage, and a long wing that is not swept
       call set_number('fuselage_radius', 1.35_dp)
       call set_number('engine_front', 12.6_dp)
       call set_number('engine_height', -0.85_dp)
       call set_number('engine_length', 3.8_dp)
       call set_number('engine_radius', 0.8_dp)

       call set_number('wing_front', 14.2_dp)
       call set_number('wing_level', 0.4_dp)
       call set_number('wing_span', 27.0_dp)
       call set_number('wing_chord', 4.6_dp)
       call set_number('wing_taper', 0.35_dp)
       call set_number('wing_sweep', 0.04_dp)
       call set_number('wing_dihedral', 0.06_dp)

       call set_number('pylon_front', 13.0_dp)
       call set_number('pylon_root', -0.75_dp)
       call set_number('pylon_span', 1.5_dp)
       call set_number('pylon_chord', 2.6_dp)
       call set_number('pylon_sweep', 1.2_dp)

    else if (airplanes(given_airplane) == 'swept') then

       ! A wing of a long chord, swept far back
       call set_number('fuselage_radius', 1.5_dp)
       call set_number('engine_front', 19.0_dp)
       call set_number('engine_side', 5.0_dp)
       call set_number('engine_height', -1.9_dp)
       call set_number('engine_length', 6.5_dp)
       call set_number('engine_radius', 0.95_dp)

       call set_number('wing_front', 9.0_dp)
       call set_number('wing_level', -0.7_dp)
       call set_number('wing_span', 11.5_dp)
       call set_number('wing_chord', 19.0_dp)
       call set_number('wing_taper', 0.1_dp)
       call set_number('wing_sweep', 1.35_dp)
       call set_number('wing_dihedral', 0.02_dp)
       call set_number('wing_thickness', 0.09_dp)

       call set_number('tail_span', 4.0_dp)
       call set_number('tail_sweep', 0.9_dp)
       call set_number('fin_span', 5.5_dp)
       call set_number('fin_sweep', 1.1_dp)

       call set_number('pylon_front', 20.0_dp)
       call set_number('pylon_root', -1.8_dp)
       call set_number('pylon_level', 5.0_dp)
       call set_number('pylon_span', 1.2_dp)
       call set_number('pylon_chord', 4.2_dp)
       call set_number('pylon_sweep', 0.6_dp)

    else if (airplanes(given_airplane) == 'wide') then

       ! A wide fuselage, a high wing and a tall fin
       nose_power(1) = 9
       end_power(1)  = 6
       call set_number('fuselage_radius', 2.9_dp)
       call set_number('fuselage_rise', 1.9_dp)
       call set_number('engine_side', 7.2_dp)
       call set_number('engine_height', 0.2_dp)

       call set_number('wing_level', 2.1_dp)
       call set_number('wing_span', 19.0_dp)
       call set_number('wing_chord', 8.4_dp)
       call set_number('wing_sweep', 0.36_dp)
       call set_number('wing_dihedral', -0.05_dp)

       call set_number('tail_level', 1.5_dp)
       call set_number('tail_span', 7.5_dp)
       call set_number('fin_root', 1.4_dp)
       call set_number('fin_span', 8.0_dp)

       call set_number('pylon_front', 11.5_dp)
       call set_number('pylon_root', 0.4_dp)
       call set_number('pylon_level', 7.2_dp)
       call set_number('pylon_span', 1.34_dp)
       call set_number('pylon_sweep', 2.2_dp)

    else if (airplanes(given_airplane) == 'blended') then

       ! A wing that contains the body, with two fins, and two engines
       ! on pylons above it. The fin and the pylon start on the wing,
       ! and the pylon ends on the engine
       is_blended           = .true.
       has_body             = [.false., .true.]
       has_surface          = [.true., .false., .true., .true.]
       surface_multiplicity = 2.0_dp
       num_joints           = 3
       joint_surface(:3)    = [findloc(surfaces, 'fin', 1), num_surfaces, num_surfaces]
       joint_host(:3)       = [character(len=8) :: 'wing', 'wing', 'engine']
       is_end(:3)           = [.false., .false., .true.]

       given_bodies(:, 2)   = [25.5_dp, 2.6_dp, 2.7_dp, 5.4_dp, 1.3_dp, 0.0_dp]
       given_surfaces(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp, 30.0_dp, 12.0_dp, 0.33_dp, 0.7_dp, 0.05_dp, 0.16_dp]
       given_surfaces(:, 3) = [22.5_dp, 0.1_dp, 6.0_dp, 5.0_dp, 5.0_dp, 0.4_dp, 0.8_dp, 0.2_dp, 0.16_dp]
       given_surfaces(:, 4) = [25.6_dp, 0.2_dp, 2.6_dp, 2.2_dp, 4.0_dp, 1.0_dp, 0.3_dp, 0.0_dp, 0.13_dp]

       ! The blend turns fast across the wing, and needs more cells
       deallocate(square % basis)
       allocate(square % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 4, 0))
       deallocate(omega % basis)
       allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 6, 0))

       printed_numbers = [character(len=14) :: 'wing_span', 'wing_chord', 'wing_length', 'wing_width', 'wing_depth', 'skin_thickness']

    end if changes

  end subroutine set_airplane

  !=====================================================================!
  ! Whether a number of the shape is an unknown, so that a derivative
  ! by it is found. Only the first flight asks for all of them.
  !=====================================================================!

  pure logical function is_unknown(name)

    character(len=*), intent(in) :: name

    is_unknown = all(unknown_numbers == '') .or. any(unknown_numbers == name)

  end function is_unknown

  !=====================================================================!
  ! A number of the shape: an unknown, or its given value.
  !=====================================================================!

  impure function shape_number(name) result(number)

    character(len=*), intent(in)  :: name
    class(field)    , allocatable :: number
    integer                       :: part, entry

    unknowns: if (is_unknown(name)) then

       number = design % unknown(name)
       return

    end if unknowns

    round_bodies: do part = 1, num_bodies

       entry = findloc(trim(bodies(part)) // '_' // body_numbers == name, .true., 1)

       if (entry > 0) number = given_bodies(entry, part) * x ** 0

    end do round_bodies

    all_surfaces: do part = 1, num_surfaces

       entry = findloc(trim(surfaces(part)) // '_' // surface_numbers == name, .true., 1)

       if (entry > 0) number = given_surfaces(entry, part) * x ** 0

    end do all_surfaces

    middle: do entry = 1, 4
       if (middle_numbers(entry) == name) number = given_middle(entry) * x ** 0
    end do middle

    if (name == 'payload_place') number = given_place * x ** 0

  end function shape_number

  !=====================================================================!
  ! Sets one number of the airplane, by its name.
  !=====================================================================!

  impure subroutine set_number(name, given)

    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: given
    integer                      :: part

    round_bodies: do part = 1, num_bodies
       where (trim(bodies(part)) // '_' // body_numbers == name) given_bodies(:, part) = given
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       where (trim(surfaces(part)) // '_' // surface_numbers == name) given_surfaces(:, part) = given
    end do all_surfaces

  end subroutine set_number

  !=====================================================================!
  ! States the shape again, the laws of its skin in flight, and the
  ! first guess of the flight.
  !=====================================================================!

  impure subroutine state_guess()

    integer :: item

    if (allocated(problem)) deallocate(problem)
    if (allocated(former)) deallocate(former)

    deallocate(laws, guess, volume)

    if (allocated(skin_laws)) deallocate(skin_laws)

    call state_airplane()

    ! The area of the skin and its moments, as numbers of the design
    skin_laws = design % unknown('nu_skin') * (skin_area - skin)
    call skin_laws % add(design % unknown('nu_skin_aft') * (skin_area_aft - skin_aft))
    call skin_laws % add(design % unknown('nu_skin_up') * (skin_area_up - skin_up))

    ! Only a symmetric flight has the changes with the attack
    numbers: do item = 1, merge(9, 7, is_symmetric(question))
       call guess % add(design % residual(design % unknown(trim(guess_names(item))) - guess_values(item, merge(2, 1, is_blended))))
    end do numbers

    starts: do item = 1, count(free_numbers /= '')
       call guess % add(design % residual(design % unknown(trim(free_numbers(item))) - start_values(item)))
    end do starts

    ! The volume, where the shape is free and has to keep it
    if (question == num_questions) call skin_laws % add(design % unknown('nu_volume') * (design % unknown('volume') - volume))

  end subroutine state_guess

  !=====================================================================!
  ! Finds one flight, and compares it with its reference. Where numbers
  ! are free the first ones are fixed in the stages before, and a bound
  ! is stated as a law there.
  !=====================================================================!

  impure subroutine ask_question()

    call set_question()
    call state_guess()
    call state_flight()

    approaches: do stage = 2 - num_early_stages, 2

       problem = integral(density, omega) + integral(skin_laws, square) + laws
       call fix_numbers()
       call fix_number('skin_thickness', given_thickness)
       call fix_number('payload_place', given_place)
       call add_conditions()
       call find_solution()
       deallocate(problem)

    end do approaches

    call report()

    deallocate(density, drag, stability)

  end subroutine ask_question

  !=====================================================================!
  ! Sets the numbers of the shape in a flight, and those that are free.
  !=====================================================================!

  impure subroutine set_question()

    given_airplane   = flown_airplane(question)
    gravity          = load_factor(question) * 9.81e3_dp / pressure
    free_numbers     = ''
    num_early_stages = 0
    num_fixed        = [2, 1, 0]

    call set_airplane()

    ! The first library allows a stability of 0.05
    least_stability = merge(0.05_dp, 0.2_dp, is_blended)

    questions: select case (question)
    case (4)

       free_numbers(1)  = 'fin_span'
       start_values(1)  = 5.0_dp
       num_early_stages = 1

    case (5)

       free_numbers(:4) = [character(len=17) :: 'tail_span', 'wing_front', 'engine_front', 'pylon_front']
       start_values(:4) = [2.7_dp, 12.0_dp, 11.8_dp, 12.2_dp]
       num_early_stages = 1

    case (9)

       free_numbers(:2) = [character(len=17) :: 'wing_span', 'skin_thickness']
       start_values(:2) = [19.0_dp, 8.9_dp]
       num_early_stages = 2

    case (11)

       free_numbers     = shape_names
       start_values     = shape_values
       num_early_stages = 2
       num_fixed        = [num_shape_numbers, 2, 0]

    end select questions

    if (question > 1) unknown_numbers = [character(len=17) :: printed_numbers, 'engine_front', 'pylon_front', free_numbers]

  end subroutine set_question

  !=====================================================================!
  ! Adds the conditions that each flight has beside its balance.
  !=====================================================================!

  impure subroutine add_conditions()

    conditions: select case (question)
    case (4)
       if (stage == 2) call problem % add(design % unknown('rudder_multiplier') * design % residual(design % unknown('rudder') - given_rudder))
    case (5)

       ! The engines and the pylons move with the wing
       call add_follower('engine_front', shape_number('wing_front') + plain_bodies(1, 2) - plain_surfaces(1, 1))
       call add_follower('pylon_front', shape_number('wing_front') + plain_surfaces(1, 4) - plain_surfaces(1, 1))
       call add_bound('stability', stability, .true.)

    case (9)
       call add_bound('stress', design % unknown('stress_square') - 1.0_dp, .true.)
    case (11)

       call add_followers()
       call bound_numbers()
       call bound_depths(3)
       call add_bound('stability', stability, .true.)
       call add_bound('volume', 1.0_dp - design % unknown('volume') / whole_volume, .true.)
       call add_bound('stress', design % unknown('stress_power') - 1.0_dp, .false.)
       call add_bound('lift', gravity / most_lift * mass / (mean_chord * shape_number('wing_span')) - 1.0_dp, .false.)

    end select conditions

  end subroutine add_conditions

  !=====================================================================!
  ! Adds the law of a number of the shape that follows others.
  !=====================================================================!

  impure subroutine add_follower(name, equation)

    character(len=*), intent(in) :: name
    class(field)    , intent(in) :: equation

    call problem % add(design % unknown('kappa_' // name) * design % residual(shape_number(name) - equation))

  end subroutine add_follower

  !=====================================================================!
  ! The fins, the pylons and the engines follow a blended wing: each
  ! keeps its part of the chord, and of the height of the skin, where it
  ! starts.
  !=====================================================================!

  impure subroutine add_followers()

    character(len=:), allocatable :: name
    class(field)    , allocatable :: front, level, chord, height, chord_ratio, height_ratio, rise
    integer                       :: part
    real(dp)                      :: middle   ! of the pylon, in the part of the chord

    upright_surfaces: do part = 1, num_surfaces

       if (.not. is_upright(part)) cycle upright_surfaces

       call state_host_section(part, front, level, chord, height)

       name         = trim(surfaces(part))
       chord_ratio  = chord / given_sections(3, part)
       height_ratio = height / given_sections(4, part)

       call add_follower(name // '_front', front + (given_surfaces(1, part) - given_sections(1, part)) * chord_ratio)
       call add_follower(name // '_root', level + (given_surfaces(2, part) - given_sections(2, part)) * height_ratio)
       call add_follower(name // '_chord', given_surfaces(5, part) * chord_ratio)

    end do upright_surfaces

    ! The engine rises with the skin under the middle of its pylon,
    ! which goes from the skin to the engine
    middle = (given_surfaces(1, num_surfaces) + given_surfaces(5, num_surfaces) / 2 - given_sections(1, num_surfaces)) / given_sections(3, num_surfaces)
    rise   = level - given_sections(2, num_surfaces) + (height - given_sections(4, num_surfaces)) * sqrt(middle * (1.0_dp - middle) ** 3)

    call add_follower('pylon_span', rise + given_surfaces(2, num_surfaces) + given_surfaces(4, num_surfaces) - shape_number('pylon_root'))
    call add_follower('engine_front', shape_number('pylon_front') + given_bodies(1, 2) - given_surfaces(1, num_surfaces))
    call add_follower('engine_height', rise + given_bodies(3, 2))

  end subroutine add_followers

  !=====================================================================!
  ! Bounds the free numbers of the blended airplane. One that starts at
  ! its bound stays there until the last stage.
  !=====================================================================!

  impure subroutine bound_numbers()

    integer :: entry

    entries: do entry = 1, num_shape_numbers

       if (least_values(entry) > 0.0_dp) call add_bound('least_' // shape_names(entry), 1.0_dp - design % unknown(trim(shape_names(entry))) / least_values(entry), .not. shape_values(entry) > least_values(entry))
       if (largest_values(entry) > 0.0_dp) call add_bound('largest_' // shape_names(entry), design % unknown(trim(shape_names(entry))) / largest_values(entry) - 1.0_dp, .not. shape_values(entry) < largest_values(entry))

    end do entries

  end subroutine bound_numbers

  !=====================================================================!
  ! States the drag in kN, and the laws of the circulation, of the
  ! masses and of the balance of one question, summed along the span.
  !=====================================================================!

  impure subroutine state_flight()

    integer                   :: item
    class(field), allocatable :: bank, engine_height, engine_side, cabin_front, cabin_length, cabin_level

    ! The air that meets the airplane
    flow_aft = cos(sideslip(question)) * cosine(attack)
    flow_up  = cos(sideslip(question)) * sine(attack)

    ! The direction of the weight
    planes: if (is_symmetric(question)) then

       weight_aft = 1.0_dp * flow_up
       weight_up  = -1.0_dp * flow_aft

    else

       bank        = design % unknown('bank')
       weight_aft  = cosine(bank) * sine(attack) - sin(sideslip(question)) * sine(bank) * cosine(attack)
       weight_side = cos(sideslip(question)) * sine(bank)
       weight_up   = -1.0_dp * cosine(bank) * cosine(attack) - sin(sideslip(question)) * sine(bank) * sine(attack)

    end if planes

    surfaces: do item = 1, 3

       if (.not. has_surface(item)) cycle surfaces

       ! An upright fin has no lift where both sides are alike
       if (item < 3 .or. is_blended .or. .not. is_symmetric(question)) call add_lift(item, 1.0_dp)
       if (item < 3 .and. .not. is_symmetric(question)) call add_lift(item, -1.0_dp)

    end do surfaces

    drag = 1.0e-3_dp * pressure * thrust * flow_aft

    ! Where numbers are free the drag is in N. Its slope by them is
    ! small, and is weighed against laws whose numbers reach 30,000
    density = merge(1.0_dp, 1.0e3_dp, all(free_numbers == '')) * drag + circulation_laws

    ! The masses, with the engines in their middle. The payload is in
    ! the fuselage, or in the body of a blended wing
    engine_side   = shape_number('engine_side')
    engine_height = shape_number('engine_height')
    cabin_front   = shape_number(trim(merge('wing_front    ', 'fuselage_front', is_blended)))
    cabin_length  = shape_number(trim(merge('wing_length    ', 'fuselage_length', is_blended)))
    cabin_level   = shape_number(trim(merge('wing_level     ', 'fuselage_height', is_blended)))

    call density % add(design % unknown('nu_mass') * (mass - payload - engines - skin_mass * skin_thickness * skin_area))
    call density % add(design % unknown('nu_aft') * (mass_aft - payload * (cabin_front + shape_number('payload_place') * cabin_length) &
         & - engines * (shape_number('engine_front') + 0.5_dp * shape_number('engine_length')) - skin_mass * skin_thickness * skin_area_aft))
    call density % add(design % unknown('nu_up') * (mass_up - payload * cabin_level - engines * engine_height - skin_mass * skin_thickness * skin_area_up))

    ! The forces aft and up, and the moment that lifts the nose
    call density % add(design % unknown('nu_forward') * (forward + friction * skin_area * flow_aft + gravity * mass * weight_aft - thrust))
    call density % add(design % unknown('nu_upward') * (upward + friction * skin_area * flow_up + gravity * mass * weight_up))
    call density % add(design % unknown('nu_pitching') * (pitching + friction * (skin_area_up * flow_aft - skin_area_aft * flow_up) &
         & + gravity * (mass_up * weight_aft - mass_aft * weight_up) - engine_height * thrust))

    changes: if (is_symmetric(question)) then

       ! Their change with the angle of attack
       call density % add(design % unknown('mu_forward') * (forward_change - forward_slope + friction * skin_area * flow_up))
       call density % add(design % unknown('mu_upward') * (upward_change - upward_slope - friction * skin_area * flow_aft))
       call density % add(design % unknown('mu_pitching') * (pitching_change - pitching_slope + friction * (skin_area_up * flow_up + skin_area_aft * flow_aft)))
       deallocate(forward_slope, upward_slope, pitching_slope)

    else

       ! The force to starboard, and the moments that roll and yaw
       call density % add(design % unknown('nu_sideways') * (sideways + friction * sin(sideslip(question)) * skin_area + gravity * mass * weight_side))
       call density % add(design % unknown('nu_rolling') * (rolling - friction * sin(sideslip(question)) * skin_area_up - gravity * mass_up * weight_side))
       call density % add(design % unknown('nu_yawing') * (yawing + friction * sin(sideslip(question)) * skin_area_aft &
            & + gravity * mass_aft * weight_side - merge(1.0_dp, 0.0_dp, is_port(question)) * engine_side * thrust))
       deallocate(sideways, rolling, yawing, weight_side)

    end if changes

    ! What the stability lacks, times the change of the lift
    stability = least_stability * mean_chord * upward_change + pitching_change - (mass_up * forward_change - mass_aft * upward_change) / mass

    deallocate(forward, upward, pitching, circulation_laws, flow_aft, flow_up, weight_aft, weight_up)

  end subroutine state_flight

  !=====================================================================!
  ! Adds the law of the circulation of one side of a surface, and the
  ! force of the air on it with its moments. In a symmetric flight the
  ! side counts twice, and the changes with the attack are added.
  !=====================================================================!

  impure subroutine add_lift(item, side)

    integer         , intent(in)  :: item
    real(dp)        , intent(in)  :: side                                                                                                           ! 1 to starboard, -1 to port
    character(len=:), allocatable :: name                                                                                                           ! of the surface
    integer                       :: largest, step                                                                                                  ! of the sines
    class(field)    , allocatable :: span, distance, front, level, local_chord, thickness, front_slope, level_slope, chord_slope, thickness_slope   ! of each section
    class(field)    , allocatable :: aft, lateral, up                                                                                               ! the place of its quarter point
    class(field)    , allocatable :: line_aft, line_side, line_up                                                                                   ! the direction of the span
    class(field)    , allocatable :: normal_side, normal_up                                                                                         ! and that of the lift
    class(field)    , allocatable :: slope, incline, wing_span, angle, resistance, wake, measure
    class(field)    , allocatable :: lift, lift_change, downwash, downwash_change, air_side, air_up, force_aft, force_side, force_up

    name     = trim(surfaces(item))
    largest  = merge(23, 11, is_blended)
    step     = merge(2, 1, is_symmetric(question) .or. item == 3)
    span     = shape_number(name // '_span')
    distance = span * place

    call state_section(item, distance, front, level, local_chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    slope   = front_slope + 0.25_dp * chord_slope
    incline = root(1.0_dp + level_slope ** 2)
    aft     = front + 0.25_dp * local_chord

    ! The fin runs up, and its lift is to the side
    directions: if (is_upright(item)) then

       line_aft  = -1.0_dp * slope
       line_side = -side * level_slope
       line_up   = -1.0_dp * place ** 0
       lateral   = side * level
       up        = shape_number(name // '_root') + distance

    else

       line_aft  = side * slope
       line_side = place ** 0
       line_up   = side * level_slope
       lateral   = side * (shape_number(name // '_root') + distance)
       up        = 1.0_dp * level

    end if directions

    ! The lift is across the line, in the plane across the flight
    normal_side = -1.0_dp * line_up / incline
    normal_up   = line_side / incline

    ! The circulation, its downwash, and the angle to the air
    lift     = sine_place * series(name // '_lift_', 0, side * place, largest, step)
    downwash = series(name // '_lift_', 1, side * place, largest, step) / (4.0_dp * span)
    angle    = normal_up * flow_up + normal_side * sin(sideslip(question))

    ! The controls, and the wake of the wing at the tail
    controls: select case (item)
    case (1)

       ! Without a tail the outer wing is the elevator too
       if (.not. is_symmetric(question)) call angle % add(side * design % unknown('aileron') * place ** 2 * (1.5_dp - place))
       if (.not. has_surface(2)) call angle % add(elevator * place ** 2 * (1.5_dp - place))
       if (is_elastic(question)) call add_beam(trim(halves(merge(1, 2, side > 0))), span, aft, line_aft, normal_side, normal_up, incline, local_chord, thickness, lift, angle)

    case (2)

       wing_span = shape_number('wing_span')
       wake      = side * span / wing_span * place
       call angle % add(elevator)
       call downwash % add(series('wing_lift_', 1, wake, largest, step) / (2.0_dp * wing_span))

    case (3)
       if (.not. is_symmetric(question)) call angle % add(0.5_dp * design % unknown('rudder'))
    end select controls

    ! The circulation is that of the angle of the section to the air
    resistance = root(slope ** 2 + incline ** 2) / (2 * quarter_turn * incline * local_chord)
    call collect(circulation_laws, sine_place ** 2 * series(name // '_lambda_', 0, side * place, largest, step) * (resistance * lift + downwash - angle))

    ! The force, across the air and the line
    measure   = merge(2, 1, is_symmetric(question)) * quarter_turn * span * sine_place
    air_side  = sin(sideslip(question)) - normal_side * downwash
    air_up    = flow_up - normal_up * downwash
    force_aft = measure * lift * (line_up * air_side - line_side * air_up)
    force_up  = measure * lift * (line_side * flow_aft - line_aft * air_side)

    call collect(forward, force_aft)
    call collect(upward, force_up)
    call collect(pitching, up * force_aft - aft * force_up)

    planes: if (is_symmetric(question)) then

       ! The mean chord of the wing
       if (item == 1) call circulation_laws % add(design % unknown('nu_mean_chord') * (mean_chord - quarter_turn * sine_place * local_chord))

       ! The change of the forces with the angle of attack
       lift_change     = sine_place * series(name // '_change_', 0, place, largest, step)
       downwash_change = series(name // '_change_', 1, place, largest, step) / (4.0_dp * span)

       if (item == 2) call downwash_change % add(series('wing_change_', 1, wake, largest, step) / (2.0_dp * wing_span))

       call circulation_laws % add(sine_place ** 2 * series(name // '_mu_', 0, place, largest, step) * (resistance * lift_change + downwash_change - normal_up * flow_aft))

       deallocate(force_aft, force_up)
       force_aft = measure * (lift_change * (line_up * air_side - line_side * air_up) - lift * (line_up * normal_side * downwash_change + line_side * (flow_aft - normal_up * downwash_change)))
       force_up  = measure * (lift_change * (line_side * flow_aft - line_aft * air_side) + lift * (line_aft * normal_side * downwash_change - line_side * flow_up))
       call collect(forward_slope, force_aft)
       call collect(upward_slope, force_up)
       call collect(pitching_slope, up * force_aft - aft * force_up)

    else

       ! The force to starboard, and the moments that roll and yaw
       force_side = measure * lift * (line_aft * air_up - line_up * flow_aft)

       call collect(sideways, force_side)
       call collect(rolling, lateral * force_up - up * force_side)
       call collect(yawing, aft * force_side - lateral * force_aft)

    end if planes

  end subroutine add_lift

  !=====================================================================!
  ! States the laws of the wing as a beam of its own skin, held in the
  ! middle of the airplane, and adds to the angle of each section what
  ! the beam turns it. The deflections are small, and the load is that
  ! on the wing before it bends.
  !=====================================================================!

  impure subroutine add_beam(half, span, aft, line_aft, normal_side, normal_up, incline, local_chord, thickness, lift, angle)

    character(len=*), intent(in)    :: half          ! of the airplane, '_port' or blank
    class(field)    , intent(in)    :: span          ! of the wing
    class(field)    , intent(in)    :: aft           ! the line of the lift
    class(field)    , intent(in)    :: line_aft      ! how far aft that line runs, toward starboard
    class(field)    , intent(in)    :: normal_side   ! the direction of the lift, to starboard
    class(field)    , intent(in)    :: normal_up     ! and up
    class(field)    , intent(in)    :: incline       ! the length of a unit of the span across the flight
    class(field)    , intent(in)    :: local_chord   ! of each section
    class(field)    , intent(in)    :: thickness     ! of each section, over its chord
    class(field)    , intent(in)    :: lift          ! the circulation
    class(field)    , intent(inout) :: angle         ! of each section to the air
    class(field)    , allocatable   :: root_aft, root_level, tip_aft, tip_level, aft_run, length, measure, stretch, bending, air, weight, shear, moment, torque, tilt, twist, stress

    ! The axis, a straight line, and the stiffness that bends
    call state_axis(0.0_dp * span, root_aft, root_level)
    call state_axis(span, tip_aft, tip_level)

    aft_run = tip_aft - root_aft
    length  = root(aft_run ** 2 + span ** 2 + (tip_level - root_level) ** 2)
    bending = stiffness * 1.0e-3_dp * thickness ** 2 / 10.0_dp * skin_thickness * local_chord ** 3 * span / length
    stretch = quarter_turn * sine_place * length
    measure = quarter_turn * sine_place * span

    ! The load along the normal: the air, and the weight of two skins,
    ! whose thickness is in mm
    air    = lift * (incline * flow_aft + line_aft * (normal_side * flow_up - sin(sideslip(question)) * normal_up))
    weight = normal_up * weight_up

    if (.not. is_symmetric(question)) call weight % add(normal_side * weight_side)

    shear  = omega % unknown('shear' // half)
    moment = omega % unknown('moment' // half)
    torque = omega % unknown('torque' // half)
    tilt   = omega % unknown('tilt' // half)
    twist  = omega % unknown('twist' // half)

    ! From the tip, where x is 0: the load, summed
    call laws % add(omega % unknown('lambda_shear' // half) * omega % residual(shear % derivative(x) - measure * (air + 2 * skin_mass * gravity * skin_thickness * local_chord * weight)) &
         & + omega % unknown('lambda_moment' // half) * omega % residual(moment % derivative(x) - stretch * shear) &
         & + omega % unknown('lambda_torque' // half) * omega % residual(torque % derivative(x) - measure * air * (root_aft + aft_run * place - aft) * span / length))
    call laws % add(tip_section % unknown('tip_shear' // half) * tip_section % residual(shear))
    call laws % add(tip_section % unknown('tip_moment' // half) * tip_section % residual(moment))
    call laws % add(tip_section % unknown('tip_torque' // half) * tip_section % residual(torque))

    ! From the middle, where x is 1: the angles
    call laws % add(omega % unknown('lambda_tilt' // half) * omega % residual(tilt % derivative(x) + stretch * moment / bending))
    call laws % add(omega % unknown('lambda_twist' // half) * omega % residual(twist % derivative(x) + torsion_ratio * stretch * torque / bending))
    call laws % add(root_section % unknown('root_tilt' // half) * root_section % residual(tilt))
    call laws % add(root_section % unknown('root_twist' // half) * root_section % residual(twist))

    ! The square of the stress, over that of the largest allowed: the
    ! bending where a section is highest, and the torsion
    stress = (70.0e9_dp / largest_stress * 0.32476_dp * thickness * local_chord * moment / bending) ** 2 &
         & + 3.0_dp * (70.0e9_dp / largest_stress * 2 * quarter_turn / (16 * (1.0_dp + poisson)) * torsion_ratio * thickness * local_chord * torque / bending) ** 2

    ! It is a number where it is largest in the middle. In the blended
    ! wing it is not, and the number is the mean of its fourth power
    places: if (is_blended) then

       call laws % add(omega % unknown('lambda_stress' // half) * omega % residual(omega % unknown('stress' // half) - stress))
       call collect(circulation_laws, design % unknown('nu_stress_power' // half) * (design % unknown('stress_power' // half) - omega % unknown('stress' // half) ** 4))

    else
       call laws % add(root_section % unknown('root_stress' // half) * root_section % residual(design % unknown('stress_square' // half) - stress))
    end if places

    ! How far its tip goes up, and by how much it turns
    call collect(circulation_laws, design % unknown('nu_tip_rise' // half) * (design % unknown('tip_rise' // half) - stretch * tilt))
    call collect(circulation_laws, design % unknown('nu_tip_turn' // half) * (design % unknown('tip_turn' // half) - torsion_ratio * stretch * torque / bending))

    ! A wing that runs aft turns down where it bends up
    call angle % add(span / length * twist - aft_run / length * tilt)

  end subroutine add_beam

  !=====================================================================!
  ! The axis of the wing at a distance along its span, at 3/8 of the
  ! chord: how far aft it is, and how high.
  !=====================================================================!

  impure subroutine state_axis(distance, aft, level)

    class(field), intent(in)               :: distance
    class(field), allocatable, intent(out) :: aft, level
    class(field), allocatable              :: front, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope

    call state_section(1, distance, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    aft = front + 0.375_dp * chord

  end subroutine state_axis

  !=====================================================================!
  ! Prints the result of a question, and stops where it is not that of
  ! the reference.
  !=====================================================================!

  impure subroutine report()

    integer                       :: item
    logical                       :: is_given   ! the shape, so that the derivatives of the drag are asked
    real(dp)                      :: tip(3)     ! its rise in m, its turn in radians, and the largest stress
    real(dp)                      :: margin     ! of the stability
    character(len=:), allocatable :: half       ! of the airplane, '_port' or blank
    class(field)    , allocatable :: stress, amounts

    is_given         = all(free_numbers == '')
    flight_values    = 0.0_dp
    flight_values(1) = total(integral(drag, omega), former)

    values: do item = 1, 12

       if (is_symmetric(question) .and. item > 3 .and. item < 7) cycle values

       if (item < 7) flight_values(item + 1) = total(design % unknown(trim(balance(min(item, 6)))), former)
       if (item > 6 .and. is_given) flight_values(item + 1) = -total(design % unknown('kappa_' // trim(printed_numbers(max(item, 7) - 6))), former)
       if (item > 6 .and. .not. is_given) flight_values(item + 1) = total(design % unknown(trim(printed_numbers(max(item, 7) - 6))), former)

    end do values

    print '(a, i0, a, f13.8, a, 3f12.8)', ' flight ', question, '   drag', flight_values(1), '   attack, elevator and thrust', flight_values(2:4)
    print '(a, 3f12.8)', '   bank, aileron and rudder    ', flight_values(5:7)
    print '(a, 6f14.8)', merge('   the derivatives of the drag ', '   the places and the spans    ', is_given), flight_values(8:)

    ! How far the tip of the wing goes up, how much it turns, and the
    ! largest stress over the one allowed
    deflections: do item = 1, merge(merge(1, 2, is_symmetric(question)), 0, is_elastic(question))

       half = trim(halves(item))

       if (is_blended) stress = omega % unknown('stress' // half)
       if (.not. is_blended) stress = design % unknown('stress_square' // half)

       amounts = stress % value(former)
       tip     = [total(design % unknown('tip_rise' // half), former), total(design % unknown('tip_turn' // half), former), sqrt(maxval(amounts % values()))]
       print '(a, 3f12.8)', merge('   the tip goes up and turns by, and the stress', '   the same of the port half                   ', item == 1), tip

       if (any(abs(tip / tip_reference(:, item, question) - 1) > 1.0e-2_dp)) error stop ' FAIL : the bending of the wing'

    end do deflections

    ! How far behind the centre of the mass the lift of a change of the
    ! attack acts, over the mean chord
    margins: if (is_symmetric(question)) then

       margin = total(integral(least_stability - stability / (mean_chord * upward_change), omega), former)
       print '(a, f12.8)', '   the stability               ', margin

       if (is_blended .and. abs(margin - merge(-0.0455277_dp, 0.05_dp, is_given)) > 5.0e-4_dp) error stop ' FAIL : the stability of the blended airplane'

    end if margins

    shapes: do item = 1, count(free_numbers /= '')
       if (.not. any(printed_numbers == free_numbers(item))) print '(a, f14.8)', '   ' // free_numbers(item), total(design % unknown(trim(free_numbers(item))), former)
    end do shapes

    if (any(abs(flight_values - flight_reference(:, question)) > tolerance(:, question))) error stop ' FAIL : the balance of the airplane'

  end subroutine report

  !=====================================================================!
  ! The sum over the modes of a surface, each a function of the place
  ! cos(q): sin(m q) / sin(q), times m where the power is 1. With the
  ! step 2 the m are odd, and the two sides are alike.
  !=====================================================================!

  impure function series(name, power, given_place, largest, step) result(total)

    character(len=*), intent(in)  :: name      ! of the unknowns, before the number of the mode
    integer         , intent(in)  :: power     ! of m
    class(field)    , intent(in)  :: given_place
    integer         , intent(in)  :: largest   ! m
    integer         , intent(in)  :: step      ! of m
    class(field)    , allocatable :: total
    class(field)    , allocatable :: coefficient
    real(dp)                      :: factor(-1:largest, 0:largest)
    character(len=2)              :: digits
    integer                       :: mode, term

    ! Each function by the powers of 2 cos(q)
    factor       = 0.0_dp
    factor(0, 1) = 1.0_dp

    recurrence: do mode = 2, largest
       factor(0:, mode) = factor(:largest - 1, mode - 1) - factor(0:, mode - 2)
    end do recurrence

    powers: do term = 0, largest - 1, step
       modes: do mode = term + 1, largest, 2

          write(digits, '(i0)') mode
          call collect(coefficient, factor(term, mode) * real(mode, dp) ** power * design % unknown(name // trim(digits)))

       end do modes

       call collect(total, coefficient * (2.0_dp * given_place) ** term)
       deallocate(coefficient)

    end do powers

  end function series

  !=====================================================================!
  ! Adds a part to a sum, which starts with its first part.
  !=====================================================================!

  impure subroutine collect(total, part)

    class(field), allocatable, intent(inout) :: total
    class(field), intent(in)                 :: part

    parts: if (allocated(total)) then
       call total % add(part)
    else
       allocate(total, source = part)
    end if parts

  end subroutine collect

end program airplane
