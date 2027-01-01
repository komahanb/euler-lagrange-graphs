!=====================================================================!
! An airplane: its shape, its steady flight and its least drag, by the
! numbers of its parts. These are two round bodies, the fuselage and the
! engine, and four surfaces, the wing, the tail, the fin and the pylon
! that carries the engine. The station s goes from 0 at the nose of a
! body to 1 at its end, and its skin is a circle there, whose axis may
! rise toward the end:
!
!      sideways ** 2 + (height - rise s ** 6) ** 2 = radius ** 2 e,
!      e = (1 - (1 - s) ** p) (1 - s ** q) ** 3.
!
! The exponents p of the nose and q of the end are numbers of the body
! too: 12 and 8 for the fuselage, 24 and 5 for the engine.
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
! on the engine and ends below the wing. The joint is a field, the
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
! one more distance, a field too, at each angle a. An element of the
! covered skin is the element of the section of the surface, times the
! gradient of the law of the host over its slope along the span.
!
! The edge gives the length of the joint. Where the angle a turns by a
! little the edge moves by the d that leaves the law of the host at
! zero: minus the derivative of the law by a, over that by d.
!
! Newton starts from joints that are near: at the two edges and on the
! two faces of the section, the distance at which the law changes its
! sign is halved in 12 times from the span, and the start is the
! smooth curve through these four.
!
! Two questions are asked of the shape:
!
!      the volume, the skin and their derivatives by the 52 numbers,
!          each fixed by a law, whose multiplier is minus the
!          derivative;
!      the length and the radius of the fuselage with the least skin of
!          the airplane, for the same volume, with each joint at least
!          half as deep as the given one, as in the first library.
!
! In the second the volume is an integral of numbers and states, so its
! multiplier is a field of the objective. A shorter and wider
! fuselage has less skin, and what stops it is the rear edge of the
! tail, which has to stay inside. From the given airplane Newton left
! the shapes that have a joint, so a first stage states this one bound
! as a law, and the last states all twenty as inequalities.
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
! The law of the circulation is that no air goes through the section at
! three quarters of its chord. The air there is the stream, turned by
! the vortices of the lines: those along a line, and those that leave it
! aft where its circulation changes. By the law of Biot and Savart it
! is turned by the following flow:
!
!      flow = integral over y of
!                line flow lift + wake flow slope of lift.
!
! Here y covers a line, and the line flow and the wake flow are formulas
! of the two places. Far behind, a wake turns the air by twice the
! downwash above. This part is taken out of the integral, and what
! remains has no singular point. So the sweep, the chord and the
! distance from the wing to the tail count by the places alone, with no
! rule of their own.
!
! The wing and the fin meet their own flow, and the tail that of the
! wing too. The flow of the tail at the wing is left out: it would take
! 0.003 from the stability. The wake of the wing is taken in the plane
! of the tail.
!
! The elevator turns the whole tail, the ailerons turn the outer wing,
! one side up and the other down, and the rudder adds half its angle to
! the fin. The l_m are numbers, and so the law has one multiplier for
! each: it is stated times a sum of the same sines, summed along the
! span.
!
! Without friction the air gives the fuselage no force, but it turns it:
!
!      moment = k integral of (flow along) (flow across) d volume.
!
! Here k is a difference of added masses, across less along, for an
! ellipsoid of the same length and radius, by Lamb: 0.93. The flow of
! the wing is a part of the flow across: it goes up ahead of the wing
! and down behind it. Beside the wing no flow is assumed to go up. The
! moment takes 0.11 from the stability of the plain airplane. In a
! sideslip it turns the nose away from the wind, and the fin has to hold
! it. The engines, through which air goes, have none here.
!
! The density of the air is that of the air at rest. By the rule of
! Prandtl and Glauert its change would lower the drag by 0.13 per cent
! at 150 m/s, the stability by 0.004 and the angle of attack by 6 per
! cent. Shocks are left out, and at 230 m/s they can be on the wing.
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
! The wing keeps its shape in this change. With that of its twist, which
! the separate computation has, the stability would be larger by 0.009
! for the plain airplane and by 0.023 for the one with the long wing.
!
! The wing that bends is its own skin on ribs, clamped in the middle of
! the airplane. The ribs run along the flight and are square to the
! wing. Each keeps its section, which goes up and turns, and each point
! of the skin moves along the span by itself. So neither an axis nor a
! stiffness of the section is given. The skin has a strain across the
! ribs and a shear, and no stress along the ribs. The laws are one
! statement on the work in a virtual movement, that of the multipliers:
!
!      sum over the skin of thickness (stress virtual strain)
!          = the load times the virtual movement.
!
! A load does not turn a section when it acts at one certain point. In a
! thin closed skin of one thickness this is at about 0.14 of the chord,
! by the flow of its shear. The lift acts behind it, at a quarter of the
! chord, and turns the sections down. A wing that runs aft turns them
! down too, where it bends up. Both change the lift that bends the wing,
! and all is found at once. The load is that on the wing before it
! bends, and the deflections are small.
!
! In a wing of one thickness the stress is largest in the middle of the
! airplane, at 0.4 of a quarter turn from the front edge around the
! section, as the separate computation finds, so it is bounded there. In
! the blended wing it is largest about halfway along the span. The mean
! of its eighth power over the skin is bounded there, which is less than
! the largest, so the largest is printed beside it.
!
! The ribs are assumed, and their mass is not counted. With no strain
! along them, in place of no stress, the tip of the plain airplane would
! go up 8 per cent less. The skin cannot buckle here. A flat panel of 6
! mm, 0.6 m from rib to rib, does so at about 6.5 MPa, a sixteenth of
! the largest stress in the straight flight, so a real wing needs
! stringers.
!
! The blended airplane has no tail, so its outer wing is the elevator
! too. Its two fins lean outward and carry a part of the lift, and its
! payload is in the body of the wing. The chord falls fast beside that
! body, so 12 sines are taken in place of 6. It is not stable: the lift
! of a change of the attack acts ahead of the centre of the mass, by
! 0.013 of the mean chord.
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
! The least drag is 50.86 kN, in place of 59.64 kN. Eight bounds are
! reached: those of the chord, the taper, the two thicknesses of the
! wing, the skin, the stability, the volume, and the rear edge of the
! pylon in the engine. The span and the sweep are inside their bounds,
! and the drag changes little by them: it is 0.1 per cent larger at a
! span of 25.4 m and a sweep of 0.85, in place of 24.2 m and 1.02. The
! largest stress is 0.92 of the one allowed.
!
! Eleven questions are asked of the flight:
!
!      1  the drag, and its derivatives by the 52 numbers of the shape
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
! out. The drag is 2.6 times that of the sixth flight. The stress is 2.8
! times the one allowed: the skin of 6 mm is too thin for this turn.
!
! Where the air is from the side, each half of the wing bends by itself.
! With the air 5 degrees from port the tip to starboard goes up by 0.546
! m, the other by 0.465 m.
!
! After the first only some numbers are fields and the others are
! given, for the time. The least drag takes four stages. In the first
! its numbers are given. In the second the active bounds are laws in
! place of all but the first of them: the span is given in the ninth,
! the span and the sweep in the eleventh. The third adds the drag, and
! in the last all numbers are free and the bounds are inequalities. The
! ninth takes 6 steps and the eleventh 7.
!
! The second stage has no drag, so all multipliers are zero and Newton
! has the laws alone. So the least drag of the plain airplane with a
! chord of 8.5 m in place of 7.2 m takes 11 steps, and with a payload of
! 55 t it takes 9. At 165 m/s it takes 45, for the span ends 2 m from
! its start.
!
! The first library asks for a stability of 0.05. With 0.2 the tail is
! still shorter than its chord. A lifting line is a rough model of so
! short a surface, and nothing here limits the angle of the elevator, so
! the fifth result is that of this statement and not yet a tail to
! build.
!
! All of this is asked when the program has no arguments. With settings
! it states one airplane, any of its numbers changed, and one flight of
! it, and sends records to a page that draws them: the depth of each
! joint, the volume, the skin and the length of the joints, points of
! each skin, the balance and the wing along its span, each with its
! derivatives by the numbers. Where a number changes, the edge of a
! joint moves by minus the derivative of the law of the host by this
! number, over that by the edge, and the points of the skin with it.
! The settings can also ask for the least drag, by the ninth or the
! eleventh question, and the airplane that it gives is then stated.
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
! That of the flight takes the skin of these triangles and 30 sines
! whose law holds at as many places. For a wing that bends it cuts both
! skins of the wing in space into flat triangles, on the same ribs. With
! the few sines here the drag, the attack and the thrust are within 0.2
! per cent of it, the other angles within 6e-4 radians times the load
! factor, and each derivative within 1.2 per cent of the largest one of
! its part. The rise and the turn of the tip are within 1 part in 1,000
! where the shape is given. In the ninth flight each finds its own
! shape: the span is within 0.2 per cent, the skin within 0.5 and the
! rise within 0.4. The largest stress is within 1.5 per cent. It is
! looked for at 16 places of the span and 19 around the section. With
! four times as many each way that of the blended wing is within 0.05
! per cent.
!
! Both computations of the flight have one row of vortices for each
! surface, and assume no flow up between the edges of the wing. So a
! third one takes the wing and the tail with many rows along the chord,
! and the same fuselage. The stability is then 0.21 for the plain
! airplane, in place of 0.20 here, and 0.13 for the swept one, in place
! of 0.09, which is the largest difference.
!
! That the ribs are square to the wing is assumed too. On vertical ribs
! the tip of the plain airplane turns 2 per cent more, and that of the
! long wing 0.47 degrees in place of 0.30.
!
! It searches the eleventh shape by itself, by quadratic programs from a
! span of 27.0 m and a sweep of 0.84. It ends within 1 cm of the span,
! within 1 mm of the length and within 1 N of the drag. The sweep ends
! at 1.019 in place of 1.018, and the elevator 3e-4 radians apart. So
! the rise and the turn of the tip differ by 0.4 per cent there.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program airplane

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, exponential => exp, logarithm => log, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)
  use telemetry_link            , only : command, downlink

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
  real(dp)         , parameter :: blended_middle(4) = [36.0_dp, 6.0_dp, 0.26_dp, 12.0_dp]                                              ! its chord and width in m, its thickness, and how far it is ahead of the wing in m
  real(dp)                     :: given_middle(4)   = blended_middle                                                                   ! of the airplane that is stated

  ! The two round bodies
  integer         , parameter :: num_bodies                    = 2                                                                                                                                                                  ! the fuselage and the engine
  character(len=8), parameter :: bodies(num_bodies)            = [character(len=8) :: 'fuselage', 'engine']                                                                                                                         ! their names
  character(len=9), parameter :: body_numbers(8)               = [character(len=9) :: 'front', 'side', 'height', 'length', 'radius', 'rise', 'nose', 'end']                                                                         ! the names of their numbers
  real(dp)        , parameter :: body_multiplicity(num_bodies) = [1.0_dp, 2.0_dp]                                                                                                                                                   ! two, one on each side, or one
  real(dp)        , parameter :: plain_bodies(8, num_bodies)   = reshape([0.0_dp, 0.0_dp, 0.0_dp, 36.0_dp, 2.0_dp, 1.1_dp, 12.0_dp, 8.0_dp, 11.2_dp, 5.9_dp, -2.3_dp, 4.8_dp, 1.15_dp, 0.0_dp, 24.0_dp, 5.0_dp], [8, num_bodies])   ! in m, and the exponents of the two ends
  logical                     :: has_body(num_bodies)          = .true.                                                                                                                                                             ! whether the airplane has each
  real(dp)                    :: given_bodies(8, num_bodies)   = plain_bodies                                                                                                                                                       ! of the airplane that is stated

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
  integer         , parameter :: most_joints                   = 5                                                                            ! of a surface with a host
  integer                     :: num_joints                    = most_joints                                                                  ! of the airplane that is stated
  integer                     :: joint_surface(most_joints)    = [(min(item, num_surfaces), item = 1, most_joints)]                           ! the surface of each, the pylon twice
  character(len=8)            :: joint_host(most_joints)       = [character(len=8) :: 'fuselage', 'fuselage', 'fuselage', 'engine', 'wing']   ! and its host
  logical                     :: is_end(most_joints)           = [.false., .false., .false., .false., .true.]                                 ! whether the surface ends there
  real(dp)                    :: near_distance(4, most_joints) = 0.0_dp                                                                       ! of each joint along the span, in m, at the corners of the section
  real(dp)        , parameter :: corner_angles(4)              = [0.0_dp, 0.5_dp, 1.0_dp / 6.0_dp, -1.0_dp / 6.0_dp] * half_turn              ! at the two edges and where it is thickest
  character(len=8), parameter :: corners(4)                    = [character(len=8) :: 'leading', 'trailing', 'outer', 'inner']                ! their names

  ! The derivatives of the volume and of the skin, by the separate
  ! computation
  real(dp)                 , parameter           :: volume_body_reference(6, num_bodies)      = reshape([-0.5268103_dp, -8.7818032_dp, 1.0164700_dp, 8.6671715_dp, 318.5162547_dp, -0.9848718_dp, -0.2185897_dp, 0.0000000_dp, -0.7431169_dp, 5.4210954_dp, 45.8770057_dp, -0.0635340_dp], [6, num_bodies])                                                                                                                                                                                                                                                                                                                                                    ! in the order of body_numbers
  real(dp)                 , parameter           :: volume_surface_reference(9, num_surfaces) = reshape([0.0793092_dp, 7.0657706_dp, -2.4572029_dp, 3.3956204_dp, 12.6312310_dp, 61.4555284_dp, 0.4212869_dp, 0.0133328_dp, 227.0552835_dp, 0.3283185_dp, 1.5667451_dp, 0.5906019_dp, 1.0051111_dp, 2.4696760_dp, 6.6582991_dp, 0.2735308_dp, 0.5066898_dp, 27.6627413_dp, 0.1871228_dp, 1.8945469_dp, 0.0000000_dp, 1.1297875_dp, 2.0676332_dp, 8.4467484_dp, 0.1735043_dp, 0.0000000_dp, 35.2838058_dp, 0.1506495_dp, -0.3012990_dp, 0.1492875_dp, 0.0000000_dp, 0.5235110_dp, 1.0210259_dp, 0.0535621_dp, 0.1998973_dp, 5.5893072_dp], [9, num_surfaces])   ! in the order of surface_numbers
  real(dp)                 , parameter           :: drag_body_reference(6, num_bodies)        = reshape([0.1686412_dp, -1.4798088_dp, -0.0996097_dp, 0.3771815_dp, 5.3557775_dp, -0.2838682_dp, -0.0704113_dp, 0.0_dp, -0.3032488_dp, 0.3054331_dp, 1.9103300_dp, -0.0402160_dp], [6, num_bodies])                                                                                                                                                                                                                                                                                                                                                             ! in kN and the units of each number
  real(dp)                 , parameter           :: drag_surface_reference(9, num_surfaces)   = reshape([-0.3355367_dp, 1.0389990_dp, 0.0479981_dp, -0.6410530_dp, 1.1266046_dp, 7.3171900_dp, -2.6693813_dp, 3.2631548_dp, 0.1767132_dp, 0.0992102_dp, 0.4947060_dp, 0.1462301_dp, 0.3656241_dp, 0.5579021_dp, 1.8916217_dp, 0.0897556_dp, 0.4181611_dp, 0.0909985_dp, 0.0478260_dp, 0.3891714_dp, 0.0_dp, 0.3108842_dp, 0.3015229_dp, 1.6026733_dp, 0.0894475_dp, 0.0_dp, 0.0511036_dp, 0.0902705_dp, -0.1805411_dp, 0.0626990_dp, 0.0_dp, 0.1442841_dp, 0.2329205_dp, 0.0492298_dp, 0.0803922_dp, -0.3260960_dp], [9, num_surfaces])                        ! in the order of surface_numbers
  real(dp)                 , parameter           :: skin_body_reference(6, num_bodies)        = reshape([-4.190065_dp, -40.901174_dp, -3.069567_dp, 6.395200_dp, 146.523219_dp, -6.295965_dp, -3.082117_dp, 0.000000_dp, -8.027646_dp, 8.132767_dp, 54.188839_dp, -1.135587_dp], [6, num_bodies])                                                                                                                                                                                                                                                                                                                                                              ! in the order of body_numbers
  real(dp)                 , parameter           :: skin_surface_reference(9, num_surfaces)   = reshape([0.656275_dp, 25.908416_dp, 1.837572_dp, 18.114449_dp, 33.866332_dp, 245.241339_dp, 7.653408_dp, 76.236309_dp, 4.870881_dp, 2.946503_dp, 13.230449_dp, 3.889471_dp, 11.026875_dp, 14.902085_dp, 50.396840_dp, 3.201033_dp, 9.011194_dp, 2.423451_dp, 1.153372_dp, 10.402230_dp, 0.000000_dp, 8.231553_dp, 7.997398_dp, 42.444260_dp, 1.939593_dp, 0.000000_dp, 1.339853_dp, 2.516030_dp, -5.032060_dp, 1.762309_dp, 0.000000_dp, 4.041808_dp, 6.516459_dp, 1.360402_dp, 2.259621_dp, -9.170963_dp], [9, num_surfaces])                                 ! in the order of surface_numbers
  type(continuous_manifold)                      :: x_line, y_line, design
  type(downlink)                                 :: link                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       ! the file of the records
  class(manifold)          , allocatable, target :: reach, turn, square
  class(field)             , allocatable         :: x, y, volume, skin, joint_length, solution, former, guess
  class(lagrangian)        , allocatable         :: aircraft, problem
  integer                                        :: stage                                     = 4                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              ! of a question, one of four, which its header explains
  real(dp)                                       :: body_slope(8, num_bodies), surface_slope(9, num_surfaces)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  ! the derivatives of a quantity
  real(dp)                                       :: whole_volume, given_skin, given_depth(4, most_joints), stationary_values(3)

  ! The flight. Forces are divided by the density of the air times the
  ! square of the speed
  real(dp)         , parameter           :: quarter_turn                      = half_turn / 2                                                                                                                                                                                                                                                                                                   ! pi / 2
  real(dp)                               :: air_density                       = 0.9_dp                                                                                                                                                                                                                                                                                                          ! in kg / m ** 3
  real(dp)                               :: pressure                          = 0.9_dp * 150.0_dp ** 2                                                                                                                                                                                                                                                                                          ! the density of the air times the square of the speed, in N / m ** 2
  real(dp)                               :: gravity                           = 0.0_dp                                                                                                                                                                                                                                                                                                          ! the weight of a tonne over the pressure, times the load factor
  real(dp)         , parameter           :: friction                          = 0.003_dp / 2                                                                                                                                                                                                                                                                                                    ! the coefficient of the skin, over the pressure
  real(dp)         , parameter           :: skin_mass                         = 2.7e-3_dp                                                                                                                                                                                                                                                                                                       ! of the unit of area, in t / m ** 2, for each mm of its thickness
  real(dp)                               :: payload                           = 45.0_dp                                                                                                                                                                                                                                                                                                         ! its mass in t
  real(dp)                               :: given_place                       = 0.45_dp                                                                                                                                                                                                                                                                                                         ! of the payload, from the nose, over the length of its body
  real(dp)         , parameter           :: most_lift                         = 0.6_dp                                                                                                                                                                                                                                                                                                          ! the largest lift coefficient of the wing
  real(dp)                               :: engines                           = 5.0_dp                                                                                                                                                                                                                                                                                                          ! the mass of both in t
  real(dp)                               :: least_stability                   = 0.2_dp                                                                                                                                                                                                                                                                                                          ! allowed, over the mean chord
  real(dp)         , parameter           :: given_rudder                      = 0.05_dp                                                                                                                                                                                                                                                                                                         ! in radians, with one engine
  real(dp)         , parameter           :: young_modulus                     = 70.0e9_dp                                                                                                                                                                                                                                                                                                       ! of the skin, in N / m ** 2
  real(dp)         , parameter           :: poisson                           = 0.33_dp                                                                                                                                                                                                                                                                                                         ! the ratio of the skin
  real(dp)         , parameter           :: largest_stress                    = 350.0e6_dp / 3.75_dp                                                                                                                                                                                                                                                                                            ! allowed in the skin of the wing, in N / m ** 2
  real(dp)         , parameter           :: stress_angle                      = 0.4_dp                                                                                                                                                                                                                                                                                                          ! where the stress is largest around the section in the middle, of a quarter turn
  integer          , parameter           :: num_places                        = 17                                                                                                                                                                                                                                                                                                              ! along the span, in the report and in the records
  character(len=14)                      :: printed_numbers(6)                = [character(len=14) :: 'wing_front', 'tail_front', 'wing_span', 'tail_span', 'fin_span', 'skin_thickness']                                                                                                                                                                                                       ! of the shape, printed for each flight
  character(len=8) , parameter           :: balance(6)                        = ['attack  ', 'elevator', 'thrust  ', 'bank    ', 'aileron ', 'rudder  ']                                                                                                                                                                                                                                        ! the fields of the balance
  character(len=13), parameter           :: guess_names(9)                    = [character(len=13) :: 'attack', 'thrust', 'mass', 'mass_aft', 'wing_lift_1', 'skin_area', 'skin_area_aft', 'upward_change', 'wing_change_1']                                                                                                                                                                    ! the fields that need a first guess
  real(dp)         , parameter           :: guess_values(9, 2)                = reshape([0.08_dp, 1.6_dp, 62.0_dp, 1017.0_dp, 1.0_dp, 790.0_dp, 14900.0_dp, 380.0_dp, 12.0_dp, 0.025_dp, 3.0_dp, 79.0_dp, 1480.0_dp, 0.8_dp, 1790.0_dp, 37900.0_dp, 1300.0_dp, 27.0_dp], [9, 2])                                                                                                                ! of the plain airplane and of the blended one
  integer          , parameter           :: num_questions                     = 11                                                                                                                                                                                                                                                                                                              ! of the flight, each with a reference
  integer          , parameter           :: given_question                    = num_questions + 1                                                                                                                                                                                                                                                                                               ! the one of the settings
  logical                                :: is_symmetric(given_question)      = [.true., .false., .false., .false., .true., .true., .true., .false., .true., .true., .true., .true.]                                                                                                                                                                                                            ! about the middle
  integer                                :: flown_airplane(given_question)    = [(merge(1, num_airplanes, item < 10), item = 1, given_question)]                                                                                                                                                                                                                                                ! of the first library, in each question
  logical                                :: is_port(given_question)           = [(item == 3 .or. item == 4, item = 1, given_question)]                                                                                                                                                                                                                                                          ! whether the port engine runs alone
  logical                                :: is_elastic(given_question)        = [(item > 5, item = 1, given_question)]                                                                                                                                                                                                                                                                          ! whether the wing bends
  real(dp)                               :: sideslip(given_question)          = [(merge(quarter_turn / 18, 0.0_dp, item == 2 .or. item == 8), item = 1, given_question)]                                                                                                                                                                                                                        ! in radians
  real(dp)                               :: load_factor(given_question)       = [(merge(2.5_dp, 1.0_dp, item == 7), item = 1, given_question)]                                                                                                                                                                                                                                                  ! the lift over the weight
  class(manifold)  , allocatable, target :: omega, root_section, tip_section, root_edge, root_point
  class(field)     , allocatable         :: place, sine_place, attack, elevator, thrust, mass, mass_aft, mass_up, forward_change, upward_change, pitching_change
  class(field)     , allocatable         :: flow_aft, flow_up, weight_aft, weight_side, weight_up, skin_aft, skin_up, skin_area, skin_area_aft, skin_area_up, skin_thickness, skin_laws, skin_stress, skin_stress_port
  class(field)     , allocatable         :: forward, sideways, upward, rolling, pitching, yawing, forward_slope, upward_slope, pitching_slope, circulation_laws, flow_laws
  class(field)     , allocatable         :: drag, flight_laws, stability, mean_chord
  character(len=5) , parameter           :: halves(2)                         = [character(len=5) :: '', '_port']                                                                                                                                                                                                                                                                               ! of the airplane, at the end of the names of their fields
  integer                                :: first_stage                       = 4                                                                                                                                                                                                                                                                                                               ! of a question. Without free numbers it has the last one alone
  integer                                :: num_fixed(4)                      = [2, 1, 1, 0]                                                                                                                                                                                                                                                                                                    ! of the numbers that are free in the end, the first ones, in each stage
  integer                                :: question
  integer          , parameter           :: num_shape_numbers                 = 10                                                                                                                                                                                                                                                                                                              ! of the blended airplane, free in the last question
  character(len=17), parameter           :: shape_names(19)                   = [character(len=17) :: 'wing_span', 'wing_sweep', 'wing_chord', 'wing_taper', 'wing_thickness', 'wing_length', 'wing_width', 'wing_depth', 'skin_thickness', 'payload_place', 'fin_front', 'fin_root', 'fin_chord', 'pylon_front', 'pylon_root', 'pylon_span', 'pylon_chord', 'engine_front', 'engine_height']   ! these, and those that follow the wing
  real(dp)         , parameter           :: shape_values(19)                  = [24.2_dp, 1.02_dp, 6.0_dp, 0.33_dp, 0.16_dp, 35.6_dp, 7.7_dp, 0.26_dp, 2.0_dp, 0.38_dp, 21.8_dp, 0.074_dp, 5.39_dp, 25.3_dp, 0.2_dp, 2.22_dp, 4.06_dp, 25.2_dp, 2.72_dp]                                                                                                                                        ! where Newton starts
  real(dp)         , parameter           :: least_values(num_shape_numbers)   = [0.0_dp, 0.7_dp, 6.0_dp, 0.33_dp, 0.08_dp, 0.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.2_dp]                                                                                                                                                                                                                              ! allowed of each, 0 where there is none
  real(dp)         , parameter           :: largest_values(num_shape_numbers) = [31.8_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.16_dp, 0.0_dp, 0.0_dp, 0.26_dp, 0.0_dp, 0.7_dp]                                                                                                                                                                                                                             ! the same
  character(len=17)                      :: free_numbers(19)                  = ''                                                                                                                                                                                                                                                                                                              ! the names of the numbers that are free
  real(dp)                               :: start_values(19)                  = 0.0_dp                                                                                                                                                                                                                                                                                                          ! where Newton starts for each
  real(dp)                               :: given_sections(4, num_surfaces)                                                                                                                                                                                                                                                                                                                     ! of the wing where the fin and the pylon start: front, level, chord and height
  character(len=17)                      :: field_numbers(27)                 = ''                                                                                                                                                                                                                                                                                                              ! those of the shape that are fields, all of them when blank
  real(dp)                               :: given_thickness                   = 6.0_dp                                                                                                                                                                                                                                                                                                          ! of the skin, in mm

  ! The settings, and the numbers of the airplane that is stated
  logical                      :: is_given             = .false.           ! whether the settings state the airplane, and records are sent
  logical                      :: has_air              = .false.           ! whether its flight is asked
  integer                      :: num_numbers          = 0                 ! of the airplane, without those that its symmetry fixes
  character(len=17)            :: number_names(60)     = ''                ! their names, and then those of the others
  integer                      :: num_changes          = 0                 ! of the numbers
  integer                      :: changed_numbers(100) = 0                 ! the place of each in the names
  real(dp)                     :: changed_values(100)  = 0.0_dp            ! and its value
  integer          , parameter :: num_columns          = 16                ! of the points of a skin
  integer          , parameter :: num_rows             = 8                 ! the same, without its two ends
  character(len=1) , parameter :: axes(3)              = ['x', 'y', 'z']   ! aft, to starboard and up
  real(dp)                     :: flight_values(13), flight_reference(13, num_questions), tolerance(13, num_questions), tip_reference(3, 2, 6:num_questions)

  ! The square whose two coordinates cover each part of the airplane
  x      = x_line % coordinate('x')
  reach  = x_line % slice(x_line % inequality(-x) + x_line % inequality(x - 1.0_dp))
  y      = y_line % coordinate('y')
  turn   = y_line % slice(y_line % inequality(-y) + y_line % inequality(y - 1.0_dp))
  square = reach * turn

  allocate(square % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 4, 0, is_locked = .true.))

  ! The span of a surface in flight: the place is 0 at its root and 1 at
  ! its tip
  omega        = reach
  place        = cosine(quarter_turn * x)
  sine_place   = sine(quarter_turn * x)
  root_section = omega % slice(x - 1.0_dp)
  tip_section  = omega % slice(x)
  root_edge    = square % slice(x - 1.0_dp)
  root_point   = root_edge % slice(y - stress_angle)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0, is_locked = .true.))

  ! The fields that every flight has, with the mass in t
  attack          = design % field('attack')
  elevator        = design % field('elevator')
  thrust          = design % field('thrust')
  mass            = design % field('mass')
  mass_aft        = design % field('mass_aft')
  mass_up         = design % field('mass_up')
  forward_change  = design % field('forward_change')
  upward_change   = design % field('upward_change')
  pitching_change = design % field('pitching_change')
  skin_area       = design % field('skin_area')
  skin_area_aft   = design % field('skin_area_aft')
  skin_area_up    = design % field('skin_area_up')
  skin_thickness  = design % field('skin_thickness')
  mean_chord      = design % field('mean_chord')

  ! The references of the flights: the drag, the balance, and the
  ! derivatives of the drag or the shape
  flight_reference(:, 1)  = [34.56009668_dp, 0.08590586_dp, -0.02846252_dp, 1.71298833_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.3355367_dp, 0.09921022_dp, -0.64105296_dp, 0.36562407_dp, 0.31088422_dp, 0.74188263_dp]
  flight_reference(:, 2)  = [35.10256901_dp, 0.08651451_dp, -0.03039544_dp, 1.74661415_dp, -0.06316796_dp, 0.05487288_dp, -0.08836151_dp, -0.30742262_dp, 0.10178988_dp, -0.63105542_dp, 0.3808694_dp, 0.14953417_dp, 0.748323_dp]
  flight_reference(:, 3)  = [34.62631834_dp, 0.08588184_dp, -0.02840035_dp, 1.71626708_dp, -0.02203735_dp, 0.00481119_dp, 0.03150538_dp, -0.33636397_dp, 0.0997754_dp, -0.6438871_dp, 0.3672779_dp, 0.2902042_dp, 0.74566268_dp]
  flight_reference(:, 4)  = [34.13089722_dp, 0.08594789_dp, -0.0305813_dp, 1.69172096_dp, -0.02284_dp, 0.00395826_dp, 0.05_dp, 11.4_dp, 30.2_dp, 17.0_dp, 6.2_dp, 5.19646154_dp, 6.0_dp]
  flight_reference(:, 5)  = [33.34085721_dp, 0.09099437_dp, -0.08297623_dp, 1.65330201_dp, 0.0_dp, 0.0_dp, 0.0_dp, 12.49890062_dp, 30.2_dp, 17.0_dp, 3.12451165_dp, 7.0_dp, 6.0_dp]
  flight_reference(:, 6)  = [34.8225064_dp, 0.0954263859_dp, -0.0295845078_dp, 1.7274894_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.515561372_dp, 0.0918978264_dp, -0.629067372_dp, 0.337870816_dp, 0.321057575_dp, 0.717484379_dp]
  flight_reference(:, 7)  = [89.5228044_dp, 0.238479068_dp, -0.0657020383_dp, 4.54964122_dp, 0.0_dp, 0.0_dp, 0.0_dp, -3.62791026_dp, 0.0662657841_dp, -6.58495706_dp, 0.244103015_dp, 0.695899511_dp, 4.36281064_dp]
  flight_reference(:, 8)  = [35.3444526_dp, 0.0960231264_dp, -0.0315102213_dp, 1.76018081_dp, -0.0628054831_dp, 0.0579478797_dp, -0.0887302104_dp, -0.488365964_dp, 0.095401281_dp, -0.622582896_dp, 0.356203654_dp, 0.160497536_dp, 0.726551749_dp]
  flight_reference(:, 9)  = [35.3156807_dp, 0.0920040016_dp, -0.0361595214_dp, 1.75139152_dp, 0.0_dp, 0.0_dp, 0.0_dp, 11.4_dp, 30.2_dp, 19.164806_dp, 6.2_dp, 7.0_dp, 8.34058531_dp]
  flight_reference(:, 10) = [59.6407736_dp, 0.02808548_dp, 0.01857006_dp, 2.94638536_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.8099217_dp, 2.07918_dp, 0.64329_dp, 2.7111209_dp, 14.1727916_dp, 0.5914292_dp]
  flight_reference(:, 11) = [50.85593923_dp, 0.03812864_dp, -0.00390912_dp, 2.51323103_dp, 0.0_dp, 0.0_dp, 0.0_dp, 24.236707_dp, 6.0_dp, 35.555852_dp, 7.710879_dp, 0.26_dp, 2.0_dp]
  tip_reference(:, 1, 6)  = [0.507254984_dp, -0.0199583736_dp, 1.14776544_dp]
  tip_reference(:, 1, 7)  = [1.22486366_dp, -0.0481855797_dp, 2.76658663_dp]
  tip_reference(:, 1, 8)  = [0.545225134_dp, -0.021685458_dp, 1.1935879_dp]
  tip_reference(:, 2, 8)  = [0.464402129_dp, -0.0180236315_dp, 1.09110142_dp]
  tip_reference(:, 1, 9)  = [0.568306807_dp, -0.0195073749_dp, 1.0_dp]
  tip_reference(:, 1, 10) = [0.36366154_dp, -0.008573_dp, 0.45549032_dp]
  tip_reference(:, 1, 11) = [0.68133237_dp, -0.03162857_dp, 0.93667882_dp]

  ! What is allowed of each: of the drag, the attack, the thrust and the
  ! shape a part, of the other angles and of the derivatives a value,
  ! and so of all in the last flight
  tolerance         = 2.0e-3_dp * abs(flight_reference)
  tolerance(3, :)   = 6.0e-4_dp * load_factor(:num_questions)
  tolerance(5:7, :) = 6.0e-4_dp
  tolerance(8:, :3) = 1.0e-2_dp
  tolerance(8:, 6)  = 1.0e-2_dp
  tolerance(8:, 7)  = 1.0e-2_dp * maxval(abs(flight_reference(8:, 7)))
  tolerance(8:, 8)  = 1.0e-2_dp
  tolerance(8:, 9)  = 1.0e-2_dp * abs(flight_reference(8:, 9))
  tolerance(8:, 10) = 1.0e-2_dp * maxval(abs(flight_reference(8:, 10)))
  tolerance(:, 11)  = [2.0e-3_dp, 1.0e-4_dp, 3.0e-4_dp, 1.0e-3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0e-2_dp, 1.0e-6_dp, 1.0e-2_dp, 1.0e-2_dp, 1.0e-6_dp, 1.0e-6_dp]

  ! Without settings the program checks itself against its references.
  ! With them it states one airplane and sends its records
  purposes: if (command_argument_count() == 0) then

     call check_shape()
     call check_flights()
     call check_airplanes()
     call check_blended()
     print '(a)', ' PASS : an airplane by the contract'

  else

     call read_settings()
     call send_airplane()

  end if purposes

contains

  !=====================================================================!
  ! Asks the volume and the skin of the plain airplane, with their
  ! derivatives, and then the fuselage of the least skin.
  !=====================================================================!

  impure subroutine check_shape()

    call set_airplane()
    call find_starts()
    call state_airplane()
    call find_derivatives(volume)

    whole_volume = integral_value(volume, square)
    given_skin   = integral_value(skin, square)
    print '(a, 2f16.9)', ' the volume and the skin', whole_volume, given_skin

    if (abs(whole_volume / volume_reference(1) - 1) > 2.0e-4_dp) error stop ' FAIL : the volume of the airplane'
    if (abs(given_skin / skin_reference(1) - 1) > 2.0e-4_dp) error stop ' FAIL : the skin of the airplane'

    call print_derivatives('volume')

    if (any(abs(body_slope(:6, :) - volume_body_reference) > 1.0e-3_dp * max(1.0_dp, abs(volume_body_reference)))) error stop ' FAIL : the derivatives of the volume by the bodies'
    if (any(abs(surface_slope - volume_surface_reference) > 2.0e-4_dp * max(1.0_dp, abs(volume_surface_reference)))) error stop ' FAIL : the derivatives of the volume by the surfaces'

    ! The derivatives of the skin, from the same solution. Each is
    ! compared to 1 per cent of the largest one of its part
    call find_derivatives(skin)
    call print_derivatives('skin')

    if (any(abs(body_slope(:6, :) - skin_body_reference) > 1.0e-2_dp * spread(maxval(abs(skin_body_reference), 1), 1, 6))) error stop ' FAIL : the derivatives of the skin by the bodies'
    if (any(abs(surface_slope - skin_surface_reference) > 1.0e-2_dp * spread(maxval(abs(skin_surface_reference), 1), 1, 9))) error stop ' FAIL : the derivatives of the skin by the surfaces'

    call read_depths()

    ! The least skin with that volume, the length and the radius free.
    ! The stage before the last puts the rear edge of the tail at half
    ! its depth
    free_numbers(2:3) = [character(len=17) :: 'fuselage_length', 'fuselage_radius']

    stages: do stage = 3, 4

       deallocate(problem)
       problem = integral(skin + design % field('volume_multiplier') * (volume - whole_volume), square) + aircraft
       call fix_numbers()

       call bound_depths(2)

       call find_solution()

    end do stages

    free_numbers = ''

    stationary_values(1) = integral_value(skin, square)
    stationary_values(2) = number_value('fuselage_length')
    stationary_values(3) = number_value('fuselage_radius')
    print '(a, 2f15.8, a, 2f14.9)', ' the skin, given and least', given_skin, stationary_values(1), '   length and radius', stationary_values(2:)

    if (abs(stationary_values(1) / 792.9277441_dp - 1) > 2.0e-4_dp) error stop ' FAIL : the least skin'
    if (any(abs(stationary_values(2:) / [35.5800808_dp, 2.0114998_dp] - 1) > 1.0e-6_dp)) error stop ' FAIL : the fuselage of the least skin'

  end subroutine check_shape

  !=====================================================================!
  ! Asks the flights of the plain airplane.
  !=====================================================================!

  impure subroutine check_flights()

    flights: do question = 1, count(flown_airplane == 1)

       call ask_question()

       ! The derivatives of the drag by every number of the shape
       derivatives: if (question == 1) then

          call read_derivatives()
          call print_derivatives('drag')

          if (any(abs(body_slope(:6, :) - drag_body_reference) > 1.0e-2_dp * spread(maxval(abs(drag_body_reference), 1), 1, 6))) error stop ' FAIL : the derivatives of the drag by the bodies'
          if (any(abs(surface_slope - drag_surface_reference) > 1.0e-2_dp * spread(maxval(abs(drag_surface_reference), 1), 1, 9))) error stop ' FAIL : the derivatives of the drag by the surfaces'

       end if derivatives

    end do flights

    field_numbers = ''
    free_numbers  = ''

  end subroutine check_flights

  !=====================================================================!
  ! Asks the flights of the blended airplane, as given and with the
  ! least drag. It is the airplane that was stated last.
  !=====================================================================!

  impure subroutine check_blended()

    call read_depths()
    call read_sections()

    flights: do question = count(flown_airplane == 1) + 1, num_questions
       call ask_question()
    end do flights

  end subroutine check_blended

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
  ! The value of one number at the solution.
  !=====================================================================!

  impure function number_value(name) result(amount)

    character(len=*), intent(in) :: name
    real(dp)                     :: amount

    amount = total(design % field(trim(name)), former)

  end function number_value

  !=====================================================================!
  ! The integral of a quantity over a portion, at the solution.
  !=====================================================================!

  impure function integral_value(quantity, portion) result(amount)

    class(field)   , intent(in)         :: quantity
    class(manifold), intent(in), target :: portion
    real(dp)                            :: amount

    amount = total(integral(quantity, portion), former)

  end function integral_value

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
          given_depth(edge, part) = number_value(depth_name(edge, part))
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

       given_sections(:, part) = [integral_value(front, omega), integral_value(level, omega), integral_value(chord, omega), integral_value(height, omega)]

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
  ! of each field.
  !=====================================================================!

  impure subroutine state_airplane()

    integer                   :: part
    class(field), allocatable :: element, axial, sideways, height

    if (allocated(volume)) deallocate(volume, skin, skin_aft, skin_up, joint_length)

    volume       = 0.0_dp * x
    skin         = 0.0_dp * x
    skin_aft     = 0.0_dp * x
    skin_up      = 0.0_dp * x
    joint_length = 0.0_dp * x

    round_bodies: do part = 1, num_bodies

       if (.not. has_body(part)) cycle round_bodies

       call add_body(part)
       call state_body_skin(part, half_turn * (y - 0.5_dp), element, axial, sideways, height)
       call add_element(element, axial, height)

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

       if (.not. has_surface(part)) cycle skins

       call state_surface_skin(part, element, axial, sideways, height)
       call add_element(element, axial, height)

    end do skins

  end subroutine state_airplane

  !=====================================================================!
  ! Adds the volume of a round body.
  !=====================================================================!

  impure subroutine add_body(part)

    integer     , intent(in)  :: part
    class(field), allocatable :: angle, station, length, radius, profile, profile_slope

    length  = shape_number(trim(bodies(part)) // '_length')
    radius  = shape_number(trim(bodies(part)) // '_radius')
    angle   = half_turn / 2 * x
    station = cosine(angle) ** 2

    call state_profile(part, station, profile, profile_slope)
    call volume % add(body_multiplicity(part) * half_turn ** 2 * sine(angle) * cosine(angle) * length * radius ** 2 * profile)

  end subroutine add_body

  !=====================================================================!
  ! The profile of a round body at a station: the square of its radius
  ! over that of the largest circle, and its slope along the station.
  !=====================================================================!

  impure subroutine state_profile(part, station, profile, profile_slope)

    integer         , intent(in)               :: part
    class(field)    , intent(in)               :: station
    class(field)    , allocatable, intent(out) :: profile, profile_slope
    character(len=:), allocatable              :: name
    class(field)    , allocatable              :: nose, end_exponent, opening, closing

    name         = trim(bodies(part))
    nose         = shape_number(name // '_nose')
    end_exponent = shape_number(name // '_end')
    opening      = 1.0_dp - power(1.0_dp - station, nose)
    closing      = 1.0_dp - power(station, end_exponent)

    profile       = opening * closing ** 3
    profile_slope = nose * power(1.0_dp - station, nose - 1.0_dp) * closing ** 3 - 3.0_dp * end_exponent * opening * closing ** 2 * power(station, end_exponent - 1.0_dp)

  end subroutine state_profile

  !=====================================================================!
  ! The size of a base to the power of an exponent that is a field too.
  !=====================================================================!

  impure function power(base, exponent) result(raised)

    class(field), intent(in)  :: base, exponent
    class(field), allocatable :: raised

    raised = exponential(0.5_dp * exponent * logarithm(base ** 2))

  end function power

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
    joint       = square % field(label)
    angle       = half_turn / 2 * x
    sine_square = sine(angle) ** 2
    relative    = (2.0_dp * y - 1.0_dp) * sine(angle) * cosine(angle) ** 3

    call state_law(part, joint, sine_square, relative, axial, height, law, slope_aft, slope_sideways, slope_up)

    ! A sum of laws starts from its first
    sums: if (part == 1) then

       aircraft = square % field('lambda_' // label) * square % residual(law)
       guess    = square % residual(joint - start_distance(part, sine_square, relative))

    else

       call aircraft % add(square % field('lambda_' // label) * square % residual(law))
       call guess % add(square % residual(joint - start_distance(part, sine_square, relative)))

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
    call aircraft % add(design % field('nu_' // name) * design % residual(design % field(name) + law))
    call guess % add(design % residual(design % field(name) - 1.0_dp))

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
    class(field)    , allocatable              :: length, radius, rise, station, profile, profile_slope, lateral, upright

    name    = trim(bodies(body))
    length  = shape_number(name // '_length')
    radius  = shape_number(name // '_radius')
    rise    = shape_number(name // '_rise')
    station = (axial - shape_number(name // '_front')) / length
    lateral = sideways - shape_number(name // '_side')
    upright = height - shape_number(name // '_height') - rise * station ** 6
    call state_profile(body, station, profile, profile_slope)

    law = lateral ** 2 + upright ** 2 - radius ** 2 * profile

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
  ! States the skin of a round body: a point of it, at the angle from
  ! its side, and twice the element of its half on that side. The
  ! stations are closer at the nose and at the end, where the radius
  ! falls to zero as a power below 2 of the distance.
  !=====================================================================!

  impure subroutine state_body_skin(part, angle, element, axial, sideways, height)

    integer         , intent(in)               :: part
    class(field)    , intent(in)               :: angle
    class(field)    , allocatable, intent(out) :: element, axial, sideways, height
    character(len=:), allocatable              :: name
    class(field)    , allocatable              :: station, stretch, profile, profile_slope, length, radius, rise

    name    = trim(bodies(part))
    length  = shape_number(name // '_length')
    radius  = shape_number(name // '_radius')
    rise    = shape_number(name // '_rise')
    station = cosine(half_turn / 2 * x) ** 2
    stretch = half_turn * sine(half_turn / 2 * x) * cosine(half_turn / 2 * x)

    call state_profile(part, station, profile, profile_slope)

    axial    = shape_number(name // '_front') + length * station
    sideways = shape_number(name // '_side') + radius * root(profile) * cosine(angle)
    height   = shape_number(name // '_height') + rise * station ** 6 + radius * root(profile) * sine(angle)
    element  = body_multiplicity(part) * 2 * half_turn * stretch * radius &
         & * root(length ** 2 * profile + (radius * profile_slope / 2.0_dp + 6.0_dp * rise * station ** 5 * root(profile) * sine(angle)) ** 2)

  end subroutine state_body_skin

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
  ! Adds the edge of a joint, and its length. The edge turns with the
  ! angle around the surface, and moves along the span so that the law
  ! of the host stays zero.
  !=====================================================================!

  impure subroutine add_edge(part)

    integer     , intent(in)  :: part
    class(field), allocatable :: angle, edge, law, slope_aft, slope_sideways, slope_up, chord, thickness, aft_slope, lateral_slope, crossing, axial_turn, lateral_turn, advance

    call state_edge(part, edge, law, slope_aft, slope_sideways, slope_up)
    call aircraft % add(reach % field('lambda_' // edge_name(part)) * reach % residual(law))

    angle = half_turn * (x - 0.5_dp)
    call guess % add(reach % residual(edge - start_distance(part, sine(angle) ** 2, sine(angle) * cosine(angle) ** 3)))
    call state_crossing(part, edge, sine(angle) ** 2, sine(angle) * cosine(angle) ** 3, slope_aft, slope_sideways, slope_up, chord, thickness, aft_slope, lateral_slope, crossing)

    call state_turn(angle, chord, thickness, axial_turn, lateral_turn)

    directions: if (is_upright(joint_surface(part))) then
       advance = -1.0_dp * (slope_aft * axial_turn + slope_sideways * lateral_turn) / crossing
    else
       advance = -1.0_dp * (slope_aft * axial_turn + slope_up * lateral_turn) / crossing
    end if directions

    call joint_length % add(surface_multiplicity(joint_surface(part)) * half_turn * root((axial_turn + aft_slope * advance) ** 2 + (lateral_turn + lateral_slope * advance) ** 2 + advance ** 2))

  end subroutine add_edge

  !=====================================================================!
  ! The name of the edge of a joint.
  !=====================================================================!

  pure function edge_name(part) result(name)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: name

    name = trim(surfaces(joint_surface(part))) // '_' // trim(joint_host(part)) // '_edge'

  end function edge_name

  !=====================================================================!
  ! States the edge of a joint: the distance along the span at which
  ! the surface meets the skin of its host, at each angle around it, and
  ! the law of the host there with its gradient.
  !=====================================================================!

  impure subroutine state_edge(part, edge, law, slope_aft, slope_sideways, slope_up)

    integer     , intent(in)               :: part
    class(field), allocatable, intent(out) :: edge, law, slope_aft, slope_sideways, slope_up
    class(field), allocatable              :: angle, axial, height

    angle = half_turn * (x - 0.5_dp)
    edge  = reach % field(edge_name(part))
    call state_law(part, edge, sine(angle) ** 2, sine(angle) * cosine(angle) ** 3, axial, height, law, slope_aft, slope_sideways, slope_up)

  end subroutine state_edge

  !=====================================================================!
  ! States how the point of a surface moves along its span, at one part
  ! of its section, and how the law of the host changes with it.
  !=====================================================================!

  impure subroutine state_crossing(part, distance, sine_square, relative, slope_aft, slope_sideways, slope_up, chord, thickness, aft_slope, lateral_slope, crossing)

    integer     , intent(in)               :: part
    class(field), intent(in)               :: distance, sine_square, relative, slope_aft, slope_sideways, slope_up
    class(field), allocatable, intent(out) :: chord, thickness, aft_slope, lateral_slope, crossing
    class(field), allocatable              :: front, level, front_slope, level_slope, chord_slope, thickness_slope

    call state_section(joint_surface(part), distance, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    aft_slope     = front_slope + chord_slope * sine_square
    lateral_slope = level_slope + (chord_slope * thickness + chord * thickness_slope) * relative

    directions: if (is_upright(joint_surface(part))) then
       crossing = slope_aft * aft_slope + slope_sideways * lateral_slope + slope_up
    else
       crossing = slope_aft * aft_slope + slope_up * lateral_slope + slope_sideways
    end if directions

  end subroutine state_crossing

  !=====================================================================!
  ! Finds where Newton starts for each joint: the distances at which
  ! the four corners of the section cross the skin of the host, to a
  ! part of the span, by halving it.
  !=====================================================================!

  impure subroutine find_starts()

    real(dp) :: ends(2)   ! of the part of the span that has the crossing, the first inside the host
    integer  :: part, edge, halving

    joints: do part = 1, num_joints
       edges: do edge = 1, 4

          ends = given_surfaces(4, joint_surface(part)) * merge([0.999_dp, 0.0_dp], [0.0_dp, 1.0_dp], is_end(part))

          halvings: do halving = 1, 12
             ends(merge(1, 2, host_law(part, sum(ends) / 2, corner_angles(edge)) < 0.0_dp)) = sum(ends) / 2
          end do halvings

          near_distance(edge, part) = sum(ends) / 2

       end do edges
    end do joints

  end subroutine find_starts

  !=====================================================================!
  ! The law of the host of a joint for given numbers, at a distance
  ! along the span of the surface and an angle around its section.
  !=====================================================================!

  impure function host_law(part, distance, angle) result(amount)

    integer          , intent(in)  :: part
    real(dp)         , intent(in)  :: distance, angle
    real(dp)                       :: amount
    class(field)     , allocatable :: axial, height, law, slope_aft, slope_sideways, slope_up, unit
    class(lagrangian), allocatable :: unit_law
    character(len=17)              :: former_numbers(size(field_numbers))
    integer                        :: body      ! the host, or 0 for a wing
    real(dp)                       :: station   ! along the body, from 0 at the nose to 1 at the end

    ! The numbers are given ones here, and not fields
    former_numbers = field_numbers
    field_numbers  = 'none'
    call state_law(part, distance * x ** 0, sin(angle) ** 2 * x ** 0, sin(angle) * cos(angle) ** 3 * x ** 0, axial, height, law, slope_aft, slope_sideways, slope_up)

    field_numbers = former_numbers

    ! It reads no field, so any solution gives its value
    unit_law = omega % field('lambda_unit') * omega % residual(omega % field('unit') - 1.0_dp)
    call unit_law % add(integral(omega % field('unit'), omega))
    unit   = unit_law % fields()
    amount = total(integral(law, omega), unit)

    ! A round body has no point beyond its two ends, whatever its
    ! expression is there
    body = findloc(bodies, joint_host(part), 1)

    ends: if (body > 0) then

       station = (total(integral(axial, omega), unit) - given_bodies(1, body)) / given_bodies(4, body)

       if (abs(station - 0.5_dp) > 0.5_dp) amount = max(amount, abs(station - 0.5_dp) - 0.5_dp)

    end if ends

  end function host_law

  !=====================================================================!
  ! Where Newton starts for a joint: the distances of the four corners,
  ! joined over the section.
  !=====================================================================!

  impure function start_distance(part, sine_square, relative) result(distance)

    integer     , intent(in)  :: part
    class(field), intent(in)  :: sine_square, relative
    class(field), allocatable :: distance

    associate (near => near_distance(:, part))

      distance = near(1) + (near(2) - near(1)) * sine_square + (near(3) - near(4)) / (2 * sin(corner_angles(3)) * cos(corner_angles(3)) ** 3) * relative &
           & + ((near(3) + near(4)) / 2 - near(1) - (near(2) - near(1)) / 4) * 16 / 3.0_dp * sine_square * (1.0_dp - sine_square)

    end associate

  end function start_distance

  !=====================================================================!
  ! States the skin of a surface outside its hosts: a point of it, and
  ! its element. A surface with a tip goes from the edge of its joint to
  ! the tip, where y is zero and its thickness falls to zero; the pylon
  ! goes from one edge to the other.
  !=====================================================================!

  impure subroutine state_surface_skin(part, element, axial, sideways, height)

    integer         , intent(in)               :: part
    class(field)    , allocatable, intent(out) :: element, axial, sideways, height
    character(len=:), allocatable              :: name
    integer                                    :: first, last
    class(field)    , allocatable              :: angle, edge, span, distance, stretch, closing, closing_slope, outside, place, half_thickness, axial_turn, lateral_turn, axial_slope, lateral_slope, across, along
    class(field)    , allocatable              :: front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope

    name  = trim(surfaces(part))
    span  = shape_number(name // '_span')
    first = findloc(joint_surface(:num_joints), part, 1)
    last  = findloc(joint_surface(:num_joints), part, 1, back = .true.)

    ! A blended wing has no joint, and starts in the middle
    if (first > 0) edge = reach % field(edge_name(first))
    if (first == 0) edge = 0.0_dp * x

    ends: if (first == last) then

       outside       = 1.0_dp - edge / span
       place         = 1.0_dp - 2.0_dp * outside * sine(half_turn / 4 * y) ** 2
       distance      = span * place
       stretch       = half_turn / 2 * span * outside * sine(half_turn / 2 * y)
       closing       = sine(half_turn / 4 * y) * root(2.0_dp * outside * (1.0_dp + place) * (1.0_dp + place ** 2) * (1.0_dp + place ** 4))
       closing_slope = -4.0_dp * half_turn * place ** 7 * outside * cosine(half_turn / 4 * y) / root(2.0_dp * outside * (1.0_dp + place) * (1.0_dp + place ** 2) * (1.0_dp + place ** 4))

    else

       outside       = reach % field(edge_name(last)) - edge
       distance      = edge + outside * y
       stretch       = 1.0_dp * outside
       closing       = y ** 0
       closing_slope = 0.0_dp * y

    end if ends

    ! The skin turns with the angle and moves with the distance
    call state_section(part, distance, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    angle = half_turn * (x - 0.5_dp)
    call state_directions(angle, stretch, closing, closing_slope, front_slope, chord, thickness, chord_slope, thickness_slope, half_thickness, axial_turn, lateral_turn, axial_slope, lateral_slope)
    call lateral_slope % add(stretch * level_slope)

    axial   = front + chord * sine(angle) ** 2
    element = surface_multiplicity(part) * half_turn * root(stretch ** 2 * (axial_turn ** 2 + lateral_turn ** 2) + (axial_turn * lateral_slope - axial_slope * lateral_turn) ** 2)

    ! Up and sideways change places for a surface whose span goes up
    across = level + half_thickness
    along  = shape_number(name // '_root') + distance

    directions: if (is_upright(part)) then

       sideways = across
       height   = along

    else

       sideways = along
       height   = across

    end if directions

  end subroutine state_surface_skin

  !=====================================================================!
  ! The half thickness of a surface at an angle around its section, and
  ! the two directions of its skin there, aft and across: with the
  ! angle, and with the coordinate along the span.
  !=====================================================================!

  impure subroutine state_directions(angle, stretch, closing, closing_slope, front_slope, chord, thickness, chord_slope, thickness_slope, height, axial_turn, height_turn, axial_slope, height_slope)

    class(field), intent(in)               :: angle                                       ! around the section
    class(field), intent(in)               :: stretch, closing                            ! the length along the span by the coordinate, and how far the section is open
    class(field), intent(in)               :: closing_slope                               ! by the coordinate
    class(field), intent(in)               :: chord, thickness                            ! of the section
    class(field), intent(in)               :: front_slope, chord_slope, thickness_slope   ! along the span
    class(field), allocatable, intent(out) :: height, axial_turn, height_turn, axial_slope, height_slope
    class(field), allocatable              :: relative

    relative     = sine(angle) * cosine(angle) ** 3
    height       = chord * thickness * relative * closing
    axial_slope  = stretch * (front_slope + chord_slope * sine(angle) ** 2)
    height_slope = stretch * (chord_slope * thickness + chord * thickness_slope) * relative * closing + chord * thickness * relative * closing_slope

    call state_turn(angle, chord, thickness * closing, axial_turn, height_turn)

  end subroutine state_directions

  !=====================================================================!
  ! How the skin of a section runs with the angle around it, aft and
  ! across.
  !=====================================================================!

  impure subroutine state_turn(angle, chord, thickness, axial_turn, height_turn)

    class(field), intent(in)               :: angle, chord, thickness
    class(field), allocatable, intent(out) :: axial_turn, height_turn

    axial_turn  = 2.0_dp * chord * sine(angle) * cosine(angle)
    height_turn = chord * thickness * (cosine(angle) ** 4 - 3.0_dp * sine(angle) ** 2 * cosine(angle) ** 2)

  end subroutine state_turn

  !=====================================================================!
  ! Takes off the skin of a host inside the joint. An element of it is
  ! the element of the section of the surface times the gradient of the
  ! law of the host over the slope of this law along the span.
  !=====================================================================!

  impure subroutine add_covered_skin(part)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: name
    class(field)    , allocatable :: angle, sine_square, relative, joint, axial, height, law, chord, thickness, slope_aft, slope_sideways, slope_up, aft_slope, lateral_slope, crossing

    name        = trim(surfaces(joint_surface(part)))
    joint       = square % field(name // '_' // trim(joint_host(part)))
    angle       = half_turn / 2 * x
    sine_square = sine(angle) ** 2
    relative    = (2.0_dp * y - 1.0_dp) * sine(angle) * cosine(angle) ** 3

    ! The slope of the law along the span is positive on the way out
    call state_law(part, joint, sine_square, relative, axial, height, law, slope_aft, slope_sideways, slope_up)
    call state_crossing(part, joint, sine_square, relative, slope_aft, slope_sideways, slope_up, chord, thickness, aft_slope, lateral_slope, crossing)
    call add_element(merge(1.0_dp, -1.0_dp, is_end(part)) * surface_multiplicity(joint_surface(part)) * 2 * half_turn * chord ** 2 * thickness * sine_square * cosine(angle) ** 4 &
         & * root(slope_aft ** 2 + slope_sideways ** 2 + slope_up ** 2) / crossing, axial, height)

  end subroutine add_covered_skin

  !=====================================================================!
  ! Fixes the numbers of the airplane at the given ones, by a law each.
  ! The length and the radius of the fuselage may be free.
  !=====================================================================!

  impure subroutine fix_numbers()

    integer :: entry

    numbers: do entry = 1, count(number_names /= '')
       call fix_number(trim(number_names(entry)), given_number(number_names(entry)))
    end do numbers

  end subroutine fix_numbers

  !=====================================================================!
  ! Fixes one number by a law, which is also its guess.
  !=====================================================================!

  impure subroutine fix_number(name, given)

    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: given
    integer                      :: entry

    if (.not. is_field(name)) return

    entry = findloc(free_numbers == name, .true., 1)

    ! The guess has the number at its start already
    freedom: if (entry == 0) then

       call guess % add(design % residual(design % field(name) - given))
       call problem % add(design % field('kappa_' // name) * design % residual(design % field(name) - given))

    else if (entry <= num_fixed(stage)) then
       call problem % add(design % field('kappa_' // name) * design % residual(design % field(name) - start_values(entry)))
    end if freedom

  end subroutine fix_number

  !=====================================================================!
  ! Bounds a quantity, which is at most zero: by an inequality in the
  ! last stage, and by a law in the two before where it is at its bound.
  !=====================================================================!

  impure subroutine add_bound(name, excess, is_active)

    character(len=*), intent(in) :: name
    class(field)    , intent(in) :: excess
    logical         , intent(in) :: is_active

    if (any(stage == [2, 3]) .and. is_active) call problem % add(design % field('bound_' // trim(name)) * design % residual(excess))
    if (stage == 4) call problem % add(design % field('bound_' // trim(name)) * design % inequality(excess))

    ! After the last stage the settings ask what each bound became
    records: if (stage > 4) then

       call link % begin('constraint')
       call link % put('name', trim(name))
       call link % put('value', integral_value(excess, omega))
       call link % put('multiplier', number_value('bound_' // trim(name)))
       call link % send()

    end if records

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
          call add_bound(depth_name(edge, part), 0.5_dp - design % field(depth_name(edge, part)) / given_depth(edge, part), part == active_part .and. edge == 2)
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

    problem = integral(quantity, square) + aircraft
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

    solution = problem % fields()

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
       body_entries: do entry = 1, size(body_numbers)
          if (has_body(part)) body_slope(entry, part) = number_slope(trim(bodies(part)) // '_' // body_numbers(entry))
       end do body_entries
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       surface_entries: do entry = 1, 9
          if (has_surface(part)) surface_slope(entry, part) = number_slope(trim(surfaces(part)) // '_' // surface_numbers(entry))
       end do surface_entries
    end do all_surfaces

  end subroutine read_derivatives

  !=====================================================================!
  ! The derivative of the objective by one number of the airplane: minus
  ! the multiplier of the law that gives its value.
  !=====================================================================!

  impure function number_slope(name) result(slope)

    character(len=*), intent(in) :: name
    real(dp)                     :: slope

    slope = -number_value('kappa_' // trim(name))

  end function number_slope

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

       deallocate(aircraft, guess, former)
       call set_airplane()
       call find_starts()
       call state_airplane()
       call find_derivatives(volume)

       whole_volume = integral_value(volume, square)
       growth       = sum(given_bodies(:6, :) * body_slope(:6, :)) + sum(given_surfaces * surface_slope)

       middle: do entry = 1, 4
          if (is_blended) growth = growth + given_middle(entry) * number_slope(middle_numbers(entry))
       end do middle

       print '(a, 2f16.7)', ' the volume and its growth, ' // airplanes(given_airplane), whole_volume, growth

       given_skin = integral_value(skin, square)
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
       call set_number('fuselage_radius', 2.9_dp)
       call set_number('fuselage_nose', 9.0_dp)
       call set_number('fuselage_end', 6.0_dp)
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

       given_bodies(:6, 2)  = [25.5_dp, 2.6_dp, 2.7_dp, 5.4_dp, 1.3_dp, 0.0_dp]
       given_surfaces(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp, 30.0_dp, 12.0_dp, 0.33_dp, 0.7_dp, 0.05_dp, 0.16_dp]
       given_surfaces(:, 3) = [22.5_dp, 0.1_dp, 6.0_dp, 5.0_dp, 5.0_dp, 0.4_dp, 0.8_dp, 0.2_dp, 0.16_dp]
       given_surfaces(:, 4) = [25.6_dp, 0.2_dp, 2.6_dp, 2.2_dp, 4.0_dp, 1.0_dp, 0.3_dp, 0.0_dp, 0.13_dp]

       ! The blend turns fast across the wing, and needs more cells
       deallocate(square % basis)
       allocate(square % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 4, 0, is_locked = .true.))
       deallocate(omega % basis)
       allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 6, 0, is_locked = .true.))

       printed_numbers = [character(len=14) :: 'wing_span', 'wing_chord', 'wing_length', 'wing_width', 'wing_depth', 'skin_thickness']

    end if changes

    call read_names()

    ! The numbers that the settings change
    new_values: do item = 1, num_changes
       call set_number(trim(number_names(changed_numbers(item))), changed_values(item))
    end do new_values

  end subroutine set_airplane

  !=====================================================================!
  ! Whether a number of the shape is a field, so that a derivative
  ! by it is computed. Only the first flight asks for all of them.
  !=====================================================================!

  pure logical function is_field(name)

    character(len=*), intent(in) :: name

    is_field = all(field_numbers == '') .or. any(field_numbers == name)

  end function is_field

  !=====================================================================!
  ! A number of the shape: a field, or its given value.
  !=====================================================================!

  impure function shape_number(name) result(number)

    character(len=*), intent(in)  :: name
    class(field)    , allocatable :: number

    if (is_field(name)) number = design % field(name)
    if (.not. is_field(name)) number = given_number(name) * x ** 0

  end function shape_number

  !=====================================================================!
  ! The value of one number of the airplane that is stated.
  !=====================================================================!

  pure function given_number(name) result(given)

    character(len=*), intent(in) :: name
    real(dp)                     :: given
    integer                      :: part

    given = 0.0_dp

    round_bodies: do part = 1, num_bodies
       given = given + sum(given_bodies(:, part), trim(bodies(part)) // '_' // body_numbers == name)
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       given = given + sum(given_surfaces(:, part), trim(surfaces(part)) // '_' // surface_numbers == name)
    end do all_surfaces

    given = given + sum(given_middle, middle_numbers == name)

    if (name == 'payload_place') given = given_place

    if (name == 'skin_thickness') given = given_thickness

  end function given_number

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

    where (middle_numbers == name) given_middle = given

    if (name == 'payload_place') given_place = given

    if (name == 'skin_thickness') given_thickness = given

  end subroutine set_number

  !=====================================================================!
  ! States the shape again, the laws of its skin in flight, and the
  ! first guess of the flight.
  !=====================================================================!

  impure subroutine state_guess()

    integer :: item

    if (allocated(problem)) deallocate(problem)
    if (allocated(former)) deallocate(former)

    deallocate(aircraft, guess)

    if (allocated(skin_laws)) deallocate(skin_laws)

    call state_airplane()

    ! The area of the skin and its moments, as numbers of the design
    skin_laws = design % field('nu_skin') * (skin_area - skin)
    call skin_laws % add(design % field('nu_skin_aft') * (skin_area_aft - skin_aft))
    call skin_laws % add(design % field('nu_skin_up') * (skin_area_up - skin_up))

    ! Only a symmetric flight has the changes with the attack
    numbers: do item = 1, merge(9, 7, is_symmetric(question))
       call guess % add(design % residual(design % field(trim(guess_names(item))) - guess_values(item, merge(2, 1, is_blended))))
    end do numbers

    starts: do item = 1, count(free_numbers /= '')
       call guess % add(design % residual(design % field(trim(free_numbers(item))) - start_values(item)))
    end do starts

    ! The volume, where the shape is free and has to keep it
    if (question == num_questions) call skin_laws % add(design % field('nu_volume') * (design % field('volume') - volume))

  end subroutine state_guess

  !=====================================================================!
  ! Finds one flight, and compares it with its reference. Where numbers
  ! are free, four stages follow each other, each from the solution of
  ! the one before:
  !
  !   1   the laws of the flight, with these numbers given
  !   2   the active bounds as laws, in place of all but the first given
  !       numbers
  !   3   the drag is added, which gives the multipliers
  !   4   all these numbers are free, and the bounds are inequalities.
  !=====================================================================!

  impure subroutine ask_question()

    call set_question()
    call state_guess()
    call state_flight()

    approaches: do stage = first_stage, 4

       if (allocated(problem)) deallocate(problem)

       problem = integral(flight_laws, omega) + integral(skin_laws + flow_laws, square) + aircraft

       ! Where numbers are free the drag is in N. Its slope by them is
       ! small, and is weighed against laws whose numbers reach 30,000
       if (stage > 2) call problem % add(integral(merge(1.0_dp, 1.0e3_dp, all(free_numbers == '')) * drag, omega))

       call fix_numbers()
       call add_conditions()
       call find_solution()

    end do approaches

    ! What the program says of it
    outcomes: if (.not. is_given) then
       call report()
    else if (question == given_question) then
       call send_flight()
    else
       call send_least()
    end if outcomes

    deallocate(flight_laws, flow_laws, drag, stability)

  end subroutine ask_question

  !=====================================================================!
  ! Sets the numbers of the shape in a flight, and those that are free.
  !=====================================================================!

  impure subroutine set_question()

    given_airplane = flown_airplane(question)
    gravity        = load_factor(question) * 9.81e3_dp / pressure
    free_numbers   = ''
    first_stage    = 4
    num_fixed      = [2, 1, 1, 0]

    call set_airplane()

    ! The first library allows a stability of 0.05
    least_stability = merge(0.05_dp, 0.2_dp, is_blended)

    questions: select case (question)
    case (4)

       free_numbers(1) = 'fin_span'
       start_values(1) = 5.2_dp
       first_stage     = 3

    case (5)

       free_numbers(:4) = [character(len=17) :: 'tail_span', 'wing_front', 'engine_front', 'pylon_front']
       start_values(:4) = [3.1_dp, 12.5_dp, 12.3_dp, 12.7_dp]
       first_stage      = 3

    case (9)

       free_numbers(:2) = [character(len=17) :: 'wing_span', 'skin_thickness']
       start_values(:2) = [19.2_dp, 8.4_dp]
       first_stage      = 1

    case (11)

       free_numbers = shape_names
       start_values = shape_values
       first_stage  = 1
       num_fixed    = [num_shape_numbers, 2, 2, 0]

    end select questions

    if (question > 1 .and. question < given_question) field_numbers = [character(len=17) :: printed_numbers, 'engine_front', 'pylon_front', free_numbers]

  end subroutine set_question

  !=====================================================================!
  ! Adds the conditions that each flight has beside its balance.
  !=====================================================================!

  impure subroutine add_conditions()

    conditions: select case (question)
    case (4)
       if (stage == 4) call problem % add(design % field('rudder_multiplier') * design % residual(design % field('rudder') - given_rudder))
    case (5)

       ! The engines and the pylons move with the wing
       call add_follower('engine_front', shape_number('wing_front') + plain_bodies(1, 2) - plain_surfaces(1, 1))
       call add_follower('pylon_front', shape_number('wing_front') + plain_surfaces(1, 4) - plain_surfaces(1, 1))
       call add_bound('stability', stability, .true.)

    case (9)
       call add_bound('stress', design % field('stress_square') - 1.0_dp, .true.)
    case (11)

       call add_followers()
       call bound_numbers()
       call bound_depths(3)
       call add_bound('stability', stability, .true.)
       call add_bound('volume', 1.0_dp - design % field('volume') / whole_volume, .true.)
       call add_bound('stress', design % field('stress_power') - 1.0_dp, .false.)
       call add_bound('lift', gravity / most_lift * mass / (mean_chord * shape_number('wing_span')) - 1.0_dp, .false.)

    end select conditions

  end subroutine add_conditions

  !=====================================================================!
  ! Adds the law of a number of the shape that follows others.
  !=====================================================================!

  impure subroutine add_follower(name, equation)

    character(len=*), intent(in) :: name
    class(field)    , intent(in) :: equation

    call problem % add(design % field('kappa_' // name) * design % residual(shape_number(name) - equation))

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

       if (least_values(entry) > 0.0_dp) call add_bound('least_' // shape_names(entry), 1.0_dp - design % field(trim(shape_names(entry))) / least_values(entry), .not. shape_values(entry) > least_values(entry))
       if (largest_values(entry) > 0.0_dp) call add_bound('largest_' // shape_names(entry), design % field(trim(shape_names(entry))) / largest_values(entry) - 1.0_dp, .not. shape_values(entry) < largest_values(entry))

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

       bank        = design % field('bank')
       weight_aft  = cosine(bank) * sine(attack) - sin(sideslip(question)) * sine(bank) * cosine(attack)
       weight_side = cos(sideslip(question)) * sine(bank)
       weight_up   = -1.0_dp * cosine(bank) * cosine(attack) - sin(sideslip(question)) * sine(bank) * sine(attack)

    end if planes

    surfaces: do item = 1, 3

       if (.not. has_surface(item)) cycle surfaces

       ! An upright fin has no lift where both sides are alike
       if (item < 3 .or. is_blended .or. .not. is_symmetric(question)) call add_lift(item, 1.0_dp)
       if (surface_multiplicity(item) > 1.0_dp .and. .not. is_symmetric(question)) call add_lift(item, -1.0_dp)

    end do surfaces

    if (has_body(1)) call add_fuselage()

    drag = 1.0e-3_dp * pressure * thrust * flow_aft

    ! The laws of the flight, those of the circulation first
    call move_alloc(circulation_laws, flight_laws)

    ! The masses, with the engines in their middle. The payload is in
    ! the fuselage, or in the body of a blended wing
    engine_side   = shape_number('engine_side')
    engine_height = shape_number('engine_height')
    cabin_front   = shape_number(trim(merge('wing_front    ', 'fuselage_front', is_blended)))
    cabin_length  = shape_number(trim(merge('wing_length    ', 'fuselage_length', is_blended)))
    cabin_level   = shape_number(trim(merge('wing_level     ', 'fuselage_height', is_blended)))

    call flight_laws % add(design % field('nu_mass') * (mass - payload - engines - skin_mass * skin_thickness * skin_area))
    call flight_laws % add(design % field('nu_aft') * (mass_aft - payload * (cabin_front + shape_number('payload_place') * cabin_length) &
         & - engines * (shape_number('engine_front') + 0.5_dp * shape_number('engine_length')) - skin_mass * skin_thickness * skin_area_aft))
    call flight_laws % add(design % field('nu_up') * (mass_up - payload * cabin_level - engines * engine_height - skin_mass * skin_thickness * skin_area_up))

    ! The forces aft and up, and the moment that lifts the nose
    call flight_laws % add(design % field('nu_forward') * (forward + friction * skin_area * flow_aft + gravity * mass * weight_aft - thrust))
    call flight_laws % add(design % field('nu_upward') * (upward + friction * skin_area * flow_up + gravity * mass * weight_up))
    call flight_laws % add(design % field('nu_pitching') * (pitching + friction * (skin_area_up * flow_aft - skin_area_aft * flow_up) &
         & + gravity * (mass_up * weight_aft - mass_aft * weight_up) - engine_height * thrust))

    changes: if (is_symmetric(question)) then

       ! Their change with the angle of attack
       call flight_laws % add(design % field('mu_forward') * (forward_change - forward_slope + friction * skin_area * flow_up))
       call flight_laws % add(design % field('mu_upward') * (upward_change - upward_slope - friction * skin_area * flow_aft))
       call flight_laws % add(design % field('mu_pitching') * (pitching_change - pitching_slope + friction * (skin_area_up * flow_up + skin_area_aft * flow_aft)))
       deallocate(forward_slope, upward_slope, pitching_slope)

    else

       ! The force to starboard, and the moments that roll and yaw
       call flight_laws % add(design % field('nu_sideways') * (sideways + friction * sin(sideslip(question)) * skin_area + gravity * mass * weight_side))
       call flight_laws % add(design % field('nu_rolling') * (rolling - friction * sin(sideslip(question)) * skin_area_up - gravity * mass_up * weight_side))
       call flight_laws % add(design % field('nu_yawing') * (yawing + friction * sin(sideslip(question)) * skin_area_aft &
            & + gravity * mass_aft * weight_side - merge(1.0_dp, 0.0_dp, is_port(question)) * engine_side * thrust))
       deallocate(sideways, rolling, yawing, weight_side)

    end if changes

    ! What the stability lacks, times the change of the lift
    stability = least_stability * mean_chord * upward_change + pitching_change - (mass_up * forward_change - mass_aft * upward_change) / mass

    deallocate(forward, upward, pitching, flow_aft, flow_up, weight_aft, weight_up)

  end subroutine state_flight

  !=====================================================================!
  ! Adds the law of the circulation of one side of a surface, and the
  ! force of the air on it with its moments. In a symmetric flight the
  ! side counts twice, and the changes with the attack are added.
  !=====================================================================!

  impure subroutine add_lift(item, side)

    integer         , intent(in)  :: item
    real(dp)        , intent(in)  :: side                                                    ! 1 to starboard, -1 to port
    class(field)    , allocatable :: span, chord                                             ! of the surface, and of each section
    class(field)    , allocatable :: aft, lateral, up                                        ! the place of its quarter point
    class(field)    , allocatable :: line_aft, line_side, line_up                            ! the direction of the span
    class(field)    , allocatable :: normal_side, normal_up                                  ! and that of the lift
    class(field)    , allocatable :: slope, incline, angle, measure
    class(field)    , allocatable :: air, weight                                             ! the load on the wing
    character(len=:), allocatable :: half                                                    ! of the airplane, '_port' or blank
    class(field)    , allocatable :: lift, downwash, own_downwash, flow                      ! of the circulation
    class(field)    , allocatable :: lift_change, downwash_change, own_change, flow_change   ! their change with the attack
    class(field)    , allocatable :: air_side, air_up, force_aft, force_side, force_up

    call state_line(item, side, 1.0_dp, place, span, chord, aft, lateral, up, line_aft, line_side, line_up, slope, incline)

    ! The lift is across the line, in the plane across the flight
    normal_side = -1.0_dp * line_up / incline
    normal_up   = line_side / incline

    ! The circulation, the downwash of its own wake, and the angle to
    ! the air
    lift         = circulation(item, side, 'lift', quarter_turn * x)
    own_downwash = wake_downwash(item, side, 'lift', place)
    downwash     = 1.0_dp * own_downwash
    angle        = normal_up * flow_up + normal_side * sin(sideslip(question))

    ! The controls, and the wake of the wing at the tail
    controls: select case (item)
    case (1)

       ! Without a tail the outer wing is the elevator too
       if (.not. is_symmetric(question)) call angle % add(side * design % field('aileron') * place ** 2 * (1.5_dp - place))
       if (.not. has_surface(2)) call angle % add(elevator * place ** 2 * (1.5_dp - place))

       ! The load along the normal for a unit of the span: the air, and
       ! the weight by the mass of the skin
       elasticity: if (is_elastic(question)) then

          half   = trim(halves(merge(1, 2, side > 0.0_dp)))
          air    = lift * (incline * flow_aft + line_aft * (normal_side * flow_up - sin(sideslip(question)) * normal_up))
          weight = skin_mass * gravity * skin_thickness * normal_up * weight_up

          if (.not. is_symmetric(question)) call weight % add(skin_mass * gravity * skin_thickness * normal_side * weight_side)

          call add_elastic_skin(half, span, slope, incline, air, weight, angle)

       end if elasticity

    case (2)

       ! The tail is far behind the wing, and has its own wake too
       call angle % add(elevator)
       call downwash % add(2.0_dp * wake_downwash(1, side, 'lift', span / shape_number('wing_span') * place))

    case (3)
       if (.not. is_symmetric(question)) call angle % add(0.5_dp * design % field('rudder'))
    end select controls

    ! At three quarters of the chord no air goes through the section
    call add_flows(item, side, aft + 0.5_dp * chord, lateral, up, normal_side, normal_up, flow, flow_change)
    call collect(circulation_laws, sine_place * circulation(item, side, 'lambda', quarter_turn * x) * (own_downwash + downwash - angle))
    call collect(flow_laws, -1.0_dp * sine_place * circulation(item, side, 'lambda', quarter_turn * x) * flow)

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
       if (item == 1) call circulation_laws % add(design % field('nu_mean_chord') * (mean_chord - quarter_turn * sine_place * chord))

       ! The change of the forces with the angle of attack
       lift_change     = circulation(item, side, 'change', quarter_turn * x)
       own_change      = wake_downwash(item, side, 'change', place)
       downwash_change = 1.0_dp * own_change

       if (item == 2) call downwash_change % add(2.0_dp * wake_downwash(1, side, 'change', span / shape_number('wing_span') * place))

       call collect(circulation_laws, sine_place * circulation(item, side, 'mu', quarter_turn * x) * (own_change + downwash_change - normal_up * flow_aft))
       call collect(flow_laws, -1.0_dp * sine_place * circulation(item, side, 'mu', quarter_turn * x) * flow_change)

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
  ! States the line of one side of a surface at a quarter of the chord:
  ! its points and its direction for a unit of the span. A fin runs up,
  ! and has its mirror behind its root.
  !=====================================================================!

  impure subroutine state_line(item, side, mirror, line_place, span, chord, aft, lateral, up, line_aft, line_side, line_up, slope, incline)

    integer         , intent(in)               :: item
    real(dp)        , intent(in)               :: side                           ! 1 to starboard, -1 to port
    real(dp)        , intent(in)               :: mirror                         ! 1 for a fin, -1 for its mirror
    class(field)    , intent(in)               :: line_place
    class(field)    , allocatable, intent(out) :: span, chord, aft, lateral, up
    class(field)    , allocatable, intent(out) :: line_aft, line_side, line_up   ! the direction
    class(field)    , allocatable, intent(out) :: slope, incline                 ! how far aft the line runs, and its length across the flight
    class(field)    , allocatable              :: front, level, thickness, front_slope, level_slope, chord_slope, thickness_slope
    character(len=:), allocatable              :: name

    name = trim(surfaces(item))
    span = shape_number(name // '_span')

    call state_section(item, span * line_place, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    slope   = front_slope + 0.25_dp * chord_slope
    incline = root(1.0_dp + level_slope ** 2)
    aft     = front + 0.25_dp * chord

    directions: if (is_upright(item)) then

       line_aft  = -mirror * slope
       line_side = -mirror * side * level_slope
       line_up   = -1.0_dp * line_place ** 0
       lateral   = side * level
       up        = shape_number(name // '_root') + mirror * span * line_place

    else

       line_aft  = side * slope
       line_side = line_place ** 0
       line_up   = side * level_slope
       lateral   = side * (shape_number(name // '_root') + span * line_place)
       up        = 1.0_dp * level

    end if directions

  end subroutine state_line

  !=====================================================================!
  ! Adds the flow across a surface at its points by the lines that it
  ! meets: its own, and at the tail that of the wing too. The half of
  ! its own line that has the points is cut there, since the nearest
  ! vortices count the most.
  !=====================================================================!

  impure subroutine add_flows(item, side, aft, lateral, up, normal_side, normal_up, flow, flow_change)

    integer     , intent(in)                 :: item
    real(dp)    , intent(in)                 :: side                     ! 1 to starboard, -1 to port
    class(field), intent(in)                 :: aft, lateral, up         ! the points
    class(field), intent(in)                 :: normal_side, normal_up   ! across the surface there
    class(field), allocatable, intent(inout) :: flow, flow_change

    ! From the tip to the point, from there to the root, and the other
    ! half, which is the mirror of a fin
    call add_flow(item, side, 1.0_dp, 0.0_dp * x, x, .true., aft, lateral, up, normal_side, normal_up, flow, flow_change)
    call add_flow(item, side, 1.0_dp, x, x ** 0, .true., aft, lateral, up, normal_side, normal_up, flow, flow_change)
    call add_flow(item, merge(side, -side, is_upright(item)), -1.0_dp, 0.0_dp * x, x ** 0, .true., aft, lateral, up, normal_side, normal_up, flow, flow_change)

    ! Both halves of the wing, at the tail
    tail: if (item == 2) then

       call add_flow(1, 1.0_dp, 1.0_dp, 0.0_dp * x, x ** 0, .true., aft, lateral, up, normal_side, normal_up, flow, flow_change)
       call add_flow(1, -1.0_dp, 1.0_dp, 0.0_dp * x, x ** 0, .true., aft, lateral, up, normal_side, normal_up, flow, flow_change)

    end if tail

  end subroutine add_flows

  !=====================================================================!
  ! Adds the flow at some points, across the direction given, by the
  ! vortices of a part of one line: those along it, and those that leave
  ! it aft where the circulation changes. Behind the line the wake far
  ! behind is left out, for it is known: what remains has no singular
  ! point.
  !=====================================================================!

  impure subroutine add_flow(item, side, mirror, first, last, is_aft, aft, lateral, up, normal_side, normal_up, flow, flow_change)

    integer     , intent(in)                 :: item                     ! the surface of the line
    real(dp)    , intent(in)                 :: side                     ! 1 to starboard, -1 to port
    real(dp)    , intent(in)                 :: mirror                   ! 1 for a fin, -1 for its mirror
    class(field), intent(in)                 :: first, last              ! angles of the part, over a quarter turn
    logical     , intent(in)                 :: is_aft                   ! whether the points are aft of the line
    class(field), intent(in)                 :: aft, lateral, up         ! the points
    class(field), intent(in)                 :: normal_side, normal_up   ! the direction
    class(field), allocatable, intent(inout) :: flow, flow_change
    class(field), allocatable                :: angle, span, chord, slope, incline
    class(field), allocatable                :: vortex_aft, vortex_side, vortex_up, line_aft, line_side, line_up
    class(field), allocatable                :: apart_aft, apart_side, apart_up, distance, line_flow, wake_flow, strength
    real(dp)                                 :: sense                    ! 1 behind the line, -1 ahead of it
    real(dp)                                 :: orientation              ! 1 where the line runs with the place, -1 against it

    angle       = quarter_turn * (first + (last - first) * y)
    sense       = merge(1.0_dp, -1.0_dp, is_aft)
    orientation = merge(-mirror, side, is_upright(item))

    call state_line(item, side, mirror, cosine(angle), span, chord, vortex_aft, vortex_side, vortex_up, line_aft, line_side, line_up, slope, incline)

    ! From the vortex to the point
    apart_aft  = aft - vortex_aft
    apart_side = lateral - vortex_side
    apart_up   = up - vortex_up
    distance   = root(apart_aft ** 2 + apart_side ** 2 + apart_up ** 2)

    ! The law of Biot and Savart, for a unit of the circulation and for
    ! a unit of its change
    line_flow = quarter_turn * (last - first) * span * sine(angle) / (8 * quarter_turn * distance ** 3) &
         &   * (normal_side * (line_up * apart_aft - line_aft * apart_up) + normal_up * (line_aft * apart_side - line_side * apart_aft))
    wake_flow = -sense * orientation / (8 * quarter_turn) * (normal_up * apart_side - normal_side * apart_up) / (distance * (distance + sense * apart_aft))

    strength = circulation(item, side, 'lift', angle)
    call collect(flow, line_flow * strength + wake_flow * strength % derivative(y))

    changes: if (is_symmetric(question)) then

       deallocate(strength)
       strength = circulation(item, side, 'change', angle)
       call collect(flow_change, line_flow * strength + wake_flow * strength % derivative(y))

    end if changes

  end subroutine add_flow

  !=====================================================================!
  ! Adds the moments by which the air turns the fuselage. Without
  ! friction the air gives a closed body no force, but it turns a long
  ! one across the flow. Each slice of it gives the flow along times
  ! the flow across, times its volume and the added mass of an ellipsoid
  ! of this length and radius. Between the two edges of the wing no flow
  ! is assumed to go up across the fuselage.
  !=====================================================================!

  impure subroutine add_fuselage()

    class(field), allocatable :: length, eccentricity, front, rear, logarithms, along, across, added_mass

    ! The added masses of the ellipsoid along itself and across, over
    ! the mass of the air in its place, by Lamb
    length       = shape_number('fuselage_length')
    eccentricity = root(1.0_dp - (2.0_dp * shape_number('fuselage_radius') / length) ** 2)
    logarithms   = logarithm((1.0_dp + eccentricity) / (1.0_dp - eccentricity))
    along        = 2.0_dp * (1.0_dp - eccentricity ** 2) / eccentricity ** 3 * (0.5_dp * logarithms - eccentricity)
    across       = 1.0_dp / eccentricity ** 2 - (1.0_dp - eccentricity ** 2) / (2.0_dp * eccentricity ** 3) * logarithms
    added_mass   = across / (2.0_dp - across) - along / (2.0_dp - along)

    ! The two edges of the wing in the middle of the airplane
    front = (shape_number('wing_front') - shape_number('fuselage_front')) / length
    rear  = front + shape_number('wing_chord') / length

    call add_fuselage_part(0.0_dp * x, front, added_mass, is_aft = .false., has_wing = .false.)

    if (.not. is_symmetric(question)) call add_fuselage_part(front, rear, added_mass, is_aft = .false., has_wing = .true.)

    call add_fuselage_part(rear, x ** 0, added_mass, is_aft = .true., has_wing = .false.)

  end subroutine add_fuselage

  !=====================================================================!
  ! Adds the moments of the air on a part of the fuselage.
  !=====================================================================!

  impure subroutine add_fuselage_part(first, last, added_mass, is_aft, has_wing)

    class(field), intent(in)  :: first, last   ! the stations of its ends, over the length
    class(field), intent(in)  :: added_mass    ! across less along, over the mass of the air in the place of the body
    logical     , intent(in)  :: is_aft        ! whether it is aft of the wing
    logical     , intent(in)  :: has_wing      ! whether the wing is beside it
    class(field), allocatable :: station, length, rise, profile, profile_slope, moment, slope, across, aft, lateral, up, flow, flow_change

    station = first + (last - first) * x
    length  = shape_number('fuselage_length')
    rise    = shape_number('fuselage_rise')

    call state_profile(1, station, profile, profile_slope)

    ! The moment of a slice, over the flow along and the flow across
    moment = added_mass * half_turn * shape_number('fuselage_radius') ** 2 * profile * length * (last - first)

    if (.not. is_symmetric(question)) call yawing % add(-sin(sideslip(question)) * moment * flow_aft)
    if (has_wing) return

    ! The flow across the axis, which rises
    slope  = 6.0_dp * rise * station ** 5 / length
    across = flow_up - slope * flow_aft

    if (is_aft) call across % add(-2.0_dp * wake_downwash(1, 1.0_dp, 'lift', 0.0_dp * x))

    call pitching % add(moment * flow_aft * across)

    ! The flow of both halves of the wing at the axis
    aft     = shape_number('fuselage_front') + length * station
    lateral = shape_number('fuselage_side') * x ** 0
    up      = shape_number('fuselage_height') + rise * station ** 6
    call add_flow(1, 1.0_dp, 1.0_dp, 0.0_dp * x, x ** 0, is_aft, aft, lateral, up, 0.0_dp * x, x ** 0, flow, flow_change)
    call add_flow(1, -1.0_dp, 1.0_dp, 0.0_dp * x, x ** 0, is_aft, aft, lateral, up, 0.0_dp * x, x ** 0, flow, flow_change)

    call flow_laws % add(design % field('nu_pitching') * moment * flow_aft * flow)

    ! Their change with the angle of attack
    changes: if (is_symmetric(question)) then

       call pitching_slope % add(moment * (flow_aft * (flow_aft + slope * flow_up) - flow_up * across))

       if (is_aft) call pitching_slope % add(-2.0_dp * moment * flow_aft * wake_downwash(1, 1.0_dp, 'change', 0.0_dp * x))

       call flow_laws % add(design % field('mu_pitching') * moment * (flow_up * flow - flow_aft * flow_change))

    end if changes

  end subroutine add_fuselage_part

  !=====================================================================!
  ! The circulation along one side of a surface, over the speed, at an
  ! angle whose cosine is the place. Its change with the attack and its
  ! multipliers are sums of the same sines.
  !=====================================================================!

  impure function circulation(item, side, name, angle) result(strength)

    integer         , intent(in)  :: item   ! the surface
    real(dp)        , intent(in)  :: side   ! 1 to starboard, -1 to port
    character(len=*), intent(in)  :: name   ! of the fields that are summed
    class(field)    , intent(in)  :: angle
    class(field)    , allocatable :: strength

    strength = sine(angle) * series(item, side, name, 0, cosine(angle))

  end function circulation

  !=====================================================================!
  ! The downwash at the line of a surface by its own wake. It is a half
  ! of the one far behind.
  !=====================================================================!

  impure function wake_downwash(item, side, name, line_place) result(downwash)

    integer         , intent(in)  :: item   ! the surface
    real(dp)        , intent(in)  :: side   ! 1 to starboard, -1 to port
    character(len=*), intent(in)  :: name   ! of the fields that are summed
    class(field)    , intent(in)  :: line_place
    class(field)    , allocatable :: downwash

    downwash = series(item, side, name, 1, line_place) / (4.0_dp * shape_number(trim(surfaces(item)) // '_span'))

  end function wake_downwash

  !=====================================================================!
  ! States the laws of the wing as its own skin on ribs, and adds to the
  ! angle of each section how much it turns. The ribs run along the
  ! flight. Each keeps its section, which goes up and turns, and every
  ! point of the skin moves along the span by itself. The wing is laid
  ! flat along its dihedral, so the lower skin moves against the upper
  ! one, and the upper one is computed.
  !=====================================================================!

  impure subroutine add_elastic_skin(half, span, slope, incline, air, weight, angle)

    character(len=*), intent(in)    :: half                                                ! of the airplane, '_port' or blank
    class(field)    , intent(in)    :: span                                                ! of the wing
    class(field)    , intent(in)    :: slope                                               ! how far aft the line of the lift runs, by the span
    class(field)    , intent(in)    :: incline                                             ! the length of a unit of the span across the flight
    class(field)    , intent(in)    :: air, weight                                         ! the load along the normal, by the span and by the area of the skin
    class(field)    , intent(inout) :: angle                                               ! of each section to the air
    class(field)    , allocatable   :: front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope
    class(field)    , allocatable   :: closing, height, arm, stretch, chordwise_square, skew, element, tension, traction, stress
    class(field)    , allocatable   :: axial_turn, height_turn, axial_slope, height_slope, chordwise_torsion, spanwise_torsion
    class(field)    , allocatable   :: along, rise, twist, twisting, bending, chordwise_strain, spanwise_strain, extension, shear
    character(len=8), parameter     :: motions(2) = [character(len=8) :: '', 'virtual_']   ! the movement, and that of the multipliers
    character(len=:), allocatable   :: name
    integer                         :: item

    call state_section(1, span * place, front, level, chord, thickness, front_slope, level_slope, chord_slope, thickness_slope)

    ! The upper skin, its two directions, around the section and toward
    ! the tip, and how far a point is behind the line of the lift
    stretch = quarter_turn * sine_place * span
    closing = root((1.0_dp + place ** 2) * (1.0_dp + place ** 4)) / incline

    call state_directions(quarter_turn * y, stretch, sine_place * closing, sine_place * closing * incline % derivative(x) / incline - 4.0_dp * quarter_turn * place ** 7 / (incline ** 2 * closing), front_slope, chord, thickness, chord_slope, thickness_slope, &
         & height, axial_turn, height_turn, axial_slope, height_slope)

    arm               = chord * (sine(quarter_turn * y) ** 2 - 0.25_dp)
    chordwise_torsion = axial_turn * height - height_turn * arm
    spanwise_torsion  = axial_slope * height - height_slope * arm

    ! The element of the skin, by the angle of the section and by x
    chordwise_square = axial_turn ** 2 + height_turn ** 2
    skew             = axial_turn * axial_slope + height_turn * height_slope
    element          = root((incline * stretch) ** 2 * chordwise_square + (axial_turn * height_slope - axial_slope * height_turn) ** 2)

    movements: do item = 1, 2

       ! The movement along the span is zero at the nose, at the rear
       ! edge and in the middle, where the ribs do not move
       name  = trim(motions(item))
       along = place * sine(quarter_turn * y) * cosine(quarter_turn * y) ** 2 * square % field(name // 'along' // half)
       rise  = omega % field(name // 'rise' // half)
       twist = omega % field(name // 'twist' // half)

       call aircraft % add(root_section % field(name // 'root_rise' // half) * root_section % residual(rise))
       call aircraft % add(root_section % field(name // 'root_twist' // half) * root_section % residual(twist))

       ! How the points move apart around the section and toward the tip
       twisting         = -1.0_dp * twist % derivative(x)
       bending          = stretch * slope * twist - rise % derivative(x)
       chordwise_strain = incline * stretch * along % derivative(y) / quarter_turn + chordwise_torsion * twisting + height_turn * bending
       spanwise_strain  = -1.0_dp * incline * stretch * along % derivative(x) + spanwise_torsion * twisting + height_slope * bending

       ! The strain across the ribs, and the shear
       extension = (chordwise_square * spanwise_strain - skew * chordwise_strain) / element ** 2
       shear     = chordwise_strain / element

       work: if (item == 1) then

          ! The stress over the largest allowed, zero along the ribs
          tension  = young_modulus / largest_stress * extension
          traction = young_modulus / largest_stress / (2 * (1.0_dp + poisson)) * shear
          stress   = tension ** 2 + 3.0_dp * traction ** 2
          call angle % add(twist)

       else

          ! The work of the two skins, whose thickness is in mm, of
          ! their weight, and of the air, in the virtual movement
          call aircraft % add(integral(2 * quarter_turn * element * (largest_stress / pressure * 1.0e-3_dp * skin_thickness * (tension * extension + traction * shear) - weight * (rise - arm * twist)), square))
          call aircraft % add(integral(-1.0_dp * stretch * air * rise, omega))

       end if work

    end do movements

    ! The square of the stress is a number where it is largest, in the
    ! middle of the airplane. In the blended wing it is largest
    ! elsewhere, and the number is the mean of its fourth power
    places: if (is_blended) then
       call aircraft % add(integral(quarter_turn * sine_place * design % field('nu_stress_power' // half) * (design % field('stress_power' // half) - stress ** 4), square))
    else
       call aircraft % add(root_point % field('root_stress' // half) * root_point % residual(design % field('stress_square' // half) - stress))
    end if places

    ! For the report and the records
    if (len_trim(half) == 0) skin_stress = stress
    if (len_trim(half) > 0)  skin_stress_port = stress

  end subroutine add_elastic_skin

  !=====================================================================!
  ! Prints the result of a question, and stops where it is not that of
  ! the reference.
  !=====================================================================!

  impure subroutine report()

    integer                       :: item
    logical                       :: has_derivatives   ! of the drag, where no number is free
    real(dp)                      :: tip(3)            ! its rise in m, its turn in radians, and the largest stress
    real(dp)                      :: margin            ! of the stability
    character(len=:), allocatable :: half              ! of the airplane, '_port' or blank

    has_derivatives  = all(free_numbers == '')
    flight_values    = 0.0_dp
    flight_values(1) = integral_value(drag, omega)

    values: do item = 1, 12

       if (is_symmetric(question) .and. item > 3 .and. item < 7) cycle values

       if (item < 7) flight_values(item + 1) = number_value(balance(min(item, 6)))
       if (item > 6 .and. has_derivatives) flight_values(item + 1) = number_slope(printed_numbers(max(item, 7) - 6))
       if (item > 6 .and. .not. has_derivatives) flight_values(item + 1) = number_value(printed_numbers(max(item, 7) - 6))

    end do values

    print '(a, i0, a, f13.8, a, 3f12.8)', ' flight ', question, '   drag', flight_values(1), '   attack, elevator and thrust', flight_values(2:4)
    print '(a, 3f12.8)', '   bank, aileron and rudder    ', flight_values(5:7)
    print '(a, 6f14.8)', merge('   the derivatives of the drag ', '   the places and the spans    ', has_derivatives), flight_values(8:)

    ! How far the tip of the wing goes up, how much it turns, and the
    ! largest stress over the one allowed
    deflections: do item = 1, merge(merge(1, 2, is_symmetric(question)), 0, is_elastic(question))

       half = trim(halves(item))
       tip  = [integral_value(omega % field('rise' // half), tip_section), integral_value(omega % field('twist' // half), tip_section), maxval(section_stress(half))]
       print '(a, 3f12.8)', merge('   the tip goes up and turns by, and the stress', '   the same of the port half                   ', item == 1), tip

       if (any(abs(tip / tip_reference(:, item, question) - 1) > [5.0e-3_dp, 5.0e-3_dp, 1.5e-2_dp])) error stop ' FAIL : the bending of the wing'

    end do deflections

    ! How far behind the centre of the mass the lift of a change of the
    ! attack acts, over the mean chord
    margins: if (is_symmetric(question)) then

       margin = stability_margin()
       print '(a, f12.8)', '   the stability               ', margin

       if (is_blended .and. abs(margin - merge(-0.0129225_dp, 0.05_dp, has_derivatives)) > 5.0e-4_dp) error stop ' FAIL : the stability of the blended airplane'

    end if margins

    shapes: do item = 1, count(free_numbers /= '')
       if (.not. any(printed_numbers == free_numbers(item))) print '(a, f14.8)', '   ' // free_numbers(item), number_value(free_numbers(item))
    end do shapes

    if (any(abs(flight_values - flight_reference(:, question)) > tolerance(:, question))) error stop ' FAIL : the balance of the airplane'

  end subroutine report

  !=====================================================================!
  ! How far behind the centre of the mass the lift of a change of the
  ! attack acts, over the mean chord.
  !=====================================================================!

  impure function stability_margin() result(margin)

    real(dp) :: margin

    margin = integral_value(least_stability - stability / (mean_chord * upward_change), omega)

  end function stability_margin

  !=====================================================================!
  ! Reads the settings: the airplane, its numbers that change, and its
  ! flight. They come from the command line or from the page.
  !=====================================================================!

  impure subroutine read_settings()

    character(len=*), parameter   :: FLYING = 'aerodynamics=lifting_line'   ! the settings that a flight reads
    type(command)                 :: setup
    real(dp)        , allocatable :: places(:), values(:)
    integer                       :: change

    call setup % declare('airplane', 'airplane', 'plain', airplanes, 'the airplane that the program starts from')
    call setup % declare('changes', 'airplane', '0 0', 'other values for the numbers of the airplane, a row each: the place of the &
         &number in the list of the records, and its value. The place 0 changes nothing', columns = ['number', 'value '], &
         & choices = [' ', ' '], low = [0.0_dp, -100.0_dp], high = [real(size(number_names), dp), 100.0_dp], least = 1, most = size(changed_numbers) / 2, whole = [.true., .false.])
    call setup % declare('task', 'airplane', 'measure', [character(len=10) :: 'measure', 'least_drag'], 'measure: the volume, the skin and the &
         &joints of the airplane, and their derivatives by every number. least_drag: first change the plain airplane, or the blended one, to that of least drag')
    call setup % declare('aerodynamics', 'models', 'none', [character(len=12) :: 'none', 'lifting_line'], 'the model of the air. none: the shape alone. &
         &lifting_line: the wing, the tail and the fin as lines of vortices, and the air that turns the fuselage')
    call setup % declare('structure', 'models', 'rigid', [character(len=5) :: 'rigid', 'skin'], 'the model of the wing. rigid: it does not deform. &
         &skin: its own skin deforms, on ribs that keep each section', applies = FLYING)
    call setup % declare('speed', 'flight', 150.0_dp, 'the speed, m/s', low = 60.0_dp, high = 230.0_dp, applies = FLYING)
    call setup % declare('air_density', 'flight', 0.9_dp, 'the density of the air, kg/m^3', low = 0.3_dp, high = 1.3_dp, applies = FLYING)
    call setup % declare('sideslip', 'flight', 0.0_dp, 'the angle of the air to the side, degrees', low = -10.0_dp, high = 10.0_dp, applies = FLYING)
    call setup % declare('load_factor', 'flight', 1.0_dp, 'the lift over the weight', low = 0.5_dp, high = 3.0_dp, applies = FLYING)
    call setup % declare('engines', 'flight', 'both', [character(len=4) :: 'both', 'port'], 'the engines that give thrust', applies = FLYING)
    call setup % declare('payload_mass', 'masses', 1.0e3_dp * payload, 'the mass of all that is not skin or engine, kg', low = 1.0e3_dp, high = 1.5e5_dp, applies = FLYING)
    call setup % declare('engine_mass', 'masses', 0.5e3_dp * engines, 'the mass of each engine, kg', low = 1.0e2_dp, high = 1.0e4_dp, applies = FLYING)
    call setup % declare('payload_place', 'masses', given_place, 'the place of the payload, a fraction of the length of the body', low = 0.2_dp, high = 0.7_dp, applies = FLYING)
    call setup % declare('skin_thickness', 'masses', given_thickness, 'the thickness of the skin, mm', low = 1.0_dp, high = 40.0_dp, applies = FLYING)
    call setup % receive('airplane_geometry_lagrangian')
    call link % open('airplane_geometry_lagrangian.jsonl')
    call setup % send(link)

    ! The airplane, and the names of its numbers
    is_given       = .true.
    given_airplane = findloc(airplanes == setup % word('airplane'), .true., 1)
    call set_airplane()

    places = setup % column('changes', 'number')
    values = setup % column('changes', 'value')

    if (any(nint(places) > num_numbers)) error stop ' the settings change a number that the airplane does not have'

    changes: do change = 1, size(places)
       if (nint(places(change)) > 0) call add_change(number_names(nint(places(change))), values(change))
    end do changes

    ! The flight
    has_air         = setup % word('aerodynamics') == 'lifting_line'
    air_density     = setup % number('air_density')
    pressure        = air_density * setup % number('speed') ** 2
    payload         = 1.0e-3_dp * setup % number('payload_mass')
    engines         = 2.0e-3_dp * setup % number('engine_mass')
    given_place     = setup % number('payload_place')
    given_thickness = setup % number('skin_thickness')

    ! The question that asks it: the least drag has one of its own for
    ! the plain airplane and for the blended one
    question = given_question

    tasks: if (setup % word('task') == 'least_drag') then

       if (given_airplane == 1) question = 9

       if (given_airplane == num_airplanes) question = num_questions

       if (question == given_question .or. .not. has_air .or. setup % word('structure') /= 'skin') error stop ' the least drag is that of the plain airplane or of the blended one, with the air and the skin'

    end if tasks

    flown_airplane([question, given_question]) = given_airplane
    is_port([question, given_question])        = setup % word('engines') == 'port'
    is_elastic([question, given_question]) = setup % word('structure') == 'skin'
    sideslip([question, given_question])       = setup % number('sideslip') * quarter_turn / 90
    load_factor([question, given_question])    = setup % number('load_factor')
    is_symmetric([question, given_question])   = setup % word('engines') == 'both' .and. .not. abs(setup % number('sideslip')) > 0.0_dp

  end subroutine read_settings

  !=====================================================================!
  ! Adds a change of one number of the airplane. The last one of a
  ! number counts.
  !=====================================================================!

  impure subroutine add_change(name, given)

    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: given

    num_changes                  = num_changes + 1
    changed_numbers(num_changes) = findloc(number_names == name, .true., 1)
    changed_values(num_changes)  = given

  end subroutine add_change

  !=====================================================================!
  ! Reads the names of the numbers of the airplane: those of its shape
  ! that may change, those that its symmetry fixes, and then those of
  ! the skin and of the payload.
  !=====================================================================!

  impure subroutine read_names()

    character(len=17), allocatable :: names(:)
    logical          , allocatable :: is_symmetric_number(:)
    integer                        :: part

    allocate(names(0))

    round_bodies: do part = 1, num_bodies
       if (has_body(part)) names = [character(len=17) :: names, trim(bodies(part)) // '_' // body_numbers]
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       if (has_surface(part)) names = [character(len=17) :: names, trim(surfaces(part)) // '_' // surface_numbers]
    end do all_surfaces

    if (is_blended) names = [character(len=17) :: names, middle_numbers]

    ! A fin in the middle stands upright there
    is_symmetric_number = names == 'fuselage_side' .or. names == 'wing_root' .or. names == 'tail_root' &
         & .or. (surface_multiplicity(3) < 2.0_dp .and. (names == 'fin_level' .or. names == 'fin_dihedral'))

    num_numbers  = count(.not. is_symmetric_number)
    number_names = ''
    number_names(:size(names) + 2) = [character(len=17) :: pack(names, .not. is_symmetric_number), pack(names, is_symmetric_number), 'skin_thickness', 'payload_place']

  end subroutine read_names

  !=====================================================================!
  ! Sends the records of the airplane of the settings: its corners, its
  ! measures, its skins and its flight.
  !=====================================================================!

  impure subroutine send_airplane()

    logical :: is_joined   ! whether each surface reaches into its hosts

    call set_airplane()
    call send_corners(is_joined)

    ! Without its joints an airplane has no skin to measure
    whole: if (is_joined) then

       if (question /= given_question) call change_airplane()

       call find_starts()
       call state_airplane()
       call send_measures()
       call send_skins()

       if (has_air) call ask_question()

    end if whole

    call link % close()

  end subroutine send_airplane

  !=====================================================================!
  ! Changes the airplane to that of least drag.
  !=====================================================================!

  impure subroutine change_airplane()

    call find_starts()
    call state_airplane()
    call find_derivatives(volume)
    whole_volume = integral_value(volume, square)
    call read_depths()

    if (is_blended) call read_sections()

    call ask_question()
    question      = given_question
    field_numbers = ''
    free_numbers  = ''
    call set_airplane()
    deallocate(aircraft, guess, former)

  end subroutine change_airplane

  !=====================================================================!
  ! Sends the law of the host at each corner of each joint, where the
  ! surface ends: below zero the corner is inside the host.
  !=====================================================================!

  impure subroutine send_corners(is_joined)

    logical , intent(out) :: is_joined
    real(dp)              :: amount
    integer               :: part, edge

    is_joined = .true.

    joints: do part = 1, num_joints
       edges: do edge = 1, 4

          amount    = host_law(part, merge(0.999_dp, 0.0_dp, is_end(part)) * given_surfaces(4, joint_surface(part)), corner_angles(edge))
          is_joined = is_joined .and. amount < 0.0_dp

          call link % begin('corner')
          call link % put('name', trim(surfaces(joint_surface(part))) // '_' // trim(joint_host(part)) // '_' // trim(corners(edge)))
          call link % put('value', amount)
          call link % send()

       end do edges
    end do joints

  end subroutine send_corners

  !=====================================================================!
  ! Sends the volume, the skin and the length of the joints, and their
  ! derivatives by every number.
  !=====================================================================!

  impure subroutine send_measures()

    character(len=6), parameter :: measures(3) = [character(len=6) :: 'volume', 'area', 'length']   ! their names
    real(dp)                    :: amounts(3), slopes(size(number_names), 3)
    integer                     :: entry, item

    call measure(volume, amounts(1), slopes(:, 1))
    call measure(skin, amounts(2), slopes(:, 2))
    call measure(joint_length, amounts(3), slopes(:, 3))

    call link % begin('measures')

    quantities: do item = 1, size(measures)
       call link % put(trim(measures(item)), amounts(item))
    end do quantities

    call link % send()

    numbers: do entry = 1, num_numbers

       call link % begin('number')
       call link % put('name', trim(number_names(entry)))
       call link % put('value', number_value(number_names(entry)))

       derivatives: do item = 1, size(measures)
          call link % put(trim(measures(item)), slopes(entry, item))
       end do derivatives

       call link % send()

    end do numbers

  end subroutine send_measures

  !=====================================================================!
  ! Measures one quantity of the airplane, with its derivatives by
  ! every number.
  !=====================================================================!

  impure subroutine measure(quantity, amount, slopes)

    class(field), intent(in)  :: quantity
    real(dp)    , intent(out) :: amount, slopes(:)
    integer                   :: entry

    call find_derivatives(quantity)
    amount = integral_value(quantity, square)
    slopes = 0.0_dp

    numbers: do entry = 1, num_numbers
       slopes(entry) = number_slope(number_names(entry))
    end do numbers

  end subroutine measure

  !=====================================================================!
  ! Sends points of each skin, and how they move with each number.
  !=====================================================================!

  impure subroutine send_skins()

    class(field), allocatable :: element, place_aft, place_side, place_up
    integer                   :: part

    round_bodies: do part = 1, num_bodies

       if (.not. has_body(part)) cycle round_bodies

       call state_body_skin(part, 2 * half_turn * y, element, place_aft, place_side, place_up)
       call send_skin(trim(bodies(part)), body_multiplicity(part), 0, place_aft, place_side, place_up)

    end do round_bodies

    all_surfaces: do part = 1, num_surfaces

       if (.not. has_surface(part)) cycle all_surfaces

       call state_surface_skin(part, element, place_aft, place_side, place_up)
       call send_skin(trim(surfaces(part)), surface_multiplicity(part), part, place_aft, place_side, place_up)

    end do all_surfaces

  end subroutine send_skins

  !=====================================================================!
  ! Sends points of one skin, in rows from its start to its end, and
  ! how they move with each number. A round body has its rows along it,
  ! and no ends.
  !=====================================================================!

  impure subroutine send_skin(name, multiplicity, part, place_aft, place_side, place_up)

    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: multiplicity
    integer         , intent(in) :: part          ! the surface, 0 for a round body
    class(field)    , intent(in) :: place_aft, place_side, place_up
    real(dp)                     :: columns(num_columns), rows(0:num_rows + 1), points(num_columns, 0:num_rows + 1, 3)
    real(dp)                     :: motions(num_columns, 0:num_rows + 1, 3, num_numbers), edge_motions(num_numbers, most_joints)
    integer                      :: column, row, entry
    logical                      :: starts_free   ! whether the first row is that of a tip

    columns     = [(real(2 * column - 1, dp) / (2 * num_columns), column = 1, num_columns)]
    rows        = [0.0_dp, (real(2 * row - 1, dp) / (2 * num_rows), row = 1, num_rows), 1.0_dp]
    starts_free = part > 0 .and. count(joint_surface(:num_joints) == part) < 2

    all_columns: do column = 1, num_columns

       if (part > 0) call read_edge_motions(part, columns(column), edge_motions)

       all_rows: do row = merge(0, 1, part > 0), num_rows + merge(1, 0, part > 0)
          call read_point(part, merge(columns(column), 1.0_dp - columns(column), part > 0), merge(1.0_dp - rows(row), rows(row), starts_free), &
               & edge_motions, place_aft, place_side, place_up, points(column, row, :), motions(column, row, :, :))
       end do all_rows
    end do all_columns

    call link % begin('geometry')
    call link % put('name', name)
    call link % put('multiplicity', multiplicity)
    call link % put('is_surface', merge(1, 0, part > 0))
    call link % put('u', [(columns, row = 1, num_rows)])
    call link % put('v', [(spread(rows(row), 1, num_columns), row = 1, num_rows)])
    call put_points(part, points)
    call link % send()

    numbers: do entry = 1, num_numbers

       if (.not. any(abs(motions(:, 1:num_rows, :, entry)) > 1.0e-9_dp)) cycle numbers

       call link % begin('motion')
       call link % put('name', name)
       call link % put('number', trim(number_names(entry)))
       call put_points(part, motions(:, :, :, entry))
       call link % send()

    end do numbers

  end subroutine send_skin

  !=====================================================================!
  ! Puts the coordinates of the points of a skin into a record, those
  ! at the two ends of a surface apart.
  !=====================================================================!

  impure subroutine put_points(part, points)

    integer , intent(in) :: part
    real(dp), intent(in) :: points(:, 0:, :)
    integer              :: direction

    all_axes: do direction = 1, size(axes)

       call link % put(axes(direction), reshape(points(:, 1:num_rows, direction), [num_columns * num_rows]))

       ends: if (part > 0) then

          call link % put('start_' // axes(direction), points(:, 0, direction))
          call link % put('finish_' // axes(direction), points(:, num_rows + 1, direction))

       end if ends

    end do all_axes

  end subroutine put_points

  !=====================================================================!
  ! Reads how the edges of a surface move with each number at one part
  ! of its section. The law of the host stays zero there, so an edge
  ! moves by minus the derivative of the law by the number, over that by
  ! the edge.
  !=====================================================================!

  impure subroutine read_edge_motions(part, given_x, edge_motions)

    integer        , intent(in)          :: part
    real(dp)       , intent(in)          :: given_x
    real(dp)       , intent(out)         :: edge_motions(:, :)
    class(manifold), allocatable, target :: spot
    class(field)   , allocatable         :: edge, law, slope_aft, slope_sideways, slope_up, law_value, gradient
    integer                              :: joint, entry

    edge_motions = 0.0_dp
    spot         = reach % slice(x - given_x)

    joints: do joint = 1, num_joints

       if (joint_surface(joint) /= part) cycle joints

       call state_edge(joint, edge, law, slope_aft, slope_sideways, slope_up)
       law_value = integral(law, spot)
       gradient  = law_value % partial(former)

       numbers: do entry = 1, num_numbers
          edge_motions(entry, joint) = -total(design % field(trim(number_names(entry))), gradient) / total(edge, gradient)
       end do numbers

       deallocate(law_value, gradient)

    end do joints

  end subroutine read_edge_motions

  !=====================================================================!
  ! Reads one point of a skin, and how it moves with each number: by
  ! the number itself, and with the edges of its joints.
  !=====================================================================!

  impure subroutine read_point(part, given_x, given_y, edge_motions, place_aft, place_side, place_up, point, motion)

    integer        , intent(in)          :: part
    real(dp)       , intent(in)          :: given_x, given_y, edge_motions(:, :)
    class(field)   , intent(in)          :: place_aft, place_side, place_up
    real(dp)       , intent(out)         :: point(3), motion(:, :)
    class(manifold), allocatable, target :: row, spot

    row  = square % slice(x - given_x)
    spot = row % slice(y - given_y)

    call read_coordinate(part, integral(place_aft, spot), edge_motions, point(1), motion(1, :))
    call read_coordinate(part, integral(place_side, spot), edge_motions, point(2), motion(2, :))
    call read_coordinate(part, integral(place_up, spot), edge_motions, point(3), motion(3, :))

  end subroutine read_point

  !=====================================================================!
  ! Reads one coordinate of a point, and how it moves with each number.
  !=====================================================================!

  impure subroutine read_coordinate(part, coordinate, edge_motions, amount, motion)

    integer     , intent(in)  :: part
    class(field), intent(in)  :: coordinate
    real(dp)    , intent(in)  :: edge_motions(:, :)
    real(dp)    , intent(out) :: amount, motion(:)
    class(field), allocatable :: gradient
    integer                   :: joint, entry

    amount   = total(coordinate, former)
    gradient = coordinate % partial(former)

    numbers: do entry = 1, num_numbers
       motion(entry) = total(design % field(trim(number_names(entry))), gradient)
    end do numbers

    joints: do joint = 1, num_joints
       if (joint_surface(joint) == part) motion = motion + total(reach % field(edge_name(joint)), gradient) * edge_motions(:, joint)
    end do joints

  end subroutine read_coordinate

  !=====================================================================!
  ! Sends the flight of the settings: its balance, the wing along its
  ! span, and the derivatives of the drag by every number.
  !=====================================================================!

  impure subroutine send_flight()

    character(len=17), allocatable :: drag_numbers(:)   ! the numbers whose derivatives are sent
    integer                        :: item, entry

    call link % begin('flight')
    call link % put('drag', 1.0e3_dp * integral_value(drag, omega))
    call link % put('friction_drag', pressure * friction * total(skin_area, former))
    call link % put('mass', 1.0e3_dp * total(mass, former))
    call link % put('weight', 9.81e3_dp * total(mass, former))

    unknown_angles: do item = 1, merge(3, 6, is_symmetric(question))
       call link % put(trim(balance(item)), number_value(balance(item)) * merge(pressure, 1.0_dp, balance(item) == 'thrust'))
    end do unknown_angles

    if (is_symmetric(question)) call link % put('stability', stability_margin())

    call link % send()

    call send_strip(-1.0_dp, 'wing_port')
    call send_strip(1.0_dp, 'wing_starboard')

    ! In kN and the units of each number
    call link % begin('drag')
    drag_numbers = [character(len=17) :: number_names(:num_numbers), 'skin_thickness', 'payload_place']
    call link % put('names', drag_numbers)
    call link % put('derivatives', [(number_slope(drag_numbers(entry)), entry = 1, size(drag_numbers))])
    call link % send()

  end subroutine send_flight

  !=====================================================================!
  ! Sends one side of the wing in flight, at places along its span.
  !=====================================================================!

  impure subroutine send_strip(side, name)

    real(dp)        , intent(in)  :: side   ! 1 to starboard, -1 to port
    character(len=*), intent(in)  :: name
    character(len=:), allocatable :: half   ! of the airplane, '_port' or blank
    real(dp)                      :: speed

    half  = trim(halves(merge(1, 2, side > 0.0_dp .or. is_symmetric(question))))
    speed = sqrt(pressure / air_density)

    call link % begin('strip')
    call link % put('name', name)
    call link % put('span', number_value('wing_span'))
    call link % put('y', side * span_values(shape_number('wing_root') + shape_number('wing_span') * place, omega, num_places))
    call link % put('circulation', speed * span_values(circulation(1, side, 'lift', quarter_turn * x), omega, num_places))
    call link % put('downwash', speed * span_values(wake_downwash(1, side, 'lift', place), omega, num_places))

    elasticity: if (is_elastic(question)) then

       call link % put('deflection', span_values(omega % field('rise' // half), omega, num_places))
       call link % put('twist', span_values(omega % field('twist' // half), omega, num_places))
       call link % put('stress', largest_stress * section_stress(half))

    end if elasticity

    call link % send()

  end subroutine send_strip

  !=====================================================================!
  ! The largest stress around the section, over the one allowed, at
  ! equal parts of the span, from the root to the tip. It is zero at the
  ! tip, where the skin ends and its formula is zero over zero.
  !=====================================================================!

  impure function section_stress(half) result(stress)

    character(len=*), intent(in)          :: half              ! of the airplane, '_port' or blank
    integer         , parameter           :: num_angles = 20   ! that a quarter turn is cut into
    real(dp)                              :: stress(num_places)
    class(manifold) , allocatable, target :: line
    integer                               :: item

    stress = 0.0_dp

    angles: do item = 1, num_angles - 1

       line = square % slice(y - real(item, dp) / num_angles)

       if (len_trim(half) == 0) stress(:num_places - 1) = max(stress(:num_places - 1), span_values(skin_stress, line, num_places - 1))
       if (len_trim(half) > 0)  stress(:num_places - 1) = max(stress(:num_places - 1), span_values(skin_stress_port, line, num_places - 1))

       deallocate(line)

    end do angles

    stress = sqrt(stress)

  end function section_stress

  !=====================================================================!
  ! The values of a quantity on a line along the span at equal parts of
  ! it, from the root toward the tip, which is the last of num_places.
  !=====================================================================!

  impure function span_values(quantity, line, num_values) result(values)

    class(field)   , intent(in)          :: quantity
    class(manifold), intent(in), target  :: line
    integer        , intent(in)          :: num_values
    real(dp)                             :: values(num_values)
    class(manifold), allocatable, target :: spot
    integer                              :: item

    parts: do item = 1, num_values

       spot         = line % slice(x - acos(real(item - 1, dp) / (num_places - 1)) / quarter_turn)
       values(item) = integral_value(quantity, spot)
       deallocate(spot)

    end do parts

  end function span_values

  !=====================================================================!
  ! Sends the airplane of least drag: its numbers, and what each bound
  ! became. The numbers then change those of the settings.
  !=====================================================================!

  impure subroutine send_least()

    integer  :: item, num_free
    real(dp) :: given(size(free_numbers)), least(size(free_numbers))

    num_free = count(free_numbers /= '')

    numbers: do item = 1, num_free

       given(item) = given_number(free_numbers(item))
       least(item) = number_value(free_numbers(item))

    end do numbers

    call link % begin('least')
    call link % put('drag', 1.0e3_dp * integral_value(drag, omega))
    call link % put('names', free_numbers(:num_free))
    call link % put('start', given(:num_free))
    call link % put('values', least(:num_free))
    call link % send()

    ! One stage more only sends the bounds
    stage = 5
    call add_conditions()

    changes: do item = 1, num_free
       call add_change(free_numbers(item), least(item))
    end do changes

  end subroutine send_least

  !=====================================================================!
  ! The sum over the modes of a surface, each a function of the place
  ! cos(q): sin(m q) / sin(q), times m where the power is 1. With the
  ! step 2 the m are odd, and the two sides are alike.
  !=====================================================================!

  impure function series(item, side, name, power, line_place) result(total)

    integer         , intent(in)  :: item      ! the surface
    real(dp)        , intent(in)  :: side      ! 1 to starboard, -1 to port
    character(len=*), intent(in)  :: name      ! of the fields that are summed
    integer         , intent(in)  :: power     ! of m
    class(field)    , intent(in)  :: line_place
    class(field)    , allocatable :: total
    class(field)    , allocatable :: coefficient
    character(len=:), allocatable :: label     ! of the fields, before the number of the mode
    real(dp)        , allocatable :: factor(:, :)
    character(len=2)              :: digits
    integer                       :: largest   ! m
    integer                       :: step      ! of m
    integer                       :: mode, term

    ! The two sides of a wing are one line. Two fins are two lines, and
    ! each has sines of its own
    label = trim(surfaces(item)) // trim(merge('_port', '     ', is_upright(item) .and. side < 0.0_dp)) // '_' // name // '_'

    largest = merge(23, 11, is_blended)
    step    = merge(2, 1, is_symmetric(question) .or. item == 3)

    allocate(factor(-1:largest, 0:largest))

    ! Each function by the powers of 2 cos(q)
    factor       = 0.0_dp
    factor(0, 1) = 1.0_dp

    recurrence: do mode = 2, largest
       factor(0:, mode) = factor(:largest - 1, mode - 1) - factor(0:, mode - 2)
    end do recurrence

    powers: do term = 0, largest - 1, step
       modes: do mode = term + 1, largest, 2

          write(digits, '(i0)') mode
          call collect(coefficient, factor(term, mode) * real(mode, dp) ** power * design % field(label // trim(digits)))

       end do modes

       call collect(total, coefficient * (2.0_dp * side * line_place) ** term)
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
