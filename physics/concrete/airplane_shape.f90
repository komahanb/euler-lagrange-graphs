!=====================================================================!
! The shape of an airplane by the numbers of its parts: two round
! bodies, the fuselage and the engine, and four surfaces, the wing, the
! tail, the fin and the pylon that carries the engine. The station s
! goes from 0 at the nose of a body to 1 at its end, and its skin is a
! circle there, whose axis may rise toward the end:
!
!      sideways ** 2 + (height - rise s ** 6) ** 2 = radius ** 2 e,
!      e = (1 - (1 - s) ** p) (1 - s ** q) ** 3,
!      p = 12 and q = 8 for the fuselage, 24 and 5 for the engine.
!
! A point of a surface is at the distance d along the span, at the angle
! a around the section, and at the part f of its half thickness, from
! -1 on one face to 1 on the other. The wing has its span sideways:
!
!      axial = front + sweep d + c sin(a) ** 2,
!      sideways = root + d,
!      height = level + dihedral d + f c thickness sin(a) cos(a) ** 3,
!      c = chord (1 - (1 - taper) d / span).
!
! The fin and the pylon have their span upward, so there the last two
! change places.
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
! Two questions are asked of the one statement:
!
!      the volume and its derivatives by the 48 numbers, each fixed by
!          a law, whose multiplier is minus the derivative;
!      the length and the radius of the fuselage with the least skin,
!          for the same volume, with each joint at least half as deep as
!          the given one, as in the first library.
!
! In the second the volume is an integral of numbers and states, so its
! multiplier is an unknown of the objective. The skin is that of the
! whole fuselage, with the part that the surfaces cover. A shorter and
! wider fuselage has less skin, and what stops it is the rear edge of
! the tail, which has to stay inside: without the joints the answer was
! 29.9 m, and the tail starts at 30.2 m. From the given airplane Newton
! left the shapes that have a joint, so a first stage states this one
! bound as a law, and the second states all twenty as inequalities.
!
! Some numbers are fixed by the symmetry of the airplane, such as the
! place of the fuselage to the side. Their derivatives are those of one
! side counted twice, and say nothing of an airplane.
!
! The numbers are those of the plain airplane of the first library. The
! first question is then asked of three others: one with a long wing,
! one swept far back, and one with a wide fuselage. For these the volume
! is compared, and its growth when all numbers grow in proportion. The
! reference is a separate computation, which finds the joint at each
! point and takes differences for the derivatives. The largest
! differences are those of the length and the radius of the engine, 7
! parts in 10,000: its blunt nose is coarse on this basis. On a finer
! one, of degree 6, they fall to 3 in a million.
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

  real(dp), parameter :: half_turn = acos(-1.0_dp)   ! pi
  integer             :: item

  ! The four airplanes
  integer         , parameter :: num_airplanes                   = 4                                                                    ! of the first library with a fuselage
  character(len=5), parameter :: airplanes(num_airplanes)        = [character(len=5) :: 'plain', 'long', 'swept', 'wide']               ! their names
  real(dp)        , parameter :: volume_reference(num_airplanes) = [412.1280045_dp, 211.3850657_dp, 296.1103107_dp, 727.5683056_dp]     ! in m3, by the separate computation
  real(dp)        , parameter :: growth_reference(num_airplanes) = [1314.9661676_dp, 708.2770989_dp, 991.3999537_dp, 2294.8616416_dp]   ! of the volume with all numbers in proportion
  integer                     :: airplane                        = 1                                                                    ! the one that is stated

  ! The two round bodies
  integer         , parameter :: num_bodies                    = 2                                                                                                                                ! the fuselage and the engine
  character(len=8), parameter :: bodies(num_bodies)            = [character(len=8) :: 'fuselage', 'engine']                                                                                       ! their names
  character(len=9), parameter :: body_numbers(6)               = [character(len=9) :: 'front', 'side', 'height', 'length', 'radius', 'rise']                                                      ! the names of their numbers
  integer                     :: nose_power(num_bodies)        = [12, 24]                                                                                                                         ! the power of the profile at the nose
  integer                     :: end_power(num_bodies)         = [8, 5]                                                                                                                           ! and at the end
  real(dp)        , parameter :: body_multiplicity(num_bodies) = [1.0_dp, 2.0_dp]                                                                                                                 ! two, one on each side, or one
  real(dp)        , parameter :: plain_bodies(6, num_bodies)   = reshape([0.0_dp, 0.0_dp, 0.0_dp, 36.0_dp, 2.0_dp, 1.1_dp, 11.2_dp, 5.9_dp, -2.3_dp, 4.8_dp, 1.15_dp, 0.0_dp], [6, num_bodies])   ! in m
  real(dp)                    :: given_bodies(6, num_bodies)   = plain_bodies                                                                                                                     ! of the airplane that is stated

  ! The four surfaces
  integer         , parameter :: num_surfaces                       = 4                                                                                                                                                                                                                                                                                                                                               ! the wing, the tail, the fin and the pylon
  character(len=8), parameter :: surfaces(num_surfaces)             = [character(len=8) :: 'wing', 'tail', 'fin', 'pylon']                                                                                                                                                                                                                                                                                            ! their names
  character(len=9), parameter :: surface_numbers(9)                 = [character(len=9) :: 'front', 'root', 'level', 'span', 'chord', 'taper', 'sweep', 'dihedral', 'thickness']                                                                                                                                                                                                                                      ! the names of their numbers
  logical         , parameter :: is_upright(num_surfaces)           = [.false., .false., .true., .true.]                                                                                                                                                                                                                                                                                                              ! whether the span goes up
  real(dp)        , parameter :: surface_multiplicity(num_surfaces) = [2.0_dp, 2.0_dp, 1.0_dp, 2.0_dp]                                                                                                                                                                                                                                                                                                                ! two, one on each side, or one
  real(dp)        , parameter :: plain_surfaces(9, num_surfaces)    = reshape([11.4_dp, 0.0_dp, -1.0_dp, 17.0_dp, 7.2_dp, 0.24_dp, 0.52_dp, 0.09_dp, 0.2_dp, 30.2_dp, 0.0_dp, 0.8_dp, 6.2_dp, 4.0_dp, 0.35_dp, 0.62_dp, 0.1_dp, 0.17_dp, 27.6_dp, 0.7_dp, 0.0_dp, 7.0_dp, 6.0_dp, 0.35_dp, 0.8_dp, 0.0_dp, 0.17_dp, 11.6_dp, -2.1_dp, 5.9_dp, 1.63_dp, 3.4_dp, 1.0_dp, 2.0_dp, 0.0_dp, 0.13_dp], [9, num_surfaces])   ! in m and radians
  real(dp)                    :: given_surfaces(9, num_surfaces)    = plain_surfaces                                                                                                                                                                                                                                                                                                                                  ! of the airplane that is stated

  ! The five joints
  integer         , parameter :: num_joints                               = 5                                                                                                                                                                                                          ! of a surface with a host
  integer         , parameter :: joint_surface(num_joints)                = [(min(item, num_surfaces), item = 1, num_joints)]                                                                                                                                                          ! the surface of each, the pylon twice
  character(len=8), parameter :: joint_host(num_joints)                   = [character(len=8) :: 'fuselage', 'fuselage', 'fuselage', 'engine', 'wing']                                                                                                                                 ! and its host
  logical         , parameter :: is_end(num_joints)                       = [.false., .false., .false., .false., .true.]                                                                                                                                                               ! whether the surface ends there
  real(dp)        , parameter :: near_distance(num_joints, num_airplanes) = reshape([1.7_dp, 0.6_dp, 0.7_dp, 0.6_dp, 1.45_dp, 1.2_dp, 0.5_dp, 0.5_dp, 0.5_dp, 1.35_dp, 1.1_dp, 0.5_dp, 0.6_dp, 0.6_dp, 1.0_dp, 1.9_dp, 0.7_dp, 0.7_dp, 0.6_dp, 1.1_dp], [num_joints, num_airplanes])   ! of the joint along the span, in m
  real(dp)        , parameter :: corner_angles(4)                         = [0.0_dp, 0.5_dp, 1.0_dp / 6.0_dp, -1.0_dp / 6.0_dp] * half_turn                                                                                                                                            ! at the two edges and where it is thickest

  ! The derivatives of the volume, by the separate computation
  real(dp)                 , parameter           :: body_reference(6, num_bodies)      = reshape([-0.5268103_dp, -8.7818032_dp, 1.0164700_dp, 8.6671715_dp, 318.5162547_dp, -0.9848718_dp, -0.2185897_dp, 0.0000000_dp, -0.7431169_dp, 5.4210954_dp, 45.8770057_dp, -0.0635340_dp], [6, num_bodies])                                                                                                                                                                                                                                                                                                                                                    ! in the order of body_numbers
  real(dp)                 , parameter           :: surface_reference(9, num_surfaces) = reshape([0.0793092_dp, 7.0657706_dp, -2.4572029_dp, 3.3956204_dp, 12.6312310_dp, 61.4555284_dp, 0.4212869_dp, 0.0133328_dp, 227.0552835_dp, 0.3283185_dp, 1.5667451_dp, 0.5906019_dp, 1.0051111_dp, 2.4696760_dp, 6.6582991_dp, 0.2735308_dp, 0.5066898_dp, 27.6627413_dp, 0.1871228_dp, 1.8945469_dp, 0.0000000_dp, 1.1297875_dp, 2.0676332_dp, 8.4467484_dp, 0.1735043_dp, 0.0000000_dp, 35.2838058_dp, 0.1506495_dp, -0.3012990_dp, 0.1492875_dp, 0.0000000_dp, 0.5235110_dp, 1.0210259_dp, 0.0535621_dp, 0.1998973_dp, 5.5893072_dp], [9, num_surfaces])   ! in the order of surface_numbers
  type(continuous_manifold)                      :: along, across, design
  class(manifold)          , allocatable, target :: beyond, reach, above, turn, square
  class(field)             , allocatable         :: x, y, volume, skin, solution, former, guess
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: corner, stage
  real(dp)                                       :: body_slope(6, num_bodies), surface_slope(9, num_surfaces)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           ! the derivatives of the volume
  real(dp)                                       :: whole_volume, given_skin, given_depth(4, num_joints), found(3)

  ! The square whose two coordinates cover each part of the airplane
  x      = along % coordinate('x')
  beyond = along % slice(along % inequality(-x))
  reach  = beyond % slice(beyond % inequality(x - 1.0_dp))
  y      = across % coordinate('y')
  above  = across % slice(across % inequality(-y))
  turn   = above % slice(above % inequality(y - 1.0_dp))
  square = reach * turn

  allocate(square % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 4, 0))

  call state_airplane()
  call state_skin()
  call find_derivatives()

  whole_volume = total(integral(volume, square), former)
  given_skin   = total(integral(skin, square), former)
  print '(a, f16.9)', ' the volume', whole_volume

  if (abs(whole_volume / volume_reference(1) - 1) > 2.0e-4_dp) error stop ' FAIL : the volume of the airplane'

  call check_derivatives()

  depths: do item = 1, num_joints
     edges: do corner = 1, 4
        given_depth(corner, item) = total(design % unknown(depth_name(corner, item)), former)
     end do edges

     print '(a, 4f12.6)', ' the depth of the ' // surfaces(joint_surface(item)) // ' in the ' // joint_host(item), given_depth(:, item)

  end do depths

  ! The least skin with that volume, the length and the radius free. The
  ! first stage puts the rear edge of the tail at half its depth
  stages: do stage = 1, 2

     deallocate(problem)
     problem = integral(skin + design % unknown('volume_multiplier') * (volume - whole_volume), square) + laws
     call fix_numbers(.true.)

     if (stage == 1) call problem % add(design % unknown('bound_' // depth_name(2, 2)) * design % residual(0.5_dp - design % unknown(depth_name(2, 2)) / given_depth(2, 2)))
     if (stage == 2) call bound_depths()

     solution = problem % unknowns()
     call problem % minimize(solution, guess = former)
     deallocate(former)
     former = solution
     deallocate(solution)

  end do stages

  found(1) = total(integral(skin, square), former)
  found(2) = total(design % unknown('fuselage_length'), former)
  found(3) = total(design % unknown('fuselage_radius'), former)
  print '(a, 2f15.8, a, 2f14.9)', ' the skin of the fuselage, given and least', given_skin, found(1), '   length and radius', found(2:)

  if (abs(given_skin / 370.3738921_dp - 1) > 2.0e-4_dp) error stop ' FAIL : the skin of the given fuselage'
  if (abs(found(1) / 368.2609594_dp - 1) > 2.0e-4_dp) error stop ' FAIL : the least skin of the fuselage'
  if (any(abs(found(2:) / [35.5800808_dp, 2.0114998_dp] - 1) > 1.0e-6_dp)) error stop ' FAIL : the fuselage of the least skin'

  call check_airplanes()

  print '(a)', ' PASS : the shape of an airplane by the contract'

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
  ! States the volume and the laws of the joints, with a guess of each
  ! unknown.
  !=====================================================================!

  impure subroutine state_airplane()

    integer :: part

    volume = 0.0_dp * x

    round_bodies: do part = 1, num_bodies
       call add_body(part)
    end do round_bodies

    ! The pylon has no tip: its volume is between its two joints
    closed_surfaces: do part = 1, num_surfaces - 1
       call add_surface(part)
    end do closed_surfaces

    joints: do part = 1, num_joints

       call add_joint(part)
       call add_depths(part)

    end do joints

  end subroutine state_airplane

  !=====================================================================!
  ! Adds the volume of a round body.
  !=====================================================================!

  impure subroutine add_body(part)

    integer     , intent(in)  :: part
    class(field), allocatable :: angle, station, length, radius

    length  = design % unknown(trim(bodies(part)) // '_length')
    radius  = design % unknown(trim(bodies(part)) // '_radius')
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
    class(field), allocatable :: angle, place, closing, span, chord, taper, thickness

    span      = design % unknown(trim(surfaces(part)) // '_span')
    chord     = design % unknown(trim(surfaces(part)) // '_chord')
    taper     = design % unknown(trim(surfaces(part)) // '_taper')
    thickness = design % unknown(trim(surfaces(part)) // '_thickness')
    angle     = half_turn / 2 * x
    place     = cosine(angle) ** 2
    closing   = sine(angle) ** 2 * (1.0_dp + place) * (1.0_dp + place ** 2) * (1.0_dp + place ** 4)

    call volume % add(surface_multiplicity(part) * half_turn ** 2 / 8 * sine(angle) * cosine(angle) * chord ** 2 * thickness * span * (1.0_dp - (1.0_dp - taper) * place) ** 2 * root(closing))

  end subroutine add_surface

  !=====================================================================!
  ! Adds the law of a joint, and takes off the volume of the surface
  ! inside its host. Where a surface ends, what is before the joint is
  ! added.
  !=====================================================================!

  impure subroutine add_joint(part)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: label, surface
    class(field)    , allocatable :: angle, relative, sine_square, joint, law, chord, narrowing, thickness

    label       = trim(surfaces(joint_surface(part))) // '_' // trim(joint_host(part))
    joint       = square % unknown(label)
    angle       = half_turn / 2 * x
    sine_square = sine(angle) ** 2
    relative    = (2.0_dp * y - 1.0_dp) * sine(angle) * cosine(angle) ** 3

    call state_law(part, joint, sine_square, relative, law)

    ! A sum of laws starts from its first
    sums: if (part == 1) then

       laws  = square % unknown('lambda_' // label) * square % residual(law)
       guess = square % residual(joint - near_distance(part, airplane))

    else

       call laws % add(square % unknown('lambda_' // label) * square % residual(law))
       call guess % add(square % residual(joint - near_distance(part, airplane)))

    end if sums

    surface   = trim(surfaces(joint_surface(part)))
    chord     = design % unknown(surface // '_chord')
    thickness = design % unknown(surface // '_thickness')
    narrowing = (1.0_dp - design % unknown(surface // '_taper')) / design % unknown(surface // '_span')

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
    class(field)    , allocatable :: span, distance, sine_square, relative, law

    span        = design % unknown(trim(surfaces(joint_surface(part))) // '_span')
    distance    = merge(0.999_dp, 0.0_dp, is_end(part)) * span
    sine_square = sin(angle) ** 2 * span ** 0
    relative    = sin(angle) * cos(angle) ** 3 * span ** 0

    call state_law(part, distance, sine_square, relative, law)
    call laws % add(design % unknown('nu_' // name) * design % residual(design % unknown(name) + law))
    call guess % add(design % residual(design % unknown(name) - 1.0_dp))

  end subroutine add_depth

  !=====================================================================!
  ! The law of the host at a point of the surface: at a distance along
  ! its span, at the square of the sine of the angle around the section,
  ! and at a height relative to its thickness.
  !=====================================================================!

  impure subroutine state_law(part, distance, sine_square, relative, law)

    integer         , intent(in)               :: part
    class(field)    , intent(in)               :: distance, sine_square, relative
    class(field)    , allocatable, intent(out) :: law
    character(len=:), allocatable              :: surface
    class(field)    , allocatable              :: front, base, level, span, chord, taper, sweep, dihedral, thickness, local_chord, axial, lateral, along_span, sideways, height
    integer                                    :: body

    surface   = trim(surfaces(joint_surface(part)))
    front     = design % unknown(surface // '_front')
    base      = design % unknown(surface // '_root')
    level     = design % unknown(surface // '_level')
    span      = design % unknown(surface // '_span')
    chord     = design % unknown(surface // '_chord')
    taper     = design % unknown(surface // '_taper')
    sweep     = design % unknown(surface // '_sweep')
    dihedral  = design % unknown(surface // '_dihedral')
    thickness = design % unknown(surface // '_thickness')

    local_chord = chord * (1.0_dp - (1.0_dp - taper) * distance / span)
    axial       = front + sweep * distance + local_chord * sine_square
    lateral     = level + dihedral * distance + local_chord * thickness * relative
    along_span  = base + distance

    ! Up and sideways change places for a surface whose span goes up
    directions: if (is_upright(joint_surface(part))) then

       sideways = 1.0_dp * lateral
       height   = 1.0_dp * along_span

    else

       sideways = 1.0_dp * along_span
       height   = 1.0_dp * lateral

    end if directions

    body = findloc(bodies, joint_host(part), 1)

    if (body > 0) call state_body_law(body, axial, sideways, height, law)
    if (body == 0) call state_wing_law(axial, sideways, height, law)

  end subroutine state_law

  !=====================================================================!
  ! The law of the skin of a round body at a point.
  !=====================================================================!

  impure subroutine state_body_law(body, axial, sideways, height, law)

    integer         , intent(in)               :: body
    class(field)    , intent(in)               :: axial, sideways, height
    class(field)    , allocatable, intent(out) :: law
    character(len=:), allocatable              :: name
    class(field)    , allocatable              :: base, radius, rise, station

    name    = trim(bodies(body))
    base    = design % unknown(name // '_height')
    radius  = design % unknown(name // '_radius')
    rise    = design % unknown(name // '_rise')
    station = (axial - design % unknown(name // '_front')) / design % unknown(name // '_length')

    law = (sideways - design % unknown(name // '_side')) ** 2 + (height - base - rise * station ** 6) ** 2 &
         & - radius ** 2 * (1.0_dp - (1.0_dp - station) ** nose_power(body)) * (1.0_dp - station ** end_power(body)) ** 3

  end subroutine state_body_law

  !=====================================================================!
  ! The law of the skin of the wing at a point.
  !=====================================================================!

  impure subroutine state_wing_law(axial, sideways, height, law)

    class(field), intent(in)               :: axial, sideways, height
    class(field), allocatable, intent(out) :: law
    class(field), allocatable              :: span, distance, local_chord, middle, chord_fraction

    span           = design % unknown('wing_span')
    distance       = sideways - design % unknown('wing_root')
    local_chord    = design % unknown('wing_chord') * (1.0_dp - (1.0_dp - design % unknown('wing_taper')) * distance / span)
    middle         = design % unknown('wing_level') + design % unknown('wing_dihedral') * distance
    chord_fraction = (axial - design % unknown('wing_front') - design % unknown('wing_sweep') * distance) / local_chord

    law = (height - middle) ** 2 - (local_chord * design % unknown('wing_thickness')) ** 2 * (1.0_dp - (distance / span) ** 8) * chord_fraction * (1.0_dp - chord_fraction) ** 3

  end subroutine state_wing_law

  !=====================================================================!
  ! The skin of the fuselage: twice the half from below to above. Its
  ! stations are closer at the nose and at the end, where the radius
  ! falls to zero as a power below 2 of the distance, and the factors of
  ! the profile are written without a difference of close numbers.
  !=====================================================================!

  impure subroutine state_skin()

    class(field), allocatable :: angle, station, stretch, opening, closing, profile, profile_slope, length, radius, rise

    length        = design % unknown('fuselage_length')
    radius        = design % unknown('fuselage_radius')
    rise          = design % unknown('fuselage_rise')
    angle         = half_turn / 2 * x
    station       = cosine(angle) ** 2
    stretch       = half_turn * sine(angle) * cosine(angle)
    closing       = sine(angle) ** 2 * (1.0_dp + station) * (1.0_dp + station ** 2) * (1.0_dp + station ** 4)
    opening       = station * (1.0_dp + sine(angle) ** 2) * (1.0_dp + sine(angle) ** 4) * (1.0_dp + sine(angle) ** 8 + sine(angle) ** 16)
    profile       = opening * closing ** 3
    profile_slope = 12.0_dp * sine(angle) ** 22 * closing ** 3 - 24.0_dp * opening * closing ** 2 * station ** 7
    deallocate(angle)
    angle = half_turn * (y - 0.5_dp)
    skin  = 2 * half_turn * stretch * radius * root(length ** 2 * profile + (radius * profile_slope / 2.0_dp + 6.0_dp * rise * station ** 5 * root(profile) * sine(angle)) ** 2)

  end subroutine state_skin

  !=====================================================================!
  ! Fixes the numbers of the airplane at the given ones, by a law each.
  ! The length and the radius of the fuselage may be free.
  !=====================================================================!

  impure subroutine fix_numbers(free_fuselage)

    logical, intent(in) :: free_fuselage
    integer             :: part, entry

    round_bodies: do part = 1, num_bodies
       body_entries: do entry = 1, 6

          if (free_fuselage .and. part == 1 .and. any(entry == [4, 5])) cycle body_entries

          call fix_number(trim(bodies(part)) // '_' // trim(body_numbers(entry)), given_bodies(entry, part))

       end do body_entries
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       surface_entries: do entry = 1, 9
          call fix_number(trim(surfaces(part)) // '_' // trim(surface_numbers(entry)), given_surfaces(entry, part))
       end do surface_entries
    end do all_surfaces

  end subroutine fix_numbers

  !=====================================================================!
  ! Fixes one number by a law, which is also its guess.
  !=====================================================================!

  impure subroutine fix_number(name, given)

    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: given

    call guess % add(design % residual(design % unknown(name) - given))
    call problem % add(design % unknown('kappa_' // name) * design % residual(design % unknown(name) - given))

  end subroutine fix_number

  !=====================================================================!
  ! Each joint is at least half as deep as the given one.
  !=====================================================================!

  impure subroutine bound_depths()

    integer :: part, edge

    joints: do part = 1, num_joints
       corners: do edge = 1, 4
          call problem % add(design % unknown('bound_' // depth_name(edge, part)) * design % inequality(0.5_dp - design % unknown(depth_name(edge, part)) / given_depth(edge, part)))
       end do corners
    end do joints

  end subroutine bound_depths

  !=====================================================================!
  ! Finds the volume and its derivatives by the numbers, each fixed by a
  ! law, whose multiplier is minus the derivative.
  !=====================================================================!

  impure subroutine find_derivatives()

    integer :: part, entry

    problem = integral(volume, square) + laws
    call fix_numbers(.false.)

    former = problem % unknowns()
    call problem % minimize(former, guess = guess)

    round_bodies: do part = 1, num_bodies
       body_entries: do entry = 1, 6
          body_slope(entry, part) = -total(design % unknown('kappa_' // trim(bodies(part)) // '_' // trim(body_numbers(entry))), former)
       end do body_entries
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       surface_entries: do entry = 1, 9
          surface_slope(entry, part) = -total(design % unknown('kappa_' // trim(surfaces(part)) // '_' // trim(surface_numbers(entry))), former)
       end do surface_entries
    end do all_surfaces

  end subroutine find_derivatives

  !=====================================================================!
  ! Prints the derivatives of the volume, and compares them with the
  ! reference.
  !=====================================================================!

  impure subroutine check_derivatives()

    integer :: part

    print '(a)', ' its derivatives by the numbers of each part'

    round_bodies: do part = 1, num_bodies
       print '(a, 9f13.7)', '   ' // bodies(part), body_slope(:, part)
    end do round_bodies

    all_surfaces: do part = 1, num_surfaces
       print '(a, 9f13.7)', '   ' // surfaces(part), surface_slope(:, part)
    end do all_surfaces

    if (any(abs(body_slope - body_reference) > 1.0e-3_dp * max(1.0_dp, abs(body_reference)))) error stop ' FAIL : the derivatives by the numbers of the bodies'
    if (any(abs(surface_slope - surface_reference) > 2.0e-4_dp * max(1.0_dp, abs(surface_reference)))) error stop ' FAIL : the derivatives by the numbers of the surfaces'

  end subroutine check_derivatives

  !=====================================================================!
  ! Asks the first question of each other airplane. The change of its
  ! volume when all numbers grow in proportion is the sum of each number
  ! with its derivative, so one number compares all of them.
  !=====================================================================!

  impure subroutine check_airplanes()

    real(dp) :: growth

    others: do airplane = 2, num_airplanes

       deallocate(problem, laws, guess, volume, former)
       call set_airplane()
       call state_airplane()
       call find_derivatives()

       whole_volume = total(integral(volume, square), former)
       growth       = sum(given_bodies * body_slope) + sum(given_surfaces * surface_slope)
       print '(a, 2f16.7)', ' the volume and its growth, ' // airplanes(airplane), whole_volume, growth

       if (abs(whole_volume / volume_reference(airplane) - 1) > 5.0e-4_dp) error stop ' FAIL : the volume of another airplane'
       if (abs(growth / growth_reference(airplane) - 1) > 5.0e-4_dp) error stop ' FAIL : the growth of another airplane'

    end do others

  end subroutine check_airplanes

  !=====================================================================!
  ! Sets the numbers of another airplane: those of the plain one, with
  ! the changes of the first library.
  !=====================================================================!

  impure subroutine set_airplane()

    given_bodies   = plain_bodies
    given_surfaces = plain_surfaces

    changes: if (airplanes(airplane) == 'long') then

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

    else if (airplanes(airplane) == 'swept') then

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

    else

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

    end if changes

  end subroutine set_airplane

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

end program airplane_shape
