!=====================================================================!
! The hinge of a steel moving container, its door closed or open, on
! level, sloping and uneven ground.
!
! The container is a box of 1.47 by 2.41 by 2.08 m. Its floor, roof, two
! sides, back and door are panels that stretch, shear and bend, in a
! frame of steel tubes. The door is fastened to a wide post of sheet
! steel by a hinge over its whole height, at 20 places. The closed door
! is latched to the right side at two places, and a hand holds the edge
! of the open one. The box weighs 227 kg, 45 kg of it the door, and the
! goods 907 kg.
!
! Every joint is a spring, so one form of energy, half of a stiffness
! times the square of a stretch, serves for the panels, the frame, the
! seams, the hinge and the ground. The box at rest has the least energy,
! less the work of the weights. That is the objective.
!
! The laws are that each foot moves with the side above it, that the
! hand does not move, and the ground, which is an inequality at each
! foot: a foot is not below the ground. Its multiplier is the push of
! the ground, which is never a pull.
!
! The open door on level ground pulls at the top of the hinge and pushes
! at the bottom, with about 100 N at a fastening. The closed door over
! ground that is 20 mm lower at the front foot of the hinge does the
! opposite: it pulls at the bottom and pushes at the top, with about
! 250 N, since the foot across from the low one is lifted and the door
! braces the front. The latches decide this. Where they slip up and
! down, the door pulls at the top again, with about 60 N, and pushes at
! the bottom with about 130 N.
!
! The outer dimensions, the weight and the goods are as published. The
! weight of the door, the thicknesses of the steel, the stiffnesses and
! the spacing of the fastenings are not, so they are assumed. With a
! hinge ten times softer or stiffer, the largest load of a fastening is
! 127 or 529 N in the second case, and 67 or 742 N in the last. With the
! seams, the ground and the skins ten times softer or stiffer, one at a
! time, and the sheet of the post half or twice as thick, it stays
! between 124 and 281 N in the second case, and between 123 and 235 N in
! the last. These are of the degree 7.
!
! The reference is a separate computation of the same model by the same
! polynomials, of the degree 5 on one cell a panel. With the degree 11
! the largest loads of a fastening are 50, 257, 226, 113, 127 and 198 N,
! in place of 68, 265, 199, 111, 124 and 191 N.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program hinge_load

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  ! Lengths are in m, forces in N and displacements in mm, so that a
  ! stiffness is in kN / m and an energy in mJ
  real(dp)                 , parameter           :: box_breadth            = 1.47_dp                                                                                                                                                                    ! between the middles of the sides
  real(dp)                 , parameter           :: box_length             = 2.41_dp                                                                                                                                                                    ! from the front to the back
  real(dp)                 , parameter           :: box_height             = 2.08_dp                                                                                                                                                                    ! above the floor
  real(dp)                 , parameter           :: post_breadth           = 0.24_dp                                                                                                                                                                    ! of the wide post, at the hinge
  real(dp)                 , parameter           :: front_breadth          = box_breadth - post_breadth                                                                                                                                                 ! from the hinge to the narrow post
  real(dp)                 , parameter           :: latch_height(2)        = [0.21_dp, 0.71_dp] * box_height                                                                                                                                            ! above the floor
  real(dp)                 , parameter           :: hand_height            = 1.0_dp                                                                                                                                                                     ! above the floor, on the edge of the open door
  real(dp)                 , parameter           :: gravity                = 9.81_dp                                                                                                                                                                    ! in m / s ** 2
  real(dp)                 , parameter           :: density                = 7850.0_dp                                                                                                                                                                  ! of steel, in kg / m ** 3
  real(dp)                 , parameter           :: young                  = 2.1e8_dp                                                                                                                                                                   ! the modulus of steel, in kN / m ** 2
  real(dp)                 , parameter           :: contraction            = 0.3_dp                                                                                                                                                                     ! of steel, the ratio of Poisson
  real(dp)                 , parameter           :: rigidity               = young / 2 / (1.0_dp + contraction)                                                                                                                                         ! the modulus of steel in shear
  real(dp)                 , parameter           :: thickness              = 0.002_dp                                                                                                                                                                   ! of the tubes and of the sheet of the wide post
  real(dp)                 , parameter           :: box_mass               = 227.0_dp                                                                                                                                                                   ! in kg, without the goods
  real(dp)                 , parameter           :: front_mass             = 45.0_dp                                                                                                                                                                    ! in kg, of the door
  real(dp)                 , parameter           :: skin_mass              = 2.5_dp                                                                                                                                                                     ! in kg / m ** 2, of a panel
  real(dp)                 , parameter           :: goods_mass             = 907.0_dp                                                                                                                                                                   ! in kg
  real(dp)                 , parameter           :: goods_height           = 0.6_dp                                                                                                                                                                     ! of their centre above the floor
  real(dp)                 , parameter           :: skin(5)                = [1.8e4_dp, 4.0e3_dp, 0.13_dp, 0.0026_dp ** 2, 0.0026_dp ** 2]                                                                                                              ! as add_shell reads it
  real(dp)                 , parameter           :: sheet(5)               = [young * thickness, rigidity * thickness, contraction, thickness ** 2 / 12, thickness ** 2 / 12]                                                                           ! of the wide post
  real(dp)                 , parameter           :: plywood(5)             = [1.5e5_dp, 1.3e4_dp, 0.2_dp, 1.28e-4_dp, 8.0_dp / 1.3e4_dp]                                                                                                                ! of the floor, on its cross members
  real(dp)                 , parameter           :: lip(4)                 = [0.05_dp * thickness, 0.05_dp * thickness ** 3 / 12, thickness * 0.05_dp ** 3 / 12, 0.05_dp * thickness ** 3 / 3]                                                          ! of the wide post, as add_member reads it
  real(dp)                 , parameter           :: seam_stiffness         = 2.0e5_dp                                                                                                                                                                   ! of an edge, by its length
  real(dp)                 , parameter           :: seam_turning           = 20.0_dp                                                                                                                                                                    ! of an edge, by its length, in kN
  real(dp)                 , parameter           :: latch_stiffness        = 2.0e3_dp                                                                                                                                                                   ! in each direction
  real(dp)                 , parameter           :: ground_stiffness       = 2.0e3_dp                                                                                                                                                                   ! under a foot
  real(dp)                 , parameter           :: slide_stiffness        = 100.0_dp                                                                                                                                                                   ! of a foot, sideways
  integer                  , parameter           :: num_welds              = 6                                                                                                                                                                          ! of the wide post, above and below
  real(dp)                 , parameter           :: weld_spacing           = post_breadth / num_welds                                                                                                                                                   ! along the wide post
  integer                  , parameter           :: num_fastenings         = 20                                                                                                                                                                         ! of the hinge
  real(dp)                 , parameter           :: spacing                = box_height / num_fastenings                                                                                                                                                ! of the fastenings
  real(dp)                 , parameter           :: pull_stiffness         = 1.0e4_dp * spacing                                                                                                                                                         ! of a fastening, sideways
  real(dp)                 , parameter           :: lift_stiffness         = 5.0e4_dp * spacing                                                                                                                                                         ! of a fastening, upwards
  real(dp)                 , parameter           :: depth                  = 20.0_dp                                                                                                                                                                    ! of the low ground, in mm
  integer                  , parameter           :: num_cases              = 6                                                                                                                                                                          ! of the door and the ground
  character(len=*)         , parameter           :: case_name(num_cases)   = ['closed, level ground    ', 'closed, low ground      ', 'the second, latches slip', 'open, level ground      ', 'open, slope             ', 'open, low ground        ']   ! as printed
  real(dp)                 , parameter           :: angle(num_cases)       = [0.0_dp, 0.0_dp, 0.0_dp, 90.0_dp, 90.0_dp, 90.0_dp]                                                                                                                        ! of the door, in degrees
  real(dp)                 , parameter           :: slope(num_cases)       = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 5.0_dp, 0.0_dp]                                                                                                                           ! of the ground, down to the front, in degrees
  real(dp)                 , parameter           :: latch_grip(num_cases)  = [1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]                                                                                                                           ! upwards, over that sideways
  integer                  , parameter           :: low_foot(num_cases)    = [0, 1, 1, 0, 0, 2]                                                                                                                                                         ! over the low ground, 0 for none
  integer                  , parameter           :: raised_foot(num_cases) = [0, 4, 4, 0, 0, 2]                                                                                                                                                         ! off the ground in the guess, without which Newton stops too early
  real(dp)                 , parameter           :: push_guess             = 100.0_dp                                                                                                                                                                   ! on a foot that stands, in N, more than the depth in mm
  character(len=*)         , parameter           :: foot_name(4)           = ['left_front ', 'left_back  ', 'right_front', 'right_back ']                                                                                                               ! as the calls of add_foot count them
  type(continuous_manifold)                      :: x_line, y_line, z_line, front_line, post_line, design
  class(manifold)          , allocatable, target :: breadth, length, height, reach, strip, box, front_space, post_space, hinge_space, weld_space
  class(manifold)          , allocatable, target :: side, back, deck, front, post
  class(field)             , allocatable         :: x, y, level, front_place, post_place
  class(field)             , allocatable         :: left_x, left_y, left_z, right_x, right_y, right_z, back_x, back_y, back_z
  class(field)             , allocatable         :: roof_x, roof_y, roof_z, floor_x, floor_y, floor_z, post_x, post_y, post_z
  class(field)             , allocatable         :: front_tangent, front_normal, front_z, hinge_tangent, hinge_normal, hinge_lift
  class(field)             , allocatable         :: energy, solution, amount, foot_push, rest
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: item, place
  real(dp)                                       :: rail(4), sill(4), corner(4), front_frame(4), cosine, sine, fall, descent, error
  real(dp)                                       :: pull(num_fastenings), normal_load(num_fastenings), lift(num_fastenings), push(4)
  real(dp)                                       :: stationary_values(8), reference(8, num_cases)

  ! The pushes at the four feet, the vertical load of the hinge, the
  ! largest load of a fastening, and the pull of the door on the highest
  ! and on the lowest fastening
  reference(:, 1) = [2932.906571225_dp, 2630.886725575_dp, 2859.046135975_dp, 2701.700567225_dp, -33.404314620_dp, 67.975317585_dp, -20.717164413_dp, 38.850352503_dp]
  reference(:, 2) = [231.206003991_dp, 5332.587292795_dp, 5560.746703212_dp, 0.0_dp, 1150.526265594_dp, 264.649199445_dp, -251.777935117_dp, 241.783512993_dp]
  reference(:, 3) = [231.206003988_dp, 5332.587292799_dp, 5560.746703208_dp, 0.0_dp, -441.450000000_dp, 198.828958026_dp, 63.596810277_dp, -118.028643066_dp]
  reference(:, 4) = [3283.641699409_dp, 2464.839862696_dp, 2620.963186214_dp, 2755.095251680_dp, -441.450000000_dp, 111.031999842_dp, 93.615470080_dp, -98.693844417_dp]
  reference(:, 5) = [3414.684562688_dp, 2311.922291560_dp, 2733.055649122_dp, 2622.545263339_dp, -439.770149473_dp, 124.188020882_dp, 107.793483626_dp, -83.968323807_dp]
  reference(:, 6) = [5748.481562108_dp, 0.0_dp, 156.123323515_dp, 5219.935114379_dp, -441.450000000_dp, 190.814513534_dp, 94.891255070_dp, -101.622740569_dp]

  ! The five lines, the panels, and the spaces they bound
  x           = x_line % coordinate('x')
  breadth     = x_line % slice(x_line % inequality(-x) + x_line % inequality(x - box_breadth))
  y           = y_line % coordinate('y')
  length      = y_line % slice(y_line % inequality(-y) + y_line % inequality(y - box_length))
  level       = z_line % coordinate('level')
  height      = z_line % slice(z_line % inequality(-level) + z_line % inequality(level - box_height))
  front_place = front_line % coordinate('front_place')
  reach       = front_line % slice(front_line % inequality(-front_place) + front_line % inequality(front_place - front_breadth))
  post_place  = post_line % coordinate('post_place')
  strip       = post_line % slice(post_line % inequality(-post_place) + post_line % inequality(post_place - post_breadth))
  side        = length * height
  back        = breadth * height
  deck        = breadth * length
  front       = reach * height
  post        = strip * height
  box         = deck * height
  front_space = front * length
  post_space  = post * length
  hinge_space = strip * front
  weld_space  = strip * box

  allocate(deck % basis, source = polynomial(0.0_dp, 1.0_dp, 1, 5, 0, is_locked = .true.))

  ! The displacements, each named by its body and its direction. Those
  ! of the door are along it and off it, so that they turn with it
  left_x        = side % field('left_x')
  left_y        = side % field('left_y')
  left_z        = side % field('left_z')
  right_x       = side % field('right_x')
  right_y       = side % field('right_y')
  right_z       = side % field('right_z')
  back_x        = back % field('back_x')
  back_y        = back % field('back_y')
  back_z        = back % field('back_z')
  roof_x        = deck % field('roof_x')
  roof_y        = deck % field('roof_y')
  roof_z        = deck % field('roof_z')
  floor_x       = deck % field('floor_x')
  floor_y       = deck % field('floor_y')
  floor_z       = deck % field('floor_z')
  post_x        = post % field('post_x')
  post_y        = post % field('post_y')
  post_z        = post % field('post_z')
  front_tangent = front % field('front_tangent')
  front_normal  = front % field('front_normal')
  front_z       = front % field('front_z')

  ! The tubes of the frame
  corner      = tube(0.06_dp, 0.06_dp, thickness)
  rail        = tube(0.05_dp, 0.08_dp, thickness)
  sill        = tube(0.06_dp, 0.10_dp, thickness)
  front_frame = tube(0.08_dp, 0.025_dp, 0.0015_dp)

  cases: do item = 1, num_cases

     if (allocated(problem)) deallocate(problem, solution, rest, hinge_tangent, hinge_normal, hinge_lift)

     cosine  = cos(angle(item) * acos(-1.0_dp) / 180)
     sine    = sin(angle(item) * acos(-1.0_dp) / 180)
     fall    = gravity * cos(slope(item) * acos(-1.0_dp) / 180)
     descent = gravity * sin(slope(item) * acos(-1.0_dp) / 180)

     ! The hinge stretches by the way from the edge of the wide post to
     ! the edge of the door: along the door, off it, and upwards
     hinge_tangent = front_tangent - cosine * post_x + sine * post_y
     hinge_normal  = front_normal - sine * post_x - cosine * post_y
     hinge_lift    = front_z - post_z

     call add_goods()
     call add_sides()
     call add_panels()
     call add_post()
     call add_front()
     call add_hinge()

     call add_foot(1, left_x, left_y, left_z)
     call add_foot(2, left_x, left_y, left_z)
     call add_foot(3, right_x, right_y, right_z)
     call add_foot(4, right_x, right_y, right_z)

     if (angle(item) > 0.0_dp) call add_hand()

     call problem % add(energy)
     solution = problem % fields()
     call problem % minimize(solution, guess = rest)

     fastenings: do place = 1, num_fastenings

        pull(place)        = pull_stiffness * reading(hinge_tangent, fastening(place))
        normal_load(place) = pull_stiffness * reading(hinge_normal, fastening(place))
        lift(place)        = lift_stiffness * reading(hinge_lift, fastening(place))

     end do fastenings

     feet: do place = 1, 4

        if (allocated(amount)) deallocate(amount, foot_push)

        foot_push   = design % field('push_' // foot_name(place))
        amount      = foot_push % value(solution)
        push(place) = sum(amount % values())

     end do feet

     stationary_values = [push, sum(lift), maxval(sqrt(pull ** 2 + normal_load ** 2 + lift ** 2)), pull(num_fastenings), pull(1)]
     error = maxval(abs(stationary_values - reference(:, item))) / maxval(abs(reference(:, item)))

     print '(a, a, 4f8.1, a, 4f8.1)', ' container, ', case_name(item) // '  feet', push, '   hinge', stationary_values(5:)
     print '(a, es10.2)', '   relative error', error

     if (error > 1.0e-6_dp) error stop ' FAIL : the hinge of the container'

  end do cases

  print '(a)', ' PASS : the hinge of the container by the contract'

contains

  !=====================================================================!
  ! A tube of the frame: its area, its bending across its breadth and
  ! across its depth, and its torsion.
  !=====================================================================!

  pure function tube(tube_breadth, tube_depth, sheet_thickness) result(section)

    real(dp), intent(in) :: tube_breadth, tube_depth, sheet_thickness
    real(dp)             :: section(4), inner_breadth, inner_depth, girth

    inner_breadth = tube_breadth - 2 * sheet_thickness
    inner_depth   = tube_depth - 2 * sheet_thickness
    girth         = tube_breadth + tube_depth - 2 * sheet_thickness

    section(1) = 2 * sheet_thickness * girth
    section(2) = (tube_depth * tube_breadth ** 3 - inner_depth * inner_breadth ** 3) / 12
    section(3) = (tube_breadth * tube_depth ** 3 - inner_breadth * inner_depth ** 3) / 12
    section(4) = 2 * sheet_thickness * ((tube_breadth - sheet_thickness) * (tube_depth - sheet_thickness)) ** 2 / girth

  end function tube

  !=====================================================================!
  ! Adds the energy of a spring over a place: half of the stiffness
  ! times the square of the stretch. A panel, a member, an edge and a
  ! fastening are such springs.
  !=====================================================================!

  impure subroutine add_spring(stiffness, stretch, place)

    real(dp)       , intent(in)         :: stiffness
    class(field)   , intent(in)         :: stretch
    class(manifold), intent(in), target :: place

    call energy % add(integral(0.5_dp * stiffness * stretch ** 2, place))

  end subroutine add_spring

  !=====================================================================!
  ! The energy of the weight of one kg, which the slope moves to the
  ! front.
  !=====================================================================!

  impure function weight(motion_y, motion_z) result(work)

    class(field), intent(in)  :: motion_y, motion_z
    class(field), allocatable :: work

    work = descent * motion_y + fall * motion_z

  end function weight

  !=====================================================================!
  ! Where a space meets two, three or four planes: an edge or a corner.
  !=====================================================================!

  impure function meeting(space, first, second, third, fourth) result(place)

    class(manifold), intent(in), target   :: space
    class(field)   , intent(in)           :: first, second
    class(field)   , intent(in), optional :: third, fourth
    class(manifold), allocatable, target  :: plane, place, line, edge

    plane = space % slice(first)

    planes: if (present(fourth)) then

       line  = plane % slice(second)
       edge  = line % slice(third)
       place = edge % slice(fourth)

    else if (present(third)) then

       line  = plane % slice(second)
       place = line % slice(third)

    else
       place = plane % slice(second)
    end if planes

  end function meeting

  !=====================================================================!
  ! The place of a fastening of the hinge.
  !=====================================================================!

  impure function fastening(number) result(place)

    integer        , intent(in)  :: number
    class(manifold), allocatable :: place

    place = meeting(hinge_space, post_place - post_breadth, front_place, level - (number - 0.5_dp) * spacing)

  end function fastening

  !=====================================================================!
  ! The energy of a panel that stretches, shears, bends and twists, and
  ! of its weight. The shell has the stiffness of the stretch and of
  ! the shear, the ratio of Poisson, and the squares of the two lengths
  ! that make the stiffness of the bending and of the twist from them.
  !=====================================================================!

  impure subroutine add_shell(first_motion, second_motion, normal_motion, first, second, panel, shell, load)

    class(field)   , intent(in)         :: first_motion, second_motion, normal_motion, first, second, load
    class(manifold), intent(in), target :: panel
    real(dp)       , intent(in)         :: shell(5)
    real(dp)                            :: stretch_stiffness, coupled_stiffness

    stretch_stiffness = shell(1) / (1.0_dp + shell(3))
    coupled_stiffness = shell(1) * shell(3) / (1.0_dp - shell(3) ** 2)

    call add_spring(stretch_stiffness, first_motion % derivative(first), panel)
    call add_spring(stretch_stiffness, second_motion % derivative(second), panel)
    call add_spring(coupled_stiffness, first_motion % derivative(first) + second_motion % derivative(second), panel)
    call add_spring(shell(2), first_motion % derivative(second) + second_motion % derivative(first), panel)

    call add_spring(shell(4) * stretch_stiffness, normal_motion % derivative(first, first), panel)
    call add_spring(shell(4) * stretch_stiffness, normal_motion % derivative(second, second), panel)
    call add_spring(shell(4) * coupled_stiffness, normal_motion % derivative(first, first) + normal_motion % derivative(second, second), panel)
    call add_spring(4 * shell(5) * shell(2), normal_motion % derivative(first, second), panel)

    call energy % add(integral(load, panel))

  end subroutine add_shell

  !=====================================================================!
  ! The energy of a steel member along the edge of a panel, and of its
  ! weight. The section has the area, the bending in the panel and off
  ! it, and the torsion.
  !=====================================================================!

  impure subroutine add_member(axial_motion, transverse_motion, normal_motion, axis, transverse_axis, edge, section, load)

    class(field)   , intent(in)         :: axial_motion, transverse_motion, normal_motion, axis, transverse_axis, load
    class(manifold), intent(in), target :: edge
    real(dp)       , intent(in)         :: section(4)

    call add_spring(young * section(1), axial_motion % derivative(axis), edge)
    call add_spring(young * section(2), transverse_motion % derivative(axis, axis), edge)
    call add_spring(young * section(3), normal_motion % derivative(axis, axis), edge)
    call add_spring(rigidity * section(4), normal_motion % derivative(axis, transverse_axis), edge)

    call energy % add(integral(density * section(1) * load, edge))

  end subroutine add_member

  !=====================================================================!
  ! The energy of a seam between two panels, over a length: the three
  ! gaps and the turn of one against the other.
  !=====================================================================!

  impure subroutine add_seam(gap_x, gap_y, gap_z, turn, edge, point_length)

    class(field)   , intent(in)           :: gap_x, gap_y, gap_z, turn
    class(manifold), intent(in), target   :: edge
    real(dp)       , intent(in), optional :: point_length
    real(dp)                              :: extent

    extent = 1.0_dp

    if (present(point_length)) extent = point_length

    call add_spring(seam_stiffness * extent, gap_x, edge)
    call add_spring(seam_stiffness * extent, gap_y, edge)
    call add_spring(seam_stiffness * extent, gap_z, edge)
    call add_spring(seam_turning * extent, turn, edge)

  end subroutine add_seam

  !=====================================================================!
  ! The energy of the weight of the goods on the floor. On a slope they
  ! press more on the lower side, as their centre is above the floor.
  !=====================================================================!

  impure subroutine add_goods()

    real(dp) :: pressing

    pressing = descent * goods_height * 12 / box_length ** 2

    energy = integral(goods_mass / (box_breadth * box_length) * (weight(floor_y, floor_z) - pressing * (y - box_length / 2) * floor_z), deck)

  end subroutine add_goods

  !=====================================================================!
  ! The energy of the two sides.
  !=====================================================================!

  impure subroutine add_sides()

    call add_side(left_x, left_y, left_z, x)
    call add_side(right_x, right_y, right_z, x - box_breadth)

  end subroutine add_sides

  !=====================================================================!
  ! The energy of one side, of its frame, and of its seams with the
  ! back, the roof and the floor.
  !=====================================================================!

  impure subroutine add_side(side_x, side_y, side_z, plane)

    class(field), intent(in)  :: side_x, side_y, side_z, plane
    class(field), allocatable :: load

    load = weight(side_y, side_z)

    call add_shell(side_y, side_z, side_x, y, level, side, skin, skin_mass * load)

    call add_member(side_z, side_y, side_x, level, y, side % slice(y), corner, load)
    call add_member(side_z, side_y, side_x, level, y, side % slice(y - box_length), corner, load)
    call add_member(side_y, side_z, side_x, y, level, side % slice(level - box_height), rail([1, 3, 2, 4]), load)
    call add_member(side_y, side_z, side_x, y, level, side % slice(level), sill([1, 3, 2, 4]), load)

    call add_seam(side_x - back_x, side_y - back_y, side_z - back_z, side_x % derivative(y) + back_y % derivative(x), meeting(box, plane, y - box_length))
    call add_seam(side_x - roof_x, side_y - roof_y, side_z - roof_z, side_x % derivative(level) + roof_z % derivative(x), meeting(box, plane, level - box_height))
    call add_seam(side_x - floor_x, side_y - floor_y, side_z - floor_z, side_x % derivative(level) + floor_z % derivative(x), meeting(box, plane, level))

  end subroutine add_side

  !=====================================================================!
  ! The energy of the back, the roof and the floor, of the members
  ! across the box, and of the seams of the back.
  !=====================================================================!

  impure subroutine add_panels()

    class(field), allocatable :: roof_load, floor_load

    roof_load  = weight(roof_y, roof_z)
    floor_load = weight(floor_y, floor_z)

    call add_shell(back_x, back_z, back_y, x, level, back, skin, skin_mass * weight(back_y, back_z))
    call add_shell(roof_x, roof_y, roof_z, x, y, deck, skin, skin_mass * roof_load)
    call add_shell(floor_x, floor_y, floor_z, x, y, deck, plywood, plywood_mass() * floor_load)

    call add_member(roof_x, roof_y, roof_z, x, y, deck % slice(y), rail, roof_load)
    call add_member(roof_x, roof_y, roof_z, x, y, deck % slice(y - box_length), rail, roof_load)
    call add_member(floor_x, floor_y, floor_z, x, y, deck % slice(y), sill, floor_load)
    call add_member(floor_x, floor_y, floor_z, x, y, deck % slice(y - box_length), sill, floor_load)

    call add_seam(back_x - roof_x, back_y - roof_y, back_z - roof_z, back_y % derivative(level) + roof_z % derivative(y), meeting(box, y - box_length, level - box_height))
    call add_seam(back_x - floor_x, back_y - floor_y, back_z - floor_z, back_y % derivative(level) + floor_z % derivative(y), meeting(box, y - box_length, level))

  end subroutine add_panels

  !=====================================================================!
  ! The mass of the floor by its area: what the other parts leave of
  ! the mass of the box.
  !=====================================================================!

  pure function plywood_mass() result(mass)

    real(dp) :: mass

    mass = box_mass - front_mass - density * (thickness * post_breadth + lip(1) + 4 * corner(1)) * box_height
    mass = mass - 2 * density * (rail(1) + sill(1)) * (box_length + box_breadth)
    mass = mass - skin_mass * (2 * box_length * box_height + box_breadth * box_height + box_breadth * box_length)
    mass = mass / (box_breadth * box_length)

  end function plywood_mass

  !=====================================================================!
  ! The energy of the wide post, of its lip at the hinge, of its seam
  ! with the left side, and of its welds on the header and the sill.
  !=====================================================================!

  impure subroutine add_post()

    class(field)   , allocatable         :: load
    class(manifold), allocatable, target :: top, bottom
    integer                              :: number
    real(dp)                             :: weld_place

    load = weight(post_y, post_z)

    call add_shell(post_x, post_z, post_y, post_place, level, post, sheet, density * thickness * load)
    call add_member(post_z, post_x, post_y, level, post_place, post % slice(post_place - post_breadth), lip, load)
    call add_seam(left_x - post_x, left_y - post_y, left_z - post_z, left_x % derivative(y) + post_y % derivative(post_place), meeting(post_space, post_place, y))

    welds: do number = 1, num_welds

       if (allocated(top)) deallocate(top, bottom)

       weld_place = (number - 0.5_dp) * weld_spacing
       top        = meeting(weld_space, post_place - weld_place, x - weld_place, y, level - box_height)
       bottom     = meeting(weld_space, post_place - weld_place, x - weld_place, y, level)

       call add_seam(post_x - roof_x, post_y - roof_y, post_z - roof_z, post_y % derivative(level) + roof_z % derivative(y), top, weld_spacing)
       call add_seam(post_x - floor_x, post_y - floor_y, post_z - floor_z, post_y % derivative(level) + floor_z % derivative(y), bottom, weld_spacing)

    end do welds

  end subroutine add_post

  !=====================================================================!
  ! The energy of the door and of its frame.
  !=====================================================================!

  impure subroutine add_front()

    class(field), allocatable :: load
    real(dp)                  :: panel_mass

    load       = weight(cosine * front_normal - sine * front_tangent, front_z)
    panel_mass = (front_mass - 2 * density * front_frame(1) * (front_breadth + box_height)) / (front_breadth * box_height)

    call add_shell(front_tangent, front_z, front_normal, front_place, level, front, skin, panel_mass * load)

    call add_member(front_z, front_tangent, front_normal, level, front_place, front % slice(front_place), front_frame, load)
    call add_member(front_z, front_tangent, front_normal, level, front_place, front % slice(front_place - front_breadth), front_frame, load)
    call add_member(front_tangent, front_z, front_normal, front_place, level, front % slice(level), front_frame, load)
    call add_member(front_tangent, front_z, front_normal, front_place, level, front % slice(level - box_height), front_frame, load)

  end subroutine add_front

  !=====================================================================!
  ! The energy of the hinge, and that of the two latches when the door
  ! is closed.
  !=====================================================================!

  impure subroutine add_hinge()

    class(manifold), allocatable, target :: latch
    integer                              :: number

    fastenings: do number = 1, num_fastenings

       call add_spring(pull_stiffness, hinge_tangent, fastening(number))
       call add_spring(pull_stiffness, hinge_normal, fastening(number))
       call add_spring(lift_stiffness, hinge_lift, fastening(number))

    end do fastenings

    if (angle(item) > 0.0_dp) return

    latches: do number = 1, 2

       if (allocated(latch)) deallocate(latch)

       latch = meeting(front_space, front_place - front_breadth, y, level - latch_height(number))
       call add_spring(latch_stiffness, front_tangent - right_x, latch)
       call add_spring(latch_stiffness, front_normal - right_y, latch)
       call add_spring(latch_grip(item) * latch_stiffness, front_z - right_z, latch)

    end do latches

  end subroutine add_hinge

  !=====================================================================!
  ! The energy and the laws of a foot. It slides a little, and the
  ! ground gives below it. The law of the ground is that the foot is not
  ! below the ground that gave. The first foot also begins the
  ! Lagrangian and the guess.
  !=====================================================================!

  impure subroutine add_foot(number, motion_x, motion_y, motion_z)

    integer        , intent(in)          :: number
    class(field)   , intent(in)          :: motion_x, motion_y, motion_z
    class(manifold), allocatable, target :: foot
    class(field)   , allocatable         :: foot_height, sink, ground_push
    real(dp)                             :: low

    low         = merge(depth, 0.0_dp, number == low_foot(item))
    foot        = meeting(side, y - merge(0.0_dp, box_length, mod(number, 2) == 1), level)
    foot_height = design % field('height_' // foot_name(number))
    sink        = design % field('sink_' // foot_name(number))
    ground_push = design % field('push_' // foot_name(number))

    call add_spring(slide_stiffness, motion_x, foot)
    call add_spring(slide_stiffness, motion_y, foot)
    call add_spring(ground_stiffness, sink, design)

    beginning: if (number == 1) then

       problem = foot % field('frame_' // foot_name(number)) * foot % residual(motion_z - foot_height)
       rest    = design % residual(ground_push - push_guess)

    else

       call problem % add(foot % field('frame_' // foot_name(number)) * foot % residual(motion_z - foot_height))

       if (number /= raised_foot(item)) call rest % add(design % residual(ground_push - push_guess))
       if (number == raised_foot(item)) call rest % add(design % residual(foot_height - depth))

    end if beginning

    call problem % add(ground_push * design % inequality(-1.0_dp * foot_height - sink - low))

  end subroutine add_foot

  !=====================================================================!
  ! The law of the hand, which holds the edge of the open door.
  !=====================================================================!

  impure subroutine add_hand()

    class(manifold), allocatable, target :: handle

    handle = meeting(front, front_place - front_breadth, level - hand_height)
    call problem % add(handle % field('hand') * handle % residual(front_normal))

  end subroutine add_hand

  !=====================================================================!
  ! The number that a field has at one place of the solution.
  !=====================================================================!

  impure function reading(quantity, place) result(number)

    class(field)   , intent(in)         :: quantity
    class(manifold), intent(in), target :: place
    class(field)   , allocatable        :: total, amount
    real(dp)                            :: number

    total  = integral(quantity, place)
    amount = total % value(solution)
    number = sum(amount % values())

  end function reading

end program hinge_load
