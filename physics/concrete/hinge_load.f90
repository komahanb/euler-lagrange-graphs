!=====================================================================!
! The hinge of a steel moving container on level and on uneven ground.
!
! The container is a box of 1.47 by 2.41 by 2.08 m. Its floor, roof, two
! sides and back are panels in a steel frame. Its front has a wide post,
! a narrow post, a header and a door, which is a panel too. The door is
! fastened to the wide post by a hinge over its whole height, at 20
! places, and to the narrow post by two latches. Four feet carry the
! box. It weighs 227 kg and its load 907 kg.
!
! Each panel stretches and shears in its plane, the floor bends too, and
! the posts, the header and the sill bend. Every joint is a spring, so
! one form of energy, half of a stiffness times the square of a stretch,
! serves for the panels' edges, the frame, the hinge and the latches.
! The box at rest has the least energy, less the work of the weights.
! That is the objective.
!
! The laws are the three supports against drift, and the ground, which
! is an inequality at each foot: a foot is not below the ground. Its
! multiplier is the push of the ground, which is never a pull.
!
! The outer dimensions, the weight and the load are as published. The
! thicknesses of the steel, the stiffnesses and the spacing of the
! fastenings are not published, so they are assumed. With each of ten
! stiffnesses ten times more or less, the vertical load of the hinge
! stays between 776 and 1144 N in the second case, and the largest load
! of a fastening between 120 and 462 N. Where the latches slip, that
! load is between 179 and 1278 N, the most where the wide post bends ten
! times more easily.
!
! On level ground the door leans on the hinge with half of its weight,
! and no fastening carries more than 23 N. With 20 mm less ground below
! the front foot at the hinge, the box rocks about a diagonal until that
! foot stands, and the foot across from it is lifted. The closed door
! then keeps the front square, the hinge carries 1058 N, and one
! fastening 255 N. The loads grow with the depth up to 1.4 mm, where the
! foot is lifted, and no further. Where the latches slip up and down,
! the hinge carries the whole weight of the door, and the loads at its
! two ends change their sign.
!
! The reference is a separate computation of the same model by the same
! polynomials, of the degree 5 on one cell a panel. With the degree 11
! the loads of single fastenings change by up to 3 per cent or 1 N, and
! the vertical load by 0.2 per cent.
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
  real(dp)                 , parameter           :: box_breadth           = 1.47_dp                                                                                                                                                  ! between the middles of the sides
  real(dp)                 , parameter           :: box_length            = 2.41_dp                                                                                                                                                  ! from the front to the back
  real(dp)                 , parameter           :: box_height            = 2.08_dp                                                                                                                                                  ! above the floor
  real(dp)                 , parameter           :: post_breadth          = 0.24_dp                                                                                                                                                  ! of the wide post, at the hinge
  real(dp)                 , parameter           :: front_breadth         = box_breadth - post_breadth                                                                                                                               ! from the hinge to the narrow post
  real(dp)                 , parameter           :: latch_height(2)       = [0.21_dp, 0.71_dp] * box_height                                                                                                                          ! above the floor
  real(dp)                 , parameter           :: gravity               = 9.81_dp                                                                                                                                                  ! in m / s ** 2
  real(dp)                 , parameter           :: stretch_stiffness     = 1.8e4_dp                                                                                                                                                 ! of a panel, by the breadth
  real(dp)                 , parameter           :: shear_stiffness       = 4.0e3_dp                                                                                                                                                 ! of a panel, by the breadth
  real(dp)                 , parameter           :: floor_stretch         = 1.5e5_dp                                                                                                                                                 ! of the floor of plywood
  real(dp)                 , parameter           :: floor_shear           = 1.3e4_dp                                                                                                                                                 ! of the floor of plywood
  real(dp)                 , parameter           :: floor_bending         = 20.0_dp                                                                                                                                                  ! of the floor, in kN m
  real(dp)                 , parameter           :: frame_stretch         = 1.2e5_dp                                                                                                                                                 ! of a member of the frame, in kN
  real(dp)                 , parameter           :: wide_post_bending     = 600.0_dp                                                                                                                                                 ! in kN m ** 2
  real(dp)                 , parameter           :: thin_post_bending     = 40.0_dp                                                                                                                                                  ! in kN m ** 2
  real(dp)                 , parameter           :: header_bending        = 120.0_dp                                                                                                                                                 ! in kN m ** 2
  real(dp)                 , parameter           :: sill_bending          = 150.0_dp                                                                                                                                                 ! in kN m ** 2
  real(dp)                 , parameter           :: seam_stiffness        = 2.0e4_dp                                                                                                                                                 ! of an edge, by its length
  real(dp)                 , parameter           :: corner_stiffness      = 1.0e5_dp                                                                                                                                                 ! of a corner of the front
  real(dp)                 , parameter           :: corner_turning        = 100.0_dp                                                                                                                                                 ! of a corner of the front, in kN m
  real(dp)                 , parameter           :: latch_stiffness       = 2.0e3_dp                                                                                                                                                 ! in each direction
  integer                  , parameter           :: num_fastenings        = 20                                                                                                                                                       ! of the hinge
  real(dp)                 , parameter           :: spacing               = box_height / num_fastenings                                                                                                                              ! of the fastenings
  real(dp)                 , parameter           :: pull_stiffness        = 1.0e4_dp * spacing                                                                                                                                       ! of a fastening, sideways
  real(dp)                 , parameter           :: lift_stiffness        = 5.0e4_dp * spacing                                                                                                                                       ! of a fastening, upwards
  integer                  , parameter           :: num_cases             = 5                                                                                                                                                        ! of load and ground
  character(len=*)         , parameter           :: case_name(num_cases)  = ['loaded, level ground      ', 'loaded, low at the hinge  ', 'empty, low at the hinge   ', 'the second, hinge half on ', 'the second, latches slip  ']   ! as printed
  real(dp)                 , parameter           :: load(num_cases)       = [907.0_dp, 907.0_dp, 0.0_dp, 907.0_dp, 907.0_dp]                                                                                                         ! in kg
  real(dp)                 , parameter           :: low_ground(num_cases) = [0.0_dp, 20.0_dp, 20.0_dp, 20.0_dp, 20.0_dp]                                                                                                             ! in mm, below the front foot at the hinge
  real(dp)                 , parameter           :: latch_grip(num_cases) = [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp]                                                                                                                 ! upwards, over that sideways
  real(dp)                 , parameter           :: push_guess            = 100.0_dp                                                                                                                                                 ! on a foot that stands, in N, more than the depth in mm
  character(len=*)         , parameter           :: foot_name(4)          = ['left_front ', 'left_back  ', 'right_front', 'right_back ']                                                                                             ! as the foot function counts them
  type(continuous_manifold)                      :: x_line, y_line, z_line, front_line, design
  class(manifold)          , allocatable, target :: breadth, length, height, reach, box, front_space
  class(manifold)          , allocatable, target :: side, back, deck, front
  class(field)             , allocatable         :: x, y, level, front_place
  class(field)             , allocatable         :: left_y, left_z, right_y, right_z, back_x, back_z, roof_x, roof_y
  class(field)             , allocatable         :: floor_x, floor_y, floor_z, front_x, front_z, wide_post, thin_post, header
  class(field)             , allocatable         :: hinge_pull, hinge_lift, energy, solution, amount, foot_push, rest
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: item, place, lowest
  real(dp)                                       :: pull(num_fastenings), lift(num_fastenings), push(4)
  real(dp)                                       :: stationary_values(5), reference(5, num_cases)

  ! The push at the front foot of the hinge, the vertical load of the
  ! hinge, the sideways load of the lowest and of the highest fastening
  ! that are on, and the largest load of a fastening
  reference(:, 1) = [2897.364237072_dp, -210.140501027_dp, -5.971850535_dp, 3.832678741_dp, 22.467264371_dp]
  reference(:, 2) = [111.113265308_dp, 1058.172622640_dp, 218.970009236_dp, -241.837702829_dp, 254.843207090_dp]
  reference(:, 3) = [111.113265308_dp, 28.140897628_dp, 43.528547552_dp, -46.453462400_dp, 46.956192326_dp]
  reference(:, 4) = [111.113265305_dp, 949.018927257_dp, 200.508380091_dp, -342.508755874_dp, 346.063625243_dp]
  reference(:, 5) = [111.113265306_dp, -441.450000000_dp, -208.881004826_dp, 173.756014082_dp, 399.339051026_dp]

  ! The four lines, the panels, and the two spaces they bound
  x           = x_line % coordinate('x')
  breadth     = x_line % slice(x_line % inequality(-x) + x_line % inequality(x - box_breadth))
  y           = y_line % coordinate('y')
  length      = y_line % slice(y_line % inequality(-y) + y_line % inequality(y - box_length))
  level       = z_line % coordinate('level')
  height      = z_line % slice(z_line % inequality(-level) + z_line % inequality(level - box_height))
  front_place = front_line % coordinate('front_place')
  reach       = front_line % slice(front_line % inequality(-front_place) + front_line % inequality(front_place - front_breadth))
  side        = length * height
  back        = breadth * height
  deck        = breadth * length
  front       = reach * height
  box         = deck * height
  front_space = front * length

  allocate(deck % basis, source = polynomial(0.0_dp, 1.0_dp, 1, 5, 0))

  ! The displacements, each named by its body and its direction
  left_y    = side % field('left_y')
  left_z    = side % field('left_z')
  right_y   = side % field('right_y')
  right_z   = side % field('right_z')
  back_x    = back % field('back_x')
  back_z    = back % field('back_z')
  roof_x    = deck % field('roof_x')
  roof_y    = deck % field('roof_y')
  floor_x   = deck % field('floor_x')
  floor_y   = deck % field('floor_y')
  floor_z   = deck % field('floor_z')
  front_x   = front % field('front_x')
  front_z   = front % field('front_z')
  wide_post = height % field('wide_post')
  thin_post = height % field('thin_post')
  header    = breadth % field('header')

  ! The hinge stretches by the way from the edge of the wide post, which
  ! turns, to the edge of the door
  hinge_pull = front_x - wide_post
  hinge_lift = front_z - left_z + post_breadth * wide_post % derivative(level)

  cases: do item = 1, num_cases

     if (allocated(problem)) deallocate(problem, solution, rest)

     ! The first fastening that is on
     lowest = merge(num_fastenings / 2 + 1, 1, item == 4)

     energy = integral(gravity * (load(item) + 100.0_dp) / (box_breadth * box_length) * floor_z, deck)

     call add_weights()
     call add_panels()
     call add_frame()
     call add_seams()
     call add_front(lowest, latch_grip(item))
     call add_supports(low_ground(item))

     call problem % add(energy)
     solution = problem % fields()
     call problem % minimize(solution, guess = rest)

     pull = 0.0_dp
     lift = 0.0_dp

     fastenings: do place = lowest, num_fastenings

        pull(place) = pull_stiffness * reading(hinge_pull, fastening(place))
        lift(place) = lift_stiffness * reading(hinge_lift, fastening(place))

     end do fastenings

     feet: do place = 1, 4

        if (allocated(amount)) deallocate(amount, foot_push)

        foot_push   = design % field('push_' // foot_name(place))
        amount      = foot_push % value(solution)
        push(place) = sum(amount % values())

     end do feet

     stationary_values = [push(1), sum(lift), pull(lowest), pull(num_fastenings), maxval(hypot(pull, lift))]

     print '(a, a, 4f8.1, a, 4f8.1)', ' container, ', case_name(item) // '  feet', push, '   hinge', stationary_values(2:)
     print '(a, 5es10.2)', '   relative errors', abs(stationary_values / reference(:, item) - 1.0_dp)

     if (any(abs(stationary_values / reference(:, item) - 1.0_dp) > 1.0e-6_dp)) error stop ' FAIL : the hinge of the container'

  end do cases

  print '(a)', ' PASS : the hinge of the container by the contract'

contains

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
  ! Where a space meets two or three planes: an edge or a corner.
  !=====================================================================!

  impure function meeting(space, first, second, third) result(place)

    class(manifold), intent(in), target   :: space
    class(field)   , intent(in)           :: first, second
    class(field)   , intent(in), optional :: third
    class(manifold), allocatable, target  :: plane, place, line

    plane = space % slice(first)

    planes: if (present(third)) then

       line  = plane % slice(second)
       place = line % slice(third)

    else
       place = plane % slice(second)
    end if planes

  end function meeting

  !=====================================================================!
  ! The place of a fastening of the hinge, and that of a latch.
  !=====================================================================!

  impure function fastening(number) result(place)

    integer        , intent(in)  :: number
    class(manifold), allocatable :: place

    place = meeting(front_space, front_place, y, level - (number - 0.5_dp) * spacing)

  end function fastening

  !=====================================================================!
  ! The four feet in turn: the two of the left side, the front one
  ! first, and the two of the right side.
  !=====================================================================!

  impure function foot(number) result(place)

    integer        , intent(in)  :: number
    class(manifold), allocatable :: place

    place = meeting(box, x - merge(0.0_dp, box_breadth, number <= 2), y - merge(0.0_dp, box_length, mod(number, 2) == 1), level)

  end function foot

  !=====================================================================!
  ! The energy of the weights of the walls, the roof and the door.
  !=====================================================================!

  impure subroutine add_weights()

    call energy % add(integral(gravity * 20.0_dp / (box_length * box_height) * (left_z + right_z), side))
    call energy % add(integral(gravity * 15.0_dp / (box_breadth * box_height) * back_z, back))
    call energy % add(integral(gravity * 45.0_dp / (front_breadth * box_height) * front_z, front))
    call energy % add(integral(gravity * 13.5_dp / box_length * (left_z + right_z), meeting(box, x, level - box_height)))

  end subroutine add_weights

  !=====================================================================!
  ! The energy of a panel that stretches along two coordinates, and
  ! shears.
  !=====================================================================!

  impure subroutine add_panel(first_motion, second_motion, first, second, panel, stretching, shearing, ratio)

    class(field)   , intent(in)         :: first_motion, second_motion, first, second
    class(manifold), intent(in), target :: panel
    real(dp)       , intent(in)         :: stretching, shearing, ratio

    call add_spring(stretching / (1.0_dp + ratio), first_motion % derivative(first), panel)
    call add_spring(stretching / (1.0_dp + ratio), second_motion % derivative(second), panel)
    call add_spring(stretching * ratio / (1.0_dp - ratio ** 2), first_motion % derivative(first) + second_motion % derivative(second), panel)
    call add_spring(shearing, first_motion % derivative(second) + second_motion % derivative(first), panel)

  end subroutine add_panel

  !=====================================================================!
  ! The five panels of the box, and the bending of the floor.
  !=====================================================================!

  impure subroutine add_panels()

    call add_panel(left_y, left_z, y, level, side, stretch_stiffness, shear_stiffness, 0.13_dp)
    call add_panel(right_y, right_z, y, level, side, stretch_stiffness, shear_stiffness, 0.13_dp)
    call add_panel(back_x, back_z, x, level, back, stretch_stiffness, shear_stiffness, 0.13_dp)
    call add_panel(roof_x, roof_y, x, y, deck, stretch_stiffness, shear_stiffness, 0.13_dp)
    call add_panel(floor_x, floor_y, x, y, deck, floor_stretch, floor_shear, 0.2_dp)

    call add_spring(0.8_dp * floor_bending, floor_z % derivative(x, x), deck)
    call add_spring(0.8_dp * floor_bending, floor_z % derivative(y, y), deck)
    call add_spring(0.2_dp * floor_bending, floor_z % derivative(x, x) + floor_z % derivative(y, y), deck)
    call add_spring(1.6_dp * floor_bending, floor_z % derivative(x, y), deck)

  end subroutine add_panels

  !=====================================================================!
  ! The energy of the frame: the members along the edges stretch, and
  ! the two posts, the header and the sill of the front bend.
  !=====================================================================!

  impure subroutine add_frame()

    call add_spring(frame_stretch, left_z % derivative(level), meeting(box, x, y))
    call add_spring(frame_stretch, left_z % derivative(level), meeting(box, x, y - box_length))
    call add_spring(frame_stretch, right_z % derivative(level), meeting(box, x - box_breadth, y))
    call add_spring(frame_stretch, right_z % derivative(level), meeting(box, x - box_breadth, y - box_length))
    call add_spring(frame_stretch, left_y % derivative(y), meeting(box, x, level))
    call add_spring(frame_stretch, left_y % derivative(y), meeting(box, x, level - box_height))
    call add_spring(frame_stretch, right_y % derivative(y), meeting(box, x - box_breadth, level))
    call add_spring(frame_stretch, right_y % derivative(y), meeting(box, x - box_breadth, level - box_height))
    call add_spring(frame_stretch, floor_x % derivative(x), meeting(box, y, level))
    call add_spring(frame_stretch, floor_x % derivative(x), meeting(box, y - box_length, level))
    call add_spring(frame_stretch, roof_x % derivative(x), meeting(box, y, level - box_height))
    call add_spring(frame_stretch, roof_x % derivative(x), meeting(box, y - box_length, level - box_height))

    call add_spring(wide_post_bending, wide_post % derivative(level, level), height)
    call add_spring(thin_post_bending, thin_post % derivative(level, level), height)
    call add_spring(header_bending, header % derivative(x, x), breadth)
    call add_spring(sill_bending, floor_z % derivative(x, x), meeting(box, y, level))

  end subroutine add_frame

  !=====================================================================!
  ! The energy of the seams between the panels, and of the corners of
  ! the front.
  !=====================================================================!

  impure subroutine add_seams()

    call add_spring(seam_stiffness, left_z - back_z, meeting(box, x, y - box_length))
    call add_spring(seam_stiffness, right_z - back_z, meeting(box, x - box_breadth, y - box_length))
    call add_spring(seam_stiffness, left_y - roof_y, meeting(box, x, level - box_height))
    call add_spring(seam_stiffness, right_y - roof_y, meeting(box, x - box_breadth, level - box_height))
    call add_spring(seam_stiffness, left_y - floor_y, meeting(box, x, level))
    call add_spring(seam_stiffness, right_y - floor_y, meeting(box, x - box_breadth, level))
    call add_spring(seam_stiffness, back_x - roof_x, meeting(box, y - box_length, level - box_height))
    call add_spring(seam_stiffness, back_x - floor_x, meeting(box, y - box_length, level))
    call add_spring(seam_stiffness, floor_z - left_z, meeting(box, x, level))
    call add_spring(seam_stiffness, floor_z - right_z, meeting(box, x - box_breadth, level))
    call add_spring(seam_stiffness, floor_z - back_z, meeting(box, y - box_length, level))

    call add_corner(wide_post, left_z, 0.0_dp)
    call add_corner(thin_post, right_z, box_breadth)

  end subroutine add_seams

  !=====================================================================!
  ! The energy of the two corners at a post of the front.
  !=====================================================================!

  impure subroutine add_corner(post, side_z, post_place)

    class(field)   , intent(in)          :: post, side_z
    real(dp)       , intent(in)          :: post_place
    class(manifold), allocatable, target :: top, bottom

    top    = meeting(box, x - post_place, y, level - box_height)
    bottom = meeting(box, x - post_place, y, level)

    call add_spring(corner_stiffness, post - roof_x, top)
    call add_spring(corner_stiffness, header - side_z, top)
    call add_spring(corner_turning, post % derivative(level) + header % derivative(x), top)
    call add_spring(corner_stiffness, post - floor_x, bottom)
    call add_spring(corner_turning, post % derivative(level) + floor_z % derivative(x), bottom)

  end subroutine add_corner

  !=====================================================================!
  ! The energy of the door with its frame, of its two latches, and of
  ! the hinge from the given fastening upwards.
  !=====================================================================!

  impure subroutine add_front(first_fastening, grip)

    integer        , intent(in)          :: first_fastening
    real(dp)       , intent(in)          :: grip
    class(manifold), allocatable, target :: latch
    integer                              :: number

    call add_panel(front_x, front_z, front_place, level, front, stretch_stiffness, shear_stiffness, 0.13_dp)
    call add_spring(frame_stretch / 2, front_x % derivative(front_place), meeting(front_space, y, level))
    call add_spring(frame_stretch / 2, front_x % derivative(front_place), meeting(front_space, y, level - box_height))
    call add_spring(frame_stretch / 2, front_z % derivative(level), meeting(front_space, front_place, y))
    call add_spring(frame_stretch / 2, front_z % derivative(level), meeting(front_space, front_place - front_breadth, y))

    latches: do number = 1, 2

       if (allocated(latch)) deallocate(latch)

       latch = meeting(front_space, front_place - front_breadth, y, level - latch_height(number))
       call add_spring(latch_stiffness, front_x - thin_post, latch)
       call add_spring(grip * latch_stiffness, front_z - right_z, latch)

    end do latches

    fastenings: do number = first_fastening, num_fastenings

       call add_spring(pull_stiffness, hinge_pull, fastening(number))
       call add_spring(lift_stiffness, hinge_lift, fastening(number))

    end do fastenings

  end subroutine add_front

  !=====================================================================!
  ! The laws: three supports against drift, and the ground, which no
  ! foot is below. The ground is lower at the first foot.
  !=====================================================================!

  impure subroutine add_supports(depth)

    real(dp)       , intent(in)          :: depth
    class(manifold), allocatable, target :: corner
    class(field)   , allocatable         :: foot_height
    integer                              :: number

    corner  = foot(1)
    problem = corner % field('hold_x') * corner % residual(floor_x)
    call problem % add(corner % field('hold_y') * corner % residual(floor_y))
    deallocate(corner)

    corner = foot(2)
    call problem % add(corner % field('hold_turn') * corner % residual(floor_x))

    feet: do number = 1, 4

       deallocate(corner)

       if (allocated(foot_height)) deallocate(foot_height, foot_push)

       corner      = foot(number)
       foot_height = design % field('height_' // foot_name(number))
       foot_push   = design % field('push_' // foot_name(number))

       sides: if (number <= 2) then
          call problem % add(corner % field('frame_' // foot_name(number)) * corner % residual(left_z - foot_height))
       else
          call problem % add(corner % field('frame_' // foot_name(number)) * corner % residual(right_z - foot_height))
       end if sides

       call problem % add(foot_push * design % inequality(-1.0_dp * foot_height - merge(depth, 0.0_dp, number == 1)))

       ! The guess is that every foot stands, but that the last one,
       ! across from the low ground, is lifted by the depth
       guesses: if (number == 1) then
          rest = design % residual(foot_push - push_guess)
       else if (number < 4 .or. depth <= 0.0_dp) then
          call rest % add(design % residual(foot_push - push_guess))
       else
          call rest % add(design % residual(foot_height - depth))
       end if guesses

    end do feet

  end subroutine add_supports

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
