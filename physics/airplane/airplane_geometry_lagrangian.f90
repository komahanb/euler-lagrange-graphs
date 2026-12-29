!=====================================================================!
! The geometry and the flight of an airplane as one Lagrangian.
!
! An airplane is made of six kinds of component, each a type: a
! fuselage, a wing, a tail, a fin, an engine and a pylon. A fuselage and
! an engine are round bodies. The other four are lifting surfaces, and
! the middle of a wing can be a body. The numbers of the components are
! the design n.
!
! The five airplanes, plain, long, swept, wide and blended, are values
! of these numbers. The blended wing body has the wing of the others,
! with a body in its middle, and it has no fuselage and no tail.
!
! The state z is the skin of the airplane: the radius of each round
! body, half the thickness of each surface, and where each surface meets
! another component. The laws r(z, n) = 0 are the laws of the
! components, read at the points of their own skin, and at the points
! where another component ends on it. The Lagrangian is:
!
!      L = J + lambda r(z, n) + kappa (n - n_0).
!
! J is the volume of the airplane, the area of its skin or the length of
! its joints, and n_0 are the numbers of the airplane that is named,
! with the changes that the setup gives. The stationarity in lambda
! gives the skin, and that in kappa gives n = n_0. The stationarity in z
! and in n gives -kappa, the derivatives of J by all numbers: the
! adjoint. The tangent expands n to order one, and reads the same
! derivatives from the skin.
!
! x is along the airplane, y is sideways and z is up. The volume is the
! integral of one coordinate times the normal in its direction, by the
! theorem of Gauss. Where a component ends on another, its foot closes
! its volume, and covers a part of the skin of the other.
!
! A joint exists when the end of the surface is inside its host, so the
! law of the host is at most zero there. The program reports the values
! of these inequalities c(n) <= 0 first, and stops when one is above
! zero.
!
! With a model of the air, the airplane flies. The flight adds a second
! Lagrangian, on the span s from 0 to 1 of the surfaces, and the two
! share the numbers n:
!
!      L = J + lambda r(z, n)   + kappa   (n - n_0)
!            + lambda_f r_f(q, z, n) + kappa_f (n - n_0).
!
! J is the drag D. The state q is the circulation and the downwash of
! each surface, the deformation of the wing, the skin's area and place,
! and six values: the thrust, the bank, the angle of attack, and the
! angles of the ailerons, the tail and the rudder. The laws r_f are:
!
!      circulation    G = pi c cos(A) (u.n - w + a),
!      downwash       w = G S / (pi b^2 c), or that of the lifting line,
!      deformation    the elastic beam of the library, with the skin as
!                     its section,
!      balance        the sums of the forces along x, y and z and of
!                     the moments about x, y and z are zero.
!
! c is the chord, A the sweep, u the direction of the air, n the normal
! of the section, a the angle by a control and by the deformation, and S
! and b the plan area and the span of one side. The force on a surface
! is that of Kutta and Joukowski. The weight times the load factor is in
! the balance, so the lift is a constraint of every flight. The
! derivatives of the drag by the numbers are minus the sum of kappa and
! kappa_f.
!
! For the least drag, some numbers are unknowns, and inequalities c <= 0
! with multipliers mu take the place of n = n_0: the stress of the wing,
! the stability of the pitch, the lift coefficient, and bounds of the
! shape.
!
! The models leave out: shock waves, the lift of the fuselage, the drag
! of the thickness of a section, the relief of the wing by the weight of
! its engines, and the deformation of the wing in the stability.
!
! The space of a blended wing body has two meshes, that of the air
! around its wing and that of the inside of the wing. Each is a box of
! cells whose corners are functions of the numbers, so the mesh follows
! the design and has its derivatives. The laws of the flight are on the
! span and do not use these cells.
!
! The setup is entries name=value, which --describe writes for a page:
!
!      airplane_geometry_lagrangian airplane=plain cells=16
!      airplane_geometry_lagrangian airplane=plain changes="18 20"
!      airplane_geometry_lagrangian task=minimize bounds=long
!      airplane_geometry_lagrangian airplane=blended mesh_cells=16
!      airplane_geometry_lagrangian aerodynamics=lifting_line
!      airplane_geometry_lagrangian aerodynamics=lifting_line &
!           structure=beam task=least_drag.
!
! The records, one JSON object a line, are what the page draws.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module airplane_geometry

  use util_precision         , only : dp
  use operation_manifold     , only : continuous_manifold, discrete_manifold, interval, points, region, mesh, parameter
  use operation_expansion    , only : expansion
  use telemetry_link         , only : downlink
  use operation_family       , only : chain, dirk
  use operation_finite_volume, only : finite_volume
  use operation_field        , only : continuous_field, discrete_field, integral, restriction, sin, cos, exp, log, sqrt, operator(+), &
       &                      operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian, only : continuous_residual, continuous_lagrangian, discrete_lagrangian, restriction, operator(+), &
       &                           operator(*)

  implicit none

  private
  public :: component, round_body, lifting_surface, fuselage, wing, tail, fin, engine, pylon, joint, geometry, airplane, section, block

  ! Half a turn
  real(dp), parameter :: pi = acos(-1.0_dp)

  ! The angles around a section of its leading edge, its trailing edge
  ! and the two points where it is thickest
  real(dp), parameter :: CORNER_ANGLES(4) = [0.0_dp, 0.5_dp * pi, pi / 6.0_dp, -pi / 6.0_dp]

  ! Their names
  character(len=8), parameter :: CORNER_NAMES(4) = [character(len=8) :: 'leading', 'trailing', 'outer', 'inner']

  ! The most components and joints that an airplane has, and two more
  ! for the laws that a flight adds
  integer, parameter :: MOST_DENSITIES = 13

  ! The numbers of a round body, in their order
  character(len=9), parameter :: ROUND_BODY_NUMBERS(8) = [character(len=9) :: 'front', 'side', 'height', 'length', 'radius', &
       & 'rise', 'nose', 'end']

  ! The numbers of a lifting surface, in their order
  character(len=9), parameter :: SURFACE_NUMBERS(9) = [character(len=9) :: 'front', 'root', 'level', 'span', 'chord', 'taper', &
       & 'sweep', 'dihedral', 'thickness']

  ! The numbers of a wing: those of a surface, then those of the body in
  ! its middle
  character(len=9), parameter :: WING_NUMBERS(13) = [character(len=9) :: SURFACE_NUMBERS, 'length', 'width', 'depth', 'ahead']

  !===================================================================!
  ! Type that models the skin of a component as a height over the plane
  ! of the two other coordinates: x, and the lateral one.
  !===================================================================!

  type :: skin

     type(continuous_field) :: height          ! of the skin over the plane
     type(continuous_field) :: axial_slope     ! its derivative by x
     type(continuous_field) :: lateral_slope   ! its derivative by the lateral coordinate

  end type skin

  !===================================================================!
  ! Type that models a point of a surface, at an angle around its
  ! section and at a distance along its span, with its derivatives by
  ! the two.
  !===================================================================!

  type :: surface_point

     type(continuous_field) :: axial            ! its x
     type(continuous_field) :: lateral          ! its distance across the plane of the surface
     type(continuous_field) :: half_thickness   ! the part of the lateral coordinate that is the section's
     type(continuous_field) :: axial_angle      ! the derivative of x by the angle
     type(continuous_field) :: lateral_angle    ! the derivative of the lateral coordinate by the angle
     type(continuous_field) :: axial_span       ! the derivative of x by the distance along the span
     type(continuous_field) :: lateral_span     ! the derivative of the lateral coordinate by that distance

  end type surface_point

  !===================================================================!
  ! Type that models the section of a surface at a distance along its
  ! span, with its derivatives by that distance.
  !===================================================================!

  type :: section

     type(continuous_field) :: front              ! x of its leading edge
     type(continuous_field) :: level              ! of its middle
     type(continuous_field) :: chord              ! its length
     type(continuous_field) :: thickness          ! over its chord
     type(continuous_field) :: tip_factor         ! one, and zero at the tip
     type(continuous_field) :: front_slope        ! the derivative of front
     type(continuous_field) :: level_slope        ! the derivative of level
     type(continuous_field) :: chord_slope        ! the derivative of chord
     type(continuous_field) :: thickness_slope    ! the derivative of thickness
     type(continuous_field) :: tip_factor_slope   ! the derivative of tip_factor

   contains

     procedure :: round_tip => section_round_tip

  end type section

  !===================================================================!
  ! Type that models a component: its numbers, and once it is connected
  ! to a manifold, their fields.
  !===================================================================!

  type, abstract :: component

     character(len=:)      , allocatable :: name                    ! of the component
     type(parameter)       , allocatable :: numbers(:)              ! their names and values
     logical               , allocatable :: unknown(:)              ! whether each number is a coordinate of the design
     type(continuous_field), allocatable :: number(:)               ! the field of each
     real(dp)                            :: multiplicity = 2.0_dp   ! two, one on each side, or one in the middle

   contains

     procedure                           :: construct    => component_construct
     procedure                           :: set          => component_set
     procedure                           :: design       => component_design
     procedure                           :: set_unknowns => component_set_unknowns
     procedure                           :: connect      => component_connect
     procedure(skin_interface), deferred :: skin
     procedure(law_interface) , deferred :: law

  end type component

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the skin of a component as a height, in one
     ! direction, y or z, and on one side, +1 or -1.
     !----------------------------------------------------------------!

     impure function skin_interface(this, direction, side, axial, lateral) result(height)

       import :: component, continuous_field, skin, dp

       class(component)      , intent(in) :: this
       character(len=1)      , intent(in) :: direction
       real(dp)              , intent(in) :: side
       type(continuous_field), intent(in) :: axial
       type(continuous_field), intent(in) :: lateral
       type(skin)                         :: height

     end function skin_interface

     !----------------------------------------------------------------!
     ! Interface for the law of a component at a point, which is at most
     ! zero inside it.
     !----------------------------------------------------------------!

     impure function law_interface(this, axial, sideways, height) result(law)

       import :: component, continuous_field

       class(component)      , intent(in) :: this
       type(continuous_field), intent(in) :: axial
       type(continuous_field), intent(in) :: sideways
       type(continuous_field), intent(in) :: height
       type(continuous_field)             :: law

     end function law_interface

  end interface

  !===================================================================!
  ! Type that models the radius and the axis of a round body at a place
  ! along it, with their derivatives by that place.
  !===================================================================!

  type :: profile

     type(continuous_field) :: square         ! of the radius
     type(continuous_field) :: axis           ! its height
     type(continuous_field) :: square_slope   ! the derivative of square
     type(continuous_field) :: axis_slope     ! the derivative of axis

  end type profile

  !===================================================================!
  ! Type that models a round body along x. With s = 0 at its nose and
  ! s = 1 at its end, and c the height of its axis, its law is:
  !
  !      (y - side)^2 + (z - c)^2
  !           = radius^2 (1 - (1 - s)^nose) (1 - s^end)^3
  !      c = height + rise s^6.
  !===================================================================!

  type, abstract, extends(component) :: round_body
   contains

     procedure :: profile => round_body_profile
     procedure :: skin    => round_body_skin
     procedure :: law     => round_body_law

  end type round_body

  type, extends(round_body) :: fuselage
  end type fuselage

  type, extends(round_body) :: engine
  end type engine

  !===================================================================!
  ! Type that models a lifting surface. With s = 0 at the leading edge
  ! of a section and s = 1 at its trailing edge, e the distance along
  ! the span over the span, and f the distance from the middle, its law
  ! is:
  !
  !      f^2 = (chord thickness)^2 s (1 - s)^3 (1 - e^8).
  !===================================================================!

  type, abstract, extends(component) :: lifting_surface

     character(len=1) :: direction = 'y'   ! of its span, y or z

   contains

     procedure :: section => lifting_surface_section
     procedure :: point   => lifting_surface_point
     procedure :: skin    => lifting_surface_skin
     procedure :: law     => lifting_surface_law

  end type lifting_surface

  type, extends(lifting_surface) :: tail
  end type tail

  type, extends(lifting_surface) :: fin
  end type fin

  type, extends(lifting_surface) :: pylon
  end type pylon

  !===================================================================!
  ! Type that models a wing whose middle can be a body. With d the
  ! distance along the span, two functions make its sections:
  !
  !      distance = (d^2 + width^2)^(1/2) - width
  !      share    = exp(-d^2 / width^2).
  !
  ! distance takes the place of d, and a section is share times that of
  ! the body, plus 1 - share times that of the wing. As width goes to
  ! zero, distance goes to d and share to zero: the wing alone.
  !===================================================================!

  type, extends(lifting_surface) :: wing
   contains

     procedure :: section => wing_section
     procedure :: centre  => wing_centre

  end type wing

  !===================================================================!
  ! Type that models a joint: a surface meets the skin of a host.
  !===================================================================!

  type :: joint

     character(len=8) :: surface     = ' '       ! the name of the surface
     character(len=8) :: host        = ' '       ! the name of its host
     real(dp)         :: side        = 1.0_dp    ! of the host, +1 or -1
     logical          :: is_end      = .false.   ! whether the surface ends there, and does not start
     real(dp)         :: estimate(2) = 1.0_dp    ! of the distance along the span, at the two edges

  end type joint

  !===================================================================!
  ! Type that models the geometry of a component: the position of the
  ! points of its skin, and for a surface those of its two ends.
  !===================================================================!

  type :: geometry

     character(len=:)      , allocatable :: name                     ! of the component
     real(dp)                            :: multiplicity = 1.0_dp    ! two, one on each side, or one in the middle
     type(continuous_field)              :: position(3)              ! x, y and z of its skin
     type(continuous_field)              :: start(3)                 ! x, y and z where a surface starts
     type(continuous_field)              :: finish(3)                ! x, y and z where a surface ends
     logical                             :: is_surface   = .false.   ! whether it has a start and a finish

  end type geometry

  !===================================================================!
  ! Type that models an airplane: its components, those that it has, and
  ! its joints. Once it is connected to a manifold it has its laws, an
  ! estimate of the unknown of each, and the densities of its measures.
  !===================================================================!

  type :: airplane

     type(fuselage)           , allocatable :: fuselage                         ! absent when the wing has a body
     type(wing)               , allocatable :: wing                             ! with or without a body
     type(tail)               , allocatable :: tail                             ! absent when the wing has a body
     type(fin)                , allocatable :: fin                              ! one, or a pair
     type(engine)             , allocatable :: engine                           ! a pair
     type(pylon)              , allocatable :: pylon                            ! a pair
     type(wing)               , allocatable :: drawing                          ! the wing before its numbers are free
     real(dp)                               :: drawing_radius = 1.0_dp          ! of the fuselage before its numbers are free
     type(joint)              , allocatable :: joints(:)                        ! where the surfaces meet the others
     type(continuous_field)   , allocatable :: laws(:)                          ! each zero on the skin
     type(continuous_field)   , allocatable :: unknowns(:)                      ! the unknown of each law
     character(len=32)        , allocatable :: unknown_names(:)                 ! their names
     type(continuous_field)   , allocatable :: estimates(:)                     ! of the unknown of each law
     type(continuous_field)   , allocatable :: inequalities(:)                  ! each at most zero where the joints exist
     character(len=32)        , allocatable :: corners(:)                       ! the surface, the host and the corner of each inequality
     type(continuous_manifold)              :: omega                            ! the square that the skins cover, times the design
     type(continuous_field)                 :: densities(5, 0:MOST_DENSITIES)   ! of volume, area, length, and area times x and z
     type(parameter)          , allocatable :: numbers(:)                       ! those that belong to no component
     integer                                :: num_densities  = 0               ! the components and joints summed so far
     type(geometry)           , allocatable :: geometries(:)                    ! the skins of the components
     real(dp)                 , allocatable :: gaps(:)                          ! the values of the inequalities at the start
     real(dp)                               :: least_depth    = 0.0_dp          ! of the joints when numbers are unknowns, over that at the start

   contains

     procedure          :: construct              => airplane_construct
     procedure          :: design                 => airplane_design
     procedure          :: component              => airplane_component
     procedure          :: place                  => airplane_place
     procedure          :: connect                => airplane_connect
     procedure          :: volume                 => airplane_volume
     procedure          :: area                   => airplane_area
     procedure          :: length                 => airplane_length
     procedure          :: check_joints           => airplane_check_joints
     procedure          :: estimate_joints        => airplane_estimate_joints
     procedure          :: constraints            => airplane_constraints
     procedure          :: free                   => airplane_free
     procedure          :: send_geometries        => airplane_send_geometries
     procedure          :: send_motions           => airplane_send_motions
     procedure, private :: send_points            => airplane_send_points
     procedure, private :: send_field             => airplane_send_field
     procedure, private :: tangent                => airplane_tangent
     procedure          :: solution_design        => airplane_solution_design
     procedure, private :: follow_wing            => airplane_follow_wing
     procedure, private :: follow_body            => airplane_follow_body
     procedure          :: set_design             => airplane_set_design
     procedure          :: lagrangian             => airplane_lagrangian
     procedure          :: estimate               => airplane_estimate
     procedure          :: minimize               => airplane_minimize
     procedure          :: discretize             => airplane_discretize
     procedure, private :: design_values          => airplane_design_values
     procedure, private :: add_joint_inequalities => airplane_add_joint_inequalities
     procedure          :: add_laws               => airplane_add_laws
     procedure, private :: add_round_body         => airplane_add_round_body
     procedure, private :: add_surface            => airplane_add_surface
     procedure, private :: add_joint              => airplane_add_joint

  end type airplane

  !===================================================================!
  ! Type that models a block: a box of cells mapped onto the air around
  ! a wing, or onto the inside of the wing. The coordinates x, y and z
  ! of the box are fractions between 0 and 1: x runs around a section,
  ! y along the span, and z away from the skin or through the wing.
  !
  !      air:    X = (1 - s) skin(x, y) + s boundary(x, y)
  !              s = (exp(4 z) - 1) / (exp(4) - 1)
  !      inside: X = the point of the wing at the fraction 2 z - 1 of
  !              its half thickness.
  !
  ! The boundary is one half of an ellipsoid whose middle follows the
  ! middle of the chord of the wing, also outside its tip. The volume of
  ! a cell is the determinant of the derivatives of X by x, y and z,
  ! times the size of the cell in the box, and it is above zero where
  ! the cell is not folded.
  !===================================================================!

  type :: block

     character(len=:)         , allocatable :: name               ! air or inside
     type(wing)                             :: wing               ! whose space has the mesh
     type(continuous_manifold)              :: omega              ! the box, times the design
     type(continuous_field)                 :: position(3)        ! x, y and z of a point
     type(continuous_field)                 :: determinant        ! of the derivatives of the position
     integer                                :: num_cells(3) = 0   ! along x, y and z of the box

   contains

     procedure          :: construct  => block_construct
     procedure          :: send       => block_send
     procedure, private :: discretize => block_discretize
     procedure, private :: solve      => block_solve

  end type block

contains

  !===================================================================!
  ! Gives a component its name, and its numbers their names and values.
  !===================================================================!

  impure subroutine component_construct(this, name, names, values)

    class(component), intent(inout) :: this
    character(len=*), intent(in)    :: name
    character(len=*), intent(in)    :: names(:)
    real(dp)        , intent(in)    :: values(:)
    integer                         :: entry

    this % name    = name
    this % numbers = [(parameter(name // '_' // trim(names(entry)), values(entry)), entry = 1, size(names))]

    allocate(this % unknown(size(names)), source = .true.)

  end subroutine component_construct

  !===================================================================!
  ! Gives a number of a component another value.
  !===================================================================!

  impure subroutine component_set(this, name, value)

    class(component), intent(inout) :: this
    character(len=*), intent(in)    :: name
    real(dp)        , intent(in)    :: value
    integer                         :: entry

    search: do entry = 1, size(this % numbers)
       if (trim(this % numbers(entry) % name) == this % name // '_' // name) exit search
    end do search

    if (entry > size(this % numbers)) error stop 'component_set: the component has no number of that name'

    this % numbers(entry) % value = value

  end subroutine component_set

  !===================================================================!
  ! Makes the numbers with these names the only unknowns of a component.
  !===================================================================!

  impure subroutine component_set_unknowns(this, names)

    class(component), intent(inout) :: this
    character(len=*), intent(in)    :: names(:)
    integer                         :: entry

    marks: do entry = 1, size(this % numbers)
       this % unknown(entry) = any(this % name // '_' // names == this % numbers(entry) % name)
    end do marks

  end subroutine component_set_unknowns

  !===================================================================!
  ! The numbers of a component that are coordinates of the design.
  !===================================================================!

  pure function component_design(this) result(design)

    class(component), intent(in)  :: this
    type(parameter) , allocatable :: design(:)   ! the numbers

    design = pack(this % numbers, this % unknown)

  end function component_design

  !===================================================================!
  ! Gives each number its field on the manifold: a coordinate of the
  ! design, or a constant.
  !===================================================================!

  impure subroutine component_connect(this, omega)

    class(component)         , intent(inout) :: this
    type(continuous_manifold), intent(inout) :: omega
    integer                                  :: entry

    allocate(this % number(size(this % numbers)))

    fields: do entry = 1, size(this % numbers)

       kind: if (this % unknown(entry)) then
          this % number(entry) = omega % coordinate(this % numbers(entry) % name)
       else
          this % number(entry) = continuous_field(omega, [this % numbers(entry) % value])
       end if kind

    end do fields

  end subroutine component_connect

  !===================================================================!
  ! The radius and the axis of a round body at the station s along it.
  ! The powers are of |1 - s| and |s|, so that the law is also defined,
  ! and positive, just before the nose and after the end.
  !===================================================================!

  impure function round_body_profile(this, station) result(shape)

    class(round_body)     , intent(in) :: this
    type(continuous_field), intent(in) :: station
    type(profile)                      :: shape
    type(continuous_field)             :: nose_power
    type(continuous_field)             :: end_power
    type(continuous_field)             :: nose_factor
    type(continuous_field)             :: end_factor

    associate (height => this % number(3), radius => this % number(5), rise => this % number(6), nose => this % number(7), &
         &     end => this % number(8))

      nose_power  = exp(nose * log(sqrt((1.0_dp - station) ** 2)))
      end_power   = exp(end * log(sqrt(station ** 2)))
      nose_factor = 1.0_dp - nose_power
      end_factor  = 1.0_dp - end_power

      shape % square = radius ** 2 * nose_factor * end_factor ** 3
      shape % axis   = height + rise * station ** 6

      shape % square_slope = radius ** 2 * (nose * nose_power / (1.0_dp - station) * end_factor ** 3 &
           &                              - 3.0_dp * nose_factor * end_factor ** 2 * end * end_power / station)
      shape % axis_slope = 6.0_dp * rise * station ** 5

    end associate

  end function round_body_profile

  !===================================================================!
  ! The skin of a round body as a height, its law solved for y or for z.
  !===================================================================!

  impure function round_body_skin(this, direction, side, axial, lateral) result(height)

    class(round_body)     , intent(in) :: this
    character(len=1)      , intent(in) :: direction
    real(dp)              , intent(in) :: side
    type(continuous_field), intent(in) :: axial
    type(continuous_field), intent(in) :: lateral
    type(skin)                         :: height
    type(profile)                      :: shape
    type(continuous_field)             :: offset
    type(continuous_field)             :: half_height

    associate (front => this % number(1), middle => this % number(2), length => this % number(4))

      shape = this % profile((axial - front) / length)

      ways: if (direction == 'z') then

         offset      = lateral - middle
         half_height = sqrt(shape % square - offset ** 2)

         height % height      = shape % axis + side * half_height
         height % axial_slope = (shape % axis_slope + side * shape % square_slope / (2.0_dp * half_height)) / length

      else

         offset      = lateral - shape % axis
         half_height = sqrt(shape % square - offset ** 2)

         height % height      = middle + side * half_height
         height % axial_slope = side * (shape % square_slope + 2.0_dp * offset * shape % axis_slope) / (2.0_dp * half_height) / length

      end if ways

      height % lateral_slope = (-side) * offset / half_height

    end associate

  end function round_body_skin

  !===================================================================!
  ! Closes a section at the tip, by (1 - e^8)^(1/2), with e the distance
  ! along the span over the span.
  !===================================================================!

  impure subroutine section_round_tip(this, distance, span)

    class(section)        , intent(inout) :: this
    type(continuous_field), intent(in)    :: distance
    type(continuous_field), intent(in)    :: span
    type(continuous_field)                :: fraction

    fraction = distance / span

    this % tip_factor       = sqrt((1.0_dp - fraction ** 2) * (1.0_dp + fraction ** 2) * (1.0_dp + fraction ** 4))
    this % tip_factor_slope = (-4.0_dp) * fraction ** 7 / (this % tip_factor * span)

  end subroutine section_round_tip

  !===================================================================!
  ! The section of a lifting surface at a distance along its span.
  !===================================================================!

  impure function lifting_surface_section(this, distance) result(cross_section)

    class(lifting_surface), intent(in) :: this
    type(continuous_field), intent(in) :: distance
    type(section)                      :: cross_section

    associate (front => this % number(1), level => this % number(3), span => this % number(4), chord => this % number(5), &
         &     taper => this % number(6), sweep => this % number(7), dihedral => this % number(8), thickness => this % number(9))

      cross_section % front     = front + sweep * distance
      cross_section % level     = level + dihedral * distance
      cross_section % chord     = chord * (1.0_dp - (1.0_dp - taper) * distance / span)
      cross_section % thickness = thickness

      cross_section % front_slope     = sweep
      cross_section % level_slope     = dihedral
      cross_section % chord_slope     = (-1.0_dp) * chord * (1.0_dp - taper) / span
      cross_section % thickness_slope = 0.0_dp * thickness

      call cross_section % round_tip(distance, span)

    end associate

  end function lifting_surface_section

  !===================================================================!
  ! The section of a wing at a distance along its span.
  !===================================================================!

  impure function wing_section(this, distance) result(cross_section)

    class(wing)           , intent(in) :: this
    type(continuous_field), intent(in) :: distance
    type(section)                      :: cross_section
    type(continuous_field)             :: root_distance
    type(continuous_field)             :: smooth_distance
    type(continuous_field)             :: smooth_span
    type(continuous_field)             :: blend
    type(continuous_field)             :: wing_chord
    type(continuous_field)             :: smooth_distance_slope
    type(continuous_field)             :: blend_slope

    associate (front => this % number(1), level => this % number(3), span => this % number(4), chord => this % number(5), &
         &     taper => this % number(6), sweep => this % number(7), dihedral => this % number(8), thickness => this % number(9), &
         &     length => this % number(10), width => this % number(11), depth => this % number(12), ahead => this % number(13))

      ! The distance that is smooth_distance in the middle, and the
      ! blend of the body
      root_distance   = sqrt(distance ** 2 + width ** 2)
      smooth_distance = root_distance - width
      smooth_span     = sqrt(span ** 2 + width ** 2) - width
      blend           = exp((-1.0_dp) * distance ** 2 / width ** 2)
      wing_chord      = chord * (1.0_dp - (1.0_dp - taper) * smooth_distance / smooth_span)

      smooth_distance_slope = distance / root_distance
      blend_slope           = (-2.0_dp) * distance / width ** 2 * blend

      ! The section, a part of the body's and a part of the wing's
      cross_section % front     = front + sweep * smooth_distance + ahead * (1.0_dp - blend)
      cross_section % level     = level + dihedral * smooth_distance
      cross_section % chord     = length * blend + wing_chord * (1.0_dp - blend)
      cross_section % thickness = depth * blend + thickness * (1.0_dp - blend)

      cross_section % front_slope     = sweep * smooth_distance_slope - ahead * blend_slope
      cross_section % level_slope     = dihedral * smooth_distance_slope
      cross_section % chord_slope     = (length - wing_chord) * blend_slope - (1.0_dp - blend) * chord * (1.0_dp - taper) / smooth_span * smooth_distance_slope
      cross_section % thickness_slope = (depth - thickness) * blend_slope

      call cross_section % round_tip(distance, span)

    end associate

  end function wing_section

  !===================================================================!
  ! The point of a surface at an angle around its section and a distance
  ! along its span. fraction is one on the skin, minus one on the other
  ! side of the section, and between the two inside it.
  !===================================================================!

  impure function lifting_surface_point(this, angle, distance, fraction) result(point)

    class(lifting_surface), intent(in) :: this
    type(continuous_field), intent(in) :: angle
    type(continuous_field), intent(in) :: distance
    type(continuous_field), intent(in) :: fraction
    type(surface_point)                :: point
    type(section)                      :: cross_section
    type(continuous_field)             :: chord_fraction
    type(continuous_field)             :: height
    type(continuous_field)             :: height_slope
    type(continuous_field)             :: depth_slope

    cross_section  = this % section(distance)
    chord_fraction = sin(angle) ** 2
    height         = sin(angle) * cos(angle) ** 3
    height_slope   = cos(angle) ** 4 - 3.0_dp * sin(angle) ** 2 * cos(angle) ** 2

    depth_slope = cross_section % chord_slope * cross_section % thickness * cross_section % tip_factor &
         &      + cross_section % chord * cross_section % thickness_slope * cross_section % tip_factor &
         &      + cross_section % chord * cross_section % thickness * cross_section % tip_factor_slope

    point % half_thickness = fraction * cross_section % chord * cross_section % thickness * cross_section % tip_factor * height
    point % axial          = cross_section % front + cross_section % chord * chord_fraction
    point % lateral        = cross_section % level + point % half_thickness

    point % axial_angle   = cross_section % chord * 2.0_dp * sin(angle) * cos(angle)
    point % lateral_angle = fraction * cross_section % chord * cross_section % thickness * cross_section % tip_factor * height_slope
    point % axial_span    = cross_section % front_slope + chord_fraction * cross_section % chord_slope
    point % lateral_span  = cross_section % level_slope + fraction * height * depth_slope

  end function lifting_surface_point

  !===================================================================!
  ! The skin of a surface as a height, its law solved for z. Its span is
  ! sideways.
  !===================================================================!

  impure function lifting_surface_skin(this, direction, side, axial, lateral) result(height)

    class(lifting_surface), intent(in) :: this
    character(len=1)      , intent(in) :: direction
    real(dp)              , intent(in) :: side
    type(continuous_field), intent(in) :: axial
    type(continuous_field), intent(in) :: lateral
    type(skin)                         :: height
    type(section)                      :: cross_section
    type(continuous_field)             :: chord_fraction
    type(continuous_field)             :: half_height
    type(continuous_field)             :: half_height_slope

    if (direction /= 'z' .or. this % direction /= 'y') error stop 'lifting_surface_skin: only the height of a sideways surface'

    cross_section     = this % section(lateral - this % number(2))
    chord_fraction    = (axial - cross_section % front) / cross_section % chord
    half_height       = sqrt(chord_fraction * (1.0_dp - chord_fraction) ** 3)
    half_height_slope = (1.0_dp - chord_fraction) ** 2 * (1.0_dp - 4.0_dp * chord_fraction) / (2.0_dp * half_height)

    height % height      = cross_section % level + side * cross_section % chord * cross_section % thickness * cross_section % tip_factor * half_height
    height % axial_slope = side * cross_section % thickness * cross_section % tip_factor * half_height_slope
    height % lateral_slope = cross_section % level_slope &
         &                 + side * half_height * (cross_section % chord_slope * cross_section % thickness * cross_section % tip_factor &
         &                                + cross_section % chord * cross_section % thickness_slope * cross_section % tip_factor &
         &                                + cross_section % chord * cross_section % thickness * cross_section % tip_factor_slope) &
         &                 - side * cross_section % thickness * cross_section % tip_factor * half_height_slope * (cross_section % front_slope + chord_fraction * cross_section % chord_slope)

  end function lifting_surface_skin

  !===================================================================!
  ! The law of a round body at a point.
  !===================================================================!

  impure function round_body_law(this, axial, sideways, height) result(law)

    class(round_body)     , intent(in) :: this
    type(continuous_field), intent(in) :: axial
    type(continuous_field), intent(in) :: sideways
    type(continuous_field), intent(in) :: height
    type(continuous_field)             :: law
    type(profile)                      :: shape

    associate (front => this % number(1), middle => this % number(2), length => this % number(4))

      shape = this % profile((axial - front) / length)
      law   = (sideways - middle) ** 2 + (height - shape % axis) ** 2 - shape % square

    end associate

  end function round_body_law

  !===================================================================!
  ! The law of a sideways surface at a point.
  !===================================================================!

  impure function lifting_surface_law(this, axial, sideways, height) result(law)

    class(lifting_surface), intent(in) :: this
    type(continuous_field), intent(in) :: axial
    type(continuous_field), intent(in) :: sideways
    type(continuous_field), intent(in) :: height
    type(continuous_field)             :: law
    type(section)                      :: cross_section
    type(continuous_field)             :: chord_fraction

    cross_section  = this % section(sideways - this % number(2))
    chord_fraction = (axial - cross_section % front) / cross_section % chord
    law = (height - cross_section % level) ** 2 &
         & - (cross_section % chord * cross_section % thickness * cross_section % tip_factor) ** 2 * chord_fraction * (1.0_dp - chord_fraction) ** 3

  end function lifting_surface_law

  !===================================================================!
  ! Constructs one of the five airplanes, by its name. The numbers are
  ! in the order of ROUND_BODY_NUMBERS, SURFACE_NUMBERS and
  ! WING_NUMBERS.
  !===================================================================!

  impure subroutine airplane_construct(this, name)

    class(airplane) , intent(inout) :: this
    character(len=*), intent(in)    :: name

    allocate(this % wing, this % fin, this % engine, this % pylon)

    kinds: if (name == 'blended') then

       call this % wing % construct('wing', WING_NUMBERS, [0.0_dp, 0.0_dp, 0.0_dp, 30.0_dp, 12.0_dp, 0.33_dp, 0.7_dp, 0.05_dp, &
            &                       0.16_dp, 36.0_dp, 6.0_dp, 0.26_dp, 12.0_dp])
       call this % fin % construct('fin', SURFACE_NUMBERS, [22.5_dp, 0.1_dp, 6.0_dp, 5.0_dp, 5.0_dp, 0.4_dp, 0.8_dp, 0.2_dp, &
            &                      0.16_dp])
       call this % engine % construct('engine', ROUND_BODY_NUMBERS, [25.5_dp, 2.6_dp, 2.7_dp, 5.4_dp, 1.3_dp, 0.0_dp, 24.0_dp, &
            &                         5.0_dp])
       call this % pylon % construct('pylon', SURFACE_NUMBERS, [25.6_dp, 0.2_dp, 2.6_dp, 2.2_dp, 4.0_dp, 1.0_dp, 0.3_dp, &
            &                        0.0_dp, 0.13_dp])

       this % joints = [joint('fin', 'wing', estimate = [0.7_dp, 0.7_dp]), &
            &           joint('pylon', 'wing', estimate = [0.66_dp, 0.66_dp]), &
            &           joint('pylon', 'engine', side = -1.0_dp, is_end = .true., estimate = [1.3_dp, 1.3_dp])]

    else

       allocate(this % fuselage, this % tail)

       ! The wing has no body: its width is a small number, not zero,
       ! since its formula divides by it
       call this % fuselage % construct('fuselage', ROUND_BODY_NUMBERS, [0.0_dp, 0.0_dp, 0.0_dp, 36.0_dp, 2.0_dp, 1.1_dp, &
            &                           12.0_dp, 8.0_dp])
       call this % wing % construct('wing', WING_NUMBERS, [11.4_dp, 0.0_dp, -1.0_dp, 17.0_dp, 7.2_dp, 0.24_dp, 0.52_dp, 0.09_dp, &
            &                       0.2_dp, 7.2_dp, 1.0e-6_dp, 0.2_dp, 0.0_dp])
       call this % tail % construct('tail', SURFACE_NUMBERS, [30.2_dp, 0.0_dp, 0.8_dp, 6.2_dp, 4.0_dp, 0.35_dp, 0.62_dp, 0.1_dp, &
            &                       0.17_dp])
       call this % fin % construct('fin', SURFACE_NUMBERS, [27.6_dp, 0.7_dp, 0.0_dp, 7.0_dp, 6.0_dp, 0.35_dp, 0.8_dp, 0.0_dp, &
            &                      0.17_dp])
       call this % engine % construct('engine', ROUND_BODY_NUMBERS, [11.2_dp, 5.9_dp, -2.3_dp, 4.8_dp, 1.15_dp, 0.0_dp, &
            &                         24.0_dp, 5.0_dp])
       call this % pylon % construct('pylon', SURFACE_NUMBERS, [11.6_dp, -2.1_dp, 5.9_dp, 1.63_dp, 3.4_dp, 1.0_dp, 2.0_dp, &
            &                        0.0_dp, 0.13_dp])

       this % joints = [joint('wing', 'fuselage', estimate = [1.7_dp, 1.7_dp]), &
            &           joint('tail', 'fuselage', estimate = [0.8_dp, 0.3_dp]), &
            &           joint('fin', 'fuselage', estimate = [1.0_dp, 0.3_dp]), &
            &           joint('pylon', 'engine', estimate = [0.9_dp, 0.2_dp]), &
            &           joint('pylon', 'wing', side = -1.0_dp, is_end = .true., estimate = [1.45_dp, 1.45_dp])]

       ! The numbers that symmetry fixes, and those of the body that the
       ! wing does not have, are not coordinates of the design
       this % fuselage % multiplicity = 1.0_dp
       this % fin % multiplicity      = 1.0_dp
       this % fuselage % unknown(2)   = .false.
       this % tail % unknown(2)       = .false.
       this % fin % unknown(3)        = .false.
       this % fin % unknown(8)        = .false.
       this % wing % unknown(10:13)   = .false.

    end if kinds

    this % wing % unknown(2) = .false.
    this % fin % direction   = 'z'
    this % pylon % direction = 'z'

    select case (name)
    case ('plain', 'blended')
       continue
    case ('long')

       ! A slender fuselage, and a long wing that is not swept
       call this % fuselage % set('radius', 1.35_dp)
       call this % wing % set('front', 14.2_dp)
       call this % wing % set('level', 0.4_dp)
       call this % wing % set('span', 27.0_dp)
       call this % wing % set('chord', 4.6_dp)
       call this % wing % set('taper', 0.35_dp)
       call this % wing % set('sweep', 0.04_dp)
       call this % wing % set('dihedral', 0.06_dp)
       call this % engine % set('front', 12.6_dp)
       call this % engine % set('height', -0.85_dp)
       call this % engine % set('radius', 0.8_dp)
       call this % engine % set('length', 3.8_dp)
       call this % pylon % set('front', 13.0_dp)
       call this % pylon % set('root', -0.75_dp)
       call this % pylon % set('span', 1.5_dp)
       call this % pylon % set('chord', 2.6_dp)
       call this % pylon % set('sweep', 1.2_dp)
       this % joints(4) % estimate = [0.7_dp, 0.22_dp]
       this % joints(5) % estimate = [1.35_dp, 1.41_dp]

    case ('swept')

       ! A wing of a long chord, swept far back
       call this % fuselage % set('radius', 1.5_dp)
       call this % wing % set('front', 9.0_dp)
       call this % wing % set('level', -0.7_dp)
       call this % wing % set('span', 11.5_dp)
       call this % wing % set('chord', 19.0_dp)
       call this % wing % set('taper', 0.1_dp)
       call this % wing % set('sweep', 1.35_dp)
       call this % wing % set('dihedral', 0.02_dp)
       call this % wing % set('thickness', 0.09_dp)
       call this % tail % set('span', 4.0_dp)
       call this % tail % set('sweep', 0.9_dp)
       call this % fin % set('sweep', 1.1_dp)
       call this % fin % set('span', 5.5_dp)
       call this % engine % set('front', 19.0_dp)
       call this % engine % set('side', 5.0_dp)
       call this % engine % set('height', -1.9_dp)
       call this % engine % set('radius', 0.95_dp)
       call this % engine % set('length', 6.5_dp)
       call this % pylon % set('front', 20.0_dp)
       call this % pylon % set('root', -1.8_dp)
       call this % pylon % set('level', 5.0_dp)
       call this % pylon % set('span', 1.2_dp)
       call this % pylon % set('chord', 4.2_dp)
       call this % pylon % set('sweep', 0.6_dp)
       this % joints(4) % estimate = [0.85_dp, 0.35_dp]
       this % joints(5) % estimate = [0.92_dp, 1.1_dp]

    case ('wide')

       ! A wide fuselage, a high wing and a tall fin
       call this % fuselage % set('radius', 2.9_dp)
       call this % fuselage % set('nose', 9.0_dp)
       call this % fuselage % set('end', 6.0_dp)
       call this % fuselage % set('rise', 1.9_dp)
       call this % wing % set('level', 2.1_dp)
       call this % wing % set('chord', 8.4_dp)
       call this % wing % set('sweep', 0.36_dp)
       call this % wing % set('dihedral', -0.05_dp)
       call this % wing % set('span', 19.0_dp)
       call this % tail % set('level', 1.5_dp)
       call this % tail % set('span', 7.5_dp)
       call this % fin % set('root', 1.4_dp)
       call this % fin % set('span', 8.0_dp)
       call this % engine % set('side', 7.2_dp)
       call this % engine % set('height', 0.2_dp)
       call this % pylon % set('front', 11.5_dp)
       call this % pylon % set('root', 0.4_dp)
       call this % pylon % set('level', 7.2_dp)
       call this % pylon % set('span', 1.34_dp)
       call this % pylon % set('sweep', 2.2_dp)
       this % joints(5) % estimate = [1.18_dp, 1.07_dp]

    case default

       error stop 'airplane_construct: the name is plain, long, swept, wide or blended'

    end select

  end subroutine airplane_construct

  !===================================================================!
  ! The design of the airplane: the numbers of its components.
  !===================================================================!

  pure function airplane_design(this) result(design)

    class(airplane), intent(in)  :: this
    type(parameter), allocatable :: design(:)   ! the numbers

    design = [this % wing % design(), this % fin % design(), this % engine % design(), this % pylon % design()]

    if (allocated(this % fuselage)) design = [this % fuselage % design(), this % tail % design(), design]
    if (allocated(this % numbers)) design = [design, this % numbers]

  end function airplane_design

  !===================================================================!
  ! One of the components, by its name.
  !===================================================================!

  impure function airplane_component(this, name) result(part)

    class(airplane) , intent(in), target :: this
    character(len=*), intent(in)         :: name
    class(component), pointer            :: part

    select case (name)
    case ('fuselage')
       part => this % fuselage
    case ('wing')
       part => this % wing
    case ('engine')
       part => this % engine
    case ('tail')
       part => this % tail
    case ('fin')
       part => this % fin
    case ('pylon')
       part => this % pylon
    case default

       error stop 'airplane_component: the airplane has no component of that name'

    end select

  end function airplane_component

  !===================================================================!
  ! Connects the airplane to its manifold, whose coordinates of space
  ! run over the square between 0 and 1: the components add their laws
  ! and their shares of the volume, the area and the length.
  !===================================================================!

  impure subroutine airplane_connect(this)

    class(airplane), intent(inout) :: this
    integer                        :: entry

    this % omega = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region('rectangle'), design = this % design())

    allocate(this % unknown_names(0), this % unknowns(0), this % laws(0), this % estimates(0), this % inequalities(0), this % corners(0), this % geometries(0))

    this % densities(:, 0) = 0.0_dp * this % omega % coordinate('x')

    call this % place()

    ! The joints, checked before the skin is stated
    connections: do entry = 1, size(this % joints)
       call this % add_joint_inequalities(this % joints(entry))
    end do connections

    call this % check_joints()

    ! The skins
    call this % add_surface(this % wing)
    call this % add_surface(this % fin)
    call this % add_round_body(this % engine)
    call this % add_surface(this % pylon)

    if (allocated(this % fuselage)) call this % add_round_body(this % fuselage)
    if (allocated(this % tail)) call this % add_surface(this % tail)

  end subroutine airplane_connect

  !===================================================================!
  ! Connects the components to the manifold of the airplane. With free
  ! numbers, the wing, the engine and the pylon move together.
  !===================================================================!

  impure subroutine airplane_place(this)

    class(airplane), intent(inout) :: this

    call this % wing % connect(this % omega)
    call this % fin % connect(this % omega)
    call this % engine % connect(this % omega)
    call this % pylon % connect(this % omega)

    if (allocated(this % fuselage)) call this % fuselage % connect(this % omega)
    if (allocated(this % tail)) call this % tail % connect(this % omega)

    if (allocated(this % drawing) .and. allocated(this % fuselage)) call this % follow_wing()
    if (allocated(this % drawing) .and. .not. allocated(this % fuselage)) call this % follow_body()

  end subroutine airplane_place

  !===================================================================!
  ! Adds unknowns with their laws and estimates, and terms of the
  ! volume, the area, the length, and the area times x and z.
  !===================================================================!

  impure subroutine airplane_add_laws(this, names, unknowns, laws, estimates, terms)

    class(airplane)       , intent(inout) :: this
    character(len=*)      , intent(in)    :: names(:)   ! of the unknowns
    type(continuous_field), intent(in)    :: unknowns(:)
    type(continuous_field), intent(in)    :: laws(:)
    type(continuous_field), intent(in)    :: estimates(:)
    type(continuous_field), intent(in)    :: terms(5)
    type(continuous_field), allocatable   :: all_laws(:)
    integer                               :: measure

    this % unknown_names = [character(len=32) :: this % unknown_names, names]
    this % unknowns      = [this % unknowns, unknowns]
    all_laws             = [this % laws, laws]
    this % laws          = all_laws
    this % estimates     = [this % estimates, estimates]
    this % num_densities = this % num_densities + 1

    measures: do measure = 1, 5
       this % densities(measure, this % num_densities) = this % densities(measure, this % num_densities - 1) + terms(measure)
    end do measures

  end subroutine airplane_add_laws

  !===================================================================!
  ! Adds a round body. Its unknown is its radius at each place along it.
  !===================================================================!

  impure subroutine airplane_add_round_body(this, body)

    class(airplane)       , intent(inout) :: this
    class(round_body)     , intent(in)    :: body
    type(profile)                         :: shape
    type(continuous_field)                :: angle
    type(continuous_field)                :: roll_angle
    type(continuous_field)                :: station
    type(continuous_field)                :: station_slope
    type(continuous_field)                :: length_slope
    type(continuous_field)                :: radius
    type(continuous_field)                :: radius_slope
    type(continuous_field)                :: volume
    type(continuous_field)                :: area

    angle         = pi / 2.0_dp * this % omega % coordinate('x')
    roll_angle    = 2.0_dp * pi * this % omega % coordinate('y')
    station       = sin(angle) ** 2
    station_slope = 2.0_dp * sin(angle) * cos(angle)
    shape         = body % profile(station)
    radius        = this % omega % unknown(body % name // '_skin_radius')

    length_slope = body % number(4) * station_slope
    radius_slope = shape % square_slope * station_slope / (2.0_dp * radius)
    volume       = body % multiplicity * pi ** 2 / 2.0_dp * radius ** 2 * length_slope
    area = body % multiplicity * pi ** 2 * radius &
         & * sqrt(length_slope ** 2 + (radius_slope + shape % axis_slope * station_slope * sin(roll_angle)) ** 2)

    call this % add_laws([body % name // '_skin_radius'], [radius], [radius - sqrt(shape % square)], [1.0_dp + 0.0_dp * angle], [volume, area, 0.0_dp * angle, area * (body % number(1) + body % number(4) * station), &
         &                area * (shape % axis + radius * sin(roll_angle))])

    ! The points of the skin, by the radius that the laws give
    this % geometries = [this % geometries, geometry(name = body % name, multiplicity = body % multiplicity, &
         &               position = [body % number(1) + body % number(4) * station, body % number(2) + radius * cos(roll_angle), &
         &                           shape % axis + radius * sin(roll_angle)], &
         &               start = [0.0_dp * angle, 0.0_dp * angle, 0.0_dp * angle], &
         &               finish = [0.0_dp * angle, 0.0_dp * angle, 0.0_dp * angle])]

  end subroutine airplane_add_round_body

  !===================================================================!
  ! Adds a surface. It starts at a joint, or in the middle of the
  ! airplane, and it ends at a joint or at its tip. Its unknown is the
  ! distance of its skin from its middle.
  !===================================================================!

  impure subroutine airplane_add_surface(this, surface)

    class(airplane)       , intent(inout) :: this
    class(lifting_surface), intent(in)    :: surface
    type(surface_point)                   :: point
    type(continuous_field)                :: angle
    type(continuous_field)                :: span_fraction
    type(continuous_field)                :: start
    type(continuous_field)                :: finish
    type(continuous_field)                :: distance
    type(continuous_field)                :: distance_slope
    type(continuous_field)                :: half_thickness
    type(continuous_field)                :: volume
    type(continuous_field)                :: area
    type(continuous_field)                :: positions(3, 3)
    type(continuous_field)                :: height
    logical                               :: tip
    integer                               :: entry

    angle         = pi * (this % omega % coordinate('x') - 0.5_dp)
    span_fraction = this % omega % coordinate('y')
    start         = 0.0_dp * angle
    tip           = .true.

    connections: do entry = 1, size(this % joints)

       if (this % joints(entry) % surface /= surface % name) cycle connections

       ends: if (this % joints(entry) % is_end) then

          tip = .false.
          call this % add_joint(surface, this % joints(entry), finish)

       else
          call this % add_joint(surface, this % joints(entry), start)
       end if ends

    end do connections

    ! Toward a tip the cells are smaller
    spacing: if (tip) then

       finish         = surface % number(4)
       distance       = start + (finish - start) * sin(pi / 2.0_dp * span_fraction)
       distance_slope = (finish - start) * pi / 2.0_dp * cos(pi / 2.0_dp * span_fraction)

    else

       distance       = start + (finish - start) * span_fraction
       distance_slope = finish - start

    end if spacing

    point          = surface % point(angle, distance, 1.0_dp + 0.0_dp * angle)
    half_thickness = this % omega % unknown(surface % name // '_half_thickness')

    volume = surface % multiplicity * pi * distance_slope * point % axial_angle &
         & * (point % lateral - point % half_thickness + half_thickness - surface % number(3))
    area = surface % multiplicity * pi * distance_slope &
         & * sqrt(point % axial_angle ** 2 + point % lateral_angle ** 2 &
         &        + (point % axial_angle * point % lateral_span - point % axial_span * point % lateral_angle) ** 2)

    height = point % lateral

    if (surface % direction == 'z') height = surface % number(2) + distance

    call this % add_laws([surface % name // '_half_thickness'], [half_thickness], [half_thickness - point % half_thickness], &
         &                [0.1_dp + 0.0_dp * angle], [volume, area, 0.0_dp * angle, area * point % axial, area * height])

    ! The points of the skin, by the half thickness that the laws give
    positions(:, 1) = [point % axial, surface % number(2) + distance, point % lateral - point % half_thickness + half_thickness]
    point           = surface % point(angle, start, 1.0_dp + 0.0_dp * angle)
    positions(:, 2) = [point % axial, surface % number(2) + start, point % lateral]
    point           = surface % point(angle, 0.99999_dp * finish, 1.0_dp + 0.0_dp * angle)
    positions(:, 3) = [point % axial, surface % number(2) + finish, point % lateral]

    if (surface % direction == 'z') positions(2:3, :) = positions(3:2:-1, :)

    this % geometries = [this % geometries, geometry(name = surface % name, multiplicity = surface % multiplicity, &
         &               position = positions(:, 1), start = positions(:, 2), finish = positions(:, 3), is_surface = .true.)]

  end subroutine airplane_add_surface

  !===================================================================!
  ! Adds the inequalities of a joint. It exists when this end of the
  ! surface is inside the host, so the law of the host is at most zero
  ! at its leading edge, at its trailing edge and where it is thickest.
  !===================================================================!

  impure subroutine airplane_add_joint_inequalities(this, connection)

    class(airplane)       , intent(inout) :: this
    type(joint)           , intent(in)    :: connection
    class(component)      , pointer       :: host
    class(component)      , pointer       :: surface
    type(surface_point)                   :: corner
    type(continuous_field)                :: one
    type(continuous_field)                :: distance
    type(continuous_field)                :: law
    integer                               :: entry

    host    => this % component(trim(connection % host))
    surface => this % component(trim(connection % surface))
    one = continuous_field(this % omega, [1.0_dp])

    select type (surface)
    class is (lifting_surface)

       ! Just before the tip, where a section still has a thickness
       distance = 0.0_dp * one

       if (connection % is_end) distance = 0.999_dp * surface % number(4)

       corners: do entry = 1, 4

          corner = surface % point(CORNER_ANGLES(entry) * one, distance, one)

          ways: if (surface % direction == 'z') then
             law = host % law(corner % axial, corner % lateral, surface % number(2) + distance)
          else
             law = host % law(corner % axial, surface % number(2) + distance, corner % lateral)
          end if ways

          this % inequalities = [this % inequalities, law]
          this % corners = [character(len=32) :: this % corners, &
               &            surface % name // '_' // trim(connection % host) // '_' // CORNER_NAMES(entry)]

       end do corners

    end select

  end subroutine airplane_add_joint_inequalities

  !===================================================================!
  ! Adds a joint. Its unknown is the distance along the span at which a
  ! point of the surface is on the skin of the host: on the edge of the
  ! foot of the surface, and at the points inside the foot. The foot
  ! closes the volume of the surface and covers a part of the host. The
  ! result is the edge.
  !===================================================================!

  impure subroutine airplane_add_joint(this, surface, connection, edge)

    class(airplane)       , intent(inout) :: this
    class(lifting_surface), intent(in)    :: surface
    type(joint)           , intent(in)    :: connection
    type(continuous_field), intent(out)   :: edge
    class(component)      , pointer       :: host
    character(len=:)      , allocatable   :: name
    type(surface_point)                   :: edge_point
    type(surface_point)                   :: foot_edge
    type(surface_point)                   :: foot_point
    type(skin)                            :: edge_skin
    type(skin)                            :: foot_skin
    type(continuous_field)                :: one
    type(continuous_field)                :: angle
    type(continuous_field)                :: half_angle
    type(continuous_field)                :: foot
    type(continuous_field)                :: edge_slope
    type(continuous_field)                :: foot_area
    type(continuous_field)                :: cover
    type(continuous_field)                :: height
    type(continuous_field)                :: length
    type(continuous_field)                :: estimates(2)
    real(dp)                              :: orientation

    host => this % component(trim(connection % host))
    one         = 1.0_dp + 0.0_dp * this % omega % coordinate('x')
    name        = surface % name // '_' // trim(connection % host)
    orientation = merge(-1.0_dp, 1.0_dp, connection % is_end)

    ! The edge, and its length
    angle        = pi * (this % omega % coordinate('x') - 0.5_dp)
    estimates(1) = connection % estimate(1) + (connection % estimate(2) - connection % estimate(1)) * sin(angle) ** 2
    edge         = this % omega % unknown(name // '_edge')
    edge_point   = surface % point(angle, edge, one)
    edge_skin    = host % skin(surface % direction, connection % side, edge_point % axial, edge_point % lateral)
    edge_slope = (edge_skin % axial_slope * edge_point % axial_angle + edge_skin % lateral_slope * edge_point % lateral_angle) &
         &     / (1.0_dp - edge_skin % axial_slope * edge_point % axial_span - edge_skin % lateral_slope * edge_point % lateral_span)
    length = surface % multiplicity * pi * sqrt((edge_point % axial_angle + edge_point % axial_span * edge_slope) ** 2 &
         &                                    + (edge_point % lateral_angle + edge_point % lateral_span * edge_slope) ** 2 + edge_slope ** 2)

    ! The foot: the volume that it closes, and the skin that it covers
    half_angle   = pi / 2.0_dp * this % omega % coordinate('x')
    estimates(2) = connection % estimate(1) + (connection % estimate(2) - connection % estimate(1)) * sin(half_angle) ** 2
    foot         = this % omega % unknown(name // '_foot')
    foot_edge    = surface % point(half_angle, foot, one)
    foot_point   = surface % point(half_angle, foot, 2.0_dp * this % omega % coordinate('y') - 1.0_dp)
    foot_skin    = host % skin(surface % direction, connection % side, foot_point % axial, foot_point % lateral)
    foot_area = surface % multiplicity * pi * foot_point % axial_angle * foot_edge % half_thickness &
         &  / (1.0_dp - foot_skin % axial_slope * foot_point % axial_span - foot_skin % lateral_slope * foot_point % lateral_span)

    cover  = (-1.0_dp) * sqrt(1.0_dp + foot_skin % axial_slope ** 2 + foot_skin % lateral_slope ** 2) * foot_area
    height = foot_point % lateral

    if (surface % direction == 'z') height = surface % number(2) + foot

    call this % add_laws([name // '_edge', name // '_foot'], [edge, foot], [surface % number(2) + edge - edge_skin % height, surface % number(2) + foot - foot_skin % height], &
         &                estimates, &
         &                [orientation * (foot_point % lateral - surface % number(3)) * foot_skin % lateral_slope * foot_area, &
         &                 cover, length, cover * foot_point % axial, cover * height])

  end subroutine airplane_add_joint

  !===================================================================!
  ! The volume of the airplane.
  !===================================================================!

  impure function airplane_volume(this) result(volume)

    class(airplane)       , intent(in) :: this
    type(continuous_field)             :: volume

    volume = integral(this % densities(1, this % num_densities), over = this % omega)

  end function airplane_volume

  !===================================================================!
  ! The area of the skin of the airplane.
  !===================================================================!

  impure function airplane_area(this) result(area)

    class(airplane)       , intent(in) :: this
    type(continuous_field)             :: area

    area = integral(this % densities(2, this % num_densities), over = this % omega)

  end function airplane_area

  !===================================================================!
  ! The length of the joints of the airplane.
  !===================================================================!

  impure function airplane_length(this) result(length)

    class(airplane)       , intent(in) :: this
    type(continuous_field)             :: length

    length = integral(this % densities(3, this % num_densities), over = this % omega)

  end function airplane_length

  !===================================================================!
  ! The points of the manifold: the cells of the square, and the
  ! numbers, expanded to an order.
  !===================================================================!

  impure function airplane_discretize(this, num_cells, order) result(omega_h)

    class(airplane)        , intent(in) :: this
    integer                , intent(in) :: num_cells
    integer                , intent(in) :: order
    type(discrete_manifold)             :: omega_h

    omega_h = this % omega % discretize(time = points(2), scheme = chain([dirk(2), dirk(2)], from = [1, 2]), &
         &                              space = mesh([0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp], [2 * num_cells, num_cells]), &
         &                              design = expansion(order = order), method = finite_volume(order = 2))

  end function airplane_discretize

  !===================================================================!
  ! The Lagrangian of an objective, before it is discrete. Without
  ! constraints, the laws of the design are n = n_0, and their
  ! multipliers kappa are minus the derivatives of the objective by the
  ! numbers. With them, the numbers are free: each constraint, and each
  ! inequality of the joints, is at most zero, with a multiplier mu that
  ! is at least zero. Laws of physics are further terms of this sum, and
  ! laws on another manifold are a Lagrangian of their own, which is
  ! added when both are discrete.
  !===================================================================!

  impure function airplane_lagrangian(this, objective, constraints) result(L)

    class(airplane)            , intent(in)           :: this
    type(continuous_field)     , intent(in)           :: objective
    type(continuous_field)     , intent(in), optional :: constraints(:)
    type(continuous_lagrangian)                       :: L
    type(continuous_residual)                         :: skin_laws
    type(continuous_residual)                         :: design_laws
    type(continuous_field)     , allocatable          :: joints(:)
    integer                                           :: entry

    skin_laws = continuous_residual(this % omega, this % laws)

    kinds: if (present(constraints)) then

       joints = this % inequalities

       ! The skin has no solution where a corner is outside its host, so
       ! a least depth keeps each corner inside
       depths: if (this % least_depth > 0.0_dp) then

          corners: do entry = 1, size(joints)
             joints(entry) = this % least_depth - this % inequalities(entry) / this % gaps(entry)
          end do corners

       end if depths

       design_laws = continuous_residual(this % omega % design(), [joints, constraints], inequality = .true.)
       L           = objective + skin_laws % multiplier('lambda') * skin_laws + design_laws % multiplier('mu') * design_laws

    else

       design_laws = this % design_values()
       L           = objective + skin_laws % multiplier('lambda') * skin_laws + design_laws % multiplier('kappa') * design_laws

    end if kinds

  end function airplane_lagrangian

  !===================================================================!
  ! The estimate of the skin from which a minimization starts.
  !===================================================================!

  impure function airplane_estimate(this) result(estimate)

    class(airplane)       , intent(in) :: this
    type(continuous_field)             :: estimate

    estimate = continuous_field(this % omega, this % estimates)

  end function airplane_estimate

  !===================================================================!
  ! Minimizes the Lagrangian of an objective on the points of the
  ! airplane.
  !===================================================================!

  impure subroutine airplane_minimize(this, objective, num_cells, order, solution, constraints)

    class(airplane)          , intent(in)           :: this
    type(continuous_field)   , intent(in)           :: objective
    integer                  , intent(in)           :: num_cells
    integer                  , intent(in)           :: order
    type(discrete_field)     , intent(out)          :: solution
    type(continuous_field)   , intent(in), optional :: constraints(:)
    type(discrete_manifold)                         :: omega_h
    type(discrete_lagrangian)                       :: Lh

    omega_h = this % discretize(num_cells, order)
    Lh      = restriction(this % lagrangian(objective, constraints), onto = omega_h)

    call Lh % minimize(solution, from = restriction(this % estimate(), onto = omega_h))

  end subroutine airplane_minimize

  !===================================================================!
  ! The laws n = n_0 of the design, n_0 the values that the numbers
  ! have.
  !===================================================================!

  impure function airplane_design_values(this) result(design_laws)

    class(airplane)          , intent(in)  :: this
    type(continuous_residual)              :: design_laws
    type(parameter)          , allocatable :: design(:)   ! the numbers
    integer                                :: entry

    design = this % design()
    design_laws = continuous_residual(this % omega % design(), [(this % omega % coordinate(design(entry) % name) &
         &                                                     - design(entry) % value, entry = 1, size(design))])

  end function airplane_design_values

  !===================================================================!
  ! Frees the numbers of the airplane that its constraints concern, and
  ! retains its wing as drawn: the engine and the pylon follow the wing.
  !===================================================================!

  impure subroutine airplane_free(this)

    class(airplane), intent(inout) :: this

    this % drawing = this % wing

    if (allocated(this % fuselage)) this % drawing_radius = this % fuselage % numbers(5) % value

    kinds: if (allocated(this % fuselage)) then

       call this % fuselage % set_unknowns(['radius'])
       call this % tail % set_unknowns(['none'])
       call this % wing % set_unknowns([character(len=9) :: 'span', 'chord', 'taper', 'sweep', 'thickness'])

    else
       call this % wing % set_unknowns([character(len=9) :: 'span', 'chord', 'taper', 'sweep', 'thickness', 'length', 'width', &
            &                                               'depth'])
    end if kinds

    call this % fin % set_unknowns(['none'])
    call this % engine % set_unknowns(['none'])
    call this % pylon % set_unknowns(['none'])

  end subroutine airplane_free

  !===================================================================!
  ! The centre of the area of a wing in plan, after its front.
  !===================================================================!

  impure function wing_centre(this) result(centre)

    class(wing)           , intent(in) :: this
    type(continuous_field)             :: centre

    associate (span => this % number(4), chord => this % number(5), taper => this % number(6), sweep => this % number(7))

      centre = (sweep * span * (1.0_dp + 2.0_dp * taper) + chord * (1.0_dp + taper + taper ** 2)) / (3.0_dp * (1.0_dp + taper))

    end associate

  end function wing_centre

  !===================================================================!
  ! Moves the wing, the engine and the pylon with the free numbers. The
  ! centre of the area of the wing in plan stays where it is drawn. The
  ! level of the wing is a fixed part of the radius of the fuselage. The
  ! engine and the pylon move with the lower skin of the wing above
  ! them.
  !===================================================================!

  impure subroutine airplane_follow_wing(this)

    class(airplane)       , intent(inout) :: this
    type(section)                         :: section_now
    type(section)                         :: section_drawing
    type(continuous_field)                :: front
    type(continuous_field)                :: level
    type(continuous_field)                :: height
    type(continuous_field)                :: root
    type(continuous_field)                :: span
    type(continuous_field)                :: shift
    type(continuous_field)                :: drop

    this % drawing % unknown = .false.

    call this % drawing % connect(this % omega)

    ! The wing
    front                   = this % drawing % number(1) + this % drawing % centre() - this % wing % centre()
    level                   = this % drawing % number(3) * this % fuselage % number(5) / this % drawing_radius
    this % wing % number(1) = front
    this % wing % number(3) = level

    ! How far the wing above the engine moves, and its lower skin
    section_now     = this % wing % section(this % engine % number(2))
    section_drawing = this % drawing % section(this % engine % number(2))
    shift           = section_now % front - section_drawing % front
    drop = sqrt(27.0_dp) / 16.0_dp * (section_now % chord * section_now % thickness * section_now % tip_factor &
         &                          - section_drawing % chord * section_drawing % thickness * section_drawing % tip_factor)

    ! The engine and the pylon
    front                     = this % engine % number(1) + shift
    height                    = this % engine % number(3) + section_now % level - section_drawing % level - drop
    this % engine % number(1) = front
    this % engine % number(3) = height

    front                    = this % pylon % number(1) + shift
    root                     = this % pylon % number(2) + section_now % level - section_drawing % level - drop
    span                     = this % pylon % number(4) + drop
    this % pylon % number(1) = front
    this % pylon % number(2) = root
    this % pylon % number(4) = span

  end subroutine airplane_follow_wing

  !===================================================================!
  ! Gives the unknown numbers of the components other values, by their
  ! names.
  !===================================================================!

  impure subroutine airplane_set_design(this, design)

    class(airplane), intent(inout) :: this
    type(parameter), intent(in)    :: design(:)   ! the numbers and their values
    integer                        :: entry
    integer                        :: separator

    numbers: do entry = 1, size(design)

       others: if (allocated(this % numbers)) then

          where (this % numbers % name == design(entry) % name) this % numbers % value = design(entry) % value

          if (any(this % numbers % name == design(entry) % name)) cycle numbers

       end if others

       associate (name => design(entry) % name, value => design(entry) % value)

         separator = index(name, '_')

         select case (name(:separator - 1))
         case ('fuselage')
            call this % fuselage % set(trim(name(separator + 1:)), value)
         case ('wing')
            call this % wing % set(trim(name(separator + 1:)), value)
         case ('engine')
            call this % engine % set(trim(name(separator + 1:)), value)
         case ('pylon')
            call this % pylon % set(trim(name(separator + 1:)), value)
         case ('tail')
            call this % tail % set(trim(name(separator + 1:)), value)
         case ('fin')
            call this % fin % set(trim(name(separator + 1:)), value)
         case default

            error stop 'airplane_set_design: the airplane has no component of that name'

         end select

       end associate

    end do numbers

  end subroutine airplane_set_design

  !===================================================================!
  ! Moves the fins, the engine and the pylon of a blended wing body with
  ! its free numbers: each stays at its fraction of the chord below it,
  ! and at its fraction of the height of the upper skin.
  !===================================================================!

  impure subroutine airplane_follow_body(this)

    class(airplane)       , intent(inout) :: this
    type(section)                         :: section_now
    type(section)                         :: section_drawing
    type(continuous_field)                :: front
    type(continuous_field)                :: height
    type(continuous_field)                :: root
    type(continuous_field)                :: span
    type(continuous_field)                :: chord
    type(continuous_field)                :: shift
    type(continuous_field)                :: ratio
    type(continuous_field)                :: rise
    type(continuous_field)                :: chord_fraction

    this % drawing % unknown = .false.

    call this % drawing % connect(this % omega)

    ! The fins
    section_now     = this % wing % section(this % fin % number(3))
    section_drawing = this % drawing % section(this % fin % number(3))
    ratio = section_now % chord * section_now % thickness * section_now % tip_factor &
         & / (section_drawing % chord * section_drawing % thickness * section_drawing % tip_factor)
    front                  = section_now % front + (this % fin % number(1) - section_drawing % front) * section_now % chord / section_drawing % chord
    chord                  = this % fin % number(5) * section_now % chord / section_drawing % chord
    root                   = section_now % level + (this % fin % number(2) - section_drawing % level) * ratio
    this % fin % number(1) = front
    this % fin % number(2) = root
    this % fin % number(5) = chord

    ! The pylon, and how far the upper skin below its middle rises
    section_now     = this % wing % section(this % pylon % number(3))
    section_drawing = this % drawing % section(this % pylon % number(3))
    ratio = section_now % chord * section_now % thickness * section_now % tip_factor &
         & / (section_drawing % chord * section_drawing % thickness * section_drawing % tip_factor)
    chord_fraction = (this % pylon % number(1) + this % pylon % number(5) / 2.0_dp - section_drawing % front) / section_drawing % chord
    front          = section_now % front + (this % pylon % number(1) - section_drawing % front) * section_now % chord / section_drawing % chord
    root           = section_now % level + (this % pylon % number(2) - section_drawing % level) * ratio
    rise = section_now % level - section_drawing % level + (ratio - 1.0_dp) * section_drawing % chord * section_drawing % thickness &
         & * section_drawing % tip_factor * sqrt(chord_fraction * (1.0_dp - chord_fraction) ** 3)
    span                     = this % pylon % number(4) + this % pylon % number(2) + rise - root
    chord                    = this % pylon % number(5) * section_now % chord / section_drawing % chord
    shift                    = front - this % pylon % number(1)
    this % pylon % number(1) = front
    this % pylon % number(2) = root
    this % pylon % number(4) = span
    this % pylon % number(5) = chord

    ! The engine
    front                     = this % engine % number(1) + shift
    height                    = this % engine % number(3) + rise
    this % engine % number(1) = front
    this % engine % number(3) = height

  end subroutine airplane_follow_body

  !===================================================================!
  ! The numbers of the airplane at a solution: those that are free,
  ! those that follow them, and the others. The name is that of the
  ! airplane, for the list of its numbers.
  !===================================================================!

  impure function airplane_solution_design(this, name, solution) result(design)

    class(airplane)     , intent(in), target :: this
    character(len=*)    , intent(in)         :: name
    type(discrete_field), intent(in)         :: solution
    type(parameter)     , allocatable        :: design(:)   ! the numbers
    type(airplane)                           :: drawing
    class(component)    , pointer            :: item
    type(discrete_field)                     :: values
    integer                                  :: entry
    integer                                  :: number

    call drawing % construct(name)

    if (allocated(this % numbers)) drawing % numbers = this % numbers

    design = drawing % design()

    numbers: do entry = 1, size(design)

       others: if (allocated(this % numbers)) then

          further: if (any(this % numbers % name == design(entry) % name)) then

             values                = solution % fields([design(entry) % name])
             design(entry) % value = values % value(1, 1)
             cycle numbers

          end if further

       end if others

       item => this % component(design(entry) % name(:index(design(entry) % name, '_') - 1))
       number                = findloc(item % numbers % name, design(entry) % name, dim = 1)
       values                = item % number(number) % at(solution)
       design(entry) % value = values % value(1, 1)

    end do numbers

  end function airplane_solution_design

  !===================================================================!
  ! The inequality constraints of the airplane, each at most zero, by
  ! the values that its unknown numbers have in design. A fuselage has
  ! at least its radius, and a wing at least its span, its area in plan,
  ! its sweep, its taper and its thickness. A blended wing body has at
  ! least its volume, and at most its depth.
  !===================================================================!

  impure function airplane_constraints(this, design, volume) result(constraints)

    class(airplane)       , intent(in)  :: this
    type(parameter)       , intent(in)  :: design(:)   ! the numbers and their values
    real(dp)              , intent(in)  :: volume
    type(continuous_field), allocatable :: constraints(:)
    type(continuous_field)              :: plan
    real(dp)                            :: bounds(5)
    integer                             :: first

    ! The numbers of a fuselage are first in the design
    first  = merge(1, 0, allocated(this % fuselage))
    bounds = design(first + 1:first + 5) % value

    associate (span => this % wing % number(4), chord => this % wing % number(5), taper => this % wing % number(6), &
         &     sweep => this % wing % number(7))

      plan        = bounds(1) * bounds(2) * (1.0_dp + bounds(3)) - span * chord * (1.0_dp + taper)
      constraints = [bounds(1) - span, plan, bounds(3) - taper, bounds(4) - sweep]

    end associate

    kinds: if (allocated(this % fuselage)) then
       constraints = [constraints, bounds(5) - this % wing % number(9), design(1) % value - this % fuselage % number(5)]
    else
       constraints = [constraints, this % wing % number(9) - bounds(5), this % wing % number(12) - design(8) % value, &
            &          volume - this % volume()]
    end if kinds

  end function airplane_constraints

  !===================================================================!
  ! Prints each corner of a surface that is outside its host. The laws
  ! of the joints read the design alone, so they are read without the
  ! skin: each one is an unknown here, with a law that makes the two
  ! equal.
  !===================================================================!

  impure subroutine airplane_check_joints(this)

    class(airplane)            , intent(inout) :: this
    type(continuous_manifold)                  :: omega
    type(discrete_manifold)                    :: omega_h
    type(continuous_field)     , allocatable   :: laws(:)
    type(continuous_residual)                  :: corner_laws
    type(continuous_residual)                  :: design_laws
    type(continuous_lagrangian)                :: L
    type(discrete_lagrangian)                  :: Lh
    type(discrete_field)                       :: solution
    type(discrete_field)                       :: gap
    integer                                    :: entry

    omega = this % omega
    allocate(laws(size(this % corners)), this % gaps(size(this % corners)))

    corners: do entry = 1, size(this % corners)
       laws(entry) = omega % unknown(trim(this % corners(entry))) - this % inequalities(entry)
    end do corners

    omega_h     = this % discretize(1, 0)
    corner_laws = continuous_residual(omega, laws)
    design_laws = this % design_values()
    L = integral(this % densities(1, 0), over = omega) + corner_laws % multiplier('lambda') * corner_laws &
         & + design_laws % multiplier('kappa') * design_laws
    Lh = restriction(L, onto = omega_h)

    call Lh % minimize(solution, from = restriction(continuous_field(omega, [(0.0_dp, entry = 1, size(laws))]), onto = omega_h))

    gaps: do entry = 1, size(this % corners)

       gap = solution % fields([this % corners(entry)])

       this % gaps(entry) = gap % value(1, 1)

    end do gaps

    if (all(this % gaps <= 1.0e-6_dp)) call this % estimate_joints()

  end subroutine airplane_check_joints

  !===================================================================!
  ! Estimates each joint at the leading and at the trailing edge of its
  ! surface, where the law of the host is zero. The law has no square
  ! root, so an estimate ahead of the host still has a value there. The
  ! skin of the joint is then computed from these two distances.
  !===================================================================!

  impure subroutine airplane_estimate_joints(this)

    class(airplane)            , intent(inout) :: this
    class(component)           , pointer       :: host
    class(component)           , pointer       :: surface
    type(continuous_manifold)                  :: omega
    type(discrete_manifold)                    :: omega_h
    type(surface_point)                        :: corner
    type(continuous_field)                     :: one
    type(continuous_field)                     :: distance
    type(continuous_field)     , allocatable   :: laws(:)
    type(continuous_residual)                  :: edge_laws
    type(continuous_residual)                  :: design_laws
    type(continuous_lagrangian)                :: L
    type(discrete_lagrangian)                  :: Lh
    type(discrete_field)                       :: solution
    type(discrete_field)                       :: edge
    character(len=32)          , allocatable   :: names(:)
    real(dp)                   , allocatable   :: estimates(:)
    integer                                    :: entry
    integer                                    :: choice
    integer                                    :: place

    omega = this % omega
    one   = continuous_field(omega, [1.0_dp])
    allocate(laws(2 * size(this % joints)), names(2 * size(this % joints)), estimates(2 * size(this % joints)))

    joints: do entry = 1, size(this % joints)

       host    => this % component(trim(this % joints(entry) % host))
       surface => this % component(trim(this % joints(entry) % surface))

       select type (surface)
       class is (lifting_surface)

          edges: do choice = 1, 2

             place            = 2 * (entry - 1) + choice
             names(place)     = surface % name // '_' // trim(this % joints(entry) % host) // '_' // trim(CORNER_NAMES(choice)) // '_edge'
             estimates(place) = this % joints(entry) % estimate(choice)
             distance         = omega % unknown(trim(names(place)))
             corner           = surface % point(CORNER_ANGLES(choice) * one, distance, one)

             ways: if (surface % direction == 'z') then
                laws(place) = host % law(corner % axial, corner % lateral, surface % number(2) + distance)
             else
                laws(place) = host % law(corner % axial, surface % number(2) + distance, corner % lateral)
             end if ways

          end do edges

       end select

    end do joints

    omega_h     = this % discretize(1, 0)
    edge_laws   = continuous_residual(omega, laws)
    design_laws = this % design_values()
    L = integral(this % densities(1, 0), over = omega) + edge_laws % multiplier('lambda') * edge_laws &
         & + design_laws % multiplier('kappa') * design_laws
    Lh = restriction(L, onto = omega_h)

    call Lh % minimize(solution, from = restriction(continuous_field(omega, estimates), onto = omega_h))

    values: do entry = 1, size(this % joints)
       both: do choice = 1, 2

          edge                                    = solution % fields([names(2 * (entry - 1) + choice)])
          this % joints(entry) % estimate(choice) = edge % value(1, 1)

       end do both
    end do values

  end subroutine airplane_estimate_joints

  !===================================================================!
  ! Sends the points of every skin at a solution to a page, with the two
  ! coordinates of the square, which order them.
  !===================================================================!

  impure subroutine airplane_send_geometries(this, link, solution)

    class(airplane)     , intent(in)    :: this
    type(downlink)      , intent(inout) :: link
    type(discrete_field), intent(in)    :: solution
    integer                             :: entry

    skins: do entry = 1, size(this % geometries)

       associate (item => this % geometries(entry))

         call link % begin('geometry')
         call link % put('name', item % name)
         call link % put('multiplicity', item % multiplicity)
         call link % put('is_surface', merge(1, 0, item % is_surface))
         call this % send_points(link, item, solution)
         call link % send()

       end associate

    end do skins

  end subroutine airplane_send_geometries

  !===================================================================!
  ! Sends the motion of every skin, the derivatives of its points by
  ! each number, from a solution that is expanded to order one. A skin
  ! that a number does not move has no record of it.
  !===================================================================!

  impure subroutine airplane_send_motions(this, link, solution)

    class(airplane)     , intent(in)    :: this
    type(downlink)      , intent(inout) :: link
    type(discrete_field), intent(in)    :: solution
    character(len=8), parameter :: POINT_NAMES(9) = [character(len=8) :: 'x', 'y', 'z', 'start_x', 'start_y', 'start_z', &
       & 'finish_x', 'finish_y', 'finish_z'] ! the coordinates of a point of the skin, of its start and of its finish
    type(parameter)       , allocatable :: design(:)     ! the numbers
    type(continuous_field), allocatable :: positions(:)
    type(discrete_field)                :: lateral
    logical               , allocatable :: is_first(:)   ! whether a point is in the first row, for the two ends
    real(dp)              , allocatable :: motion(:, :, :)
    integer                             :: num_points
    integer                             :: entry
    integer                             :: coordinate
    integer                             :: number

    design     = this % design()
    num_points = size(solution % value, 1) / 2

    associate (span_fraction => this % omega % coordinate('y'))
      lateral = span_fraction % at(solution)
    end associate

    is_first = abs(lateral % value(:num_points, 1) - minval(lateral % value(:num_points, 1))) < 1.0e-9_dp

    skins: do entry = 1, size(this % geometries)

       associate (item => this % geometries(entry))

         positions = item % position

         if (item % is_surface) positions = [item % position, item % start, item % finish]

         if (allocated(motion)) deallocate(motion)

         allocate(motion(size(solution % value, 1), size(design), size(positions)))

         derivatives: do coordinate = 1, size(positions)
            motion(:, :, coordinate) = this % tangent(positions(coordinate), solution)
         end do derivatives

         numbers: do number = 1, size(design)

            if (maxval(abs(motion(:, number, :))) < 1.0e-9_dp) cycle numbers

            call link % begin('motion')
            call link % put('name', item % name)
            call link % put('number', trim(design(number) % name))

            components: do coordinate = 1, size(positions)

               if (coordinate <= 3) call link % put(trim(POINT_NAMES(coordinate)), motion(:num_points, number, coordinate))
               if (coordinate > 3) call link % put(trim(POINT_NAMES(coordinate)), pack(motion(:num_points, number, coordinate), is_first))

            end do components

            call link % send()

         end do numbers

       end associate

    end do skins

  end subroutine airplane_send_motions

  !===================================================================!
  ! The derivatives of a field by the numbers of the airplane, at the
  ! points, one column for each number: the partial derivative in the
  ! number, and the partial derivative in each unknown times the
  ! derivative of the unknown, which the solution has at order one.
  !===================================================================!

  impure function airplane_tangent(this, field, solution) result(tangent)

    class(airplane)       , intent(in)  :: this
    type(continuous_field), intent(in)  :: field
    type(discrete_field)  , intent(in)  :: solution
    real(dp)              , allocatable :: tangent(:, :)
    type(parameter)       , allocatable :: design(:)   ! the numbers
    type(continuous_field)              :: slope
    type(discrete_field)                :: partial
    type(discrete_field)                :: unknown
    integer                             :: entry
    integer                             :: number

    design = this % design()

    allocate(tangent(size(solution % value, 1), size(design)))

    numbers: do number = 1, size(design)

       slope              = field % partial(this % omega % coordinate(trim(design(number) % name)))
       partial            = slope % at(solution)
       tangent(:, number) = partial % value(:, 1)

    end do numbers

    chain: do entry = 1, size(this % unknowns)

       slope   = field % partial(this % unknowns(entry))
       partial = slope % at(solution)
       unknown = solution % fields([this % unknown_names(entry)])

       columns: do number = 1, size(design)
          tangent(:, number) = tangent(:, number) + partial % value(:, 1) * unknown % jet(unknown % slot(1), :, 1 + number)
       end do columns
    end do chain

  end function airplane_tangent

  !===================================================================!
  ! Puts the points of a skin in the record of a page: the coordinates
  ! of the square, the points, and the two ends of a surface.
  !===================================================================!

  impure subroutine airplane_send_points(this, link, item, solution)

    class(airplane)     , intent(in)    :: this
    type(downlink)      , intent(inout) :: link
    type(geometry)      , intent(in)    :: item
    type(discrete_field), intent(in)    :: solution

    call this % send_field(link, 'u', this % omega % coordinate('x'), solution)
    call this % send_field(link, 'v', this % omega % coordinate('y'), solution)
    call this % send_field(link, 'x', item % position(1), solution)
    call this % send_field(link, 'y', item % position(2), solution)
    call this % send_field(link, 'z', item % position(3), solution)

    ends: if (item % is_surface) then

       call this % send_field(link, 'start_x', item % start(1), solution)
       call this % send_field(link, 'start_y', item % start(2), solution)
       call this % send_field(link, 'start_z', item % start(3), solution)
       call this % send_field(link, 'finish_x', item % finish(1), solution)
       call this % send_field(link, 'finish_y', item % finish(2), solution)
       call this % send_field(link, 'finish_z', item % finish(3), solution)

    end if ends

  end subroutine airplane_send_points

  !===================================================================!
  ! Puts the values of a field at the points of the first instant in the
  ! record of a page.
  !===================================================================!

  impure subroutine airplane_send_field(this, link, name, field, solution)

    class(airplane)       , intent(in)    :: this
    type(downlink)        , intent(inout) :: link
    character(len=*)      , intent(in)    :: name
    type(continuous_field), intent(in)    :: field
    type(discrete_field)  , intent(in)    :: solution
    type(discrete_field)                  :: values

    values = field % at(solution)

    call link % put(name, values % value(:size(values % value, 1) / 2, 1))

  end subroutine airplane_send_field

  !===================================================================!
  ! Constructs the air around a wing or its inside, with a number of
  ! cells along the span.
  !===================================================================!

  impure subroutine block_construct(this, name, surface, num_cells)

    class(block)          , intent(inout) :: this
    character(len=*)      , intent(in)    :: name
    type(wing)            , intent(in)    :: surface
    integer               , intent(in)    :: num_cells
    type(surface_point)                   :: point
    type(section)                         :: middle
    type(continuous_field)                :: one
    type(continuous_field)                :: angle
    type(continuous_field)                :: latitude
    type(continuous_field)                :: distance
    type(continuous_field)                :: boundary_distance
    type(continuous_field)                :: fraction
    type(continuous_field)                :: boundary(3)
    type(continuous_field)                :: slopes(3, 3)
    integer                               :: entry

    this % name = name
    this % wing = surface

    if (allocated(this % wing % number)) deallocate(this % wing % number)

    this % omega = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region('box'), design = this % wing % design())

    call this % wing % connect(this % omega)

    one      = 1.0_dp + 0.0_dp * this % omega % coordinate('x')
    latitude = pi / 2.0_dp * this % omega % coordinate('y')
    distance = this % wing % number(4) * sin(latitude)

    kinds: if (name == 'air') then

       this % num_cells = [2 * num_cells, num_cells, num_cells]
       angle            = pi * (this % omega % coordinate('x') - 0.5_dp)
       point            = this % wing % point(angle, distance, one)
       this % position  = [point % axial, distance, point % lateral]

       ! The boundary: its half axes are 2.5 lengths of the body, 2.5
       ! spans and 2 spans
       boundary_distance = 2.5_dp * distance
       middle            = this % wing % section(boundary_distance)

       angle       = 2.0_dp * pi * this % omega % coordinate('x')
       boundary(1) = middle % front + middle % chord / 2.0_dp + 2.5_dp * this % wing % number(10) * cos(angle) * cos(latitude)
       boundary(2) = boundary_distance
       boundary(3) = middle % level - 2.0_dp * this % wing % number(4) * sin(angle) * cos(latitude)
       fraction    = (exp(4.0_dp * this % omega % coordinate('z')) - 1.0_dp) / (exp(4.0_dp) - 1.0_dp)

       layers: do entry = 1, 3
          this % position(entry) = (1.0_dp - fraction) * this % position(entry) + fraction * boundary(entry)
       end do layers

    else

       this % num_cells = [num_cells, num_cells, 4]
       angle            = pi / 2.0_dp * this % omega % coordinate('x')
       point            = this % wing % point(angle, distance, 2.0_dp * this % omega % coordinate('z') - 1.0_dp)
       this % position  = [point % axial, distance, point % lateral]

    end if kinds

    derivatives: do entry = 1, 3

       slopes(entry, 1) = this % position(entry) % partial(this % omega % coordinate('x'))
       slopes(entry, 2) = this % position(entry) % partial(this % omega % coordinate('y'))
       slopes(entry, 3) = this % position(entry) % partial(this % omega % coordinate('z'))

    end do derivatives

    this % determinant = slopes(1, 1) * (slopes(2, 2) * slopes(3, 3) - slopes(2, 3) * slopes(3, 2)) &
         &             - slopes(1, 2) * (slopes(2, 1) * slopes(3, 3) - slopes(2, 3) * slopes(3, 1)) &
         &             + slopes(1, 3) * (slopes(2, 1) * slopes(3, 2) - slopes(2, 2) * slopes(3, 1))

  end subroutine block_construct

  !===================================================================!
  ! The cells of the box between two corners.
  !===================================================================!

  impure function block_discretize(this, lower, upper, num_cells) result(omega_h)

    class(block)           , intent(in) :: this
    real(dp)               , intent(in) :: lower(3)
    real(dp)               , intent(in) :: upper(3)
    integer                , intent(in) :: num_cells(3)
    type(discrete_manifold)             :: omega_h

    omega_h = this % omega % discretize(time = points(2), scheme = chain([dirk(2), dirk(2)], from = [1, 2]), &
         &                              space = mesh(lower, upper, num_cells), design = expansion(order = 0), &
         &                              method = finite_volume(order = 2))

  end function block_discretize

  !===================================================================!
  ! Solves the laws that give a list of unknowns the values of fields,
  ! with the integral of the last of them over the box as objective.
  !===================================================================!

  impure subroutine block_solve(this, names, values, omega_h, solution)

    class(block)               , intent(inout) :: this
    character(len=*)           , intent(in)    :: names(:)
    type(continuous_field)     , intent(in)    :: values(:)
    type(discrete_manifold)    , intent(in)    :: omega_h
    type(discrete_field)       , intent(out)   :: solution
    type(continuous_lagrangian)                :: L
    type(discrete_lagrangian)                  :: Lh
    type(continuous_residual)                  :: value_laws
    type(continuous_residual)                  :: design_laws
    type(continuous_field)     , allocatable   :: laws(:)
    type(continuous_field)                     :: unknown
    type(parameter)            , allocatable   :: design(:)   ! the numbers
    integer                                    :: entry

    design = this % wing % design()

    allocate(laws(size(names)))

    unknowns: do entry = 1, size(names)

       unknown     = this % omega % unknown(trim(names(entry)))
       laws(entry) = unknown - values(entry)

    end do unknowns

    value_laws = continuous_residual(this % omega, laws)
    design_laws = continuous_residual(this % omega % design(), [(this % omega % coordinate(design(entry) % name) &
         &                                                     - design(entry) % value, entry = 1, size(design))])

    L = integral(unknown, over = this % omega) &
         & + value_laws % multiplier('lambda') * value_laws + design_laws % multiplier('kappa') * design_laws
    Lh = restriction(L, onto = omega_h)

    call Lh % minimize(solution, from = restriction(continuous_field(this % omega, [(0.0_dp, entry = 1, size(names))]), onto = omega_h))

  end subroutine block_solve

  !===================================================================!
  ! Sends the mesh to a page: its volume on both sides of the airplane,
  ! the derivatives of the volume by the numbers of the wing, its least
  ! cell, how many cells are folded, and its corners. The corners are
  ! the middles of the cells of a box that is half a cell larger.
  !===================================================================!

  impure subroutine block_send(this, link)

    class(block)        , intent(in)    :: this
    type(downlink)      , intent(inout) :: link
    type(block)                         :: volumes
    type(block)                         :: corners
    type(discrete_field)                :: solution
    type(discrete_field)                :: values
    type(discrete_field)                :: multipliers
    type(parameter)     , allocatable   :: design(:)   ! the numbers
    real(dp)                            :: half(3)
    integer                             :: entry

    volumes = this
    corners = this
    design  = this % wing % design()
    half    = 0.5_dp / this % num_cells

    call volumes % solve(['determinant'], [this % determinant], &
         &               this % discretize([0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], this % num_cells), solution)

    values      = solution % fields(['determinant'])
    multipliers = solution % fields(['kappa'])

    associate (cells => values % value(:product(this % num_cells), 1) / product(this % num_cells))

      call link % begin('block')
      call link % put('name', this % name)
      call link % put('around', this % num_cells(1))
      call link % put('along', this % num_cells(2))
      call link % put('layers', this % num_cells(3))
      call link % put('volume', 2.0_dp * sum(cells))
      call link % put('least_cell', minval(cells))
      call link % put('folded', count(cells <= 0.0_dp))
      call link % put('numbers', design % name)
      call link % put('derivatives', [(-2.0_dp * multipliers % value(1, entry), entry = 1, size(design))])

    end associate

    call corners % solve([character(len=8) :: 'corner_x', 'corner_y', 'corner_z'], this % position, &
         &               this % discretize(-half, 1.0_dp + half, this % num_cells + 1), solution)

    coordinates: do entry = 1, 3

       values = solution % fields([character(len=8) :: 'corner_' // achar(iachar('x') + entry - 1)])

       call link % put(achar(iachar('x') + entry - 1), values % value(:product(this % num_cells + 1), 1))

    end do coordinates

    call link % send()

  end subroutine block_send

end module airplane_geometry

module airplane_physics

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, points, control_points, region, parameter
  use operation_expansion     , only : expansion
  use operation_family        , only : chain, dirk
  use operation_finite_element, only : finite_element
  use operation_isogeometric  , only : isogeometric
  use operation_spline        , only : spline_patch
  use operation_elasticity    , only : elastic_body, elastic_beam, beam_section
  use operation_field         , only : continuous_field, discrete_field, integral, maximum, restriction, sin, cos, exp, sqrt, operator(+), &
       &                      operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian, only : continuous_residual, continuous_lagrangian, discrete_lagrangian, restriction, operator(+), &
       &                           operator(*)
  use telemetry_link   , only : command, downlink
  use airplane_geometry, only : airplane, lifting_surface, section

  implicit none

  private
  public :: flight, flight_condition, aerodynamics, strip_theory, lifting_line, structure, rigid_structure, beam_structure

  ! Half a turn
  real(dp), parameter :: pi = acos(-1.0_dp)

  ! The most laws that a flight has on the span
  integer, parameter :: MOST_LAWS = 120

  ! The six balances, and the unknown in whose row each one is
  character(len=16), parameter :: BALANCE_NAMES(6) = [character(len=16) :: 'force_x', 'force_y', 'force_z', 'moment_x', &
       & 'moment_y', 'moment_z']
  character(len=16), parameter :: BALANCE_UNKNOWNS(6) = [character(len=16) :: 'thrust', 'bank', 'angle_of_attack', 'aileron', &
       & 'elevator', 'rudder']

  !===================================================================!
  ! Type that models a vector field by its components along x, y and z.
  !===================================================================!

  type :: vector

     type(continuous_field) :: component(3)   ! along x, y and z

   contains

     procedure :: cross   => vector_cross
     procedure :: dot     => vector_dot
     procedure :: scale   => vector_scale
     procedure :: add     => vector_add
     procedure :: collect => vector_collect

  end type vector

  !===================================================================!
  ! Type that models the laws on a manifold: its unknowns, in their
  ! order, and for each a law and an estimate.
  !===================================================================!

  type :: law_list

     type(continuous_manifold)              :: omega                    ! the manifold of the laws
     integer                                :: num_laws         = 0     ! the laws in the list
     character(len=32)                      :: names(MOST_LAWS) = ' '   ! of the unknowns
     type(continuous_field)   , allocatable :: unknowns(:)              ! one for each law
     type(continuous_field)   , allocatable :: laws(:)                  ! each zero
     type(continuous_field)   , allocatable :: estimates(:)             ! of each unknown

   contains

     procedure :: construct => law_list_construct
     procedure :: declare   => law_list_declare
     procedure :: adopt     => law_list_adopt
     procedure :: set_law   => law_list_set_law
     procedure :: unknown   => law_list_unknown

  end type law_list

  !===================================================================!
  ! Type that models the condition of a flight: the air, the motion of
  ! the airplane, its masses and the material of its skin.
  !===================================================================!

  type :: flight_condition

     real(dp) :: speed            = 150.0_dp           ! of the airplane in the air, m/s
     real(dp) :: air_density      = 0.9_dp             ! kg/m^3
     real(dp) :: sideslip         = 0.0_dp             ! radians, the air moves toward starboard
     real(dp) :: load_factor      = 1.0_dp             ! the lift over the weight
     real(dp) :: thrust_shares(2) = [0.5_dp, 0.5_dp]   ! of the starboard and the port engine
     real(dp) :: friction         = 0.003_dp           ! the coefficient of the skin
     real(dp) :: payload_mass     = 45000.0_dp         ! and of all that is not skin or engine, kg
     real(dp) :: engine_mass      = 2500.0_dp          ! of each engine, kg
     real(dp) :: skin_density     = 2700.0_dp          ! kg/m^3
     real(dp) :: modulus          = 70.0e9_dp          ! of Young, Pa
     real(dp) :: poisson          = 0.33_dp            ! the ratio of Poisson
     real(dp) :: yield            = 350.0e6_dp         ! the yield stress, Pa
     real(dp) :: gravity          = 9.81_dp            ! m/s^2
     real(dp) :: stress_factor    = 3.75_dp            ! the yield stress over the most stress
     real(dp) :: least_stability  = 0.05_dp            ! the least margin of the stability of the pitch
     real(dp) :: most_lift        = 0.6_dp             ! the most lift coefficient of the wing
     real(dp) :: most_span        = 1.06_dp            ! the most span of the wing over that at the start
     real(dp) :: least_skin       = 2.0_dp             ! the least thickness of the skin, mm
     real(dp) :: least_depth      = 0.5_dp             ! the least depth of a joint in its host, over that at the start

  end type flight_condition

  !===================================================================!
  ! Type that models one side of a lifting surface as a line along its
  ! span: the points at a quarter of its chord. fraction is the distance
  ! along the span over the span, the coordinate of the manifold.
  !===================================================================!

  type :: strip

     character(len=:)      , allocatable :: name                ! the surface and the side
     real(dp)                            :: side     = 1.0_dp   ! one to starboard, minus one to port
     integer                             :: opposite = 0        ! the strip of the other side, or itself behind its mirror
     type(continuous_field)              :: fraction            ! of the span, from the middle to the tip
     type(continuous_field)              :: distance            ! along the span
     type(continuous_field)              :: span                ! of this side
     type(vector)                        :: place               ! of the points
     type(vector)                        :: tangent             ! of the line by the distance, so that the lift is along normal
     type(vector)                        :: normal              ! of length one
     type(continuous_field)              :: chord               ! of the section
     type(continuous_field)              :: thickness           ! the height scale of the section, its chord times its thickness
     type(continuous_field)              :: cosine              ! of the sweep of the line
     type(continuous_field)              :: axis_ends(4)        ! x, then z, of the first and the last point at 3/8 of the chord
     type(continuous_field)              :: elevator_share      ! of the angle of the elevator that turns the section
     type(continuous_field)              :: aileron_share       ! of the angle of the ailerons
     type(continuous_field)              :: rudder_share        ! of the angle of the rudder

   contains

     procedure :: construct => strip_construct

  end type strip

  !===================================================================!
  ! Type that models the aerodynamics of the lifting surfaces. Its
  ! unknown is the circulation of each section over the speed, G. With u
  ! the direction of the air, n the normal of the section, c its chord,
  ! w the downwash over the speed, and a the angles of the control and
  ! of the structure, the law of each section is that of a thin airfoil:
  !
  !      G = pi c cos(sweep) (u . n - w + a).
  !
  ! The force on a length of the line with the tangent t, over the
  ! air density times the square of the speed, is that of Kutta and
  ! Joukowski:
  !
  !      f = G (u - w n) x t.
  !
  ! The part with w is the drag that comes with lift. An aerodynamics
  ! differs from another in the law of the downwash alone.
  !===================================================================!

  type, abstract :: aerodynamics

     type(strip)           , allocatable :: strips(:)        ! the lines of the surfaces
     type(vector)                        :: flow             ! the direction of the air
     type(continuous_field), allocatable :: circulation(:)   ! of each strip, over the speed
     type(continuous_field), allocatable :: downwash(:)      ! of each strip, over the speed

   contains

     procedure                               :: construct => aerodynamics_construct
     procedure                               :: set_laws  => aerodynamics_set_laws
     procedure                               :: force     => aerodynamics_force
     procedure(declare_interface) , deferred :: declare_downwash
     procedure(downwash_interface), deferred :: set_downwash_laws

  end type aerodynamics

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the unknowns that the law of the downwash needs.
     !----------------------------------------------------------------!

     impure subroutine declare_interface(this, laws, prefix)

       import :: aerodynamics, law_list

       class(aerodynamics), intent(inout) :: this
       class(law_list)    , intent(inout) :: laws
       character(len=*)   , intent(in)    :: prefix

     end subroutine declare_interface

     !----------------------------------------------------------------!
     ! Interface for the laws of the downwash.
     !----------------------------------------------------------------!

     impure subroutine downwash_interface(this, laws, prefix)

       import :: aerodynamics, law_list

       class(aerodynamics), intent(in)    :: this
       class(law_list)    , intent(inout) :: laws
       character(len=*)   , intent(in)    :: prefix

     end subroutine downwash_interface

  end interface

  !===================================================================!
  ! Type that models strip theory: each section has the downwash of an
  ! elliptic lift of its own size. With b the span of one side and S its
  ! plan area:
  !
  !      w = G S / (pi b^2 c).
  !
  ! No section acts on another, and the wing does not act on the tail.
  !===================================================================!

  type, extends(aerodynamics) :: strip_theory
   contains

     procedure :: declare_downwash  => strip_theory_declare_downwash
     procedure :: set_downwash_laws => strip_theory_set_downwash_laws

  end type strip_theory

  !===================================================================!
  ! Type that models the lifting line of Prandtl. With cos(q) the
  ! distance along the whole span over b, the circulation and the
  ! downwash are:
  !
  !      G = sum of G_m sin(m q)
  !      w = sum of m G_m sin(m q) / (4 b sin(q)).
  !
  ! Each G_m is the integral of G against its sine. The two sides of
  ! a surface act on each other. A fin has its mirror behind its root.
  ! The tail is in the wake of the wing, where the downwash is twice
  ! that at the wing.
  !===================================================================!

  type, extends(aerodynamics) :: lifting_line

     integer                             :: num_modes = 8   ! the sines of each series
     type(continuous_field), allocatable :: modes(:, :)     ! G_m, one column for each strip

   contains

     procedure :: declare_downwash  => lifting_line_declare_downwash
     procedure :: set_downwash_laws => lifting_line_set_downwash_laws
     procedure :: series            => lifting_line_series
     procedure :: polynomial        => lifting_line_polynomial

  end type lifting_line

  !===================================================================!
  ! Type that models the structure of the two sides of the wing: what
  ! its deformation adds to the angle of each section, and the fields
  ! that a flight reads from it. Those that a structure does not have
  ! stay unallocated.
  !===================================================================!

  type, abstract :: structure

     integer                             :: element_degree = 1   ! of the finite elements, by the derivatives that its laws read
     type(continuous_field), allocatable :: clamps(:)            ! each zero in the middle of the airplane
     type(continuous_field), allocatable :: ratios(:)            ! of each side, the square of the stress over that of the yield stress
     type(continuous_field), allocatable :: deflections(:)       ! of each side
     type(continuous_field), allocatable :: twists(:)            ! of each side

   contains

     procedure(structure_construct_interface), deferred :: construct
     procedure(structure_laws_interface)     , deferred :: set_laws
     procedure(structure_angle_interface)    , deferred :: angle

  end type structure

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the unknowns of the structure of the strips, whose
     ! skin has a thickness.
     !----------------------------------------------------------------!

     impure subroutine structure_construct_interface(this, laws, strips, condition, skin_thickness)

       import :: structure, law_list, strip, flight_condition, continuous_field

       class(structure)       , intent(inout) :: this
       class(law_list)        , intent(inout) :: laws
       type(strip)            , intent(in)    :: strips(:)
       class(flight_condition), intent(in)    :: condition
       type(continuous_field) , intent(in)    :: skin_thickness

     end subroutine structure_construct_interface

     !----------------------------------------------------------------!
     ! Interface for the laws of the structure of a strip under a force
     ! on its line, by its distance along the span.
     !----------------------------------------------------------------!

     impure subroutine structure_laws_interface(this, laws, strips, entry, force, weight)

       import :: structure, law_list, strip, vector

       class(structure), intent(in)    :: this
       class(law_list) , intent(inout) :: laws
       type(strip)     , intent(in)    :: strips(:)
       integer         , intent(in)    :: entry
       class(vector)   , intent(in)    :: force
       class(vector)   , intent(in)    :: weight

     end subroutine structure_laws_interface

     !----------------------------------------------------------------!
     ! Interface for the angle that the deformation adds to a section.
     !----------------------------------------------------------------!

     impure function structure_angle_interface(this, strips, entry) result(angle)

       import :: structure, strip, continuous_field

       class(structure)      , intent(in) :: this
       type(strip)           , intent(in) :: strips(:)
       integer               , intent(in) :: entry
       type(continuous_field)             :: angle

     end function structure_angle_interface

  end interface

  !===================================================================!
  ! Type that models a structure that does not deform. It has no
  ! unknown.
  !===================================================================!

  type, extends(structure) :: rigid_structure
   contains

     procedure :: construct => rigid_structure_construct
     procedure :: set_laws  => rigid_structure_set_laws
     procedure :: angle     => rigid_structure_angle

  end type rigid_structure

  !===================================================================!
  ! Type that models each side of the wing as a beam of its own skin,
  ! clamped in the middle of the airplane. Its energy is elastic_beam of
  ! the library, and its laws are the stationarity of that energy less
  ! the work of the air and of the weight of the skin. Its axis is the
  ! straight line of the length l that joins the centres of the enclosed
  ! area, at 3/8 of the chord, of the first and the last section.
  !
  ! The skin has the thickness s. A section has the chord
  ! C = c cos(sweep) across the axis and the height scale H, so that its
  ! half height is H (x/c)^(1/2) (1 - x/c)^(3/2). For a thin section:
  !
  !      about the chord       E s C H^2 / 10
  !      about the thickness   E s C^3 / 6
  !      torsion               shear modulus times pi^2 s C H^2 / 32
  !      along the axis        E 2 s C.
  !===================================================================!

  type, extends(structure) :: beam_structure

     type(elastic_body)    , allocatable :: beams(:)      ! one for each side
     type(beam_section)    , allocatable :: sections(:)   ! theirs, by the fraction of the span
     type(vector)          , allocatable :: axes(:)       ! the direction of each beam
     type(continuous_field), allocatable :: starts(:)     ! x of each axis in the middle
     type(continuous_field), allocatable :: lengths(:)    ! of the axes
     type(flight_condition)              :: condition     ! of the flight

   contains

     procedure :: construct => beam_structure_construct
     procedure :: set_laws  => beam_structure_set_laws
     procedure :: angle     => beam_structure_angle

  end type beam_structure

  !===================================================================!
  ! Type that models a flight of an airplane: its aerodynamics and its
  ! structure, on the span of its surfaces, and the balance of the three
  ! forces and the three moments. The condition is a steady turn or a
  ! straight flight with a sideslip b. With a the angle of attack, the
  ! direction of the air is:
  !
  !      u = (cos(a) cos(b), sin(b), sin(a) cos(b)).
  !
  ! x is backward, y to starboard and z up. The weight times the load
  ! factor is perpendicular to u, and turned about it by the bank. All
  ! forces are over the air density times the square of the speed.
  !===================================================================!

  type :: flight

     type(flight_condition)              :: condition                         ! the air, the motion and the masses
     type(airplane)                      :: shape                             ! its skin, on the square
     type(airplane)                      :: line                              ! its numbers, on the span
     type(law_list)                      :: laws                              ! on the span
     class(aerodynamics)   , allocatable :: air                               ! the model of the air
     class(aerodynamics)   , allocatable :: air_slope                         ! the derivative of air by the angle of attack
     class(structure)      , allocatable :: wing                              ! the model of the wing
     type(parameter)       , allocatable :: bounds(:)                         ! with free numbers, the numbers at the start
     real(dp)                            :: least_volume = 0.0_dp             ! of a blended wing body with free numbers
     type(continuous_field)              :: skin(3)                           ! its area, and its area times x and z
     type(continuous_field)              :: mass                              ! of the airplane
     type(continuous_field)              :: mass_place(3)                     ! the mass times its place
     type(continuous_field)              :: slopes(3)                         ! by the angle of attack, of the force along x and z and the moment about y
     type(continuous_field)              :: plan_area                         ! of the wing
     type(continuous_field)              :: thrust                            ! of both engines
     character(len=16)                   :: method       = 'finite_element'   ! of the functions along the span
     integer                             :: degree       = 3                  ! of the splines
     integer                             :: num_points   = 9                  ! along the span

   contains

     procedure, nopass  :: declare           => flight_declare
     procedure          :: construct         => flight_construct
     procedure          :: connect           => flight_connect
     procedure          :: lagrangian        => flight_lagrangian
     procedure          :: drag              => flight_drag
     procedure          :: minimize          => flight_minimize
     procedure          :: value             => flight_value
     procedure          :: values            => flight_values
     procedure          :: send              => flight_send
     procedure          :: send_constraints  => flight_send_constraints
     procedure          :: send_derivatives  => flight_send_derivatives
     procedure          :: free              => flight_free
     procedure          :: constraints       => flight_constraints
     procedure          :: shape_constraints => flight_shape_constraints
     procedure          :: stability_margin  => flight_stability_margin
     procedure, private :: add_skin_laws     => flight_add_skin_laws
     procedure, private :: add_strips        => flight_add_strips
     procedure, private :: set_balances      => flight_set_balances
     procedure, private :: set_slopes        => flight_set_slopes

  end type flight

contains

  !===================================================================!
  ! The cross product of two vectors.
  !===================================================================!

  impure function vector_cross(this, other) result(product)

    class(vector), intent(in) :: this
    class(vector), intent(in) :: other
    type(vector)              :: product

    associate (a => this % component, b => other % component)

      product % component(1) = a(2) * b(3) - a(3) * b(2)
      product % component(2) = a(3) * b(1) - a(1) * b(3)
      product % component(3) = a(1) * b(2) - a(2) * b(1)

    end associate

  end function vector_cross

  !===================================================================!
  ! The scalar product of two vectors.
  !===================================================================!

  impure function vector_dot(this, other) result(product)

    class(vector)         , intent(in) :: this
    class(vector)         , intent(in) :: other
    type(continuous_field)             :: product

    associate (a => this % component, b => other % component)
      product = a(1) * b(1) + a(2) * b(2) + a(3) * b(3)
    end associate

  end function vector_dot

  !===================================================================!
  ! A vector times a field.
  !===================================================================!

  impure function vector_scale(this, factor) result(product)

    class(vector)         , intent(in) :: this
    type(continuous_field), intent(in) :: factor
    type(vector)                       :: product
    integer                            :: direction

    axes: do direction = 1, 3
       product % component(direction) = factor * this % component(direction)
    end do axes

  end function vector_scale

  !===================================================================!
  ! The sum of two vectors.
  !===================================================================!

  impure function vector_add(this, other) result(total)

    class(vector), intent(in) :: this
    class(vector), intent(in) :: other
    type(vector)              :: total
    integer                   :: direction

    axes: do direction = 1, 3
       total % component(direction) = this % component(direction) + other % component(direction)
    end do axes

  end function vector_add

  !===================================================================!
  ! Adds a vector to this one.
  !===================================================================!

  impure subroutine vector_collect(this, other)

    class(vector), intent(inout) :: this
    class(vector), intent(in)    :: other
    type(vector)                 :: total

    total            = this % add(other)
    this % component = total % component

  end subroutine vector_collect

  !===================================================================!
  ! Gives the list its manifold, and no law.
  !===================================================================!

  impure subroutine law_list_construct(this, omega)

    class(law_list)          , intent(inout) :: this
    type(continuous_manifold), intent(in)    :: omega

    this % omega = omega
    allocate(this % unknowns(MOST_LAWS), this % laws(MOST_LAWS), this % estimates(MOST_LAWS))

  end subroutine law_list_construct

  !===================================================================!
  ! Declares an unknown: a function of the span, or one value.
  !===================================================================!

  impure subroutine law_list_declare(this, name, estimate, is_value)

    class(law_list)       , intent(inout) :: this
    character(len=*)      , intent(in)    :: name
    real(dp)              , intent(in)    :: estimate
    logical               , intent(in)    :: is_value
    type(continuous_field)                :: unknown
    type(continuous_field)                :: unknowns(1)
    character(len=32)                     :: names(1)

    kinds: if (is_value) then
       unknown = this % omega % unknown(name, [this % omega % coordinate('t')])
    else
       unknown = this % omega % unknown(name)
    end if kinds

    unknowns(1) = unknown
    names(1)    = name

    call this % adopt(names, unknowns, [estimate])

  end subroutine law_list_declare

  !===================================================================!
  ! Takes unknowns that are declared on the manifold into the list.
  !===================================================================!

  impure subroutine law_list_adopt(this, names, unknowns, estimates)

    class(law_list)       , intent(inout) :: this
    character(len=*)      , intent(in)    :: names(:)
    type(continuous_field), intent(in)    :: unknowns(:)
    real(dp)              , intent(in)    :: estimates(:)
    integer                               :: entry

    entries: do entry = 1, size(names)

       if (this % num_laws == MOST_LAWS) error stop 'law_list_adopt: too many laws'

       this % num_laws                   = this % num_laws + 1
       this % names(this % num_laws)     = names(entry)
       this % unknowns(this % num_laws)  = unknowns(entry)
       this % laws(this % num_laws)      = continuous_field(this % omega, [0.0_dp])
       this % estimates(this % num_laws) = estimates(entry) + 0.0_dp * this % omega % coordinate('x')

    end do entries

  end subroutine law_list_adopt

  !===================================================================!
  ! Sets the law in the row of an unknown.
  !===================================================================!

  impure subroutine law_list_set_law(this, name, law)

    class(law_list)       , intent(inout) :: this
    character(len=*)      , intent(in)    :: name
    type(continuous_field), intent(in)    :: law
    integer                               :: entry

    entry = findloc(this % names == name, .true., dim = 1)

    if (entry == 0) error stop 'law_list_set_law: no unknown has that name'

    this % laws(entry) = law

  end subroutine law_list_set_law

  !===================================================================!
  ! The unknown of a name.
  !===================================================================!

  impure function law_list_unknown(this, name) result(unknown)

    class(law_list)       , intent(in) :: this
    character(len=*)      , intent(in) :: name
    type(continuous_field)             :: unknown
    integer                            :: entry

    entry = findloc(this % names == name, .true., dim = 1)

    if (entry == 0) error stop 'law_list_unknown: no unknown has that name'

    unknown = this % unknowns(entry)

  end function law_list_unknown

  !===================================================================!
  ! The line of one side of a surface. fraction is the coordinate of the
  ! manifold. The angle of an aileron grows from the middle to the tip
  ! as fraction^2 (3 - 2 fraction). A section turns by half
  ! the angle of a flap at its trailing edge; the tail turns whole.
  !===================================================================!

  impure subroutine strip_construct(this, surface, side, fraction, has_tail)

    class(strip)          , intent(inout) :: this
    class(lifting_surface), intent(in)    :: surface
    real(dp)              , intent(in)    :: side
    type(continuous_field), intent(in)    :: fraction
    logical               , intent(in)    :: has_tail
    type(section)                         :: cross_section
    type(continuous_field)                :: axial_slope
    type(continuous_field)                :: across
    type(continuous_field)                :: zero
    type(continuous_field)                :: flap

    this % name     = surface % name // merge('_starboard', '_port     ', side > 0.0_dp)
    this % name     = trim(this % name)
    this % side     = side
    this % fraction = fraction
    this % span     = surface % number(4)
    this % distance = this % span * fraction

    zero                = 0.0_dp * fraction
    cross_section       = surface % section(zero)
    this % axis_ends(1) = cross_section % front + 0.375_dp * cross_section % chord
    this % axis_ends(3) = cross_section % level
    cross_section       = surface % section(this % span + zero)
    this % axis_ends(2) = cross_section % front + 0.375_dp * cross_section % chord
    this % axis_ends(4) = cross_section % level

    cross_section = surface % section(this % distance)
    axial_slope   = cross_section % front_slope + 0.25_dp * cross_section % chord_slope
    across        = sqrt(1.0_dp + cross_section % level_slope ** 2)

    this % chord     = cross_section % chord
    this % thickness = cross_section % chord * cross_section % thickness
    this % cosine    = across / sqrt(axial_slope ** 2 + across ** 2)

    this % place % component(1) = cross_section % front + 0.25_dp * cross_section % chord

    planes: if (surface % direction == 'z') then

       ! A fin: a positive lift is toward starboard
       this % place % component(2)   = side * cross_section % level
       this % place % component(3)   = surface % number(2) + this % distance
       this % tangent % component(1) = (-1.0_dp) * axial_slope
       this % tangent % component(2) = (-side) * cross_section % level_slope
       this % tangent % component(3) = zero - 1.0_dp
       this % normal % component(1)  = zero
       this % normal % component(2)  = 1.0_dp / across
       this % normal % component(3)  = (-side) * cross_section % level_slope / across

    else

       ! A wing or a tail: a positive lift is up
       this % place % component(2)   = side * (surface % number(2) + this % distance)
       this % place % component(3)   = cross_section % level
       this % tangent % component(1) = side * axial_slope
       this % tangent % component(2) = zero + 1.0_dp
       this % tangent % component(3) = side * cross_section % level_slope
       this % normal % component(1)  = zero
       this % normal % component(2)  = (-side) * cross_section % level_slope / across
       this % normal % component(3)  = 1.0_dp / across

    end if planes

    ! The controls
    flap = 0.5_dp * fraction ** 2 * (3.0_dp - 2.0_dp * fraction)

    this % elevator_share = zero
    this % aileron_share  = zero
    this % rudder_share   = zero

    controls: select case (surface % name)
    case ('wing')

       this % aileron_share = side * flap

       if (.not. has_tail) this % elevator_share = flap

    case ('tail')
       this % elevator_share = zero + 1.0_dp
    case ('fin')
       this % rudder_share = zero + 0.5_dp
    end select controls

  end subroutine strip_construct

  !===================================================================!
  ! Declares the circulation and the downwash of each strip, in air that
  ! moves along flow.
  !===================================================================!

  impure subroutine aerodynamics_construct(this, laws, strips, flow, prefix)

    class(aerodynamics), intent(inout) :: this
    class(law_list)    , intent(inout) :: laws
    type(strip)        , intent(in)    :: strips(:)
    class(vector)      , intent(in)    :: flow
    character(len=*)   , intent(in)    :: prefix   ! of the names of the unknowns
    integer                            :: entry

    this % strips = strips
    this % flow   = flow
    allocate(this % circulation(size(strips)), this % downwash(size(strips)))

    lines: do entry = 1, size(strips)

       call laws % declare(prefix // strips(entry) % name // '_circulation', 1.0_dp, .false.)
       call laws % declare(prefix // strips(entry) % name // '_downwash', 0.01_dp, .false.)

       this % circulation(entry) = laws % unknown(prefix // strips(entry) % name // '_circulation')
       this % downwash(entry)    = laws % unknown(prefix // strips(entry) % name // '_downwash')

    end do lines

    call this % declare_downwash(laws, prefix)

  end subroutine aerodynamics_construct

  !===================================================================!
  ! Sets the laws of the circulation, with the angle that the controls
  ! and the structure add to each strip, and those of the downwash.
  !===================================================================!

  impure subroutine aerodynamics_set_laws(this, laws, angles, prefix)

    class(aerodynamics)   , intent(in)    :: this
    class(law_list)       , intent(inout) :: laws
    type(continuous_field), intent(in)    :: angles(:)
    character(len=*)      , intent(in)    :: prefix
    integer                               :: entry

    lines: do entry = 1, size(this % strips)

       associate (item => this % strips(entry))

         call laws % set_law(prefix // item % name // '_circulation', &
              &              this % circulation(entry) - pi * item % chord * item % cosine &
              &              * (this % flow % dot(item % normal) - this % downwash(entry) + angles(entry)))

       end associate

    end do lines

    call this % set_downwash_laws(laws, prefix)

  end subroutine aerodynamics_set_laws

  !===================================================================!
  ! The force on a strip, by the distance along its span.
  !===================================================================!

  impure function aerodynamics_force(this, entry) result(force)

    class(aerodynamics), intent(in) :: this
    integer            , intent(in) :: entry
    type(vector)                    :: force
    type(vector)                    :: air
    type(vector)                    :: wash
    type(vector)                    :: unit_force
    associate (item => this % strips(entry))

      wash       = item % normal % scale((-1.0_dp) * this % downwash(entry))
      air        = wash % add(this % flow)
      unit_force = air % cross(item % tangent)
      force      = unit_force % scale(this % circulation(entry))

    end associate

  end function aerodynamics_force

  !===================================================================!
  ! Declares the plan area of each strip.
  !===================================================================!

  impure subroutine strip_theory_declare_downwash(this, laws, prefix)

    class(strip_theory), intent(inout) :: this
    class(law_list)    , intent(inout) :: laws
    character(len=*)   , intent(in)    :: prefix
    integer                            :: entry

    lines: do entry = 1, size(this % strips)
       call laws % declare(prefix // this % strips(entry) % name // '_area', 50.0_dp, .true.)
    end do lines

  end subroutine strip_theory_declare_downwash

  !===================================================================!
  ! Sets the laws of the downwash of strip theory.
  !===================================================================!

  impure subroutine strip_theory_set_downwash_laws(this, laws, prefix)

    class(strip_theory)   , intent(in)    :: this
    class(law_list)       , intent(inout) :: laws
    character(len=*)      , intent(in)    :: prefix
    type(continuous_field)                :: plan_area
    integer                               :: entry

    lines: do entry = 1, size(this % strips)

       associate (item => this % strips(entry))

         plan_area = laws % unknown(prefix // item % name // '_area')

         call laws % set_law(prefix // item % name // '_area', &
              &              plan_area - integral(item % chord * item % span, over = laws % omega % space()))
         call laws % set_law(prefix // item % name // '_downwash', &
              &              this % downwash(entry) - this % circulation(entry) * plan_area / (pi * item % span ** 2 * item % chord))

       end associate

    end do lines

  end subroutine strip_theory_set_downwash_laws

  !===================================================================!
  ! Declares the modes of the circulation. The strips of the two sides
  ! share theirs, and a strip behind its mirror has the odd modes alone.
  !===================================================================!

  impure subroutine lifting_line_declare_downwash(this, laws, prefix)

    class(lifting_line), intent(inout) :: this
    class(law_list)    , intent(inout) :: laws
    character(len=*)   , intent(in)    :: prefix
    character(len=32)                  :: name
    integer                            :: entry
    integer                            :: mode

    allocate(this % modes(this % num_modes, size(this % strips)))

    lines: do entry = 1, size(this % strips)
       modes: do mode = 1, this % num_modes

          associate (opposite => this % strips(entry) % opposite)

            if (opposite == entry .and. mod(mode, 2) == 0) cycle modes

            sides: if (opposite >= entry) then

               write(name, '(3a,i0)') prefix, this % strips(entry) % name, '_mode_', mode

               call laws % declare(trim(name), merge(1.0_dp, 0.0_dp, mode == 1), .true.)

               this % modes(mode, entry) = laws % unknown(trim(name))

            else
               this % modes(mode, entry) = this % modes(mode, opposite)
            end if sides

          end associate

       end do modes
    end do lines

  end subroutine lifting_line_declare_downwash

  !===================================================================!
  ! The function sin(m q) / sin(q), a polynomial of cos(q): the one of
  ! Chebyshev, of the second kind.
  !===================================================================!

  impure function lifting_line_polynomial(this, mode, cosine) result(polynomial)

    class(lifting_line)   , intent(in) :: this
    integer               , intent(in) :: mode
    type(continuous_field), intent(in) :: cosine
    type(continuous_field)             :: polynomial
    real(dp)                           :: coefficients(0:this % num_modes, 0:this % num_modes)
    type(continuous_field)             :: partial_sum
    integer                            :: degree

    coefficients       = 0.0_dp
    coefficients(0, 1) = 1.0_dp

    ! One column for each mode
    recurrence: do degree = 2, mode

       coefficients(1:, degree) = 2.0_dp * coefficients(:this % num_modes - 1, degree - 1)
       coefficients(:, degree)  = coefficients(:, degree) - coefficients(:, degree - 2)

    end do recurrence

    polynomial = coefficients(mode - 1, mode) + 0.0_dp * cosine

    horner: do degree = mode - 2, 0, -1

       partial_sum = polynomial * cosine + coefficients(degree, mode)
       polynomial  = partial_sum

    end do horner

  end function lifting_line_polynomial

  !===================================================================!
  ! The downwash that the modes of a strip give at a place on its line.
  !===================================================================!

  impure function lifting_line_series(this, entry, fraction) result(downwash)

    class(lifting_line)   , intent(in) :: this
    integer               , intent(in) :: entry
    type(continuous_field), intent(in) :: fraction   ! of the span
    type(continuous_field)             :: downwash
    integer                            :: mode
    type(continuous_field)             :: partial_sum

    downwash = 0.0_dp * fraction

    associate (item => this % strips(entry))

      modes: do mode = 1, this % num_modes

         if (item % opposite == entry .and. mod(mode, 2) == 0) cycle modes

         partial_sum = downwash + (0.25_dp * mode * item % side ** (mode - 1)) * this % modes(mode, entry) &
              &   * this % polynomial(mode, fraction) / item % span
         downwash = partial_sum

      end do modes

    end associate

  end function lifting_line_series

  !===================================================================!
  ! Sets the laws of the modes and of the downwash of the lifting line.
  !===================================================================!

  impure subroutine lifting_line_set_downwash_laws(this, laws, prefix)

    class(lifting_line)   , intent(in)    :: this
    class(law_list)       , intent(inout) :: laws
    character(len=*)      , intent(in)    :: prefix
    type(continuous_field)                :: total
    type(continuous_field)                :: downwash
    character(len=32)                     :: name
    type(continuous_field)                :: own
    integer                               :: entry
    integer                               :: mode
    integer                               :: source

    lines: do entry = 1, size(this % strips)

       associate (item => this % strips(entry))

         modes: do mode = 1, this % num_modes

            if (item % opposite < entry) exit modes
            if (item % opposite == entry .and. mod(mode, 2) == 0) cycle modes

            ! The strip that opposes, on the other side or behind the
            ! mirror
            total = this % circulation(entry) + merge(1.0_dp, (-1.0_dp) ** (mode - 1), item % opposite == entry) &
                 &                              * this % circulation(item % opposite)

            write(name, '(3a,i0)') prefix, item % name, '_mode_', mode

            call laws % set_law(trim(name), this % modes(mode, entry) &
                 &              - integral((2.0_dp / pi) * total * this % polynomial(mode, item % fraction), over = laws % omega % space()))

         end do modes

         own      = this % series(entry, item % fraction)
         downwash = own

         ! The wake of the wing at the tail
         wake: if (index(item % name, 'tail') == 1) then

            source = findloc([(this % strips(mode) % name(:4) == 'wing' .and. this % strips(mode) % side == item % side, &
                 &             mode = 1, size(this % strips))], .true., dim = 1)
            downwash = own + 2.0_dp * this % series(source, item % distance / this % strips(source) % span)

         end if wake

         call laws % set_law(prefix // item % name // '_downwash', this % downwash(entry) - downwash)

       end associate

    end do lines

  end subroutine lifting_line_set_downwash_laws

  !===================================================================!
  ! A rigid structure declares nothing.
  !===================================================================!

  impure subroutine rigid_structure_construct(this, laws, strips, condition, skin_thickness)

    class(rigid_structure) , intent(inout) :: this
    class(law_list)        , intent(inout) :: laws
    type(strip)            , intent(in)    :: strips(:)
    class(flight_condition), intent(in)    :: condition
    type(continuous_field) , intent(in)    :: skin_thickness

  end subroutine rigid_structure_construct

  !===================================================================!
  ! A rigid structure has no law.
  !===================================================================!

  impure subroutine rigid_structure_set_laws(this, laws, strips, entry, force, weight)

    class(rigid_structure), intent(in)    :: this
    class(law_list)       , intent(inout) :: laws
    type(strip)           , intent(in)    :: strips(:)
    integer               , intent(in)    :: entry
    class(vector)         , intent(in)    :: force
    class(vector)         , intent(in)    :: weight

  end subroutine rigid_structure_set_laws

  !===================================================================!
  ! A rigid structure adds no angle.
  !===================================================================!

  impure function rigid_structure_angle(this, strips, entry) result(angle)

    class(rigid_structure), intent(in) :: this
    type(strip)           , intent(in) :: strips(:)
    integer               , intent(in) :: entry
    type(continuous_field)             :: angle

    angle = 0.0_dp * strips(entry) % fraction

  end function rigid_structure_angle

  !===================================================================!
  ! The two beams, on the first two strips, those of the wing. The
  ! library states a beam by the derivatives along its axis. Here they
  ! are by the fraction of the span, the distance along the axis over
  ! its length l. With the displacement along the axis times l as the
  ! unknown, the energy is the same when each stiffness is divided by
  ! l^3, and the torsional one by l. All are over the air density times
  ! the square of the speed.
  !===================================================================!

  impure subroutine beam_structure_construct(this, laws, strips, condition, skin_thickness)

    class(beam_structure)  , intent(inout) :: this
    class(law_list)        , intent(inout) :: laws
    type(strip)            , intent(in)    :: strips(:)
    class(flight_condition), intent(in)    :: condition
    type(continuous_field) , intent(in)    :: skin_thickness
    type(continuous_field)                 :: normal_chord
    type(continuous_field)                 :: length
    type(continuous_field)                 :: stiffness
    type(continuous_field)                 :: zero
    character(len=32)                      :: names(4)
    integer                                :: entry

    this % condition      = condition
    this % element_degree = 3
    allocate(this % beams(2), this % sections(2), this % axes(2), this % starts(2), this % lengths(2), this % ratios(2), this % deflections(2), this % twists(2))

    sides: do entry = 1, 2

       associate (item => strips(entry), beam => this % sections(entry))

         ! The axis, from the first section to the last
         zero                              = 0.0_dp * item % fraction
         this % starts(entry)              = item % axis_ends(1)
         this % axes(entry) % component(1) = item % axis_ends(2) - item % axis_ends(1)
         this % axes(entry) % component(2) = item % side * item % span
         this % axes(entry) % component(3) = item % axis_ends(4) - item % axis_ends(3)

         length                = sqrt(this % axes(entry) % dot(this % axes(entry)))
         this % lengths(entry) = length
         this % axes(entry)    = this % axes(entry) % scale(1.0_dp / length)

         ! The section
         normal_chord = item % chord * item % span / length
         stiffness    = condition % modulus / (condition % air_density * condition % speed ** 2) * skin_thickness * normal_chord

         beam % axial    = 2.0_dp * stiffness / length ** 3
         beam % flap     = 0.1_dp * stiffness * item % thickness ** 2 / length ** 3
         beam % lag      = stiffness * normal_chord ** 2 / (6.0_dp * length ** 3)
         beam % torsion  = (pi ** 2 / (64.0_dp * (1.0_dp + condition % poisson))) * stiffness * item % thickness ** 2 / length
         beam % trapeze  = beam % flap + beam % lag
         beam % mass     = zero
         beam % polar    = zero
         beam % flapwise = zero
         beam % edgewise = zero
         beam % offset   = zero
         beam % angle    = zero
         beam % pretwist = zero

         this % beams(entry) = elastic_beam(laws % omega, item % name // '_beam', item % fraction, beam)

         names = item % name // ['_beam_u  ', '_beam_v  ', '_beam_w  ', '_beam_phi']

         call laws % adopt(names, this % beams(entry) % unknowns, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
         call laws % declare(item % name // '_stress', 0.01_dp, .false.)

         this % ratios(entry)      = laws % unknown(item % name // '_stress')
         this % deflections(entry) = this % beams(entry) % w
         this % twists(entry)      = this % beams(entry) % phi

       end associate

    end do sides

    this % clamps = [this % beams(1) % clamp, this % beams(2) % clamp]

  end subroutine beam_structure_construct

  !===================================================================!
  ! Sets the laws of a beam: the stationarity of its energy less the
  ! work of the air, at a quarter of the chord, and of the weight of the
  ! skin, at the axis. force and weight are by the distance along the
  ! span. The axes of the beam are along it, forward and up.
  !===================================================================!

  impure subroutine beam_structure_set_laws(this, laws, strips, entry, force, weight)

    class(beam_structure) , intent(in)    :: this
    class(law_list)       , intent(inout) :: laws
    type(strip)           , intent(in)    :: strips(:)
    integer               , intent(in)    :: entry
    class(vector)         , intent(in)    :: force
    class(vector)         , intent(in)    :: weight
    type(vector)                          :: load
    type(vector)                          :: forward
    type(continuous_field)                :: arm
    type(vector)                          :: direction
    type(continuous_field)                :: work
    type(continuous_field)                :: density
    type(continuous_field)                :: law
    type(continuous_field)                :: bending
    type(continuous_field)                :: shear
    integer                               :: component

    if (entry > 2) return

    associate (item => strips(entry), beam => this % beams(entry), axis => this % axes(entry))

      load      = force % add(weight)
      direction = item % normal % cross(axis)
      forward   = direction % scale(item % side + 0.0_dp * item % fraction)

      ! How far the line of the air is before the axis
      arm = (this % starts(entry) + axis % component(1) * this % lengths(entry) * item % fraction - item % place % component(1)) &
           & * item % span / this % lengths(entry)

      work = (load % dot(axis) * beam % u / this % lengths(entry) + load % dot(forward) * beam % v &
           & + load % dot(item % normal) * beam % w + force % dot(item % normal) * arm * beam % phi) * item % span

      density = beam % energy - work

      displacements: do component = 1, 4

         law = density % stationarity(beam % unknowns(component), along = [item % fraction])

         call laws % set_law(trim(laws % names(findloc(laws % names == item % name // '_beam_u', .true., dim = 1) + component - 1)), law)

      end do displacements

      ! The stress: the bending where the section is highest, at 0.3248
      ! of its height scale, and the shear of the torsion
      bending = (this % condition % modulus / this % condition % yield * 0.324760_dp) * item % thickness &
           &  * beam % w % derivative([item % fraction, item % fraction]) / this % lengths(entry) ** 2
      shear = (this % condition % modulus / this % condition % yield * pi / (16.0_dp * (1.0_dp + this % condition % poisson))) * item % thickness &
           &  * beam % phi % derivative([item % fraction]) / this % lengths(entry)

      call laws % set_law(item % name // '_stress', this % ratios(entry) - bending * bending - 3.0_dp * shear * shear)

    end associate

  end subroutine beam_structure_set_laws

  !===================================================================!
  ! The angle that a beam adds to a section: its twist, and less where a
  ! swept wing bends up.
  !===================================================================!

  impure function beam_structure_angle(this, strips, entry) result(angle)

    class(beam_structure) , intent(in) :: this
    type(strip)           , intent(in) :: strips(:)
    integer               , intent(in) :: entry
    type(continuous_field)             :: angle

    angle = 0.0_dp * strips(entry) % fraction

    if (entry > 2) return

    associate (item => strips(entry), beam => this % beams(entry), length => this % lengths(entry))

      angle = beam % phi * item % span / length &
           & - beam % w % derivative([item % fraction]) / length * this % axes(entry) % component(1)

    end associate

  end function beam_structure_angle

  !===================================================================!
  ! Declares the entries of a flight in a setup.
  !===================================================================!

  impure subroutine flight_declare(setup)

    type(command)         , intent(inout) :: setup
    character(len=*)      , parameter     :: FLYING = 'aerodynamics=strip_theory|lifting_line'   ! the entries that a flight needs
    type(flight_condition)                :: condition

    call setup % declare('aerodynamics', 'models', 'none', [character(len=12) :: 'none', 'strip_theory', 'lifting_line'], &
         & 'the model of the air. none: the shape alone. strip_theory: each surface has one downwash, that of an elliptic lift. &
         &lifting_line: the downwash of each section by the lift of the whole span')
    call setup % declare('structure', 'models', 'rigid', [character(len=5) :: 'rigid', 'beam'], 'the model of the wing. rigid: it &
         &does not deform. beam: the elastic beam of the library, with the skin as its section', applies = FLYING)
    call setup % declare('method', 'discretization', 'finite_element', [character(len=14) :: 'finite_element', 'isogeometric'], &
         & 'the functions along the span: finite elements between the points, or splines', applies = FLYING)
    call setup % declare('degree', 'discretization', 3, 'the degree of the splines', low = 3, high = 5, applies = 'method=isogeometric')
    call setup % declare('span_points', 'discretization', 9, 'the points along each span', low = 5, high = 33, applies = FLYING)
    call setup % declare('speed', 'flight', condition % speed, 'the speed, m/s', low = 60.0_dp, high = 230.0_dp, applies = FLYING)
    call setup % declare('air_density', 'flight', condition % air_density, 'the density of the air, kg/m^3', low = 0.3_dp, &
         & high = 1.3_dp, applies = FLYING)
    call setup % declare('sideslip', 'flight', 0.0_dp, 'the angle of the air to the side, degrees', low = -10.0_dp, high = 10.0_dp, &
         & applies = FLYING)
    call setup % declare('load_factor', 'flight', condition % load_factor, 'the lift over the weight', low = 0.5_dp, high = 3.0_dp, &
         & applies = FLYING)
    call setup % declare('engines', 'flight', 'both', [character(len=4) :: 'both', 'port'], 'the engines that give thrust', &
         & applies = FLYING)
    call setup % declare('payload_mass', 'masses', condition % payload_mass, 'the mass of all that is not skin or engine, kg', &
         & low = 1000.0_dp, high = 150000.0_dp, applies = FLYING)
    call setup % declare('engine_mass', 'masses', condition % engine_mass, 'the mass of each engine, kg', low = 100.0_dp, &
         & high = 10000.0_dp, applies = FLYING)
    call setup % declare('payload_place', 'masses', 0.45_dp, 'the place of the payload, a fraction of the length of the body', &
         & low = 0.2_dp, high = 0.7_dp, applies = FLYING)
    call setup % declare('skin_thickness', 'masses', 6.0_dp, 'the thickness of the skin, mm', low = 1.0_dp, high = 40.0_dp, &
         & applies = FLYING)
    call setup % declare('stress_factor', 'limits', condition % stress_factor, 'the yield stress over the most stress', &
         & low = 1.0_dp, high = 10.0_dp, applies = 'task=least_drag')
    call setup % declare('least_stability', 'limits', condition % least_stability, 'the least margin of the stability of the pitch, &
         &over the mean chord', low = -0.5_dp, high = 1.0_dp, applies = 'task=least_drag')
    call setup % declare('most_lift', 'limits', condition % most_lift, 'the most lift coefficient of the wing', low = 0.1_dp, &
         & high = 1.5_dp, applies = 'task=least_drag')
    call setup % declare('most_span', 'limits', condition % most_span, 'the most span of the wing over that at the start', low = 0.5_dp, &
         & high = 2.0_dp, applies = 'task=least_drag')
    call setup % declare('least_skin', 'limits', condition % least_skin, 'the least thickness of the skin, mm', low = 0.5_dp, &
         & high = 10.0_dp, applies = 'task=least_drag')

  end subroutine flight_declare

  !===================================================================!
  ! Constructs a flight of an airplane by its setup, with the models
  ! that the setup names.
  !===================================================================!

  impure subroutine flight_construct(this, setup, name, design, numbers)

    class(flight)   , intent(inout) :: this
    type(command)   , intent(in)    :: setup
    character(len=*), intent(in)    :: name         ! of the airplane
    type(parameter) , intent(in)    :: design(:)    ! the numbers of its components
    type(parameter) , intent(in)    :: numbers(2)   ! the thickness of the skin and the place of the payload

    this % condition % speed           = setup % number('speed')
    this % condition % air_density     = setup % number('air_density')
    this % condition % sideslip        = setup % number('sideslip') * pi / 180.0_dp
    this % condition % load_factor     = setup % number('load_factor')
    this % condition % payload_mass    = setup % number('payload_mass')
    this % condition % engine_mass     = setup % number('engine_mass')
    this % condition % stress_factor   = setup % number('stress_factor')
    this % condition % least_stability = setup % number('least_stability')
    this % condition % most_lift       = setup % number('most_lift')
    this % condition % most_span       = setup % number('most_span')
    this % condition % least_skin      = setup % number('least_skin')

    if (setup % word('engines') == 'port') this % condition % thrust_shares = [0.0_dp, 1.0_dp]

    this % method     = trim(setup % word('method'))
    this % degree     = setup % whole('degree')
    this % num_points = setup % whole('span_points')

    airs: select case (trim(setup % word('aerodynamics')))
    case ('strip_theory')
       allocate(strip_theory :: this % air)
    case ('lifting_line')
       allocate(lifting_line :: this % air)
    case default

       error stop 'flight_construct: a flight has a model of the air'

    end select airs

    structures: select case (trim(setup % word('structure')))
    case ('beam')
       allocate(beam_structure :: this % wing)
    case default
       allocate(rigid_structure :: this % wing)
    end select structures

    call this % shape % construct(name)
    call this % shape % set_design(design)

    this % shape % numbers = numbers

  end subroutine flight_construct

  !===================================================================!
  ! Connects the airplane to its two manifolds, the square of its skin
  ! and the span of its surfaces, and states every law. The airplane has
  ! its numbers, and is not connected before.
  !===================================================================!

  impure subroutine flight_connect(this)

    class(flight)            , intent(inout) :: this
    type(continuous_manifold)                :: omega
    type(continuous_field)                   :: time
    type(continuous_field)                   :: middle_number
    type(vector)                             :: flow
    type(vector)                             :: flow_slope
    type(vector)                             :: gravity
    type(vector)                             :: weight
    type(vector)                             :: force
    type(strip)              , allocatable   :: strips(:)
    type(continuous_field)   , allocatable   :: angles(:)
    type(continuous_field)   , allocatable   :: control_angles(:)
    real(dp)                                 :: pressure
    integer                                  :: entry

    this % line = this % shape

    call this % shape % connect()

    if (any(this % shape % gaps > 1.0e-6_dp)) return

    call this % add_skin_laws()

    omega = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region(interval(0.0_dp, 1.0_dp)), design = this % line % design())

    call this % laws % construct(omega)

    time                = this % laws % omega % coordinate('t')
    this % line % omega = omega
    call this % line % place()

    ! The middle of a wing that has no body is inside the fuselage, and
    ! its section there is that of the wing
    middles: if (allocated(this % line % fuselage)) then

       middle_number                   = this % line % wing % number(5)
       this % line % wing % number(10) = middle_number
       middle_number                   = this % line % wing % number(9)
       this % line % wing % number(12) = middle_number

    end if middles

    ! The skin, read from its own manifold
    skin_unknowns: do entry = 1, 3

       this % skin(entry) = this % laws % omega % pullback(this % shape % unknowns(size(this % shape % unknowns) - 3 + entry))

       call this % laws % adopt([this % shape % unknown_names(size(this % shape % unknown_names) - 3 + entry)], &
            &                   [this % skin(entry)], [800.0_dp])

    end do skin_unknowns

    ! The unknowns of the balance
    call this % laws % declare('angle_of_attack', 0.05_dp, .true.)
    call this % laws % declare('bank', 0.0_dp, .true.)
    call this % laws % declare('thrust', 1.0_dp, .true.)
    call this % laws % declare('elevator', 0.0_dp, .true.)
    call this % laws % declare('aileron', 0.0_dp, .true.)
    call this % laws % declare('rudder', 0.0_dp, .true.)
    call this % laws % declare('wing_plan_area', 100.0_dp, .true.)
    call this % laws % declare('force_x_slope', 0.0_dp, .true.)
    call this % laws % declare('force_z_slope', 100.0_dp, .true.)
    call this % laws % declare('moment_slope', -1000.0_dp, .true.)

    this % plan_area = this % laws % unknown('wing_plan_area')
    this % slopes    = [this % laws % unknown('force_x_slope'), this % laws % unknown('force_z_slope'), this % laws % unknown('moment_slope')]
    this % thrust    = this % laws % unknown('thrust')

    call this % add_strips(strips)

    ! The direction of the air, its derivative by the angle of attack,
    ! and the direction of the weight
    associate (attack => this % laws % unknown('angle_of_attack'), bank => this % laws % unknown('bank'), &
         &     slip => this % condition % sideslip)

      flow % component       = [cos(slip) * cos(attack), sin(slip) + 0.0_dp * attack, cos(slip) * sin(attack)]
      flow_slope % component = [(-cos(slip)) * sin(attack), 0.0_dp * attack, cos(slip) * cos(attack)]
      gravity % component = [cos(bank) * sin(attack) - sin(slip) * sin(bank) * cos(attack), cos(slip) * sin(bank), &
           &                 (-1.0_dp) * cos(bank) * cos(attack) - sin(slip) * sin(bank) * sin(attack)]

      allocate(angles(size(strips)), control_angles(size(strips)))

      associate (elevator => this % laws % unknown('elevator'), aileron => this % laws % unknown('aileron'), &
           &     rudder => this % laws % unknown('rudder'))

        controls: do entry = 1, size(strips)
           control_angles(entry) = strips(entry) % elevator_share * elevator + strips(entry) % aileron_share * aileron &
                &                + strips(entry) % rudder_share * rudder
        end do controls

      end associate

    end associate

    ! The air and the wing
    allocate(this % air_slope, source = this % air)

    call this % air % construct(this % laws, strips, flow, '')
    call this % air_slope % construct(this % laws, strips, flow_slope, 'slope_')

    associate (skin_thickness => 1.0e-3_dp * this % laws % omega % coordinate('skin_thickness'))

      call this % wing % construct(this % laws, strips, this % condition, skin_thickness)

      pressure = this % condition % air_density * this % condition % speed ** 2

      lines: do entry = 1, size(strips)

         angles(entry) = control_angles(entry) + this % wing % angle(strips, entry)
         force         = this % air % force(entry)
         weight = gravity % scale((2.0_dp * this % condition % skin_density * this % condition % load_factor * this % condition % gravity &
              &                    / pressure) * skin_thickness * strips(entry) % chord)

         call this % wing % set_laws(this % laws, strips, entry, force, weight)

         control_angles(entry) = 0.0_dp * control_angles(entry)

      end do lines

    end associate

    call this % air % set_laws(this % laws, angles, '')
    call this % air_slope % set_laws(this % laws, control_angles, 'slope_')
    call this % set_balances(gravity)
    call this % set_slopes()

  end subroutine flight_connect

  !===================================================================!
  ! Adds the area of the skin, and the area times x and z, to the laws
  ! on the square: each is one value A, with a field q. The laws are:
  !
  !      q = density - A,   integral of q = 0.
  !===================================================================!

  impure subroutine flight_add_skin_laws(this)

    class(flight)         , intent(inout) :: this
    character(len=16)     , parameter     :: NAMES(3) = [character(len=16) :: 'skin_area', 'skin_area_x', 'skin_area_z']   ! of the three values
    integer                               :: densities(3)                                                                  ! the places among those of the airplane
    type(continuous_field)                :: zero
    type(continuous_field)                :: excesses(3)
    type(continuous_field)                :: values(3)
    type(continuous_field)                :: excess_laws(3)
    type(continuous_field)                :: value_laws(3)
    type(continuous_field)                :: excess_starts(3)
    type(continuous_field)                :: value_starts(3)
    type(continuous_field)                :: terms(5)
    character(len=32)                     :: excess_names(3)
    integer                               :: entry

    associate (shape => this % shape)

      zero      = 0.0_dp * shape % omega % coordinate('x')
      densities = [2, 4, 5]

      fields: do entry = 1, 3
         excesses(entry) = shape % omega % unknown(trim(NAMES(entry)) // '_excess')
      end do fields

      measures: do entry = 1, 3
         values(entry) = shape % omega % unknown(trim(NAMES(entry)), [shape % omega % coordinate('t')])
      end do measures

      laws: do entry = 1, 3

         excess_names(entry)  = trim(NAMES(entry)) // '_excess'
         excess_laws(entry)   = excesses(entry) - shape % densities(densities(entry), shape % num_densities) + values(entry)
         value_laws(entry)    = integral(excesses(entry), over = shape % omega % space())
         excess_starts(entry) = zero
         value_starts(entry)  = 800.0_dp + zero

      end do laws

      terms = zero

      call shape % add_laws(excess_names, excesses, excess_laws, excess_starts, terms)
      call shape % add_laws(NAMES, values, value_laws, value_starts, terms)

    end associate

  end subroutine flight_add_skin_laws

  !===================================================================!
  ! The strips of the airplane: the two sides of the wing first, then
  ! those of the tail, and the fins.
  !===================================================================!

  impure subroutine flight_add_strips(this, strips)

    class(flight)         , intent(in)               :: this
    type(strip)           , allocatable, intent(out) :: strips(:)
    type(continuous_field)                           :: fraction
    logical                                          :: has_tail
    integer                                          :: entry
    integer                                          :: num_fins

    fraction = this % laws % omega % coordinate('x')
    has_tail = allocated(this % line % tail)
    num_fins = nint(this % line % fin % multiplicity)

    allocate(strips(merge(4, 2, has_tail) + num_fins))

    call strips(1) % construct(this % line % wing, 1.0_dp, fraction, has_tail)
    call strips(2) % construct(this % line % wing, -1.0_dp, fraction, has_tail)

    strips(1:2) % opposite = [2, 1]

    tails: if (has_tail) then

       call strips(3) % construct(this % line % tail, 1.0_dp, fraction, has_tail)
       call strips(4) % construct(this % line % tail, -1.0_dp, fraction, has_tail)

       strips(3:4) % opposite = [4, 3]

    end if tails

    fins: do entry = 1, num_fins

       associate (place => size(strips) - num_fins + entry)

         call strips(place) % construct(this % line % fin, real(3 - 2 * entry, dp), fraction, has_tail)

         strips(place) % opposite = place

       end associate

    end do fins

  end subroutine flight_add_strips

  !===================================================================!
  ! Sets the balance of the forces along x, y and z and of the moments
  ! about them: those of the air on every strip, of the friction on the
  ! skin, of the weight and of the two engines.
  !===================================================================!

  impure subroutine flight_set_balances(this, gravity)

    class(flight)         , intent(inout) :: this
    class(vector)         , intent(in)    :: gravity
    type(vector)                          :: force
    type(vector)                          :: moment
    type(vector)                          :: line_force
    type(vector)                          :: forces
    type(vector)                          :: moments
    type(vector)                          :: other_forces
    type(vector)                          :: other_moments
    type(vector)                          :: place
    type(vector)                          :: push
    type(continuous_field)                :: zero
    type(continuous_field)                :: weight
    real(dp)                              :: pressure
    integer                               :: entry
    integer                               :: direction

    pressure = this % condition % air_density * this % condition % speed ** 2

    associate (omega => this % laws % omega, condition => this % condition, engine => this % line % engine)

      zero                = 0.0_dp * omega % coordinate('x')
      forces % component  = [zero, zero, zero]
      moments % component = [zero, zero, zero]

      ! The air on the strips
      lines: do entry = 1, size(this % air % strips)

         associate (item => this % air % strips(entry))

           line_force = this % air % force(entry)
           force      = line_force % scale(item % span)
           moment     = item % place % cross(force)
           call forces % collect(force)
           call moments % collect(moment)

         end associate

      end do lines

      ! The friction, at the centre of the skin
      place % component = [this % skin(2), 0.0_dp * this % skin(2), this % skin(3)]
      push              = this % air % flow % scale(continuous_field(omega, [0.5_dp * condition % friction]))
      other_forces      = push % scale(this % skin(1))
      other_moments     = place % cross(push)

      ! The masses, and the masses times their places
      place % component = [engine % number(1) + 0.5_dp * engine % number(4), 0.0_dp * engine % number(1), engine % number(3)]

      associate (skin_mass => (1.0e-3_dp * condition % skin_density) * omega % coordinate('skin_thickness'))

        this % mass          = skin_mass * this % skin(1) + (2.0_dp * condition % engine_mass + condition % payload_mass)
        this % mass_place(1) = skin_mass * this % skin(2) + 2.0_dp * condition % engine_mass * place % component(1)
        this % mass_place(2) = 0.0_dp * this % mass
        this % mass_place(3) = skin_mass * this % skin(3) + 2.0_dp * condition % engine_mass * place % component(3)

      end associate

      associate (share => omega % coordinate('payload_place'))

        bodies: if (allocated(this % line % fuselage)) then

           this % mass_place(1) = this % mass_place(1) + condition % payload_mass &
                &               * (this % line % fuselage % number(1) + share * this % line % fuselage % number(4))
           this % mass_place(3) = this % mass_place(3) + condition % payload_mass * this % line % fuselage % number(3)

        else

           this % mass_place(1) = this % mass_place(1) + condition % payload_mass &
                &               * (this % line % wing % number(1) + share * this % line % wing % number(10))
           this % mass_place(3) = this % mass_place(3) + condition % payload_mass * this % line % wing % number(3)

        end if bodies

      end associate

      ! The weight
      weight            = (condition % load_factor * condition % gravity / pressure) + zero
      place % component = this % mass_place
      push              = gravity % scale(weight)
      moment            = place % cross(push)
      force             = push % scale(this % mass)
      call other_forces % collect(force)
      call other_moments % collect(moment)

      ! The engines
      engines: do entry = 1, 2

         place % component = [engine % number(1) + 0.5_dp * engine % number(4), real(3 - 2 * entry, dp) * engine % number(2), engine % number(3)]
         push % component  = [(-condition % thrust_shares(entry)) * this % thrust, 0.0_dp * this % thrust, 0.0_dp * this % thrust]
         moment            = place % cross(push)
         call other_forces % collect(push)
         call other_moments % collect(moment)

      end do engines

      balances: do direction = 1, 3

         call this % laws % set_law(trim(BALANCE_UNKNOWNS(direction)), integral(forces % component(direction), over = omega % space()) &
              &                                                 + other_forces % component(direction))
         call this % laws % set_law(trim(BALANCE_UNKNOWNS(direction + 3)), integral(moments % component(direction), over = omega % space()) &
              &                                                     + other_moments % component(direction))

      end do balances

    end associate

  end subroutine flight_set_balances

  !===================================================================!
  ! Sets the laws of the plan area of the wing, and of the derivatives
  ! by the angle of attack of the forces along x and z and of the moment
  ! about y. The controls and the shape of the wing stay as they are.
  !===================================================================!

  impure subroutine flight_set_slopes(this)

    class(flight)         , intent(inout) :: this
    type(vector)                          :: air
    type(vector)                          :: force
    type(vector)                          :: wash
    type(vector)                          :: unit_force
    type(vector)                          :: flow_part
    type(vector)                          :: lift_part
    type(vector)                          :: line_force
    type(vector)                          :: forces
    type(vector)                          :: moments
    type(vector)                          :: moment
    type(vector)                          :: place
    type(vector)                          :: push
    type(continuous_field)                :: zero
    type(vector)                          :: friction_force
    integer                               :: entry

    associate (omega => this % laws % omega, laws => this % laws, slope => this % air_slope)

      zero                = 0.0_dp * omega % coordinate('x')
      forces % component  = [zero, zero, zero]
      moments % component = [zero, zero, zero]

      lines: do entry = 1, size(this % air % strips)

         associate (item => this % air % strips(entry))

           ! The derivative of G (u - w n) x t
           wash       = item % normal % scale((-1.0_dp) * slope % downwash(entry))
           air        = wash % add(slope % flow)
           unit_force = air % cross(item % tangent)
           flow_part  = unit_force % scale(this % air % circulation(entry))
           wash       = item % normal % scale((-1.0_dp) * this % air % downwash(entry))
           air        = wash % add(this % air % flow)
           unit_force = air % cross(item % tangent)
           lift_part  = unit_force % scale(slope % circulation(entry))
           line_force = flow_part % add(lift_part)
           force      = line_force % scale(item % span)
           moment     = item % place % cross(force)
           call forces % collect(force)
           call moments % collect(moment)

         end associate

      end do lines

      push              = slope % flow % scale(0.5_dp * this % condition % friction + zero)
      place % component = [this % skin(2), 0.0_dp * this % skin(2), this % skin(3)]
      moment            = place % cross(push)
      friction_force    = push % scale(this % skin(1))

      call laws % set_law('force_x_slope', this % slopes(1) - friction_force % component(1) - integral(forces % component(1), over = omega % space()))
      call laws % set_law('force_z_slope', this % slopes(2) - friction_force % component(3) - integral(forces % component(3), over = omega % space()))
      call laws % set_law('moment_slope', this % slopes(3) - moment % component(2) - integral(moments % component(2), over = omega % space()))
      call laws % set_law('wing_plan_area', this % plan_area &
           &              - integral(this % air % strips(1) % chord * this % air % strips(1) % span, over = omega % space()))

    end associate

  end subroutine flight_set_slopes

  !===================================================================!
  ! The drag in kN: the thrust along the motion, which the balance makes
  ! equal to it.
  !===================================================================!

  impure function flight_drag(this) result(drag)

    class(flight)         , intent(in) :: this
    type(continuous_field)             :: drag

    associate (condition => this % condition)

      drag = integral((1.0e-3_dp * condition % air_density * condition % speed ** 2) * this % thrust * this % air % flow % component(1), &
           &          over = this % laws % omega)

    end associate

  end function flight_drag

  !===================================================================!
  ! The stability of the pitch: how far the point where the lift of a
  ! change of the angle of attack acts is behind the centre of the mass,
  ! over the mean chord of the wing. The airplane is stable when it is
  ! above zero.
  !===================================================================!

  impure function flight_stability_margin(this) result(margin)

    class(flight)         , intent(in) :: this
    type(continuous_field)             :: margin
    type(continuous_field)             :: moment

    associate (slopes => this % slopes, place => this % mass_place)

      moment = slopes(3) - (place(3) * slopes(1) - place(1) * slopes(2)) / this % mass
      margin = (-1.0_dp) * moment * this % line % wing % number(4) / (slopes(2) * this % plan_area)

    end associate

  end function flight_stability_margin

  !===================================================================!
  ! Frees the numbers that the minimization changes, those that the
  ! airplane frees, the thickness of the skin and the place of the
  ! payload. The numbers at the start are bounds of the constraints.
  !===================================================================!

  impure subroutine flight_free(this)

    class(flight), intent(inout) :: this

    call this % shape % free()

    this % bounds              = this % shape % design()
    this % shape % least_depth = this % condition % least_depth

  end subroutine flight_free

  !===================================================================!
  ! The inequalities of the shape, each at most zero. The laws of the
  ! flight have no shock wave and no drag of a thick section, so the
  ! sweep and the thickness keep their bounds from the start. A fuselage
  ! has at least its radius, and a blended wing body its volume.
  !===================================================================!

  impure function flight_shape_constraints(this) result(constraints)

    class(flight)         , intent(in)  :: this
    type(continuous_field), allocatable :: constraints(:)
    integer                             :: first
    integer                             :: num_constraints

    first           = merge(1, 0, allocated(this % shape % fuselage))
    num_constraints = merge(11, 12, allocated(this % shape % fuselage))

    allocate(constraints(num_constraints))

    associate (wing => this % shape % wing % number, omega => this % shape % omega, bounds => this % bounds % value)

      constraints(1) = wing(4) / (this % condition % most_span * bounds(first + 1)) - 1.0_dp
      constraints(2) = bounds(first + 3) - wing(6)
      constraints(3) = bounds(first + 4) - wing(7)
      constraints(4) = wing(9) / bounds(first + 5) - 1.0_dp
      constraints(5) = 1.0_dp - omega % coordinate('skin_thickness') / this % condition % least_skin
      constraints(6) = 0.2_dp - omega % coordinate('payload_place')
      constraints(7) = omega % coordinate('payload_place') - 0.7_dp

      ! A rigid wing has no stress that keeps it thick, so the thickness
      ! and the chord have least values
      constraints(8)  = 0.5_dp - wing(9) / bounds(first + 5)
      constraints(9)  = 0.5_dp - wing(5) / bounds(first + 2)
      constraints(10) = wing(6) - 1.0_dp

      kinds: if (allocated(this % shape % fuselage)) then
         constraints(11) = 1.0_dp - this % shape % fuselage % number(5) / bounds(1)
      else

         constraints(11) = wing(12) / bounds(8) - 1.0_dp
         constraints(12) = integral(1.0_dp - this % shape % densities(1, this % shape % num_densities) / this % least_volume, over = omega)

      end if kinds

    end associate

  end function flight_shape_constraints

  !===================================================================!
  ! The inequalities of the flight, each at most zero: the stability of
  ! the pitch, the lift coefficient of the wing and, when the wing
  ! deforms, its stress. The stress is the smooth maximum of the library
  ! over both sides.
  !===================================================================!

  impure function flight_constraints(this) result(constraints)

    class(flight)         , intent(in)  :: this
    type(continuous_field), allocatable :: constraints(:)
    type(continuous_field)              :: ratios(2)
    type(continuous_field)              :: margin
    type(continuous_field)              :: lift
    integer                             :: entry

    associate (condition => this % condition, omega => this % laws % omega)

      margin = this % stability_margin()
      lift = (condition % load_factor * condition % gravity / (condition % air_density * condition % speed ** 2 * condition % most_lift)) &
           & * this % mass / this % plan_area

      allocate(constraints(merge(3, 2, allocated(this % wing % ratios))))

      stresses: if (allocated(this % wing % ratios)) then

         sides: do entry = 1, 2
            ratios(entry) = condition % stress_factor ** 2 * this % wing % ratios(entry) - 1.0_dp
         end do sides

         constraints(3) = maximum(continuous_field(omega, ratios), over = omega, weight = 100.0_dp)

      end if stresses

      constraints(1) = integral(condition % least_stability - margin, over = omega)
      constraints(2) = integral(lift - 1.0_dp, over = omega)

    end associate

  end function flight_constraints

  !===================================================================!
  ! The Lagrangian of an objective on the span, discrete: the laws of
  ! the skin on the square, and those of the flight on the span, each
  ! with the laws of the design. The multipliers kappa of the two add to
  ! minus the derivatives of the objective by the numbers. With free
  ! numbers the constraints take the place of the laws of the design.
  !===================================================================!

  impure subroutine flight_lagrangian(this, objective, num_cells, order, Lh, estimates)

    class(flight)              , intent(in)  :: this
    type(continuous_field)     , intent(in)  :: objective
    integer                    , intent(in)  :: num_cells
    integer                    , intent(in)  :: order
    type(discrete_lagrangian)  , intent(out) :: Lh
    type(discrete_field)       , intent(out) :: estimates(2)
    type(continuous_lagrangian)              :: L
    type(continuous_residual)                :: laws
    type(continuous_lagrangian)              :: extended
    type(discrete_lagrangian)                :: joined
    type(continuous_residual)                :: design_laws
    type(continuous_residual)                :: clamp_laws
    type(continuous_field)                   :: zero
    type(discrete_manifold)                  :: square_h
    type(discrete_manifold)                  :: span_h
    type(spline_patch)                       :: patch
    type(parameter)            , allocatable :: design(:)   ! the numbers
    integer                                  :: entry

    ! The skin
    zero = integral(0.0_dp * this % shape % omega % coordinate('x'), over = this % shape % omega)

    kinds: if (allocated(this % bounds)) then
       L = this % shape % lagrangian(zero, this % shape_constraints())
    else
       L = this % shape % lagrangian(zero)
    end if kinds

    square_h = this % shape % discretize(num_cells, order)
    Lh       = restriction(L, onto = square_h)

    ! The flight
    associate (omega => this % laws % omega)

      laws = continuous_residual(omega, this % laws % laws(:this % laws % num_laws))
      L    = objective + laws % multiplier('lambda_flight') * laws

      clamping: if (allocated(this % wing % clamps)) then

         clamp_laws = continuous_residual(omega % boundary(omega % coordinate('x'), 0.0_dp), this % wing % clamps)
         extended   = L + clamp_laws % multiplier('lambda_clamp') * clamp_laws
         L          = extended

      end if clamping

      designs: if (allocated(this % bounds)) then

         design_laws = continuous_residual(omega % design(), this % constraints(), inequality = .true.)
         extended    = L + design_laws % multiplier('mu_flight') * design_laws
         L           = extended

      else

         design = this % line % design()
         design_laws = continuous_residual(omega % design(), [(omega % coordinate(design(entry) % name) - design(entry) % value, &
              &                                               entry = 1, size(design))])
         extended = L + design_laws % multiplier('kappa_flight') * design_laws
         L        = extended

      end if designs

      methods: if (this % method == 'isogeometric') then

         patch = spline_patch([0.0_dp], [1.0_dp], this % degree, [this % num_points - 1])
         span_h = omega % discretize(time = points(2), scheme = chain([dirk(2), dirk(2)], from = [1, 2]), space = control_points(patch), &
              &                      design = expansion(order = order), method = isogeometric(patch))

      else
         span_h = omega % discretize(time = points(2), scheme = chain([dirk(2), dirk(2)], from = [1, 2]), space = points(this % num_points), &
              &                      design = expansion(order = order), method = finite_element(degree = this % wing % element_degree))
      end if methods

      joined = Lh + restriction(L, onto = span_h)
      Lh     = joined
      estimates = [restriction(this % shape % estimate(), onto = square_h), &
           &       restriction(continuous_field(omega, this % laws % estimates(:this % laws % num_laws)), onto = span_h)]

    end associate

  end subroutine flight_lagrangian

  !===================================================================!
  ! Minimizes the Lagrangian of an objective. The solution has two
  ! parts, on the square and on the span.
  !===================================================================!

  impure subroutine flight_minimize(this, objective, num_cells, order, solutions)

    class(flight)            , intent(in)  :: this
    type(continuous_field)   , intent(in)  :: objective
    integer                  , intent(in)  :: num_cells
    integer                  , intent(in)  :: order
    type(discrete_field)     , intent(out) :: solutions(2)
    type(discrete_lagrangian)              :: Lh
    type(discrete_field)                   :: estimates(2)

    call this % lagrangian(objective, num_cells, order, Lh, estimates)
    call Lh % minimize(solutions, from = estimates)

  end subroutine flight_minimize

  !===================================================================!
  ! The value of a field that is one number, at a solution.
  !===================================================================!

  impure function flight_value(this, field, solutions) result(value)

    class(flight)         , intent(in) :: this
    type(continuous_field), intent(in) :: field
    type(discrete_field)  , intent(in) :: solutions(2)
    real(dp)                           :: value
    type(discrete_field)               :: values

    values = field % at(solutions(2))
    value  = values % value(1, 1)

  end function flight_value

  !===================================================================!
  ! The values of a field at the points along the span. By splines the
  ! solution stores coefficients, so the values are their sums with the
  ! functions of the splines: exact for the unknowns, and for a field
  ! that is linear in them and in the distance along the span.
  !===================================================================!

  impure function flight_values(this, field, solutions) result(values)

    class(flight)         , intent(in)  :: this
    type(continuous_field), intent(in)  :: field
    type(discrete_field)  , intent(in)  :: solutions(2)
    real(dp)              , allocatable :: values(:)
    type(discrete_field)                :: stored
    type(spline_patch)                  :: patch
    real(dp)              , allocatable :: functions(:, :)
    real(dp)                            :: fraction
    integer                             :: num_stored
    integer                             :: last
    integer                             :: entry

    stored     = field % at(solutions(2))
    num_stored = size(stored % value, 1) / 2

    methods: if (this % method == 'isogeometric') then

       patch = spline_patch([0.0_dp], [1.0_dp], this % degree, [this % num_points - 1])
       allocate(values(this % num_points))

       places: do entry = 1, this % num_points

          fraction      = real(entry - 1, dp) / (this % num_points - 1)
          last          = patch % axis(1) % span_of(fraction) + 1
          functions     = patch % axis(1) % basis_jets(last - 1, fraction, 0)
          values(entry) = dot_product(functions(1, :), stored % value(last - this % degree:last, 1))

       end do places

    else
       values = stored % value(:num_stored, 1)
    end if methods

  end function flight_values

  !===================================================================!
  ! Sends the state of the flight, and the state of each strip along its
  ! span, to a page.
  !===================================================================!

  impure subroutine flight_send(this, link, solutions)

    class(flight)       , intent(in)    :: this
    type(downlink)      , intent(inout) :: link
    type(discrete_field), intent(in)    :: solutions(2)
    character(len=1)    , parameter     :: AXIS_NAMES(3) = ['x', 'y', 'z']   ! of the coordinates
    real(dp)                            :: mass
    real(dp)                            :: pressure
    integer                             :: entry
    integer                             :: direction

    pressure = this % condition % air_density * this % condition % speed ** 2
    mass     = this % value(this % mass, solutions)

    call link % begin('flight')
    call link % put('state', trim(merge('balanced     ', 'most_iterates', solutions(2) % outcome % converged)))

    unknowns: do entry = 1, 6
       call link % put(trim(BALANCE_UNKNOWNS(entry)), this % value(this % laws % unknown(trim(BALANCE_UNKNOWNS(entry))), solutions) &
            &                                       * merge(pressure, 1.0_dp, BALANCE_UNKNOWNS(entry) == 'thrust'))
    end do unknowns

    call link % put('mass', mass)
    call link % put('mass_x', this % value(this % mass_place(1), solutions) / mass)
    call link % put('mass_z', this % value(this % mass_place(3), solutions) / mass)
    call link % put('weight', mass * this % condition % gravity * this % condition % load_factor)
    call link % put('drag', 1000.0_dp * this % value(this % drag(), solutions))
    call link % put('friction_drag', 0.5_dp * pressure * this % condition % friction * this % value(this % skin(1), solutions))
    call link % put('skin_area', this % value(this % skin(1), solutions))
    call link % put('skin_area_x', this % value(this % skin(2), solutions))
    call link % put('skin_area_z', this % value(this % skin(3), solutions))
    call link % put('plan_area', 2.0_dp * this % value(this % plan_area, solutions))
    call link % put('stability', this % value(this % stability_margin(), solutions))
    call link % send()

    associate (strips => this % air % strips, speed => this % condition % speed)

      lines: do entry = 1, size(strips)

         call link % begin('strip')
         call link % put('name', strips(entry) % name)
         call link % put('fraction', this % values(strips(entry) % fraction, solutions))
         call link % put('span', this % value(strips(entry) % span, solutions))
         call link % put('chord', this % values(strips(entry) % chord, solutions))
         call link % put('circulation', speed * this % values(this % air % circulation(entry), solutions))
         call link % put('downwash', speed * this % values(this % air % downwash(entry), solutions))

         components: do direction = 1, 3
            call link % put(AXIS_NAMES(direction), this % values(strips(entry) % place % component(direction), solutions))
         end do components

         sides: if (allocated(this % wing % ratios) .and. entry <= 2) then

            call link % put('deflection', this % values(this % wing % deflections(entry), solutions))
            call link % put('twist', this % values(this % wing % twists(entry), solutions))
            call link % put('stress', this % condition % yield * sqrt(max(this % values(this % wing % ratios(entry), solutions), 0.0_dp)))

         end if sides

         call link % send()

      end do lines

    end associate

  end subroutine flight_send

  !===================================================================!
  ! Sends the constraints of a flight with free numbers, each with its
  ! value and its multiplier, and those of the joints.
  !===================================================================!

  impure subroutine flight_send_constraints(this, link, solutions)

    class(flight)       , intent(in)    :: this
    type(downlink)      , intent(inout) :: link
    type(discrete_field), intent(in)    :: solutions(2)
    character(len=15)     , parameter     :: SHAPE_NAMES(10) = [character(len=15) :: 'most_span', 'least_taper', 'least_sweep', &
         &                                   'most_thickness', 'least_skin', 'payload_front', 'payload_end', 'least_thickness', &
         &                                   'least_chord', 'most_taper']
    character(len=15)     , parameter   :: FLIGHT_NAMES(3) = [character(len=15) :: 'least_stability', 'most_lift', 'most_stress']   ! of the constraints
    character(len=15)     , allocatable :: names(:)
    type(continuous_field), allocatable :: constraints(:)
    type(discrete_field)                :: multipliers
    type(discrete_field)                :: values
    integer                             :: num_joints
    integer                             :: entry

    kinds: if (allocated(this % shape % fuselage)) then
       names = [character(len=15) :: SHAPE_NAMES, 'least_radius']
    else
       names = [character(len=15) :: SHAPE_NAMES, 'most_depth', 'least_volume']
    end if kinds

    constraints = this % shape_constraints()
    multipliers = solutions(1) % fields(['mu'])
    num_joints  = size(multipliers % value, 2) - size(constraints)

    call link % begin('joints')
    call link % put('multipliers', [(multipliers % value(1, entry), entry = 1, num_joints)])
    call link % send()

    shapes: do entry = 1, size(constraints)

       values = constraints(entry) % at(solutions(1))

       call link % begin('constraint')
       call link % put('name', trim(names(entry)))
       call link % put('value', values % value(1, 1))
       call link % put('multiplier', multipliers % value(1, num_joints + entry))
       call link % send()

    end do shapes

    constraints = this % constraints()
    multipliers = solutions(2) % fields(['mu_flight'])

    flights: do entry = 1, size(constraints)

       values = constraints(entry) % at(solutions(2))

       call link % begin('constraint')
       call link % put('name', trim(FLIGHT_NAMES(entry)))
       call link % put('value', values % value(1, 1))
       call link % put('multiplier', multipliers % value(1, entry))
       call link % send()

    end do flights

  end subroutine flight_send_constraints

  !===================================================================!
  ! Sends the derivatives of the drag, in kN, by all numbers: minus the
  ! sum of the multipliers kappa of the two manifolds.
  !===================================================================!

  impure subroutine flight_send_derivatives(this, link, solutions)

    class(flight)       , intent(in)    :: this
    type(downlink)      , intent(inout) :: link
    type(discrete_field), intent(in)    :: solutions(2)
    type(discrete_field)                :: skin_multipliers
    type(discrete_field)                :: flight_multipliers
    type(parameter)     , allocatable   :: design(:)   ! the numbers
    integer                             :: entry

    design             = this % line % design()
    skin_multipliers   = solutions(1) % fields(['kappa'])
    flight_multipliers = solutions(2) % fields(['kappa_flight'])

    call link % begin('drag')
    call link % put('names', design % name)
    call link % put('values', design % value)
    call link % put('derivatives', [(-skin_multipliers % value(1, entry) - flight_multipliers % value(1, entry), entry = 1, size(design))])
    call link % send()

  end subroutine flight_send_derivatives

end module airplane_physics

program airplane_geometry_lagrangian

  use util_precision    , only : dp
  use util_verbosity    , only : set_verbosity
  use operation_manifold, only : parameter
  use operation_field   , only : continuous_field, discrete_field
  use telemetry_link    , only : command, downlink
  use airplane_geometry , only : airplane, geometry, block
  use airplane_physics  , only : flight

  implicit none

  ! The most stages in which one airplane becomes another
  integer, parameter :: MOST_STAGES = 8

  ! The names of the airplanes
  character(len=7), parameter :: NAMES(5) = [character(len=7) :: 'plain', 'long', 'swept', 'wide', 'blended']

  ! The two meshes of a wing
  character(len=6)      , parameter   :: MESH_NAMES(2) = [character(len=6) :: 'air', 'inside']
  type(command)                       :: setup
  type(downlink)                      :: link
  type(airplane)                      :: bound_airplane
  type(airplane)        , allocatable :: shape            ! the airplane
  type(parameter)       , allocatable :: design(:)        ! the numbers
  type(parameter)       , allocatable :: first(:)         ! the numbers at the start
  type(block)                         :: space_block      ! a mesh of the air, or of the inside
  type(parameter)       , allocatable :: last(:)          ! the numbers that are the last bounds
  type(parameter)       , allocatable :: target(:)        ! the numbers that are the bounds of a stage
  type(parameter)       , allocatable :: previous(:)      ! those of the stage before it
  type(parameter)       , allocatable :: free_design(:)   ! the numbers that a minimization changes
  type(parameter)                     :: numbers(2)       ! the thickness of the skin and the place of the payload
  type(flight)                        :: least_trip       ! the airplane in the air, with free numbers
  type(flight)                        :: trip             ! the airplane in the air
  type(continuous_field)              :: objectives(3)
  type(discrete_field)                :: solutions(2)     ! on the skin and on the span
  type(discrete_field)                :: solution
  type(discrete_field)                :: objective
  type(discrete_field)                :: multipliers
  real(dp)              , allocatable :: adjoint(:, :)
  real(dp)              , allocatable :: tangent(:, :)
  real(dp)                            :: values(3)
  real(dp)                            :: volume
  real(dp)              , allocatable :: changes(:, :)
  character(len=:)      , allocatable :: name
  character(len=:)      , allocatable :: bounds
  logical                             :: flies
  integer                             :: num_cells
  integer                             :: num_mesh_cells
  integer                             :: num_stages
  integer                             :: stage
  integer                             :: choice
  integer                             :: entry

  ! The setup, from the command line or from the page
  call setup % declare('airplane', 'airplane', 'plain', NAMES, 'the airplane that the program starts from')
  call setup % declare('changes', 'airplane', '0 0', 'other values for the numbers of the airplane, a row each: the place of the &
       &number in the list of the records, and its value. The place 0 changes nothing', columns = ['number', 'value '], &
       & choices = [' ', ' '], low = [0.0_dp, -100.0_dp], high = [60.0_dp, 100.0_dp], least = 1, most = 60, whole = [.true., .false.])
  call setup % declare('task', 'airplane', 'measure', ['measure   ', 'minimize  ', 'least_drag'], 'measure: the volume, the skin and the joints of the &
       &airplane, and their derivatives by every number. minimize: first change the airplane to the one of least skin under the &
       &constraints, then measure it. least_drag: first change the airplane to the one of least drag whose lift is its weight, under &
       &the constraints of its stress, its stability and its shape')
  call setup % declare('bounds', 'airplane', 'plain', NAMES, 'the airplane whose numbers are the bounds of the constraints, with &
       &the changes where it is also the first one. blended goes with blended alone', applies = 'task=minimize')
  call setup % declare('cells', 'discretization', 8, 'the cells along the span of a skin, half those around it', low = 4)
  call setup % declare('mesh_cells', 'discretization', 0, 'the cells along the span in the mesh of the air and of the inside of a &
       &blended wing body, without its fins, engines and pylons; 0 for no mesh', low = 0, high = 32)
  call trip % declare(setup)
  call setup % receive('airplane_geometry_lagrangian')

  name           = trim(setup % word('airplane'))
  bounds         = trim(setup % word('bounds'))
  num_cells      = setup % whole('cells')
  num_mesh_cells = setup % whole('mesh_cells')
  changes        = setup % points('changes')
  flies          = setup % word('aerodynamics') /= 'none'
  numbers        = [parameter('skin_thickness', setup % number('skin_thickness')), parameter('payload_place', setup % number('payload_place'))]

  call link % open('airplane_geometry_lagrangian.jsonl')
  call setup % send(link)

  allocate(shape)

  call shape % construct(name)

  design = shape % design()

  replacements: do entry = 1, size(changes, 2)

     choice = nint(changes(1, entry))

     if (choice > size(design)) error stop 'airplane_geometry_lagrangian: the airplane has no number of that place'
     if (choice > 0) design(choice) % value = changes(2, entry)

  end do replacements

  minimization: if (setup % word('task') == 'minimize') then

     if ((name == 'blended') .neqv. (bounds == 'blended')) error stop 'airplane_geometry_lagrangian: blended goes with blended alone'

     call set_verbosity(1)
     call bound_airplane % construct(bounds)

     if (bounds == name) call bound_airplane % set_design(design)

     call bound_airplane % free()
     call shape % set_design(design)
     call shape % free()

     first       = shape % design()
     last        = bound_airplane % design()
     free_design = first
     previous    = first

     ! The volume of the airplane whose numbers are the bounds
     call bound_airplane % connect()
     call bound_airplane % minimize(bound_airplane % volume(), num_cells, 0, solution)

     objectives(1) = bound_airplane % volume()
     objective     = objectives(1) % at(solution)
     volume        = objective % value(1, 1)
     num_stages    = merge(1, MOST_STAGES, all(first % value == last % value))

     ! Each stage starts from the airplane that the stage before it
     ! gives, with the change of the bounds
     stages: do stage = 1, num_stages

        target              = first
        target % value      = first % value + stage * (last % value - first % value) / num_stages
        free_design % value = free_design % value + target % value - previous % value
        previous            = target

        deallocate(shape)
        allocate(shape)

        call shape % construct(name)
        call shape % set_design(design)
        call shape % free()
        call shape % set_design(free_design)
        call shape % connect()
        call shape % minimize(shape % area(), num_cells, 1, solution, shape % constraints(target, volume))

        minimizers: do entry = 1, size(free_design)

           objective                  = solution % fields([free_design(entry) % name])
           free_design(entry) % value = objective % value(1, 1)

        end do minimizers

        objectives(1) = shape % area()
        objective     = objectives(1) % at(solution)
        multipliers   = solution % fields(['mu'])

        call link % begin('stage')
        call link % put('stage', stage)
        call link % put('stages', num_stages)
        call link % put('state', trim(merge('stationary   ', 'most_iterates', solution % outcome % converged)))
        call link % put('area', objective % value(1, 1))
        call link % put('names', free_design % name)
        call link % put('values', free_design % value)
        call link % put('bounds', target % value)
        call link % put('corners', shape % corners)
        call link % put('multipliers', [(multipliers % value(1, entry), entry = 1, size(multipliers % value, 2))])
        call link % send()

     end do stages

     design = shape % solution_design(name, solution)

     deallocate(shape)
     allocate(shape)

     call shape % construct(name)

  end if minimization

  ! The airplane of least drag, with its balance as its laws
  drag_minimization: if (setup % word('task') == 'least_drag') then

     if (.not. flies .or. setup % word('structure') /= 'beam') error stop 'airplane_geometry_lagrangian: least_drag goes with a &
          &model of the air and with a beam'

     call set_verbosity(1)

     call least_trip % construct(setup, name, design, numbers)

     ! The volume of a blended wing body at the start is its least
     bodies: if (name == 'blended') then

        call shape % set_design(design)
        call shape % connect()
        call shape % minimize(shape % volume(), num_cells, 0, solution)

        objectives(1)             = shape % volume()
        objective                 = objectives(1) % at(solution)
        least_trip % least_volume = objective % value(1, 1)

        deallocate(shape)
        allocate(shape)

        call shape % construct(name)

     end if bodies

     call least_trip % free()
     call least_trip % connect()

     ! Without its joints the airplane has no flight, and the program
     ! stops at the corners below
     joints: if (all(least_trip % shape % gaps <= 1.0e-6_dp)) then

        call least_trip % minimize(least_trip % drag(), num_cells, 1, solutions)

        free_design = least_trip % shape % design()
        last        = least_trip % shape % solution_design(name, solutions(1))
        design      = last(:size(design))
        numbers     = last(size(design) + 1:)

        call link % begin('least')
        call link % put('state', trim(merge('stationary   ', 'most_iterates', solutions(1) % outcome % converged)))
        call link % put('drag', 1000.0_dp * least_trip % value(least_trip % drag(), solutions))
        call link % put('names', free_design % name)
        call link % put('start', free_design % value)
        call link % put('values', [(last(findloc(last % name, free_design(entry) % name, dim = 1)) % value, entry = 1, size(free_design))])
        call link % send()
        call least_trip % send_constraints(link, solutions)

     end if joints

  end if drag_minimization

  call set_verbosity(0)

  ! The airplane, its manifold and its joints
  call shape % set_design(design)
  call shape % connect()

  objectives = [shape % volume(), shape % area(), shape % length()]
  allocate(adjoint(size(design), 3), tangent(size(design), 3))

  corners: do entry = 1, size(shape % corners)

     call link % begin('corner')
     call link % put('name', trim(shape % corners(entry)))
     call link % put('value', shape % gaps(entry))
     call link % send()

  end do corners

  ! No skin is computed when a surface does not meet its host
  apart: if (any(shape % gaps > 1.0e-6_dp)) then

     call link % close()
     print '(a)', 'airplane_geometry_lagrangian: a joint does not exist, see the corner records above zero'
     stop

  end if apart

  ! The adjoint: one solve for each objective, all numbers at once
  adjoints: do choice = 1, 3

     call shape % minimize(objectives(choice), num_cells, 0, solution)

     objective          = objectives(choice) % at(solution)
     multipliers        = solution % fields(['kappa'])
     values(choice)     = objective % value(1, 1)
     adjoint(:, choice) = [(-multipliers % value(1, entry), entry = 1, size(design))]

  end do adjoints

  call link % begin('measures')
  call link % put('volume', values(1))
  call link % put('area', values(2))
  call link % put('length', values(3))
  call link % send()

  ! The tangent: one solve for all objectives, the numbers at order one
  call shape % minimize(objectives(1), num_cells, 1, solution)

  tangents: do choice = 1, 3

     objective          = objectives(choice) % at(solution)
     tangent(:, choice) = [(objective % value(1, 1 + entry), entry = 1, size(design))]

  end do tangents

  derivatives: do entry = 1, size(design)

     call link % begin('number')
     call link % put('name', trim(design(entry) % name))
     call link % put('value', design(entry) % value)
     call link % put('volume', adjoint(entry, 1))
     call link % put('area', adjoint(entry, 2))
     call link % put('length', adjoint(entry, 3))
     call link % put('tangent_volume', tangent(entry, 1))
     call link % put('tangent_area', tangent(entry, 2))
     call link % send()

  end do derivatives

  ! The flight: the balance, and the derivatives of the drag
  flying: if (flies) then

     call trip % construct(setup, name, design, numbers)
     call trip % connect()
     call trip % minimize(trip % drag(), num_cells, 0, solutions)
     call trip % send(link, solutions)
     call trip % send_derivatives(link, solutions)

  end if flying

  call shape % send_geometries(link, solution)
  call shape % send_motions(link, solution)

  ! The mesh of the air around the wing and that of its inside
  meshes: if (num_mesh_cells > 0) then

     if (name /= 'blended') error stop 'airplane_geometry_lagrangian: mesh_cells goes with blended alone'

     sides: do entry = 1, size(MESH_NAMES)

        call space_block % construct(trim(MESH_NAMES(entry)), shape % wing, num_mesh_cells)
        call space_block % send(link)

     end do sides

  end if meshes

  call link % begin('difference')
  call link % put('adjoint_tangent', maxval(abs(adjoint - tangent), 1))
  call link % send()
  call link % close()

end program airplane_geometry_lagrangian
