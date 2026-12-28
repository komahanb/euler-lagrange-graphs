!=====================================================================!
! Module for the structure of anything that has connected members: the
! unknowns of a Lagrangian and the entries that couple them, the parts
! of a body and the joints where they meet, or the domains of a space
! and their interfaces. These differ in their members alone, so one type
! serves all.
!
! It is an incidence graph given by its incidences: each joins one
! member of side A to one member of side B, with a role, +1 or -1. A
! member may have any number of incidences: a joint may meet three
! parts, and an outer boundary has one part and no other.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module graph_structure

  use iso_fortran_env, only : int64
  use graph_incidence, only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B

  implicit none

  private
  public :: structure

  !=====================================================================!
  ! Type that models a structure: its incidences, those of each member,
  ! and the part that owns each member.
  !=====================================================================!

  type, extends(incidence_graph) :: structure

     integer(int64), allocatable :: member_a(:)      ! of each incidence, on side A
     integer(int64), allocatable :: member_b(:)      ! of each incidence, on side B
     integer       , allocatable :: role(:)          ! of each incidence, +1 or -1
     integer(int64), allocatable :: order_a(:)       ! the incidences, by their member of A
     integer(int64), allocatable :: order_b(:)       ! the incidences, by their member of B
     integer(int64), allocatable :: first_a(:)       ! the first in order_a of each member
     integer(int64), allocatable :: first_b(:)       ! the first in order_b of each member
     integer(int64), allocatable :: part_a(:)        ! that owns each member of A
     integer(int64), allocatable :: part_b(:)        ! that owns each member of B
     integer(int64)              :: num_owners = 1   ! one when it is whole

   contains

     procedure :: construct
     procedure :: count          => structure_count
     procedure :: incident       => structure_incident
     procedure :: incidence_role => structure_incidence_role
     procedure :: num_parts      => structure_num_parts
     procedure :: owner_part     => structure_owner_part
     procedure :: owned          => structure_owned
     procedure :: halo           => structure_halo
     procedure :: inner          => structure_inner

  end type structure

contains

  !=====================================================================!
  ! Constructs the structure from its incidences, the part that owns
  ! each member of either side, and the number of parts, since a part
  ! may own nothing.
  !=====================================================================!

  pure subroutine construct(this, member_a, member_b, role, part_a, part_b, num_parts)

    class(structure), intent(inout) :: this
    integer(int64)  , intent(in)    :: member_a(:), member_b(:), part_a(:), part_b(:), num_parts
    integer         , intent(in)    :: role(:)
    integer(int64)                  :: item, member
    integer(int64)                  :: next_a(size(part_a) + 1), next_b(size(part_b) + 1)

    this % member_a   = member_a
    this % member_b   = member_b
    this % role       = role
    this % part_a     = part_a
    this % part_b     = part_b
    this % num_owners = num_parts

    ! How many incidences each member has, and then where they start
    next_a = 0
    next_b = 0

    counts: do item = 1, size(role)

       next_a(member_a(item) + 1) = next_a(member_a(item) + 1) + 1
       next_b(member_b(item) + 1) = next_b(member_b(item) + 1) + 1

    end do counts

    next_a(1) = 1
    next_b(1) = 1

    starts_a: do member = 1, size(part_a)
       next_a(member + 1) = next_a(member) + next_a(member + 1)
    end do starts_a

    starts_b: do member = 1, size(part_b)
       next_b(member + 1) = next_b(member) + next_b(member + 1)
    end do starts_b

    this % first_a = next_a
    this % first_b = next_b
    this % order_a = 0 * member_a
    this % order_b = 0 * member_b

    orders: do item = 1, size(role)

       this % order_a(next_a(member_a(item))) = item
       this % order_b(next_b(member_b(item))) = item
       next_a(member_a(item))                 = next_a(member_a(item)) + 1
       next_b(member_b(item))                 = next_b(member_b(item)) + 1

    end do orders

  end subroutine construct

  !=====================================================================!
  ! The number of members on one side.
  !=====================================================================!

  pure function structure_count(this, side) result(num_members)

    class(structure), intent(in) :: this
    integer         , intent(in) :: side
    integer(int64)               :: num_members

    num_members = merge(size(this % part_a), size(this % part_b), side == GRAPH_SIDE_A)

  end function structure_count

  !=====================================================================!
  ! The members of the other side that are incident on one member.
  !=====================================================================!

  pure function structure_incident(this, side, member) result(members)

    class(structure), intent(in)  :: this
    integer         , intent(in)  :: side
    integer(int64)  , intent(in)  :: member
    integer(int64)  , allocatable :: members(:)

    sides: if (side == GRAPH_SIDE_A) then
       members = this % member_b(this % order_a(this % first_a(member):this % first_a(member + 1) - 1))
    else
       members = this % member_a(this % order_b(this % first_b(member):this % first_b(member + 1) - 1))
    end if sides

  end function structure_incident

  !=====================================================================!
  ! The role of the incidence between a member of one side and a member
  ! of the other.
  !=====================================================================!

  pure function structure_incidence_role(this, side, member, opposite_member) result(role)

    class(structure), intent(in) :: this
    integer         , intent(in) :: side
    integer(int64)  , intent(in) :: member, opposite_member
    integer                      :: role
    integer(int64)               :: place, one, other

    one   = merge(member, opposite_member, side == GRAPH_SIDE_A)
    other = merge(opposite_member, member, side == GRAPH_SIDE_A)
    role  = 0

    incidences: do place = this % first_b(other), this % first_b(other + 1) - 1

       if (this % member_a(this % order_b(place)) /= one) cycle incidences

       role = this % role(this % order_b(place))
       return

    end do incidences

    error stop 'structure: the two members have no incidence'

  end function structure_incidence_role

  !=====================================================================!
  ! The number of parts.
  !=====================================================================!

  pure function structure_num_parts(this) result(num_parts)

    class(structure), intent(in) :: this
    integer(int64)               :: num_parts

    num_parts = this % num_owners

  end function structure_num_parts

  !=====================================================================!
  ! The part that owns one member.
  !=====================================================================!

  pure function structure_owner_part(this, side, member) result(part)

    class(structure), intent(in) :: this
    integer         , intent(in) :: side
    integer(int64)  , intent(in) :: member
    integer(int64)               :: part

    sides: if (side == GRAPH_SIDE_A) then
       part = this % part_a(member)
    else
       part = this % part_b(member)
    end if sides

  end function structure_owner_part

  !=====================================================================!
  ! The members that one part owns.
  !=====================================================================!

  pure function structure_owned(this, side, part) result(members)

    class(structure), intent(in)  :: this
    integer         , intent(in)  :: side
    integer(int64)  , intent(in)  :: part
    integer(int64)  , allocatable :: members(:)
    integer(int64)                :: member

    sides: if (side == GRAPH_SIDE_A) then
       members = pack([(member, member = 1, size(this % part_a))], this % part_a == part)
    else
       members = pack([(member, member = 1, size(this % part_b))], this % part_b == part)
    end if sides

  end function structure_owned

  !=====================================================================!
  ! The halo of one part: the members of a side that are incident on the
  ! members of the other side that the part owns, and that another part
  ! owns, each once.
  !=====================================================================!

  pure function structure_halo(this, side, part) result(members)

    class(structure), intent(in)  :: this
    integer         , intent(in)  :: side
    integer(int64)  , intent(in)  :: part
    integer(int64)  , allocatable :: members(:)
    logical                       :: reads(this % count(side))
    integer(int64)                :: item, member

    ! One part owns every member, and reads none of another
    if (this % num_owners == 1) allocate(members(0))
    if (this % num_owners == 1) return

    reads = .false.

    incidences: do item = 1, size(this % role)

       associate (one => this % member_a(item), other => this % member_b(item))

         if (this % part_a(one) == this % part_b(other)) cycle incidences

         if (side == GRAPH_SIDE_A .and. this % part_b(other) == part) reads(one)   = .true.
         if (side == GRAPH_SIDE_B .and. this % part_a(one)   == part) reads(other) = .true.

       end associate

    end do incidences

    members = pack([(member, member = 1, size(reads))], reads)

  end function structure_halo

  !=====================================================================!
  ! The structure of one part: the members it owns, numbered from one,
  ! and the incidences among them. A whole structure is a leaf, and has
  ! no inner one.
  !=====================================================================!

  impure function structure_inner(this, part) result(graph)

    class(structure)      , intent(in)  :: this
    integer(int64)        , intent(in)  :: part
    class(incidence_graph), allocatable :: graph
    type(structure)       , allocatable :: members
    integer(int64)                      :: serial_a(size(this % part_a)), serial_b(size(this % part_b)), item
    integer(int64)        , allocatable :: owned_a(:), owned_b(:)
    logical                             :: inside(size(this % role))

    if (this % num_owners == 1) return

    owned_a           = this % owned(GRAPH_SIDE_A, part)
    owned_b           = this % owned(GRAPH_SIDE_B, part)
    serial_a          = 0
    serial_b          = 0
    serial_a(owned_a) = [(item, item = 1, size(owned_a))]
    serial_b(owned_b) = [(item, item = 1, size(owned_b))]
    inside            = serial_a(this % member_a) > 0 .and. serial_b(this % member_b) > 0
    allocate(members)

    call members % construct(pack(serial_a(this % member_a), inside), pack(serial_b(this % member_b), inside), &
         & pack(this % role, inside), 0 * owned_a + 1, 0 * owned_b + 1, 1_int64)

    call move_alloc(members, graph)

  end function structure_inner

end module graph_structure
