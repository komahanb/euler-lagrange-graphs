!=====================================================================!
! Module for the machine that the program is started on, a kind of
! hardware.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_machine

  use iso_fortran_env   , only : dp => real64, int64
  use graph_incidence   , only : incidence_graph
  use operation_cost    , only : cost
  use operation_hardware, only : hardware, PROCESSORS

  implicit none

  private
  public :: machine

  !=====================================================================!
  ! Type that models the machine the program is started on: each image
  ! is a processor, measured at the start, and each processor is its own
  ! part.
  !=====================================================================!

  type, extends(hardware) :: machine

     real(dp) :: rate  = 1.0e9_dp   ! operations a second of one processor; assumed, not measured
     real(dp) :: bytes = 1.0e9_dp   ! that one processor can hold; assumed, not measured

   contains
     procedure :: count          => machine_count
     procedure :: incident       => machine_incident
     procedure :: incidence_role => machine_incidence_role
     procedure :: num_parts      => machine_num_parts
     procedure :: owner_part     => machine_owner_part
     procedure :: owned          => machine_owned
     procedure :: halo           => machine_halo
     procedure :: inner          => machine_inner
     procedure :: time           => machine_time
     procedure :: capacity       => machine_capacity
  end type machine

contains

  !=====================================================================!
  ! The number of members on one side of the machine: processors on
  ! side A, links on side B. One processor is written; several images,
  ! and the links among them, are not yet.
  !=====================================================================!

  pure function machine_count(this, side) result(num_members)

    class(machine), intent(in) :: this
    integer       , intent(in) :: side
    integer(int64)             :: num_members

    num_members = merge(1, 0, side == PROCESSORS)

  end function machine_count

  !=====================================================================!
  ! The members of the other side that are incident on one member: one
  ! processor has no link.
  !=====================================================================!

  pure function machine_incident(this, side, member) result(members)

    class(machine), intent(in)  :: this
    integer       , intent(in)  :: side
    integer(int64), intent(in)  :: member
    integer(int64), allocatable :: members(:)

    allocate(members(0))

  end function machine_incident

  !=====================================================================!
  ! The role of the incidence between a member of one side and a member
  ! of the other side incident on it. One processor has no link, so no
  ! member is incident on another, and there is no role to give.
  !=====================================================================!

  pure function machine_incidence_role(this, side, member, opposite_member) result(role)

    class(machine), intent(in) :: this
    integer       , intent(in) :: side
    integer(int64), intent(in) :: member, opposite_member
    integer                    :: role

    role = 0

    error stop 'machine_incidence_role: the two members are not incident, since one processor has no link'

  end function machine_incidence_role

  !=====================================================================!
  ! The number of parts of the machine, one for each processor.
  !=====================================================================!

  pure function machine_num_parts(this) result(num_parts)

    class(machine), intent(in) :: this
    integer(int64)             :: num_parts

    num_parts = this % count(PROCESSORS)

  end function machine_num_parts

  !=====================================================================!
  ! The part that owns one member: each processor is its own part.
  !=====================================================================!

  pure function machine_owner_part(this, side, member) result(part)

    class(machine), intent(in) :: this
    integer       , intent(in) :: side
    integer(int64), intent(in) :: member
    integer(int64)             :: part

    part = member

  end function machine_owner_part

  !=====================================================================!
  ! The members that one part owns: its processor.
  !=====================================================================!

  pure function machine_owned(this, side, part) result(members)

    class(machine), intent(in)  :: this
    integer       , intent(in)  :: side
    integer(int64), intent(in)  :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))

    if (side == PROCESSORS .and. part <= this % count(PROCESSORS)) members = [part]

  end function machine_owned

  !=====================================================================!
  ! The members that one part reads and another owns: none, on one
  ! processor.
  !=====================================================================!

  pure function machine_halo(this, side, part) result(members)

    class(machine), intent(in)  :: this
    integer       , intent(in)  :: side
    integer(int64), intent(in)  :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))

  end function machine_halo

  !=====================================================================!
  ! The graph of one part: its processor, which is the machine of one
  ! processor itself.
  !=====================================================================!

  impure function machine_inner(this, part) result(graph)

    class(machine)        , intent(in)  :: this
    integer(int64)        , intent(in)  :: part
    class(incidence_graph), allocatable :: graph

    if (part < 1 .or. part > this % num_parts()) error stop 'machine_inner: the machine has no such part'

    allocate(graph, source = this)

  end function machine_inner

  !=====================================================================!
  ! The seconds that one member takes for a cost. The rate of the
  ! processor is not measured yet: it is the one the machine is declared
  ! with. On one processor the rate multiplies every time alike, so it
  ! does not change which solver takes the least.
  !=====================================================================!

  pure function machine_time(this, side, member, expense) result(seconds)

    class(machine), intent(in) :: this
    integer       , intent(in) :: side
    integer(int64), intent(in) :: member
    type(cost)    , intent(in) :: expense
    real(dp)                   :: seconds

    if (side /= PROCESSORS) error stop 'machine_time: the time of a link is not written yet'

    seconds = expense % num_operations / this % rate

  end function machine_time

  !=====================================================================!
  ! The bytes that one processor can hold. They are not measured yet:
  ! this is the capacity that the machine is declared with.
  !=====================================================================!

  pure function machine_capacity(this, member) result(bytes)

    class(machine), intent(in) :: this
    integer(int64), intent(in) :: member
    real(dp)                   :: bytes

    bytes = this % bytes

  end function machine_capacity

end module operation_machine
