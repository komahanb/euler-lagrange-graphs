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
  use operation_hardware, only : hardware

  implicit none

  private
  public :: machine

  !=====================================================================!
  ! Type that models the machine the program is started on: each image
  ! is a processor, measured at the start, and each processor is its own
  ! part.
  !=====================================================================!

  type, extends(hardware) :: machine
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
  ! side A, links on side B.
  !=====================================================================!

  pure function machine_count(this, side) result(num_members)

    class(machine), intent(in) :: this
    integer       , intent(in) :: side
    integer(int64)             :: num_members

    num_members = 0

    error stop 'machine_count: its body is not written yet; the interface states only its contract'

  end function machine_count

  !=====================================================================!
  ! The members of the other side that are incident on one member.
  !=====================================================================!

  pure function machine_incident(this, side, member) result(members)

    class(machine), intent(in)  :: this
    integer       , intent(in)  :: side
    integer(int64), intent(in)  :: member
    integer(int64), allocatable :: members(:)

    allocate(members(0))

    error stop 'machine_incident: its body is not written yet; the interface states only its contract'

  end function machine_incident

  !=====================================================================!
  ! The role of the incidence between a member of one side and a member
  ! of the other side incident on it.
  !=====================================================================!

  pure function machine_incidence_role(this, side, member, opposite_member) result(role)

    class(machine), intent(in) :: this
    integer       , intent(in) :: side
    integer(int64), intent(in) :: member, opposite_member
    integer                    :: role

    role = 0

    error stop 'machine_incidence_role: its body is not written yet; the interface states only its contract'

  end function machine_incidence_role

  !=====================================================================!
  ! The number of parts: one for each processor.
  !=====================================================================!

  pure function machine_num_parts(this) result(num_parts)

    class(machine), intent(in) :: this
    integer(int64)             :: num_parts

    num_parts = 0

    error stop 'machine_num_parts: its body is not written yet; the interface states only its contract'

  end function machine_num_parts

  !=====================================================================!
  ! The part that owns one member.
  !=====================================================================!

  pure function machine_owner_part(this, side, member) result(part)

    class(machine), intent(in) :: this
    integer       , intent(in) :: side
    integer(int64), intent(in) :: member
    integer(int64)             :: part

    part = 0

    error stop 'machine_owner_part: its body is not written yet; the interface states only its contract'

  end function machine_owner_part

  !=====================================================================!
  ! The members that one part owns.
  !=====================================================================!

  pure function machine_owned(this, side, part) result(members)

    class(machine), intent(in)  :: this
    integer       , intent(in)  :: side
    integer(int64), intent(in)  :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))

    error stop 'machine_owned: its body is not written yet; the interface states only its contract'

  end function machine_owned

  !=====================================================================!
  ! The halo of one part: the members it reads that another part owns.
  !=====================================================================!

  pure function machine_halo(this, side, part) result(members)

    class(machine), intent(in)  :: this
    integer       , intent(in)  :: side
    integer(int64), intent(in)  :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))

    error stop 'machine_halo: its body is not written yet; the interface states only its contract'

  end function machine_halo

  !=====================================================================!
  ! The graph of one part.
  !=====================================================================!

  impure function machine_inner(this, part) result(graph)

    class(machine)        , intent(in)  :: this
    integer(int64)        , intent(in)  :: part
    class(incidence_graph), allocatable :: graph

    error stop 'machine_inner: its body is not written yet; the interface states only its contract'

  end function machine_inner

  !=====================================================================!
  ! The seconds that one member takes for a cost, expense.
  !=====================================================================!

  pure function machine_time(this, side, member, expense) result(seconds)

    class(machine), intent(in) :: this
    integer       , intent(in) :: side
    integer(int64), intent(in) :: member
    type(cost)    , intent(in) :: expense
    real(dp)                   :: seconds

    seconds = 0.0_dp

    error stop 'machine_time: its body is not written yet; the interface states only its contract'

  end function machine_time

  !=====================================================================!
  ! The bytes that one processor, member, can store.
  !=====================================================================!

  pure function machine_capacity(this, member) result(bytes)

    class(machine), intent(in) :: this
    integer(int64), intent(in) :: member
    real(dp)                   :: bytes

    bytes = 0.0_dp

    error stop 'machine_capacity: its body is not written yet; the interface states only its contract'

  end function machine_capacity

end module operation_machine
