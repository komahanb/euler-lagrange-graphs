!=====================================================================!
! Module for the hardware: an incidence graph of processors (side A)
! and links (side B). A cable is a link of two processors; a switch
! or a node's shared memory is one link of many. It turns a cost into
! seconds, time on one member and elapsed on a partitioned problem,
! and supplies the memory model, capacity on one processor, admits
! comparing a demand with it on every part. The problem and the machine share one part relation: a
! part of the problem is placed on the processors the machine's same
! part owns. A processor that is itself a graph, a node of cores or
! a device, is the graph of its part, inner.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_hardware

  use iso_fortran_env  , only : dp => real64, int64
  use graph_incidence  , only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B
  use operation_cost   , only : cost
  use operation_memory , only : memory
  use operation_field  , only : field

  implicit none

  private
  public :: hardware, machine, PROCESSORS, LINKS

  integer, parameter :: PROCESSORS = GRAPH_SIDE_A, LINKS = GRAPH_SIDE_B

  type, abstract, extends(incidence_graph) :: hardware

   contains

     procedure(time_interface)    , deferred :: time       ! seconds one member takes for a cost
     procedure(capacity_interface), deferred :: capacity   ! bytes one processor holds
     procedure, non_overridable            :: admits     ! a demand that fits on every part of z's share
     procedure, non_overridable            :: elapsed    ! seconds a cost takes on z's share

  end type hardware

  abstract interface

     ! A processor: the operations at its rate. A link: once an exchange,
     ! its latency and the bytes the exchange sends at its bandwidth.
     function time_interface(this, side, member, c) result(t)
       import :: hardware, cost, dp, int64
       class(hardware), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64) , intent(in) :: member
       type(cost)     , intent(in) :: c
       real(dp)                    :: t
     end function time_interface

     function capacity_interface(this, member) result(bytes)
       import :: hardware, dp, int64
       class(hardware), intent(in) :: this
       integer(int64) , intent(in) :: member
       real(dp)                    :: bytes
     end function capacity_interface

  end interface

  !=====================================================================!
  ! Type that models the machine the program is started on: each image
  ! a processor, measured at the start, each processor its own part
  !=====================================================================!

  type, extends(hardware) :: machine
   contains
     procedure :: count             => machine_count
     procedure :: incident          => machine_incident
     procedure :: num_parts         => machine_num_parts
     procedure :: owner_part        => machine_owner_part
     procedure :: owned             => machine_owned
     procedure :: halo              => machine_halo
     procedure :: inner             => machine_inner
     procedure :: time              => machine_time
     procedure :: capacity          => machine_capacity
  end type machine

contains

  !=====================================================================!
  ! The memory model's test: on every part of z's share, the part's
  ! share of the demand's bytes, by the members of side A it owns, and
  ! the halo of each field the demand holds, what one exchange of z's
  ! halo sends, within the capacity of the processors of the machine's
  ! same part
  !=====================================================================!

  function admits(this, m, z) result(fits)

    class(hardware)      , intent(in) :: this
    type(memory)         , intent(in) :: m
    class(field), intent(in) :: z
    logical                           :: fits

    type(cost)                  :: halo
    real(dp)                    :: fraction, supply
    integer(int64), allocatable :: hosts(:)
    integer(int64)              :: part, p

    fits = .true.

    do part = 1, z % share % num_parts()

       ! The supply: the capacity of the part's processors
       hosts  = this % owned(PROCESSORS, part)
       supply = 0.0_dp
       do p = 1, size(hosts, kind = int64)
          supply = supply + this % capacity(hosts(p))
       end do

       ! The demand on the part
       fraction = real(size(z % share % owned(GRAPH_SIDE_A, part)), dp) / real(z % share % count(GRAPH_SIDE_A), dp)
       halo     = z % cost(part)
       if (fraction * m % bytes + real(m % fields, dp) * halo % bytes > supply) then
          fits = .false.
          return
       end if

    end do

  end function admits

  !=====================================================================!
  ! The time of a cost on the share z is split by: each part's share of
  ! the operations, by the members of side A it owns, divided among the
  ! processors of the machine's same part; its exchanges, each sending
  ! z's halo on the part and the bytes of c's own, over the slowest
  ! link of those processors. The slowest part is the time
  !=====================================================================!

  function elapsed(this, c, z) result(t)

    class(hardware)      , intent(in) :: this
    type(cost)           , intent(in) :: c
    class(field), intent(in) :: z
    real(dp)                          :: t

    type(cost)                  :: work, exchange
    real(dp)                    :: fraction, part_time
    integer(int64), allocatable :: hosts(:), connections(:)
    integer(int64)              :: part, p, k

    t = 0.0_dp

    do part = 1, z % share % num_parts()

       ! The part's processors, and its share of the operations among them
       hosts    = this % owned(PROCESSORS, part)
       fraction = real(size(z % share % owned(GRAPH_SIDE_A, part)), dp) / real(z % share % count(GRAPH_SIDE_A), dp)
       work     = cost(operations = fraction * c % operations / real(size(hosts), dp))

       ! Its exchanges, each sending z's halo on the part and c's own bytes
       exchange = z % cost(part)
       exchange % exchanges = c % exchanges
       exchange % bytes     = exchange % bytes + c % bytes

       part_time = 0.0_dp
       do p = 1, size(hosts, kind = int64)
          part_time = max(part_time, this % time(PROCESSORS, hosts(p), work))
          connections = this % incident(PROCESSORS, hosts(p))
          do k = 1, size(connections, kind = int64)
             part_time = max(part_time, this % time(PROCESSORS, hosts(p), work) &
                  & + this % time(LINKS, connections(k), exchange))
          end do
       end do

       t = max(t, part_time)

    end do

  end function elapsed

  function machine_count(this, side) result(n)

    class(machine), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64)              :: n

    n = 0
    error stop

  end function machine_count

  function machine_incident(this, side, member) result(members)

    class(machine), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: member
    integer(int64), allocatable :: members(:)

    allocate(members(0))
    error stop

  end function machine_incident


  function machine_num_parts(this) result(n)

    class(machine), intent(in) :: this
    integer(int64)              :: n

    n = 0
    error stop

  end function machine_num_parts

  function machine_owner_part(this, side, member) result(part)

    class(machine), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: member
    integer(int64)              :: part

    part = 0
    error stop

  end function machine_owner_part

  function machine_owned(this, side, part) result(members)

    class(machine), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))
    error stop

  end function machine_owned

  function machine_halo(this, side, part) result(members)

    class(machine), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))
    error stop

  end function machine_halo


  function machine_inner(this, part) result(g)

    class(machine), intent(in) :: this
    integer(int64) , intent(in) :: part
    class(incidence_graph), allocatable :: g

    error stop

  end function machine_inner

  function machine_time(this, side, member, c) result(t)

    class(machine) , intent(in) :: this
    integer       , intent(in) :: side
    integer(int64), intent(in) :: member
    type(cost)    , intent(in) :: c
    real(dp)                   :: t

    t = 0.0_dp
    error stop

  end function machine_time

  function machine_capacity(this, member) result(bytes)

    class(machine) , intent(in) :: this
    integer(int64), intent(in) :: member
    real(dp)                   :: bytes

    bytes = 0.0_dp
    error stop

  end function machine_capacity

end module operation_hardware
