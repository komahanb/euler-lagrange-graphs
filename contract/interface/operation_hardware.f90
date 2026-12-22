!=====================================================================!
! Module for the hardware: an incidence graph of processors (side A)
! and links (side B). A cable is a link of two processors; a switch
! or a node's shared memory is one link of many. Its costs are read
! through time and memory, and a cost on a partitioned problem by
! elapsed. The problem and the machine share one part relation: a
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
  use operation_field  , only : abstract_field

  implicit none

  private
  public :: hardware, images, PROCESSORS, LINKS

  integer, parameter :: PROCESSORS = GRAPH_SIDE_A, LINKS = GRAPH_SIDE_B

  type, abstract, extends(incidence_graph) :: hardware

   contains

     procedure(time_interface)  , deferred :: time      ! seconds one member takes for a cost
     procedure(memory_interface), deferred :: memory    ! bytes one processor stores
     procedure, non_overridable          :: capacity  ! bytes a problem split as z is may store
     procedure, non_overridable          :: elapsed   ! seconds a cost takes on z's share

  end type hardware

  abstract interface

     ! A processor: the operations at its rate. A link: its latency once
     ! an exchange, and the bytes at its bandwidth.
     function time_interface(this, side, member, c) result(t)
       import :: hardware, cost, dp, int64
       class(hardware), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64) , intent(in) :: member
       type(cost)     , intent(in) :: c
       real(dp)                    :: t
     end function time_interface

     function memory_interface(this, member) result(bytes)
       import :: hardware, dp, int64
       class(hardware), intent(in) :: this
       integer(int64) , intent(in) :: member
       real(dp)                    :: bytes
     end function memory_interface

  end interface

  !=====================================================================!
  ! Type that models the machine the program is started on: each image
  ! a processor, measured at the start, each processor its own part
  !=====================================================================!

  type, extends(hardware) :: images
   contains
     procedure :: count             => images_count
     procedure :: incident          => images_incident
     procedure :: num_parts         => images_num_parts
     procedure :: owner_part        => images_owner_part
     procedure :: owned             => images_owned
     procedure :: halo              => images_halo
     procedure :: inner             => images_inner
     procedure :: time              => images_time
     procedure :: memory            => images_memory
  end type images

contains

  !=====================================================================!
  ! The memory limit of the cost model: the bytes a problem split as z
  ! is may store whole, the least over the parts of the memory of the
  ! processors of the machine's same part over the part's share of the
  ! members of side A
  !=====================================================================!

  function capacity(this, z) result(bytes)

    class(hardware)      , intent(in) :: this
    class(abstract_field), intent(in) :: z
    real(dp)                          :: bytes

    integer(int64), allocatable :: hosts(:)
    real(dp)                    :: fraction, memory
    integer(int64)              :: part, p

    bytes = huge(1.0_dp)

    do part = 1, z % share % num_parts()

       hosts  = this % owned(PROCESSORS, part)
       memory = 0.0_dp
       do p = 1, size(hosts, kind = int64)
          memory = memory + this % memory(hosts(p))
       end do

       fraction = real(size(z % share % owned(GRAPH_SIDE_A, part)), dp) / real(z % share % count(GRAPH_SIDE_A), dp)
       bytes    = min(bytes, memory / fraction)

    end do

  end function capacity

  !=====================================================================!
  ! The time of a cost on the share z is split by: each part's share of
  ! the work, by the members of side A it owns, divided among the
  ! processors of the machine's same part; its halo exchanges, z's own
  ! cost of one, over the slowest link of those processors. The
  ! slowest part is the time; huge when the cost's bytes exceed the
  ! capacity
  !=====================================================================!

  function elapsed(this, c, z) result(t)

    class(hardware)      , intent(in) :: this
    type(cost)           , intent(in) :: c
    class(abstract_field), intent(in) :: z
    real(dp)                          :: t

    type(cost)                  :: work, exchange
    real(dp)                    :: fraction, part_time
    integer(int64), allocatable :: hosts(:), connections(:)
    integer(int64)              :: part, p, k

    t = huge(1.0_dp)
    if (c % bytes > this % capacity(z)) return
    t = 0.0_dp

    do part = 1, z % share % num_parts()

       ! The part's processors, and its share of the work among them
       hosts    = this % owned(PROCESSORS, part)
       fraction = real(size(z % share % owned(GRAPH_SIDE_A, part)), dp) / real(z % share % count(GRAPH_SIDE_A), dp)
       work     = cost(operations = fraction * c % operations / real(size(hosts), dp), &
            &          bytes      = fraction * c % bytes      / real(size(hosts), dp))

       ! Its halo, z's own cost of one exchange, as many as c makes
       exchange = z % cost(part)
       exchange % bytes     = exchange % bytes * real(c % exchanges, dp)
       exchange % exchanges = exchange % exchanges * c % exchanges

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

  function images_count(this, side) result(n)

    class(images), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64)              :: n

    n = 0
    error stop

  end function images_count

  function images_incident(this, side, member) result(members)

    class(images), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: member
    integer(int64), allocatable :: members(:)

    allocate(members(0))
    error stop

  end function images_incident


  function images_num_parts(this) result(n)

    class(images), intent(in) :: this
    integer(int64)              :: n

    n = 0
    error stop

  end function images_num_parts

  function images_owner_part(this, side, member) result(part)

    class(images), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: member
    integer(int64)              :: part

    part = 0
    error stop

  end function images_owner_part

  function images_owned(this, side, part) result(members)

    class(images), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))
    error stop

  end function images_owned

  function images_halo(this, side, part) result(members)

    class(images), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))
    error stop

  end function images_halo


  function images_inner(this, part) result(g)

    class(images), intent(in) :: this
    integer(int64) , intent(in) :: part
    class(incidence_graph), allocatable :: g

    error stop

  end function images_inner

  function images_time(this, side, member, c) result(t)

    class(images) , intent(in) :: this
    integer       , intent(in) :: side
    integer(int64), intent(in) :: member
    type(cost)    , intent(in) :: c
    real(dp)                   :: t

    t = 0.0_dp
    error stop

  end function images_time

  function images_memory(this, member) result(bytes)

    class(images) , intent(in) :: this
    integer(int64), intent(in) :: member
    real(dp)                   :: bytes

    bytes = 0.0_dp
    error stop

  end function images_memory

end module operation_hardware
