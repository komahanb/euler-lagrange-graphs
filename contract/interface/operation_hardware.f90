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
  use operation_storage, only : dense

  implicit none

  private
  public :: hardware, images, PROCESSORS, LINKS

  integer, parameter :: PROCESSORS = GRAPH_SIDE_A, LINKS = GRAPH_SIDE_B

  type, abstract, extends(incidence_graph) :: hardware

   contains

     procedure(time_interface)  , deferred :: time      ! seconds one member takes for a cost
     procedure(memory_interface), deferred :: memory    ! bytes one processor stores
     procedure, non_overridable          :: elapsed   ! seconds a cost takes on a share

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
  ! The time of a cost on a share of a problem: each part's share of
  ! the work, by the members of side A it owns, divided among the
  ! processors of the machine's same part, its bytes within their
  ! memory; its halo, one value a member as a dense column, over the
  ! slowest link of those processors, once an exchange. The slowest
  ! part is the time; huge when a part does not fit in its memory
  !=====================================================================!

  function elapsed(this, c, share) result(t)

    class(hardware)       , intent(in) :: this
    type(cost)            , intent(in) :: c
    class(incidence_graph), intent(in) :: share
    real(dp)                           :: t

    type(dense)                 :: column
    type(cost)                  :: work, exchange
    real(dp)                    :: fraction, memory, part_time
    integer(int64), allocatable :: hosts(:), connections(:)
    integer(int64)              :: part, halo, p, k

    t = 0.0_dp

    do part = 1, share % num_parts()

       ! The part's processors, their memory, and the part's share
       hosts = this % owned(PROCESSORS, part)
       memory = 0.0_dp
       do p = 1, size(hosts, kind = int64)
          memory = memory + this % memory(hosts(p))
       end do
       fraction = real(size(share % owned(GRAPH_SIDE_A, part)), dp) / real(share % count(GRAPH_SIDE_A), dp)
       if (fraction * c % bytes > memory) then
          t = huge(1.0_dp)
          return
       end if

       ! Its work, divided among its processors
       work = cost(operations = fraction * c % operations / real(size(hosts), dp), &
            &      bytes      = fraction * c % bytes      / real(size(hosts), dp))

       ! Its halo, once an exchange
       halo     = size(share % halo(GRAPH_SIDE_A, part), kind = int64)
       exchange = column % cost(halo, 1_int64, halo)
       exchange % bytes     = exchange % bytes * real(c % exchanges, dp)
       exchange % exchanges = c % exchanges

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
