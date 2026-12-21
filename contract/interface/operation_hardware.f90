!=====================================================================!
! Module for the hardware: an incidence graph of processors (side A)
! and links (side B). A cable is a link of two processors; a switch
! or a node's shared memory is one link of many. Its costs are read
! through time and memory; a processor that is itself a graph, a
! node of cores or a device, is the graph of its part, inner.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_hardware

  use iso_fortran_env, only : dp => real64, int64
  use graph_incidence, only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B
  use operation_cost , only : cost

  implicit none

  private
  public :: hardware, images, PROCESSORS, LINKS

  integer, parameter :: PROCESSORS = GRAPH_SIDE_A, LINKS = GRAPH_SIDE_B

  type, abstract, extends(incidence_graph) :: hardware

   contains

     procedure(time_interface)  , deferred :: time     ! seconds one member takes for a cost
     procedure(memory_interface), deferred :: memory   ! bytes one processor stores

  end type hardware

  abstract interface

     ! A processor: the operations at its rate. A link: its latency and
     ! the bytes at its bandwidth.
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
     procedure :: has_part_relation => images_has_part_relation
     procedure :: num_parts         => images_num_parts
     procedure :: owner_part        => images_owner_part
     procedure :: owned             => images_owned
     procedure :: halo              => images_halo
     procedure :: overlap           => images_overlap
     procedure :: inner             => images_inner
     procedure :: time              => images_time
     procedure :: memory            => images_memory
  end type images

contains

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

  function images_has_part_relation(this) result(parted)

    class(images), intent(in) :: this
    logical                     :: parted

    parted = .false.
    error stop

  end function images_has_part_relation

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

  function images_overlap(this, side, part) result(members)

    class(images), intent(in) :: this
    integer        , intent(in) :: side
    integer(int64) , intent(in) :: part
    integer(int64), allocatable :: members(:)

    allocate(members(0))
    error stop

  end function images_overlap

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
