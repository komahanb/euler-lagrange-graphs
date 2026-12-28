!=====================================================================!
! Module for the hardware: an incidence graph of processors (side A)
! and links (side B). A cable is a link between two processors; a
! switch, or the shared memory of a node, is one link among many
! processors.
!
! The hardware turns a cost into seconds: time on one member, and
! elapsed on a partitioned problem. It also supplies the memory model:
! capacity on one processor, and admits, which compares a demand with
! that capacity on every part.
!
! The problem and the machine share one part relation: part k of the
! problem is placed on the processors that part k of the machine owns.
! A processor that is itself a graph, such as a node of cores or a
! device, is the graph of its part, returned by inner.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_hardware

  use iso_fortran_env , only : dp => real64, int64
  use graph_incidence , only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B
  use operation_cost  , only : cost
  use operation_memory, only : memory
  use operation_field , only : field

  implicit none

  private
  public :: hardware, PROCESSORS, LINKS

  ! The two sides of the hardware, an incidence graph
  integer, parameter :: PROCESSORS = GRAPH_SIDE_A   ! side A: the processors
  integer, parameter :: LINKS      = GRAPH_SIDE_B   ! side B: the links among them

  type, abstract, extends(incidence_graph) :: hardware

   contains

     procedure(time_interface)    , deferred        :: time       ! seconds that one member takes for a cost
     procedure(capacity_interface), deferred        :: capacity   ! bytes that one processor can hold
     procedure                    , non_overridable :: admits     ! whether a demand fits on every part
     procedure                    , non_overridable :: elapsed    ! seconds that a cost takes on the solution's share

  end type hardware

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the seconds that one member takes for a cost,
     ! expense. A processor performs the operations at its rate. A link
     ! pays its latency once for each exchange, and sends the bytes of
     ! the exchange at its bandwidth.
     !----------------------------------------------------------------!

     pure function time_interface(this, side, member, expense) result(seconds)

       import :: hardware, cost, dp, int64

       class(hardware), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64) , intent(in) :: member
       type(cost)     , intent(in) :: expense
       real(dp)                    :: seconds

     end function time_interface

     !----------------------------------------------------------------!
     ! Interface for the bytes that one processor can hold: the supply
     ! of the memory model.
     !----------------------------------------------------------------!

     pure function capacity_interface(this, member) result(bytes)

       import :: hardware, dp, int64

       class(hardware), intent(in) :: this
       integer(int64) , intent(in) :: member
       real(dp)                    :: bytes

     end function capacity_interface

  end interface

contains

  !=====================================================================!
  ! The test of the memory model. On every part of the solution's
  ! share, the demand on the part is its share of the bytes of the
  ! matrices, by the members of side A it owns, plus, for each field of
  ! the demand, the values that it owns, one for each side-A member
  ! that the part owns, and its halo, which is what one exchange of the
  ! solution's halo sends. The side-A members are every unknown field's
  ! values, each numbered from the basis of its own manifold
  ! (structure), so a design on its own manifold is counted by its own
  ! basis. The demand must fit within the capacity of the processors of
  ! the same part of the machine.
  !=====================================================================!

  pure function admits(this, demand, solution) result(fits)

    class(hardware), intent(in)  :: this
    type(memory)   , intent(in)  :: demand
    class(field)   , intent(in)  :: solution
    logical                      :: fits
    type(cost)                   :: halo
    real(dp)                     :: fraction, supply, values
    integer(int64) , allocatable :: hosts(:)
    integer(int64)               :: part, host

    fits = .true.

    parts: do part = 1, solution % share % num_parts()

       ! The supply: the capacity of the part's processors
       hosts  = this % owned(PROCESSORS, part)
       supply = 0.0_dp

       capacities: do host = 1, size(hosts, kind = int64)
          supply = supply + this % capacity(hosts(host))
       end do capacities

       ! The demand on the part: its share of the matrices, the values
       ! of each field that it owns, one for each side-A member of the
       ! share, and the halo of each field
       fraction = real(size(solution % share % owned(GRAPH_SIDE_A, part)), dp) / real(solution % share % count(GRAPH_SIDE_A), dp)
       values   = real(size(solution % share % owned(GRAPH_SIDE_A, part)), dp) * real(storage_size(1.0_dp) / 8, dp)
       halo     = solution % cost(part)

       exceed_supply: if (fraction * demand % bytes + real(demand % num_fields, dp) * (values + halo % bytes) > supply) then

          fits = .false.
          return

       end if exceed_supply

    end do parts

  end function admits

  !=====================================================================!
  ! The time of a cost, expense, on the share that the solution is
  ! split by. The share of the operations of each part, by the members
  ! of side A it owns, is divided among the processors of the same part
  ! of the machine. Each exchange of the part sends the solution's halo
  ! on the part and the bytes of expense itself, over the slowest link
  ! among those processors. The time of the slowest part is the elapsed
  ! time.
  !=====================================================================!

  pure function elapsed(this, expense, solution) result(seconds)

    class(hardware), intent(in)  :: this
    type(cost)     , intent(in)  :: expense
    class(field)   , intent(in)  :: solution
    real(dp)                     :: seconds
    type(cost)                   :: work, exchange
    real(dp)                     :: fraction, part_time
    integer(int64) , allocatable :: hosts(:), connections(:)
    integer(int64)               :: part, host, connection

    seconds = 0.0_dp

    parts: do part = 1, solution % share % num_parts()

       ! The part's processors, and its share of the operations
       hosts    = this % owned(PROCESSORS, part)
       fraction = real(size(solution % share % owned(GRAPH_SIDE_A, part)), dp) / real(solution % share % count(GRAPH_SIDE_A), dp)
       work     = cost(num_operations = fraction * expense % num_operations / real(size(hosts), dp))

       ! Its exchanges, each sending the solution's halo on the part
       ! and the bytes of expense
       exchange                 = solution % cost(part)
       exchange % num_exchanges = expense % num_exchanges
       exchange % bytes         = exchange % bytes + expense % bytes

       part_time = 0.0_dp

       timings: do host = 1, size(hosts, kind = int64)

          part_time   = max(part_time, this % time(PROCESSORS, hosts(host), work))
          connections = this % incident(PROCESSORS, hosts(host))

          exchanges: do connection = 1, size(connections, kind = int64)
             part_time = max(part_time, this % time(PROCESSORS, hosts(host), work) &
                  & + this % time(LINKS, connections(connection), exchange))
          end do exchanges
       end do timings

       seconds = max(seconds, part_time)

    end do parts

  end function elapsed

end module operation_hardware
