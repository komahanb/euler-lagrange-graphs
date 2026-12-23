!=====================================================================!
! Module for the incidence graph G = (A, B, I): two sides of members
! and the oriented incidences between them. Each incidence joins one
! member of A to one member of B and has a role, +1 or -1 (AGENTS.md,
! Phase 1). Neither side is a vertex or an edge, and a member of either
! side may have any number of incidences: a boundary face has one, a
! switch has many.
!
! The contract reads two parts of this core: the incidences and the
! part relation. A whole graph is one part of itself. When the parts of
! a graph are graphs, inner returns the graph of each part, so graphs
! nest: a node of a cluster is a graph of cores, and a share of a
! problem is a graph of unknowns. A problem partitioned onto a machine
! shares the machine's part relation: part k of the problem is placed
! on the processors that part k of the machine owns. owned and halo are
! written once here, from owner_part and incident; a concrete graph
! states only its incidences and its owner_part.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module graph_incidence

  use iso_fortran_env, only : int64

  implicit none

  private
  public :: incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B

  ! The two sides of an incidence graph; neither is a vertex or an edge
  integer, parameter :: GRAPH_SIDE_A = 1   ! the first side of members
  integer, parameter :: GRAPH_SIDE_B = 2   ! the second side of members

  type, abstract :: incidence_graph

   contains

     procedure(count_interface)         , deferred        :: count            ! the number of members on one side
     procedure(incident_interface)      , deferred        :: incident         ! the members incident on one member
     procedure(incidence_role_interface), deferred        :: incidence_role   ! the role of one incidence, +1 or -1
     procedure(num_parts_interface)     , deferred        :: num_parts        ! the number of parts
     procedure(owner_part_interface)    , deferred        :: owner_part       ! the part that owns one member
     procedure                          , non_overridable :: owned            ! the members one part owns
     procedure                          , non_overridable :: halo             ! the members one part reads, another owns
     procedure(inner_interface)         , deferred        :: inner            ! the graph of one part

  end type incidence_graph

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the number of members on one side.
     !----------------------------------------------------------------!

     pure function count_interface(this, side) result(num_members)

       import :: incidence_graph, int64

       class(incidence_graph), intent(in) :: this
       integer               , intent(in) :: side
       integer(int64)                     :: num_members

     end function count_interface

     !----------------------------------------------------------------!
     ! Interface for the members of the other side that are incident on
     ! one member.
     !----------------------------------------------------------------!

     pure function incident_interface(this, side, member) result(members)

       import :: incidence_graph, int64

       class(incidence_graph), intent(in)  :: this
       integer               , intent(in)  :: side
       integer(int64)        , intent(in)  :: member
       integer(int64)        , allocatable :: members(:)

     end function incident_interface

     !----------------------------------------------------------------!
     ! Interface for the role of the incidence between a member of one
     ! side and a member of the other side incident on it: +1 or -1,
     ! the orientation or position of the incidence.
     !----------------------------------------------------------------!

     pure function incidence_role_interface(this, side, member, opposite_member) result(role)

       import :: incidence_graph, int64

       class(incidence_graph), intent(in) :: this
       integer               , intent(in) :: side
       integer(int64)        , intent(in) :: member, opposite_member
       integer                            :: role

     end function incidence_role_interface

     !----------------------------------------------------------------!
     ! Interface for the number of parts; one when the graph is whole.
     !----------------------------------------------------------------!

     pure function num_parts_interface(this) result(num_parts)

       import :: incidence_graph, int64

       class(incidence_graph), intent(in) :: this
       integer(int64)                     :: num_parts

     end function num_parts_interface

     !----------------------------------------------------------------!
     ! Interface for the part that owns one member.
     !----------------------------------------------------------------!

     pure function owner_part_interface(this, side, member) result(part)

       import :: incidence_graph, int64

       class(incidence_graph), intent(in) :: this
       integer               , intent(in) :: side
       integer(int64)        , intent(in) :: member
       integer(int64)                     :: part

     end function owner_part_interface

     !----------------------------------------------------------------!
     ! Interface for the graph of one part; unallocated at a leaf.
     !----------------------------------------------------------------!

     pure function inner_interface(this, part) result(graph)

       import :: incidence_graph, int64

       class(incidence_graph), intent(in)  :: this
       integer(int64)        , intent(in)  :: part
       class(incidence_graph), allocatable :: graph

     end function inner_interface

  end interface

contains

  !=====================================================================!
  ! The members of one side that one part owns: every member whose
  ! owner_part is that part. Written once, from owner_part.
  !=====================================================================!

  pure function owned(this, side, part) result(members)

    class(incidence_graph), intent(in)  :: this
    integer               , intent(in)  :: side
    integer(int64)        , intent(in)  :: part
    integer(int64)        , allocatable :: members(:)
    integer(int64)                      :: member

    members = pack([(member, member = 1, this % count(side))], &
         & [(this % owner_part(side, member) == part, member = 1, this % count(side))])

  end function owned

  !=====================================================================!
  ! The halo of one part on one side: the members of that side incident,
  ! through the other side, on the members that the part owns, and that
  ! another part owns. Written once, from owner_part and incident.
  !=====================================================================!

  pure function halo(this, side, part) result(members)

    class(incidence_graph), intent(in)  :: this
    integer               , intent(in)  :: side
    integer(int64)        , intent(in)  :: part
    integer(int64)        , allocatable :: members(:), entries(:), opposite_members(:)
    integer(int64)                      :: member, entry, opposite_member

    allocate(members(0))

    owned: do member = 1, this % count(side)

       if (this % owner_part(side, member) /= part) cycle

       entries = this % incident(side, member)

       incident: do entry = 1, size(entries, kind = int64)

          opposite_members = this % incident(merge(GRAPH_SIDE_B, GRAPH_SIDE_A, side == GRAPH_SIDE_A), entries(entry))
          members          = [members, pack(opposite_members, &
               & [(this % owner_part(side, opposite_members(opposite_member)) /= part .and. &
               & .not. any(members == opposite_members(opposite_member)), opposite_member = 1, size(opposite_members, kind = int64))])]

       end do incident
    end do owned

  end function halo

end module graph_incidence
