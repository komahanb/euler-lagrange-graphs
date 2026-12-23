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
! on the processors that part k of the machine owns.
!
! owned and halo follow one rule, which every concrete graph implements:
! owned(side, part) is the members of that side whose owner_part is the
! part; halo(side, part) is the members of the same side reached through
! the other side from the members the part owns, that another part
! owns. A concrete graph returns each as the slice it stores, made when
! its parts are set, so a call is proportional to the degree, with no
! scan.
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

     procedure(count_interface)         , deferred :: count            ! the number of members on one side
     procedure(incident_interface)      , deferred :: incident         ! the members incident on one member
     procedure(incidence_role_interface), deferred :: incidence_role   ! the role of one incidence, +1 or -1
     procedure(num_parts_interface)     , deferred :: num_parts        ! the number of parts
     procedure(owner_part_interface)    , deferred :: owner_part       ! the part that owns one member
     procedure(owned_interface)         , deferred :: owned            ! the members one part owns
     procedure(halo_interface)          , deferred :: halo             ! the members one part reads, another owns
     procedure(inner_interface)         , deferred :: inner            ! the graph of one part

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
     ! Interface for the members that one part owns, by the rule above:
     ! the members of that side whose owner_part is the part.
     !----------------------------------------------------------------!

     pure function owned_interface(this, side, part) result(members)

       import :: incidence_graph, int64

       class(incidence_graph), intent(in)  :: this
       integer               , intent(in)  :: side
       integer(int64)        , intent(in)  :: part
       integer(int64)        , allocatable :: members(:)

     end function owned_interface

     !----------------------------------------------------------------!
     ! Interface for the halo of one part, by the rule above: the
     ! members of the same side reached through the other side from the
     ! members the part owns, that another part owns.
     !----------------------------------------------------------------!

     pure function halo_interface(this, side, part) result(members)

       import :: incidence_graph, int64

       class(incidence_graph), intent(in)  :: this
       integer               , intent(in)  :: side
       integer(int64)        , intent(in)  :: part
       integer(int64)        , allocatable :: members(:)

     end function halo_interface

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

end module graph_incidence
