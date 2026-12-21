!=====================================================================!
! Module for the incidence graph, G = (A, B, I): two sides of members
! and the oriented incidences between them, one member of A and one
! of B with a role, +1 or -1 (AGENTS.md, Phase 1). Neither side is a
! vertex or an edge; a member of either side has any number of
! incidences, so a boundary face has one and a switch has many.
!
! This is the part of the core the contract reads: the incidences
! and the part relation. A graph whose parts are graphs returns each
! part's graph by inner, so graphs nest: a cluster's node is a graph
! of cores, and a share of a problem is a graph of unknowns.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module graph_incidence

  use iso_fortran_env, only : int64

  implicit none

  private
  public :: incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B

  integer, parameter :: GRAPH_SIDE_A = 1, GRAPH_SIDE_B = 2

  type, abstract :: incidence_graph

   contains

     procedure(count_interface), deferred :: count                ! the members of one side
     procedure(incident_interface), deferred :: incident          ! the members of the other side incident on one member
     procedure(has_part_relation_interface), deferred :: has_part_relation! whether the graph has parts
     procedure(num_parts_interface), deferred :: num_parts        ! the parts
     procedure(owner_part_interface), deferred :: owner_part      ! the part that owns one member
     procedure(owned_interface), deferred :: owned                ! the members one part owns
     procedure(halo_interface), deferred :: halo                  ! the members one part reads and another owns
     procedure(overlap_interface), deferred :: overlap            ! owned and halo together
     procedure(inner_interface), deferred :: inner                ! the graph of one part, unallocated at a leaf

  end type incidence_graph

  abstract interface

     function count_interface(this, side) result(n)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64)              :: n
     end function count_interface

     function incident_interface(this, side, member) result(members)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64) , intent(in) :: member
       integer(int64), allocatable :: members(:)
     end function incident_interface

     function has_part_relation_interface(this) result(parted)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       logical                     :: parted
     end function has_part_relation_interface

     function num_parts_interface(this) result(n)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       integer(int64)              :: n
     end function num_parts_interface

     function owner_part_interface(this, side, member) result(part)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64) , intent(in) :: member
       integer(int64)              :: part
     end function owner_part_interface

     function owned_interface(this, side, part) result(members)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64) , intent(in) :: part
       integer(int64), allocatable :: members(:)
     end function owned_interface

     function halo_interface(this, side, part) result(members)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64) , intent(in) :: part
       integer(int64), allocatable :: members(:)
     end function halo_interface

     function overlap_interface(this, side, part) result(members)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       integer        , intent(in) :: side
       integer(int64) , intent(in) :: part
       integer(int64), allocatable :: members(:)
     end function overlap_interface

     function inner_interface(this, part) result(g)
       import :: incidence_graph, int64
       class(incidence_graph), intent(in) :: this
       integer(int64) , intent(in) :: part
       class(incidence_graph), allocatable :: g
     end function inner_interface

  end interface

end module graph_incidence
