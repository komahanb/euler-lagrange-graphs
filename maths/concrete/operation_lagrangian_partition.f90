!=====================================================================!
! The partition of a problem onto a machine, written once for every
! partitioner.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_lagrangian) operation_lagrangian_partition

  use graph_incidence, only : GRAPH_SIDE_A, GRAPH_SIDE_B
  use graph_structure, only : structure

  implicit none

contains

  !=====================================================================!
  ! The problem with its part relation: each member of side A has the
  ! part of the machine that owners gives it, and each member of side B
  ! the part of the first member of A on it, the row of an entry. The
  ! cost model and the memory model read the parts of the problem beside
  ! those of the machine, so they are the processors, not the blocks.
  !
  ! On several processors each part is partitioned in the same way onto
  ! the graph of its processor; that is not written yet.
  !=====================================================================!

  module impure function partition(this, problem, machine) result(parted)

    class(partitioner)    , intent(in)  :: this
    class(incidence_graph), intent(in)  :: problem
    class(hardware)       , intent(in)  :: machine
    class(incidence_graph), allocatable :: parted
    integer(int64)        , allocatable :: owner(:), owner_b(:), member_a(:), member_b(:), members(:)
    integer               , allocatable :: role(:)
    integer(int64)                      :: joint, item

    call this % owners(problem, machine, owner)
    allocate(owner_b(problem % count(GRAPH_SIDE_B)), member_a(0), member_b(0), role(0))

    joints: do joint = 1, size(owner_b)

       members        = problem % incident(GRAPH_SIDE_B, joint)
       owner_b(joint) = owner(members(1))
       member_a       = [member_a, members]
       member_b       = [member_b, 0 * members + joint]
       role           = [role, (problem % incidence_role(GRAPH_SIDE_B, joint, members(item)), item = 1, size(members))]

    end do joints

    allocate(structure :: parted)

    select type (parted)
    class is (structure)
       call parted % construct(member_a, member_b, role, owner, owner_b, machine % num_parts())
    end select

  end function partition

end submodule operation_lagrangian_partition
