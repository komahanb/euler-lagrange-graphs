!=====================================================================!
! The laws of a structure, on the parts of a body: a fuselage, a left
! and a right wing, and a tail. One joint meets the fuselage and both
! wings, another the fuselage and the tail, and the tail has an outer
! boundary. The first two parts are on one processor and the rest on
! another.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_structure

  use iso_fortran_env, only : int64
  use graph_incidence, only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B
  use graph_structure, only : structure

  implicit none

  type(structure)                     :: body
  class(incidence_graph), allocatable :: portion
  integer(int64)                      :: member, opposite, item

  call body % construct([1_int64, 2_int64, 3_int64, 1_int64, 4_int64, 4_int64], &
       &                [1_int64, 1_int64, 1_int64, 2_int64, 2_int64, 3_int64], [1, -1, -1, 1, -1, 1], &
       &                [1_int64, 1_int64, 2_int64, 2_int64], [1_int64, 1_int64, 2_int64], 2_int64)

  if (body % count(GRAPH_SIDE_A) /= 4 .or. body % count(GRAPH_SIDE_B) /= 3) error stop ' FAIL : the members'

  if (any(body % incident(GRAPH_SIDE_B, 1_int64) /= [1, 2, 3])) error stop ' FAIL : a joint of three parts'

  if (size(body % incident(GRAPH_SIDE_B, 3_int64)) /= 1) error stop ' FAIL : an outer boundary has one part'

  ! The transpose: b is incident on a when a is incident on b, and the
  ! role is one from either side
  parts: do member = 1, body % count(GRAPH_SIDE_A)
     joints: do opposite = 1, body % count(GRAPH_SIDE_B)

        if (any(body % incident(GRAPH_SIDE_A, member) == opposite) .neqv. &
             & any(body % incident(GRAPH_SIDE_B, opposite) == member)) error stop ' FAIL : the transpose'

        if (.not. any(body % incident(GRAPH_SIDE_A, member) == opposite)) cycle joints

        if (body % incidence_role(GRAPH_SIDE_A, member, opposite) /= body % incidence_role(GRAPH_SIDE_B, opposite, member)) &
             & error stop ' FAIL : the role from either side'

     end do joints
  end do parts

  if (any(body % owned(GRAPH_SIDE_A, 2_int64) /= [3, 4])) error stop ' FAIL : the members a processor owns'

  if (any(body % halo(GRAPH_SIDE_A, 1_int64) /= [3, 4])) error stop ' FAIL : the halo of the joints'

  if (size(body % halo(GRAPH_SIDE_A, 2_int64)) /= 0) error stop ' FAIL : the halo of the outer boundary'

  if (any(body % halo(GRAPH_SIDE_B, 2_int64) /= [1, 2])) error stop ' FAIL : the halo of the parts'

  ! The structure of each processor, which is whole
  processors: do item = 1, body % num_parts()

     allocate(portion, source = body % inner(item))

     if (portion % count(GRAPH_SIDE_A) /= 2 .or. portion % num_parts() /= 1) error stop ' FAIL : the structure of one part'

     deallocate(portion)

  end do processors

  print '(a)', ' PASS : the laws of a structure, on the parts of a body'

end program test_structure
