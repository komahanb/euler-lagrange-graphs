!=====================================================================!
! Module for the storage of the entries of a matrix. The Lagrangian
! adds its entries into a storage the solver owns and sized; each
! storage decides how the entries are stored. Rows and columns are
! the whole numbering of the Lagrangian's unknowns: block a's rows
! follow the extents of the blocks before it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_storage

  use iso_fortran_env, only : dp => real64, int64
  use graph_incidence, only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B

  implicit none

  private
  public :: storage, dense, sparse, distributed, resident, pattern, UNKNOWNS, ENTRIES

  integer, parameter :: UNKNOWNS = GRAPH_SIDE_A, ENTRIES = GRAPH_SIDE_B

  !=====================================================================!
  ! Type that models the storage of the entries of a matrix
  !=====================================================================!

  type, abstract :: storage

   contains

     procedure(add_interface)     , deferred :: add        ! entry (row, column) += value
     procedure(complete_interface), deferred :: complete   ! after the last add

  end type storage

  abstract interface

     subroutine add_interface(this, row, column, value)
       import :: storage, dp, int64
       class(storage), intent(inout) :: this
       integer(int64), intent(in)    :: row, column
       real(dp)      , intent(in)    :: value
     end subroutine add_interface

     subroutine complete_interface(this)
       import :: storage
       class(storage), intent(inout) :: this
     end subroutine complete_interface

  end interface

  !=====================================================================!
  ! Type that models a dense matrix
  !=====================================================================!

  type, extends(storage) :: dense
     real(dp), allocatable :: values(:,:)
   contains
     procedure :: add      => dense_add
     procedure :: complete => dense_complete
  end type dense

  !=====================================================================!
  ! Type that models a sparse matrix, its entries in rows and columns
  !=====================================================================!

  type, extends(storage) :: sparse
     integer(int64), allocatable :: rows(:), columns(:)
     real(dp)      , allocatable :: values(:)
   contains
     procedure :: add      => sparse_add
     procedure :: complete => sparse_complete
  end type sparse

  !=====================================================================!
  ! Type that models a matrix whose rows are owned by the parts of a
  ! share: an entry of a row another part owns is sent to it at
  ! complete
  !=====================================================================!

  type, extends(storage) :: distributed
     class(incidence_graph), pointer :: share => null()
   contains
     procedure :: add      => distributed_add
     procedure :: complete => distributed_complete
  end type distributed

  !=====================================================================!
  ! Type that models a matrix on a device: its entries are moved to
  ! the device at complete
  !=====================================================================!

  type, extends(storage) :: resident

   contains
     procedure :: add      => resident_add
     procedure :: complete => resident_complete
  end type resident

  !=====================================================================!
  ! Type that models where the entries are: after complete, graph is
  ! the incidence graph of the unknowns (UNKNOWNS) and the entries
  ! (ENTRIES), the problem graph a partitioner reads
  !=====================================================================!

  type, extends(storage) :: pattern
     class(incidence_graph), allocatable :: graph
   contains
     procedure :: add      => pattern_add
     procedure :: complete => pattern_complete
  end type pattern

contains

  subroutine dense_add(this, row, column, value)

    class(dense)      , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    this % values(row, column) = this % values(row, column) + value

  end subroutine dense_add

  subroutine dense_complete(this)

    class(dense), intent(inout) :: this



  end subroutine dense_complete

  subroutine sparse_add(this, row, column, value)

    class(sparse)     , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    error stop

  end subroutine sparse_add

  subroutine sparse_complete(this)

    class(sparse), intent(inout) :: this



  end subroutine sparse_complete

  subroutine distributed_add(this, row, column, value)

    class(distributed), intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    error stop

  end subroutine distributed_add

  subroutine distributed_complete(this)

    class(distributed), intent(inout) :: this

    error stop

  end subroutine distributed_complete

  subroutine resident_add(this, row, column, value)

    class(resident)   , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    error stop

  end subroutine resident_add

  subroutine resident_complete(this)

    class(resident), intent(inout) :: this

    error stop

  end subroutine resident_complete

  subroutine pattern_add(this, row, column, value)

    class(pattern)    , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    error stop

  end subroutine pattern_add

  subroutine pattern_complete(this)

    class(pattern), intent(inout) :: this

    error stop

  end subroutine pattern_complete

end module operation_storage
