!=====================================================================!
! Module for the storage of the entries of a matrix. The Lagrangian
! adds its entries into a storage that the solver owns and has sized.
! Each storage decides how its entries are stored, and reports the
! bytes it holds: its demand on the memory model. block_form stores a
! block of the second partials in its form, in the block's own rows and
! columns.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_storage

  use iso_fortran_env , only : dp => real64, int64
  use graph_incidence , only : incidence_graph
  use operation_memory, only : memory

  implicit none

  private
  public :: storage, block_form, dense, sparse, distributed, resident

  !=====================================================================!
  ! Type that models the storage of the entries of a matrix.
  !=====================================================================!

  type, abstract :: storage

   contains

     procedure(reserve_interface) , deferred :: reserve    ! sizes the storage for a matrix
     procedure(add_interface)     , deferred :: add        ! entry (row, column) += value
     procedure(complete_interface), deferred :: complete   ! called after the last add
     procedure(demand_interface)  , deferred :: demand     ! bytes stored for a matrix

  end type storage

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for sizing the storage for a matrix of num_rows rows,
     ! num_columns columns and num_entries entries.
     !----------------------------------------------------------------!

     pure subroutine reserve_interface(this, num_rows, num_columns, num_entries)

       import :: storage, int64

       class(storage), intent(inout) :: this
       integer(int64), intent(in)    :: num_rows, num_columns, num_entries

     end subroutine reserve_interface

     !----------------------------------------------------------------!
     ! Interface for adding value to entry (row, column).
     !----------------------------------------------------------------!

     pure subroutine add_interface(this, row, column, value)

       import :: storage, dp, int64

       class(storage), intent(inout) :: this
       integer(int64), intent(in)    :: row, column
       real(dp)      , intent(in)    :: value

     end subroutine add_interface

     !----------------------------------------------------------------!
     ! Interface for completing the storage after the last add.
     !----------------------------------------------------------------!

     pure subroutine complete_interface(this)

       import :: storage

       class(storage), intent(inout) :: this

     end subroutine complete_interface

     !----------------------------------------------------------------!
     ! Interface for the bytes stored for a matrix of num_rows rows,
     ! num_columns columns and num_entries entries: the demand of the
     ! storage on the memory model.
     !----------------------------------------------------------------!

     pure function demand_interface(this, num_rows, num_columns, num_entries) result(demand)

       import :: storage, memory, int64

       class(storage), intent(in) :: this
       integer(int64), intent(in) :: num_rows, num_columns, num_entries
       type(memory)               :: demand

     end function demand_interface

  end interface

  !=====================================================================!
  ! Type that models one block of a matrix in its form. When matrix is
  ! allocated, the block is dense or sparse. When it is not, the block
  ! is zero if it has no entries, and matrix-free otherwise, applied
  ! through the action of the second partials.
  !=====================================================================!

  type :: block_form
     class(storage), allocatable :: matrix   ! its storage; unallocated when zero or matrix-free
  end type block_form

  !=====================================================================!
  ! Type that models a dense matrix: one value for every row and every
  ! column.
  !=====================================================================!

  type, extends(storage) :: dense
     real(dp), allocatable :: values(:,:)   ! the value of every row and column
   contains
     procedure :: reserve  => dense_reserve
     procedure :: add      => dense_add
     procedure :: complete => dense_complete
     procedure :: demand   => dense_demand
  end type dense

  !=====================================================================!
  ! Type that models a sparse matrix: for each entry, a value with its
  ! row and column.
  !=====================================================================!

  type, extends(storage) :: sparse
     integer(int64), allocatable :: rows(:)      ! the row of each entry
     integer(int64), allocatable :: columns(:)   ! the column of each entry
     real(dp)      , allocatable :: values(:)    ! the value of each entry
   contains
     procedure :: reserve  => sparse_reserve
     procedure :: add      => sparse_add
     procedure :: complete => sparse_complete
     procedure :: demand   => sparse_demand
  end type sparse

  !=====================================================================!
  ! Type that models a sparse matrix whose rows are owned by the parts
  ! of a share. complete sends each entry of a row that another part
  ! owns to that part, in one exchange, which the solver that completes
  ! it counts.
  !=====================================================================!

  type, extends(sparse) :: distributed
     class(incidence_graph), pointer :: share => null()   ! the share whose parts own the rows
   contains
     procedure :: complete => distributed_complete
  end type distributed

  !=====================================================================!
  ! Type that models a sparse matrix on a device. complete moves its
  ! entries to the device in one exchange, which the solver that
  ! completes it counts.
  !=====================================================================!

  type, extends(sparse) :: resident
   contains
     procedure :: complete => resident_complete
  end type resident

contains

  !=====================================================================!
  ! Sizes the dense matrix, every row by every column, at zero.
  !=====================================================================!

  pure subroutine dense_reserve(this, num_rows, num_columns, num_entries)

    class(dense)  , intent(inout) :: this
    integer(int64), intent(in)    :: num_rows, num_columns, num_entries

    allocate(this % values(num_rows, num_columns), source = 0.0_dp)

  end subroutine dense_reserve

  !=====================================================================!
  ! Adds value to entry (row, column) of the dense matrix.
  !=====================================================================!

  pure subroutine dense_add(this, row, column, value)

    class(dense)  , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    this % values(row, column) = this % values(row, column) + value

  end subroutine dense_add

  !=====================================================================!
  ! A dense matrix is complete after the last add.
  !=====================================================================!

  pure subroutine dense_complete(this)

    class(dense), intent(inout) :: this

  end subroutine dense_complete

  !=====================================================================!
  ! The bytes of a dense matrix: one value for every row and every
  ! column.
  !=====================================================================!

  pure function dense_demand(this, num_rows, num_columns, num_entries) result(demand)

    class(dense)  , intent(in) :: this
    integer(int64), intent(in) :: num_rows, num_columns, num_entries
    type(memory)               :: demand

    demand % bytes = real(num_rows, dp) * real(num_columns, dp) * real(storage_size(1.0_dp) / 8, dp)

  end function dense_demand

  !=====================================================================!
  ! Sizes the sparse matrix: a row, a column and a value for each entry.
  !=====================================================================!

  pure subroutine sparse_reserve(this, num_rows, num_columns, num_entries)

    class(sparse) , intent(inout) :: this
    integer(int64), intent(in)    :: num_rows, num_columns, num_entries

    allocate(this % rows(num_entries), this % columns(num_entries), this % values(num_entries))

  end subroutine sparse_reserve

  !=====================================================================!
  ! Adds value to entry (row, column) of the sparse matrix.
  !=====================================================================!

  pure subroutine sparse_add(this, row, column, value)

    class(sparse) , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    error stop 'sparse_add: its body is not written yet; the interface states only its contract'

  end subroutine sparse_add

  !=====================================================================!
  ! Completes the sparse matrix after the last add.
  !=====================================================================!

  pure subroutine sparse_complete(this)

    class(sparse), intent(inout) :: this

    error stop 'sparse_complete: its body is not written yet; the interface states only its contract'

  end subroutine sparse_complete

  !=====================================================================!
  ! The bytes of a sparse matrix: a value, a row and a column for each
  ! entry.
  !=====================================================================!

  pure function sparse_demand(this, num_rows, num_columns, num_entries) result(demand)

    class(sparse) , intent(in) :: this
    integer(int64), intent(in) :: num_rows, num_columns, num_entries
    type(memory)               :: demand

    demand % bytes = real(num_entries, dp) * (real(storage_size(1.0_dp) / 8, dp) + 2 * real(storage_size(1_int64) / 8, dp))

  end function sparse_demand

  !=====================================================================!
  ! Completes the distributed matrix: each entry of a row that another
  ! part owns is sent to that part, in one exchange.
  !=====================================================================!

  pure subroutine distributed_complete(this)

    class(distributed), intent(inout) :: this

    error stop 'distributed_complete: its body is not written yet; the interface states only its contract'

  end subroutine distributed_complete

  !=====================================================================!
  ! Completes the resident matrix: its entries are moved to the device,
  ! in one exchange.
  !=====================================================================!

  pure subroutine resident_complete(this)

    class(resident), intent(inout) :: this

    error stop 'resident_complete: its body is not written yet; the interface states only its contract'

  end subroutine resident_complete

end module operation_storage
