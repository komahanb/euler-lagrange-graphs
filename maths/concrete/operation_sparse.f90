!=====================================================================!
! Module for the sparse matrix, a kind of matrix: a value for each
! entry, with its row and its column.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_sparse

  use iso_fortran_env , only : dp => real64, int64
  use operation_memory, only : memory
  use operation_matrix, only : matrix

  implicit none

  private
  public :: sparse

  !=====================================================================!
  ! Type that models a sparse matrix: for each entry, a value with its
  ! row and column.
  !=====================================================================!

  type, extends(matrix) :: sparse
     integer(int64), allocatable :: rows(:)           ! the row of each entry
     integer(int64), allocatable :: columns(:)        ! the column of each entry
     real(dp)      , allocatable :: values(:)         ! the value of each entry
     integer(int64)              :: num_entries = 0   ! added since the last reserve
   contains
     procedure :: reserve  => sparse_reserve
     procedure :: add      => sparse_add
     procedure :: complete => sparse_complete
     procedure :: demand   => sparse_demand
  end type sparse

contains

  !=====================================================================!
  ! Sizes the sparse matrix afresh: a row, a column and a value for each
  ! entry.
  !=====================================================================!

  pure subroutine sparse_reserve(this, num_rows, num_columns, num_entries)

    class(sparse) , intent(inout) :: this
    integer(int64), intent(in)    :: num_rows, num_columns, num_entries

    if (allocated(this % values)) deallocate(this % rows, this % columns, this % values)

    allocate(this % rows(num_entries), this % columns(num_entries), this % values(num_entries))
    this % num_entries = 0

  end subroutine sparse_reserve

  !=====================================================================!
  ! Adds value to entry (row, column) of the sparse matrix.
  !=====================================================================!

  pure subroutine sparse_add(this, row, column, value)

    class(sparse) , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    if (this % num_entries == size(this % values)) error stop 'sparse_add: more entries are added than the structure has'

    this % num_entries                 = this % num_entries + 1
    this % rows(this % num_entries)    = row
    this % columns(this % num_entries) = column
    this % values(this % num_entries)  = value

  end subroutine sparse_add

  !=====================================================================!
  ! Completes the sparse matrix after the last add: only the entries
  ! that were added stay.
  !=====================================================================!

  pure subroutine sparse_complete(this)

    class(sparse), intent(inout) :: this

    this % rows    = this % rows(1:this % num_entries)
    this % columns = this % columns(1:this % num_entries)
    this % values  = this % values(1:this % num_entries)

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

end module operation_sparse
