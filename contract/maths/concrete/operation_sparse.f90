!=====================================================================!
! Module for the sparse matrix, a storage of a value for each entry,
! with its row and its column.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_sparse

  use iso_fortran_env  , only : dp => real64, int64
  use operation_memory , only : memory
  use operation_storage, only : storage

  implicit none

  private
  public :: sparse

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

end module operation_sparse
