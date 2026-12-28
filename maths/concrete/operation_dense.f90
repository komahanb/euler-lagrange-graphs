!=====================================================================!
! Module for the dense matrix, a storage of one value for every row and
! every column.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_dense

  use iso_fortran_env  , only : dp => real64, int64
  use operation_memory , only : memory
  use operation_storage, only : storage

  implicit none

  private
  public :: dense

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

contains

  !=====================================================================!
  ! Sizes the dense matrix afresh, every row by every column, at zero.
  !=====================================================================!

  pure subroutine dense_reserve(this, num_rows, num_columns, num_entries)

    class(dense)  , intent(inout) :: this
    integer(int64), intent(in)    :: num_rows, num_columns, num_entries

    if (allocated(this % values)) deallocate(this % values)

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

end module operation_dense
