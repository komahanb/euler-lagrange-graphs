!=====================================================================!
! Module for a matrix: its entries, each at a row and a column. The
! Lagrangian adds its entries into a matrix that the solver owns and has
! sized. Each kind of matrix reports the bytes it holds: its demand on
! the memory model. matrix_block is one block of a matrix of blocks, in
! the kind that the solver chose for it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_matrix

  use iso_fortran_env , only : dp => real64, int64
  use operation_memory, only : memory

  implicit none

  private
  public :: matrix, matrix_block

  !=====================================================================!
  ! Type that models a matrix.
  !=====================================================================!

  type, abstract :: matrix

   contains

     procedure(reserve_interface) , deferred :: reserve    ! sizes the matrix
     procedure(add_interface)     , deferred :: add        ! entry (row, column) += value
     procedure(complete_interface), deferred :: complete   ! called after the last add
     procedure(demand_interface)  , deferred :: demand     ! bytes that the matrix holds

  end type matrix

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for sizing the matrix, of num_rows rows,
     ! num_columns columns and num_entries entries. A reserve replaces
     ! any earlier one, so the size of a matrix is always the one that
     ! its last reserve read from the structure, and none goes stale
     ! after an enrichment.
     !----------------------------------------------------------------!

     pure subroutine reserve_interface(this, num_rows, num_columns, num_entries)

       import :: matrix, int64

       class(matrix) , intent(inout) :: this
       integer(int64), intent(in)    :: num_rows, num_columns, num_entries

     end subroutine reserve_interface

     !----------------------------------------------------------------!
     ! Interface for adding value to entry (row, column).
     !----------------------------------------------------------------!

     pure subroutine add_interface(this, row, column, value)

       import :: matrix, dp, int64

       class(matrix) , intent(inout) :: this
       integer(int64), intent(in)    :: row, column
       real(dp)      , intent(in)    :: value

     end subroutine add_interface

     !----------------------------------------------------------------!
     ! Interface for completing the matrix after the last add.
     !----------------------------------------------------------------!

     pure subroutine complete_interface(this)

       import :: matrix

       class(matrix), intent(inout) :: this

     end subroutine complete_interface

     !----------------------------------------------------------------!
     ! Interface for the bytes held by a matrix of num_rows rows,
     ! num_columns columns and num_entries entries: the demand of the
     ! matrix on the memory model.
     !----------------------------------------------------------------!

     pure function demand_interface(this, num_rows, num_columns, num_entries) result(demand)

       import :: matrix, memory, int64

       class(matrix) , intent(in) :: this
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

  type :: matrix_block
     class(matrix), allocatable :: matrix   ! its entries; unallocated when zero or matrix-free
  end type matrix_block

end module operation_matrix
