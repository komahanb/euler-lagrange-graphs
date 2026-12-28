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
  use operation_memory, only : memory

  implicit none

  private
  public :: storage, block_form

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
     ! num_columns columns and num_entries entries. A reserve replaces
     ! any earlier one, so the size of a storage is always the one that
     ! its last reserve read from the structure, and none goes stale
     ! after an enrichment.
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

end module operation_storage
