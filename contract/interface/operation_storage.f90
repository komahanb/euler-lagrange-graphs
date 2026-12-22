!=====================================================================!
! Module for the storage of the entries of a matrix. The Lagrangian
! adds its entries into a storage the solver owns and sized; each
! storage decides how the entries are stored, and reports what that
! costs. A block of the second partials is held in its form, by
! block_form; rows and columns are those of the block.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_storage

  use iso_fortran_env, only : dp => real64, int64
  use graph_incidence, only : incidence_graph
  use operation_cost , only : cost

  implicit none

  private
  public :: storage, block_form, dense, sparse, distributed, resident

  !=====================================================================!
  ! Type that models the storage of the entries of a matrix
  !=====================================================================!

  type, abstract :: storage

   contains

     procedure(reserve_interface) , deferred :: reserve    ! sized for a matrix of this size
     procedure(add_interface)     , deferred :: add        ! entry (row, column) += value
     procedure(complete_interface), deferred :: complete   ! after the last add
     procedure(cost_interface)    , deferred :: cost       ! of a matrix of this size

  end type storage

  abstract interface

     subroutine reserve_interface(this, rows, columns, entries)
       import :: storage, int64
       class(storage), intent(inout) :: this
       integer(int64), intent(in)    :: rows, columns, entries
     end subroutine reserve_interface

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

     function cost_interface(this, rows, columns, entries) result(c)
       import :: storage, cost, int64
       class(storage), intent(in) :: this
       integer(int64), intent(in) :: rows, columns, entries
       type(cost)                 :: c
     end function cost_interface

  end interface

  !=====================================================================!
  ! Type that models one block of a matrix in its form: dense or sparse
  ! when matrix is allocated; when not, zero if the block has no
  ! entries, matrix-free otherwise, applied by the action of the second
  ! partials
  !=====================================================================!

  type :: block_form
     class(storage), allocatable :: matrix
  end type block_form

  !=====================================================================!
  ! Type that models a dense matrix: one value an entry, every row
  ! by every column
  !=====================================================================!

  type, extends(storage) :: dense
     real(dp), allocatable :: values(:,:)
   contains
     procedure :: reserve  => dense_reserve
     procedure :: add      => dense_add
     procedure :: complete => dense_complete
     procedure :: cost     => dense_cost
  end type dense

  !=====================================================================!
  ! Type that models a sparse matrix: a value and its row and column
  ! an entry
  !=====================================================================!

  type, extends(storage) :: sparse
     integer(int64), allocatable :: rows(:), columns(:)
     real(dp)      , allocatable :: values(:)
   contains
     procedure :: reserve  => sparse_reserve
     procedure :: add      => sparse_add
     procedure :: complete => sparse_complete
     procedure :: cost     => sparse_cost
  end type sparse

  !=====================================================================!
  ! Type that models a sparse matrix whose rows are owned by the parts
  ! of a share: complete sends each entry of a row another part owns
  ! to it, one exchange more than a sparse matrix costs
  !=====================================================================!

  type, extends(sparse) :: distributed
     class(incidence_graph), pointer :: share => null()
   contains
     procedure :: complete => distributed_complete
     procedure :: cost     => distributed_cost
  end type distributed

  !=====================================================================!
  ! Type that models a sparse matrix on a device: complete moves its
  ! entries there, one exchange more than a sparse matrix costs
  !=====================================================================!

  type, extends(sparse) :: resident
   contains
     procedure :: complete => resident_complete
     procedure :: cost     => resident_cost
  end type resident

contains

  subroutine dense_reserve(this, rows, columns, entries)

    class(dense)      , intent(inout) :: this
    integer(int64), intent(in)    :: rows, columns, entries

    allocate(this % values(rows, columns), source = 0.0_dp)

  end subroutine dense_reserve

  subroutine dense_add(this, row, column, value)

    class(dense)      , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    this % values(row, column) = this % values(row, column) + value

  end subroutine dense_add

  subroutine dense_complete(this)

    class(dense), intent(inout) :: this

  end subroutine dense_complete

  function dense_cost(this, rows, columns, entries) result(c)

    class(dense)      , intent(in) :: this
    integer(int64), intent(in) :: rows, columns, entries
    type(cost)                 :: c

    c % bytes = real(rows, dp) * real(columns, dp) * real(storage_size(1.0_dp) / 8, dp)

  end function dense_cost

  subroutine sparse_reserve(this, rows, columns, entries)

    class(sparse)     , intent(inout) :: this
    integer(int64), intent(in)    :: rows, columns, entries

    allocate(this % rows(entries), this % columns(entries), this % values(entries))

  end subroutine sparse_reserve

  subroutine sparse_add(this, row, column, value)

    class(sparse)     , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    error stop

  end subroutine sparse_add

  subroutine sparse_complete(this)

    class(sparse), intent(inout) :: this

    error stop

  end subroutine sparse_complete

  function sparse_cost(this, rows, columns, entries) result(c)

    class(sparse)     , intent(in) :: this
    integer(int64), intent(in) :: rows, columns, entries
    type(cost)                 :: c

    c % bytes = real(entries, dp) * (real(storage_size(1.0_dp) / 8, dp) + 2 * real(storage_size(1_int64) / 8, dp))

  end function sparse_cost


  subroutine distributed_complete(this)

    class(distributed), intent(inout) :: this

    error stop

  end subroutine distributed_complete

  function distributed_cost(this, rows, columns, entries) result(c)

    class(distributed), intent(in) :: this
    integer(int64), intent(in) :: rows, columns, entries
    type(cost)                 :: c

    c = this % sparse % cost(rows, columns, entries)
    c % exchanges = c % exchanges + 1

  end function distributed_cost


  subroutine resident_complete(this)

    class(resident), intent(inout) :: this

    error stop

  end subroutine resident_complete

  function resident_cost(this, rows, columns, entries) result(c)

    class(resident)   , intent(in) :: this
    integer(int64), intent(in) :: rows, columns, entries
    type(cost)                 :: c

    c = this % sparse % cost(rows, columns, entries)
    c % exchanges = c % exchanges + 1

  end function resident_cost

end module operation_storage
