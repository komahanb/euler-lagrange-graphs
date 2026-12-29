!=====================================================================!
! Module for the sparse matrix, a kind of matrix: a value for each
! entry, with its row and its column, and its direct solve.
!
! The entries are added in any order. complete puts them column after
! column, and sums those of one place. The factors are P A Q = L U: Q
! orders the columns so that neighbours stand close together (the
! reverse order of Cuthill and McKee). P exchanges rows for a pivot of
! at least a tenth of the largest one, so an indefinite matrix, such as
! that of a Lagrangian, is factored safely; of such rows it takes one
! with the fewest entries. Each column of the factors is found by one
! sparse solve with those before it (Gilbert and Peierls).
!
! The rows are scaled to a largest entry of one first. solve corrects
! its answer with what is left of the right side, b - A x, until that
! no longer falls.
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
  ! row and column; and its factors, once it is factored.
  !=====================================================================!

  type, extends(matrix) :: sparse
     integer(int64), allocatable :: rows(:)           ! the row of each entry
     integer(int64), allocatable :: columns(:)        ! the column of each entry
     real(dp)      , allocatable :: values(:)         ! the value of each entry
     integer(int64)              :: num_entries = 0   ! added since the last reserve
     integer                     :: num_rows    = 0   ! as the last reserve gave it
     integer                     :: num_columns = 0   ! as the last reserve gave it
     integer       , allocatable :: first(:)          ! the first entry of each column, once complete

     ! The factors
     integer , allocatable :: order(:)                         ! the column that is factored k-th
     integer , allocatable :: pivot(:)                         ! the row of the k-th pivot
     real(dp), allocatable :: scale(:)                         ! of each row
     integer , allocatable :: lower_first(:), upper_first(:)   ! the first entry of each column
     integer , allocatable :: lower_row(:), upper_row(:)       ! the row of each entry
     real(dp), allocatable :: lower(:), upper(:)               ! the entries of each factor
   contains
     procedure          :: reserve       => sparse_reserve
     procedure          :: add           => sparse_add
     procedure          :: complete      => sparse_complete
     procedure          :: demand        => sparse_demand
     procedure          :: product       => sparse_product     ! A x
     procedure          :: magnitude     => sparse_magnitude   ! |A| |x|
     procedure          :: factor        => sparse_factor
     procedure          :: solve         => sparse_solve
     procedure, private :: substitute    => sparse_substitute
     procedure, private :: order_columns => sparse_order_columns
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
    this % num_rows    = int(num_rows)
    this % num_columns = int(num_columns)

  end subroutine sparse_reserve

  !=====================================================================!
  ! Adds value to entry (row, column) of the sparse matrix. One that is
  ! full takes twice its size.
  !=====================================================================!

  pure subroutine sparse_add(this, row, column, value)

    class(sparse) , intent(inout) :: this
    integer(int64), intent(in)    :: row, column
    real(dp)      , intent(in)    :: value

    growth: if (this % num_entries == size(this % values)) then

       this % rows    = [this % rows, spread(0_int64, 1, max(size(this % rows), 1))]
       this % columns = [this % columns, spread(0_int64, 1, max(size(this % columns), 1))]
       this % values  = [this % values, spread(0.0_dp, 1, max(size(this % values), 1))]

    end if growth

    this % num_entries                 = this % num_entries + 1
    this % rows(this % num_entries)    = row
    this % columns(this % num_entries) = column
    this % values(this % num_entries)  = value

  end subroutine sparse_add

  !=====================================================================!
  ! Puts the entries column after column, the rows of each column in
  ! their order, and sums those of one place. Two sorts by counting, by
  ! row and then by column, take a time proportional to the entries.
  !=====================================================================!

  pure subroutine sparse_complete(this)

    class(sparse), intent(inout) :: this
    integer                      :: place(this % num_entries), item, num_summed, column

    place = [(item, item = 1, int(this % num_entries))]
    call sort(this % rows, place)
    call sort(this % columns, place)

    this % rows    = this % rows(place)
    this % columns = this % columns(place)
    this % values  = this % values(place)

    num_summed = 0

    entries: do item = 1, size(place)

       previous_entry: if (num_summed > 0) then

          duplicate: if (this % rows(item) == this % rows(num_summed) .and. this % columns(item) == this % columns(num_summed)) then

             this % values(num_summed) = this % values(num_summed) + this % values(item)
             cycle entries

          end if duplicate

       end if previous_entry

       num_summed                 = num_summed + 1
       this % rows(num_summed)    = this % rows(item)
       this % columns(num_summed) = this % columns(item)
       this % values(num_summed)  = this % values(item)

    end do entries

    this % num_entries = num_summed
    this % rows        = this % rows(1:num_summed)
    this % columns     = this % columns(1:num_summed)
    this % values      = this % values(1:num_summed)

    if (allocated(this % first)) deallocate(this % first)

    allocate(this % first(this % num_columns + 1), source = 0)

    counts: do item = 1, num_summed
       this % first(this % columns(item) + 1) = this % first(this % columns(item) + 1) + 1
    end do counts

    this % first(1) = 1

    starts: do column = 1, this % num_columns
       this % first(column + 1) = this % first(column) + this % first(column + 1)
    end do starts

  contains

    !===================================================================!
    ! The places in the order of a key, equal keys as they were.
    !===================================================================!

    pure subroutine sort(key, place)

      integer(int64), intent(in)    :: key(:)
      integer       , intent(inout) :: place(:)
      integer                       :: start(max(this % num_rows, this % num_columns) + 1), sorted(size(place)), item, column

      start = 0

      count: do item = 1, size(place)
         start(key(place(item)) + 1) = start(key(place(item)) + 1) + 1
      end do count

      start(1) = 1

      sums: do column = 1, size(start) - 1
         start(column + 1) = start(column) + start(column + 1)
      end do sums

      move: do item = 1, size(place)

         column                = int(key(place(item)))
         sorted(start(column)) = place(item)
         start(column)         = start(column) + 1

      end do move

      place = sorted

    end subroutine sort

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
  ! The product of the matrix with x.
  !=====================================================================!

  pure function sparse_product(this, vector) result(image)

    class(sparse), intent(in) :: this
    real(dp)     , intent(in) :: vector(:)
    real(dp)                  :: image(size(vector))
    integer                   :: item

    image = 0.0_dp

    entries: do item = 1, int(this % num_entries)
       image(this % rows(item)) = image(this % rows(item)) + this % values(item) * vector(this % columns(item))
    end do entries

  end function sparse_product

  !=====================================================================!
  ! The size of the terms that each row of the product adds, before they
  ! cancel: the rounding of the product is that of these terms.
  !=====================================================================!

  pure function sparse_magnitude(this, vector) result(image)

    class(sparse), intent(in) :: this
    real(dp)     , intent(in) :: vector(:)
    real(dp)                  :: image(size(vector))
    integer                   :: item

    image = 0.0_dp

    entries: do item = 1, int(this % num_entries)
       image(this % rows(item)) = image(this % rows(item)) + abs(this % values(item) * vector(this % columns(item)))
    end do entries

  end function sparse_magnitude

  !=====================================================================!
  ! Orders the columns: from a column of least neighbours, each one's
  ! neighbours follow it, those of least neighbours first, and the whole
  ! is then reversed. A column that couples with far more than others,
  ! as that of a number that every law reads, joins all of them, so it
  ! is left to the end. The pattern of the matrix is symmetric.
  !=====================================================================!

  pure subroutine sparse_order_columns(this)

    class(sparse), intent(inout) :: this
    integer                      :: degree(this % num_rows), next(this % num_rows)
    logical                      :: placed(this % num_rows)
    integer                      :: head, tail, item, column, entry, start, least, trial, current, opening

    degree = this % first(2:) - this % first(:this % num_rows)
    placed = degree > 2 * sqrt(real(this % num_rows, dp))
    tail   = count(placed)
    head   = tail + 1

    next(:tail) = pack([(column, column = 1, this % num_rows)], placed)

    fill: do while (tail < this % num_rows)

       start = minloc(degree, dim = 1, mask = .not. placed)

       ! The last column reached from the first start is a better start
       ends: do trial = 1, 2

          tail = head - 1

          ! Places the start and all that are reached from it
          tail          = tail + 1
          next(tail)    = start
          placed(start) = .true.
          current       = tail

          queue: do while (current <= tail)

             opening = tail + 1

             neighbours: do entry = this % first(next(current)), this % first(next(current) + 1) - 1

                if (placed(this % rows(entry))) cycle neighbours

                tail                       = tail + 1
                next(tail)                 = int(this % rows(entry))
                placed(this % rows(entry)) = .true.

             end do neighbours

             ! Those of least neighbours first
             insertions: do item = opening + 1, tail

                least  = next(item)
                column = item - 1

                shift: do while (column >= opening)

                   if (degree(next(column)) <= degree(least)) exit shift

                   next(column + 1) = next(column)
                   column = column - 1

                end do shift

                next(column + 1) = least

             end do insertions

             current = current + 1

          end do queue

          next_start: if (trial == 1) then

             start                   = next(tail)
             placed(next(head:tail)) = .false.

          end if next_start

       end do ends

       head = tail + 1

    end do fill

    this % order = next(this % num_rows:1:-1)

  end subroutine sparse_order_columns

  !=====================================================================!
  ! Factors the matrix. singular is true when a column has no pivot
  ! above the rounding of its own entries.
  !=====================================================================!

  pure subroutine sparse_factor(this, singular)

    class(sparse), intent(inout) :: this
    logical      , intent(out)   :: singular
    integer      , allocatable   :: place(:)                        ! the pivot of each row, zero before it has one
    integer                      :: stack(this % num_rows), next(this % num_rows), last(this % num_rows), reached(this % num_rows)
    integer                      :: mark(this % num_rows), degree(this % num_rows)
    real(dp)                     :: column_values(this % num_rows), largest, size_of_column
    integer                      :: last_reached(this % num_rows)   ! the last entry that the search reads of a column, zero for all
    logical                      :: is_full                         ! whether no entry of a column is zero
    integer                      :: item, entry, row, column, top, depth, num_lower, num_upper, pivot_row

    call this % order_columns()

    allocate(place(this % num_rows), source = 0)

    if (allocated(this % scale)) deallocate(this % scale)

    allocate(this % scale(this % num_rows), source = 0.0_dp)

    degree = this % first(2:) - this % first(:this % num_rows)

    scales: do entry = 1, int(this % num_entries)
       this % scale(this % rows(entry)) = max(this % scale(this % rows(entry)), abs(this % values(entry)))
    end do scales

    where (this % scale > 0.0_dp)
       this % scale = 1.0_dp / this % scale
    elsewhere
       this % scale = 1.0_dp
    end where

    if (allocated(this % pivot)) deallocate(this % pivot, this % lower_first, this % upper_first)

    allocate(this % pivot(this % num_rows), this % lower_first(this % num_rows + 1), this % upper_first(this % num_rows + 1))
    this % lower_row = [integer ::]
    this % upper_row = [integer ::]
    this % lower     = [real(dp) ::]
    this % upper     = [real(dp) ::]
    call grow(this % lower_row, this % lower, 4 * int(this % num_entries) + this % num_rows)
    call grow(this % upper_row, this % upper, 4 * int(this % num_entries) + this % num_rows)

    num_lower     = 0
    num_upper     = 0
    mark          = 0
    column_values = 0.0_dp
    singular      = .false.

    columns: do item = 1, this % num_rows

       this % lower_first(item) = num_lower + 1
       this % upper_first(item) = num_upper + 1
       column                   = this % order(item)
       top                      = this % num_rows + 1

       ! The rows that the column reaches through the factors before it
       pattern: do entry = this % first(column), this % first(column + 1) - 1

          if (mark(this % rows(entry)) == item) cycle pattern

          depth          = 1
          stack(1)       = int(this % rows(entry))
          mark(stack(1)) = item
          next(1)        = start_of(stack(1))
          last(1)        = finish_of(stack(1))

          descent: do while (depth > 0)

             row = 0

             children: do while (next(depth) <= last(depth))

                row         = this % lower_row(next(depth))
                next(depth) = next(depth) + 1

                if (mark(row) /= item) exit children

                row = 0

             end do children

             child: if (row > 0) then

                depth        = depth + 1
                stack(depth) = row
                mark(row)    = item
                next(depth)  = start_of(row)
                last(depth)  = finish_of(row)

             else

                top          = top - 1
                reached(top) = stack(depth)
                depth        = depth - 1

             end if child

          end do descent
       end do pattern

       size_of_column = 0.0_dp

       scatter: do entry = this % first(column), this % first(column + 1) - 1

          column_values(this % rows(entry)) = this % values(entry) * this % scale(this % rows(entry))
          size_of_column                    = max(size_of_column, abs(column_values(this % rows(entry))))

       end do scatter

       ! The sparse solve with the lower factor
       eliminations: do entry = top, this % num_rows

          row = reached(entry)

          if (place(row) == 0 .or. column_values(row) == 0.0_dp) cycle eliminations

          associate (from => this % lower_first(place(row)), till => this % lower_first(place(row) + 1) - 1)
            call subtract(till - from + 1, this % lower_row(from:till), this % lower(from:till), column_values(row), column_values)
          end associate

       end do eliminations

       ! The largest entry of the rows without a pivot
       largest   = 0.0_dp
       pivot_row = 0

       pivots: do entry = top, this % num_rows

          row = reached(entry)

          candidate: if (place(row) == 0 .and. abs(column_values(row)) > largest) then

             largest   = abs(column_values(row))
             pivot_row = row

          end if candidate

       end do pivots

       singularity: if (pivot_row == 0 .or. largest <= epsilon(1.0_dp) * size_of_column) then

          singular = .true.
          return

       end if singularity

       ! The pivot: of the rows not much smaller, the one with the
       ! fewest entries, since a full row that is a pivot early fills
       ! all that follow. The diagonal is preferred, which keeps the
       ! order
       choices: do entry = top, this % num_rows

          row = reached(entry)

          if (place(row) == 0 .and. abs(column_values(row)) >= 0.1_dp * largest .and. degree(row) < degree(pivot_row)) pivot_row = row

       end do choices

       if (mark(column) == item .and. place(column) == 0 .and. abs(column_values(column)) >= 0.1_dp * largest .and. degree(column) <= degree(pivot_row)) pivot_row = column

       if (num_lower + this % num_rows > size(this % lower)) call grow(this % lower_row, this % lower, 2 * num_lower + this % num_rows)
       if (num_upper + this % num_rows > size(this % upper)) call grow(this % upper_row, this % upper, 2 * num_upper + this % num_rows)

       last_reached(item) = 0
       is_full            = .true.

       places: do entry = top, this % num_rows

          row = reached(entry)

          side: if (place(row) > 0) then

             num_upper                   = num_upper + 1
             this % upper_row(num_upper) = place(row)
             this % upper(num_upper)     = column_values(row)

          else if (row /= pivot_row .and. column_values(row) /= 0.0_dp) then

             num_lower                   = num_lower + 1
             this % lower_row(num_lower) = row
             this % lower(num_lower)     = column_values(row) / column_values(pivot_row)

          else if (row /= pivot_row) then
             is_full = .false.
          end if side

       end do places

       ! The search needs no more of an earlier column than its rows
       ! with a pivot, once the pivot of this one is a row of it: this
       ! column reaches the others, if none of its entries is zero
       shortenings: do entry = this % upper_first(item), num_upper

          column = this % upper_row(entry)

          if (last_reached(column) > 0 .or. .not. is_full) cycle shortenings

          associate (from => this % lower_first(column), till => this % lower_first(column + 1) - 1)

            call shorten(this % lower_row(from:till), this % lower(from:till), pivot_row, row)

            if (row > 0) last_reached(column) = from - 1 + row

          end associate

       end do shortenings

       ! The pivot is the last entry of its column of the upper factor
       num_upper                   = num_upper + 1
       this % upper_row(num_upper) = item
       this % upper(num_upper)     = column_values(pivot_row)
       this % pivot(item)          = pivot_row
       place(pivot_row)            = item
       this % lower_first(item + 1) = num_lower + 1
       this % upper_first(item + 1) = num_upper + 1
       column_values(reached(top:)) = 0.0_dp

    end do columns

  contains

    !===================================================================!
    ! The first entry of the lower factor for a row.
    !===================================================================!

    pure integer function start_of(row)

      integer, intent(in) :: row

      start_of = 1

      if (place(row) > 0) start_of = this % lower_first(place(row))

    end function start_of

    !===================================================================!
    ! The last entry of the lower factor for a row.
    !===================================================================!

    pure integer function finish_of(row)

      integer, intent(in) :: row

      finish_of = 0

      if (place(row) == 0) return

      finish_of = this % lower_first(place(row) + 1) - 1

      if (last_reached(place(row)) > 0) finish_of = last_reached(place(row))

    end function finish_of

    !===================================================================!
    ! Puts the rows of a column of the lower factor that have a pivot
    ! before the others, where the search ends, if the new pivot is one
    ! of them.
    !===================================================================!

    pure subroutine shorten(rows, lower, pivot_row, num_placed)

      integer , intent(inout) :: rows(:)
      real(dp), intent(inout) :: lower(:)
      integer , intent(in)    :: pivot_row
      integer , intent(out)   :: num_placed
      integer                 :: item, row
      real(dp)                :: weight

      num_placed = 0

      if (.not. any(rows == pivot_row)) return

      entries: do item = 1, size(rows)

         if (place(rows(item)) == 0 .and. rows(item) /= pivot_row) cycle entries

         num_placed        = num_placed + 1
         row               = rows(item)
         weight            = lower(item)
         rows(item)        = rows(num_placed)
         lower(item)       = lower(num_placed)
         rows(num_placed)  = row
         lower(num_placed) = weight

      end do entries

    end subroutine shorten

    !===================================================================!
    ! Subtracts a column of the lower factor, times a multiplier. Nearly
    ! all of the time of a factorization is spent here, so the arrays
    ! have their extent as an argument, and are read by their address.
    !===================================================================!

    pure subroutine subtract(num_values, rows, lower, multiplier, column_values)

      integer , intent(in)    :: num_values, rows(num_values)
      real(dp), intent(in)    :: lower(num_values), multiplier
      real(dp), intent(inout) :: column_values(*)
      integer                 :: item

      values: do item = 1, num_values
         column_values(rows(item)) = column_values(rows(item)) - lower(item) * multiplier
      end do values

    end subroutine subtract

    !===================================================================!
    ! More room for the entries of a factor.
    !===================================================================!

    pure subroutine grow(rows, weights, capacity)

      integer , allocatable, intent(inout) :: rows(:)
      real(dp), allocatable, intent(inout) :: weights(:)
      integer , intent(in)                 :: capacity
      integer , allocatable                :: more_rows(:)
      real(dp), allocatable                :: more_weights(:)

      allocate(more_rows(capacity), more_weights(capacity))
      more_rows(1:size(rows))       = rows
      more_weights(1:size(weights)) = weights
      call move_alloc(more_rows, rows)
      call move_alloc(more_weights, weights)

    end subroutine grow

  end subroutine sparse_factor

  !=====================================================================!
  ! One solve with the factors.
  !=====================================================================!

  pure function sparse_substitute(this, right_side) result(solution)

    class(sparse), intent(in) :: this
    real(dp)     , intent(in) :: right_side(:)
    real(dp)                  :: solution(size(right_side)), scaled_right_side(size(right_side)), ordered_solution(size(right_side))
    integer                   :: item, entry

    scaled_right_side = right_side * this % scale

    forward: do item = 1, this % num_rows

       ordered_solution(item) = scaled_right_side(this % pivot(item))

       lower_entries: do entry = this % lower_first(item), this % lower_first(item + 1) - 1
          scaled_right_side(this % lower_row(entry)) = scaled_right_side(this % lower_row(entry)) - this % lower(entry) * ordered_solution(item)
       end do lower_entries
    end do forward

    backward: do item = this % num_rows, 1, -1

       entry                  = this % upper_first(item + 1) - 1
       ordered_solution(item) = ordered_solution(item) / this % upper(entry)

       upper_entries: do entry = this % upper_first(item), this % upper_first(item + 1) - 2
          ordered_solution(this % upper_row(entry)) = ordered_solution(this % upper_row(entry)) - this % upper(entry) * ordered_solution(item)
       end do upper_entries
    end do backward

    solution(this % order) = ordered_solution

  end function sparse_substitute

  !=====================================================================!
  ! Solves A x = b with the factors, and corrects x with what is left of
  ! b until that no longer falls.
  !=====================================================================!

  pure function sparse_solve(this, right_side) result(solution)

    class(sparse), intent(in) :: this
    real(dp)     , intent(in) :: right_side(:)
    real(dp)                  :: solution(size(right_side)), better(size(right_side)), left(size(right_side))
    real(dp)                  :: before, now

    solution = this % substitute(right_side)
    left     = right_side - this % product(solution)
    before   = norm2(left)

    corrections: do

       better = solution + this % substitute(left)
       left   = right_side - this % product(better)
       now    = norm2(left)

       if (.not. now < before) exit corrections

       solution = better

       if (now > 0.5_dp * before) exit corrections

       before = now

    end do corrections

  end function sparse_solve

end module operation_sparse
