!=====================================================================!
! Module for the sparse matrix and its direct solve.
!
! The entries of a matrix are added in any order, and those of one place
! are summed. complete puts them column after column. The factors are
! P A Q = L U: Q orders the columns so that neighbours stand close
! together (the reverse order of Cuthill and McKee), and P exchanges
! rows for the largest pivot, so an indefinite matrix, such as that of a
! Lagrangian, is factored safely. Each column of the factors is found by
! one sparse solve with those before it (Gilbert and Peierls).
!
! The rows are scaled to a largest entry of one first. solve corrects
! its answer with what is left of the right side, b - A x, until that
! no longer falls.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_sparse_matrix

  use iso_fortran_env, only : dp => real64

  implicit none

  private
  public :: sparse_matrix

  !=====================================================================!
  ! Type that models a sparse matrix of n rows and n columns, and its
  ! factors once it is factored.
  !=====================================================================!

  type :: sparse_matrix

     integer               :: num_rows    = 0     ! and of columns
     integer               :: num_entries = 0     ! in use, of those allocated
     integer , allocatable :: row(:), column(:)   ! of the entries, as they are added
     real(dp), allocatable :: weight(:)           ! of the entries, as they are added
     integer , allocatable :: first(:)            ! the first entry of each column, once complete

     ! The factors
     integer , allocatable :: order(:)                         ! the column that is factored k-th
     integer , allocatable :: pivot(:)                         ! the row of the k-th pivot
     real(dp), allocatable :: scale(:)                         ! of each row
     integer , allocatable :: lower_first(:), upper_first(:)   ! the first entry of each column
     integer , allocatable :: lower_row(:), upper_row(:)       ! the row of each entry
     real(dp), allocatable :: lower(:), upper(:)               ! the entries of each factor

   contains

     procedure          :: add         ! entries, at rows and columns
     procedure          :: complete    ! sum the entries of one place
     procedure          :: product     ! A x
     procedure          :: magnitude   ! |A| |x|
     procedure          :: factor
     procedure          :: solve
     procedure, private :: substitute
     procedure, private :: order_columns

  end type sparse_matrix

contains

  !=====================================================================!
  ! Adds a block of entries, a weight at each row and column.
  !=====================================================================!

  pure subroutine add(this, rows, columns, weights)

    class(sparse_matrix), intent(inout) :: this
    integer             , intent(in)    :: rows(:), columns(:)
    real(dp)            , intent(in)    :: weights(:,:)
    integer                             :: column, item, capacity

    if (.not. allocated(this % row)) allocate(this % row(64), this % column(64), this % weight(64))

    capacity = size(this % row)

    growth: if (this % num_entries + size(weights) > capacity) then

       capacity      = max(2 * capacity, this % num_entries + size(weights))
       this % row    = [this % row(1:this % num_entries), spread(0, 1, capacity - this % num_entries)]
       this % column = [this % column(1:this % num_entries), spread(0, 1, capacity - this % num_entries)]
       this % weight = [this % weight(1:this % num_entries), spread(0.0_dp, 1, capacity - this % num_entries)]

    end if growth

    item = this % num_entries

    block_columns: do column = 1, size(columns)

       this % row(item + 1:item + size(rows))    = rows
       this % column(item + 1:item + size(rows)) = columns(column)
       this % weight(item + 1:item + size(rows)) = weights(:, column)
       item = item + size(rows)

    end do block_columns

    this % num_entries = item

  end subroutine add

  !=====================================================================!
  ! Puts the entries column after column, the rows of each column in
  ! their order, and sums those of one place. Two sorts by counting, by
  ! row and then by column, take a time proportional to the entries.
  !=====================================================================!

  pure subroutine complete(this)

    class(sparse_matrix), intent(inout) :: this
    integer                             :: place(this % num_entries), item, num_summed, column

    place = [(item, item = 1, this % num_entries)]
    call sort(this % row, place)
    call sort(this % column, place)

    this % row    = this % row(place)
    this % column = this % column(place)
    this % weight = this % weight(place)

    num_summed = 0

    entries: do item = 1, size(place)

       previous_entry: if (num_summed > 0) then

          duplicate: if (this % row(item) == this % row(num_summed) .and. this % column(item) == this % column(num_summed)) then

             this % weight(num_summed) = this % weight(num_summed) + this % weight(item)
             cycle entries

          end if duplicate

       end if previous_entry

       num_summed                = num_summed + 1
       this % row(num_summed)    = this % row(item)
       this % column(num_summed) = this % column(item)
       this % weight(num_summed) = this % weight(item)

    end do entries

    this % num_entries = num_summed
    this % row         = this % row(1:num_summed)
    this % column      = this % column(1:num_summed)
    this % weight      = this % weight(1:num_summed)

    if (allocated(this % first)) deallocate(this % first)

    allocate(this % first(this % num_rows + 1), source = 0)

    counts: do item = 1, num_summed
       this % first(this % column(item) + 1) = this % first(this % column(item) + 1) + 1
    end do counts

    this % first(1) = 1

    starts: do column = 1, this % num_rows
       this % first(column + 1) = this % first(column) + this % first(column + 1)
    end do starts

  contains

    !===================================================================!
    ! The places in the order of a key, equal keys as they were.
    !===================================================================!

    pure subroutine sort(key, place)

      integer, intent(in)    :: key(:)
      integer, intent(inout) :: place(:)
      integer                :: start(this % num_rows + 1), sorted(size(place)), item, column

      start = 0

      count: do item = 1, size(place)
         start(key(place(item)) + 1) = start(key(place(item)) + 1) + 1
      end do count

      start(1) = 1

      sums: do column = 1, this % num_rows
         start(column + 1) = start(column) + start(column + 1)
      end do sums

      move: do item = 1, size(place)

         column                = key(place(item))
         sorted(start(column)) = place(item)
         start(column)         = start(column) + 1

      end do move

      place = sorted

    end subroutine sort

  end subroutine complete

  !=====================================================================!
  ! The product of the matrix with x.
  !=====================================================================!

  pure function product(this, vector) result(image)

    class(sparse_matrix), intent(in) :: this
    real(dp)            , intent(in) :: vector(:)
    real(dp)                         :: image(size(vector))
    integer                          :: item

    image = 0.0_dp

    entries: do item = 1, this % num_entries
       image(this % row(item)) = image(this % row(item)) + this % weight(item) * vector(this % column(item))
    end do entries

  end function product

  !=====================================================================!
  ! The size of the terms that each row of the product adds, before they
  ! cancel: the rounding of the product is that of these terms.
  !=====================================================================!

  pure function magnitude(this, vector) result(image)

    class(sparse_matrix), intent(in) :: this
    real(dp)            , intent(in) :: vector(:)
    real(dp)                         :: image(size(vector))
    integer                          :: item

    image = 0.0_dp

    entries: do item = 1, this % num_entries
       image(this % row(item)) = image(this % row(item)) + abs(this % weight(item) * vector(this % column(item)))
    end do entries

  end function magnitude

  !=====================================================================!
  ! Orders the columns: from a column of least neighbours, each one's
  ! neighbours follow it, those of least neighbours first, and the whole
  ! is then reversed. A column that couples with far more than others,
  ! as that of a design with every instant, joins all of them, so it is
  ! left to the end. The pattern of the matrix is symmetric.
  !=====================================================================!

  pure subroutine order_columns(this)

    class(sparse_matrix), intent(inout) :: this
    integer                             :: degree(this % num_rows), next(this % num_rows)
    logical                             :: placed(this % num_rows)
    integer                             :: head, tail, item, column, entry, start, least, trial, current, opening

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

                if (placed(this % row(entry))) cycle neighbours

                tail                      = tail + 1
                next(tail)                = this % row(entry)
                placed(this % row(entry)) = .true.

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

  end subroutine order_columns

  !=====================================================================!
  ! Factors the matrix. singular is true when a column has no pivot
  ! above the rounding of its own entries.
  !=====================================================================!

  pure subroutine factor(this, singular)

    class(sparse_matrix), intent(inout) :: this
    logical             , intent(out)   :: singular
    integer             , allocatable   :: place(:)   ! the pivot of each row, zero before it has one
    integer                             :: stack(this % num_rows), next(this % num_rows), last(this % num_rows), reached(this % num_rows)
    integer                             :: mark(this % num_rows)
    real(dp)                            :: column_values(this % num_rows), largest, size_of_column
    integer                             :: item, entry, row, column, top, depth, num_lower, num_upper, pivot_row

    call this % order_columns()

    allocate(place(this % num_rows), source = 0)

    if (allocated(this % scale)) deallocate(this % scale)

    allocate(this % scale(this % num_rows), source = 0.0_dp)

    scales: do entry = 1, this % num_entries
       this % scale(this % row(entry)) = max(this % scale(this % row(entry)), abs(this % weight(entry)))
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
    call grow(this % lower_row, this % lower, 4 * this % num_entries + this % num_rows)
    call grow(this % upper_row, this % upper, 4 * this % num_entries + this % num_rows)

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

          if (mark(this % row(entry)) == item) cycle pattern

          depth          = 1
          stack(1)       = this % row(entry)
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

          column_values(this % row(entry)) = this % weight(entry) * this % scale(this % row(entry))
          size_of_column                   = max(size_of_column, abs(column_values(this % row(entry))))

       end do scatter

       ! The sparse solve with the lower factor
       eliminations: do entry = top, this % num_rows

          row = reached(entry)

          if (place(row) == 0 .or. column_values(row) == 0.0_dp) cycle eliminations

          associate (from => this % lower_first(place(row)), till => this % lower_first(place(row) + 1) - 1)

            updates: do depth = from, till
               column_values(this % lower_row(depth)) = column_values(this % lower_row(depth)) - this % lower(depth) * column_values(row)
            end do updates
          end associate

       end do eliminations

       ! The pivot: the largest entry of the rows without one, or the
       ! diagonal when it is not much smaller, which keeps the order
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

       if (mark(column) == item .and. place(column) == 0 .and. abs(column_values(column)) >= 0.1_dp * largest) pivot_row = column

       if (num_lower + this % num_rows > size(this % lower)) call grow(this % lower_row, this % lower, 2 * num_lower + this % num_rows)
       if (num_upper + this % num_rows > size(this % upper)) call grow(this % upper_row, this % upper, 2 * num_upper + this % num_rows)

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

          end if side

       end do places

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

      if (place(row) > 0) finish_of = this % lower_first(place(row) + 1) - 1

    end function finish_of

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

  end subroutine factor

  !=====================================================================!
  ! One solve with the factors.
  !=====================================================================!

  pure function substitute(this, right_side) result(solution)

    class(sparse_matrix), intent(in) :: this
    real(dp)            , intent(in) :: right_side(:)
    real(dp)                         :: solution(size(right_side)), scaled_right_side(size(right_side)), ordered_solution(size(right_side))
    integer                          :: item, entry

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

  end function substitute

  !=====================================================================!
  ! Solves A x = b with the factors, and corrects x with what is left of
  ! b until that no longer falls.
  !=====================================================================!

  pure function solve(this, right_side) result(solution)

    class(sparse_matrix), intent(in) :: this
    real(dp)            , intent(in) :: right_side(:)
    real(dp)                         :: solution(size(right_side)), better(size(right_side)), left(size(right_side))
    real(dp)                         :: before, now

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

  end function solve

end module operation_sparse_matrix
