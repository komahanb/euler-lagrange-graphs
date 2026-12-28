!=====================================================================!
! Module for the assembly of a Lagrangian on the bases of its unknowns.
!
! A Lagrangian is a sum of terms. A term is an expression integrated
! over a box of coordinates, or over a part of the box where some
! coordinates are fixed: the face at the first instant, a wall, a
! corner. The objective and the product of each law with its multiplier
! are terms alike, and nothing here knows which is which.
!
!      problem = sum of the integrals of its terms
!      solution = the numbers of all states, multipliers and design.
!
! Each unknown has a basis along each of its arguments. At the points of
! a quadrature the functions T of the bases turn numbers into values,
! the expression gives its derivatives there, and the same functions
! turn them back into the partials of the Lagrangian:
!
!      dL/dz    = sum of T' w (dl/dv)
!      d2L/dz2  = sum of T' w (d2l/dv2) T.
!
! So a time scheme, a finite element and a design variable differ in
! their functions, and share this one loop.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_lagrangian_assembly

  use iso_fortran_env     , only : dp => real64, int64
  use operation_expression, only : expression, NAME_LENGTH, COORDINATE
  use operation_polynomial, only : polynomial, quadrature
  use operation_sparse    , only : sparse

  implicit none

  private
  public :: lagrangian_assembly, NUM_AXES

  integer, parameter :: NUM_AXES = 4   ! the most coordinates of a box

  !=====================================================================!
  ! Type that models an unknown: its name with its arguments, and its
  ! basis along each of them.
  !=====================================================================!

  type :: unknown_basis

     character(len=NAME_LENGTH) :: name                 ! 'u(t,x)'
     integer                    :: first = 0            ! its first number in the solution, less one
     logical                    :: argument(NUM_AXES)   ! whether it depends on a coordinate
     type(polynomial)           :: basis(NUM_AXES)      ! along each coordinate

   contains

     procedure :: num_functions

  end type unknown_basis

  !=====================================================================!
  ! Type that models a term: its expression, and the coordinates that
  ! are fixed, with their values.
  !=====================================================================!

  type :: lagrangian_term

     type(expression) :: integrand                   ! of the coordinates and the unknowns
     logical          :: fixed(NUM_AXES) = .false.   ! whether a coordinate has one value
     real(dp)         :: at(NUM_AXES)    = 0.0_dp    ! the value of a fixed coordinate

  end type lagrangian_term

  !=====================================================================!
  ! Type that models the assembly: the box and its cells, the unknowns,
  ! and the terms.
  !=====================================================================!

  type :: lagrangian_assembly

     character(len=NAME_LENGTH), allocatable :: coordinate(:)     ! the names of the coordinates
     type(polynomial)                        :: line(NUM_AXES)    ! the cells along each coordinate
     type(unknown_basis)       , allocatable :: unknown(:)        ! the states, the multipliers and the design
     type(lagrangian_term)     , allocatable :: term(:)           ! the objective, and each law with its multiplier
     integer                                 :: num_points  = 2   ! of the quadrature, along a cell
     integer                                 :: num_numbers = 0   ! the size of the solution

   contains

     procedure :: add_coordinate   ! its line, and the cells on it
     procedure :: add_unknown      ! its name, its degrees and its continuities
     procedure :: add_term         ! an expression, and where it applies
     procedure :: add              ! the terms of another, with their coordinates
     procedure :: numbers          ! the first and the last number of an unknown
     procedure :: evaluate         ! the Lagrangian, and its first and second partials in the solution

  end type lagrangian_assembly

contains

  !=====================================================================!
  ! The number of functions of an unknown: the product of those along
  ! its arguments, and one for a number.
  !=====================================================================!

  pure integer function num_functions(this)

    class(unknown_basis), intent(in) :: this
    integer                          :: direction

    num_functions = 1

    axes: do direction = 1, NUM_AXES
       if (this % argument(direction)) num_functions = num_functions * int(this % basis(direction) % number_of_basis_functions())
    end do axes

  end function num_functions

  !=====================================================================!
  ! Adds a coordinate: the line from first to last, in equal cells.
  !=====================================================================!

  pure subroutine add_coordinate(this, name, first, last, num_cells)

    class(lagrangian_assembly), intent(inout) :: this
    character(len=*)          , intent(in)    :: name
    real(dp)                  , intent(in)    :: first, last
    integer                   , intent(in)    :: num_cells
    character(len=NAME_LENGTH)                :: added

    added = name

    if (.not. allocated(this % coordinate)) allocate(this % coordinate(0))

    this % coordinate                    = [this % coordinate, added]
    this % line(size(this % coordinate)) = polynomial(first, last, num_cells, 1, 0)

  end subroutine add_coordinate

  !=====================================================================!
  ! Adds an unknown, whose arguments are coordinates added before it.
  ! Its degree and its continuity are given along every coordinate, and
  ! those along a coordinate that is no argument are not read.
  !=====================================================================!

  pure subroutine add_unknown(this, name, degree, continuity)

    class(lagrangian_assembly), intent(inout) :: this
    character(len=*)          , intent(in)    :: name
    integer                   , intent(in)    :: degree(:), continuity(:)
    type(unknown_basis)       , allocatable   :: unknowns(:)
    integer                                   :: direction, num_present

    num_present = 0

    if (allocated(this % unknown)) num_present = size(this % unknown)

    allocate(unknowns(num_present + 1))

    if (num_present > 0) unknowns(1:num_present) = this % unknown

    associate (added => unknowns(num_present + 1))

      added % name     = name
      added % first    = this % num_numbers
      added % argument = .false.

      axes: do direction = 1, size(this % coordinate)

         added % argument(direction)           = index(name, '(' // trim(this % coordinate(direction)) // ',') > 0 .or. &
              &                             index(name, ',' // trim(this % coordinate(direction)) // ',') > 0 .or. &
              &                             index(name, ',' // trim(this % coordinate(direction)) // ')') > 0 .or. &
              &                             index(name, '(' // trim(this % coordinate(direction)) // ')') > 0
         added % basis(direction)              = this % line(direction)
         added % basis(direction) % degree     = degree(direction)
         added % basis(direction) % continuity = continuity(direction)

      end do axes

      this % num_numbers = this % num_numbers + added % num_functions()

    end associate

    call move_alloc(unknowns, this % unknown)

  end subroutine add_unknown

  !=====================================================================!
  ! Adds a term: an expression, integrated over the box, or over the
  ! part where the coordinates named have the values given.
  !=====================================================================!

  pure subroutine add_term(this, integrand, fixed, at)

    class(lagrangian_assembly), intent(inout)        :: this
    type(expression)          , intent(in)           :: integrand
    character(len=*)          , intent(in), optional :: fixed(:)
    real(dp)                  , intent(in), optional :: at(:)
    type(lagrangian_term)     , allocatable          :: terms(:)
    integer                                          :: direction, item, num_present

    num_present = 0

    if (allocated(this % term)) num_present = size(this % term)

    allocate(terms(num_present + 1))

    if (num_present > 0) terms(1:num_present) = this % term

    terms(num_present + 1) % integrand = integrand

    portion: if (present(fixed)) then

       fixed_axes: do item = 1, size(fixed)

          direction = findloc(this % coordinate == fixed(item), .true., dim = 1)
          terms(num_present + 1) % fixed(direction) = .true.
          terms(num_present + 1) % at(direction)    = at(item)

       end do fixed_axes

    end if portion

    call move_alloc(terms, this % term)

  end subroutine add_term

  !=====================================================================!
  ! Adds the terms of other, each where it applies, and the coordinates
  ! that only other has.
  !=====================================================================!

  pure subroutine add(this, other)

    class(lagrangian_assembly), intent(inout) :: this
    class(lagrangian_assembly), intent(in)    :: other
    integer                                   :: direction, item, num_axes, place

    if (.not. allocated(other % term)) return
    if (.not. allocated(this % coordinate)) allocate(this % coordinate(0))

    num_axes = size(other % coordinate)

    axes: do direction = 1, num_axes

       place = findloc(this % coordinate == other % coordinate(direction), .true., dim = 1)

       associate (line => other % line(direction))

         coordinate_line: if (place == 0) then
            call this % add_coordinate(other % coordinate(direction), line % first, line % last, line % num_cells)
         else if (.not. all(other % term % fixed(direction))) then

            ! Every integral along a coordinate has the same ends, and a
            ! line of one point has none
            if (this % line(place) % first == this % line(place) % last) this % line(place) = line
            if (this % line(place) % first /= line % first .or. this % line(place) % last /= line % last) &
                 & error stop 'lagrangian_assembly: two integrals over one coordinate with different ends are not written yet'

         end if coordinate_line

       end associate

    end do axes

    terms: do item = 1, size(other % term)

       associate (term => other % term(item))
         call this % add_term(term % integrand, pack(other % coordinate, term % fixed(:num_axes)), pack(term % at(:num_axes), term % fixed(:num_axes)))
       end associate

    end do terms

  end subroutine add

  !=====================================================================!
  ! The first and the last number of an unknown in the solution.
  !=====================================================================!

  pure function numbers(this, name)

    class(lagrangian_assembly), intent(in) :: this
    character(len=*)          , intent(in) :: name
    integer                                :: numbers(2)
    integer                                :: item

    item = findloc(this % unknown % name == name, .true., dim = 1)

    if (item == 0) error stop 'lagrangian_assembly: an expression reads an unknown that was not added'

    numbers = this % unknown(item) % first + [1, this % unknown(item) % num_functions()]

  end function numbers

  !=====================================================================!
  ! Evaluates the Lagrangian at the solution, with its partial, and its
  ! second partials as entries that are not summed yet. A number that
  ! no term reads keeps its value: its row has a one on the diagonal.
  !=====================================================================!

  pure subroutine evaluate(this, solution, value, partial, second_partials)

    class(lagrangian_assembly), intent(in)              :: this
    real(dp)                  , intent(in)              :: solution(:)
    real(dp)                  , intent(out)             :: value
    real(dp)                  , intent(out)  , optional :: partial(:)
    type(sparse)              , intent(inout), optional :: second_partials
    logical                                             :: is_read(this % num_numbers)
    integer                                             :: item

    value   = 0.0_dp
    is_read = .false.

    if (present(partial)) partial = 0.0_dp

    if (present(second_partials)) call second_partials % reserve(int(this % num_numbers, int64), int(this % num_numbers, int64), int(this % num_numbers, int64))

    terms: do item = 1, size(this % term)
       call add(this % term(item), is_read, value, partial, second_partials)
    end do terms

    if (.not. present(second_partials)) return

    unread_numbers: do item = 1, this % num_numbers
       if (.not. is_read(item)) call second_partials % add(int(item, int64), int(item, int64), 1.0_dp)
    end do unread_numbers

  contains

    !===================================================================!
    ! Adds one term, cell after cell.
    !===================================================================!

    pure subroutine add(term, is_read, value, partial, second_partials)

      type(lagrangian_term), intent(in)              :: term
      logical              , intent(inout)           :: is_read(:)
      real(dp)             , intent(inout)           :: value
      real(dp)             , intent(inout), optional :: partial(:)
      type(sparse)         , intent(inout), optional :: second_partials
      integer              , allocatable             :: variable(:), orders(:,:), reads(:)
      real(dp)             , allocatable             :: derivatives(:,:,:)
      integer                                        :: cell(NUM_AXES), count(NUM_AXES)
      integer                                        :: direction, row, serial

      variable = term % integrand % variables()
      allocate(orders(size(this % coordinate), size(variable)), reads(size(variable)))

      variables: do row = 1, size(variable)

         associate (name => term % integrand % unknown_name(variable(row)))

           variable_kind: if (term % integrand % node(1, variable(row)) == COORDINATE) then
              reads(row) = -findloc(this % coordinate == name, .true., dim = 1)
           else
              reads(row) = findloc(this % unknown % name == name, .true., dim = 1)
           end if variable_kind

         end associate

         if (reads(row) == 0) error stop 'lagrangian_assembly: a term reads a name that was not added'

         orders(:, row) = term % integrand % orders(variable(row), this % coordinate)

      end do variables

      count = 1

      axes: do direction = 1, size(this % coordinate)
         if (.not. term % fixed(direction)) count(direction) = this % line(direction) % num_cells
      end do axes

      cells: do serial = 0, product(count) - 1

         row = serial

         places: do direction = 1, NUM_AXES

            cell(direction) = mod(row, count(direction)) + 1
            row             = row / count(direction)

         end do places

         call add_cell(term, reads, orders, cell, derivatives, is_read, value, partial, second_partials)

      end do cells

    end subroutine add

    !===================================================================!
    ! Adds the integral of a term over one cell. All cells are equal, so
    ! the derivatives of the functions at the points of the first cell
    ! are those of every cell.
    !===================================================================!

    pure subroutine add_cell(term, reads, orders, cell, derivatives, is_read, value, partial, second_partials)

      type(lagrangian_term), intent(in)                 :: term
      integer              , intent(in)                 :: reads(:), orders(:,:), cell(NUM_AXES)
      real(dp)             , intent(inout), allocatable :: derivatives(:,:,:)
      logical              , intent(inout)              :: is_read(:)
      real(dp)             , intent(inout)              :: value
      real(dp)             , intent(inout), optional    :: partial(:)
      type(sparse)         , intent(inout), optional    :: second_partials
      real(dp)             , allocatable                :: points(:,:), weights(:), variable_values(:,:), integrand_values(:), gradient(:,:), hessian(:,:,:)
      real(dp)             , allocatable                :: derivative(:,:), weighted(:,:), products(:,:)
      integer              , allocatable                :: places(:,:), num_local(:)
      integer                                           :: row, column, point, first, second
      logical                                           :: first_cell

      call cell_points(term, cell, points, weights)
      allocate(variable_values(size(weights), size(reads)), integrand_values(size(weights)), gradient(size(weights), size(reads)))
      allocate(num_local(size(reads)), source = 0)

      widths: do row = 1, size(reads)
         if (reads(row) > 0) num_local(row) = product(merge(this % unknown(reads(row)) % basis % degree + 1, 1, &
              &                                         this % unknown(reads(row)) % argument))
      end do widths

      allocate(places(maxval([num_local, 1]), size(reads)))
      first_cell = .not. allocated(derivatives)

      if (first_cell) allocate(derivatives(size(weights), maxval([num_local, 1]), size(reads)))

      values: do row = 1, size(reads)

         source: if (reads(row) < 0) then
            variable_values(:, row) = points(:, -reads(row))
         else

            functions: if (first_cell) then
               call unknown_derivative(this % unknown(reads(row)), points, orders(:, row), places(1:num_local(row), row), &
                    &                  derivatives(:, 1:num_local(row), row))
            else
               call unknown_derivative(this % unknown(reads(row)), points, orders(:, row), places(1:num_local(row), row))
            end if functions

            variable_values(:, row)                = matmul(derivatives(:, 1:num_local(row), row), solution(places(1:num_local(row), row)))
            is_read(places(1:num_local(row), row)) = .true.

         end if source

      end do values

      evaluation: if (present(second_partials)) then

         allocate(hessian(size(weights), size(reads), size(reads)))
         call term % integrand % evaluate(variable_values, integrand_values, gradient, hessian)

      else
         call term % integrand % evaluate(variable_values, integrand_values, gradient)
      end if evaluation

      value = value + sum(weights * integrand_values)

      if (.not. present(partial)) return

      rows: do row = 1, size(reads)

         if (reads(row) < 0) cycle rows

         associate (to => places(1:num_local(row), row))
           partial(to) = partial(to) + matmul(weights * gradient(:, row), derivatives(:, 1:num_local(row), row))
         end associate

         if (.not. present(second_partials)) cycle rows

         columns: do column = 1, size(reads)

            if (reads(column) < 0) cycle columns
            if (all(hessian(:, row, column) == 0.0_dp) .and. all(hessian(:, column, row) == 0.0_dp)) cycle columns

            derivative = derivatives(:, 1:num_local(column), column)
            weighted   = derivatives(:, 1:num_local(row), row)

            scaling: do point = 1, size(weights)
               weighted(point, :) = weighted(point, :) * weights(point) * hessian(point, row, column)
            end do scaling

            products = matmul(transpose(weighted), derivative)

            local_columns: do second = 1, num_local(column)
               local_rows: do first = 1, num_local(row)
                  call second_partials % add(int(places(first, row), int64), int(places(second, column), int64), products(first, second))
               end do local_rows
            end do local_columns
         end do columns
      end do rows

    end subroutine add_cell

    !===================================================================!
    ! The points of a cell and their weights: the products of those
    ! along each coordinate that is not fixed.
    !===================================================================!

    pure subroutine cell_points(term, cell, points, weights)

      type(lagrangian_term), intent(in)               :: term
      integer              , intent(in)               :: cell(NUM_AXES)
      real(dp)             , intent(out), allocatable :: points(:,:), weights(:)
      real(dp)                                        :: station_place(this % num_points), station_weight(this % num_points), length
      integer                                         :: direction, num_all, point, repeat, station

      num_all = this % num_points ** (size(this % coordinate) - count(term % fixed(1:size(this % coordinate))))
      allocate(points(num_all, size(this % coordinate)), weights(num_all))
      call quadrature(station_place, station_weight)
      weights = 1.0_dp
      repeat  = 1

      axes: do direction = 1, size(this % coordinate)

         fixed_axis: if (term % fixed(direction)) then

            points(:, direction) = term % at(direction)
            cycle axes

         end if fixed_axis

         associate (line => this % line(direction))

           length = (line % last - line % first) / line % num_cells

           stations: do point = 1, num_all

              station                  = mod((point - 1) / repeat, this % num_points) + 1
              points(point, direction) = line % first + length * (cell(direction) - 1 + 0.5_dp * (station_place(station) + 1.0_dp))
              weights(point)           = weights(point) * 0.5_dp * length * station_weight(station)

           end do stations

         end associate

         repeat = repeat * this % num_points

      end do axes

    end subroutine cell_points

    !===================================================================!
    ! The places in the solution of the numbers of an unknown in a
    ! cell, and, when asked, its functions, or a derivative of them, at
    ! the points of the cell.
    !===================================================================!

    pure subroutine unknown_derivative(unknown, points, orders, places, derivative)

      type(unknown_basis), intent(in)            :: unknown
      real(dp)           , intent(in)            :: points(:,:)
      integer            , intent(in)            :: orders(:)
      integer            , intent(out)           :: places(:)
      real(dp)           , intent(out), optional :: derivative(:,:)
      real(dp)           , allocatable           :: along(:,:)
      integer                                    :: direction, cell, column, local, repeat, stride

      if (present(derivative)) derivative = 1.0_dp

      places = unknown % first + 1
      repeat = 1
      stride = 1

      axes: do direction = 1, size(orders)

         if (.not. unknown % argument(direction)) cycle axes

         associate (basis => unknown % basis(direction))

           cell = basis % cell(points(1, direction))

           if (present(derivative)) along = basis % derivative(cell, points(:, direction), orders(direction))

           functions: do column = 1, size(places)

              local          = mod((column - 1) / repeat, basis % degree + 1) + 1
              places(column) = places(column) + stride * (basis % first_function(cell) + local - 2)

              if (present(derivative)) derivative(:, column) = derivative(:, column) * along(:, local)

           end do functions

           repeat = repeat * (basis % degree + 1)
           stride = stride * int(basis % number_of_basis_functions())

         end associate

      end do axes

    end subroutine unknown_derivative

  end subroutine evaluate

end module operation_lagrangian_assembly
