!=====================================================================!
! The number of an integral where its fields are those of a solution,
! and its partials in the numbers of the solution.
!
! An integral is a sum of formulas, each over its own portion: a box of
! coordinates, where one that has a single point is fixed there, as at
! an end or at a corner. A portion of orientation zero is cancelled, and
! adds nothing.
!
! Each field has a basis along each of its arguments. At the points of
! a quadrature the functions T of the bases turn numbers into values,
! the formula gives its derivatives there, and the same functions turn
! them back into the partials of the integral:
!
!      dL/dz    = sum of T' w (dl/dv)
!      d2L/dz2  = sum of T' w (d2l/dv2) T.
!
! So a scheme that marches, a finite element and a single number differ
! in their functions, and share this one loop.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_field) operation_continuous_evaluation

  use operation_polynomial, only : quadrature

  implicit none

contains

  !=====================================================================!
  ! Evaluates the integral at the solution, with its partial, and its
  ! second partials as entries that are not summed yet. A number that
  ! no formula reads keeps its value: its row has a one on the diagonal.
  !=====================================================================!

  module pure subroutine continuous_evaluate(this, solution, value, partial, second_partials)

    class(continuous_field)   , intent(in)              :: this, solution
    real(dp)                  , intent(out)             :: value
    real(dp)                  , intent(out)  , optional :: partial(:)
    type(sparse)              , intent(inout), optional :: second_partials
    character(len=NAME_LENGTH)                          :: names(size(solution % integrand))
    logical                                             :: is_read(size(solution % numbers))
    integer                                             :: ranges(2, size(solution % integrand)), item

    value   = 0.0_dp
    is_read = .false.
    names   = solution % names()

    fields: do item = 1, size(names)
       ranges(:, item) = solution % number_range(item)
    end do fields

    if (present(partial)) partial = 0.0_dp

    if (present(second_partials)) call second_partials % reserve(size(is_read, kind = int64), size(is_read, kind = int64), size(is_read, kind = int64))

    portions: do item = 1, size(this % integrand)
       if (this % portion(item) % orientation /= 0) call add(this % integrand(item), this % portion(item), is_read, value, partial, second_partials)
    end do portions

    if (.not. present(second_partials)) return

    unread_numbers: do item = 1, size(is_read)
       if (.not. is_read(item)) call second_partials % add(int(item, int64), int(item, int64), 1.0_dp)
    end do unread_numbers

  contains

    !===================================================================!
    ! Adds the integral of one formula over its portion, cell after
    ! cell. The cells along a coordinate are those of the fields that
    ! the formula reads there.
    !===================================================================!

    pure subroutine add(integrand, portion, is_read, value, partial, second_partials)

      type(expression)         , intent(in)              :: integrand
      type(continuous_manifold), intent(in)              :: portion
      logical                  , intent(inout)           :: is_read(:)
      real(dp)                 , intent(inout)           :: value
      real(dp)                 , intent(inout), optional :: partial(:)
      type(sparse)             , intent(inout), optional :: second_partials
      type(polynomial)                                   :: line(size(portion % axis))
      integer                  , allocatable             :: variable(:), orders(:,:), reads(:)
      real(dp)                 , allocatable             :: derivatives(:,:,:)
      integer                  , allocatable             :: place(:,:)
      integer                                            :: cell(size(portion % axis)), count(size(portion % axis))
      type(polynomial)                                   :: default
      integer                                            :: direction, row, serial, num_arguments

      line          = portion % line
      variable      = integrand % variables()
      num_arguments = maxval([(size(solution % portion(row) % axis), row = 1, size(solution % portion))])
      allocate(orders(size(line), size(variable)), reads(size(variable)), place(num_arguments, size(variable)))
      place = 0

      variables: do row = 1, size(variable)

         associate (name => integrand % leaf_name(variable(row)))

           variable_kind: if (integrand % node(1, variable(row)) == COORDINATE_NODE) then

              reads(row) = -findloc(portion % axis == name, .true., dim = 1)

              if (reads(row) == 0) error stop 'continuous_evaluate: a formula reads a coordinate that its portion does not have'

           else

              reads(row) = findloc(names == name, .true., dim = 1)

              if (reads(row) == 0) error stop 'continuous_evaluate: a formula reads a field that the solution does not have'

              associate (own => solution % portion(reads(row)))

                arguments: do direction = 1, size(own % axis)

                   place(direction, row) = findloc(portion % axis == own % axis(direction), .true., dim = 1)

                   if (place(direction, row) == 0) error stop 'continuous_evaluate: a formula reads a field where one of its arguments has no value'

                   associate (whole => own % line(direction), along => line(place(direction, row)))

                     if (along % first == along % last) cycle arguments

                     unread_line: if (along % num_cells == 0) then

                        along % num_cells = whole % num_cells

                        if (allocated(whole % corner)) along % corner = whole % corner

                     end if unread_line

                     if (along % first /= whole % first .or. along % last /= whole % last .or. .not. along % has_cells_of(whole)) &
                          & error stop 'continuous_evaluate: a field read on a part of its line is not written yet'

                   end associate

                end do arguments
              end associate

           end if variable_kind

         end associate

         orders(:, row) = integrand % orders(variable(row), portion % axis)

      end do variables

      ! Along a coordinate that no field of the formula has, the cells
      ! are those of the basis, or one cell where there is no basis
      family: if (associated(solution % manifold)) then

         select type (basis => solution % manifold % basis)
         class is (polynomial)
            default = basis
         end select

      end if family

      unread_lines: do direction = 1, size(line)

         if (line(direction) % num_cells > 0) cycle unread_lines

         line(direction) % num_cells = default % num_cells

         if (allocated(default % corner) .and. line(direction) % first < line(direction) % last) line(direction) % corner = default % corner

      end do unread_lines

      count = merge(1, line % num_cells, line % first == line % last)

      cells: do serial = 0, product(count) - 1

         row = serial

         places: do direction = 1, size(count)

            cell(direction) = mod(row, count(direction)) + 1
            row             = row / count(direction)

         end do places

         call add_cell(integrand, line, place, reads, orders, cell, derivatives, is_read, value, partial, second_partials)

      end do cells

    end subroutine add

    !===================================================================!
    ! Adds the integral of a formula over one cell. Where all cells are
    ! equal, the derivatives of the functions at the points of the first
    ! cell are those of every other.
    !===================================================================!

    pure subroutine add_cell(integrand, line, place, reads, orders, cell, derivatives, is_read, value, partial, second_partials)

      type(expression), intent(in)                 :: integrand
      type(polynomial), intent(in)                 :: line(:)
      integer         , intent(in)                 :: place(:,:), reads(:), orders(:,:), cell(:)
      real(dp)        , intent(inout), allocatable :: derivatives(:,:,:)
      logical         , intent(inout)              :: is_read(:)
      real(dp)        , intent(inout)              :: value
      real(dp)        , intent(inout), optional    :: partial(:)
      type(sparse)    , intent(inout), optional    :: second_partials
      real(dp)        , allocatable                :: points(:,:), weights(:), variable_values(:,:), integrand_values(:), gradient(:,:), hessian(:,:,:)
      integer         , allocatable                :: places(:,:), num_local(:)
      integer                                      :: row, first, second
      logical                                      :: first_cell

      call cell_points(line, cell, points, weights)
      allocate(variable_values(size(weights), size(reads)), integrand_values(size(weights)), gradient(size(weights), size(reads)))
      allocate(num_local(size(reads)), source = 0)

      widths: do row = 1, size(reads)

         if (reads(row) < 0) cycle widths

         associate (own => solution % portion(reads(row)))
           num_local(row) = product(own % line % degree + 1)
         end associate

      end do widths

      allocate(places(maxval([num_local, 1]), size(reads)))

      equal_cells: do row = 1, size(line)
         if (allocated(line(row) % corner) .and. allocated(derivatives)) deallocate(derivatives)
      end do equal_cells

      first_cell = .not. allocated(derivatives)

      if (first_cell) allocate(derivatives(size(weights), maxval([num_local, 1]), size(reads)))

      values: do row = 1, size(reads)

         source: if (reads(row) < 0) then
            variable_values(:, row) = points(:, -reads(row))
         else

            functions: if (first_cell) then
               call field_derivative(reads(row), place(:, row), points, orders(:, row), places(1:num_local(row), row), derivatives(:, 1:num_local(row), row))
            else
               call field_derivative(reads(row), place(:, row), points, orders(:, row), places(1:num_local(row), row))
            end if functions

            variable_values(:, row)                = matmul(derivatives(:, 1:num_local(row), row), solution % numbers(places(1:num_local(row), row)))
            is_read(places(1:num_local(row), row)) = .true.

         end if source

      end do values

      evaluation: if (present(second_partials)) then

         allocate(hessian(size(weights), size(reads), size(reads)))
         call integrand % evaluate(variable_values, integrand_values, gradient, hessian)

      else
         call integrand % evaluate(variable_values, integrand_values, gradient)
      end if evaluation

      value = value + sum(weights * integrand_values)

      if (.not. present(partial)) return

      rows: do row = 1, size(reads)

         if (reads(row) < 0) cycle rows

         associate (to => places(1:num_local(row), row))
           partial(to) = partial(to) + matmul(weights * gradient(:, row), derivatives(:, 1:num_local(row), row))
         end associate

      end do rows

      if (.not. present(second_partials)) return

      row_fields: do first = 1, size(names)
         column_fields: do second = 1, size(names)
            call add_block(first, second, reads, num_local, places, derivatives, weights, hessian, second_partials)
         end do column_fields
      end do row_fields

    end subroutine add_cell

    !===================================================================!
    ! Adds the second partials in the numbers of two fields over one
    ! cell. The formula reads a field by its value and its derivatives,
    ! which all have the same numbers, so they are summed before the
    ! entries are added.
    !===================================================================!

    pure subroutine add_block(row_field, column_field, reads, num_local, places, derivatives, weights, hessian, second_partials)

      integer     , intent(in)    :: row_field, column_field, reads(:), num_local(:), places(:,:)
      real(dp)    , intent(in)    :: derivatives(:,:,:), weights(:), hessian(:,:,:)
      type(sparse), intent(inout) :: second_partials
      real(dp)    , allocatable   :: products(:,:), weighted(:,:)
      integer                     :: row, column, point, first, second, last_row, last_column
      logical                     :: is_read

      last_row    = findloc(reads, row_field, dim = 1, back = .true.)
      last_column = findloc(reads, column_field, dim = 1, back = .true.)
      is_read     = .false.

      if (last_row == 0 .or. last_column == 0) return

      allocate(products(num_local(last_row), num_local(last_column)), source = 0.0_dp)
      allocate(weighted(size(weights), num_local(last_column)))

      rows: do row = 1, last_row

         if (reads(row) /= row_field) cycle rows

         weighted = 0.0_dp

         columns: do column = 1, last_column

            if (reads(column) /= column_field) cycle columns
            if (all(hessian(:, row, column) == 0.0_dp) .and. all(hessian(:, column, row) == 0.0_dp)) cycle columns

            is_read = .true.

            points: do point = 1, size(weights)
               weighted(point, :) = weighted(point, :) + weights(point) * hessian(point, row, column) * derivatives(point, 1:num_local(column), column)
            end do points
         end do columns

         products = products + matmul(transpose(derivatives(:, 1:num_local(row), row)), weighted)

      end do rows

      if (.not. is_read) return

      local_columns: do second = 1, num_local(last_column)
         local_rows: do first = 1, num_local(last_row)
            call second_partials % add(int(places(first, last_row), int64), int(places(second, last_column), int64), products(first, second))
         end do local_rows
      end do local_columns

    end subroutine add_block

    !===================================================================!
    ! The points of a cell and their weights: the products of those
    ! along each coordinate that is not fixed.
    !===================================================================!

    pure subroutine cell_points(line, cell, points, weights)

      type(polynomial), intent(in)               :: line(:)
      integer         , intent(in)               :: cell(:)
      real(dp)        , intent(out), allocatable :: points(:,:), weights(:)
      real(dp)                                   :: station_place(solution % num_points), station_weight(solution % num_points), length
      integer                                    :: direction, num_all, point, repeat, station

      num_all = solution % num_points ** count(line % first < line % last)
      allocate(points(num_all, size(line)), weights(num_all))
      call quadrature(station_place, station_weight)
      weights = 1.0_dp
      repeat  = 1

      axes: do direction = 1, size(line)

         fixed_axis: if (line(direction) % first == line(direction) % last) then

            points(:, direction) = line(direction) % first
            cycle axes

         end if fixed_axis

         length = line(direction) % length(cell(direction))

         stations: do point = 1, num_all

            station                  = mod((point - 1) / repeat, solution % num_points) + 1
            points(point, direction) = line(direction) % point(cell(direction), station_place(station))
            weights(point)           = weights(point) * 0.5_dp * length * station_weight(station)

         end do stations

         repeat = repeat * solution % num_points

      end do axes

    end subroutine cell_points

    !===================================================================!
    ! The places in the solution of the numbers of a field in a
    ! cell, and, when asked, its functions, or a derivative of them, at
    ! the points of the cell. place has, for each coordinate of the
    ! field, its index among those of the points.
    !===================================================================!

    pure subroutine field_derivative(item, place, points, orders, places, derivative)

      integer         , intent(in)            :: item
      integer         , intent(in)            :: place(:)
      real(dp)        , intent(in)            :: points(:,:)
      integer         , intent(in)            :: orders(:)
      integer         , intent(out)           :: places(:)
      real(dp)        , intent(out), optional :: derivative(:,:)
      real(dp)        , allocatable           :: along(:,:)
      type(polynomial)                        :: basis
      integer                                 :: direction, cell, column, local, repeat, stride

      if (present(derivative)) derivative = 1.0_dp

      places = ranges(1, item)
      repeat = 1
      stride = 1

      axes: do direction = 1, size(solution % portion(item) % axis)

         basis = solution % portion(item) % line(direction)
         cell  = basis % cell(points(1, place(direction)))

         if (present(derivative)) along = basis % derivative(cell, points(:, place(direction)), orders(place(direction)))

         functions: do column = 1, size(places)

            local          = mod((column - 1) / repeat, basis % degree + 1) + 1
            places(column) = places(column) + stride * (basis % first_function(cell) + local - 2)

            if (present(derivative)) derivative(:, column) = derivative(:, column) * along(:, local)

         end do functions

         repeat = repeat * (basis % degree + 1)
         stride = stride * int(basis % number_of_basis_functions())

      end do axes

    end subroutine field_derivative

  end subroutine continuous_evaluate

end submodule operation_continuous_evaluation
