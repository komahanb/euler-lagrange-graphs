!=====================================================================!
! Module for the continuous Lagrangian: its fields are coefficients in
! the family of the basis of Omega.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_lagrangian

  use iso_fortran_env           , only : dp => real64, int64
  use operation_field           , only : manifold, field
  use operation_matrix          , only : matrix
  use operation_lagrangian      , only : lagrangian, MULTIPLIERS, STATES, DESIGN
  use graph_incidence           , only : incidence_graph
  use graph_structure           , only : structure
  use operation_expression      , only : expression, NAME_LENGTH, UNKNOWN, COORDINATE, PRODUCT, CONSTANT, GREATER, ROOT, LOGARITHM, SINE, ADDITION => SUM
  use operation_polynomial      , only : polynomial, quadrature
  use operation_sparse          , only : sparse
  use operation_continuous_field, only : continuous_manifold, continuous_field, NUM_AXES

  implicit none

  private
  public :: continuous_lagrangian

  type, extends(lagrangian) :: continuous_lagrangian
   contains
     procedure          :: unknowns               => continuous_unknowns
     procedure          :: partial                => continuous_partial
     procedure          :: second_partial         => continuous_second_partial
     procedure          :: block_entries          => continuous_block_entries
     procedure          :: preconditioner_entries => continuous_preconditioner_entries
     procedure          :: estimate               => continuous_estimate
     procedure          :: structure              => continuous_structure
     procedure, private :: integral               => continuous_integral   ! the objective, and each law with its multiplier
  end type continuous_lagrangian

contains

  !=====================================================================!
  ! The unknowns of the continuous Lagrangian, deduced from its
  ! statement: the multipliers, one a law in the order of the laws,
  ! then every other unknown in the order it is read. The solution has
  ! the bases of its unknowns, and every number is zero.
  !
  ! An unknown that is differentiated k times along a coordinate joins
  ! k - 1 derivatives from cell to cell, since the k-th would otherwise
  ! have a jump that no law reads; its degree is that of the family, or
  ! 2 k - 1 when that is higher. The multiplier of a law takes the basis
  ! of the derivative that the law has of the unknown it fixes: its
  ! degree and its continuity are lower by the order. So a law has as
  ! many numbers as the state it fixes, less those that its boundary
  ! fixes. With the basis of the state itself it would have more, and no
  ! solution.
  !=====================================================================!

  impure function continuous_unknowns(this) result(unknowns)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , allocatable :: unknowns
    type(continuous_field)      , allocatable :: solution
    type(expression)            , allocatable :: formula(:)
    type(expression)                          :: multiplier
    type(continuous_manifold)                 :: region
    character(len=NAME_LENGTH)                :: name
    character(len=NAME_LENGTH)  , allocatable :: fixed(:)
    integer                     , allocatable :: variable(:)
    character(len=NAME_LENGTH)  , allocatable :: reads(:)
    integer                     , allocatable :: highest(:,:), order(:), law_order(:,:)
    integer                     , allocatable :: unknown_degree(:,:), unknown_continuity(:,:)
    integer                     , allocatable :: degree(:), continuity(:), serials(:), read_orders(:,:)
    logical                     , allocatable :: whole(:)
    integer                                   :: item, place, direction, part, serial, level, extent, widest, num_laws, num_terms, num_axes

    if (.not. (allocated(this % objective) .and. allocated(this % constraints))) error stop 'unknowns: only an objective with laws is written yet'

    ! An objective that has the bases of its unknowns is on them already
    select type (objective => this % objective)
    class is (continuous_field)

       given_bases: if (allocated(objective % unknown_name)) then

          allocate(solution, source = objective)
          deallocate(solution % integrand, solution % portion)
          allocate(solution % numbers(solution % last_number(size(solution % last_number))), source = 0.0_dp)
          call move_alloc(solution, unknowns)
          return

       end if given_bases

    end select

    allocate(solution)
    solution % manifold => this % manifold

    select type (objective => this % objective)
    class is (continuous_field)

       if (objective % formula % root /= 0 .or. .not. allocated(objective % integrand)) &
            & error stop 'unknowns: an objective that is not an integral is not written yet'

       select type (family => this % manifold % basis)
       class is (polynomial)

          num_laws  = size(this % constraints % laws)
          num_terms = size(objective % integrand)
          allocate(formula(num_laws + num_terms), fixed(num_laws), whole(num_laws))
          whole = .false.
          allocate(solution % box % axis(0))

          ! The coordinates of the integrals and of the slices, and
          ! what each term reads: the laws, then the integrands
          regions: do item = 1, num_laws + num_terms

             if (allocated(region % axis)) deallocate(region % axis)

             formula_source: if (item > num_laws) then

                formula(item) = objective % integrand(item - num_laws)
                region % axis = objective % portion(item - num_laws) % axis
                region % line = objective % portion(item - num_laws) % line

             else

                select type (equation => this % constraints % laws(item) % equation)
                class is (continuous_field)
                   formula(item) = equation % formula
                end select

                select type (slice => this % constraints % laws(item) % slice)
                class is (continuous_manifold)

                   ! A slice without a coordinate is one point
                   if (.not. allocated(slice % axis)) cycle regions

                   region % axis = slice % axis
                   region % line = slice % line
                   whole(item)   = all(slice % line(:size(slice % axis)) % first < slice % line(:size(slice % axis)) % last)

                end select

             end if formula_source

             axes: do direction = 1, size(region % axis)

                associate (line => region % line(direction))

                  if (line % first == line % last) cycle axes
                  if (any(solution % box % axis == region % axis(direction))) cycle axes

                  call solution % box % add_coordinate(region % axis(direction), line % first, line % last, family % num_cells)

                end associate

             end do axes
          end do regions

          ! The multipliers
          select type (lambda => this % lambda)
          class is (continuous_field)
             multiplier = lambda % formula
          end select

          if (size(multiplier % variables()) /= num_laws) error stop 'unknowns: each law has a multiplier of its own'

          num_axes = size(solution % box % axis)
          allocate(reads(0), highest(num_axes, 0), order(num_axes), law_order(num_axes, num_laws))

          ! Every unknown but the multipliers, and the highest
          ! order of its derivatives along each coordinate
          readers: do item = 1, size(formula)

             variable = formula(item) % variables()

             variables: do place = 1, size(variable)

                if (formula(item) % node(1, variable(place)) == COORDINATE) cycle variables

                name   = formula(item) % unknown_name(variable(place))
                order  = formula(item) % orders(variable(place), solution % box % axis)
                serial = findloc(reads == name, .true., dim = 1)

                unknown_entry: if (serial == 0) then

                   reads   = [reads, name]
                   serial  = size(reads)
                   highest = reshape([highest, order], [num_axes, serial])

                end if unknown_entry

                highest(:, serial) = max(highest(:, serial), order)

             end do variables
          end do readers

          ! Each law fixes the unknown that it differentiates
          ! most, or the one of most coordinates among equals. Two
          ! laws over the whole manifold fix two unknowns, and the
          ! law of the higher order is the first to take its own
          fixed     = ''
          law_order = 0

          levels: do level = maxval([sum(highest, dim = 1), 0]), 0, -1
             pairs: do item = 1, num_laws

                ! An inequality fixes no unknown
                if (this % constraints % laws(item) % inequality) cycle pairs

                variable = formula(item) % variables()
                variable = pack(variable, formula(item) % node(1, variable) /= COORDINATE)

                if (maxval([(sum(formula(item) % orders(variable(place), solution % box % axis)), place = 1, size(variable))]) /= level) cycle pairs

                extent = -1

                derivatives: do place = 1, size(variable)

                   name   = formula(item) % unknown_name(variable(place))
                   order  = formula(item) % orders(variable(place), solution % box % axis)
                   widest = count([(index(name(index(name, '('):), trim(solution % box % axis(direction))) > 0, direction = 1, num_axes)])

                   ! A law over the whole manifold fixes no number, and
                   ! no unknown that another such law has
                   if (whole(item) .and. widest == 0) cycle derivatives
                   if (whole(item) .and. any(whole .and. fixed == name .and. [(serial /= item, serial = 1, num_laws)])) cycle derivatives

                   ! The higher order is taken, and of equal orders the
                   ! one of more coordinates
                   if (sum(order) < sum(law_order(:, item))) cycle derivatives
                   if (sum(order) == sum(law_order(:, item)) .and. widest <= extent) cycle derivatives

                   law_order(:, item) = order
                   extent             = widest
                   fixed(item)        = name

                end do derivatives
             end do pairs
          end do levels

          ! The degree and the continuity of every unknown
          unknown_degree     = max(family % degree, 2 * highest - 1)
          unknown_continuity = max(highest - 1, 0)

          ! A law whose unknowns are all fixed by others fixes one
          ! that no law does, as a constraint fixes its reaction.
          ! That one takes the basis of the highest derivative in
          ! the laws that read it
          remaining_laws: do item = 1, num_laws

             if (fixed(item) /= '' .or. this % constraints % laws(item) % inequality) cycle remaining_laws

             serial = findloc([(all(fixed /= reads(place)) .and. index(reads(place), '()') == 0, place = 1, size(reads))], .true., dim = 1)

             if (serial == 0) error stop 'unknowns: a law has no unknown to fix'

             fixed(item) = reads(serial)
             order       = 0

             reading_laws: do place = 1, num_laws

                variable = formula(place) % variables()

                if (any([(formula(place) % unknown_name(variable(direction)) == reads(serial), direction = 1, size(variable))])) &
                     & order = max(order, law_order(:, place))

             end do reading_laws

             unknown_degree(:, serial)     = unknown_degree(:, serial) - order
             unknown_continuity(:, serial) = max(order - 1, 0) - order

          end do remaining_laws

          ! A law that gives an unknown as the derivative of another, as
          ! a velocity, joins their bases along the other coordinates.
          ! A chain of such laws is as long as their number at most
          chains: do level = 1, num_laws
             joined_bases: do item = 1, num_laws

                if (this % constraints % laws(item) % inequality .or. .not. whole(item)) cycle joined_bases

                variable    = formula(item) % variables()
                variable    = pack(variable, formula(item) % node(1, variable) /= COORDINATE)
                serials     = [(findloc(reads == formula(item) % unknown_name(variable(place)), .true., dim = 1), place = 1, size(variable))]
                read_orders = reshape([(formula(item) % orders(variable(place), solution % box % axis), place = 1, size(variable))], [num_axes, size(variable)])

                if (all(read_orders == 0)) cycle joined_bases

                joined_axes: do direction = 1, num_axes

                   if (any(read_orders(direction, :) > 0)) cycle joined_axes

                   unknown_degree(direction, serials)     = maxval(unknown_degree(direction, serials))
                   unknown_continuity(direction, serials) = maxval(unknown_continuity(direction, serials))

                end do joined_axes
             end do joined_bases
          end do chains

          variable = multiplier % variables()

          multiplier_bases: do item = 1, num_laws

             ! An inequality is a condition on the design alone, and its
             ! multiplier is a number, whose degree nothing reads
             design_condition: if (this % constraints % laws(item) % inequality) then

                order = formula(item) % variables()

                if (any([(index(formula(item) % unknown_name(order(place)), '()') == 0, place = 1, size(order))])) &
                     & error stop 'unknowns: an inequality that reads a state or a coordinate is not written yet'
                if (index(multiplier % unknown_name(variable(item)), '()') == 0) error stop 'unknowns: the multiplier of an inequality is a number'

                call solution % add_unknown(multiplier % unknown_name(variable(item)), spread(0, 1, num_axes), spread(0, 1, num_axes))
                cycle multiplier_bases

             end if design_condition

             ! Along a coordinate, the basis of the highest derivative
             ! that the law has there, of the unknown it fixes, or
             ! of another that has a higher one
             serial     = findloc(reads == fixed(item), .true., dim = 1)
             order      = law_order(:, item)
             degree     = unknown_degree(:, serial) - order
             continuity = unknown_continuity(:, serial) - order
             serials    = formula(item) % variables()

             law_variables: do place = 1, size(serials)

                if (formula(item) % node(1, serials(place)) == COORDINATE) cycle law_variables

                serial      = findloc(reads == formula(item) % unknown_name(serials(place)), .true., dim = 1)
                read_orders = reshape(formula(item) % orders(serials(place), solution % box % axis), [num_axes, 1])

                law_axes: do direction = 1, num_axes

                   if (read_orders(direction, 1) <= order(direction)) cycle law_axes

                   order(direction)      = read_orders(direction, 1)
                   degree(direction)     = unknown_degree(direction, serial) - order(direction)
                   continuity(direction) = unknown_continuity(direction, serial) - order(direction)

                end do law_axes
             end do law_variables

             call solution % add_unknown(multiplier % unknown_name(variable(item)), degree, continuity)

          end do multiplier_bases

          allocate(solution % block(num_laws), source = MULTIPLIERS)

          ! The states, which the laws fix, and then the design
          blocks: do part = STATES, DESIGN
             block_unknowns: do item = 1, size(reads)

                if (any(fixed == reads(item)) .neqv. part == STATES) cycle block_unknowns

                call solution % add_unknown(reads(item), unknown_degree(:, item), unknown_continuity(:, item))
                solution % block = [solution % block, part]

             end do block_unknowns
          end do blocks

          solution % num_points = max(family % degree, 2 * maxval([highest, 0]) - 1) + 1
          allocate(solution % numbers(solution % last_number(size(reads) + num_laws + 1)), source = 0.0_dp)

       class default

          error stop 'unknowns: only the polynomial basis is written yet'

       end select

    end select

    call move_alloc(solution, unknowns)

  end function continuous_unknowns

  !=====================================================================!
  ! The Lagrangian as one integral: that of the objective, and those of
  ! each law times its multiplier, over the slice of the law.
  !
  ! The term of an inequality g <= 0 is half of max(0, mu + g) ** 2 -
  ! mu ** 2. It is stationary in mu where the larger of 0 and mu + g is
  ! mu: mu is at least zero, g at most zero, and one of the two is zero.
  ! In the design its partial is that of mu g.
  !=====================================================================!

  impure function continuous_integral(this) result(total)

    class(continuous_lagrangian), intent(in)  :: this
    type(continuous_field)                    :: total, term
    type(expression)                          :: multiplier, squared
    integer                     , allocatable :: variable(:)
    integer                                   :: item

    call total % add(this % objective)

    if (.not. allocated(this % lambda)) return

    select type (lambda => this % lambda)
    class is (continuous_field)
       multiplier = lambda % formula
    end select

    variable = multiplier % variables()

    laws: do item = 1, size(this % constraints % laws)

       associate (law => this % constraints % laws(item))

         term % formula = expression()
         call term % formula % append_leaf(UNKNOWN, multiplier % unknown_name(variable(item)))
         squared = term % formula

         select type (equation => law % equation)
         class is (continuous_field)

            law_term: if (law % inequality) then

               call term % formula % combine(ADDITION, equation % formula)
               call term % formula % transform(GREATER, number = 0.0_dp)
               call term % formula % raise(2.0_dp)
               call squared % raise(2.0_dp)
               call squared % transform(PRODUCT, number = -1.0_dp)
               call term % formula % combine(ADDITION, squared)
               call term % formula % transform(PRODUCT, number = 0.5_dp)

            else
               call term % formula % combine(PRODUCT, equation % formula)
            end if law_term

         end select

         call total % add(law % slice % portion_integral(term))

       end associate

    end do laws

  end function continuous_integral

  !=====================================================================!
  ! The partial of the continuous Lagrangian at the solution, dL/dz.
  !=====================================================================!

  impure function continuous_partial(this, solution) result(gradient)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution
    class(field)                , allocatable :: gradient
    type(continuous_field)      , allocatable :: slope
    type(continuous_field)                    :: whole
    real(dp)                                  :: value

    select type (solution)
    class is (continuous_field)

       allocate(slope, source = solution)
       whole = this % integral()
       call whole % evaluate(solution, value, slope % numbers)
       slope % integrated = .true.

    end select

    call move_alloc(slope, gradient)

  end function continuous_partial

  !=====================================================================!
  ! The action of the second partials of the continuous Lagrangian on v.
  !=====================================================================!

  impure function continuous_second_partial(this, solution, direction) result(action)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution, direction
    class(field)                , allocatable :: action
    type(continuous_field)      , allocatable :: product
    type(continuous_field)                    :: whole
    type(sparse)                              :: matrix
    real(dp)                    , allocatable :: partial(:)
    real(dp)                                  :: value

    select type (solution)
    class is (continuous_field)

       ! The second partials are made with the first
       whole = this % integral()
       allocate(product, source = solution)
       allocate(partial(size(solution % numbers)))
       call whole % evaluate(solution, value, partial, matrix)
       product % numbers    = matrix % product(direction % values())
       product % integrated = .true.

    end select

    call move_alloc(product, action)

  end function continuous_second_partial

  !=====================================================================!
  ! The entries of block (row_block, column_block) at the solution,
  ! added into block, each at its row and its column within the block.
  !=====================================================================!

  impure subroutine continuous_block_entries(this, solution, row_block, column_block, block)

    class(continuous_lagrangian), intent(in)    :: this
    class(field)                , intent(in)    :: solution
    integer                     , intent(in)    :: row_block, column_block
    class(matrix)               , intent(inout) :: block
    type(continuous_field)                      :: whole
    type(sparse)                                :: second_partials
    real(dp)                    , allocatable   :: partial(:)
    real(dp)                                    :: value
    integer                                     :: item, first(MULTIPLIERS:DESIGN + 1)

    select type (solution)
    class is (continuous_field)

       whole = this % integral()
       allocate(partial(size(solution % numbers)))
       call whole % evaluate(solution, value, partial, second_partials)
       call second_partials % complete()

       ! The numbers before each block, and before the end
       first = size(solution % numbers)

       unknowns: do item = size(solution % block), 1, -1
          first(:solution % block(item)) = solution % last_number(item)
       end do unknowns

    end select

    entries: do item = 1, int(second_partials % num_entries)

       associate (row => second_partials % rows(item) - first(row_block), column => second_partials % columns(item) - first(column_block))

         if (row    < 1 .or. row    > first(row_block + 1) - first(row_block)) cycle entries
         if (column < 1 .or. column > first(column_block + 1) - first(column_block)) cycle entries

         call block % add(row, column, second_partials % values(item))

       end associate

    end do entries

  end subroutine continuous_block_entries

  !=====================================================================!
  ! The entries of the leading part of block (row_block, column_block)
  ! at the solution, added into matrix.
  !=====================================================================!

  impure subroutine continuous_preconditioner_entries(this, solution, row_block, column_block, block)

    class(continuous_lagrangian), intent(in)    :: this
    class(field)                , intent(in)    :: solution
    integer                     , intent(in)    :: row_block, column_block
    class(matrix)               , intent(inout) :: block

    error stop 'continuous_preconditioner_entries: its body is not written yet; the interface states only its contract'

  end subroutine continuous_preconditioner_entries

  !=====================================================================!
  ! The estimate of the discretization error of the continuous
  ! Lagrangian in the objective.
  !
  ! On its own basis, the residual weighted by the multipliers is zero
  ! once the laws hold there, so it tells nothing. Here the solution is
  ! taken onto the basis of one degree more. One step of Newton there
  ! changes the Lagrangian by -<gradient, H gradient>/2, with H the
  ! inverse of the second partials; the same step on the basis of the
  ! solution changes it by what the iteration has still left. The
  ! difference of the two is what the basis leaves out.
  !
  ! It is never below the rounding of the terms that the Lagrangian
  ! adds, since the objective is known no better than that.
  !=====================================================================!

  impure function continuous_estimate(this, solution) result(estimate)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution
    real(dp)                                  :: estimate
    type(continuous_field)                    :: whole, finer
    type(polynomial)                          :: coarse, fine
    type(sparse)                              :: matrix, values
    real(dp)                    , allocatable :: partial(:), place(:), weight(:), transfer(:,:)
    real(dp)                    , allocatable :: unknown_numbers(:), given_numbers(:,:,:), finer_numbers(:,:,:)
    real(dp)                                  :: value, change(0:1), rounding(0:1)
    integer                                   :: raised, item, direction, point, cell, stride, range(2)
    logical                                   :: singular

    change   = 0.0_dp
    rounding = 0.0_dp

    select type (solution)
    class is (continuous_field)

       whole              = this % integral()
       finer % box % axis = solution % box % axis
       finer % box % line = solution % box % line

       bases: do raised = 0, 1

          if (allocated(finer % unknown_name)) deallocate(finer % unknown_name, finer % degree, finer % continuity, finer % last_number)

          finer % num_points = solution % num_points + raised
          finer % numbers    = [real(dp) ::]

          unknowns: do item = 1, size(solution % unknown_name)

             call finer % add_unknown(solution % unknown_name(item), solution % degree(:, item) + raised, solution % continuity(:, item))

             ! Along each coordinate in turn, the numbers of the
             ! finer basis that have the same values. All cells are
             ! equal, so those of the first cell tell the others
             range           = solution % number_range(solution % unknown_name(item))
             unknown_numbers = solution % numbers(range(1):range(2))
             stride          = 1

             axes: do direction = 1, NUM_AXES

                if (solution % degree(direction, item) < 0) cycle axes

                coarse = solution % unknown_line(item, direction)
                fine   = finer % unknown_line(item, direction)
                place  = [(0.0_dp, point = 0, fine % degree)]
                weight = place
                call quadrature(place, weight)
                place    = fine % first + 0.5_dp * (place + 1.0_dp) * (fine % last - fine % first) / fine % num_cells
                transfer = fine % derivative(1, place, 0)
                call values % reserve(size(place, kind = int64), size(place, kind = int64), size(transfer, kind = int64))

                value_columns: do cell = 1, size(transfer, 2)
                   value_rows: do point = 1, size(transfer, 1)
                      call values % add(int(point, int64), int(cell, int64), transfer(point, cell))
                   end do value_rows
                end do value_columns

                call values % complete()
                call values % factor(singular)
                transfer = coarse % derivative(1, place, 0)

                functions: do point = 1, size(transfer, 2)
                   transfer(:, point) = values % solve(transfer(:, point))
                end do functions

                given_numbers = reshape(unknown_numbers, [stride, int(coarse % number_of_basis_functions()), &
                     &                                 size(unknown_numbers) / stride / int(coarse % number_of_basis_functions())])

                if (allocated(finer_numbers)) deallocate(finer_numbers)

                allocate(finer_numbers(stride, fine % number_of_basis_functions(), size(given_numbers, 3)))

                cells: do cell = 1, fine % num_cells
                   other_axes: do point = 1, size(given_numbers, 3)
                      finer_numbers(:, fine % first_function(cell):fine % first_function(cell) + fine % degree, point) = &
                           & matmul(given_numbers(:, coarse % first_function(cell):coarse % first_function(cell) + coarse % degree, point), &
                           &        transpose(transfer))
                   end do other_axes
                end do cells

                unknown_numbers = reshape(finer_numbers, [size(finer_numbers)])
                stride          = stride * int(fine % number_of_basis_functions())

             end do axes

             finer % numbers = [finer % numbers, unknown_numbers]

          end do unknowns

          if (allocated(partial)) deallocate(partial)

          allocate(partial(size(finer % numbers)))
          call whole % evaluate(finer, value, partial, matrix)
          call matrix % complete()
          rounding(raised) = 0.5_dp * epsilon(1.0_dp) * dot_product(abs(finer % numbers), matrix % magnitude(finer % numbers))
          call matrix % factor(singular)

          if (singular) error stop 'estimate: the second partials of L are singular'

          change(raised) = -0.5_dp * dot_product(partial, matrix % solve(partial))

       end do bases

    end select

    estimate = change(1) - change(0)

    if (abs(estimate) < maxval(rounding)) estimate = maxval(rounding)

  end function continuous_estimate

  !=====================================================================!
  ! The structure of the second partials of the continuous Lagrangian,
  ! without values. The unknowns are side A, in their blocks, and the
  ! entries side B, row after row. An entry joins its row, with the role
  ! +1, and its column, with the role -1; one on the diagonal joins its
  ! row alone. The places are read at numbers without a relation among
  ! them, where no entry vanishes but those that vanish everywhere.
  !=====================================================================!

  impure function continuous_structure(this) result(graph)

    class(continuous_lagrangian), intent(in)  :: this
    class(incidence_graph)      , allocatable :: graph
    type(structure)             , allocatable :: places
    class(field)                , allocatable :: solution
    type(continuous_field)                    :: whole
    type(sparse)                              :: second_partials
    real(dp)                    , allocatable :: partial(:)
    integer(int64)              , allocatable :: part(:), row(:), column(:), entry(:)
    logical                     , allocatable :: coupling(:)
    real(dp)                                  :: value
    integer                                   :: item, place

    allocate(solution, source = this % unknowns())

    select type (solution)
    class is (continuous_field)

       ! The larger of two operands reads one of them at a number, and
       ! their sum has the places of both. The constants too are without
       ! a relation, so that no two parts of a term cancel
       whole = this % integral()

       portions: do item = 1, size(whole % integrand)

          associate (integrand => whole % integrand(item))

            where (integrand % node(1, :integrand % num_nodes) == GREATER) integrand % node(1, :integrand % num_nodes) = ADDITION

            ! A root and a logarithm are read as a sine, which every
            ! number has and whose partials have the same places
            where (integrand % node(1, :integrand % num_nodes) == ROOT .or. integrand % node(1, :integrand % num_nodes) == LOGARITHM) &
                 & integrand % node(1, :integrand % num_nodes) = SINE

            where (integrand % node(1, :integrand % num_nodes) == CONSTANT)
               integrand % number(:integrand % num_nodes) = integrand % number(:integrand % num_nodes) * (1.0_dp + 0.01_dp * sin([(real(place, dp), place = 1, integrand % num_nodes)]))
            end where

          end associate

       end do portions

       solution % numbers = [(2.0_dp + sin(real(item, dp)), item = 1, size(solution % numbers))]
       allocate(partial(size(solution % numbers)))
       call whole % evaluate(solution, value, partial, second_partials)
       call second_partials % complete()

       part = [(spread(int(solution % block(item), int64), 1, solution % last_number(item + 1) - solution % last_number(item)), item = 1, size(solution % block))]

    end select

    ! complete puts the entries column after column. The matrix is
    ! symmetric, so its columns are read as its rows
    row      = second_partials % columns
    column   = second_partials % rows
    entry    = [(int(item, int64), item = 1, size(row))]
    coupling = row /= column
    allocate(places)

    call places % construct([row, pack(column, coupling)], [entry, pack(entry, coupling)], &
         & [spread(1, 1, size(row)), spread(-1, 1, count(coupling))], part, part(row), int(DESIGN, int64))

    call move_alloc(places, graph)

  end function continuous_structure

end module operation_continuous_lagrangian
