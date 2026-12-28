!=====================================================================!
! Module for the continuous Lagrangian: its fields are coefficients in
! the family of the basis of Omega.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_lagrangian

  use iso_fortran_env              , only : dp => real64, int64
  use operation_field              , only : manifold, field
  use operation_matrix             , only : matrix
  use operation_lagrangian         , only : lagrangian, MULTIPLIERS, STATES, DESIGN
  use graph_incidence              , only : incidence_graph
  use graph_structure              , only : structure
  use operation_expression         , only : expression, NAME_LENGTH, UNKNOWN, COORDINATE, PRODUCT, CONSTANT, GREATER, ROOT, LOGARITHM, SINE, ADDITION => SUM
  use operation_polynomial         , only : polynomial, quadrature
  use operation_sparse             , only : sparse
  use operation_lagrangian_assembly, only : lagrangian_assembly, NUM_AXES
  use operation_continuous_field   , only : continuous_manifold, continuous_field

  implicit none

  private
  public :: continuous_lagrangian

  type, extends(lagrangian) :: continuous_lagrangian
   contains
     procedure :: unknowns               => continuous_unknowns
     procedure :: partial                => continuous_partial
     procedure :: second_partial         => continuous_second_partial
     procedure :: block_entries          => continuous_block_entries
     procedure :: preconditioner_entries => continuous_preconditioner_entries
     procedure :: estimate               => continuous_estimate
     procedure :: structure              => continuous_structure
  end type continuous_lagrangian

contains

  !=====================================================================!
  ! The unknowns of the continuous Lagrangian, deduced from its
  ! statement: the multipliers, one a law in the order of the laws,
  ! then every other unknown in the order it is read. The solution has
  ! the bases of its unknowns and the terms of the Lagrangian, and
  ! every number is zero.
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
    type(expression)                          :: multiplier, multiplied, squared
    type(lagrangian_assembly)                 :: region
    character(len=NAME_LENGTH)                :: name
    character(len=NAME_LENGTH)  , allocatable :: fixed(:)
    integer                     , allocatable :: variable(:)
    character(len=NAME_LENGTH)  , allocatable :: reads(:)
    integer                     , allocatable :: highest(:,:), order(:), law_order(:,:)
    integer                     , allocatable :: unknown_degree(:,:), unknown_continuity(:,:)
    integer                     , allocatable :: degree(:), continuity(:), serials(:), read_orders(:,:)
    logical                     , allocatable :: point(:), whole(:)
    integer                                   :: item, place, direction, part, serial, level, extent, widest, num_laws, num_terms, num_axes

    if (.not. (allocated(this % objective) .and. allocated(this % constraints))) error stop 'unknowns: only an objective with laws is written yet'

    ! An objective that has the bases of its unknowns is on them already
    select type (objective => this % objective)
    class is (continuous_field)

       given_bases: if (allocated(objective % assembly % unknown)) then

          allocate(unknowns, source = objective)
          return

       end if given_bases

    end select

    allocate(solution)
    solution % manifold => this % manifold

    select type (objective => this % objective)
    class is (continuous_field)

       if (objective % formula % root /= 0 .or. .not. allocated(objective % assembly % term)) &
            & error stop 'unknowns: an objective that is not an integral is not written yet'

       select type (family => this % manifold % basis)
       class is (polynomial)

          num_laws  = size(this % constraints % laws)
          num_terms = size(objective % assembly % term)
          allocate(formula(num_laws + num_terms), fixed(num_laws), whole(num_laws))
          whole = .false.

          ! The coordinates of the integrals and of the slices, and
          ! what each term reads: the laws, then the integrands
          regions: do item = 1, num_laws + 1

             region = objective % assembly

             law_region: if (item <= num_laws) then

                select type (slice => this % constraints % laws(item) % slice)
                class is (continuous_manifold)
                   region = slice % assembly
                end select

                select type (equation => this % constraints % laws(item) % equation)
                class is (continuous_field)
                   formula(item) = equation % formula
                end select

             end if law_region

             if (.not. allocated(region % coordinate)) cycle regions
             if (item <= num_laws)                    whole(item) = all(region % line(:size(region % coordinate)) % first < region % line(:size(region % coordinate)) % last)

             axes: do direction = 1, size(region % coordinate)

                associate (line => region % line(direction))

                  if (line % first == line % last) cycle axes

                  coordinates: if (allocated(solution % assembly % coordinate)) then
                     if (any(solution % assembly % coordinate == region % coordinate(direction))) cycle axes
                  end if coordinates

                  call solution % assembly % add_coordinate(region % coordinate(direction), line % first, line % last, family % num_cells)

                end associate

             end do axes
          end do regions

          integrands: do item = 1, num_terms
             formula(num_laws + item) = objective % assembly % term(item) % integrand
          end do integrands

          ! The multipliers
          select type (lambda => this % lambda)
          class is (continuous_field)
             multiplier = lambda % formula
          end select

          if (size(multiplier % variables()) /= num_laws) error stop 'unknowns: each law has a multiplier of its own'

          if (.not. allocated(solution % assembly % coordinate)) allocate(solution % assembly % coordinate(0))

          num_axes = size(solution % assembly % coordinate)
          allocate(reads(0), highest(num_axes, 0), order(num_axes), law_order(num_axes, num_laws))

          ! Every unknown but the multipliers, and the highest
          ! order of its derivatives along each coordinate
          readers: do item = 1, size(formula)

             variable = formula(item) % variables()

             variables: do place = 1, size(variable)

                if (formula(item) % node(1, variable(place)) == COORDINATE) cycle variables

                name   = formula(item) % unknown_name(variable(place))
                order  = formula(item) % orders(variable(place), solution % assembly % coordinate)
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

                if (maxval([(sum(formula(item) % orders(variable(place), solution % assembly % coordinate)), place = 1, size(variable))]) /= level) cycle pairs

                extent = -1

                derivatives: do place = 1, size(variable)

                   name   = formula(item) % unknown_name(variable(place))
                   order  = formula(item) % orders(variable(place), solution % assembly % coordinate)
                   widest = count([(index(name(index(name, '('):), trim(solution % assembly % coordinate(direction))) > 0, direction = 1, num_axes)])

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
                read_orders = reshape([(formula(item) % orders(variable(place), solution % assembly % coordinate), place = 1, size(variable))], [num_axes, size(variable)])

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

                call solution % assembly % add_unknown(multiplier % unknown_name(variable(item)), spread(0, 1, num_axes), spread(0, 1, num_axes))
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
                read_orders = reshape(formula(item) % orders(serials(place), solution % assembly % coordinate), [num_axes, 1])

                law_axes: do direction = 1, num_axes

                   if (read_orders(direction, 1) <= order(direction)) cycle law_axes

                   order(direction)      = read_orders(direction, 1)
                   degree(direction)     = unknown_degree(direction, serial) - order(direction)
                   continuity(direction) = unknown_continuity(direction, serial) - order(direction)

                end do law_axes
             end do law_variables

             call solution % assembly % add_unknown(multiplier % unknown_name(variable(item)), degree, continuity)

          end do multiplier_bases

          allocate(solution % block(num_laws), source = MULTIPLIERS)

          ! The states, which the laws fix, and then the design
          blocks: do part = STATES, DESIGN
             block_unknowns: do item = 1, size(reads)

                if (any(fixed == reads(item)) .neqv. part == STATES) cycle block_unknowns

                call solution % assembly % add_unknown(reads(item), unknown_degree(:, item), unknown_continuity(:, item))
                solution % block = [solution % block, part]

             end do block_unknowns
          end do blocks

          ! The terms: the integrals, and each law with its
          ! multiplier on its slice, a coordinate at a point fixed
          call solution % assembly % add(objective % assembly)

          variable = multiplier % variables()

          laws: do item = 1, num_laws

             multiplied = expression()
             call multiplied % append_leaf(UNKNOWN, multiplier % unknown_name(variable(item)))

             ! The term of an inequality g <= 0 is half of
             ! max(0, mu + g) ** 2 - mu ** 2. It is stationary in mu
             ! where the larger of 0 and mu + g is mu: mu is at least
             ! zero, g at most zero, and one of the two is zero. In the
             ! design its partial is that of mu g
             law_term: if (this % constraints % laws(item) % inequality) then

                squared = multiplied
                call multiplied % transform(ADDITION, other = formula(item))
                call multiplied % transform(GREATER, number = 0.0_dp)
                call multiplied % raise(2.0_dp)
                call squared % raise(2.0_dp)
                call squared % transform(PRODUCT, number = -1.0_dp)
                call multiplied % combine(ADDITION, squared)
                call multiplied % transform(PRODUCT, number = 0.5_dp)

             else
                call multiplied % combine(PRODUCT, formula(item))
             end if law_term

             region = lagrangian_assembly()

             select type (slice => this % constraints % laws(item) % slice)
             class is (continuous_manifold)
                region = slice % assembly
             end select

             ! A coordinate that the slice does not have is fixed at
             ! its first point, since nothing in the term reads it
             if (.not. allocated(region % coordinate)) allocate(region % coordinate(0))

             point = [(all(region % coordinate /= solution % assembly % coordinate(direction)), direction = 1, size(solution % assembly % coordinate))]
             call solution % assembly % add_term(multiplied, &
                  & [character(len=NAME_LENGTH) :: pack(solution % assembly % coordinate, point), &
                  &  pack(region % coordinate, region % line(:size(region % coordinate)) % first == region % line(:size(region % coordinate)) % last)], &
                  & [pack(solution % assembly % line(:size(point)) % first, point), &
                  &  pack(region % line(:size(region % coordinate)) % first, region % line(:size(region % coordinate)) % first == region % line(:size(region % coordinate)) % last)])

          end do laws

          solution % assembly % num_points = max(family % degree, 2 * maxval([highest, 0]) - 1) + 1
          allocate(solution % numbers(solution % assembly % num_numbers), source = 0.0_dp)

       class default

          error stop 'unknowns: only the polynomial basis is written yet'

       end select

    end select

    call move_alloc(solution, unknowns)

  end function continuous_unknowns

  !=====================================================================!
  ! The partial of the continuous Lagrangian at the solution, dL/dz.
  !=====================================================================!

  impure function continuous_partial(this, solution) result(gradient)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution
    class(field)                , allocatable :: gradient
    type(continuous_field)      , allocatable :: slope
    real(dp)                                  :: value

    select type (solution)
    class is (continuous_field)

       allocate(slope, source = solution)
       call solution % assembly % evaluate(solution % numbers, value, slope % numbers)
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
    type(sparse)                              :: matrix
    real(dp)                    , allocatable :: partial(:)
    real(dp)                                  :: value

    select type (solution)
    class is (continuous_field)

       ! The kernel makes the second partials with the first
       allocate(product, source = solution)
       allocate(partial(size(solution % numbers)))
       call solution % assembly % evaluate(solution % numbers, value, partial, matrix)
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
    type(sparse)                                :: whole
    real(dp)                    , allocatable   :: partial(:)
    real(dp)                                    :: value
    integer                                     :: item, first(MULTIPLIERS:DESIGN + 1)

    select type (solution)
    class is (continuous_field)

       allocate(partial(solution % assembly % num_numbers))
       call solution % assembly % evaluate(solution % numbers, value, partial, whole)
       call whole % complete()

       ! The numbers before each block, and before the end
       first = solution % assembly % num_numbers

       unknowns: do item = size(solution % block), 1, -1
          first(:solution % block(item)) = solution % assembly % unknown(item) % first
       end do unknowns

    end select

    entries: do item = 1, int(whole % num_entries)

       associate (row => whole % rows(item) - first(row_block), column => whole % columns(item) - first(column_block))

         if (row    < 1 .or. row    > first(row_block + 1) - first(row_block)) cycle entries
         if (column < 1 .or. column > first(column_block + 1) - first(column_block)) cycle entries

         call block % add(row, column, whole % values(item))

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
    type(lagrangian_assembly)                 :: assembly
    type(sparse)                              :: matrix, values
    real(dp)                    , allocatable :: numbers(:), partial(:), place(:), weight(:), transfer(:,:)
    real(dp)                    , allocatable :: unknown_numbers(:), given_numbers(:,:,:), finer_numbers(:,:,:)
    real(dp)                                  :: value, change(0:1), rounding(0:1)
    integer                                   :: raised, item, direction, point, cell, stride
    logical                                   :: singular

    change   = 0.0_dp
    rounding = 0.0_dp

    select type (solution)
    class is (continuous_field)

       bases: do raised = 0, 1

          assembly               = solution % assembly
          assembly % num_points  = assembly % num_points + raised
          assembly % num_numbers = 0
          numbers                = [real(dp) ::]

          unknowns: do item = 1, size(assembly % unknown)

             associate (finer => assembly % unknown(item), given => solution % assembly % unknown(item))

               finer % first          = assembly % num_numbers
               finer % basis % degree = given % basis % degree + raised
               assembly % num_numbers = assembly % num_numbers + finer % num_functions()

               ! Along each coordinate in turn, the numbers of the
               ! finer basis that have the same values. All cells are
               ! equal, so those of the first cell tell the others
               unknown_numbers = solution % numbers(given % first + 1:given % first + given % num_functions())
               stride          = 1

               axes: do direction = 1, NUM_AXES

                  if (.not. given % argument(direction)) cycle axes

                  associate (coarse => given % basis(direction), fine => finer % basis(direction))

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

                  end associate

               end do axes

               numbers = [numbers, unknown_numbers]

             end associate

          end do unknowns

          if (allocated(partial)) deallocate(partial)

          allocate(partial(assembly % num_numbers))
          call assembly % evaluate(numbers, value, partial, matrix)
          call matrix % complete()
          rounding(raised) = 0.5_dp * epsilon(1.0_dp) * dot_product(abs(numbers), matrix % magnitude(numbers))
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
    type(sparse)                              :: whole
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
       terms: do item = 1, size(solution % assembly % term)

          associate (integrand => solution % assembly % term(item) % integrand)

            where (integrand % node(1, :integrand % num_nodes) == GREATER) integrand % node(1, :integrand % num_nodes) = ADDITION

            ! A root and a logarithm are read as a sine, which every
            ! number has and whose partials have the same places
            where (integrand % node(1, :integrand % num_nodes) == ROOT .or. integrand % node(1, :integrand % num_nodes) == LOGARITHM) &
                 & integrand % node(1, :integrand % num_nodes) = SINE

            where (integrand % node(1, :integrand % num_nodes) == CONSTANT)
               integrand % number(:integrand % num_nodes) = integrand % number(:integrand % num_nodes) * (1.0_dp + 0.01_dp * sin([(real(place, dp), place = 1, integrand % num_nodes)]))
            end where

          end associate

       end do terms

       solution % numbers = [(2.0_dp + sin(real(item, dp)), item = 1, size(solution % numbers))]
       allocate(partial(size(solution % numbers)))
       call solution % assembly % evaluate(solution % numbers, value, partial, whole)
       call whole % complete()

       part = [(spread(int(solution % block(item), int64), 1, solution % assembly % unknown(item) % num_functions()), item = 1, size(solution % block))]

    end select

    ! complete puts the entries column after column. The matrix is
    ! symmetric, so its columns are read as its rows
    row      = whole % columns
    column   = whole % rows
    entry    = [(int(item, int64), item = 1, size(row))]
    coupling = row /= column
    allocate(places)

    call places % construct([row, pack(column, coupling)], [entry, pack(entry, coupling)], &
         & [spread(1, 1, size(row)), spread(-1, 1, count(coupling))], part, part(row), int(DESIGN, int64))

    call move_alloc(places, graph)

  end function continuous_structure

end module operation_continuous_lagrangian
