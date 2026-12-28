!=====================================================================!
! The unknowns of a solution, deduced from a statement: an objective,
! its laws and their multipliers.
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
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_field) operation_continuous_unknowns

  use operation_lagrangian, only : MULTIPLIERS, STATES, DESIGN

  implicit none

contains

  !=====================================================================!
  ! Adds the unknowns of a statement to a solution without any: the
  ! multipliers, one a law in the order of the laws, then the states,
  ! then the design, each with its bases. Every number is zero.
  !=====================================================================!

  module impure subroutine continuous_add_unknowns(this, objective, constraints, lambda)

    class(continuous_field)   , intent(inout) :: this
    class(field)              , intent(in)    :: objective, lambda
    class(residual)           , intent(in)    :: constraints
    type(polynomial)                          :: family
    type(expression)                          :: multiplier
    type(expression)          , allocatable   :: formula(:)
    character(len=NAME_LENGTH), allocatable   :: names(:), fixed(:)
    integer                   , allocatable   :: highest(:,:), law_order(:,:), degree(:,:), continuity(:,:)
    logical                   , allocatable   :: whole(:)
    integer                                   :: num_laws, num_axes

    call read_statement()
    call read_unknowns()

    ! The degree and the continuity of every unknown but the multipliers
    degree     = max(family % degree, 2 * highest - 1)
    continuity = max(highest - 1, 0)

    call pair_laws()
    call pair_remaining_laws()
    call join_bases()
    call add_multipliers()
    call add_block(STATES)
    call add_block(DESIGN)

    this % num_points = max(family % degree, 2 * maxval([highest, 0]) - 1) + 1
    allocate(this % numbers(this % last_number(size(this % last_number))), source = 0.0_dp)

  contains

    !===================================================================!
    ! Reads the formulas, those of the laws and then those of the
    ! objective, and the coordinates of their portions.
    !===================================================================!

    impure subroutine read_statement()

      integer :: item

      num_laws = size(constraints % laws)
      allocate(fixed(num_laws), whole(num_laws), this % box % axis(0))
      whole = .false.

      select type (basis => this % manifold % basis)
      class is (polynomial)
         family = basis
      class default

         error stop 'unknowns: only the polynomial basis is written yet'

      end select

      select type (lambda)
      class is (continuous_field)
         multiplier = lambda % formula
      end select

      if (size(multiplier % variables()) /= num_laws) error stop 'unknowns: each law has a multiplier of its own'

      select type (objective)
      class is (continuous_field)

         if (objective % formula % root /= 0 .or. .not. allocated(objective % integrand)) &
              & error stop 'unknowns: an objective that is not an integral is not written yet'

         allocate(formula(num_laws + size(objective % integrand)))

         laws: do item = 1, num_laws
            call read_law(item)
         end do laws

         integrands: do item = 1, size(objective % integrand)

            formula(num_laws + item) = objective % integrand(item)
            call add_axes(objective % portion(item))

         end do integrands

      end select

      num_axes = size(this % box % axis)

    end subroutine read_statement

    !===================================================================!
    ! Reads the formula of a law, the coordinates of its slice, and
    ! whether no coordinate of the slice is at a point.
    !===================================================================!

    impure subroutine read_law(item)

      integer, intent(in) :: item

      select type (equation => constraints % laws(item) % equation)
      class is (continuous_field)
         formula(item) = equation % formula
      end select

      select type (slice => constraints % laws(item) % slice)
      class is (continuous_manifold)

         ! A slice without a coordinate is one point
         if (.not. allocated(slice % axis)) return

         associate (line => slice % line(:size(slice % axis)))
           whole(item) = all(line % first < line % last)
         end associate

         call add_axes(slice)

      end select

    end subroutine read_law

    !===================================================================!
    ! Adds the coordinates of a portion that the box does not have, on
    ! the cells of the family.
    !===================================================================!

    impure subroutine add_axes(portion)

      class(continuous_manifold), intent(in) :: portion
      integer                                :: direction

      axes: do direction = 1, size(portion % axis)

         associate (line => portion % line(direction))

           if (line % first == line % last) cycle axes
           if (any(this % box % axis == portion % axis(direction))) cycle axes

           call this % box % add_coordinate(portion % axis(direction), line % first, line % last, family % num_cells)

         end associate

      end do axes

    end subroutine add_axes

    !===================================================================!
    ! The variables of a formula that are unknowns.
    !===================================================================!

    pure function unknown_variables(item) result(variable)

      integer, intent(in)  :: item
      integer, allocatable :: variable(:)

      variable = formula(item) % variables()
      variable = pack(variable, formula(item) % node(1, variable) /= COORDINATE_NODE)

    end function unknown_variables

    !===================================================================!
    ! The orders of the derivatives of a variable, along each coordinate
    ! of the box.
    !===================================================================!

    pure function variable_orders(item, variable) result(order)

      integer, intent(in) :: item, variable
      integer             :: order(num_axes)

      order = formula(item) % orders(variable, this % box % axis)

    end function variable_orders

    !===================================================================!
    ! The index among the names of the unknown that a variable reads.
    !===================================================================!

    pure integer function unknown_index(item, variable)

      integer, intent(in) :: item, variable

      unknown_index = findloc(names == formula(item) % unknown_name(variable), .true., dim = 1)

    end function unknown_index

    !===================================================================!
    ! Lists every unknown but the multipliers, with the highest order of
    ! its derivatives along each coordinate.
    !===================================================================!

    impure subroutine read_unknowns()

      integer                   , allocatable :: variable(:)
      character(len=NAME_LENGTH)              :: name
      integer                                 :: item, place, serial

      allocate(names(0), highest(num_axes, 0))

      formulas: do item = 1, size(formula)

         variable = unknown_variables(item)

         variables: do place = 1, size(variable)

            serial = unknown_index(item, variable(place))

            names_entry: if (serial == 0) then

               name    = formula(item) % unknown_name(variable(place))
               names   = [names, name]
               serial  = size(names)
               highest = reshape([highest, spread(0, 1, num_axes)], [num_axes, serial])

            end if names_entry

            highest(:, serial) = max(highest(:, serial), variable_orders(item, variable(place)))

         end do variables
      end do formulas

    end subroutine read_unknowns

    !===================================================================!
    ! Pairs each law with the unknown it fixes, the one that it
    ! differentiates most. The laws of the highest order are the first
    ! to take their own. An inequality fixes no unknown.
    !===================================================================!

    impure subroutine pair_laws()

      integer, allocatable :: variable(:)
      integer              :: item, level, place

      allocate(law_order(num_axes, num_laws), source = 0)
      fixed = ''

      levels: do level = maxval([sum(highest, dim = 1), 0]), 0, -1
         laws: do item = 1, num_laws

            if (constraints % laws(item) % inequality) cycle laws

            variable = unknown_variables(item)

            if (maxval([(sum(variable_orders(item, variable(place))), place = 1, size(variable))]) == level) call pair_law(item, variable)

         end do laws
      end do levels

    end subroutine pair_laws

    !===================================================================!
    ! Pairs a law with the unknown that it differentiates most, and of
    ! equal orders with the one of most coordinates. A law over the
    ! whole manifold fixes no number, and no unknown that another such
    ! law has.
    !===================================================================!

    impure subroutine pair_law(item, variable)

      integer                   , intent(in) :: item, variable(:)
      character(len=NAME_LENGTH)             :: name
      logical                                :: others(num_laws)
      integer                                :: order(num_axes), place, extent, widest

      widest       = -1
      others       = whole
      others(item) = .false.

      variables: do place = 1, size(variable)

         name   = formula(item) % unknown_name(variable(place))
         order  = variable_orders(item, variable(place))
         extent = num_arguments(name)

         if (whole(item) .and. (extent == 0 .or. any(others .and. fixed == name))) cycle variables
         if (sum(order) < sum(law_order(:, item))) cycle variables
         if (sum(order) == sum(law_order(:, item)) .and. extent <= widest) cycle variables

         law_order(:, item) = order
         widest             = extent
         fixed(item)        = name

      end do variables

    end subroutine pair_law

    !===================================================================!
    ! The number of coordinates that an unknown depends on.
    !===================================================================!

    pure integer function num_arguments(name)

      character(len=*), intent(in) :: name
      integer                      :: direction

      num_arguments = count([(index(name(index(name, '('):), trim(this % box % axis(direction))) > 0, direction = 1, num_axes)])

    end function num_arguments

    !===================================================================!
    ! A law whose unknowns are all fixed by others fixes one that no law
    ! does, as a constraint fixes its reaction. That one takes the basis
    ! of the highest derivative in the laws that read it.
    !===================================================================!

    impure subroutine pair_remaining_laws()

      integer :: item, place, serial, order(num_axes)

      laws: do item = 1, num_laws

         if (fixed(item) /= '' .or. constraints % laws(item) % inequality) cycle laws

         serial = findloc([(all(fixed /= names(place)) .and. index(names(place), '()') == 0, place = 1, size(names))], .true., dim = 1)

         if (serial == 0) error stop 'unknowns: a law has no unknown to fix'

         fixed(item) = names(serial)
         order       = 0

         readers: do place = 1, num_laws
            if (reads(place, serial)) order = max(order, law_order(:, place))
         end do readers

         degree(:, serial)     = degree(:, serial) - order
         continuity(:, serial) = max(order - 1, 0) - order

      end do laws

    end subroutine pair_remaining_laws

    !===================================================================!
    ! Whether a formula reads the unknown of an index among the names.
    !===================================================================!

    pure logical function reads(item, serial)

      integer, intent(in)  :: item, serial
      integer, allocatable :: variable(:)
      integer              :: place

      variable = unknown_variables(item)
      reads    = any([(unknown_index(item, variable(place)) == serial, place = 1, size(variable))])

    end function reads

    !===================================================================!
    ! A law that gives an unknown as the derivative of another, as a
    ! velocity, joins their bases along the other coordinates. A chain
    ! of such laws is as long as their number at most.
    !===================================================================!

    impure subroutine join_bases()

      integer, allocatable :: variable(:), serials(:), orders(:,:)
      integer              :: item, level, place, direction

      chains: do level = 1, num_laws
         laws: do item = 1, num_laws

            if (constraints % laws(item) % inequality .or. .not. whole(item)) cycle laws

            variable = unknown_variables(item)
            serials  = [(unknown_index(item, variable(place)), place = 1, size(variable))]
            orders   = reshape([(variable_orders(item, variable(place)), place = 1, size(variable))], [num_axes, size(variable)])

            if (all(orders == 0)) cycle laws

            axes: do direction = 1, num_axes

               if (any(orders(direction, :) > 0)) cycle axes

               degree(direction, serials)     = maxval(degree(direction, serials))
               continuity(direction, serials) = maxval(continuity(direction, serials))

            end do axes
         end do laws
      end do chains

    end subroutine join_bases

    !===================================================================!
    ! Adds the multiplier of each law, in the order of the laws.
    !===================================================================!

    impure subroutine add_multipliers()

      integer                   , allocatable :: variable(:)
      character(len=NAME_LENGTH)              :: name
      integer                                 :: item

      variable = multiplier % variables()
      allocate(this % block(0))

      laws: do item = 1, num_laws

         name = multiplier % unknown_name(variable(item))

         law_kind: if (constraints % laws(item) % inequality) then

            call check_inequality(item, name)
            call this % add_unknown(name, spread(0, 1, num_axes), spread(0, 1, num_axes))

         else
            call add_multiplier(item, name)
         end if law_kind

         this % block = [this % block, MULTIPLIERS]

      end do laws

    end subroutine add_multipliers

    !===================================================================!
    ! An inequality is a condition on the design alone, and its
    ! multiplier is a number, whose degree nothing reads.
    !===================================================================!

    impure subroutine check_inequality(item, name)

      integer         , intent(in)  :: item
      character(len=*), intent(in)  :: name
      integer         , allocatable :: variable(:)
      integer                       :: place

      variable = formula(item) % variables()

      if (any([(index(formula(item) % unknown_name(variable(place)), '()') == 0, place = 1, size(variable))])) &
           & error stop 'unknowns: an inequality that reads a state or a coordinate is not written yet'
      if (index(name, '()') == 0) error stop 'unknowns: the multiplier of an inequality is a number'

    end subroutine check_inequality

    !===================================================================!
    ! Adds the multiplier of an equation. Along each coordinate it has
    ! the basis of the highest derivative that the law has there, of the
    ! unknown it fixes, or of another that has a higher one.
    !===================================================================!

    impure subroutine add_multiplier(item, name)

      integer         , intent(in)  :: item
      character(len=*), intent(in)  :: name
      integer         , allocatable :: variable(:)
      integer                       :: order(num_axes), given(num_axes), source(num_axes), place, direction

      order    = law_order(:, item)
      source   = findloc(names == fixed(item), .true., dim = 1)
      variable = unknown_variables(item)

      variables: do place = 1, size(variable)

         given  = variable_orders(item, variable(place))
         source = merge(unknown_index(item, variable(place)), source, given > order)
         order  = max(order, given)

      end do variables

      call this % add_unknown(name, [(degree(direction, source(direction)) - order(direction), direction = 1, num_axes)], &
           &                        [(continuity(direction, source(direction)) - order(direction), direction = 1, num_axes)])

    end subroutine add_multiplier

    !===================================================================!
    ! Adds the states, which the laws fix, or the design, which none
    ! does.
    !===================================================================!

    impure subroutine add_block(part)

      integer, intent(in) :: part
      integer             :: item

      unknowns: do item = 1, size(names)

         if (any(fixed == names(item)) .neqv. part == STATES) cycle unknowns

         call this % add_unknown(names(item), degree(:, item), continuity(:, item))
         this % block = [this % block, part]

      end do unknowns

    end subroutine add_block

  end subroutine continuous_add_unknowns

end submodule operation_continuous_unknowns
