!=====================================================================!
! The fields of the continuous Lagrangian: those that its statement
! reads, each on its bases. Which of them are fixed and which
! are free is read from the structure of the laws.
!
! A field that is differentiated k times along a coordinate joins
! k - 1 derivatives from cell to cell, since the k-th would otherwise
! have a jump that no law reads; its degree is that of the family, or
! 2 k - 1 when that is higher. The multiplier of a law takes the basis
! of the derivative that the law has of the field it fixes: its degree
! and its continuity are lower by the order. So a law has as many
! numbers as the field it fixes, less those that its boundary fixes.
! With the basis of the field itself it would have more, and no
! solution.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_lagrangian) operation_lagrangian_fields

  use operation_field           , only : residual
  use operation_continuous_field, only : continuous_manifold
  use operation_expression      , only : expression, NAME_LENGTH, COORDINATE, FIELD_NODE => FIELD
  use operation_lagrangian      , only : FIXED
  use graph_incidence           , only : GRAPH_SIDE_B

  implicit none

contains

  !=====================================================================!
  ! The fields of the continuous Lagrangian, a solution whose every
  ! number is zero: the multipliers, one a law in the order of the laws,
  ! then the fields that the laws fix, then those that are free. A
  ! statement without a law has the bases of its fields already, on the
  ! portions that are cancelled.
  !=====================================================================!

  module impure function continuous_lagrangian_fields(this) result(fields)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , allocatable :: fields
    type(continuous_field)      , allocatable :: solution
    type(continuous_manifold)                 :: box                ! every coordinate, with its cells
    type(polynomial)                          :: family
    class(incidence_graph)      , allocatable :: graph
    type(expression)            , allocatable :: formula(:)
    character(len=NAME_LENGTH)  , allocatable :: names(:)
    integer                     , allocatable :: highest(:,:), law_order(:,:), degree(:,:), continuity(:,:), fixed_field(:)
    logical                     , allocatable :: is_inequality(:)   ! of each law
    integer                                   :: num_laws, num_axes, range(2)

    if (.not. (allocated(this % objective) .and. allocated(this % constraints))) error stop 'fields: only an objective with laws is written yet'

    allocate(solution)
    solution % manifold => this % manifold
    num_laws = this % constraints % num_laws()

    statement: if (num_laws == 0) then
       call read_bases()
    else

       call read_statement(this % constraints)
       call read_names()
       call read_structure()

       ! The degree and the continuity of every field but the
       ! multipliers
       degree     = max(spread(box % line % degree, 2, size(names)), 2 * highest - 1)
       continuity = max(highest - 1, 0)

       call lower_reactions()
       call join_bases()
       call set_multipliers()

       call add_block(MULTIPLIERS)
       call add_block(FIXED)
       call add_block(FREE)

       solution % num_points = max(maxval([family % degree, box % line % degree]), 2 * maxval([highest, 0]) - 1) + 1

    end if statement

    range = solution % number_range(size(solution % integrand))
    allocate(solution % numbers(range(2)), source = 0.0_dp)
    call move_alloc(solution, fields)

  contains

    !===================================================================!
    ! Reads the fields of a statement without a law from the portions of
    ! its objective that are cancelled, which have their bases.
    !===================================================================!

    impure subroutine read_bases()

      type(continuous_manifold), target :: portion
      type(continuous_field)            :: member
      integer                           :: item

      select type (objective => this % objective)
      class is (continuous_field)

         solution % num_points = objective % num_points

         portions: do item = 1, size(objective % integrand)

            if (objective % portion(item) % orientation /= 0) cycle portions

            portion               = objective % portion(item)
            portion % orientation = 1
            member % formula      = objective % integrand(item)
            call solution % add(portion % integral(member))

         end do portions

      end select

    end subroutine read_bases

    !===================================================================!
    ! Reads the formulas, those of the laws and then those of the
    ! objective, and the coordinates of their portions.
    !===================================================================!

    impure subroutine read_statement(constraints)

      class(residual), intent(in), target :: constraints
      class(residual), pointer            :: law
      integer                             :: item

      allocate(box % axis(0), box % line(0))

      select type (basis => this % manifold % basis)
      class is (polynomial)
         family = basis
      class default

         error stop 'fields: only the polynomial basis is written yet'

      end select

      select type (objective => this % objective)
      class is (continuous_field)

         if (objective % formula % root /= 0 .or. .not. allocated(objective % integrand)) &
              & error stop 'fields: an objective that is not an integral is not written yet'

         allocate(formula(num_laws + size(objective % integrand)), is_inequality(num_laws))

         laws: do item = 1, num_laws

            law => constraints % law(item)
            is_inequality(item) = law % inequality

            select type (equation => law % equation)
            class is (continuous_field)
               formula(item) = equation % formula
            end select

            select type (slice => law % slice)
            class is (continuous_manifold)
               if (allocated(slice % axis)) call add_axes(slice)
            end select

         end do laws

         integrands: do item = 1, size(objective % integrand)

            formula(num_laws + item) = objective % integrand(item)
            call add_axes(objective % portion(item))

         end do integrands

      end select

      num_axes = size(box % axis)

    end subroutine read_statement

    !===================================================================!
    ! Adds the coordinates of a portion that the box does not have, on
    ! the family of the basis. A line that has a family keeps it.
    !===================================================================!

    impure subroutine add_axes(portion)

      class(continuous_manifold), intent(in) :: portion
      integer                                :: direction, place

      axes: do direction = 1, size(portion % axis)

         associate (line => portion % line(direction))

           if (line % first == line % last) cycle axes

           place = findloc(box % axis == portion % axis(direction), .true., dim = 1)

           if (place == 0) call box % add_coordinate(portion % axis(direction), line % first, line % last, family)
           if (place == 0) place = size(box % axis)
           if (line % num_cells > 0) box % line(place) = line

         end associate

      end do axes

    end subroutine add_axes

    !===================================================================!
    ! The variables of a formula that are fields.
    !===================================================================!

    pure function field_variables(item) result(variable)

      integer, intent(in)  :: item
      integer, allocatable :: variable(:)

      variable = formula(item) % variables()
      variable = pack(variable, formula(item) % node(1, variable) /= COORDINATE)

    end function field_variables

    !===================================================================!
    ! The orders of the derivatives of a variable, along each coordinate
    ! of the box.
    !===================================================================!

    pure function variable_orders(item, variable) result(order)

      integer, intent(in) :: item, variable
      integer             :: order(num_axes)

      order = formula(item) % orders(variable, box % axis)

    end function variable_orders

    !===================================================================!
    ! The index among the names of the field that a variable reads.
    !===================================================================!

    pure integer function name_index(item, variable)

      integer, intent(in) :: item, variable

      name_index = findloc(names == formula(item) % leaf_name(variable), .true., dim = 1)

    end function name_index

    !===================================================================!
    ! Lists the multipliers, and then every other field, with the
    ! highest order of its derivatives along each coordinate.
    !===================================================================!

    impure subroutine read_names()

      type(expression)                        :: multiplier
      integer                   , allocatable :: variable(:)
      character(len=NAME_LENGTH)              :: name
      integer                                 :: item, place, serial

      select type (lambda => this % lambda)
      class is (continuous_field)
         multiplier = lambda % formula
      end select

      variable = multiplier % variables()

      if (size(variable) /= num_laws) error stop 'fields: each law has a multiplier of its own'

      allocate(names(num_laws), highest(num_axes, num_laws))
      highest = 0

      multiplier_names: do item = 1, num_laws
         names(item) = multiplier % leaf_name(variable(item))
      end do multiplier_names

      formulas: do item = 1, size(formula)

         variable = field_variables(item)

         variables: do place = 1, size(variable)

            serial = name_index(item, variable(place))

            names_entry: if (serial == 0) then

               name    = formula(item) % leaf_name(variable(place))
               names   = [names, name]
               serial  = size(names)
               highest = reshape([highest, spread(0, 1, num_axes)], [num_axes, serial])

            end if names_entry

            highest(:, serial) = max(highest(:, serial), variable_orders(item, variable(place)))

         end do variables
      end do formulas

    end subroutine read_names

    !===================================================================!
    ! Reads the field that each law fixes, zero for an inequality, from
    ! the structure of the laws, and the orders of its derivative in the
    ! law.
    !===================================================================!

    impure subroutine read_structure()

      integer(int64), allocatable :: members(:)
      integer       , allocatable :: variable(:)
      integer                     :: item, place, order(num_axes)

      select type (laws => this % constraints)
      class is (continuous_residual)
         allocate(graph, source = laws % structure(names))
      end select

      allocate(fixed_field(num_laws), law_order(num_axes, num_laws))
      fixed_field = 0
      law_order   = 0

      laws: do item = 1, num_laws

         members = graph % incident(GRAPH_SIDE_B, int(item, int64))

         incidences: do place = 1, size(members)
            if (graph % incidence_role(GRAPH_SIDE_B, int(item, int64), members(place)) == 1) fixed_field(item) = int(members(place))
         end do incidences

         variable = field_variables(item)

         variables: do place = 1, size(variable)

            order = variable_orders(item, variable(place))

            if (name_index(item, variable(place)) == fixed_field(item) .and. sum(order) > sum(law_order(:, item))) law_order(:, item) = order

         end do variables
      end do laws

    end subroutine read_structure

    !===================================================================!
    ! Whether a formula reads the field of an index among the names.
    !===================================================================!

    pure logical function reads(item, serial)

      integer, intent(in)  :: item, serial
      integer, allocatable :: variable(:)
      integer              :: place

      variable = field_variables(item)
      reads    = any([(name_index(item, variable(place)) == serial, place = 1, size(variable))])

    end function reads

    !===================================================================!
    ! A field that a law fixes without reading it is a reaction. It
    ! takes the basis of the highest derivative in the laws that read
    ! it.
    !===================================================================!

    impure subroutine lower_reactions()

      integer :: item, place, order(num_axes)

      laws: do item = 1, num_laws

         if (fixed_field(item) == 0) cycle laws
         if (reads(item, fixed_field(item))) cycle laws

         order = 0

         readers: do place = 1, num_laws
            if (reads(place, fixed_field(item))) order = max(order, law_order(:, place))
         end do readers

         degree(:, fixed_field(item))     = degree(:, fixed_field(item)) - order
         continuity(:, fixed_field(item)) = max(order - 1, 0) - order

      end do laws

    end subroutine lower_reactions

    !===================================================================!
    ! A law that gives a field as the derivative of another, as a
    ! velocity, joins their bases along the other coordinates. A chain
    ! of such laws is as long as their number at most.
    !===================================================================!

    impure subroutine join_bases()

      integer, allocatable :: variable(:), serials(:), orders(:,:)
      integer              :: item, level, place, direction

      chains: do level = 1, num_laws
         laws: do item = 1, num_laws

            if (is_inequality(item)) cycle laws

            variable = field_variables(item)
            serials  = [(name_index(item, variable(place)), place = 1, size(variable))]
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
    ! Sets the basis of the multiplier of each law. Along each
    ! coordinate it is that of the highest derivative that the law has
    ! there, of the field it fixes, or of another that has a higher one.
    ! The multiplier of an inequality is a number.
    !===================================================================!

    impure subroutine set_multipliers()

      integer, allocatable :: variable(:)
      integer              :: order(num_axes), given(num_axes), source(num_axes), item, place, direction

      laws: do item = 1, num_laws

         if (is_inequality(item)) call check_inequality(item)
         if (is_inequality(item)) cycle laws

         order    = law_order(:, item)
         source   = fixed_field(item)
         variable = field_variables(item)

         variables: do place = 1, size(variable)

            given  = variable_orders(item, variable(place))
            source = merge(name_index(item, variable(place)), source, given > order)
            order  = max(order, given)

         end do variables

         axes: do direction = 1, num_axes

            degree(direction, item)     = degree(direction, source(direction)) - order(direction)
            continuity(direction, item) = continuity(direction, source(direction)) - order(direction)

         end do axes
      end do laws

    end subroutine set_multipliers

    !===================================================================!
    ! An inequality is a condition on numbers that are free, and its
    ! multiplier is a number.
    !===================================================================!

    impure subroutine check_inequality(item)

      integer, intent(in)  :: item
      integer, allocatable :: variable(:)
      integer              :: place

      variable = formula(item) % variables()

      if (any([(index(formula(item) % leaf_name(variable(place)), '()') == 0, place = 1, size(variable))])) &
           & error stop 'fields: an inequality that reads a coordinate, or a field of one, is not written yet'
      if (index(names(item), '()') == 0) error stop 'fields: the multiplier of an inequality is a number'

    end subroutine check_inequality

    !===================================================================!
    ! Adds the fields of a block to the solution, each on the portion of
    ! its own coordinates, whose lines are its bases.
    !===================================================================!

    impure subroutine add_block(part)

      integer, intent(in) :: part
      integer             :: item

      fields: do item = 1, size(names)
         if (graph % owner_part(GRAPH_SIDE_A, int(item, int64)) == part) call add_field(item)
      end do fields

    end subroutine add_block

    !===================================================================!
    ! Adds a field to the solution.
    !===================================================================!

    impure subroutine add_field(item)

      integer                  , intent(in)  :: item
      type(continuous_manifold), target      :: portion
      type(continuous_field)                 :: member
      character(len=:)         , allocatable :: arguments
      integer                                :: direction, last

      arguments = ',' // names(item)(index(names(item), '(') + 1:index(names(item), ')') - 1) // ','
      last      = 0
      allocate(portion % axis(0), portion % line(0))

      axes: do direction = 1, num_axes

         if (index(arguments, ',' // trim(box % axis(direction)) // ',') == 0) cycle axes

         last = last + 1

         associate (line => box % line(direction))
           call portion % add_coordinate(box % axis(direction), line % first, line % last, line)
         end associate

         portion % line(last) % degree     = degree(direction, item)
         portion % line(last) % continuity = continuity(direction, item)

      end do axes

      call member % formula % append_leaf(FIELD_NODE, names(item))
      call solution % add(portion % integral(member))

    end subroutine add_field

  end function continuous_lagrangian_fields

end submodule operation_lagrangian_fields
