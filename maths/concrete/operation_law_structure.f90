!=====================================================================!
! The structure of the laws of a continuous residual and the fields that
! they read. A field is fixed when a law fixes it, and free when none
! does. That is a relation between laws and fields, so it is told by
! their incidences, and neither the field nor the law keeps it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_field) operation_law_structure

  use graph_structure     , only : structure
  use operation_lagrangian, only : MULTIPLIERS, FIXED, FREE
  use operation_expression, only : DERIVATIVE

  implicit none

contains

  !=====================================================================!
  ! The structure of these laws, side B, and the fields of the given
  ! names, side A: the multipliers, one a law in the order of the laws,
  ! and then the others. A law joins the field that it fixes with the
  ! role +1, and every other one that it reads with the role -1. Each
  ! field has its block as its part.
  !
  ! A law fixes the field that it differentiates most, and the laws of
  ! the highest order are the first to take their own. One whose fields
  ! are all fixed by others fixes one that no law does, as a constraint
  ! fixes its reaction. An inequality fixes no field.
  !=====================================================================!

  module impure function continuous_law_structure(this, names) result(graph)

    class(continuous_residual), intent(in), target :: this
    character(len=*)          , intent(in)         :: names(:)
    class(incidence_graph)    , allocatable        :: graph
    type(structure)           , allocatable        :: incidences
    logical                   , allocatable        :: is_read(:,:), is_whole(:), is_inequality(:)
    integer                   , allocatable        :: fixed_field(:), highest(:)
    integer                                        :: item, level, name, num_laws
    integer(int64)            , allocatable        :: part(:)

    num_laws = this % num_laws()

    allocate(is_read(num_laws, size(names)), is_whole(num_laws), is_inequality(num_laws), source = .false.)
    allocate(highest(num_laws)    , source = -1)
    allocate(fixed_field(num_laws), source = 0)

    laws: do item = 1, num_laws
       call read_law(item)
    end do laws

    levels: do level = maxval([highest, 0]), 0, -1
       pairs: do item = 1, num_laws
          if (highest(item) == level .and. .not. is_inequality(item)) call pair_law(item)
       end do pairs
    end do levels

    reactions: do item = 1, num_laws
       if (fixed_field(item) == 0 .and. .not. is_inequality(item)) fixed_field(item) = first_unfixed()
    end do reactions

    ! The incidences, and the block of each field
    part = [(int(merge(MULTIPLIERS, merge(FIXED, FREE, any(fixed_field == name)), name <= num_laws), int64), name = 1, size(names))]

    fixing: do item = 1, num_laws
       if (fixed_field(item) > 0) is_read(item, fixed_field(item)) = .true.
    end do fixing

    allocate(incidences)

    call incidences % construct(pack(spread([(int(name, int64), name = 1, size(names))], 1, num_laws), is_read), &
         & pack(spread([(int(item, int64), item = 1, num_laws)], 2, size(names)), is_read), &
         & pack(merge(1, -1, spread(fixed_field, 2, size(names)) == spread([(name, name = 1, size(names))], 1, num_laws)), is_read), &
         & part, spread(1_int64, 1, num_laws), int(FREE, int64))

    call move_alloc(incidences, graph)

  contains

    !===================================================================!
    ! The formula of the equation of a law.
    !===================================================================!

    impure function law_formula(item) result(formula)

      integer         , intent(in) :: item
      class(residual) , pointer    :: law
      type(expression)             :: formula

      law => this % law(item)

      select type (equation => law % equation)
      class is (continuous_field)
         formula = equation % formula
      end select

    end function law_formula

    !===================================================================!
    ! The order of a derivative, over all coordinates; zero for a field
    ! itself.
    !===================================================================!

    pure integer function total_order(formula, variable)

      type(expression), intent(in) :: formula
      integer         , intent(in) :: variable
      integer                      :: node

      total_order = 0
      node        = variable

      derivatives: do while (formula % node(1, node) == DERIVATIVE)

         total_order = total_order + 1
         node        = formula % node(2, node)

      end do derivatives

    end function total_order

    !===================================================================!
    ! Reads which fields a law reads, the highest order of a derivative
    ! in it, and whether no coordinate of its slice is at a point.
    !===================================================================!

    impure subroutine read_law(item)

      integer         , intent(in)  :: item
      class(residual) , pointer     :: law
      integer         , allocatable :: variable(:)
      type(expression)              :: formula
      integer                       :: place, name

      law => this % law(item)
      is_inequality(item) = law % inequality
      formula             = law_formula(item)
      variable            = formula % variables()

      variables: do place = 1, size(variable)

         if (formula % node(1, variable(place)) == COORDINATE_NODE) cycle variables

         name = findloc(names == formula % unknown_name(variable(place)), .true., dim = 1)

         if (name == 0) error stop 'structure: a law reads a field that is not among the names'

         is_read(item, name) = .true.
         highest(item)       = max(highest(item), total_order(formula, variable(place)))

      end do variables

      select type (slice => law % slice)
      class is (continuous_manifold)

         if (.not. allocated(slice % axis)) return

         associate (line => slice % line(:size(slice % axis)))
           is_whole(item) = all(line % first < line % last)
         end associate

      end select

    end subroutine read_law

    !===================================================================!
    ! Pairs a law with the field that it differentiates most, and of
    ! equal orders with the one of most coordinates. A law over the
    ! whole manifold fixes no number, and no field that another such law
    ! has.
    !===================================================================!

    impure subroutine pair_law(item)

      integer         , intent(in)  :: item
      integer         , allocatable :: variable(:)
      type(expression)              :: formula
      logical                       :: is_other(num_laws)
      integer                       :: place, name, order, extent, largest(2)

      formula        = law_formula(item)
      variable       = formula % variables()
      is_other       = is_whole
      is_other(item) = .false.
      largest        = -1

      variables: do place = 1, size(variable)

         if (formula % node(1, variable(place)) == COORDINATE_NODE) cycle variables

         name   = findloc(names == formula % unknown_name(variable(place)), .true., dim = 1)
         order  = total_order(formula, variable(place))
         extent = num_arguments(names(name))

         if (is_whole(item) .and. (extent == 0 .or. any(is_other .and. fixed_field == name))) cycle variables
         if (order < largest(1) .or. (order == largest(1) .and. extent <= largest(2))) cycle variables

         largest           = [order, extent]
         fixed_field(item) = name

      end do variables

    end subroutine pair_law

    !===================================================================!
    ! The number of coordinates that a field depends on.
    !===================================================================!

    pure integer function num_arguments(name)

      character(len=*), intent(in) :: name
      integer                      :: letter

      num_arguments = 0

      if (index(name, '()') == 0) num_arguments = 1 + count([(name(letter:letter) == ',', letter = 1, len_trim(name))])

    end function num_arguments

    !===================================================================!
    ! The first field that depends on a coordinate and that no law
    ! fixes.
    !===================================================================!

    pure integer function first_unfixed()

      candidates: do first_unfixed = num_laws + 1, size(names)
         if (all(fixed_field /= first_unfixed) .and. num_arguments(names(first_unfixed)) > 0) return
      end do candidates

      error stop 'structure: a law has no field to fix'

    end function first_unfixed

  end function continuous_law_structure

end submodule operation_law_structure
