!=====================================================================!
! Module for the continuous manifold, its fields and its laws. They
! share one module since the manifold makes its own fields and its own
! laws. Nothing here names a discrete kind.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_field

  use iso_fortran_env     , only : dp => real64, int64
  use graph_incidence     , only : incidence_graph
  use operation_field     , only : manifold, field, residual
  use operation_polynomial, only : polynomial
  use operation_sparse    , only : sparse
  use operation_expression, only : expression, NAME_LENGTH, ADDITION => SUM, MULTIPLICATION => PRODUCT, &
       & UNKNOWN_NODE => UNKNOWN, COORDINATE_NODE => COORDINATE, STEP => HEAVISIDE

  implicit none

  private
  public :: continuous_manifold, continuous_field, continuous_residual, NUM_AXES

  integer, parameter :: NUM_AXES = 4   ! the most coordinates of a manifold

  !=====================================================================!
  ! Type that models the continuous manifold, Omega. Its basis is a
  ! family. Its inner product M is the integral of the product of two
  ! fields.
  !=====================================================================!

  type, extends(manifold) :: continuous_manifold

     character(len=NAME_LENGTH), allocatable :: axis(:)          ! the names of its coordinates
     type(polynomial)                        :: line(NUM_AXES)   ! its cells along each coordinate, or one point

   contains
     procedure :: add_coordinate   => continuous_add_coordinate   ! its name, its line, and the cells on it
     procedure :: inner_product    => continuous_inner_product
     procedure :: portion_integral => continuous_integral
     procedure :: coordinate       => continuous_coordinate
     procedure :: unknown          => continuous_unknown
     procedure :: normal           => continuous_normal
     procedure :: residual         => continuous_law
     procedure :: bound            => continuous_bound
     procedure :: parametrization  => continuous_parametrization
     procedure :: wireframe        => continuous_wireframe
     procedure :: structure        => continuous_structure
  end type continuous_manifold

  !=====================================================================!
  ! Type that models a continuous field: the formula that the operators
  ! make of coordinates and unknowns; or an integral, which has a
  ! formula on each of its portions; or a solution, which has the names
  ! of its unknowns, their bases and their numbers.
  !=====================================================================!

  type, extends(field) :: continuous_field

     type(expression)                        :: formula                ! of the coordinates and the unknowns
     type(expression)          , allocatable :: integrand(:)           ! of an integral: its formula on each portion
     type(continuous_manifold) , allocatable :: portion(:)             ! of an integral: the coordinates and the line of each
     type(continuous_manifold)               :: box                    ! of a solution: the coordinates, and the cells on them
     character(len=NAME_LENGTH), allocatable :: unknown_name(:)        ! of a solution: each unknown with its arguments, 'u(t,x)'
     integer                   , allocatable :: degree(:,:)            ! of each unknown along each coordinate, -1 where that is no argument
     integer                   , allocatable :: continuity(:,:)        ! of each unknown along each coordinate, -1 where that is no argument
     integer                   , allocatable :: last_number(:)         ! a zero, and then the last number of each unknown
     integer                   , allocatable :: block(:)               ! of each unknown of the solution: multipliers, states or design
     integer                                 :: num_points = 2         ! of the quadrature, along a cell
     logical                                 :: integrated = .false.   ! the numbers are those of a partial, dL/dz

   contains
     procedure :: add            => continuous_add
     procedure :: multiply       => continuous_multiply
     procedure :: transform      => continuous_transform
     procedure :: slope          => continuous_slope
     procedure :: equals         => continuous_equals
     procedure :: partial        => continuous_partial
     procedure :: value          => continuous_value
     procedure :: provide_values => continuous_provide_values
     procedure :: restriction    => continuous_restriction
     procedure :: prolongation   => continuous_prolongation
     procedure :: evaluate       => continuous_evaluate       ! an integral at a solution, with its partials
     procedure :: add_unknown    => continuous_add_unknown    ! its name, its degrees and its continuities
     procedure :: add_unknowns   => continuous_add_unknowns   ! those that a statement reads, with their bases
     procedure :: unknown_line   => continuous_unknown_line   ! the basis of an unknown along a coordinate
     procedure :: number_range   => continuous_number_range   ! the first and the last number of an unknown
  end type continuous_field

  !=====================================================================!
  ! Type that models a continuous residual: laws whose equations are
  ! continuous fields. All it does is written once, in residual.
  !=====================================================================!

  type, extends(residual) :: continuous_residual
   contains
     procedure :: provide_values => continuous_law_values
  end type continuous_residual

  interface

     !----------------------------------------------------------------!
     ! Interface for the restriction of a continuous field onto omega;
     ! its body is in operation_continuous_field_restriction, since it
     ! makes a discrete field.
     !----------------------------------------------------------------!

     module impure function continuous_restriction(this, omega) result(mapped)
       class(continuous_field), intent(in)         :: this
       class(manifold)        , intent(in), target :: omega
       class(field)           , allocatable        :: mapped
     end function continuous_restriction

     !----------------------------------------------------------------!
     ! Interface for the number of an integral at a solution, with its
     ! partial and its second partials when asked; its body is in
     ! operation_continuous_evaluation.
     !----------------------------------------------------------------!

     module pure subroutine continuous_evaluate(this, solution, value, partial, second_partials)
       class(continuous_field), intent(in)              :: this, solution
       real(dp)               , intent(out)             :: value
       real(dp)               , intent(out)  , optional :: partial(:)
       type(sparse)           , intent(inout), optional :: second_partials
     end subroutine continuous_evaluate

     !----------------------------------------------------------------!
     ! Interface for the unknowns of a solution, deduced from an
     ! objective, its laws and the sum of their multipliers; its body
     ! is in operation_continuous_unknowns.
     !----------------------------------------------------------------!

     module impure subroutine continuous_add_unknowns(this, objective, constraints, lambda)
       class(continuous_field), intent(inout) :: this
       class(field)           , intent(in)    :: objective, lambda
       class(residual)        , intent(in)    :: constraints
     end subroutine continuous_add_unknowns

     !----------------------------------------------------------------!
     ! Interface for the values of the unknowns where these laws hold;
     ! its body is in operation_law_values, since it
     ! minimizes a Lagrangian.
     !----------------------------------------------------------------!

     recursive module impure subroutine continuous_law_values(this, solution)
       class(continuous_residual), intent(in)    :: this
       class(field)              , intent(inout) :: solution
     end subroutine continuous_law_values

  end interface

contains

  !=====================================================================!
  ! Adds an unknown to a solution, with its degree and its continuity
  ! along each coordinate of the box. Those along a coordinate that is
  ! no argument of it are not read.
  !=====================================================================!

  pure subroutine continuous_add_unknown(this, name, degree, continuity)

    class(continuous_field)   , intent(inout) :: this
    character(len=*)          , intent(in)    :: name
    integer                   , intent(in)    :: degree(:), continuity(:)
    character(len=NAME_LENGTH)                :: added
    character(len=:)          , allocatable   :: arguments
    type(polynomial)                          :: basis
    integer                                   :: added_degree(NUM_AXES), added_continuity(NUM_AXES)
    integer                                   :: direction, num_unknowns, num_functions

    first_unknown: if (.not. allocated(this % unknown_name)) then

       allocate(this % unknown_name(0), this % degree(NUM_AXES, 0), this % continuity(NUM_AXES, 0))
       this % last_number = [0]

    end if first_unknown

    added            = name
    arguments        = ',' // name(index(name, '(') + 1:index(name, ')') - 1) // ','
    added_degree     = -1
    added_continuity = -1
    num_functions    = 1

    axes: do direction = 1, size(this % box % axis)

       if (index(arguments, ',' // trim(this % box % axis(direction)) // ',') == 0) cycle axes

       added_degree(direction)     = degree(direction)
       added_continuity(direction) = continuity(direction)
       basis                       = this % box % line(direction)
       basis % degree              = degree(direction)
       basis % continuity          = continuity(direction)
       num_functions               = num_functions * int(basis % number_of_basis_functions())

    end do axes

    num_unknowns        = size(this % unknown_name) + 1
    this % unknown_name = [this % unknown_name, added]
    this % degree       = reshape([this % degree, added_degree], [NUM_AXES, num_unknowns])
    this % continuity   = reshape([this % continuity, added_continuity], [NUM_AXES, num_unknowns])
    this % last_number  = [this % last_number, this % last_number(num_unknowns) + num_functions]

  end subroutine continuous_add_unknown

  !=====================================================================!
  ! The basis of an unknown of the solution along a coordinate.
  !=====================================================================!

  pure function continuous_unknown_line(this, item, direction) result(basis)

    class(continuous_field), intent(in) :: this
    integer                , intent(in) :: item, direction
    type(polynomial)                    :: basis

    basis              = this % box % line(direction)
    basis % degree     = this % degree(direction, item)
    basis % continuity = this % continuity(direction, item)

  end function continuous_unknown_line

  !=====================================================================!
  ! The first and the last number of an unknown in the solution.
  !=====================================================================!

  pure function continuous_number_range(this, name) result(range)

    class(continuous_field), intent(in) :: this
    character(len=*)       , intent(in) :: name
    integer                             :: range(2)
    integer                             :: item

    item = findloc(this % unknown_name == name, .true., dim = 1)

    if (item == 0) error stop 'continuous_number_range: the solution does not have this unknown'

    range = [this % last_number(item) + 1, this % last_number(item + 1)]

  end function continuous_number_range

  !=====================================================================!
  ! Adds a coordinate: the line from first to last, in equal cells.
  !=====================================================================!

  pure subroutine continuous_add_coordinate(this, name, first, last, num_cells)

    class(continuous_manifold), intent(inout) :: this
    character(len=*)          , intent(in)    :: name
    real(dp)                  , intent(in)    :: first, last
    integer                   , intent(in)    :: num_cells
    character(len=NAME_LENGTH)                :: added

    added = name

    if (.not. allocated(this % axis)) allocate(this % axis(0))

    if (size(this % axis) == NUM_AXES) error stop 'continuous_add_coordinate: a manifold has too many coordinates'

    this % axis                    = [this % axis, added]
    this % line(size(this % axis)) = polynomial(first, last, num_cells, 1, 0)

  end subroutine continuous_add_coordinate

  !=====================================================================!
  ! Adds another field to this continuous field: the numbers of two
  ! fields of unknowns, or the formulas and the integrals of two
  ! expressions. A discrete field is prolonged first.
  !=====================================================================!

  recursive impure subroutine continuous_add(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    select type (other)
    class is (continuous_field)

       if (.not. associated(this % manifold)) this % manifold => other % manifold

       if (allocated(this % numbers) .neqv. allocated(other % numbers)) &
            & error stop 'continuous_add: the numbers of unknowns and an expression are not added'

       numbers: if (allocated(this % numbers)) then

          if (size(this % numbers) /= size(other % numbers)) error stop 'continuous_add: the two fields are on two bases'

          this % numbers = this % numbers + other % numbers

       else

          call this % formula % combine(ADDITION, other % formula)

          if (allocated(other % integrand)) call add_portions(this, other)

       end if numbers

    class default
       call this % add(other % prolongation(this % manifold))
    end select

  contains

    !===================================================================!
    ! Appends the formulas of an integral, each with its portion.
    !===================================================================!

    pure subroutine add_portions(total, added)

      class(continuous_field)  , intent(inout) :: total
      class(continuous_field)  , intent(in)    :: added
      type(expression)         , allocatable   :: integrands(:)
      type(continuous_manifold), allocatable   :: portions(:)
      integer                                  :: item, num_present

      num_present = 0

      if (allocated(total % integrand)) num_present = size(total % integrand)

      allocate(integrands(num_present + size(added % integrand)), portions(num_present + size(added % integrand)))

      present_portions: do item = 1, num_present

         integrands(item)      = total % integrand(item)
         portions(item) % axis = total % portion(item) % axis
         portions(item) % line = total % portion(item) % line

      end do present_portions

      added_portions: do item = 1, size(added % integrand)

         integrands(num_present + item)      = added % integrand(item)
         portions(num_present + item) % axis = added % portion(item) % axis
         portions(num_present + item) % line = added % portion(item) % line

      end do added_portions

      call move_alloc(integrands, total % integrand)
      call move_alloc(portions, total % portion)

    end subroutine add_portions

  end subroutine continuous_add

  !=====================================================================!
  ! Scales this continuous field by factor.
  !=====================================================================!

  pure subroutine continuous_multiply(this, factor)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: factor
    type(expression)                       :: constant
    integer                                :: item

    call constant % append_number(factor)

    numbers: if (allocated(this % numbers)) then

       this % numbers = factor * this % numbers
       return

    end if numbers

    if (this % formula % root /= 0) call this % formula % combine(MULTIPLICATION, constant)
    if (.not. allocated(this % integrand)) return

    portions: do item = 1, size(this % integrand)
       call this % integrand(item) % combine(MULTIPLICATION, constant)
    end do portions

  end subroutine continuous_multiply

  !=====================================================================!
  ! Transforms this continuous field by an operation at each point: its
  ! formula is the operand of a node that is added to it.
  ! The slope of a step is not read by a quadrature, so the step of an
  ! unknown, a design among them, is refused.
  !=====================================================================!

  pure subroutine continuous_transform(this, operation, number, other)

    class(continuous_field), intent(inout)        :: this
    integer                , intent(in)           :: operation
    real(dp)               , intent(in), optional :: number
    class(field)           , intent(in), optional :: other

    if (allocated(this % numbers)) error stop 'continuous_transform: only that of a formula is written yet'
    if (this % formula % root == 0 .and. operation /= ADDITION) error stop 'continuous_transform: that of an integral is not written yet'

    steps: if (operation == STEP) then
       if (any(this % formula % node(1, this % formula % variables()) /= COORDINATE_NODE)) &
            & error stop 'heaviside: the step of an unknown has no slope that a quadrature reads'
    end if steps

    operands: if (present(other)) then

       select type (other)
       class is (continuous_field)

          if (other % formula % root == 0) error stop 'continuous_transform: only that by a formula is written yet'

          call this % formula % transform(operation, other = other % formula)

       class default

          error stop 'continuous_transform: the other operand is a continuous field'

       end select

    else
       call this % formula % transform(operation, number)
    end if operands

  end subroutine continuous_transform

  !=====================================================================!
  ! The derivative of a continuous field along a coordinate.
  !=====================================================================!

  impure function continuous_slope(this, coordinate) result(slope)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: coordinate
    class(field)           , allocatable :: slope
    type(continuous_field) , allocatable :: differentiated

    if (this % formula % root == 0) error stop 'continuous_slope: only that of a formula is written yet'

    select type (coordinate)
    class is (continuous_field)

       if (coordinate % formula % root == 0) error stop 'continuous_slope: a derivative is taken along a coordinate'

       associate (node => coordinate % formula % node(:, coordinate % formula % root))

         if (node(1) /= COORDINATE_NODE) error stop 'continuous_slope: a derivative is taken along a coordinate'

         allocate(differentiated, source = this)
         call differentiated % formula % differentiate(coordinate % formula % name(node(2)))

       end associate

    end select

    call move_alloc(differentiated, slope)

  end function continuous_slope

  !=====================================================================!
  ! Whether other is the same formula, written in the same way.
  !=====================================================================!

  recursive pure function continuous_equals(this, other) result(equals)

    class(continuous_field), intent(in) :: this
    class(field)           , intent(in) :: other
    logical                             :: equals

    equals = .false.

    select type (other)
    class is (continuous_field)

       associate (left => this % formula, right => other % formula)

         if (left % root == 0 .or. left % root /= right % root .or. left % num_nodes /= right % num_nodes) return
         if (any(left % node(:, :left % num_nodes) /= right % node(:, :right % num_nodes))) return
         if (any(left % number(:left % num_nodes) /= right % number(:right % num_nodes))) return
         if (allocated(left % name) .neqv. allocated(right % name)) return

         equals = .true.

         names: if (allocated(left % name)) then

            equals = size(left % name) == size(right % name)

            if (equals) equals = all(left % name == right % name)

         end if names

       end associate

    end select

  end function continuous_equals

  !=====================================================================!
  ! The partial derivative of this continuous field in an unknown. This
  ! field is a density, to be integrated, so a derivative of the unknown
  ! is moved by parts from its variation onto the partial in it:
  !
  !      dl/du - (dl/du_t)_t + (dl/du_tt)_tt - ....
  !
  ! It is the law of the unknown inside the manifold. The terms that
  ! this leaves on the boundary are not in it.
  !=====================================================================!

  impure function continuous_partial(this, solution) result(gradient)

    class(continuous_field)   , intent(in)  :: this
    class(field)              , intent(in)  :: solution
    class(field)              , allocatable :: gradient
    type(continuous_field)    , allocatable :: partial, term
    character(len=NAME_LENGTH), allocatable :: coordinate(:)
    character(len=NAME_LENGTH)              :: name
    integer                   , allocatable :: variable(:), order(:)
    integer                                 :: place, direction, repeat

    if (this % formula % root == 0)   error stop 'continuous_partial: only that of a formula is written yet'
    if (allocated(this % integrand)) error stop 'continuous_partial: that of an integral is not written yet'

    allocate(partial, source = this)
    call partial % formula % transform(MULTIPLICATION, number = 0.0_dp)

    select type (solution)
    class is (continuous_field)

       if (solution % formula % root == 0) error stop 'continuous_partial: that at the values of a solution is not written yet'
       if (solution % formula % node(1, solution % formula % root) /= UNKNOWN_NODE) error stop 'continuous_partial: a partial is taken in one unknown'

       name     = solution % formula % unknown_name(solution % formula % root)
       variable = this % formula % variables()

       ! The names of the coordinates are among those of the formula
       coordinate = this % formula % name

       variables: do place = 1, size(variable)

          if (this % formula % unknown_name(variable(place)) /= name) cycle variables

          if (allocated(term)) deallocate(term)

          allocate(term, source = this)
          call term % formula % differentiate(variable = variable(place))
          order = this % formula % orders(variable(place), coordinate)

          ! A derivative moves onto the partial in it, with its sign
          ! changed
          directions: do direction = 1, size(order)
             derivatives: do repeat = 1, order(direction)

                call term % formula % differentiate(coordinate(direction))
                call term % formula % transform(MULTIPLICATION, number = -1.0_dp)

             end do derivatives
          end do directions

          call partial % formula % combine(ADDITION, term % formula)

       end do variables

    class default

       error stop 'continuous_partial: the unknown is a continuous field'

    end select

    call move_alloc(partial, gradient)

  end function continuous_partial

  !=====================================================================!
  ! This continuous field, where its unknowns have the values of the
  ! solution: the numbers of an unknown, or the number of an integral.
  !=====================================================================!

  impure function continuous_value(this, solution) result(value)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: solution
    class(field)           , allocatable :: value
    type(continuous_field) , allocatable :: evaluated
    real(dp)                             :: number
    integer                              :: range(2)

    allocate(evaluated)
    evaluated % manifold => this % manifold

    select type (solution)
    class is (continuous_field)

       field_kind: if (allocated(this % integrand)) then

          if (this % formula % root /= 0) error stop 'continuous_value: that of an integral and a formula together is not written yet'

          call this % evaluate(solution, number)
          evaluated % numbers = [number]

       else

          if (this % formula % node(1, this % formula % root) /= UNKNOWN_NODE) &
               & error stop 'continuous_value: that of a formula is not written yet; an unknown and an integral have one'

          range               = solution % number_range(this % formula % unknown_name(this % formula % root))
          evaluated % numbers = solution % numbers(range(1):range(2))

       end if field_kind

    class default

       error stop 'continuous_value: the values of a continuous field are those of a continuous one'

    end select

    call move_alloc(evaluated, value)

  end function continuous_value

  !=====================================================================!
  ! Gives the unknowns of the solution the numbers that they have in
  ! this field. They are matched by name, on the same basis. On points,
  ! add restricts this field first.
  !=====================================================================!

  impure subroutine continuous_provide_values(this, solution)

    class(continuous_field), intent(in)    :: this
    class(field)           , intent(inout) :: solution
    integer                                :: item, place, range(2), solution_range(2)
    logical                                :: same_basis(NUM_AXES)

    select type (solution)
    class is (continuous_field)

       unknowns: do item = 1, size(this % unknown_name)

          place = findloc(solution % unknown_name == this % unknown_name(item), .true., dim = 1)

          if (place == 0) cycle unknowns

          ! The two bases are compared along each coordinate
          same_basis = this % box % line % num_cells == solution % box % line % num_cells   ! as many cells
          same_basis = same_basis .and. this % degree(:, item) == solution % degree(:, place)   ! the same degree
          same_basis = same_basis .and. this % continuity(:, item) == solution % continuity(:, place)   ! as many derivatives joined
          same_basis = same_basis .or. (this % degree(:, item) < 0 .and. solution % degree(:, place) < 0)   ! no argument of either

          if (.not. all(same_basis)) error stop 'continuous_provide_values: a solution on another basis is not written yet'

          range          = this % number_range(this % unknown_name(item))
          solution_range = solution % number_range(this % unknown_name(item))

          solution % numbers(solution_range(1):solution_range(2)) = this % numbers(range(1):range(2))

       end do unknowns

    class default

       call solution % multiply(0.0_dp)
       call solution % add(this)

    end select

  end subroutine continuous_provide_values

  !=====================================================================!
  ! Prolongs this continuous field onto omega. On the same basis it is
  ! the same field.
  !=====================================================================!

  impure function continuous_prolongation(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped

    if (this % manifold % basis % number_of_basis_functions() /= omega % basis % number_of_basis_functions()) &
         & error stop 'continuous_prolongation: that onto another basis is not written yet'

    allocate(mapped, source = this)
    mapped % manifold => omega

  end function continuous_prolongation

  !=====================================================================!
  ! The inner product of the continuous manifold: the integral of the
  ! product of the two fields. That of two fields of unknowns is taken
  ! unknown after unknown, each over its own coordinates, and summed. A
  ! partial, dL/dz, is integrated already, number by number, so its
  ! product with a field is the sum of the products of their numbers.
  !
  ! The points of the quadrature are doubled until the integral of two
  ! formulas does not change.
  !=====================================================================!

  impure function continuous_inner_product(this, left, right) result(product)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: left, right
    real(dp)                                :: product
    type(continuous_manifold) , target      :: portion
    type(continuous_field)                  :: total, integrand, solution
    type(expression)                        :: half
    real(dp)                  , allocatable :: partial(:)
    real(dp)                                :: before
    integer                                 :: item

    product = 0.0_dp

    select type (left)
    class is (continuous_field)

       select type (right)
       class is (continuous_field)

          kinds: if (left % integrated .or. right % integrated) then
             product = dot_product(left % numbers, right % numbers)
          else if (left % formula % root /= 0 .and. right % formula % root /= 0) then

             ! A formula of coordinates alone, read at a solution that
             ! has no unknown
             call total % add(this % integral(left * right))
             allocate(solution % box % axis(0), solution % unknown_name(0), solution % degree(NUM_AXES, 0), solution % numbers(0))
             call total % evaluate(solution, product)

             refinements: do

                before                = product
                solution % num_points = 2 * solution % num_points
                call total % evaluate(solution, product)

                if (abs(product - before) <= 16.0_dp * epsilon(1.0_dp) * abs(product)) exit refinements
                if (solution % num_points > 64) error stop 'continuous_inner_product: the quadrature does not settle'

             end do refinements

          else if (allocated(left % numbers) .and. allocated(right % numbers)) then

             if (allocated(this % joined) .or. this % orientation /= 1) error stop 'continuous_inner_product: that of two solutions on a sum is not written yet'

             ! The integral of left * right is the partial, along right,
             ! of the integral of left ** 2 / 2
             portion % axis = left % box % axis
                   call half % append_number(0.5_dp)

             unknowns: do item = 1, size(left % unknown_name)

                ! The portion where the coordinates that are not
                ! arguments of the unknown are at their first points
                portion % line = left % box % line

                where (left % degree(:, item) < 0) portion % line % last = portion % line % first

                integrand % formula = expression()
                call integrand % formula % append_leaf(UNKNOWN_NODE, left % unknown_name(item))
                call integrand % formula % raise(2.0_dp)
                call integrand % formula % combine(MULTIPLICATION, half)
                call total % add(portion % integral(integrand))

             end do unknowns

             allocate(partial(size(left % numbers)))
             call total % evaluate(left, product, partial)
             product = dot_product(partial, right % numbers)

          else

             error stop 'continuous_inner_product: that of a formula and the numbers of unknowns is not written yet'

          end if kinds

       end select

    end select

  end function continuous_inner_product

  !=====================================================================!
  ! The integral of integrand over one portion of the continuous
  ! manifold. It keeps the
  ! integrand and the lines that it is integrated on.
  !=====================================================================!

  impure function continuous_integral(this, integrand) result(total)

    class(continuous_manifold), intent(in), target :: this
    class(field)              , intent(in)         :: integrand
    class(field)              , allocatable        :: total
    type(continuous_field)    , allocatable        :: functional

    allocate(functional)
    functional % manifold => this
    allocate(functional % integrand(1), functional % portion(1))

    ! A manifold without a coordinate is one point
    if (allocated(this % axis))       functional % portion(1) % axis = this % axis
    if (.not. allocated(this % axis)) allocate(functional % portion(1) % axis(0))

    functional % portion(1) % line = this % line

    select type (integrand)
    class is (continuous_field)

       if (integrand % formula % root == 0) error stop 'integral: only that of a formula is written yet'

       functional % integrand(1) = integrand % formula

    class default

       error stop 'integral: over a continuous manifold, only that of a continuous field is written yet'

    end select

    call move_alloc(functional, total)

  end function continuous_integral

  !=====================================================================!
  ! A coordinate of the continuous manifold, by its name.
  !=====================================================================!

  impure function continuous_coordinate(this, name) result(coordinate)

    class(continuous_manifold), intent(in), target :: this
    character(len=*)          , intent(in)         :: name
    class(field)              , allocatable        :: coordinate
    type(continuous_field)    , allocatable        :: argument

    allocate(argument)
    argument % manifold => this
    call argument % formula % append_leaf(COORDINATE_NODE, name)
    call move_alloc(argument, coordinate)

  end function continuous_coordinate

  !=====================================================================!
  ! An unknown of the continuous manifold, by its name. Its arguments
  ! are the coordinates that the laws of the manifold bound, so one on a
  ! point, or on a manifold without coordinates, is a number.
  !=====================================================================!

  impure function continuous_unknown(this, name, num_components) result(unknown)

    class(continuous_manifold), intent(in), target   :: this
    character(len=*)          , intent(in)           :: name
    integer                   , intent(in), optional :: num_components
    class(field)              , allocatable          :: unknown
    type(continuous_field)    , allocatable          :: symbol
    character(len=NAME_LENGTH)                       :: arguments
    integer                                          :: direction

    components: if (present(num_components)) then
       if (num_components /= 1) error stop 'continuous_unknown: one of several components is not written yet'
    end if components

    if (allocated(this % joined)) error stop 'continuous_unknown: that of a sum is not written yet'

    arguments = ''

    coordinates: if (allocated(this % axis)) then

       axes: do direction = 1, size(this % axis)

          associate (line => this % line(direction))

            if (line % first == line % last) cycle axes

            if (max(-line % first, line % last) == huge(1.0_dp)) &
                 & error stop 'continuous_unknown: a coordinate does not end; slice the manifold by its two ends'

          end associate

          arguments = trim(arguments) // ',' // trim(this % axis(direction))

       end do axes

    end if coordinates

    allocate(symbol)
    symbol % manifold => this
    call symbol % formula % append_leaf(UNKNOWN_NODE, name // '(' // trim(arguments(2:)) // ')')
    call move_alloc(symbol, unknown)

  end function continuous_unknown

  !=====================================================================!
  ! The region of the continuous manifold, by each of its laws in turn:
  ! a line for each coordinate. Each equation is linear in one
  ! coordinate: where it is zero is a point of the line of that
  ! coordinate, and where it is at most zero is the part of the line on
  ! one side.
  !=====================================================================!

  impure subroutine continuous_bound(this, second_factor, end_law)

    class(continuous_manifold), intent(inout)        :: this
    integer                   , intent(in), optional :: second_factor, end_law
    type(expression)                                 :: formula
    integer                   , allocatable          :: variable(:)
    integer                                          :: item, step, direction, num_coordinates, num_laws, end_item
    real(dp)                                         :: height(3), root
    logical                                          :: upper

    if (allocated(this % axis)) deallocate(this % axis)

    num_coordinates = 0
    end_item        = 0

    if (present(end_law)) end_item = end_law
    if (.not. allocated(this % laws)) return

    allocate(this % axis(0))
    num_laws = size(this % laws % laws)

    ! Each law in order, and the one that gives an end after the others
    laws: do step = 1, num_laws + merge(1, 0, end_item > 0)

       item = merge(step, end_item, step <= num_laws)

       factors: if (present(second_factor)) then
          if (item == second_factor) num_coordinates = size(this % axis)
       end if factors

       select type (equation => this % laws % laws(item) % equation)
       class is (continuous_field)
          formula = equation % formula
       end select

       variable = formula % variables()

       if (size(variable) /= 1) error stop 'continuous_bound: that by an equation of several variables is not written yet'
       if (formula % node(1, variable(1)) /= COORDINATE_NODE) error stop 'continuous_bound: that by an unknown is not written yet'

       ! The line of the coordinate that the law reads
       direction = findloc(this % axis == formula % unknown_name(variable(1)), .true., dim = 1)

       if (direction > 0 .and. direction <= num_coordinates) error stop 'continuous_bound: two factors have no coordinate in common'
       if (direction == 0) call this % add_coordinate(formula % unknown_name(variable(1)), -huge(1.0_dp), huge(1.0_dp), 1)
       if (direction == 0) direction = size(this % axis)

       ! The equation at three points of the line, which tell where it
       ! is zero and whether it is linear
       call formula % evaluate(reshape([0.0_dp, 1.0_dp, 2.0_dp], [3, 1]), height)

       if (height(1) == height(2)) error stop 'continuous_bound: the equation does not change along its coordinate'

       if (abs(height(3) - 2.0_dp * height(2) + height(1)) > 8.0_dp * epsilon(1.0_dp) * maxval(abs(height))) &
            & error stop 'continuous_bound: that by an equation that is not linear is not written yet'

       root  = height(1) / (height(1) - height(2))
       upper = height(2) > height(1)

       associate (line => this % line(direction), inequality => this % laws % laws(item) % inequality)

         ends: if (item == end_item) then

            ! The line ends here by an earlier law already, or by
            ! another one before it is reached, or it is a point
            if (step == end_item .and. root == merge(line % last, line % first, upper)) this % orientation = 0
            if (root < line % first .or. root > line % last) this % orientation = 0
            if (line % first == line % last) this % orientation = 0
            if (this % orientation == 0) return
            if (step == end_item) cycle laws

            if (.not. upper) this % orientation = -this % orientation

            this % orientation = this % orientation * (-1) ** count(this % line(:direction - 1) % first < this % line(:direction - 1) % last)

         end if ends

         if (.not. inequality .and. (root < line % first .or. root > line % last)) &
              & error stop 'continuous_bound: the equation is zero nowhere on the manifold'

         if (.not. inequality .or. .not. upper) line % first = max(line % first, root)
         if (.not. inequality .or. upper)       line % last  = min(line % last, root)
         if (line % first > line % last) error stop 'continuous_bound: no point satisfies the laws'

       end associate

    end do laws

  end subroutine continuous_bound

  !=====================================================================!
  ! The points of the continuous manifold at given coordinates.
  !=====================================================================!

  impure function continuous_parametrization(this, first, second, third, fourth) result(points)

    class(continuous_manifold), intent(in)           :: this
    class(field)              , intent(in)           :: first
    class(field)              , intent(in), optional :: second, third, fourth
    class(manifold)           , allocatable          :: points

    error stop 'continuous_parametrization: its body is not written yet; the interface states only its contract'

  end function continuous_parametrization

  !=====================================================================!
  ! Where the pieces of the continuous manifold end and meet. Its pieces
  ! are bounded by its laws, so the boundary of a cube has six faces,
  ! its wireframe is the twelve edges, and that of the edges the eight
  ! corners.
  !=====================================================================!

  impure function continuous_wireframe(this) result(portion)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: portion

    error stop 'continuous_wireframe: its body is not written yet; the interface states only its contract'

  end function continuous_wireframe

  !=====================================================================!
  ! Which pieces of the continuous manifold meet at which part of its
  ! wireframe.
  !=====================================================================!

  impure function continuous_structure(this) result(structure)

    class(continuous_manifold), intent(in)  :: this
    class(incidence_graph)    , allocatable :: structure

    error stop 'continuous_structure: its body is not written yet; the interface states only its contract'

  end function continuous_structure

  !=====================================================================!
  ! A component of the unit normal of the continuous manifold.
  !=====================================================================!

  impure function continuous_normal(this, coordinate) result(component)

    class(continuous_manifold), intent(in), target :: this
    class(field)              , intent(in)         :: coordinate
    class(field)              , allocatable        :: component

    error stop 'continuous_normal: its body is not written yet; the interface states only its contract'

  end function continuous_normal

  !=====================================================================!
  ! The law that equation is zero on the continuous manifold.
  !=====================================================================!

  impure function continuous_law(this, equation) result(law)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(residual)           , allocatable :: law

    allocate(continuous_residual :: law)
    call law % construct(equation, this)

  end function continuous_law

end module operation_continuous_field
