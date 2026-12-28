!=====================================================================!
! Module for the continuous manifold, its fields and its laws. They
! share one module since the manifold makes its own fields and its own
! laws. Nothing here names a discrete kind, or a family of the basis.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_field

  use iso_fortran_env              , only : dp => real64
  use graph_incidence              , only : incidence_graph
  use operation_field              , only : manifold, field, residual
  use operation_field_functions    , only : integral
  use operation_sparse_matrix      , only : sparse_matrix
  use operation_discrete_field     , only : discrete_manifold, discrete_field
  use operation_lagrangian_assembly, only : lagrangian_assembly
  use operation_expression         , only : expression, NAME_LENGTH, ADDITION => SUM, MULTIPLICATION => PRODUCT, DIVISION => QUOTIENT, &
       & UNKNOWN_NODE => UNKNOWN, COORDINATE_NODE => COORDINATE, STEP => HEAVISIDE

  implicit none

  private
  public :: continuous_manifold, continuous_field, continuous_residual

  !=====================================================================!
  ! Type that models a continuous field: its coefficients in a family,
  ! or the expression that the operators make of other fields.
  !=====================================================================!

  type, extends(field) :: continuous_field

     type(expression)                       :: formula                ! of the coordinates and the unknowns
     type(lagrangian_assembly)              :: assembly               ! its integrals; of the solution, the bases and the terms of the Lagrangian
     integer                  , allocatable :: block(:)               ! of each unknown of the solution: multipliers, states or design
     real(dp)                 , allocatable :: numbers(:)             ! of the unknowns, one unknown after another
     logical                                :: integrated = .false.   ! the numbers are those of a partial, dL/dz

   contains
     procedure :: add            => continuous_add
     procedure :: multiply       => continuous_multiply
     procedure :: add_constant   => continuous_add_constant
     procedure :: multiply_field => continuous_multiply_field
     procedure :: divide_field   => continuous_divide_field
     procedure :: raise          => continuous_raise
     procedure :: transform      => continuous_transform
     procedure :: derivative     => continuous_derivative
     procedure :: partial        => continuous_partial
     procedure :: dot            => continuous_dot
     procedure :: value          => continuous_value
     procedure :: values         => continuous_values
     procedure :: provide_values => continuous_provide_values
     procedure :: restriction    => continuous_restriction
     procedure :: prolongation   => continuous_prolongation
  end type continuous_field

  !=====================================================================!
  ! Type that models a continuous residual: laws whose equations are
  ! continuous fields. All it does is written once, in residual.
  !=====================================================================!

  type, extends(residual) :: continuous_residual
   contains
     procedure :: provide_values => continuous_law_values
  end type continuous_residual

  !=====================================================================!
  ! Type that models the continuous manifold, Omega. Its basis is a
  ! family. Its inner product M is the integral of the product of two
  ! fields.
  !=====================================================================!

  type, extends(manifold) :: continuous_manifold

     type(lagrangian_assembly) :: assembly   ! its coordinates, each with its line

   contains
     procedure :: inner_product         => continuous_inner_product
     procedure :: add_quadrature_points => continuous_add_quadrature_points
     procedure :: integral              => continuous_integral
     procedure :: coordinate            => continuous_coordinate
     procedure :: unknown               => continuous_unknown
     procedure :: normal                => continuous_normal
     procedure :: residual              => continuous_law
     procedure :: inequality            => continuous_inequality
     procedure :: slice                 => continuous_slice
     procedure :: parametrization       => continuous_parametrization
     procedure :: boundary              => continuous_boundary
     procedure :: wireframe             => continuous_wireframe
     procedure :: structure             => continuous_structure
     procedure :: time                  => continuous_time
     procedure :: space                 => continuous_space
     procedure :: design                => continuous_design
     procedure :: sum                   => continuous_sum
     procedure :: negative              => continuous_negative
     procedure :: product               => continuous_product
     procedure :: quotient              => continuous_quotient
  end type continuous_manifold

contains

  !=====================================================================!
  ! Adds another field to this continuous field: the numbers of two
  ! fields of unknowns, or the formulas and the integrals of two
  ! expressions. A discrete field is prolonged first.
  !=====================================================================!

  recursive impure subroutine continuous_add(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other
    integer                                :: item, direction

    select type (other)
    class is (continuous_field)

       if (.not. associated(this % manifold)) this % manifold => other % manifold

       numbers: if (allocated(this % numbers) .and. allocated(other % numbers)) then

          if (size(this % numbers) /= size(other % numbers)) error stop 'continuous_add: the two fields are on two bases'

          this % numbers = this % numbers + other % numbers
          return

       else if (allocated(this % numbers) .or. allocated(other % numbers)) then

          error stop 'continuous_add: the numbers of unknowns and an expression are not added'

       end if numbers

       formulas: if (this % formula % root == 0) then
          this % formula = other % formula
       else if (other % formula % root /= 0) then
          call this % formula % combine(ADDITION, other % formula)
       end if formulas

       integrals: if (.not. allocated(this % assembly % coordinate)) then
          this % assembly = other % assembly
       else if (allocated(other % assembly % term)) then

          axes: do direction = 1, size(other % assembly % coordinate)

             if (any(this % assembly % coordinate == other % assembly % coordinate(direction))) cycle axes

             associate (line => other % assembly % line(direction))
               call this % assembly % add_coordinate(other % assembly % coordinate(direction), line % first, line % last, line % num_cells)
             end associate

          end do axes

          terms: do item = 1, size(other % assembly % term)

             associate (term => other % assembly % term(item), axes_of_other => size(other % assembly % coordinate))
               call this % assembly % add_term(term % integrand, pack(other % assembly % coordinate, term % fixed(:axes_of_other)), &
                    & pack(term % at(:axes_of_other), term % fixed(:axes_of_other)))
             end associate

          end do terms

       end if integrals

    class is (discrete_field)
       call this % add(other % prolongation(this % manifold))
    class default

       error stop 'continuous_add: only a field is added to a continuous one'

    end select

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

    ! A field of numbers has the terms of its Lagrangian besides, which
    ! are not its own
    numbers: if (allocated(this % numbers)) then

       this % numbers = factor * this % numbers
       return

    end if numbers

    if (this % formula % root /= 0) call this % formula % combine(MULTIPLICATION, constant)
    if (.not. allocated(this % assembly % term)) return

    terms: do item = 1, size(this % assembly % term)
       call this % assembly % term(item) % integrand % combine(MULTIPLICATION, constant)
    end do terms

  end subroutine continuous_multiply

  !=====================================================================!
  ! Adds a constant to this continuous field.
  !=====================================================================!

  pure subroutine continuous_add_constant(this, value)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: value
    type(expression)                       :: constant

    if (allocated(this % numbers)) error stop 'continuous_add_constant: a constant is added to an expression'

    call constant % append_number(value)

    formulas: if (this % formula % root == 0) then
       this % formula = constant
    else
       call this % formula % combine(ADDITION, constant)
    end if formulas

  end subroutine continuous_add_constant

  !=====================================================================!
  ! Multiplies this continuous field by other at each point.
  !=====================================================================!

  pure subroutine continuous_multiply_field(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    select type (other)
    class is (continuous_field)

       if (this % formula % root == 0 .or. other % formula % root == 0) &
            & error stop 'continuous_multiply_field: only the product of two formulas is written yet'

       call this % formula % combine(MULTIPLICATION, other % formula)

    class default

       error stop 'continuous_multiply_field: a continuous field is multiplied by one'

    end select

  end subroutine continuous_multiply_field

  !=====================================================================!
  ! Divides this continuous field by other at each point.
  !=====================================================================!

  pure subroutine continuous_divide_field(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    select type (other)
    class is (continuous_field)

       if (this % formula % root == 0 .or. other % formula % root == 0) &
            & error stop 'continuous_divide_field: only the quotient of two formulas is written yet'

       call this % formula % combine(DIVISION, other % formula)

    class default

       error stop 'continuous_divide_field: a continuous field is divided by one'

    end select

  end subroutine continuous_divide_field

  !=====================================================================!
  ! Raises this continuous field to exponent at each point.
  !=====================================================================!

  pure subroutine continuous_raise(this, exponent)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: exponent

    if (this % formula % root == 0) error stop 'continuous_raise: only the power of a formula is written yet'

    call this % formula % raise(exponent)

  end subroutine continuous_raise

  !=====================================================================!
  ! Transforms this continuous field by a function of it at each point.
  ! The slope of a step is not read by a quadrature, so the step of an
  ! unknown, a design among them, is refused.
  !=====================================================================!

  pure subroutine continuous_transform(this, operation, bound)

    class(continuous_field), intent(inout)        :: this
    integer                , intent(in)           :: operation
    real(dp)               , intent(in), optional :: bound
    type(expression)                              :: constant

    if (this % formula % root == 0) error stop 'continuous_transform: only a function of a formula is written yet'

    steps: if (operation == STEP) then
       if (any(this % formula % node(1, this % formula % variables()) /= COORDINATE_NODE)) &
            & error stop 'heaviside: the step of an unknown has no slope that a quadrature reads'
    end if steps

    operands: if (present(bound)) then

       call constant % append_number(bound)
       call this % formula % combine(operation, constant)

    else
       call this % formula % transform(operation)
    end if operands

  end subroutine continuous_transform

  !=====================================================================!
  ! The derivative of a continuous field along a coordinate, or along
  ! several.
  !=====================================================================!

  recursive impure function continuous_derivative(this, first, second, third, fourth) result(derivative)

    class(continuous_field), intent(in)           :: this
    class(field)           , intent(in)           :: first
    class(field)           , intent(in), optional :: second, third, fourth
    class(field)           , allocatable          :: derivative
    type(continuous_field) , allocatable          :: slope

    if (this % formula % root == 0) error stop 'continuous_derivative: only that of a formula is written yet'

    select type (first)
    class is (continuous_field)

       if (first % formula % root == 0) error stop 'continuous_derivative: a derivative is taken along a coordinate'

       associate (node => first % formula % node(:, first % formula % root))

         if (node(1) /= COORDINATE_NODE) error stop 'continuous_derivative: a derivative is taken along a coordinate'

         allocate(slope, source = this)
         call slope % formula % differentiate(first % formula % name(node(2)))

       end associate

    end select

    orders: if (present(second)) then
       allocate(derivative, source = slope % derivative(second, third, fourth))
    else
       call move_alloc(slope, derivative)
    end if orders

  end function continuous_derivative

  !=====================================================================!
  ! The partial derivative of this continuous field in an unknown.
  !=====================================================================!

  impure function continuous_partial(this, solution) result(gradient)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: solution
    class(field)           , allocatable :: gradient

    error stop 'continuous_partial: its body is not written yet; the interface states only its contract'

  end function continuous_partial

  !=====================================================================!
  ! The dot product of this continuous field with other at each point.
  ! Each has one component, so it is their product.
  !=====================================================================!

  impure function continuous_dot(this, other) result(product)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: other
    class(field)           , allocatable :: product

    allocate(product, source = this)
    call product % multiply_field(other)

  end function continuous_dot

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

       field_kind: if (allocated(this % assembly % term)) then

          if (this % formula % root /= 0) error stop 'continuous_value: that of an integral and a formula together is not written yet'

          ! The terms of this field, on the bases of the solution
          evaluated % assembly = solution % assembly

          if (allocated(evaluated % assembly % term)) deallocate(evaluated % assembly % term)

          call evaluated % add(this)
          call evaluated % assembly % evaluate(solution % numbers, number)
          evaluated % numbers = [number]

       else

          if (this % formula % node(1, this % formula % root) /= UNKNOWN_NODE) &
               & error stop 'continuous_value: that of a formula is not written yet; an unknown and an integral have one'

          range               = solution % assembly % numbers(this % formula % unknown_name(this % formula % root))
          evaluated % numbers = solution % numbers(range(1):range(2))

       end if field_kind

    class default

       error stop 'continuous_value: the values of a continuous field are those of a continuous one'

    end select

    call move_alloc(evaluated, value)

  end function continuous_value

  !=====================================================================!
  ! The numbers of this continuous field.
  !=====================================================================!

  pure function continuous_values(this) result(values)

    class(continuous_field), intent(in)  :: this
    real(dp)               , allocatable :: values(:)

    if (.not. allocated(this % numbers)) error stop 'continuous_values: an expression has values once its unknowns have'

    values = this % numbers

  end function continuous_values

  !=====================================================================!
  ! Gives the unknowns of the solution the numbers that they have in
  ! this field. They are matched by name, on the same basis. On points,
  ! add restricts this field first.
  !=====================================================================!

  impure subroutine continuous_provide_values(this, solution)

    class(continuous_field), intent(in)    :: this
    class(field)           , intent(inout) :: solution
    integer                                :: item, place, range(2), solution_range(2)

    select type (solution)
    class is (continuous_field)

       unknowns: do item = 1, size(this % assembly % unknown)

          place = findloc(solution % assembly % unknown % name == this % assembly % unknown(item) % name, .true., dim = 1)

          if (place == 0) cycle unknowns

          associate (own => this % assembly % unknown(item), other => solution % assembly % unknown(place))

            if (any(own % argument .neqv. other % argument) .or. any(own % argument .and. (own % basis % num_cells /= other % basis % num_cells &
                 & .or. own % basis % degree /= other % basis % degree .or. own % basis % continuity /= other % basis % continuity))) &
                 & error stop 'continuous_provide_values: a solution on another basis is not written yet'

            range          = this % assembly % numbers(own % name)
            solution_range = solution % assembly % numbers(other % name)

          end associate

          solution % numbers(solution_range(1):solution_range(2)) = this % numbers(range(1):range(2))

       end do unknowns

    class default

       call solution % multiply(0.0_dp)
       call solution % add(this)

    end select

  end subroutine continuous_provide_values

  !=====================================================================!
  ! Gives the unknowns of the solution the values where these laws
  ! hold: where the integral of half the squares of the equations is
  ! least. It is quadratic, so one step of Newton's method gives them.
  ! An unknown that no law reads keeps its own.
  !=====================================================================!

  impure subroutine continuous_law_values(this, solution)

    class(continuous_residual), intent(in)    :: this
    class(field)              , intent(inout) :: solution
    type(continuous_field)                    :: squares
    type(sparse_matrix)                       :: matrix
    real(dp)                  , allocatable   :: partial(:)
    real(dp)                                  :: total
    integer                                   :: item
    logical                                   :: singular

    select type (solution)
    class is (continuous_field)

       squares % manifold => solution % manifold
       squares % assembly = solution % assembly

       if (allocated(squares % assembly % term)) deallocate(squares % assembly % term)

       laws: do item = 1, size(this % laws)

          if (this % laws(item) % inequality) error stop 'continuous_law_values: an inequality gives no value'

          call squares % add(integral(this % laws(item) % equation ** 2 / 2.0_dp, this % laws(item) % slice))

       end do laws

       allocate(partial(size(solution % numbers)))
       call squares % assembly % evaluate(solution % numbers, total, partial, matrix)

       unread_unknowns: do item = 1, size(partial)
          if (all(matrix % row(:matrix % num_entries) /= item)) call matrix % add([item], [item], reshape([1.0_dp], [1, 1]))
       end do unread_unknowns

       call matrix % complete()
       call matrix % factor(singular)

       if (singular) error stop 'continuous_law_values: the laws do not determine every unknown that they read'

       solution % numbers = solution % numbers - matrix % solve(partial)

    class default

       error stop 'continuous_law_values: that on points is not written yet'

    end select

  end subroutine continuous_law_values

  !=====================================================================!
  ! Restricts this continuous field onto omega: the value of each
  ! unknown at its own points of omega. A function of the polynomial
  ! family is one at its own point, so on its own points the values are
  ! the numbers. On a smoother basis the numbers of a point are the
  ! value there and its derivatives.
  !=====================================================================!

  impure function continuous_restriction(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped
    type(discrete_field)   , allocatable        :: nodal_field

    if (.not. allocated(this % numbers)) error stop 'continuous_restriction: that of an expression is not written yet'

    select type (omega)
    class is (discrete_manifold)

       if (omega % family % number_of_basis_functions() /= this % manifold % basis % number_of_basis_functions()) &
            & error stop 'continuous_restriction: that onto the points of another basis is not written yet'

       allocate(nodal_field)
       nodal_field % manifold => omega

       allocate(nodal_field % origin, source = this)
       nodal_field % numbers = this % numbers

    class default

       error stop 'continuous_restriction: that onto a continuous manifold is not written yet'

    end select

    call move_alloc(nodal_field, mapped)

  end function continuous_restriction

  !=====================================================================!
  ! Prolongs this continuous field onto omega.
  !=====================================================================!

  impure function continuous_prolongation(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped

    error stop 'continuous_prolongation: its body is not written yet; the interface states only its contract'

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
    type(continuous_field)                  :: total, square
    type(expression)                        :: half
    real(dp)                  , allocatable :: partial(:)
    real(dp)                                :: before
    integer                                 :: item, num_axes

    product = 0.0_dp

    select type (left)
    class is (continuous_field)

       select type (right)
       class is (continuous_field)

          kinds: if (left % integrated .or. right % integrated) then
             product = dot_product(left % numbers, right % numbers)
          else if (left % formula % root /= 0 .and. right % formula % root /= 0) then

             call total % add(this % integral(left * right))
             allocate(total % numbers(0))
             call total % assembly % evaluate(total % numbers, product)

             refinements: do

                before                        = product
                total % assembly % num_points = 2 * total % assembly % num_points
                call total % assembly % evaluate(total % numbers, product)

                if (abs(product - before) <= 16.0_dp * epsilon(1.0_dp) * abs(product)) exit refinements
                if (total % assembly % num_points > 64) error stop 'continuous_inner_product: the quadrature does not settle'

             end do refinements

          else if (allocated(left % numbers) .and. allocated(right % numbers)) then

             ! The integral of left * right is the partial, along right,
             ! of the integral of left ** 2 / 2
             total % assembly = left % assembly

             if (allocated(total % assembly % term)) deallocate(total % assembly % term)

             portion % assembly = total % assembly
             num_axes           = size(total % assembly % coordinate)
             call half % append_number(0.5_dp)

             unknowns: do item = 1, size(total % assembly % unknown)

                associate (unknown => left % assembly % unknown(item))

                  ! The portion where the coordinates that are not
                  ! arguments of the unknown are at their first points
                  portion % assembly % line = left % assembly % line

                  where (.not. unknown % argument(:num_axes)) portion % assembly % line(:num_axes) % last = portion % assembly % line(:num_axes) % first

                  square % formula = expression()
                  call square % formula % append_leaf(UNKNOWN_NODE, unknown % name)
                  call square % formula % raise(2.0_dp)
                  call square % formula % combine(MULTIPLICATION, half)
                  call total % add(portion % integral(square))

                end associate

             end do unknowns

             allocate(partial(total % assembly % num_numbers))
             call total % assembly % evaluate(left % numbers, product, partial)
             product = dot_product(partial, right % numbers)

          else

             error stop 'continuous_inner_product: that of a formula and the numbers of unknowns is not written yet'

          end if kinds

       end select

    end select

  end function continuous_inner_product

  !=====================================================================!
  ! Adds quadrature points to the continuous inner product.
  !=====================================================================!

  pure subroutine continuous_add_quadrature_points(this)

    class(continuous_manifold), intent(inout) :: this

    error stop 'continuous_add_quadrature_points: its body is not written yet; the interface states only its contract'

  end subroutine continuous_add_quadrature_points

  !=====================================================================!
  ! The integral of integrand over the continuous manifold. It keeps the
  ! integrand and the lines that it is integrated on.
  !=====================================================================!

  impure function continuous_integral(this, integrand) result(total)

    class(continuous_manifold), intent(in), target :: this
    class(field)              , intent(in)         :: integrand
    class(field)              , allocatable        :: total
    type(continuous_field)    , allocatable        :: functional

    allocate(functional)
    functional % manifold => this
    functional % assembly = this % assembly

    if (.not. allocated(functional % assembly % coordinate)) allocate(functional % assembly % coordinate(0))

    select type (integrand)
    class is (continuous_field)

       if (integrand % formula % root == 0) error stop 'integral: only that of a formula is written yet'

       associate (first => this % assembly % line(:size(functional % assembly % coordinate)) % first, &
            &     last  => this % assembly % line(:size(functional % assembly % coordinate)) % last)
         call functional % assembly % add_term(integrand % formula, pack(functional % assembly % coordinate, first == last), pack(first, first == last))
       end associate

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

    arguments = ''

    coordinates: if (allocated(this % assembly % coordinate)) then

       axes: do direction = 1, size(this % assembly % coordinate)

          associate (line => this % assembly % line(direction))

            if (line % first == line % last) cycle axes

            if (max(-line % first, line % last) == huge(1.0_dp)) &
                 & error stop 'continuous_unknown: a coordinate does not end; slice the manifold by its two ends'

          end associate

          arguments = trim(arguments) // ',' // trim(this % assembly % coordinate(direction))

       end do axes

    end if coordinates

    allocate(symbol)
    symbol % manifold => this
    call symbol % formula % append_leaf(UNKNOWN_NODE, name // '(' // trim(arguments(2:)) // ')')
    call move_alloc(symbol, unknown)

  end function continuous_unknown

  !=====================================================================!
  ! The factor time of the continuous manifold: the instants.
  !=====================================================================!

  impure function continuous_time(this) result(factor)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: factor

    error stop 'continuous_time: its body is not written yet; the interface states only its contract'

  end function continuous_time

  !=====================================================================!
  ! The factor space of the continuous manifold: the places.
  !=====================================================================!

  impure function continuous_space(this) result(factor)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: factor

    error stop 'continuous_space: its body is not written yet; the interface states only its contract'

  end function continuous_space

  !=====================================================================!
  ! The factor design of the continuous manifold: the values of the
  ! design variables.
  !=====================================================================!

  impure function continuous_design(this) result(factor)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: factor

    error stop 'continuous_design: its body is not written yet; the interface states only its contract'

  end function continuous_design

  !=====================================================================!
  ! The slice of the continuous manifold by an equation, or by each law
  ! of a residual in turn. Each equation is linear in one coordinate:
  ! where it is zero is a point of the line of that coordinate, and
  ! where it is at most zero is the part of the line on one side.
  !=====================================================================!

  impure function continuous_slice(this, equation) result(slice)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(manifold)           , allocatable :: slice
    type(continuous_manifold) , allocatable :: portion
    type(expression)                        :: formula
    integer                   , allocatable :: variable(:)
    real(dp)                                :: height(3), root
    integer                                 :: item, num_laws, direction
    logical                                 :: inequality

    allocate(portion, source = this)

    if (allocated(portion % equation)) deallocate(portion % equation)

    num_laws = 1

    select type (equation)
    class is (residual)
       num_laws = size(equation % laws)
    class default
       allocate(portion % equation, source = equation)
    end select

    laws: do item = 1, num_laws

       inequality = .false.

       select type (equation)
       class is (residual)

          inequality = equation % laws(item) % inequality

          select type (left => equation % laws(item) % equation)
          class is (continuous_field)
             formula = left % formula
          end select

       class is (continuous_field)
          formula = equation % formula
       end select

       variable = formula % variables()

       if (size(variable) /= 1) error stop 'continuous_slice: that by an equation of several variables is not written yet'
       if (formula % node(1, variable(1)) /= COORDINATE_NODE) error stop 'continuous_slice: that by an unknown is not written yet'

       call formula % evaluate(reshape([0.0_dp, 1.0_dp, 2.0_dp], [3, 1]), height)

       if (height(1) == height(2)) error stop 'continuous_slice: the equation does not change along its coordinate'

       if (abs(height(3) - 2.0_dp * height(2) + height(1)) > 8.0_dp * epsilon(1.0_dp) * maxval(abs(height))) &
            & error stop 'continuous_slice: that by an equation that is not linear is not written yet'

       root      = height(1) / (height(1) - height(2))
       direction = 0

       if (allocated(portion % assembly % coordinate)) &
            & direction = findloc(portion % assembly % coordinate == formula % unknown_name(variable(1)), .true., dim = 1)

       line_entry: if (direction == 0) then

          call portion % assembly % add_coordinate(formula % unknown_name(variable(1)), -huge(1.0_dp), huge(1.0_dp), 1)
          direction = size(portion % assembly % coordinate)

       end if line_entry

       associate (line => portion % assembly % line(direction))

         if (.not. inequality .and. (root < line % first .or. root > line % last)) &
              & error stop 'continuous_slice: the equation is zero nowhere on the manifold'

         if (.not. inequality .or. height(2) < height(1)) line % first = max(line % first, root)
         if (.not. inequality .or. height(2) > height(1)) line % last  = min(line % last, root)
         if (line % first > line % last) error stop 'continuous_slice: no point satisfies the laws'

       end associate

    end do laws

    call move_alloc(portion, slice)

  end function continuous_slice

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
  ! Where the continuous manifold ends: the sum, over its inequalities,
  ! of the points where each is zero.
  !=====================================================================!

  impure function continuous_boundary(this) result(portion)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: portion

    error stop 'continuous_boundary: its body is not written yet; the interface states only its contract'

  end function continuous_boundary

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
    allocate(law % laws(1))
    allocate(law % laws(1) % equation, source = equation)
    allocate(law % laws(1) % slice, source = this)

  end function continuous_law

  !=====================================================================!
  ! The law that equation is at most zero on the continuous manifold.
  !=====================================================================!

  impure function continuous_inequality(this, equation) result(law)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(residual)           , allocatable :: law

    allocate(law, source = this % residual(equation))
    law % laws(1) % inequality = .true.

  end function continuous_inequality

  !=====================================================================!
  ! Two continuous manifolds joined along the points they share. A part
  ! that both have in opposite orientations cancels.
  !=====================================================================!

  impure function continuous_sum(this, other) result(made)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , intent(in)  :: other
    class(manifold)           , allocatable :: made

    error stop 'continuous_sum: its body is not written yet; the interface states only its contract'

  end function continuous_sum

  !=====================================================================!
  ! The continuous manifold with the opposite orientation.
  !=====================================================================!

  impure function continuous_negative(this) result(negative)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: negative

    error stop 'continuous_negative: its body is not written yet; the interface states only its contract'

  end function continuous_negative

  !=====================================================================!
  ! The product of two continuous manifolds, in this order.
  !=====================================================================!

  impure function continuous_product(this, other) result(made)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , intent(in)  :: other
    class(manifold)           , allocatable :: made

    error stop 'continuous_product: its body is not written yet; the interface states only its contract'

  end function continuous_product

  !=====================================================================!
  ! The factor of the continuous manifold that is left without other.
  !=====================================================================!

  impure function continuous_quotient(this, other) result(made)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , intent(in)  :: other
    class(manifold)           , allocatable :: made

    error stop 'continuous_quotient: its body is not written yet; the interface states only its contract'

  end function continuous_quotient

end module operation_continuous_field
