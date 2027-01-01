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
  use operation_field     , only : manifold, field, residual, ADDITION => SUM, MULTIPLICATION => PRODUCT, STEP => HEAVISIDE
  use operation_polynomial, only : polynomial, quadrature
  use operation_sparse    , only : sparse
  use operation_expression, only : expression, NAME_LENGTH, FIELD_NODE => FIELD, COORDINATE_NODE => COORDINATE

  implicit none

  private
  public :: continuous_manifold, continuous_field, continuous_residual

  !=====================================================================!
  ! Type that models the continuous manifold, Omega. Its basis is a
  ! family. Its inner product M is the integral of the product of two
  ! fields.
  !=====================================================================!

  type, extends(manifold) :: continuous_manifold

     character(len=NAME_LENGTH), allocatable :: axis(:)     ! the names of its coordinates
     type(polynomial)          , allocatable :: line(:)     ! its cells along each coordinate, or one point; no cells where its basis gives them
     character(len=NAME_LENGTH), allocatable :: placed(:)   ! the coordinates that are given by a parametrization
     type(expression)          , allocatable :: place(:)    ! the formula of each, of the parameters, which are axes

   contains
     procedure :: add_coordinate  => continuous_add_coordinate   ! its name, its line, and the family on it
     procedure :: cells           => continuous_cells            ! along a coordinate: those of its line, or of the basis
     procedure :: inner_product   => continuous_inner_product
     procedure :: integral        => continuous_integral
     procedure :: coordinate      => continuous_coordinate
     procedure :: field           => continuous_manifold_field
     procedure :: normal          => continuous_normal
     procedure :: residual        => continuous_law
     procedure :: bound           => continuous_bound
     procedure :: parametrization => continuous_parametrization
     procedure :: wireframe       => continuous_wireframe
     procedure :: structure       => continuous_structure
  end type continuous_manifold

  !=====================================================================!
  ! Type that models a continuous field: the formula that the operators
  ! make of coordinates and fields; or an integral, which has a
  ! formula on each of its portions; or a solution, which has the
  ! numbers of several fields, each the formula of one portion, whose
  ! lines are the bases of that field.
  !=====================================================================!

  type, extends(field) :: continuous_field

     type(expression)                       :: formula                ! of the coordinates and the fields
     type(expression)         , allocatable :: integrand(:)           ! of an integral or a solution: the formula on each portion
     type(continuous_manifold), allocatable :: portion(:)             ! of each integrand: its coordinates, and the line of each
     integer                                :: num_points = 2         ! of the quadrature, along a cell
     logical                                :: integrated = .false.   ! the numbers are those of a partial, dL/dz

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
     procedure :: names          => continuous_names          ! of the fields of a solution, with their arguments, as u(t,x)
     procedure :: number_range   => continuous_number_range   ! the first and the last number of a field of a solution
  end type continuous_field

  !=====================================================================!
  ! Type that models a continuous residual: laws whose equations are
  ! continuous fields. All it does is written once, in residual.
  !=====================================================================!

  type, extends(residual) :: continuous_residual
   contains
     procedure :: provide_values => continuous_law_values
     procedure :: structure      => continuous_law_structure   ! which law fixes and which reads each field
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
     ! Interface for the integral of integrand over the continuous
     ! manifold; its body is in operation_continuous_integral, since
     ! it reads a Lagrangian.
     !----------------------------------------------------------------!

     recursive module impure function continuous_integral(this, integrand) result(total)
       class(continuous_manifold), intent(in), target :: this
       class(field)              , intent(in)         :: integrand
       class(field)              , allocatable        :: total
     end function continuous_integral

     !----------------------------------------------------------------!
     ! Interface for the structure of the pieces of the continuous
     ! manifold; its body is in operation_law_structure, since it makes
     ! a structure.
     !----------------------------------------------------------------!

     module impure function continuous_structure(this) result(graph)
       class(continuous_manifold), intent(in)  :: this
       class(incidence_graph)    , allocatable :: graph
     end function continuous_structure

     !----------------------------------------------------------------!
     ! Interface for the structure of these laws and the fields of the
     ! given names, those of the multipliers first; its body is in
     ! operation_law_structure.
     !----------------------------------------------------------------!

     module impure function continuous_law_structure(this, names) result(graph)
       class(continuous_residual), intent(in), target :: this
       character(len=*)          , intent(in)         :: names(:)
       class(incidence_graph)    , allocatable        :: graph
     end function continuous_law_structure

     !----------------------------------------------------------------!
     ! Interface for the values of the fields where these laws hold;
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
  ! The names of the fields of a solution, in the order of their
  ! numbers.
  !=====================================================================!

  pure function continuous_names(this) result(names)

    class(continuous_field)   , intent(in)  :: this
    character(len=NAME_LENGTH), allocatable :: names(:)
    integer                                 :: item

    allocate(names(size(this % integrand)))

    fields: do item = 1, size(names)
       names(item) = this % integrand(item) % leaf_name(this % integrand(item) % root)
    end do fields

  end function continuous_names

  !=====================================================================!
  ! The first and the last number of a field of the solution. Each
  ! field has as many as the functions of its bases, counted here.
  !=====================================================================!

  pure function continuous_number_range(this, item) result(range)

    class(continuous_field), intent(in) :: this
    integer                , intent(in) :: item
    integer                             :: range(2)
    integer                             :: member, direction, num_functions

    range = 0

    members: do member = 1, item

       num_functions = 1

       axes: do direction = 1, size(this % portion(member) % axis)
          num_functions = num_functions * int(this % portion(member) % line(direction) % number_of_basis_functions())
       end do axes

       range = [range(2) + 1, range(2) + num_functions]

    end do members

  end function continuous_number_range

  !=====================================================================!
  ! Adds a coordinate: the line from first to last, in the equal cells
  ! of a family.
  !=====================================================================!

  pure subroutine continuous_add_coordinate(this, name, first, last, family)

    class(continuous_manifold), intent(inout) :: this
    character(len=*)          , intent(in)    :: name
    real(dp)                  , intent(in)    :: first, last
    type(polynomial)          , intent(in)    :: family
    type(polynomial)                          :: line
    character(len=NAME_LENGTH)                :: added

    added        = name
    line         = family
    line % first = first
    line % last  = last

    if (.not. allocated(this % axis)) allocate(this % axis(0), this % line(0))

    this % axis = [this % axis, added]
    this % line = [this % line, line]

  end subroutine continuous_add_coordinate

  !=====================================================================!
  ! Adds another field to this continuous field: the numbers of two
  ! solutions, or the formulas and the integrals of two
  ! expressions. A discrete field is prolonged first.
  !=====================================================================!

  recursive impure subroutine continuous_add(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other
    integer                                :: item

    select type (other)
    class is (continuous_field)

       if (.not. associated(this % manifold)) this % manifold => other % manifold

       numbers: if (allocated(this % numbers) .or. allocated(other % numbers)) then

          ! A solution of zeros takes the basis of the solution that is
          ! added to it: the lines of each field, and the quadrature
          resized: if (allocated(this % numbers) .and. allocated(other % numbers) .and. allocated(this % portion) .and. allocated(other % portion)) then

             if (size(this % numbers) == size(other % numbers)) exit resized
             if (any(this % numbers /= 0.0_dp) .or. size(this % portion) /= size(other % portion)) error stop 'continuous_add: two solutions on two bases are not added'

             lines: do item = 1, size(other % portion)
                this % portion(item) % line = other % portion(item) % line
             end do lines

             this % num_points = other % num_points
             this % numbers    = 0.0_dp * other % numbers

          end if resized

          call this % combine_numbers(1.0_dp, other)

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

         integrands(item)             = total % integrand(item)
         portions(item) % axis        = total % portion(item) % axis
         portions(item) % line        = total % portion(item) % line
         portions(item) % orientation = total % portion(item) % orientation

      end do present_portions

      added_portions: do item = 1, size(added % integrand)

         integrands(num_present + item)      = added % integrand(item)
         portions(num_present + item) % axis = added % portion(item) % axis
         portions(num_present + item) % line = added % portion(item) % line
         portions(num_present + item) % orientation = added % portion(item) % orientation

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

       call this % combine_numbers(factor)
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
  ! field is refused.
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
            & error stop 'heaviside: the step of a field has no slope that a quadrature reads'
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
  ! The derivative of a continuous field along a coordinate, or along a
  ! function of one coordinate, by the rule of the chain.
  !=====================================================================!

  impure function continuous_slope(this, coordinate) result(slope)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: coordinate
    class(field)           , allocatable :: slope
    type(continuous_field) , allocatable :: differentiated, stretch
    integer                , allocatable :: variable(:)

    if (this % formula % root == 0) error stop 'continuous_slope: only that of a formula is written yet'

    select type (coordinate)
    class is (continuous_field)

       if (coordinate % formula % root == 0) error stop 'continuous_slope: a derivative is taken along a coordinate'

       variable = coordinate % formula % variables()

       if (size(variable) /= 1) error stop 'continuous_slope: a derivative is taken along a function of one coordinate'
       if (coordinate % formula % node(1, variable(1)) /= COORDINATE_NODE) error stop 'continuous_slope: a derivative is taken along a coordinate'

       allocate(differentiated, source = this)
       call differentiated % formula % differentiate(coordinate % formula % leaf_name(variable(1)))

       chain: if (coordinate % formula % root /= variable(1)) then

          allocate(stretch, source = coordinate)
          call stretch % formula % differentiate(coordinate % formula % leaf_name(variable(1)))
          call differentiated % divide_field(stretch)

       end if chain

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
  ! The partial derivative of this continuous field in a field u that
  ! it reads. It is a density, to be integrated, so a derivative of u
  ! is moved by parts from its variation onto the partial in it:
  !
  !      dl/du - (dl/du_t)_t + (dl/du_tt)_tt - ....
  !
  ! It is the law of u inside the manifold. The terms that
  ! this leaves on the boundary are not in it.
  !
  ! The partial of an integral at a solution is that in each number of
  ! the solution.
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
    real(dp)                                :: value

    integrals: if (allocated(this % integrand)) then

       select type (solution)
       class is (continuous_field)

          if (.not. allocated(solution % numbers)) error stop 'continuous_partial: that of an integral is taken at a solution'

          allocate(partial, source = solution)
          call this % evaluate(solution, value, partial % numbers)
          partial % integrated = .true.

       end select

       call move_alloc(partial, gradient)
       return

    end if integrals

    allocate(partial, source = this)
    call partial % formula % transform(MULTIPLICATION, number = 0.0_dp)

    select type (solution)
    class is (continuous_field)

       if (solution % formula % root == 0) error stop 'continuous_partial: that at the values of a solution is not written yet'
       if (solution % formula % node(1, solution % formula % root) /= FIELD_NODE) error stop 'continuous_partial: a partial is taken in one field'

       name     = solution % formula % leaf_name(solution % formula % root)
       variable = this % formula % variables()

       ! The names of the coordinates are among those of the formula
       coordinate = this % formula % name

       variables: do place = 1, size(variable)

          if (this % formula % leaf_name(variable(place)) /= name) cycle variables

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

       error stop 'continuous_partial: a partial is taken in a continuous field'

    end select

    call move_alloc(partial, gradient)

  end function continuous_partial

  !=====================================================================!
  ! This continuous field, where its fields have the values of the
  ! solution: the numbers of a field, or the number of an integral.
  !=====================================================================!

  impure function continuous_value(this, solution) result(value)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: solution
    class(field)           , allocatable :: value
    type(continuous_field) , allocatable :: evaluated
    real(dp)                             :: number
    integer                              :: range(2), item

    allocate(evaluated)
    evaluated % manifold => this % manifold

    select type (solution)
    class is (continuous_field)

       field_kind: if (allocated(this % integrand)) then

          if (this % formula % root /= 0) error stop 'continuous_value: that of an integral and a formula together is not written yet'

          call this % evaluate(solution, number)
          evaluated % numbers = [number]

       else

          if (this % formula % node(1, this % formula % root) /= FIELD_NODE) &
               & error stop 'continuous_value: that of a formula is not written yet; a field and an integral have one'

          item = findloc(solution % names() == this % formula % leaf_name(this % formula % root), .true., dim = 1)

          if (item == 0) error stop 'continuous_value: the solution does not have this field'

          range               = solution % number_range(item)
          evaluated % numbers = solution % numbers(range(1):range(2))

       end if field_kind

    class default

       error stop 'continuous_value: the values of a continuous field are those of a continuous one'

    end select

    call move_alloc(evaluated, value)

  end function continuous_value

  !=====================================================================!
  ! Gives the fields of the solution the numbers that they have in
  ! this field. They are matched by name. On the same basis the numbers
  ! are the same. On an enriched one, whose cells are in those of this
  ! field and whose degree is no lower, they are the numbers that have
  ! the same values, along each coordinate in turn, cell after cell. On
  ! points, add restricts this field first.
  !=====================================================================!

  impure subroutine continuous_provide_values(this, solution)

    class(continuous_field)   , intent(in)    :: this
    class(field)              , intent(inout) :: solution
    character(len=NAME_LENGTH), allocatable   :: names(:)
    type(polynomial)                          :: coarse, fine
    type(sparse)                              :: values
    real(dp)                  , allocatable   :: station(:), place(:), weight(:), transfer(:,:)
    real(dp)                  , allocatable   :: field_numbers(:), given_numbers(:,:,:), finer_numbers(:,:,:)
    integer                                   :: item, member, direction, point, cell, parent, function, stride, range(2), solution_range(2)
    logical                                   :: singular

    select type (solution)
    class is (continuous_field)

       names = this % names()

       fields: do item = 1, size(names)

          member = findloc(solution % names() == names(item), .true., dim = 1)

          if (member == 0) cycle fields

          range          = this % number_range(item)
          solution_range = solution % number_range(member)
          field_numbers  = this % numbers(range(1):range(2))
          stride         = 1

          axes: do direction = 1, size(this % portion(item) % axis)

             coarse = this % portion(item) % line(direction)
             fine   = solution % portion(member) % line(direction)

             if (coarse % continuity /= fine % continuity .or. coarse % degree > fine % degree) &
                  & error stop 'continuous_provide_values: only a solution of the same continuity and a degree no lower is written yet'

             other_basis: if (coarse % degree < fine % degree .or. .not. coarse % has_cells_of(fine)) then

                station = [(0.0_dp, point = 0, fine % degree)]
                weight  = station
                call quadrature(station, weight)

                given_numbers = reshape(field_numbers, [stride, int(coarse % number_of_basis_functions()), &
                     &                                 size(field_numbers) / stride / int(coarse % number_of_basis_functions())])

                if (allocated(finer_numbers)) deallocate(finer_numbers)

                allocate(finer_numbers(stride, fine % number_of_basis_functions(), size(given_numbers, 3)))

                cells: do cell = 1, fine % num_cells

                   ! The cell of this field that the cell is in
                   place  = fine % point(cell, station)
                   parent = coarse % cell(fine % point(cell, 0.0_dp))

                   if (coarse % cell(place(1)) /= parent .or. coarse % cell(place(size(place))) /= parent) &
                        & error stop 'continuous_provide_values: a cell of the solution is in two of the field'

                   transfer = fine % derivative(cell, place, 0)

                   call values % reserve(size(place, kind = int64), size(place, kind = int64), size(transfer, kind = int64))

                   value_columns: do function = 1, size(transfer, 2)
                      value_rows: do point = 1, size(transfer, 1)
                         call values % add(int(point, int64), int(function, int64), transfer(point, function))
                      end do value_rows
                   end do value_columns

                   call values % complete()
                   call values % factor(singular)

                   if (singular) error stop 'continuous_provide_values: the points do not tell the functions of a cell apart'

                   transfer = coarse % derivative(parent, place, 0)

                   functions: do function = 1, size(transfer, 2)
                      transfer(:, function) = values % solve(transfer(:, function))
                   end do functions

                   other_axes: do point = 1, size(given_numbers, 3)
                      finer_numbers(:, fine % first_function(cell):fine % first_function(cell) + fine % degree, point) = &
                           & matmul(given_numbers(:, coarse % first_function(parent):coarse % first_function(parent) + coarse % degree, point), &
                           &        transpose(transfer))
                   end do other_axes
                end do cells

                field_numbers = reshape(finer_numbers, [size(finer_numbers)])

             end if other_basis

             stride = stride * int(fine % number_of_basis_functions())

          end do axes

          solution % numbers(solution_range(1):solution_range(2)) = field_numbers

       end do fields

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
  ! product of the two fields. That of two solutions is taken
  ! field after field, each over its own coordinates, and summed. A
  ! partial, dL/dz, is integrated already, number by number, so its
  ! product with a field is the sum of the products of their numbers.
  !
  ! The points of the quadrature are doubled until the integral of two
  ! formulas does not change. The change is measured by the integral, or
  ! by the product of the lengths of the two where this is larger, since
  ! the integral can be near zero.
  !=====================================================================!

  impure function continuous_inner_product(this, left, right) result(product)

    class(continuous_manifold), intent(in)          :: this
    class(field)              , intent(in)          :: left, right
    real(dp)                                        :: product
    class(manifold)           , allocatable, target :: positive
    class(manifold)           , pointer             :: portion
    type(continuous_field)                          :: total, left_square, right_square, integrand, solution
    type(expression)                                :: half
    real(dp)                  , allocatable         :: partial(:)
    real(dp)                                        :: before, square(2)
    integer                                         :: item

    product = 0.0_dp

    select type (left)
    class is (continuous_field)

       select type (right)
       class is (continuous_field)

          kinds: if (left % integrated .or. right % integrated) then
             product = dot_product(left % numbers, right % numbers)
          else if (left % formula % root /= 0 .and. right % formula % root /= 0) then

             ! A formula of coordinates alone, read at a solution that
             ! has no fields
             call total % add(this % integral(left * right))

             ! The lengths are those on every portion in the positive
             ! orientation, or two portions could cancel them
             allocate(positive, source = this)
             portion => positive

             portions: do

                portion % orientation = abs(portion % orientation)

                if (.not. allocated(portion % joined)) exit portions

                portion => portion % joined

             end do portions

             call left_square % add(positive % integral(left ** 2))
             call right_square % add(positive % integral(right ** 2))
             allocate(solution % integrand(0), solution % portion(0), solution % numbers(0))
             call total % evaluate(solution, product)

             refinements: do

                before                = product
                solution % num_points = 2 * solution % num_points
                call total % evaluate(solution, product)
                call left_square % evaluate(solution, square(1))
                call right_square % evaluate(solution, square(2))

                if (abs(product - before) <= 16.0_dp * epsilon(1.0_dp) * max(abs(product), sqrt(abs(square(1) * square(2))))) exit refinements
                if (solution % num_points > 64) error stop 'continuous_inner_product: the quadrature does not settle'

             end do refinements

          else if (allocated(left % numbers) .and. allocated(right % numbers)) then

             if (allocated(this % joined) .or. this % orientation /= 1) error stop 'continuous_inner_product: that of two solutions on a sum is not written yet'

             given_places: if (allocated(this % placed)) then
                if (size(this % placed) > 0) error stop 'continuous_inner_product: that of two solutions on a parametrization is not written yet'
             end if given_places

             ! The integral of left * right is the partial, along right,
             ! of the integral of left ** 2 / 2
             call half % append_number(0.5_dp)

             fields: do item = 1, size(left % integrand)

                integrand % formula = left % integrand(item)
                call integrand % formula % raise(2.0_dp)
                call integrand % formula % combine(MULTIPLICATION, half)
                call total % add(left % portion(item) % integral(integrand))

             end do fields

             allocate(partial(size(left % numbers)))
             call total % evaluate(left, product, partial)
             product = dot_product(partial, right % numbers)

          else

             error stop 'continuous_inner_product: that of a formula and the numbers of fields is not written yet'

          end if kinds

       end select

    end select

  end function continuous_inner_product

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
  ! A field of the continuous manifold, by its name. Its arguments
  ! are the coordinates that the laws of the manifold bound, so one on a
  ! point, or on a manifold without coordinates, is a number. Blanks at
  ! the end of a name are no part of it.
  !=====================================================================!

  impure function continuous_manifold_field(this, name, num_components) result(quantity)

    class(continuous_manifold), intent(in), target   :: this
    character(len=*)          , intent(in)           :: name
    integer                   , intent(in), optional :: num_components
    class(field)              , allocatable          :: quantity
    type(continuous_field)    , allocatable          :: symbol
    character(len=:)          , allocatable          :: arguments
    integer                                          :: direction

    components: if (present(num_components)) then
       if (num_components /= 1) error stop 'continuous_manifold_field: one of several components is not written yet'
    end if components

    if (allocated(this % joined)) error stop 'continuous_manifold_field: that of a sum is not written yet'

    arguments = ''

    coordinates: if (allocated(this % axis)) then

       axes: do direction = 1, size(this % axis)

          associate (line => this % line(direction))

            if (line % first == line % last) cycle axes

            if (max(-line % first, line % last) == huge(1.0_dp)) &
                 & error stop 'continuous_manifold_field: a coordinate does not end; slice the manifold by its two ends'

          end associate

          arguments = arguments // ',' // trim(this % axis(direction))

       end do axes

    end if coordinates

    allocate(symbol)
    symbol % manifold => this
    call symbol % formula % append_leaf(FIELD_NODE, trim(name) // '(' // arguments(2:) // ')')
    call move_alloc(symbol, quantity)

  end function continuous_manifold_field

  !=====================================================================!
  ! The region of the continuous manifold, by each of its laws in turn:
  ! a line for each coordinate. Each equation is linear in one
  ! coordinate: where it is zero is a point of the line of that
  ! coordinate, and where it is at most zero is the part of the line on
  ! one side. The cells that a line has are kept. Where no point
  ! satisfies the laws, the manifold is empty: its orientation is 0. The
  ! law of a coordinate that a parametrization gives bounds nothing, and
  ! the coordinate is given for as long as that law is there.
  !=====================================================================!

  impure subroutine continuous_bound(this, second_factor, end_law)

    class(continuous_manifold), intent(inout), target   :: this
    class(manifold)           , intent(in)   , optional :: second_factor
    integer                   , intent(in)   , optional :: end_law
    type(continuous_manifold)                           :: given   ! the coordinates before, with those of the second factor
    class(residual)           , pointer                 :: law
    type(expression)                                    :: formula
    type(polynomial)                                    :: family
    integer                   , allocatable             :: variable(:)
    logical                   , allocatable             :: is_read(:)
    integer                                             :: item, step, direction, place, num_coordinates, num_laws, second_law, end_item
    real(dp)                                            :: height(3), root
    logical                                             :: upper

    allocate(given % axis(0), given % line(0))
    call read_families(this)

    if (present(second_factor)) call read_families(second_factor)
    if (present(second_factor)) call read_places(second_factor)

    if (allocated(this % axis)) deallocate(this % axis, this % line)

    num_coordinates = 0
    end_item        = 0

    if (present(end_law)) end_item = end_law
    if (.not. allocated(this % laws)) return

    allocate(this % axis(0), this % line(0))

    if (.not. allocated(this % placed)) allocate(this % placed(0), this % place(0))

    is_read    = spread(.false., 1, size(this % placed))
    num_laws   = this % laws % num_laws()
    second_law = num_laws + 1

    factors: if (present(second_factor)) then
       if (allocated(second_factor % laws)) second_law = second_law - second_factor % laws % num_laws()
    end if factors

    ! Each law in order, and the one that gives an end after the others
    laws: do step = 1, num_laws + merge(1, 0, end_item > 0)

       item = merge(step, end_item, step <= num_laws)
       law => this % laws % law(item)

       if (item == second_law) num_coordinates = size(this % axis)

       select type (equation => law % equation)
       class is (continuous_field)
          formula = equation % formula
       end select

       variable = formula % variables()

       ! The law of a given place bounds no parameter
       place = 0

       given_places: do direction = 1, size(variable)
          place = max(place, findloc(this % placed == formula % leaf_name(variable(direction)), .true., dim = 1))
       end do given_places

       place_law: if (place > 0) then

          if (is_read(place)) error stop 'continuous_bound: that by an equation of a given place is not written yet'

          is_read(place) = .true.
          cycle laws

       end if place_law

       if (size(variable) /= 1) error stop 'continuous_bound: that by an equation of several variables is not written yet'
       if (formula % node(1, variable(1)) /= COORDINATE_NODE) error stop 'continuous_bound: that by a field is not written yet'

       ! The line of the coordinate that the law reads
       direction = findloc(this % axis == formula % leaf_name(variable(1)), .true., dim = 1)

       if (direction > 0 .and. direction <= num_coordinates) error stop 'continuous_bound: two factors have no coordinate in common'

       addition: if (direction == 0) then

          place  = findloc(given % axis == formula % leaf_name(variable(1)), .true., dim = 1)
          family = polynomial(num_cells = 0)

          if (place > 0) family = given % line(place)

          call this % add_coordinate(formula % leaf_name(variable(1)), -huge(1.0_dp), huge(1.0_dp), family)
          direction = size(this % axis)

       end if addition

       ! The equation at three points of the line, which tell where it
       ! is zero and whether it is linear
       call formula % evaluate(reshape([0.0_dp, 1.0_dp, 2.0_dp], [3, 1]), height)

       if (height(1) == height(2)) error stop 'continuous_bound: the equation does not change along its coordinate'

       if (abs(height(3) - 2.0_dp * height(2) + height(1)) > 8.0_dp * epsilon(1.0_dp) * maxval(abs(height))) &
            & error stop 'continuous_bound: that by an equation that is not linear is not written yet'

       root  = height(1) / (height(1) - height(2))
       upper = height(2) > height(1)

       associate (line => this % line(direction), inequality => law % inequality)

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

         if (.not. inequality .or. .not. upper) line % first = max(line % first, root)
         if (.not. inequality .or. upper)       line % last  = min(line % last, root)

         ! No point satisfies the laws
         empty: if (line % first > line % last) then

            this % orientation = 0
            return

         end if empty

       end associate

    end do laws

    ! A place without its law went with a factor
    this % place  = pack(this % place, is_read)
    this % placed = pack(this % placed, is_read)

  contains

    !===================================================================!
    ! Reads the coordinates of a manifold, each with its family. The
    ! basis of a factor is the family of each coordinate that has none
    ! of its own.
    !===================================================================!

    impure subroutine read_families(factor)

      class(manifold), intent(in) :: factor
      integer                     :: direction

      select type (factor)
      class is (continuous_manifold)

         if (.not. allocated(factor % axis)) return

         coordinates: do direction = 1, size(factor % axis)

            family = factor % line(direction)

            own_basis: if (family % num_cells == 0 .and. present(second_factor) .and. allocated(factor % basis)) then

               select type (basis => factor % basis)
               class is (polynomial)
                  family = basis
               end select

            end if own_basis

            call given % add_coordinate(factor % axis(direction), family % first, family % last, family)

         end do coordinates

      end select

    end subroutine read_families

    !===================================================================!
    ! Reads the places that the second factor gives, after those of the
    ! first.
    !===================================================================!

    impure subroutine read_places(factor)

      class(manifold), intent(in) :: factor

      select type (factor)
      class is (continuous_manifold)

         if (.not. allocated(factor % placed)) return
         if (.not. allocated(this % placed)) allocate(this % placed(0), this % place(0))

         this % placed = [this % placed, factor % placed]
         this % place  = [this % place, factor % place]

      end select

    end subroutine read_places

  end subroutine continuous_bound

  !=====================================================================!
  ! A component of the unit normal of the continuous manifold, which is
  ! a slice or an end across one of its coordinates. Along another
  ! coordinate it is zero. Along that one it has the sign by which
  ! Gauss's theorem takes the orientation of the slice: each line before
  ! that of the coordinate reverses it, and so does a coordinate that
  ! falls where that of the line rises.
  !=====================================================================!

  impure function continuous_normal(this, coordinate) result(component)

    class(continuous_manifold), intent(in), target :: this
    class(field)              , intent(in)         :: coordinate
    class(field)              , allocatable        :: component
    type(continuous_field)    , allocatable        :: constant
    integer                   , allocatable        :: variable(:)
    integer                                        :: direction
    real(dp)                                       :: height(2), sign_of_line

    if (allocated(this % joined)) error stop 'continuous_normal: each portion of a sum has its own'

    given_places: if (allocated(this % placed)) then
       if (size(this % placed) > 0) error stop 'continuous_normal: that of a parametrization is not written yet'
    end if given_places

    select type (coordinate)
    class is (continuous_field)

       variable = coordinate % formula % variables()

       if (size(variable) /= 1) error stop 'continuous_normal: it is asked along one coordinate'

       direction = findloc(this % axis == coordinate % formula % leaf_name(variable(1)), .true., dim = 1)

       if (direction == 0) error stop 'continuous_normal: the manifold does not have this coordinate'

       call coordinate % formula % evaluate(reshape([0.0_dp, 1.0_dp], [2, 1]), height)

    class default

       error stop 'continuous_normal: it is asked along a continuous coordinate'

    end select

    sign_of_line = sign(1.0_dp, height(2) - height(1)) * (-1) ** count(this % line(:direction - 1) % first < this % line(:direction - 1) % last)

    if (this % line(direction) % first < this % line(direction) % last) sign_of_line = 0.0_dp

    allocate(constant)
    constant % manifold => this
    call constant % formula % append_number(sign_of_line)
    call move_alloc(constant, component)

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

  !=====================================================================!
  ! The points of the continuous manifold at given coordinates: the
  ! manifold of the parameters, with the formula of each coordinate.
  ! Each place is a law too, coordinate - field = 0, so two
  ! parametrizations of the same parameters are two manifolds.
  !=====================================================================!

  impure function continuous_parametrization(this, first, second, third, fourth) result(points)

    class(continuous_manifold), intent(in)           :: this
    class(field)              , intent(in)           :: first
    class(field)              , intent(in), optional :: second, third, fourth
    class(manifold)           , allocatable          :: points
    type(continuous_manifold)                        :: parameters
    integer                                          :: direction, place

    if (.not. allocated(this % axis)) error stop 'continuous_parametrization: the manifold has no coordinate'

    select type (domain => first % manifold)
    class is (continuous_manifold)
       parameters = domain
    class default

       error stop 'continuous_parametrization: the places are fields of a continuous manifold'

    end select

    if (.not. allocated(parameters % laws)) error stop 'continuous_parametrization: the parameters are known by their laws'
    if (allocated(parameters % joined)) error stop 'continuous_parametrization: that by fields of a sum is not written yet'

    given_places: if (allocated(parameters % placed)) then
       if (size(parameters % placed) > 0) error stop 'continuous_parametrization: that by fields of a parametrization is not written yet'
    end if given_places

    if (allocated(parameters % place)) deallocate(parameters % place)

    allocate(parameters % place(size(this % axis)))
    parameters % placed = this % axis
    direction           = 0
    call put(first)

    if (present(second)) call put(second)
    if (present(third))  call put(third)
    if (present(fourth)) call put(fourth)

    if (direction /= size(this % axis)) error stop 'continuous_parametrization: there is one field for each coordinate'

    readers: do direction = 1, size(parameters % axis)

       if (parameters % line(direction) % first == parameters % line(direction) % last) cycle readers
       if (.not. any([(parameters % place(place) % reads_coordinate(parameters % axis(direction)), place = 1, size(parameters % place))])) &
            & error stop 'continuous_parametrization: a parameter moves no point'

    end do readers

    allocate(points, source = parameters)

  contains

    !===================================================================!
    ! Puts the next coordinate at a place.
    !===================================================================!

    impure subroutine put(place)

      class(field)   , intent(in)  :: place
      class(residual), allocatable :: law

      direction = direction + 1

      if (direction > size(this % axis)) error stop 'continuous_parametrization: there is one field for each coordinate'
      if (any(parameters % axis == this % axis(direction))) error stop 'continuous_parametrization: a coordinate and a parameter have one name'

      select type (place)
      class is (continuous_field)
         parameters % place(direction) = place % formula
      end select

      allocate(law, source = this % residual(this % coordinate(trim(this % axis(direction))) - place))

      if (allocated(law % slice)) deallocate(law % slice)

      call parameters % laws % add(law)

    end subroutine put

  end function continuous_parametrization

  !=====================================================================!
  ! The cells along a coordinate: those of its line, or those of the
  ! basis, or one where there is no basis.
  !=====================================================================!

  pure function continuous_cells(this, direction) result(cells)

    class(continuous_manifold), intent(in) :: this
    integer                   , intent(in) :: direction
    type(polynomial)                       :: cells

    cells = this % line(direction)

    if (cells % num_cells > 0) return

    cells % num_cells = 1

    if (.not. allocated(this % basis)) return

    select type (basis => this % basis)
    class is (polynomial)

       cells % num_cells = basis % num_cells

       if (allocated(basis % corner)) cells % corner = basis % corner

    end select

  end function continuous_cells

  !=====================================================================!
  ! Where the pieces of the continuous manifold end and meet. Its pieces
  ! are the cells of its basis, or itself alone where it has none. So
  ! that of a line is the ends of its cells, and that of a surface the
  ! lines between its cells and around it, each once, as a mesh is
  ! drawn.
  !=====================================================================!

  recursive impure function continuous_wireframe(this) result(portion)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: portion, lines, piece
    class(field)              , allocatable :: coordinate
    type(continuous_manifold) , allocatable :: alone
    type(polynomial)                        :: cells
    integer                                 :: direction, item

    allocate(alone, source = this)
    alone % orientation = 1

    if (allocated(alone % joined)) deallocate(alone % joined)

    axes: do direction = 1, size(this % axis)

       if (this % line(direction) % first == this % line(direction) % last) cycle axes

       cells      = this % cells(direction)
       coordinate = alone % coordinate(trim(this % axis(direction)))

       ends: do item = 0, cells % num_cells

          piece               = alone % slice(coordinate - cells % point(max(item, 1), merge(1.0_dp, -1.0_dp, item > 0)))
          piece % orientation = 1

          joined_pieces: if (allocated(portion)) then

             lines = portion % sum(piece)
             call move_alloc(lines, portion)

          else
             call move_alloc(piece, portion)
          end if joined_pieces

       end do ends
    end do axes

    if (.not. allocated(portion)) error stop 'continuous_wireframe: a point has no piece'

    other_portions: if (allocated(this % joined)) then

       lines = portion % sum(this % joined % wireframe())
       call move_alloc(lines, portion)

    end if other_portions

  end function continuous_wireframe

end module operation_continuous_field
