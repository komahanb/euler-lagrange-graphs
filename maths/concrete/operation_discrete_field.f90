!=====================================================================!
! Module for the discrete manifold, its fields, its laws and its nodal
! basis. They share one module since the manifold makes its own fields
! and its own laws, and its basis is nodal. Nothing here names a
! continuous kind.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_discrete_field

  use iso_fortran_env     , only : dp => real64, int64
  use graph_incidence     , only : incidence_graph
  use operation_field     , only : manifold, basis, field, residual, assignment(=)
  use operation_expression, only : expression, COORDINATE

  implicit none

  private
  public :: discrete_manifold, discrete_field, discrete_residual, nodal

  !=====================================================================!
  ! Type that models a discrete field, the restriction of a field onto
  ! points: its coefficients in a nodal basis. An expression has none
  ! until its unknowns have values, so the operators act on the
  ! expression that was restricted. What is not an operation on the
  ! numbers is that of the field prolonged, restricted back.
  !=====================================================================!

  type, extends(field) :: discrete_field

     class(field), allocatable :: origin                     ! the field that was restricted onto the points
     logical                   :: differentiated = .false.   ! some numbers are derivatives there

   contains
     procedure :: add            => discrete_add
     procedure :: multiply       => discrete_multiply
     procedure :: transform      => discrete_transform
     procedure :: slope          => discrete_slope
     procedure :: equals         => discrete_equals
     procedure :: partial        => discrete_partial
     procedure :: value          => discrete_value
     procedure :: provide_values => discrete_provide_values
     procedure :: restriction    => discrete_restriction
     procedure :: prolongation   => discrete_prolongation
  end type discrete_field

  !=====================================================================!
  ! Type that models a discrete residual: laws whose equations are
  ! discrete fields. All it does is written once, in residual.
  !=====================================================================!

  type, extends(residual) :: discrete_residual
   contains
     procedure :: provide_values => discrete_law_values
  end type discrete_residual

  !=====================================================================!
  ! Type that models the discrete manifold: the points of a manifold,
  ! where its basis is unisolvent. Its own basis is nodal. What is asked
  ! of the points is asked of the manifold that they are on, and
  ! restricted.
  !=====================================================================!

  type, extends(manifold) :: discrete_manifold

     class(manifold), allocatable :: origin   ! the manifold that its points are on

   contains
     procedure :: inner_product    => discrete_inner_product
     procedure :: portion_integral => discrete_integral
     procedure :: projection_error => discrete_projection_error
     procedure :: coordinate       => discrete_coordinate
     procedure :: unknown          => discrete_unknown
     procedure :: normal           => discrete_normal
     procedure :: residual         => discrete_law
     procedure :: bound            => discrete_bound
     procedure :: parametrization  => discrete_parametrization
     procedure :: boundary         => discrete_boundary
     procedure :: wireframe        => discrete_wireframe
     procedure :: structure        => discrete_structure
  end type discrete_manifold

  !=====================================================================!
  ! Type that models a nodal basis: one function per point, equal to one
  ! at its own point and zero at the others. It enriches nothing, and
  ! its unisolvent points are the discrete manifold that contains it.
  !=====================================================================!

  type, extends(basis) :: nodal
   contains
     procedure :: enrich                    => nodal_enrich
     procedure :: unisolvent_points         => nodal_unisolvent_points
     procedure :: number_of_basis_functions => nodal_number_of_basis_functions
  end type nodal

  interface

     !----------------------------------------------------------------!
     ! Interface for the prolongation of a discrete field onto omega;
     ! its body is in operation_discrete_field_prolongation, since it
     ! makes a continuous field.
     !----------------------------------------------------------------!

     module impure function discrete_prolongation(this, omega) result(mapped)
       class(discrete_field), intent(in)         :: this
       class(manifold)      , intent(in), target :: omega
       class(field)         , allocatable        :: mapped
     end function discrete_prolongation

  end interface

contains

  !=====================================================================!
  ! Adds another field to this discrete field: point after point. A
  ! continuous field is restricted onto the points first.
  !=====================================================================!

  recursive impure subroutine discrete_add(this, other)

    class(discrete_field), intent(inout) :: this
    class(field)         , intent(in)    :: other

    select type (other)
    class is (discrete_field)

       if (allocated(this % numbers) .neqv. allocated(other % numbers)) &
            & error stop 'discrete_add: the numbers of unknowns and an expression are not added'

       numbers: if (allocated(this % numbers)) then

          if (size(this % numbers) /= size(other % numbers)) error stop 'discrete_add: the two fields are on two sets of points'

          this % numbers = this % numbers + other % numbers

       else
          call this % origin % add(other % origin)
       end if numbers

    class default
       call this % add(other % restriction(this % manifold))
    end select

  end subroutine discrete_add

  !=====================================================================!
  ! Scales this discrete field by factor.
  !=====================================================================!

  pure subroutine discrete_multiply(this, factor)

    class(discrete_field), intent(inout) :: this
    real(dp)             , intent(in)    :: factor

    numbers: if (allocated(this % numbers)) then
       this % numbers = factor * this % numbers
    else
       call this % origin % multiply(factor)
    end if numbers

  end subroutine discrete_multiply

  !=====================================================================!
  ! Transforms this discrete field by an operation at each point: that
  ! of an expression, evaluated at the numbers. The transform of an
  ! expression is that of the field that was restricted.
  !=====================================================================!

  pure subroutine discrete_transform(this, operation, number, other)

    class(discrete_field), intent(inout)        :: this
    integer              , intent(in)           :: operation
    real(dp)             , intent(in), optional :: number
    class(field)         , intent(in), optional :: other
    type(expression)                            :: formula, operand
    real(dp)             , allocatable          :: operands(:)

    if (this % differentiated) error stop 'discrete_transform: some numbers are derivatives, not values at the points'

    ! The first operand, and the numbers of both
    call formula % append_leaf(COORDINATE, 'first')

    if (allocated(this % numbers)) operands = this % numbers

    second_operand: if (present(other)) then

       select type (other)
       class is (discrete_field)

          if (other % differentiated) error stop 'discrete_transform: some numbers are derivatives, not values at the points'
          if (allocated(this % numbers) .neqv. allocated(other % numbers)) &
               & error stop 'discrete_transform: that of the numbers of unknowns and an expression is not written yet'

          call operand % append_leaf(COORDINATE, 'second')
          call formula % transform(operation, other = operand)

          kinds: if (allocated(this % numbers)) then

             if (size(this % numbers) /= size(other % numbers)) error stop 'discrete_transform: the two fields are on two sets of points'

             operands = [this % numbers, other % numbers]

          else
             call this % origin % transform(operation, other = other % origin)
          end if kinds

       class default

          error stop 'discrete_transform: the other operand is a discrete field'

       end select

    else

       call formula % transform(operation, number)

       if (.not. allocated(this % numbers)) call this % origin % transform(operation, number)

    end if second_operand

    if (allocated(this % numbers)) &
         & call formula % evaluate(reshape(operands, [size(this % numbers), size(formula % variables())]), this % numbers)

  end subroutine discrete_transform

  !=====================================================================!
  ! The derivative of a discrete field along a coordinate.
  !=====================================================================!

  impure function discrete_slope(this, coordinate) result(slope)

    class(discrete_field), intent(in)  :: this
    class(field)         , intent(in)  :: coordinate
    class(field)         , allocatable :: slope
    class(field)         , allocatable :: prolonged, mapped

    allocate(prolonged, source = this % prolongation(this % origin % manifold))
    allocate(mapped, source = prolonged % slope(coordinate % prolongation(this % origin % manifold)))
    allocate(slope, source = mapped % restriction(this % manifold))

  end function discrete_slope

  !=====================================================================!
  ! Whether other is the same field: two expressions are, when those
  ! that were restricted are.
  !=====================================================================!

  recursive pure function discrete_equals(this, other) result(equals)

    class(discrete_field), intent(in) :: this
    class(field)         , intent(in) :: other
    logical                           :: equals

    equals = .false.

    select type (other)
    class is (discrete_field)

       if (allocated(this % numbers) .neqv. allocated(other % numbers)) return

       kinds: if (.not. allocated(this % numbers)) then
          equals = this % origin % equals(other % origin)
       else if (size(this % numbers) == size(other % numbers)) then
          equals = all(this % numbers == other % numbers)
       end if kinds

    end select

  end function discrete_equals

  !=====================================================================!
  ! The partial derivative of this discrete field in an unknown.
  !=====================================================================!

  impure function discrete_partial(this, solution) result(gradient)

    class(discrete_field), intent(in)  :: this
    class(field)         , intent(in)  :: solution
    class(field)         , allocatable :: gradient
    class(field)         , allocatable :: prolonged, mapped

    allocate(prolonged, source = this % prolongation(this % origin % manifold))
    allocate(mapped, source = prolonged % partial(solution % prolongation(this % origin % manifold)))
    allocate(gradient, source = mapped % restriction(this % manifold))

  end function discrete_partial

  !=====================================================================!
  ! This discrete field, where its unknowns have the values of those of
  ! the solution.
  !=====================================================================!

  impure function discrete_value(this, solution) result(value)

    class(discrete_field), intent(in)  :: this
    class(field)         , intent(in)  :: solution
    class(field)         , allocatable :: value
    class(field)         , allocatable :: prolonged, mapped

    allocate(prolonged, source = this % prolongation(this % origin % manifold))
    allocate(mapped, source = prolonged % value(solution % prolongation(this % origin % manifold)))
    allocate(value, source = mapped % restriction(this % manifold))

  end function discrete_value

  !=====================================================================!
  ! Gives the unknowns of the solution the values of this discrete
  ! field: those of the field that it was restricted from.
  !=====================================================================!

  impure subroutine discrete_provide_values(this, solution)

    class(discrete_field), intent(in)    :: this
    class(field)         , intent(inout) :: solution
    class(field)         , allocatable   :: origin_values

    if (.not. allocated(this % origin)) error stop 'discrete_provide_values: that of a field made on the points is not written yet'

    allocate(origin_values, source = this % prolongation(this % origin % manifold))
    call origin_values % provide_values(solution)

  end subroutine discrete_provide_values

  !=====================================================================!
  ! Gives the unknowns of the solution the values where these laws
  ! hold.
  !=====================================================================!

  impure subroutine discrete_law_values(this, solution)

    class(discrete_residual), intent(in)    :: this
    class(field)            , intent(inout) :: solution
    class(field)            , allocatable   :: laws, values

    select type (solution)
    class is (discrete_field)

       allocate(laws, source = this % prolongation(solution % origin % manifold))
       allocate(values, source = solution % prolongation(solution % origin % manifold))
       call laws % provide_values(values)
       solution % numbers = values % values()

    class default

       error stop 'discrete_law_values: the solution is a discrete field'

    end select

  end subroutine discrete_law_values

  !=====================================================================!
  ! Restricts this discrete field onto omega, other points.
  !=====================================================================!

  impure function discrete_restriction(this, omega) result(mapped)

    class(discrete_field), intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(field)         , allocatable        :: mapped
    class(field)         , allocatable        :: prolonged

    allocate(prolonged, source = this % prolongation(this % origin % manifold))
    allocate(mapped, source = prolonged % restriction(omega))

  end function discrete_restriction

  !=====================================================================!
  ! The discrete inner product M_h = P^T M P: that of the two fields,
  ! prolonged. So R^T M_h = M P, and the points need no weights.
  !=====================================================================!

  impure function discrete_inner_product(this, left, right) result(product)

    class(discrete_manifold), intent(in) :: this
    class(field)            , intent(in) :: left, right
    real(dp)                             :: product

    if (allocated(this % joined)) error stop 'discrete_inner_product: that on a sum is not written yet'

    product = this % orientation * this % origin % inner_product(left % prolongation(this % origin), right % prolongation(this % origin))

  end function discrete_inner_product

  !=====================================================================!
  ! The projection error on the discrete manifold: zero, since the
  ! points of a nodal basis are its own.
  !=====================================================================!

  impure function discrete_projection_error(this, whole_field) result(distance)

    class(discrete_manifold), intent(in), target :: this
    class(field)            , intent(in)         :: whole_field
    real(dp)                                     :: distance

    distance = 0.0_dp

  end function discrete_projection_error

  !=====================================================================!
  ! The integral of integrand over one portion of the discrete manifold:
  ! that of the field prolonged.
  !=====================================================================!

  impure function discrete_integral(this, integrand) result(total)

    class(discrete_manifold), intent(in), target :: this
    class(field)            , intent(in)         :: integrand
    class(field)            , allocatable        :: total, whole

    allocate(whole, source = this % origin % portion_integral(integrand % prolongation(this % origin)))
    allocate(total, source = whole % restriction(this))

  end function discrete_integral

  !=====================================================================!
  ! A coordinate of the discrete manifold, by its name.
  !=====================================================================!

  impure function discrete_coordinate(this, name) result(coordinate)

    class(discrete_manifold), intent(in), target :: this
    character(len=*)        , intent(in)         :: name
    class(field)            , allocatable        :: coordinate, whole

    allocate(whole, source = this % origin % coordinate(name))
    allocate(coordinate, source = whole % restriction(this))

  end function discrete_coordinate

  !=====================================================================!
  ! An unknown of the discrete manifold, by its name.
  !=====================================================================!

  impure function discrete_unknown(this, name, num_components) result(unknown)

    class(discrete_manifold), intent(in), target   :: this
    character(len=*)        , intent(in)           :: name
    integer                 , intent(in), optional :: num_components
    class(field)            , allocatable          :: unknown, whole

    allocate(whole, source = this % origin % unknown(name, num_components))
    allocate(unknown, source = whole % restriction(this))

  end function discrete_unknown

  !=====================================================================!
  ! The points of the discrete manifold at given coordinates.
  !=====================================================================!

  impure function discrete_parametrization(this, first, second, third, fourth) result(points)

    class(discrete_manifold), intent(in)           :: this
    class(field)            , intent(in)           :: first
    class(field)            , intent(in), optional :: second, third, fourth
    class(manifold)         , allocatable          :: points

    error stop 'discrete_parametrization: its body is not written yet; the interface states only its contract'

  end function discrete_parametrization

  !=====================================================================!
  ! Where the discrete manifold ends: the parts of its wireframe that
  ! belong to one cell alone.
  !=====================================================================!

  impure function discrete_boundary(this) result(portion)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , allocatable :: portion

    error stop 'discrete_boundary: its body is not written yet; the interface states only its contract'

  end function discrete_boundary

  !=====================================================================!
  ! Where the cells of the discrete manifold end and meet: the faces of
  ! volumes, the edges of surfaces, or the points of lines.
  !=====================================================================!

  impure function discrete_wireframe(this) result(portion)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , allocatable :: portion

    error stop 'discrete_wireframe: its body is not written yet; the interface states only its contract'

  end function discrete_wireframe

  !=====================================================================!
  ! Which pieces of the discrete manifold meet at which part of its
  ! wireframe.
  !=====================================================================!

  impure function discrete_structure(this) result(structure)

    class(discrete_manifold), intent(in)  :: this
    class(incidence_graph)  , allocatable :: structure

    error stop 'discrete_structure: its body is not written yet; the interface states only its contract'

  end function discrete_structure

  !=====================================================================!
  ! A component of the unit normal of the discrete manifold.
  !=====================================================================!

  impure function discrete_normal(this, coordinate) result(component)

    class(discrete_manifold), intent(in), target :: this
    class(field)            , intent(in)         :: coordinate
    class(field)            , allocatable        :: component, whole

    allocate(whole, source = this % origin % normal(coordinate % prolongation(this % origin)))
    allocate(component, source = whole % restriction(this))

  end function discrete_normal

  !=====================================================================!
  ! The law that an equation is zero on the discrete manifold.
  !=====================================================================!

  impure function discrete_law(this, equation) result(law)

    class(discrete_manifold), intent(in)  :: this
    class(field)            , intent(in)  :: equation
    class(residual)         , allocatable :: law

    allocate(discrete_residual :: law)
    call law % construct(equation, this)

  end function discrete_law

  !=====================================================================!
  ! The region of the discrete manifold: that of the manifold that its
  ! points are on, by the same laws, prolonged.
  !=====================================================================!

  impure subroutine discrete_bound(this, second_factor)

    class(discrete_manifold), intent(inout)        :: this
    integer                 , intent(in), optional :: second_factor

    if (allocated(this % laws)) this % origin % laws = this % laws % prolongation(this % origin)

    call this % origin % bound(second_factor)

  end subroutine discrete_bound

  !=====================================================================!
  ! A nodal basis enriches nothing.
  !=====================================================================!

  impure function nodal_enrich(this, solution, gradient, goal_error) result(enriched)

    class(nodal), intent(inout) :: this
    class(field), intent(in)    :: solution, gradient
    real(dp)    , intent(in)    :: goal_error
    logical                     :: enriched

    enriched = .false.

  end function nodal_enrich

  !=====================================================================!
  ! The unisolvent points of a nodal basis are the discrete manifold
  ! that contains it, so there are no others to pick.
  !=====================================================================!

  impure function nodal_unisolvent_points(this, omega) result(unisolvent_points)

    class(nodal)   , intent(in)  :: this
    class(manifold), intent(in)  :: omega
    class(manifold), allocatable :: unisolvent_points

    error stop 'nodal_unisolvent_points: a nodal basis is its own unisolvent points'

  end function nodal_unisolvent_points

  !=====================================================================!
  ! The number of basis functions of a nodal basis: one per point of the
  ! discrete manifold that contains it.
  !=====================================================================!

  pure function nodal_number_of_basis_functions(this) result(number_of_basis_functions)

    class(nodal)  , intent(in) :: this
    integer(int64)             :: number_of_basis_functions

    number_of_basis_functions = 0

    error stop 'nodal_number_of_basis_functions: its body is not written yet; the interface states only its contract'

  end function nodal_number_of_basis_functions

end module operation_discrete_field
