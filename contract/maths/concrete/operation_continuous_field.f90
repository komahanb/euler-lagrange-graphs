!=====================================================================!
! Module for the continuous manifold, its fields and its laws. They
! share one module since the manifold makes its own fields and its own
! laws. Nothing here names a discrete kind, or a family of the basis.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_field

  use iso_fortran_env, only : dp => real64
  use graph_incidence, only : incidence_graph
  use operation_field, only : manifold, field, residual

  implicit none

  private
  public :: continuous_manifold, continuous_field, continuous_residual

  !=====================================================================!
  ! Type that models a continuous field: its coefficients in a family,
  ! or the expression that the operators make of other fields.
  !=====================================================================!

  type, extends(field) :: continuous_field
   contains
     procedure :: add            => continuous_add
     procedure :: multiply       => continuous_multiply
     procedure :: add_constant   => continuous_add_constant
     procedure :: multiply_field => continuous_multiply_field
     procedure :: divide_field   => continuous_divide_field
     procedure :: raise          => continuous_raise
     procedure :: derivative     => continuous_derivative
     procedure :: partial        => continuous_partial
     procedure :: dot            => continuous_dot
     procedure :: value          => continuous_value
     procedure :: values         => continuous_values
     procedure :: restriction    => continuous_restriction
     procedure :: prolongation   => continuous_prolongation
  end type continuous_field

  !=====================================================================!
  ! Type that models a continuous residual: laws whose equations are
  ! continuous fields. All it does is written once, in residual.
  !=====================================================================!

  type, extends(residual) :: continuous_residual
  end type continuous_residual

  !=====================================================================!
  ! Type that models the continuous manifold, Omega. Its basis is a
  ! family. Its inner product M is the exact integral where the
  ! expression has a closed form, and a quadrature at its own quadrature
  ! points otherwise.
  !=====================================================================!

  type, extends(manifold) :: continuous_manifold
   contains
     procedure :: inner_product         => continuous_inner_product
     procedure :: add_quadrature_points => continuous_add_quadrature_points
     procedure :: coordinate            => continuous_coordinate
     procedure :: unknown               => continuous_unknown
     procedure :: normal                => continuous_normal
     procedure :: residual              => continuous_law
     procedure :: inequality            => continuous_inequality
     procedure :: slice                 => continuous_slice
     procedure :: parametrization       => continuous_parametrization
     procedure :: boundary              => continuous_boundary
     procedure :: wireframe             => continuous_wireframe
     procedure :: incidence             => continuous_incidence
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
  ! Adds another field to this continuous field.
  !=====================================================================!

  impure subroutine continuous_add(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    error stop 'continuous_add: its body is not written yet; the interface states only its contract'

  end subroutine continuous_add

  !=====================================================================!
  ! Scales this continuous field by factor.
  !=====================================================================!

  pure subroutine continuous_multiply(this, factor)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: factor

    error stop 'continuous_multiply: its body is not written yet; the interface states only its contract'

  end subroutine continuous_multiply

  !=====================================================================!
  ! Adds a constant to this continuous field.
  !=====================================================================!

  pure subroutine continuous_add_constant(this, value)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: value

    error stop 'continuous_add_constant: its body is not written yet; the interface states only its contract'

  end subroutine continuous_add_constant

  !=====================================================================!
  ! Multiplies this continuous field by other at each point.
  !=====================================================================!

  pure subroutine continuous_multiply_field(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    error stop 'continuous_multiply_field: its body is not written yet; the interface states only its contract'

  end subroutine continuous_multiply_field

  !=====================================================================!
  ! Divides this continuous field by other at each point.
  !=====================================================================!

  pure subroutine continuous_divide_field(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    error stop 'continuous_divide_field: its body is not written yet; the interface states only its contract'

  end subroutine continuous_divide_field

  !=====================================================================!
  ! Raises this continuous field to exponent at each point.
  !=====================================================================!

  pure subroutine continuous_raise(this, exponent)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: exponent

    error stop 'continuous_raise: its body is not written yet; the interface states only its contract'

  end subroutine continuous_raise

  !=====================================================================!
  ! The derivative of a continuous field along a coordinate, or along
  ! several.
  !=====================================================================!

  impure function continuous_derivative(this, first, second, third, fourth) result(derivative)

    class(continuous_field), intent(in)           :: this
    class(field)           , intent(in)           :: first
    class(field)           , intent(in), optional :: second, third, fourth
    class(field)           , allocatable          :: derivative

    error stop 'continuous_derivative: its body is not written yet; the interface states only its contract'

  end function continuous_derivative

  !=====================================================================!
  ! The partial derivative of this continuous field in the unknown z.
  !=====================================================================!

  impure function continuous_partial(this, z) result(g)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: z
    class(field)           , allocatable :: g

    error stop 'continuous_partial: its body is not written yet; the interface states only its contract'

  end function continuous_partial

  !=====================================================================!
  ! The dot product of this continuous field with other at each point.
  !=====================================================================!

  impure function continuous_dot(this, other) result(product)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: other
    class(field)           , allocatable :: product

    error stop 'continuous_dot: its body is not written yet; the interface states only its contract'

  end function continuous_dot

  !=====================================================================!
  ! This continuous field, where its unknowns have the values of those
  ! of z.
  !=====================================================================!

  impure function continuous_value(this, z) result(value)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: z
    class(field)           , allocatable :: value

    error stop 'continuous_value: its body is not written yet; the interface states only its contract'

  end function continuous_value

  !=====================================================================!
  ! The numbers of this continuous field, point after point.
  !=====================================================================!

  pure function continuous_values(this) result(values)

    class(continuous_field), intent(in)  :: this
    real(dp)               , allocatable :: values(:)

    allocate(values(0))

    error stop 'continuous_values: its body is not written yet; the interface states only its contract'

  end function continuous_values

  !=====================================================================!
  ! Restricts this continuous field onto omega: its values at the
  ! unisolvent points.
  !=====================================================================!

  impure function continuous_restriction(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped

    error stop 'continuous_restriction: its body is not written yet; the interface states only its contract'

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
  ! The continuous inner product M: the exact integral where the
  ! expression has a closed form, and a quadrature at the quadrature
  ! points otherwise.
  !=====================================================================!

  pure function continuous_inner_product(this, left, right) result(product)

    class(continuous_manifold), intent(in) :: this
    class(field)              , intent(in) :: left, right
    real(dp)                               :: product

    product = 0.0_dp

    error stop 'continuous_inner_product: its body is not written yet; the interface states only its contract'

  end function continuous_inner_product

  !=====================================================================!
  ! Adds quadrature points to the continuous inner product.
  !=====================================================================!

  pure subroutine continuous_add_quadrature_points(this)

    class(continuous_manifold), intent(inout) :: this

    error stop 'continuous_add_quadrature_points: its body is not written yet; the interface states only its contract'

  end subroutine continuous_add_quadrature_points

  !=====================================================================!
  ! A coordinate of the continuous manifold, by its name.
  !=====================================================================!

  impure function continuous_coordinate(this, name) result(coordinate)

    class(continuous_manifold), intent(in), target :: this
    character(len=*)          , intent(in)         :: name
    class(field)              , allocatable        :: coordinate

    error stop 'continuous_coordinate: its body is not written yet; the interface states only its contract'

  end function continuous_coordinate

  !=====================================================================!
  ! An unknown of the continuous manifold, by its name.
  !=====================================================================!

  impure function continuous_unknown(this, name, num_components) result(unknown)

    class(continuous_manifold), intent(in), target   :: this
    character(len=*)          , intent(in)           :: name
    integer                   , intent(in), optional :: num_components
    class(field)              , allocatable          :: unknown

    error stop 'continuous_unknown: its body is not written yet; the interface states only its contract'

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
  ! The slice of the continuous manifold by an equation. An equation
  ! that is one coordinate less a number is read as such, so the slice
  ! is the exact face, with no root to find.
  !=====================================================================!

  impure function continuous_slice(this, equation) result(slice)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(manifold)           , allocatable :: slice

    error stop 'continuous_slice: its body is not written yet; the interface states only its contract'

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

  impure function continuous_incidence(this) result(incidence)

    class(continuous_manifold), intent(in)  :: this
    class(incidence_graph)    , allocatable :: incidence

    error stop 'continuous_incidence: its body is not written yet; the interface states only its contract'

  end function continuous_incidence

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
  ! The law that an equation is zero on the continuous manifold.
  !=====================================================================!

  impure function continuous_law(this, equation) result(law)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(residual)           , allocatable :: law

    error stop 'continuous_law: its body is not written yet; the interface states only its contract'

  end function continuous_law

  !=====================================================================!
  ! The law that an equation is at most zero on the continuous
  ! manifold.
  !=====================================================================!

  impure function continuous_inequality(this, equation) result(law)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(residual)           , allocatable :: law

    error stop 'continuous_inequality: its body is not written yet; the interface states only its contract'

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
