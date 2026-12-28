!=====================================================================!
! Module for the piecewise polynomials on a line. The line from a to b
! is made of cells of equal length, and on each cell a function is a
! polynomial of one degree. The functions are continuous from cell to
! cell, or not, so one type has the bases of the finite elements, of
! the finite volumes (degree zero), and of the time schemes that are
! equal to them.
!
!      continuous, degree 2, two cells        1--2--3--4--5
!      not continuous, degree 1, two cells    1-----2 3-----4.
!
! A function is equal to one at its own node and to zero at the others
! of its cell. The nodes are the points of Gauss and Lobatto, or, for
! functions that are not continuous, the points of Gauss.
!
! A basis states one thing alone: at a point of a cell, the values of
! the functions of that cell, or of a derivative of them. Every law, in
! time and in space, is assembled from these.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_polynomial

  use iso_fortran_env         , only : dp => real64, int64
  use operation_field         , only : basis, manifold, field
  use operation_discrete_field, only : discrete_manifold, nodal

  implicit none

  private
  public :: polynomial, quadrature

  !=====================================================================!
  ! Type that models the piecewise polynomials on a line.
  !=====================================================================!

  type, extends(basis) :: polynomial

     real(dp) :: first      = 0.0_dp   ! where the line starts
     real(dp) :: last       = 1.0_dp   ! where the line ends
     integer  :: num_cells  = 1        ! of equal length
     integer  :: degree     = 1        ! of the functions on each cell
     logical  :: continuous = .true.   ! from cell to cell

   contains

     procedure          :: enrich            => polynomial_enrich
     procedure          :: unisolvent_points => polynomial_unisolvent_points
     procedure          :: number_of_basis_functions
     procedure          :: first_function   ! the first function of a cell
     procedure          :: cell             ! the cell that contains a point
     procedure          :: nodes            ! where each function is one
     procedure          :: derivative       ! a derivative of the functions of a cell
     procedure, private :: cell_nodes

  end type polynomial

contains

  !=====================================================================!
  ! The number of basis functions on the line.
  !=====================================================================!

  pure function number_of_basis_functions(this)

    class(polynomial), intent(in) :: this
    integer(int64)                :: number_of_basis_functions

    shared: if (this % continuous) then
       number_of_basis_functions = this % num_cells * this % degree + 1
    else
       number_of_basis_functions = this % num_cells * (this % degree + 1)
    end if shared

  end function number_of_basis_functions

  !=====================================================================!
  ! The first basis function of a cell. The others of the cell follow
  ! it.
  !=====================================================================!

  pure integer function first_function(this, cell)

    class(polynomial), intent(in) :: this
    integer          , intent(in) :: cell

    first_function = (cell - 1) * merge(this % degree, this % degree + 1, this % continuous) + 1

  end function first_function

  !=====================================================================!
  ! The cell that contains a point of the line.
  !=====================================================================!

  pure integer function cell(this, place)

    class(polynomial), intent(in) :: this
    real(dp)         , intent(in) :: place

    cell = int((place - this % first) / (this % last - this % first) * this % num_cells) + 1
    cell = min(max(cell, 1), this % num_cells)

  end function cell

  !=====================================================================!
  ! The nodes of the functions of a cell, on the line from -1 to 1.
  !=====================================================================!

  pure function cell_nodes(this) result(nodes)

    class(polynomial), intent(in) :: this
    real(dp)                      :: nodes(this % degree + 1)
    real(dp)                      :: weights(this % degree + 1)

    call quadrature(nodes, weights, lobatto = this % continuous)

  end function cell_nodes

  !=====================================================================!
  ! The nodes of all functions, on the line.
  !=====================================================================!

  pure function nodes(this)

    class(polynomial), intent(in) :: this
    real(dp)                      :: nodes(this % number_of_basis_functions())
    real(dp)                      :: length
    integer                       :: element, item

    length = (this % last - this % first) / this % num_cells

    cells: do element = 1, this % num_cells

       item = this % first_function(element)
       nodes(item:item + this % degree) = this % first + length * (element - 1 + 0.5_dp * (this % cell_nodes() + 1.0_dp))

    end do cells

  end function nodes

  !=====================================================================!
  ! The derivative of an order of each function of a cell, at points of
  ! that cell: a row for each point, a column for each function. Each
  ! function is the product of its linear factors, which are multiplied
  ! one by one with all their derivatives.
  !=====================================================================!

  pure function derivative(this, cell, points, order)

    class(polynomial), intent(in) :: this
    integer          , intent(in) :: cell, order
    real(dp)         , intent(in) :: points(:)
    real(dp)                      :: derivative(size(points), this % degree + 1)
    real(dp)                      :: node(this % degree + 1), place(size(points)), product_slope(size(points), 0:order)
    real(dp)                      :: length
    integer                       :: column, item, level

    length = (this % last - this % first) / this % num_cells
    place  = 2.0_dp * ((points - this % first) / length - (cell - 1)) - 1.0_dp
    node   = this % cell_nodes()

    functions: do column = 1, size(node)

       product_slope       = 0.0_dp
       product_slope(:, 0) = 1.0_dp

       factors: do item = 1, size(node)

          if (item == column) cycle factors

          derivatives: do level = order, 1, -1
             product_slope(:, level) = (product_slope(:, level) * (place - node(item)) + level * product_slope(:, level - 1)) / (node(column) - node(item))
          end do derivatives

          product_slope(:, 0) = product_slope(:, 0) * (place - node(item)) / (node(column) - node(item))

       end do factors

       derivative(:, column) = product_slope(:, order) * (2.0_dp / length) ** order

    end do functions

  end function derivative

  !=====================================================================!
  ! The points and the weights of a quadrature on the line from -1 to 1:
  ! that of Gauss, or that of Gauss and Lobatto, which has both ends.
  ! The points are the zeros of a polynomial of Legendre, or of its
  ! slope, found by Newton's method. A single point is the middle.
  !=====================================================================!

  pure subroutine quadrature(points, weights, lobatto)

    real(dp), intent(out)          :: points(:), weights(:)
    logical , intent(in), optional :: lobatto
    real(dp), parameter            :: pi = acos(-1.0_dp)   ! the half of the turn
    logical                        :: ends
    real(dp)                       :: place, height, slope, curvature, change
    integer                        :: num_points, item, step

    num_points = size(points)
    ends       = .false.

    if (present(lobatto)) ends = lobatto .and. num_points > 1

    each: do item = 1, num_points

       guess: if (ends) then
          place = -cos(pi * (item - 1) / (num_points - 1))
       else
          place = -cos(pi * (item - 0.25_dp) / (num_points + 0.5_dp))
       end if guess

       steps: do step = 1, 50

          call legendre(merge(num_points - 1, num_points, ends), place, height, slope, curvature)

          zero: if (.not. ends) then
             change = height / slope
          else if (item == 1 .or. item == num_points) then
             change = 0.0_dp
          else
             change = slope / curvature
          end if zero

          place = place - change

          if (abs(change) <= epsilon(1.0_dp)) exit steps

       end do steps

       call legendre(merge(num_points - 1, num_points, ends), place, height, slope, curvature)
       points(item) = place

       weight: if (ends) then
          weights(item) = 2.0_dp / (num_points * (num_points - 1) * height ** 2)
       else
          weights(item) = 2.0_dp / ((1.0_dp - place ** 2) * slope ** 2)
       end if weight

    end do each

  end subroutine quadrature

  !=====================================================================!
  ! The polynomial of Legendre of a degree at x, its slope, and its
  ! curvature, which is given inside the line alone.
  !=====================================================================!

  pure subroutine legendre(degree, place, height, slope, curvature)

    integer , intent(in)  :: degree
    real(dp), intent(in)  :: place
    real(dp), intent(out) :: height, slope, curvature
    real(dp)              :: before, next
    integer               :: item

    before    = 0.0_dp
    height    = 1.0_dp
    slope     = 0.0_dp
    curvature = 0.0_dp

    recurrence: do item = 1, degree

       next   = ((2 * item - 1) * place * height - (item - 1) * before) / item
       slope  = place * slope + item * height
       before = height
       height = next

    end do recurrence

    if (abs(place) < 1.0_dp) curvature = (2.0_dp * place * slope - degree * (degree + 1) * height) / (1.0_dp - place ** 2)

  end subroutine legendre

  !=====================================================================!
  ! Enriches the polynomial family in order, element by element.
  !=====================================================================!

  impure function polynomial_enrich(this, z, g, goal_error) result(enriched)

    class(polynomial), intent(inout) :: this
    class(field)     , intent(in)    :: z, g
    real(dp)         , intent(in)    :: goal_error
    logical                          :: enriched

    enriched = .false.

    error stop 'polynomial_enrich: its body is not written yet; the interface states only its contract'

  end function polynomial_enrich

  !=====================================================================!
  ! The unisolvent points of the polynomial family at its current order:
  ! the discrete manifold of its nodes.
  !=====================================================================!

  impure function polynomial_unisolvent_points(this) result(unisolvent_points)

    class(polynomial), intent(in)  :: this
    class(manifold)  , allocatable :: unisolvent_points

    allocate(discrete_manifold :: unisolvent_points)
    allocate(nodal :: unisolvent_points % basis)

    select type (unisolvent_points)
    class is (discrete_manifold)
       allocate(unisolvent_points % family, source = this)
    end select

  end function polynomial_unisolvent_points

end module operation_polynomial
