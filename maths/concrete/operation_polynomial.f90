!=====================================================================!
! Module for the piecewise polynomials on a line. The line from a to b
! is made of cells of equal length, and on each cell a function is a
! polynomial of one degree. The functions of continuity k join k
! derivatives from cell to cell: k = -1 joins nothing, k = 0 the values,
! and k = 1 the slopes too. So one type has the bases of the finite
! elements, of the finite volumes (degree zero), and of the schemes that
! march and are equal to them.
!
!      continuity  0, degree 2, two cells     1--2--3--4--5
!      continuity -1, degree 1, two cells     1-----2 3-----4.
!
! For k at most zero a function is equal to one at its own node and to
! zero at the others of its cell. The nodes are the points of Gauss and
! Lobatto, or, for k = -1, the points of Gauss. For a higher k the
! numbers of a cell are the derivatives up to k at its first end, each
! times the length of the cell to its order, then the values at inner
! points of Gauss, then the derivatives at its last end. That takes a
! degree of at least 2 k + 1.
!
! A basis states one thing alone: at a point of a cell, the values of
! the functions of that cell, or of a derivative of them. Every law,
! along any coordinate, is assembled from these.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_polynomial

  use iso_fortran_env         , only : dp => real64, int64
  use operation_field         , only : basis, manifold, field, assignment(=)
  use operation_discrete_field, only : discrete_manifold, nodal
  use operation_sparse        , only : sparse

  implicit none

  private
  public :: polynomial, quadrature

  !=====================================================================!
  ! Type that models the piecewise polynomials on a line.
  !=====================================================================!

  type, extends(basis) :: polynomial

     real(dp)              :: first      = 0.0_dp    ! where the line starts
     real(dp)              :: last       = 1.0_dp    ! where the line ends
     integer               :: num_cells  = 1         ! of equal length, where no corner is given
     integer               :: degree     = 1         ! of the functions on each cell
     integer               :: continuity = 0         ! the derivatives that join from cell to cell; -1 for none
     logical               :: is_locked  = .false.   ! whether the basis enriches nothing
     real(dp), allocatable :: corner(:)              ! the ends of the cells, in order, where their lengths differ

   contains

     procedure          :: enrich            => polynomial_enrich
     procedure          :: unisolvent_points => polynomial_unisolvent_points
     procedure          :: number_of_basis_functions
     procedure          :: first_function   ! the first function of a cell
     procedure          :: cell             ! the cell that contains a point
     procedure          :: point            ! of a cell, from its place between -1 and 1
     procedure          :: length           ! of a cell
     procedure          :: has_cells_of     ! whether the cells are those of another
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

    number_of_basis_functions = this % num_cells * (this % degree - this % continuity) + this % continuity + 1

  end function number_of_basis_functions

  !=====================================================================!
  ! The first basis function of a cell. The others of the cell follow
  ! it.
  !=====================================================================!

  pure integer function first_function(this, cell)

    class(polynomial), intent(in) :: this
    integer          , intent(in) :: cell

    first_function = (cell - 1) * (this % degree - this % continuity) + 1

  end function first_function

  !=====================================================================!
  ! The cell that contains a point of the line.
  !=====================================================================!

  pure integer function cell(this, place)

    class(polynomial), intent(in) :: this
    real(dp)         , intent(in) :: place

    if (allocated(this % corner))       cell = count(this % corner <= place)
    if (.not. allocated(this % corner)) cell = int((place - this % first) / (this % last - this % first) * this % num_cells) + 1

    cell = min(max(cell, 1), this % num_cells)

  end function cell

  !=====================================================================!
  ! The length of a cell.
  !=====================================================================!

  pure function length(this, cell)

    class(polynomial), intent(in) :: this
    integer          , intent(in) :: cell
    real(dp)                      :: length

    if (allocated(this % corner))       length = this % corner(cell + 1) - this % corner(cell)
    if (.not. allocated(this % corner)) length = (this % last - this % first) / this % num_cells

  end function length

  !=====================================================================!
  ! The point of a cell, on the line, whose place in the cell is given
  ! from -1 to 1.
  !=====================================================================!

  elemental pure function point(this, cell, place)

    class(polynomial), intent(in) :: this
    integer          , intent(in) :: cell
    real(dp)         , intent(in) :: place
    real(dp)                      :: point

    if (allocated(this % corner))       point = this % corner(cell) + this % length(cell) * 0.5_dp * (place + 1.0_dp)
    if (.not. allocated(this % corner)) point = this % first + this % length(cell) * (cell - 1 + 0.5_dp * (place + 1.0_dp))

  end function point

  !=====================================================================!
  ! Whether the cells of this line are those of another.
  !=====================================================================!

  elemental pure function has_cells_of(this, other)

    class(polynomial), intent(in) :: this, other
    logical                       :: has_cells_of

    has_cells_of = this % num_cells == other % num_cells .and. (allocated(this % corner) .eqv. allocated(other % corner))

    if (has_cells_of .and. allocated(this % corner)) has_cells_of = all(this % corner == other % corner)

  end function has_cells_of

  !=====================================================================!
  ! The nodes of the functions of a cell, on the line from -1 to 1.
  !=====================================================================!

  pure function cell_nodes(this) result(nodes)

    class(polynomial), intent(in) :: this
    real(dp)                      :: nodes(this % degree + 1)
    real(dp)                      :: weights(this % degree + 1)

    call quadrature(nodes, weights, lobatto = this % continuity >= 0)

  end function cell_nodes

  !=====================================================================!
  ! The nodes of all functions, on the line.
  !=====================================================================!

  pure function nodes(this)

    class(polynomial), intent(in) :: this
    real(dp)                      :: nodes(this % number_of_basis_functions())
    integer                       :: element, item

    if (this % continuity > 0) error stop 'nodes: the numbers of a smoother basis are not all values at nodes'

    cells: do element = 1, this % num_cells

       item = this % first_function(element)
       nodes(item:item + this % degree) = this % point(element, this % cell_nodes())

    end do cells

  end function nodes

  !=====================================================================!
  ! The derivative of an order of each function of a cell, at points of
  ! that cell: a row for each point, a column for each function. Each
  ! function is the product of its linear factors, which are multiplied
  ! one by one with all their derivatives. The functions of a higher
  ! continuity are sums of those: a number of the cell, read on each of
  ! them, gives a row of a matrix, whose inverse has the sums.
  !=====================================================================!

  recursive pure function derivative(this, cell, points, order)

    class(polynomial), intent(in) :: this
    integer          , intent(in) :: cell, order
    real(dp)         , intent(in) :: points(:)
    real(dp)                      :: derivative(size(points), this % degree + 1)
    real(dp)                      :: node(this % degree + 1), place(size(points)), product_slope(size(points), 0:order)
    real(dp)                      :: length, sums(this % degree + 1, this % degree + 1), weight(this % degree - 2 * this % continuity - 1)
    type(polynomial)              :: nodal_basis, unit
    type(sparse)                  :: inverse
    integer                       :: column, item, level
    logical                       :: singular

    smooth_basis: if (this % continuity > 0) then

       if (this % degree < 2 * this % continuity + 1) error stop 'polynomial: the degree is below twice the continuity plus one'

       nodal_basis              = this
       nodal_basis % continuity = 0
       unit                     = polynomial(0.0_dp, 1.0_dp, 1, this % degree, 0)

       associate (num_joined => this % continuity + 1)

         ends: do level = 0, this % continuity

            sums(level + 1:level + 1, :)                                                 = unit % derivative(1, [0.0_dp], level)
            sums(this % degree + 1 - this % continuity + level:this % degree + 1 - this % continuity + level, :) = unit % derivative(1, [1.0_dp], level)

         end do ends

         call quadrature(node(num_joined + 1:this % degree + 1 - num_joined), weight)
         sums(num_joined + 1:this % degree + 1 - num_joined, :) = &
              & unit % derivative(1, 0.5_dp * (node(num_joined + 1:this % degree + 1 - num_joined) + 1.0_dp), 0)

       end associate

       call inverse % reserve(size(sums, 2, int64), size(sums, 1, int64), size(sums, kind = int64))

       sum_rows: do item = 1, size(sums, 1)
          sum_columns: do column = 1, size(sums, 2)
             call inverse % add(int(column, int64), int(item, int64), sums(item, column))
          end do sum_columns
       end do sum_rows

       call inverse % complete()
       call inverse % factor(singular)
       derivative = nodal_basis % derivative(cell, points, order)

       combinations: do item = 1, size(points)
          derivative(item, :) = inverse % solve(derivative(item, :))
       end do combinations

       return

    end if smooth_basis

    length = this % length(cell)
    node   = this % cell_nodes()

    if (allocated(this % corner))       place = 2.0_dp * (points - this % corner(cell)) / length - 1.0_dp
    if (.not. allocated(this % corner)) place = 2.0_dp * ((points - this % first) / length - (cell - 1)) - 1.0_dp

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

    roots: do item = 1, num_points

       guess: if (ends) then
          place = -cos(pi * (item - 1) / (num_points - 1))
       else
          place = -cos(pi * (item - 0.25_dp) / (num_points + 0.5_dp))
       end if guess

       steps: do step = 1, 50

          call legendre(merge(num_points - 1, num_points, ends), place, height, slope, curvature)

          correction: if (.not. ends) then
             change = height / slope
          else if (item == 1 .or. item == num_points) then
             change = 0.0_dp
          else
             change = slope / curvature
          end if correction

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

    end do roots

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
  ! Enriches the polynomial family where the basis leaves something out.
  ! The support of the error is the cells whose share exceeds an equal
  ! share. The family enriches there alone, each of those cells halved,
  ! or everywhere, the degree raised by one: of the two, the one that
  ! adds fewer functions. So an error at one place, as that of a kink,
  ! is enriched at that place, and one that is spread over the line is
  ! enriched in order. Shares that are not known are of every cell. A
  ! locked basis enriches nothing.
  !=====================================================================!

  impure function polynomial_enrich(this, share) result(enriched)

    class(polynomial), intent(inout) :: this
    real(dp)         , intent(in)    :: share(:)
    logical                          :: enriched
    logical                          :: in_support(this % num_cells)
    real(dp)         , allocatable   :: corner(:)
    integer                          :: element

    enriched = .not. this % is_locked

    if (.not. enriched) return

    in_support = .true.

    if (size(share) == this % num_cells) in_support = share * this % num_cells > sum(share)

    everywhere: if (count(in_support) * (this % degree - this % continuity) >= this % num_cells) then

       this % degree = this % degree + 1
       return

    end if everywhere

    allocate(corner(0))

    halves: do element = 1, this % num_cells

       corner = [corner, this % point(element, -1.0_dp)]

       if (in_support(element)) corner = [corner, this % point(element, 0.0_dp)]

    end do halves

    this % corner    = [corner, this % last]
    this % num_cells = size(this % corner) - 1

  end function polynomial_enrich

  !=====================================================================!
  ! The unisolvent points of the polynomial family at its current order:
  ! the discrete manifold of its nodes. Those of a sum are the sum of
  ! those of its portions.
  !=====================================================================!

  recursive impure function polynomial_unisolvent_points(this, omega) result(unisolvent_points)

    class(polynomial)      , intent(in)  :: this
    class(manifold)        , intent(in)  :: omega
    class(manifold)        , allocatable :: unisolvent_points
    type(discrete_manifold), allocatable :: points

    allocate(points)
    allocate(nodal :: points % basis)
    allocate(points % omega, source = omega)
    points % omega % orientation = 1
    points % orientation         = omega % orientation

    if (allocated(points % omega % joined)) deallocate(points % omega % joined)
    if (allocated(omega % laws))            points % laws = omega % laws % restriction(points)
    if (allocated(omega % joined))          allocate(points % joined, source = this % unisolvent_points(omega % joined))

    call move_alloc(points, unisolvent_points)

  end function polynomial_unisolvent_points

end module operation_polynomial
