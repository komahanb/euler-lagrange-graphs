!=====================================================================!
! A field in a basis, and the reading of the design at a site.
!
! A field in a basis is a sum over the functions of a tensor basis of
! splines, each times a coefficient, the coefficient a design
! coordinate or a number:
!
!      f(X) = sum_k N_k(X) c_k,     N_k = N_i(x_a) M_j(x_b) ...
!
! along one, two or three coordinates of the manifold, the knots stated
! in the coordinate's own units, with a derivative of an order along
! each. At a site X only (p_a + 1)(p_b + 1).. functions are not zero, so
! that f(X) is a sparse inner product, the row of the functions at X
! times the coefficients.
!
! The fields a program states are interned: a field is numbered by its
! value, so that two expressions that read the same field read one
! number, and an expression copied, joined or differentiated keeps
! the numbers of its fields with its leaves. A field's leaf is a design
! leaf numbered minus the field's number.
!
! The reading of the design at a site. The inputs a law reads at a
! site are the design coordinates, the first designs of them, and the
! values of its fields there, one each after them:
!
!      z = R(X) s        z_d = s_d,  d <= designs       (a unit row)
!                        z_(designs + f) = sum_k N_k(X) c_k(s)
!
! R(X) is a sparse linear map of the design, affine where a
! coefficient is a number. The three products of evaluation are
!
!      inputs         z  = R(X) s           the value
!      input_terms    z  = R(X) s           on the jets of the design
!      returned       g  = R(X)^T g_z       the partial in the design
!
! the jets of the inputs, the tangent along a direction of the design,
! being R(X) on the jets of s: the same rows.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_design_reading

  use util_precision       , only : dp
  use util_derivative_terms, only : derivative_terms, operator(+), operator(*)
  use util_spline_basis    , only : span_containing, basis_derivatives

  implicit none

  private

  public :: design_reading, stated_field, field_derivative, field_partial, field_coordinates, field_designs
  public :: field_reads_design, field_reads_coordinate, field_degree, field_knots

  ! the most functions not zero at a site, (p + 1) per axis over three
  ! axes, and the highest degree along an axis
  integer, parameter :: MAX_DEGREE = 5, MAX_LIVE = (MAX_DEGREE + 1)**3

  !-------------------------------------------------------------------!
  ! Type that models one field in a basis, as stated: along each of
  ! its axes the degree, the coordinate, the order of the derivative
  ! and the knots, knot(first(a):first(a + 1) - 1); per coefficient,
  ! the first axis outer, its design coordinate or zero, and the number
  ! where it is zero
  !-------------------------------------------------------------------!

  type :: basis_field

     integer               :: axes = 0
     integer               :: degree(3) = 0, coordinate(3) = 0, order(3) = 0, functions(3) = 1
     integer               :: first(4) = 1
     real(dp), allocatable :: knot(:)
     integer , allocatable :: design(:)
     real(dp), allocatable :: number(:)

  end type basis_field

  !-------------------------------------------------------------------!
  ! Type that models the reading of the design at a site: the design
  ! coordinates read, each a unit row, and the fields read after them,
  ! by number
  !-------------------------------------------------------------------!

  type :: design_reading

     integer, allocatable :: design(:)
     integer, allocatable :: field(:)

   contains

     procedure :: num_inputs
     procedure :: slot
     procedure :: inputs
     procedure :: input_terms
     procedure :: returned
     procedure :: add_returned
     procedure :: design_slot
     procedure :: position_partials
     procedure :: merged
     procedure :: matches
     procedure :: reads_fields
     procedure :: in_place

  end type design_reading

  interface design_reading
     module procedure create_reading
  end interface design_reading

  ! the fields stated, numbered from one in the order stated
  type(basis_field), allocatable, save :: stated(:)

contains

  !===================================================================!
  ! Returns the number of the field in a basis: along each axis a the
  ! degree, the coordinate read, the order of the derivative and the
  ! knots, knot(first(a):first(a + 1) - 1); per coefficient its design
  ! coordinate, zero for a number, and the number. The same field
  ! stated again returns the number it was given.
  !===================================================================!

  integer function stated_field(degree, coordinate, order, knot, first, design, number) result(id)

    integer , intent(in) :: degree(:), coordinate(:), order(:), first(:)
    real(dp), intent(in) :: knot(:)
    integer , intent(in) :: design(:)
    real(dp), intent(in) :: number(:)

    type(basis_field) :: f
    integer           :: a

    f % axes = size(degree)
    if (f % axes < 1 .or. f % axes > 3) error stop 'operation_design_reading: a field in a basis is along one, &
         &two or three coordinates'
    if (size(coordinate) /= f % axes .or. size(order) /= f % axes .or. size(first) /= f % axes + 1) &
         & error stop 'operation_design_reading: one coordinate, order and knot range per axis'
    if (size(design) /= size(number)) error stop 'operation_design_reading: one design coordinate or number &
         &per coefficient'
    f % degree(1:f % axes)     = degree
    f % coordinate(1:f % axes) = coordinate
    f % order(1:f % axes)      = order
    f % first(1:f % axes + 1)  = first
    f % knot                   = knot
    do a = 1, f % axes
       f % functions(a) = first(a + 1) - first(a) - degree(a) - 1
       if (f % functions(a) < 1) error stop 'operation_design_reading: an axis of a basis has one function at least'
       if (degree(a) < 0 .or. degree(a) > MAX_DEGREE) error stop 'operation_design_reading: the degree of an axis &
            &of a basis is from zero to MAX_DEGREE'
    end do
    if (product(f % functions) /= size(design)) &
         & error stop 'operation_design_reading: one coefficient per function of the basis'
    f % design = design
    f % number = merge(0.0_dp, number, design > 0)

    if (.not. allocated(stated)) allocate(stated(0))
    do id = 1, size(stated)
       if (same_field(stated(id), f)) return
    end do
    stated = [stated, f]
    id = size(stated)

  end function stated_field

  !===================================================================!
  ! Returns the field's derivative along the coordinate given: the
  ! same field of one order more along the axis that reads it; zero
  ! where no axis reads the coordinate. Invalid input: an order past
  ! the degree, whose derivative is a measure at the knots, not a
  ! function, as the derivative of a unit step is
  !===================================================================!

  integer function field_derivative(id, coordinate) result(derived)

    integer, intent(in) :: id, coordinate

    type(basis_field) :: f
    integer           :: a, along

    f     = stated(id)
    along = 0
    do a = 1, f % axes
       if (f % coordinate(a) == coordinate) along = a
    end do
    derived = 0
    if (along == 0) return
    f % order(along) = f % order(along) + 1
    if (f % order(along) > f % degree(along)) error stop 'operation_design_reading: the derivative of a field in &
         &a basis past its degree is a measure at the knots, not a function'
    derived = stated_field(f % degree(1:f % axes), f % coordinate(1:f % axes), f % order(1:f % axes), f % knot, &
         & f % first(1:f % axes + 1), f % design, f % number)

  end function field_derivative

  !===================================================================!
  ! Returns the field's partial in the design coordinate given: the
  ! same basis with the number one on the coefficients that are that
  ! coordinate and zero on every other; zero where none is
  !===================================================================!

  integer function field_partial(id, design) result(derived)

    integer, intent(in) :: id, design

    type(basis_field) :: f

    f       = stated(id)
    derived = 0
    if (.not. any(f % design == design)) return
    f % number = merge(1.0_dp, 0.0_dp, f % design == design)
    f % design = 0
    derived = stated_field(f % degree(1:f % axes), f % coordinate(1:f % axes), f % order(1:f % axes), f % knot, &
         & f % first(1:f % axes + 1), f % design, f % number)

  end function field_partial

  !===================================================================!
  ! Returns the coordinates the field reads, one per axis
  !===================================================================!

  pure function field_coordinates(id) result(coordinates)
    integer, intent(in)  :: id
    integer, allocatable :: coordinates(:)
    coordinates = stated(id) % coordinate(1:stated(id) % axes)
  end function field_coordinates

  !===================================================================!
  ! Returns the highest design coordinate among the field's
  ! coefficients, zero where every one is a number
  !===================================================================!

  pure integer function field_designs(id) result(designs)
    integer, intent(in) :: id
    designs = maxval([0, stated(id) % design])
  end function field_designs

  !===================================================================!
  ! Returns whether a coefficient of the field is the design coordinate
  ! given
  !===================================================================!

  pure logical function field_reads_design(id, design) result(reads)
    integer, intent(in) :: id, design
    reads = any(stated(id) % design == design)
  end function field_reads_design

  !===================================================================!
  ! Returns whether an axis of the field reads the coordinate given
  !===================================================================!

  pure logical function field_reads_coordinate(id, coordinate) result(reads)
    integer, intent(in) :: id, coordinate
    reads = any(stated(id) % coordinate(1:stated(id) % axes) == coordinate)
  end function field_reads_coordinate

  !===================================================================!
  ! Returns the field's degree as a polynomial in the coordinate on
  ! each span between its knots: the degree less the order of the
  ! derivative along the axis that reads it, zero where none does
  !===================================================================!

  pure integer function field_degree(id, coordinate) result(degree)
    integer, intent(in) :: id, coordinate
    integer :: a
    degree = 0
    do a = 1, stated(id) % axes
       if (stated(id) % coordinate(a) == coordinate) degree = max(0, stated(id) % degree(a) - stated(id) % order(a))
    end do
  end function field_degree

  !===================================================================!
  ! Returns the values of the coordinate at which the field's pieces
  ! join: the distinct knots of the axis that reads it within its
  ! domain, none where no axis does
  !===================================================================!

  pure function field_knots(id, coordinate) result(at)
    integer , intent(in)  :: id, coordinate
    real(dp), allocatable :: at(:)
    integer :: a, k
    allocate(at(0))
    do a = 1, stated(id) % axes
       if (stated(id) % coordinate(a) /= coordinate) cycle
       associate (knot => stated(id) % knot(stated(id) % first(a):stated(id) % first(a + 1) - 1), &
            &     p => stated(id) % degree(a))
         do k = p + 2, size(knot) - p - 1
            if (knot(k) > knot(k - 1)) at = [at, knot(k)]
         end do
       end associate
    end do
  end function field_knots

  !===================================================================!
  ! Creates the reading of the design coordinates and of the fields
  ! given after them
  !===================================================================!

  pure function create_reading(design, field) result(this)
    integer, intent(in)  :: design(:), field(:)
    type(design_reading) :: this
    this % design = design
    this % field  = field
  end function create_reading

  !===================================================================!
  ! Returns the count of the inputs at a site, the design coordinates
  ! read and then the fields
  !===================================================================!

  pure integer function num_inputs(this)
    class(design_reading), intent(in) :: this
    num_inputs = size(this % design) + size(this % field)
  end function num_inputs

  !===================================================================!
  ! Returns the input at which the field of the number given is read
  !===================================================================!

  pure integer function slot(this, id)
    class(design_reading), intent(in) :: this
    integer              , intent(in) :: id
    slot = findloc(this % field, id, 1)
    if (slot == 0) error stop 'operation_design_reading: a field is read that the reading does not hold'
    slot = size(this % design) + slot
  end function slot

  !===================================================================!
  ! Returns the input at which the design coordinate given is read
  !===================================================================!

  pure integer function design_slot(this, design) result(slot)
    class(design_reading), intent(in) :: this
    integer              , intent(in) :: design
    slot = findloc(this % design, design, 1)
    if (slot == 0) error stop 'operation_design_reading: a design coordinate is read that the reading does not hold'
  end function design_slot

  !===================================================================!
  ! Returns the reading of the design coordinates of either and of the
  ! fields of both, those of this first, in their order
  !===================================================================!

  pure function merged(this, other) result(both)
    class(design_reading), intent(in) :: this
    type(design_reading) , intent(in) :: other
    type(design_reading)              :: both
    integer :: f
    both % design = this % design
    do f = 1, size(other % design)
       if (.not. any(both % design == other % design(f))) both % design = [both % design, other % design(f)]
    end do
    both % field = this % field
    do f = 1, size(other % field)
       if (.not. any(both % field == other % field(f))) both % field = [both % field, other % field(f)]
    end do
  end function merged

  !===================================================================!
  ! Returns whether the two form the same inputs at a site in one order
  !===================================================================!

  pure logical function matches(this, other)
    class(design_reading), intent(in) :: this
    type(design_reading) , intent(in) :: other
    matches = size(this % design) == size(other % design) .and. size(this % field) == size(other % field)
    if (matches) matches = all(this % design == other % design) .and. all(this % field == other % field)
  end function matches

  !===================================================================!
  ! Returns whether a field in a basis is read, the inputs then not
  ! the design coordinates alone
  !===================================================================!

  pure logical function reads_fields(this)
    class(design_reading), intent(in) :: this
    reads_fields = .false.
    if (allocated(this % field)) reads_fields = size(this % field) > 0
  end function reads_fields

  !===================================================================!
  ! Returns whether the inputs are the first design coordinates
  ! themselves, in order, and no field: R the identity on them, so
  ! that the design is read in place
  !===================================================================!

  pure logical function in_place(this)
    class(design_reading), intent(in) :: this
    integer :: k
    in_place = .not. this % reads_fields()
    if (in_place) in_place = all(this % design == [(k, k = 1, size(this % design))])
  end function in_place

  !===================================================================!
  ! Returns the inputs at the position, z = R(X) s: the design
  ! coordinates and each field's sparse inner product
  !===================================================================!

  pure function inputs(this, design, position, linear) result(z)

    class(design_reading), intent(in) :: this
    real(dp)             , intent(in) :: design(:)
    real(dp)             , intent(in), optional :: position(:)
    ! the linear part alone, a direction of the design: the numbers,
    ! the affine part, are not added
    logical              , intent(in), optional :: linear
    real(dp)                          :: z(size(this % design) + size(this % field))

    logical :: affine

    integer  :: columns(MAX_LIVE), n
    real(dp) :: weights(MAX_LIVE)
    integer               :: f, k

    integer :: m
    m = size(this % design)
    if (m > 0) then
       if (size(design) < maxval(this % design)) error stop 'operation_design_reading: missing design values'
    end if
    affine = .true.
    if (present(linear)) affine = .not. linear
    z(1:m) = design(this % design)
    do f = 1, size(this % field)
       call row(stated(this % field(f)), position, columns, weights, n)
       z(m + f) = 0.0_dp
       do k = 1, n
          associate (c => stated(this % field(f)) % design(columns(k)))
            if (c > 0) then
               z(m + f) = z(m + f) + weights(k) * design(c)
            else if (affine) then
               z(m + f) = z(m + f) + weights(k) * stated(this % field(f)) % number(columns(k))
            end if
          end associate
       end do
    end do

  end function inputs

  !===================================================================!
  ! Returns the inputs at the position on the jets of the design: each
  ! field's sparse inner product of the jets of its coefficients
  !===================================================================!

  pure function input_terms(this, design, position) result(z)

    class(design_reading) , intent(in) :: this
    type(derivative_terms), intent(in) :: design(:)
    real(dp)              , intent(in), optional :: position(:)
    type(derivative_terms), allocatable :: z(:)

    integer  :: columns(MAX_LIVE), n
    real(dp) :: weights(MAX_LIVE)
    real(dp)              :: constant
    integer               :: f, k

    integer :: m
    m = size(this % design)
    if (size(design) < max(maxval([0, this % design]), 1)) error stop 'operation_design_reading: missing design values'
    allocate(z(this % num_inputs()))
    z(1:m) = design(this % design)
    do f = 1, size(this % field)
       call row(stated(this % field(f)), position, columns, weights, n)
       constant = 0.0_dp
       z(m + f) = derivative_terms(0.0_dp, design(1))
       do k = 1, n
          associate (c => stated(this % field(f)) % design(columns(k)))
            if (c > 0) then
               z(m + f) = z(m + f) + weights(k) * design(c)
            else
               constant = constant + weights(k) * stated(this % field(f)) % number(columns(k))
            end if
          end associate
       end do
       z(m + f) = z(m + f) + derivative_terms(constant, design(1))
    end do

  end function input_terms

  !===================================================================!
  ! Returns the partial in the design coordinates of a quantity whose
  ! partials in the inputs at the position are given, g = R(X)^T g_z,
  ! over the first designs coordinates
  !===================================================================!

  pure function returned(this, partial, position, designs) result(g)

    class(design_reading), intent(in) :: this
    real(dp)             , intent(in) :: partial(:)
    real(dp)             , intent(in), optional :: position(:)
    integer              , intent(in) :: designs
    real(dp)                          :: g(designs)

    g = 0.0_dp
    call this % add_returned(g, 1.0_dp, partial, position)

  end function returned

  !===================================================================!
  ! Adds to the total over the design coordinates the weight times the
  ! partial in them of a quantity whose partials in the inputs at the
  ! position are given, total += w R(X)^T g_z: a unit row's input
  ! returned to its coordinate, each field's partial scattered to its
  ! coefficients that are design coordinates, the columns the row
  ! reads alone
  !===================================================================!

  pure subroutine add_returned(this, total, weight, partial, position)

    class(design_reading), intent(in)    :: this
    real(dp)             , intent(inout) :: total(:)
    real(dp)             , intent(in)    :: weight, partial(:)
    real(dp)             , intent(in), optional :: position(:)

    integer  :: columns(MAX_LIVE), n
    real(dp) :: weights(MAX_LIVE)
    integer  :: f, k, m

    m = size(this % design)
    do k = 1, m
       if (this % design(k) <= size(total)) total(this % design(k)) = total(this % design(k)) + weight * partial(k)
    end do
    do f = 1, size(this % field)
       if (partial(m + f) == 0.0_dp) cycle
       call row(stated(this % field(f)), position, columns, weights, n)
       do k = 1, n
          associate (c => stated(this % field(f)) % design(columns(k)))
            if (c > 0 .and. c <= size(total)) total(c) = total(c) + weight * weights(k) * partial(m + f)
          end associate
       end do
    end do

  end subroutine add_returned

  !===================================================================!
  ! Returns the partials in the coordinates of the position, of the
  ! sum over the fields of each field's partial given times the field:
  ! each field's slope along each of its axes, the row of the
  ! derivative of one order more along that axis
  !===================================================================!

  pure function position_partials(this, design, partial, position) result(g)

    class(design_reading), intent(in) :: this
    real(dp)             , intent(in) :: design(:), partial(:), position(:)
    real(dp)                          :: g(size(position))

    integer  :: columns(MAX_LIVE), n
    real(dp) :: weights(MAX_LIVE)
    real(dp)              :: slope
    integer               :: f, a, k

    g = 0.0_dp
    do f = 1, size(this % field)
       if (partial(size(this % design) + f) == 0.0_dp) cycle
       associate (b => stated(this % field(f)))
         do a = 1, b % axes
            if (b % order(a) + 1 > b % degree(a)) cycle
            call row(b, position, columns, weights, n, a)
            slope = 0.0_dp
            do k = 1, n
               if (b % design(columns(k)) > 0) then
                  slope = slope + weights(k) * design(b % design(columns(k)))
               else
                  slope = slope + weights(k) * b % number(columns(k))
               end if
            end do
            g(b % coordinate(a)) = g(b % coordinate(a)) + slope * partial(size(this % design) + f)
         end do
       end associate
    end do

  end function position_partials

  !===================================================================!
  ! Returns the row of the field at the position: the coefficients of
  ! the functions not zero there, the first axis outer, and each
  ! function's value, the product of its axes' derivatives of the
  ! orders stated
  !===================================================================!

  pure subroutine row(f, position, columns, weights, n, steeper)

    type(basis_field), intent(in)           :: f
    real(dp)         , intent(in), optional :: position(:)
    integer          , intent(out)          :: columns(MAX_LIVE)
    real(dp)         , intent(out)          :: weights(MAX_LIVE)
    ! the count of functions not zero at the position
    integer          , intent(out)          :: n
    ! the axis along which the derivative is of one order more
    integer          , intent(in), optional :: steeper

    real(dp) :: along(0:MAX_DEGREE, 3), u
    integer  :: a, span, live(3), j1, j2, j3, low(3), stride(3), o

    if (.not. present(position)) error stop 'operation_design_reading: a field in a basis is read at a position'
    along = 0.0_dp
    along(0, :) = 1.0_dp
    live = 1
    low  = 0
    do a = 1, f % axes
       if (f % coordinate(a) > size(position)) error stop 'operation_design_reading: a field in a basis reads a &
            &coordinate the position does not have'
       u = position(f % coordinate(a))
       o = f % order(a)
       if (present(steeper)) o = o + merge(1, 0, steeper == a)
       associate (knot => f % knot(f % first(a):f % first(a + 1) - 1), p => f % degree(a))
         span = span_containing(p, knot, u)
         block
           real(dp) :: ders(0:o, 0:p)
           ders = basis_derivatives(p, knot, span, u, o)
           along(0:p, a) = ders(o, :)
         end block
         live(a) = p + 1
         low(a)  = span - p
       end associate
    end do
    stride = 1
    do a = f % axes - 1, 1, -1
       stride(a) = stride(a + 1) * f % functions(a + 1)
    end do
    n = 0
    do j1 = 0, live(1) - 1
       do j2 = 0, live(2) - 1
          do j3 = 0, live(3) - 1
             n = n + 1
             columns(n) = (low(1) + j1) * stride(1) + (low(2) + j2) * stride(2) + (low(3) + j3) * stride(3) + 1
             weights(n) = along(j1, 1) * along(j2, 2) * along(j3, 3)
          end do
       end do
    end do

  end subroutine row

  !===================================================================!
  ! Returns whether two fields are stated alike
  !===================================================================!

  pure logical function same_field(a, b)
    type(basis_field), intent(in) :: a, b
    same_field = a % axes == b % axes .and. all(a % degree == b % degree) .and. all(a % coordinate == b % coordinate) &
         & .and. all(a % order == b % order) .and. all(a % first == b % first) .and. size(a % knot) == size(b % knot)
    if (.not. same_field) return
    same_field = all(a % knot == b % knot) .and. size(a % design) == size(b % design)
    if (.not. same_field) return
    same_field = all(a % design == b % design) .and. all(a % number == b % number)
  end function same_field

end module operation_design_reading
