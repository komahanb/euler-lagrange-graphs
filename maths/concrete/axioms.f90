!=====================================================================!
! Decides the axioms of the manifold (operation_field), by the bodies
! of its procedures, and writes their errors as the module that the
! type reads, manifold_axioms. An error that is not zero leaves no kind
! for the integers of a manifold, so the type is not compiled.
!
! An axiom is a statement about every field and every manifold of a
! kind. On a line, with polynomials, its error is a polynomial in the
! ends, and linear in the field. Such a statement is true when it is
! true for each power, on the ends that are unisolvent for its degree:
! as many as decide the polynomial, and no more. So these ends are a
! proof for the polynomials up to the degree here, by any body that
! computes one formula on all of them. For a box and for other formulas
! they are a test.
!
! The ends are whole numbers, so each integral is a whole number over a
! small one, and an error that is not zero cannot be small. So an error
! at round-off is zero. It is counted in steps of 1.0e-12 of the largest
! number of its case, and the count is a whole number.
!
! The program is given the file that it writes the module to.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program axioms

  use iso_fortran_env           , only : dp => real64, int64
  use operation_field           , only : field, manifold, residual
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sin, cos, exp, log, tanh, sqrt, normalized_cosh
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  integer, parameter :: INVERSE = 1, ADJOINT = 2, UNIT = 3, CLOSURE = 4, SUMS = 5, PRODUCTS = 6, SLICES = 7, PLACES = 8, PIECES = 9   ! the place of each axiom in the module

  ! The name of each axiom, a procedure of the manifold
  character(len=*), parameter :: NAME(9) = [character(len=21) :: 'inverse_error', 'adjoint_error', 'unit_error', 'closure_error', 'sum_error', &
       & 'product_error', 'slice_error', 'parametrization_error', 'structure_error']

  integer                  , parameter :: DEGREE   = 4   ! of the fields on a line
  type(continuous_manifold), target    :: space          ! without a law, so without an end
  integer                              :: error(9) = 0, num_cases(9) = 0
  character(len=200)                   :: path

  call get_command_argument(1, path)

  call lines()
  call boxes()
  call solutions()
  call points()
  call functions()
  call write_axioms()

contains

  !=====================================================================!
  ! The line of a coordinate between two ends, with cells.
  !=====================================================================!

  impure function line(axis, first, last, num_cells) result(omega)

    character(len=*), intent(in)  :: axis
    integer         , intent(in)  :: first, last, num_cells
    class(manifold) , allocatable :: omega
    class(field)    , allocatable :: along

    along = space % coordinate(axis)
    omega = space % slice(space % inequality(real(first, dp) - along) + space % inequality(along - real(last, dp)))
    allocate(omega % basis, source = polynomial(real(first, dp), real(last, dp), num_cells, 1, 0))

  end function line

  !=====================================================================!
  ! Records the error of an axiom in one case, counted in steps of
  ! round-off of the largest number of the case. What is not a number is
  ! an error.
  !=====================================================================!

  impure subroutine record(axiom, gap, largest)

    integer , intent(in) :: axiom
    real(dp), intent(in) :: gap, largest
    integer              :: num_steps

    num_steps = huge(1)

    if (gap < 1.0e-4_dp * largest) num_steps = nint(gap / (1.0e-12_dp * largest))

    error(axiom)     = max(error(axiom), num_steps)
    num_cases(axiom) = num_cases(axiom) + 1

  end subroutine record

  !=====================================================================!
  ! The axioms on a line, for its powers up to DEGREE. The ends are
  ! those of a triangle, whole numbers, as many as decide a polynomial
  ! of the degree DEGREE + 1 in the two.
  !=====================================================================!

  impure subroutine lines()

    class(manifold), allocatable, target :: omega, other, parameters
    class(field)   , allocatable         :: time, width, along, power
    integer                              :: before, after, first, last, exponent, other_exponent, cut
    real(dp)                             :: height, length, largest

    starts: do before = 0, DEGREE + 1
       ends: do after = 0, DEGREE + 1 - before

          first      = -before
          last       = after + 1
          length     = real(last - first, dp)
          largest    = real(max(-first, last + 2), dp) ** (DEGREE + 1)
          omega      = line('t', first, last, 3)
          parameters = line('s', 0, 1, 2)
          time       = omega % coordinate('t')
          along      = parameters % coordinate('s')

          powers: do exponent = 0, DEGREE

             power = time ** exponent
             call record(CLOSURE, omega % closure_error(power, time), largest)
             call record(PIECES, omega % structure_error(power), largest)

             other = line('t', last, last + 2, 1)
             call record(SUMS, omega % sum_error(other, power), largest)
             other = line('t', first, last + 1, 1)
             call record(SUMS, omega % sum_error(other, power), largest)

             ! Cut at the quarters, by an equation that rises and by one
             ! that falls
             cuts: do cut = 1, 3

                height = first + cut * length / 4.0_dp
                call record(UNIT, omega % unit_error(power, time - height), largest)
                call record(SLICES, omega % slice_error(power, time - height), largest)
                call record(SLICES, omega % slice_error(power, height - time), largest)

             end do cuts

             ! The places by a line, and by a square
             call record(PLACES, omega % parametrization_error(power, real(first, dp) + length * along), largest)
             call record(PLACES, omega % parametrization_error(power, real(first, dp) + length * along ** 2), largest)

             other = line('x', -1, 2, 2)
             width = other % coordinate('x')

             other_powers: do other_exponent = 0, DEGREE
                call record(PRODUCTS, omega % product_error(other, power, width ** other_exponent), 3 * 2.0_dp ** DEGREE * largest)
             end do other_powers
          end do powers
       end do ends
    end do starts

  end subroutine lines

  !=====================================================================!
  ! The axioms on a plate and on a box, for the products of the powers
  ! up to 2. A line that is before another reverses its orientation,
  ! which no line alone shows.
  !=====================================================================!

  impure subroutine boxes()

    class(manifold), allocatable, target :: first, second, third, plate, box, other, square
    class(field)   , allocatable         :: time, width, height, along, across, power
    integer                              :: item, exponent(3)
    real(dp)       , parameter           :: LARGEST = 216.0_dp   ! the volume, 6, times the squares of the farthest ends

    first  = line('t', 0, 1, 2)
    second = line('x', -1, 2, 3)
    third  = line('y', 1, 3, 2)
    plate  = first * second
    box    = plate * third
    other  = line('t', 1, 3, 1) * second
    square = line('s', 0, 1, 1) * line('r', 0, 1, 1)
    time   = box % coordinate('t')
    width  = box % coordinate('x')
    height = box % coordinate('y')
    along  = square % coordinate('s')
    across = square % coordinate('r')

    powers: do item = 0, 26

       exponent = [mod(item, 3), mod(item / 3, 3), item / 9]
       power    = time ** exponent(1) * width ** exponent(2) * height ** exponent(3)
       call record(CLOSURE, box % closure_error(power, time), LARGEST)
       call record(CLOSURE, box % closure_error(power, width), LARGEST)
       call record(CLOSURE, box % closure_error(power, height), LARGEST)
       call record(SLICES, box % slice_error(power, time - 0.5_dp), LARGEST)
       call record(SLICES, box % slice_error(power, 0.5_dp - width), LARGEST)
       call record(SLICES, box % slice_error(power, height - 1.5_dp), LARGEST)
       call record(PIECES, box % structure_error(power), LARGEST)

       if (exponent(3) > 0) cycle powers

       call record(CLOSURE, plate % closure_error(power, time), LARGEST)
       call record(CLOSURE, plate % closure_error(power, width), LARGEST)
       call record(SLICES, plate % slice_error(power, width - 0.5_dp), LARGEST)
       call record(PIECES, plate % structure_error(power), LARGEST)
       call record(SUMS, plate % sum_error(other, power), LARGEST)
       call record(PRODUCTS, plate % product_error(third, power, height ** 2), LARGEST)

       ! The places across a side move with the place along the other
       call record(PLACES, plate % parametrization_error(power, along, 3.0_dp * (across + along * across * (1.0_dp - across) / 2.0_dp) - 1.0_dp), LARGEST)

    end do powers

  end subroutine boxes

  !=====================================================================!
  ! The axioms of a basis, for the solutions that it contains: the
  ! powers of the coordinate up to its degree, given by a law.
  !=====================================================================!

  impure subroutine solutions()

    class(manifold)  , allocatable, target :: omega, points
    class(field)     , allocatable         :: time, state, solution, other_solution, nodal_field, objective
    class(residual)  , allocatable         :: law
    class(lagrangian), allocatable         :: problem
    integer                                :: order, exponent, other_exponent

    orders: do order = 1, 4

       omega = line('t', -1, 2, 3)
       deallocate(omega % basis)
       allocate(omega % basis, source = polynomial(-1.0_dp, 2.0_dp, 3, order, 0))
       points    = omega % basis % unisolvent_points(omega)
       time      = omega % coordinate('t')
       state     = omega % field('u')
       objective = integral(state ** 2, omega)
       problem   = objective + omega % field('lambda') * omega % residual(state - time)
       solution  = problem % fields()

       powers: do exponent = 0, order

          law = omega % residual(state - time ** exponent)
          call law % provide_values(solution)
          nodal_field = solution % restriction(points)
          call record(INVERSE, omega % inverse_error(nodal_field), 2.0_dp ** 9)

          ! The basis contains this power, and its length is known
          call record(INVERSE, abs(omega % inner_product(solution, solution) - (2.0_dp ** (2 * exponent + 1) + 1.0_dp) / (2 * exponent + 1)), 2.0_dp ** 9)

          other_powers: do other_exponent = 0, order

             other_solution = solution
             law            = omega % residual(state - time ** other_exponent)
             call law % provide_values(other_solution)
             call record(ADJOINT, omega % adjoint_error(other_solution, nodal_field), 2.0_dp ** 9)

          end do other_powers
       end do powers
    end do orders

  end subroutine solutions

  !=====================================================================!
  ! The axioms on the points of a line, for its powers up to DEGREE. The
  ! points ask the line, so one line and one cut are enough.
  !=====================================================================!

  impure subroutine points()

    class(manifold), allocatable, target :: omega, nodes, next, next_nodes, other, other_nodes, parameters, parameter_nodes
    class(field)   , allocatable         :: time, width, along, power, nodal_time, nodal_place
    integer                              :: exponent

    omega           = line('t', -1, 2, 3)
    next            = line('t', 2, 3, 1)
    other           = line('x', 0, 2, 2)
    parameters      = line('s', 0, 1, 2)
    nodes           = omega % basis % unisolvent_points(omega)
    next_nodes      = next % basis % unisolvent_points(next)
    other_nodes     = other % basis % unisolvent_points(other)
    parameter_nodes = parameters % basis % unisolvent_points(parameters)
    time            = omega % coordinate('t')
    width           = other % coordinate('x')
    along           = parameters % coordinate('s')
    nodal_time      = nodes % coordinate('t')
    nodal_place     = 3.0_dp * parameter_nodes % coordinate('s') - 1.0_dp

    powers: do exponent = 0, DEGREE

       power = time ** exponent
       call record(UNIT, nodes % unit_error(power, time - 1.0_dp), 3.0_dp ** DEGREE)
       call record(CLOSURE, nodes % closure_error(power, time), 3.0_dp ** DEGREE)
       call record(PIECES, nodes % structure_error(power), 3.0_dp ** DEGREE)
       call record(SLICES, nodes % slice_error(power, time - 1.0_dp), 3.0_dp ** DEGREE)
       call record(PLACES, nodes % parametrization_error(power, nodal_place), 3.0_dp ** DEGREE)
       call record(PRODUCTS, nodes % product_error(other_nodes, power, width), 3.0_dp ** DEGREE)
       call record(SUMS, nodes % sum_error(next_nodes, power), 3.0_dp ** DEGREE)

    end do powers

  end subroutine points

  !=====================================================================!
  ! The closure for the functions of a coordinate: the integral of the
  ! slope of each is its value at the end less that at the start. This
  ! is a test, and not a proof, since no number of points decides it.
  !=====================================================================!

  impure subroutine functions()

    class(manifold), allocatable, target :: omega
    class(field)   , allocatable         :: time, power

    omega = line('t', 1, 3, 4)
    time  = omega % coordinate('t')
    power = sin(time)
    call record(CLOSURE, omega % closure_error(power, time), 1.0_dp)
    power = cos(time)
    call record(CLOSURE, omega % closure_error(power, time), 1.0_dp)
    power = exp(time)
    call record(CLOSURE, omega % closure_error(power, time), 20.0_dp)
    power = log(time)
    call record(CLOSURE, omega % closure_error(power, time), 1.0_dp)
    power = tanh(time)
    call record(CLOSURE, omega % closure_error(power, time), 1.0_dp)
    power = sqrt(time)
    call record(CLOSURE, omega % closure_error(power, time), 1.0_dp)
    power = 1.0_dp / (1.0_dp + time ** 2)
    call record(CLOSURE, omega % closure_error(power, time), 1.0_dp)
    power = normalized_cosh(time)
    call record(CLOSURE, omega % closure_error(power, time), 10.0_dp)

  end subroutine functions

  !=====================================================================!
  ! Writes the errors as the module that the type of the manifold reads,
  ! and states which axiom is false.
  !=====================================================================!

  impure subroutine write_axioms()

    integer :: file, item

    table: do item = 1, size(NAME)
       print '(a, a, i6, a, i0)', merge(' TRUE  : ', ' FALSE : ', error(item) == 0 .and. num_cases(item) > 0), NAME(item), num_cases(item), ' cases, error ', error(item)
    end do table

    if (len_trim(path) == 0) return

    open(newunit = file, file = trim(path), action = 'write', status = 'replace')
    write(file, '(a)') 'module manifold_axioms', '  implicit none'
    write(file, '(a, *(i0, :, ", "))', advance = 'no') '  integer, parameter :: axiom_error(9) = [', merge(error, huge(1), num_cases > 0)
    write(file, '(a)') ']', 'end module manifold_axioms'
    close(file)

  end subroutine write_axioms

end program axioms
