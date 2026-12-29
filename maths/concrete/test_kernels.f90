!=====================================================================!
! Tests of the quadrature, of the piecewise polynomials, and of the
! direct solve of an indefinite sparse matrix.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_kernels

  use iso_fortran_env     , only : dp => real64, int64
  use operation_polynomial, only : polynomial, quadrature
  use operation_sparse    , only : sparse

  implicit none

  type(polynomial)              :: basis
  type(sparse)                  :: matrix
  real(dp)                      :: points(5), weights(5), places(3), value(3), slope(3), curvature(3)
  real(dp)                      :: error(5), start, finish
  real(dp)        , allocatable :: node(:), right(:), solution(:), exact(:)
  integer                       :: first, cell, width, row, column, item, law
  logical                       :: singular

  call quadrature(points, weights)
  error(1) = abs(sum(weights * points ** 8) - 2.0_dp / 9)
  call quadrature(points, weights, lobatto = .true.)
  error(2) = abs(sum(weights * points ** 6) - 2.0_dp / 7)
  print '(a, 2es9.1)', ' the points of Gauss, and of Lobatto', error(1:2)

  ! x**5 is in a basis of degree 5, with its derivatives
  basis     = polynomial(1.0_dp, 3.0_dp, 4, 5, 0)
  node      = basis % nodes()
  places    = [1.6_dp, 1.75_dp, 1.9_dp]
  cell      = basis % cell(places(2))
  first     = basis % first_function(cell)
  value     = matmul(basis % derivative(cell, places, 0), node(first:first + 5) ** 5)
  slope     = matmul(basis % derivative(cell, places, 1), node(first:first + 5) ** 5)
  curvature = matmul(basis % derivative(cell, places, 2), node(first:first + 5) ** 5)
  error(3)  = maxval(abs(value - places ** 5))
  error(4)  = maxval(abs(slope - 5 * places ** 4))
  error(5)  = maxval(abs(curvature - 20 * places ** 3))
  print '(a, 3es9.1)', ' x**5, its slope and its curvature  ', error(3:5)

  if (any(error > 1.0e-10_dp)) error stop ' FAIL : the quadrature or the polynomials'

  ! The matrix of a grid, with a block of zeros for its laws
  grids: do width = 40, 80, 40

     call matrix % reserve(int(width * width + width, int64), int(width * width + width, int64), int(7 * width * width, int64))

     lines: do column = 1, width
        line_places: do row = 1, width

           item = (column - 1) * width + row
           call matrix % add(int(item, int64), int(item, int64), 4.0_dp)

           if (row < width)    call couple(item, item + 1, -1.0_dp)
           if (column < width) call couple(item, item + width, -1.0_dp)

        end do line_places

        law = width * width + column
        call couple((column - 1) * width + 1, law, 1.0_dp)

     end do lines

     call test_solve('of a grid         ')

  end do grids

  ! A matrix of whole numbers, whose elimination gives entries that are
  ! zero exactly, which the factor leaves out
  whole_numbers: do width = 40, 120, 40

     call matrix % reserve(int(width, int64), int(width, int64), int(2 * width * width, int64))

     whole_columns: do column = 1, width

        call matrix % add(int(column, int64), int(column, int64), real(2 + mod(column, 2), dp))

        whole_rows: do row = 1, column - 1
           if (mod(row * row + column + row * column, 11) == 0) call couple(row, column, real(1 - 2 * mod(row + column, 2), dp))
        end do whole_rows
     end do whole_columns

     call test_solve('of whole numbers  ')

  end do whole_numbers

  print '(a)', ' PASS : the quadrature, the polynomials and the direct solve'

contains

  !=====================================================================!
  ! Solves by the matrix with a right side whose solution is known.
  !=====================================================================!

  impure subroutine test_solve(name)

    character(len=*), intent(in) :: name

    call matrix % complete()
    exact = [(sin(0.1_dp * item), item = 1, matrix % num_rows)]
    right = matrix % product(exact)
    call cpu_time(start)
    call matrix % factor(singular)

    if (singular) error stop ' FAIL : a matrix is singular'

    solution = matrix % solve(right)
    call cpu_time(finish)
    print '(3a, i7, a, es9.1, a, f7.2, a)', ' matrix ', name, ' rows', matrix % num_rows, ' error', maxval(abs(solution - exact)), ' time', finish - start, ' s'

    if (maxval(abs(solution - exact)) > 1.0e-12_dp) error stop ' FAIL : the direct solve'

  end subroutine test_solve

  !=====================================================================!
  ! Adds one weight at the place (left, right) and at (right, left).
  !=====================================================================!

  impure subroutine couple(left, right, weight)

    integer , intent(in) :: left, right
    real(dp), intent(in) :: weight

    call matrix % add(int(left, int64), int(right, int64), weight)
    call matrix % add(int(right, int64), int(left, int64), weight)

  end subroutine couple

end program test_kernels
