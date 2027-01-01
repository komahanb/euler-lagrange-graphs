!=====================================================================!
! Tests the integrals of a Lagrangian on several coordinates, against
! exact answers: a membrane on a square, a design found by least
! squares, and an objective whose two integrals are over two lines.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_lagrangian

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold, residual, assignment(=)
  use operation_lagrangian      , only : lagrangian, assignment(=)
  use operation_field_functions , only : integral, exponential => exp, sine => sin, cosine => cos
  use operation_continuous_field, only : continuous_manifold
  use operation_polynomial      , only : polynomial

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp)   ! the half of the turn
  integer             :: degree, level
  real(dp)            :: error(3), order

  print '(a)', ' membrane on a square, the errors of the height'

  degrees: do degree = 1, 4
     levels: do level = 1, 3
        error(level) = membrane_error([degree, degree], [2 ** level, 2 ** level])
     end do levels

     order = log(error(2) / error(3)) / log(2.0_dp)
     print '(a, i2, 3es10.2, a, f5.2)', '  degree', degree, error, ' order', order

     if (order < degree + 0.8_dp) error stop ' FAIL : the order of the membrane'

  end do degrees

  ! The height turns twice as fast along y as along x, so half as many
  ! cells along x are enough, and so is one degree less where the cells
  ! along x are fine
  error(1) = membrane_error([3, 3], [8, 8])
  error(2) = membrane_error([3, 3], [4, 8])
  error(3) = membrane_error([2, 3], [16, 4])
  print '(a, 3es10.2)', ' with other cells and another degree along x', error

  if (error(2) > 2.0_dp * error(1))                       error stop ' FAIL : the cells of each factor'
  if (error(3) > 2.0_dp * membrane_error([3, 3], [4, 4])) error stop ' FAIL : the degree of each factor'

  error(:2) = [design_error(.false.), design_error(.true.)]
  print '(a, 2es10.2)', ' the rate of decay from s = 1, by the time and by its logarithm, its error', error(:2)

  if (maxval(error(:2)) > 1.0e-8_dp) error stop ' FAIL : the design of decay'

  error(1) = two_lines_error()
  print '(a, es10.2)', ' the sum of integrals over two lines, its error', error(1)

  if (error(1) > 1.0e-13_dp) error stop ' FAIL : the integrals over two lines'

  print '(a)', ' PASS : the integrals of a Lagrangian'

contains

  !=====================================================================!
  ! The line from zero to last along a coordinate, on its cells.
  !=====================================================================!

  impure function line(whole, name, last, num_cells, degree) result(portion)

    type(continuous_manifold), intent(in), target :: whole
    character(len=*)         , intent(in)         :: name
    real(dp)                 , intent(in)         :: last
    integer                  , intent(in)         :: num_cells, degree
    class(manifold)          , allocatable        :: portion
    class(field)             , allocatable        :: coordinate

    coordinate = whole % coordinate(name)
    portion    = whole % slice(whole % inequality(-coordinate) + whole % inequality(coordinate - last))
    allocate(portion % basis, source = polynomial(0.0_dp, 1.0_dp, num_cells, degree, 0, is_locked = .true.))

  end function line

  !=====================================================================!
  ! A membrane on the unit square, fixed at x = 0, whose exact height is
  ! sin(pi x / 2) cos(pi y): the root of the integral of the square of
  ! the error.
  !=====================================================================!

  impure real(dp) function membrane_error(degree, num_cells) result(error)

    integer                  , intent(in)          :: degree(2), num_cells(2)   ! along x and along y
    type(continuous_manifold), target              :: space
    class(manifold)          , allocatable, target :: breadth, depth, square, edge
    class(field)             , allocatable         :: x, y, height, reaction, load, solution, difference, square_error
    class(lagrangian)        , allocatable         :: problem

    breadth = line(space, 'x', 1.0_dp, num_cells(1), degree(1))
    depth   = line(space, 'y', 1.0_dp, num_cells(2), degree(2))
    square  = breadth * depth

    x        = square % coordinate('x')
    y        = square % coordinate('y')
    edge     = square % slice(x)
    height   = square % field('u')
    reaction = edge % field('nu')
    load     = 1.25_dp * pi ** 2 * sine(pi / 2 * x) * cosine(pi * y)
    problem  = integral((height % derivative(x) ** 2 + height % derivative(y) ** 2) / 2.0_dp - load * height, square) + reaction * edge % residual(height)
    solution = problem % fields()
    call problem % minimize(solution)

    difference   = integral((height - sine(pi / 2 * x) * cosine(pi * y)) ** 2, square)
    square_error = difference % value(solution)
    error      = sqrt(sum(square_error % values()))

  end function membrane_error

  !=====================================================================!
  ! Decay, u' + s u = 0 from u(0) = 1, whose rate s is found by the
  ! least square of u - exp(-2 t): the error of s. The coordinate is the
  ! time t, or the logarithm of 1 + t, along which t is a function.
  !=====================================================================!

  impure real(dp) function design_error(is_logarithm) result(error)

    logical                  , intent(in)          :: is_logarithm
    type(continuous_manifold), target              :: time, design
    class(manifold)          , allocatable, target :: omega, first
    class(field)             , allocatable         :: stage, instant, state, rate, lambda, nu, solution, rate_value
    class(residual)          , allocatable         :: guess
    class(lagrangian)        , allocatable         :: problem

    omega = line(time, 't', merge(log(2.0_dp), 1.0_dp, is_logarithm), 16, 3)
    stage = omega % coordinate('t')
    first = omega % slice(stage)

    if (is_logarithm)       allocate(instant, source = exponential(stage) - 1.0_dp)
    if (.not. is_logarithm) allocate(instant, source = stage)

    state  = omega % field('u')
    rate   = design % field('s')
    lambda = omega % field('lambda')
    nu     = first % field('nu')
    problem  = integral((state - exponential(-2.0_dp * instant)) ** 2, omega) &
         &   + lambda * omega % residual(state % derivative(instant) + rate * state) + nu * first % residual(state - 1.0_dp)
    guess    = omega % residual(state - 1.0_dp) + design % residual(rate - 1.0_dp)
    solution = problem % fields()
    call problem % minimize(solution, guess = guess)

    rate_value = rate % value(solution)
    error = maxval(abs(rate_value % values() - 2))

  end function design_error

  !=====================================================================!
  ! The integral of u = 1 over a line of length 3 and that of v = 1 over
  ! another of length 2, whose sum is 5: the error of the sum.
  !=====================================================================!

  impure real(dp) function two_lines_error() result(error)

    type(continuous_manifold), target              :: time, space
    class(manifold)          , allocatable, target :: long, short
    class(field)             , allocatable         :: u, v, lambda, mu, objective, solution, amount
    class(lagrangian)        , allocatable         :: problem

    long      = line(time, 't', 3.0_dp, 2, 2)
    short     = line(space, 'x', 2.0_dp, 2, 2)
    u         = long % field('u')
    v         = short % field('v')
    lambda    = long % field('lambda')
    mu        = short % field('mu')
    objective = integral(u, long) + integral(v, short)
    problem   = objective + lambda * long % residual(u - 1.0_dp) + mu * short % residual(v - 1.0_dp)
    solution  = problem % fields()
    call problem % minimize(solution)

    amount = objective % value(solution)
    error  = maxval(abs(amount % values() - 5))

  end function two_lines_error

end program test_lagrangian
