!=====================================================================!
! Decay, stated in the language of the contract: u' + s u = 0 from
! u(0) = 1 on the line of time from 0 to 1, with s = 2. The objective is
! the integral of u ** 2, and the multiplier of the law of s is the
! derivative of the objective in s, with its sign changed.
!
! The method of Newton is run with GMRES on a basis that does not
! change, to be compared with the exact numbers. The errors must fall
! with the length of a cell to the power of twice the degree.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program decay

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, larger => max
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)
  use operation_newton          , only : newton
  use operation_least_time      , only : gmres

  implicit none

  real(dp)                 , parameter           :: PI = acos(-1.0_dp)   ! half a turn
  type(continuous_manifold), target              :: time, design, space, surface
  class(manifold)          , allocatable, target :: omega, first, points, half, breadth, plate, factor, last, ends, empty, start, turn, circle
  class(field)             , allocatable         :: instant, u, decay_rate, lambda, nu, kappa, objective, solution, amount, action, guess, length, one, height, support, area, angle
  class(lagrangian)        , allocatable         :: problem, nodal_problem, bounded_problem
  type(newton)                                   :: solver
  integer                                        :: degree, level
  real(dp)                                       :: error(3), slope_error(3), left_out(3), exact, slope, order(2), values(1), total, measure(3)

  exact = (1 - exp(-4.0_dp)) / 4
  slope = exp(-4.0_dp) / 2 - (1 - exp(-4.0_dp)) / 8
  allocate(gmres :: solver % solver)

  ! The line of time from 0 to 1, and its first instant
  instant = time % coordinate('t')
  omega   = time % slice(time % inequality(-instant) + time % inequality(instant - 1.0_dp))
  first   = omega % slice(instant)

  ! The fields: the state, the design, and a multiplier for each law
  u          = omega % field('u')
  decay_rate = design % field('s')
  lambda     = omega % field('lambda')
  nu         = first % field('nu')
  kappa      = design % field('kappa')

  ! The Lagrangian: the objective, and each law with its multiplier
  objective = integral(u ** 2, omega)
  problem = objective + lambda * omega % residual(u % derivative(instant) + decay_rate * u) &
       & + nu * first % residual(u - 1.0_dp) + kappa * design % residual(decay_rate - 2.0_dp)

  print '(a)', ' decay by the contract, the errors of J and of dJ/ds, and the projection error of the Lagrangian'

  degrees: do degree = 1, 3
     levels: do level = 1, 3

        if (allocated(omega % basis)) deallocate(omega % basis)

        allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2 ** (level + 1), degree, 0))

        solution = problem % fields()
        call solver % minimize(problem, solution)

        amount = objective % value(solution)
        values = amount % values()
        error(level)       = abs(values(1) - exact)
        amount             = kappa % value(solution)
        values             = amount % values()
        slope_error(level) = abs(-values(1) - slope)
        left_out(level)    = solution % outcome % projection_error

     end do levels

     order(1) = log(error(2) / error(3)) / log(2.0_dp)
     order(2) = log(slope_error(2) / slope_error(3)) / log(2.0_dp)
     print '(a, i2, 3es10.2, a, f5.2, a, 3es10.2, a, f5.2, a, 3es10.2)', '  degree', degree, error, ' order', order(1), &
          & '  |', slope_error, ' order', order(2), '  |', left_out

     if (any(order < 2 * degree - 0.2_dp)) error stop ' FAIL : the order of decay'

  end do degrees

  ! The same, with nothing chosen but the basis it starts on
  deallocate(omega % basis)
  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 16, 3, 0))
  solution = problem % fields()
  call problem % minimize(solution)
  points = omega % basis % unisolvent_points(omega)
  amount = objective % value(solution)
  values = amount % values()
  print '(a, 2es10.2)', ' by problem % minimize(solution), the error of J and the projection error', abs(values(1) - exact), solution % outcome % projection_error

  if (abs(values(1) - exact) > 1.1_dp * error(3)) error stop ' FAIL : the default minimization of decay'

  ! The guess from the solution, and from its values at the points
  sides: do level = 1, 2

     guess = solution

     if (level == 2) guess = solution % restriction(points)

     amount = problem % fields()
     call problem % minimize(amount, guess = guess)
     call amount % multiply(-1.0_dp)
     call amount % add(guess)

     if (maxval(abs(amount % values())) > 1.0e-12_dp) error stop ' FAIL : the guess, continuous or discrete'

  end do sides

  ! The value of the Lagrangian is that of its objective, where the laws
  ! hold
  amount = problem % value(solution)
  total  = sum(amount % values())
  amount = objective % value(solution)

  if (abs(total - sum(amount % values())) > 1.0e-13_dp * abs(total)) error stop ' FAIL : the value of the Lagrangian'

  ! The guess from a Lagrangian: that of the same laws has the same
  ! minimum
  amount = problem % fields()
  call problem % minimize(amount, guess = problem)
  call amount % multiply(-1.0_dp)
  call amount % add(solution)

  if (maxval(abs(amount % values())) > 1.0e-12_dp) error stop ' FAIL : the guess from a Lagrangian'

  ! The solution given to a field on the points, and added to it
  call guess % multiply(0.0_dp)
  call solution % provide_values(guess)
  call guess % add(solution)

  if (maxval(abs(guess % values() - 2 * solution % values())) > 0.0_dp) error stop ' FAIL : the sum on the points'

  ! The inner product is the integral of the product: that of a formula,
  ! 1 / (1 + t), and that of the solution, field after field
  guess = 1.0_dp / (1.0_dp + instant)

  if (abs(omega % inner_product(guess, guess) - 0.5_dp) > 1.0e-14_dp) error stop ' FAIL : the inner product of two formulas'

  amount = objective % value(solution)
  total  = sum(amount % values())
  guess  = integral(lambda ** 2, omega)
  amount = guess % value(solution)
  total  = total + sum(amount % values())
  amount = nu % value(solution)
  total  = total + sum(amount % values() ** 2)
  amount = kappa % value(solution)
  total  = total + sum(amount % values() ** 2)
  amount = decay_rate % value(solution)
  total  = total + sum(amount % values() ** 2)

  if (abs(omega % inner_product(solution, solution) - total) > 1.0e-13_dp * total) error stop ' FAIL : the inner product of two solutions'

  ! The operators on the points act on the values there
  guess  = solution % restriction(points)
  amount = sine(guess) * guess / (guess ** 2 + 1.0_dp)

  associate (value => guess % values())

    if (maxval(abs(amount % values() - sin(value) * value / (value ** 2 + 1.0_dp))) > 1.0e-15_dp) error stop ' FAIL : the operators on the points'
  end associate

  ! The problem on the points: its inner product, the action of its
  ! second partials, its projection error and its minimum are those of
  ! the
  ! problem
  nodal_problem = problem % restriction(points)

  if (abs(points % inner_product(guess, guess) - total) > 1.0e-13_dp * total) error stop ' FAIL : the inner product on the points'

  amount = problem % second_partial(solution, solution)
  action = nodal_problem % second_partial(guess, guess)

  if (any(abs(action % values() - amount % values()) > 0.0_dp)) error stop ' FAIL : the second partials on the points'
  if (abs(nodal_problem % projection_error(guess) - problem % projection_error(solution)) > 0.0_dp) error stop ' FAIL : the projection error on the points'

  amount = nodal_problem % fields()
  call nodal_problem % minimize(amount)

  if (maxval(abs(amount % values() - guess % values())) > 1.0e-12_dp) error stop ' FAIL : the minimization on the points'

  ! The manifolds made of others. The length of omega is one, that of
  ! the line of the place x is two, and that of their product is two
  length     = space % coordinate('x')
  one        = 0.0_dp * instant + 1.0_dp
  breadth    = space % slice(space % inequality(-length) + space % inequality(length - 2.0_dp))
  plate      = omega * breadth
  factor     = plate / breadth
  measure(1) = breadth % inner_product(one, one)
  measure(2) = plate % inner_product(one, one)
  measure(3) = factor % inner_product(one, one)

  if (maxval(abs(measure - [2.0_dp, 2.0_dp, 1.0_dp])) > 1.0e-14_dp) error stop ' FAIL : the product and the quotient of manifolds'

  ! The integral of a derivative is that on the last instant less that
  ! on the first, and a manifold less itself has no length
  last       = omega % slice(instant - 1.0_dp)
  ends       = last + (-first)
  empty      = omega + (-omega)
  guess      = instant ** 2 / (1.0_dp + instant)
  measure(1) = ends % inner_product(guess, one)
  measure(2) = omega % inner_product(guess % derivative(instant), one)
  measure(3) = empty % inner_product(one, one)

  if (maxval(abs(measure - [0.5_dp, 0.5_dp, 0.0_dp])) > 1.0e-14_dp) error stop ' FAIL : the sum and the negative of manifolds'

  ! The inner product does not depend on the units of its two fields
  measure(1) = omega % inner_product(guess, guess)
  measure(2) = omega % inner_product(1.0e6_dp * guess, 1.0e-6_dp * guess)

  if (abs(measure(2) - measure(1)) > 1.0e-14_dp) error stop ' FAIL : the inner product in other units'

  ! The boundary of omega is its last instant less its first one. A law
  ! that ends nothing changes nothing, and a half line has one end
  ends       = omega % boundary()
  measure(1) = ends % inner_product(guess, one)
  half       = omega % slice(omega % inequality(instant - 2.0_dp) + omega % inequality(instant - 1.0_dp))
  ends       = half % boundary()
  measure(2) = ends % inner_product(guess, one)
  half       = time % slice(time % inequality(-instant))
  ends       = half % boundary()
  measure(3) = ends % inner_product(one, one)

  if (maxval(abs(measure - [0.5_dp, 0.5_dp, -1.0_dp])) > 1.0e-14_dp) error stop ' FAIL : the boundary of a line'

  ! The four sides of the plate: the derivative of t x ** 2 in t is
  ! integrated on two of them, and the boundary has no boundary
  guess      = instant * length ** 2
  ends       = plate % boundary()
  empty      = ends % boundary()
  measure(1) = ends % inner_product(guess, one)
  measure(2) = empty % inner_product(guess, one)
  measure(3) = plate % inner_product(guess % derivative(instant) - guess % derivative(length), one)

  if (maxval(abs(measure - [2.0_dp / 3, 0.0_dp, 2.0_dp / 3])) > 1.0e-14_dp) error stop ' FAIL : the boundary of a plate'

  ! The wireframe of the plate is the lines between its cells and around
  ! it. With 16 cells along each side there are 17 lines across each:
  ! those along t have length one, and those along x two
  ends       = plate % wireframe()
  measure(1) = ends % inner_product(one, one)

  if (abs(measure(1) - 51.0_dp) > 1.0e-12_dp) error stop ' FAIL : the wireframe of a plate'

  ! A circle of the radius 2, a disc and a sphere, by their parameters:
  ! their length and their areas, and where the cells of the disc meet.
  ! With 4 cells along the radius and 8 around there are 5 circles, and
  ! 9 radii
  turn    = space % slice(space % inequality(-space % coordinate('a')) + space % inequality(space % coordinate('a') - 2.0_dp * PI))
  half    = space % slice(space % inequality(-space % coordinate('b')) + space % inequality(space % coordinate('b') - PI))
  breadth = space % slice(space % inequality(-space % coordinate('r')) + space % inequality(space % coordinate('r') - 2.0_dp))
  allocate(turn % basis, source = polynomial(0.0_dp, 2.0_dp * PI, 8, 1, 0))
  allocate(half % basis, source = polynomial(0.0_dp, PI, 4, 1, 0))
  allocate(breadth % basis, source = polynomial(0.0_dp, 2.0_dp, 4, 1, 0))
  angle  = turn % coordinate('a')
  action = half % coordinate('b')
  call surface % add_coordinate('x', -huge(1.0_dp), huge(1.0_dp), polynomial(num_cells = 0))
  call surface % add_coordinate('y', -huge(1.0_dp), huge(1.0_dp), polynomial(num_cells = 0))
  circle     = surface % parametrization(2.0_dp * cosine(angle), 2.0_dp * sine(angle))
  measure(1) = circle % inner_product(one, one) - 4 * PI
  plate      = breadth * turn
  length     = plate % coordinate('r')
  angle      = plate % coordinate('a')
  circle     = surface % parametrization(length * cosine(angle), length * sine(angle))
  measure(2) = circle % inner_product(one, one) - 4 * PI
  ends       = circle % wireframe()
  measure(3) = ends % inner_product(one, one) - 2 * PI * 5.0_dp - 9 * 2.0_dp

  if (maxval(abs(measure)) > 1.0e-12_dp) error stop ' FAIL : the circle and the disc'

  call surface % add_coordinate('z', -huge(1.0_dp), huge(1.0_dp), polynomial(num_cells = 0))
  plate      = half * turn
  angle      = plate % coordinate('a')
  action     = plate % coordinate('b')
  circle     = surface % parametrization(2.0_dp * sine(action) * cosine(angle), 2.0_dp * sine(action) * sine(angle), 2.0_dp * cosine(action))
  measure(1) = circle % inner_product(one, one) - 16 * PI
  length     = circle % coordinate('z')
  measure(2) = circle % inner_product(length, length) - 64 * PI / 3

  if (maxval(abs(measure(:2))) > 1.0e-12_dp) error stop ' FAIL : the sphere'

  ! The points of omega give its coordinate, and its first instant
  guess      = points % coordinate('t')
  start      = points % slice(guess)
  action     = guess + 3.0_dp
  measure(1) = points % inner_product(action, action)
  measure(2) = start % inner_product(action, action)

  if (maxval(abs(measure(:2) - [37.0_dp / 3, 9.0_dp])) > 1.0e-13_dp) error stop ' FAIL : the coordinate and the slice of the points'

  ! The ends of the points, and the points of the opposite line
  ends       = points % boundary()
  empty      = -omega
  start      = empty % basis % unisolvent_points(empty)
  measure(1) = ends % inner_product(action, action)
  measure(2) = start % inner_product(action, action)

  if (maxval(abs(measure(:2) - [7.0_dp, -37.0_dp / 3])) > 1.0e-13_dp) error stop ' FAIL : the boundary and the opposite of the points'

  ! The decay from -1 below an upper bound: a force k holds u at -1/2,
  ! and is zero below it. So k is the larger of 0 and k + u + 1/2, and
  ! u reaches the bound at log(2)
  half    = time % slice(time % inequality(-instant) + time % inequality(instant - 2.0_dp))
  start   = half % slice(instant)
  height  = half % field('u')
  support = half % field('k')
  area    = integral(height, half)
  bounded_problem = area + half % field('lambda') * half % residual(height % derivative(instant) + height + support) &
       & + half % field('lambda_k') * half % residual(support - larger(0.0_dp, support + height + 0.5_dp)) &
       & + start % field('nu') * start % residual(height + 1.0_dp)
  guess = half % residual(height + 1.0_dp) + half % residual(support - 0.1_dp)

  bound_levels: do level = 1, 3

     if (allocated(half % basis)) deallocate(half % basis)

     allocate(half % basis, source = polynomial(0.0_dp, 2.0_dp, 4 * 2 ** level, 2, 0))
     solution = bounded_problem % fields()
     call bounded_problem % minimize(solution, guess = guess)
     amount         = area % value(solution)
     values         = amount % values()
     measure(level) = abs(values(1) + 1.5_dp - 0.5_dp * log(2.0_dp))

  end do bound_levels

  print '(a, 3es10.2, a, es10.2)', ' the decay below an upper bound, the errors of J', measure, ' and the last projection error', solution % outcome % projection_error

  if (measure(3) > 2.0e-5_dp .or. measure(3) > 2 * solution % outcome % projection_error) error stop ' FAIL : the decay below an upper bound'

  ! The speed e of a line u = 1 + e t that is nearest to 1 + t: 1 when
  ! e is at most 2, and the bound 1/2 when e is at most that. There the
  ! multiplier is 1/6, the rate at which the objective, which is
  ! (e - 1) ** 2 / 6, falls as the bound is raised
  deallocate(omega % basis)
  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 2, 0))
  area = integral((u - 1.0_dp - instant) ** 2 / 2.0_dp, omega)

  speed_bounds: do level = 1, 2

     bounded_problem = area + lambda * omega % residual(u % derivative(instant) - decay_rate) + nu * first % residual(u - 1.0_dp) &
          & + kappa * design % inequality(decay_rate - 2.0_dp / level ** 2)
     solution = bounded_problem % fields()
     call bounded_problem % minimize(solution, guess = omega % residual(u - 1.0_dp) + design % residual(decay_rate - 3.0_dp))
     amount       = decay_rate % value(solution)
     measure(1:1) = amount % values()
     amount       = kappa % value(solution)
     measure(2:2) = amount % values()

     if (any(abs(measure(:2) - merge([1.0_dp, 0.0_dp], [0.5_dp, 1.0_dp / 6], level == 1)) > 1.0e-12_dp)) error stop ' FAIL : the inequality on the design'

  end do speed_bounds

  print '(a)', ' PASS : decay by the contract'

end program decay
