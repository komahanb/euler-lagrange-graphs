!=====================================================================!
! The oscillator of Van der Pol whose damping scatters, as that of a
! part does when it is made:
!
!      u' = v,   v' = (e + y) (1 - u ** 2) v - u,
!      u(0) = 2,   v(0) = 0.
!
! e is the design, and y is a normal number of mean zero and deviation
! 0.1. The motion lives on the product of the time, from 0 to 2, and of
! y, as far as 5 deviations on each side, with the density of y made
! one in all. j is the energy up to the time t, whose rate is half of
! u ** 2 + v ** 2, with j(0) = 0.
!
! The objective is the mean of j(2) and twice its deviation. The mean m
! is the number of least square distance from j. The deviation is the
! least of (V / s ** 2 + s ** 2) / 2 over s, where V is the mean of the
! square of j - m, and it is s ** 2 there. So the objective is one
! integral against the density of y at the time 2, stationary in m and
! in s:
!
!      j + (j - m) ** 2 / s ** 2 + s ** 2.
!
! Two questions are asked: the mean, the deviation and the derivative
! of the objective in e at e = 1; and the e of least objective, once
! the law that fixes e is removed.
!
! The references are a separate computation: a method of Runge and
! Kutta of order 8 at 14 values of y, those of Gauss for the density.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program stochastic_van_der_pol

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, exponential => exp
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: pi            = acos(-1.0_dp)                                                   ! the half of the turn
  real(dp)                 , parameter           :: final_time    = 2.0_dp                                                          ! where the line of time ends
  real(dp)                 , parameter           :: given_damping = 1.0_dp                                                          ! e, where it is fixed
  real(dp)                 , parameter           :: scatter       = 0.1_dp                                                          ! the deviation of y
  real(dp)                 , parameter           :: reach         = 5.0_dp                                                          ! of y, in deviations
  real(dp)                 , parameter           :: whole         = scatter * sqrt(2 * pi) * erf(reach / sqrt(2.0_dp))              ! the integral of the bell of y
  real(dp)                 , parameter           :: reference(4)  = [3.10463015_dp, 0.06477819_dp, 3.23418653_dp, -0.93321269_dp]   ! the mean, the deviation, the objective and its derivative
  real(dp)                 , parameter           :: least(4)      = [2.96135162_dp, 0.00587948_dp, 2.97311057_dp, 1.50554407_dp]    ! the same three where the objective is least, and e
  type(continuous_manifold)                      :: time, chance, design
  class(manifold)          , allocatable, target :: positive, duration, above, spread_values, omega, first, last
  class(field)             , allocatable         :: instant, y, u, v, energy, mean, root, damping, kappa, density
  class(field)             , allocatable         :: first_objective, objective, first_solution, solution, amount, rest
  class(lagrangian)        , allocatable         :: laws, first_problem, problem
  integer                                        :: item
  real(dp)                                       :: stationary_values(4), error(4, 2)

  ! The time and the values of y, their product, and its first and its
  ! last instant
  instant       = time % coordinate('t')
  positive      = time % slice(time % inequality(-instant))
  duration      = positive % slice(positive % inequality(instant - final_time))
  y             = chance % coordinate('y')
  above         = chance % slice(chance % inequality(-reach * scatter - y))
  spread_values = above % slice(above % inequality(y - reach * scatter))
  omega         = duration * spread_values
  first         = omega % slice(instant)
  last          = omega % slice(instant - final_time)

  ! The unknowns
  u       = omega % unknown('u')
  v       = omega % unknown('v')
  energy  = omega % unknown('j')
  mean    = design % unknown('m')
  root    = design % unknown('s')
  damping = design % unknown('e')
  kappa   = design % unknown('kappa')
  density = exponential(-(y / scatter) ** 2 / 2.0_dp) / whole

  ! The laws of the motion and of its energy
  laws = omega % unknown('lambda_u') * omega % residual(u % derivative(instant) - v) &
       & + omega % unknown('lambda_v') * omega % residual(v % derivative(instant) - (damping + y) * (1.0_dp - u ** 2) * v + u) &
       & + omega % unknown('lambda_j') * omega % residual(energy % derivative(instant) - (u ** 2 + v ** 2) / 2.0_dp) &
       & + first % unknown('nu_u') * first % residual(u - 2.0_dp) + first % unknown('nu_v') * first % residual(v) + first % unknown('nu_j') * first % residual(energy)

  allocate(last % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 5, 0))

  ! The mean alone, whose solution is the first guess of the others;
  ! then the whole objective with e fixed; then with e free. In the
  ! first one the root s is only given a value
  first_objective = integral(density * (energy + ((energy - mean) ** 2 + (root - 0.25_dp) ** 2) / 2.0_dp), last)
  first_problem   = first_objective + laws + kappa * design % residual(damping - given_damping)
  rest            = omega % residual(u - 2.0_dp) + omega % residual(energy - 1.5_dp * instant) + design % residual(mean - 3.0_dp) &
       & + design % residual(root - 0.25_dp) + design % residual(damping - given_damping)
  first_solution = first_problem % unknowns()
  call first_problem % minimize(first_solution, guess = rest)

  objective = integral(density * (energy + (energy - mean) ** 2 / root ** 2 + root ** 2), last)

  questions: do item = 1, 2

     if (item == 1) problem = objective + laws + kappa * design % residual(damping - given_damping)
     if (item == 2) problem = objective + laws

     solution = problem % unknowns()
     call problem % minimize(solution, guess = first_solution)

     amount               = mean % value(solution)
     stationary_values(1) = sum(amount % values())
     amount               = root % value(solution)
     stationary_values(2) = sum(amount % values()) ** 2
     amount               = objective % value(solution)
     stationary_values(3) = sum(amount % values())

     if (item == 1) amount = kappa % value(solution)
     if (item == 2) amount = damping % value(solution)

     stationary_values(4) = merge(-1, 1, item == 1) * sum(amount % values())
     print '(a, 4f13.8)', merge(' with e = 1, the mean, the deviation, the objective and its derivative', &
          &                     ' at the least objective, the mean, the deviation, the objective and e ', item == 1), stationary_values

     error(:, item) = abs(stationary_values - merge(reference, least, item == 1))
     print '(a, 4es13.2)', '                                              their errors           ', error(:, item)

  end do questions

  if (any(error(:, 1) > [1.0e-4_dp, 1.0e-4_dp, 3.0e-4_dp, 3.0e-4_dp])) error stop ' FAIL : the mean and the deviation'
  if (any(error(:, 2) > [1.0e-4_dp, 1.0e-4_dp, 3.0e-4_dp, 3.0e-4_dp])) error stop ' FAIL : the damping of least objective'

  print '(a)', ' PASS : the oscillator of Van der Pol whose damping scatters'

end program stochastic_van_der_pol
