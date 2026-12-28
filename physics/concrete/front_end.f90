!=====================================================================!
! The front end of the contract. A physics and a network are composed
! into one Lagrangian and minimized, the last instant is a slice with
! its own multiplier, a study is run with its own minimizer, and a field
! is restricted onto the unisolvent points of the basis (Figure 14).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program front_end

  use iso_fortran_env                , only : dp => real64
  use operation_field                , only : field, residual, manifold
  use operation_continuous_field     , only : continuous_manifold
  use operation_field_functions      , only : integral, sin, tanh
  use operation_polynomial           , only : polynomial
  use operation_lagrangian           , only : lagrangian, assignment(=)
  use operation_continuous_lagrangian, only : continuous_lagrangian
  use operation_newton               , only : newton
  use operation_least_time           , only : gmres, inner_solve, leading_part
  use operation_minimum_cut          , only : minimum_cut

  implicit none

  type(continuous_manifold)                        :: time, design
  type(continuous_lagrangian)                      :: physics
  class(manifold)            , allocatable, target :: whole, omega, omega_h, first, last, weights
  class(lagrangian)          , allocatable         :: problem
  class(residual)            , allocatable         :: motion, start, activation
  class(field)               , allocatable         :: instant, final, u, act, weight, lambda, nu, mu, kappa, misfit
  class(field)               , allocatable         :: network, ending, solution, gradient, direction, action, nodal_field, nodal_solution, increment, nodal_problem
  real(dp)                                         :: amount

  ! The product of time and design, whose last instant tf is a design
  ! variable. Omega is the part up to tf, and last is where it ends
  whole   = time * design
  instant = whole % coordinate('t')
  final   = whole % coordinate('tf')
  omega   = whole % slice(whole % inequality(instant - final))
  last    = whole % slice(instant - final)

  ! Omega has a polynomial family as its basis, whose unisolvent points
  ! are the discrete manifold omega_h
  allocate(polynomial :: omega % basis)
  omega_h = omega % basis % unisolvent_points()

  ! The physics, an overdamped pendulum: the term of the law of its
  ! angle u and its multiplier, and the law of the first instant; u,
  ! which the laws fix, is a state
  first  = whole % slice(instant)
  u      = omega % unknown('u')
  lambda = omega % unknown('lambda')
  nu     = first % unknown('nu')
  motion = omega % residual(u % derivative(instant) + sin(u))
  start  = first % residual(u - 1.0_dp)
  call physics % construct(motion, lambda)

  ! The network, written by the operators: its misfit is in the
  ! objective, and its activation is a law with its multiplier. act,
  ! which the activation fixes, is a state; weight, an unknown of the
  ! factor design that no law fixes, is the design
  weights    = omega % design()
  weight     = weights % unknown('weight')
  act        = omega % unknown('act')
  mu         = omega % unknown('mu')
  activation = omega % residual(act - tanh(weight * u))
  misfit     = (act - u) ** 2
  network    = integral(misfit, omega) + mu * activation

  ! The points of the last instant satisfy a law, so it has a multiplier
  ! too, which tells what the objective gains when tf moves. A quantity
  ! is read on it by the inner product
  kappa  = last % unknown('kappa')
  ending = kappa * last
  amount = last % inner_product(misfit, misfit)

  ! One Lagrangian, the sum of its parts
  problem = physics + nu * start + network + ending

  ! The default minimization, one with a partitioner given, and a study
  solution = problem % unknowns()
  call problem % minimize(solution)
  call problem % minimize(solution, given_partitioner = minimum_cut())
  call problem % minimize(solution, newton(solver = gmres(inner = inner_solve(inner = gmres(inner = leading_part())))))

  ! A field restricted onto the unisolvent points, and prolonged back
  nodal_field    = u % restriction(omega_h)
  nodal_solution = solution % restriction(omega_h)
  increment      = nodal_solution % prolongation(omega)

  ! The Lagrangian restricted, and its facts on the unisolvent points
  nodal_problem = problem % restriction(omega_h)

  select type (nodal_problem)
  class is (lagrangian)

     gradient  = nodal_problem % partial(nodal_solution)
     direction = gradient
     action    = nodal_problem % second_partial(nodal_solution, direction)

  end select

end program front_end
