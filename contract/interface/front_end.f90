!=====================================================================!
! The front end of the contract, with an example family, polynomial. A
! physics and a network are composed into one Lagrangian and minimized,
! the last instant is a slice with its own multiplier, a study is run
! with its own minimizer, and a field is restricted onto the unisolvent
! points of the basis (Figure 14).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

!=====================================================================!
! An example family of the continuous manifold, polynomial, enriched in
! order, element by element. The contract contains only the abstract
! basis and nodal.
!=====================================================================!

module operation_polynomial

  use iso_fortran_env, only : dp => real64, int64
  use operation_field, only : basis, manifold, field

  implicit none

  private
  public :: polynomial

  !=====================================================================!
  ! Type that models a polynomial family: enriched in order, element by
  ! element; its unisolvent points are made from its current order.
  !=====================================================================!

  type, extends(basis) :: polynomial
   contains
     procedure :: enrich                    => polynomial_enrich
     procedure :: unisolvent_points         => polynomial_unisolvent_points
     procedure :: number_of_basis_functions => polynomial_number_of_basis_functions
  end type polynomial

contains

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
  ! The unisolvent points of the polynomial family at its current order.
  !=====================================================================!

  impure function polynomial_unisolvent_points(this) result(unisolvent_points)

    class(polynomial), intent(in)  :: this
    class(manifold)  , allocatable :: unisolvent_points

    error stop 'polynomial_unisolvent_points: its body is not written yet; the interface states only its contract'

  end function polynomial_unisolvent_points

  !=====================================================================!
  ! The number of basis functions of the polynomial family at its
  ! current order.
  !=====================================================================!

  pure function polynomial_number_of_basis_functions(this) result(number_of_basis_functions)

    class(polynomial), intent(in) :: this
    integer(int64)                :: number_of_basis_functions

    number_of_basis_functions = 0

    error stop 'polynomial_number_of_basis_functions: its body is not written yet; the interface states only its contract'

  end function polynomial_number_of_basis_functions

end module operation_polynomial

program front_end

  use iso_fortran_env                , only : dp => real64
  use operation_field                , only : field, residual, manifold, continuous_manifold
  use operation_field_functions      , only : integral, sin, tanh
  use operation_polynomial           , only : polynomial
  use operation_lagrangian           , only : lagrangian, assignment(=)
  use operation_continuous_lagrangian, only : continuous_lagrangian
  use operation_newton               , only : newton
  use operation_linear_solver        , only : gmres, inner_solve, leading_part
  use operation_partitioner          , only : minimum_cut

  implicit none

  type(continuous_manifold)                        :: time, design
  type(continuous_lagrangian)                      :: physics
  class(manifold)            , allocatable, target :: whole, omega, omega_h, first, last, weights
  class(lagrangian)          , allocatable         :: L
  class(residual)            , allocatable         :: motion, start, activation
  class(field)               , allocatable         :: instant, final, u, act, weight, lambda, nu, mu, kappa, misfit
  class(field)               , allocatable         :: network, ending, z, g, v, Hv, uh, zh, dz, Lh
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
  L = physics + nu * start + network + ending

  ! The default minimization, one with a partitioner given, and a study
  z = L % unknowns()
  call L % minimize(z)
  call L % minimize(z, P = minimum_cut())
  call L % minimize(z, newton(solver = gmres(inner = inner_solve(inner = gmres(inner = leading_part())))))

  ! A field restricted onto the unisolvent points, and prolonged back
  uh = u % restriction(omega_h)
  zh = z % restriction(omega_h)
  dz = zh % prolongation(omega)

  ! The Lagrangian restricted, and its facts on the unisolvent points
  Lh = L % restriction(omega_h)

  select type (Lh)
  class is (lagrangian)

     g  = Lh % partial(zh)
     v  = g
     Hv = Lh % second_partial(zh, v)

  end select

end program front_end
