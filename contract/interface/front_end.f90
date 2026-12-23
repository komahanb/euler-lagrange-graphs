!=====================================================================!
! The front end of the contract, with an example family, polynomial. A
! physics and a network are composed into one Lagrangian and minimized,
! a study is run with its own minimizer, and a field is restricted onto
! the unisolvent points of the basis (Figure 14).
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

  pure function polynomial_unisolvent_points(this) result(unisolvent_points)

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

  use operation_field                , only : field, continuous_field, manifold, continuous_manifold
  use operation_polynomial           , only : polynomial
  use operation_lagrangian           , only : lagrangian
  use operation_continuous_lagrangian, only : continuous_lagrangian
  use operation_newton               , only : newton
  use operation_linear_solver        , only : gmres, inner_solve, leading_part
  use operation_partitioner          , only : minimum_cut

  implicit none

  type(continuous_manifold)  , target              :: omega
  class(manifold)            , allocatable, target :: omega_h
  type(continuous_lagrangian)                      :: L, physics, network
  type(continuous_field)     , target              :: u, lambda, mu
  type(continuous_field)                           :: misfit, motion, activation
  class(field)               , allocatable         :: z, g, v, Hv, uh, zh, dz, Lh

  ! Omega, with a polynomial family as its basis, and its unisolvent
  ! points, the discrete manifold omega_h
  allocate(polynomial :: omega % basis)
  omega_h = omega % basis % unisolvent_points()

  ! The physics: its law and its multiplier; u, which the law fixes, is
  ! a state
  call physics % pair(motion, lambda)

  ! The network: its activation is a law with its multiplier, and its
  ! misfit is in the objective. act, which the activation fixes, is a
  ! state; w, which no law fixes, is the design
  call network % pair(activation, mu)
  allocate(continuous_field :: network % J)
  call network % J % add(misfit)

  ! One Lagrangian, with the parts added
  call L % add(physics)
  call L % add(network)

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

     g  = Lh % stationarity(zh)
     v  = g
     Hv = Lh % second_partial(zh, v)

  end select

end program front_end
