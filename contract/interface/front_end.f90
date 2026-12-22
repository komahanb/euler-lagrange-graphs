!=====================================================================!
! The front end of the contract, with an example family, polynomial:
! a physics and a network composed into one Lagrangian and minimized;
! a study with its own minimizer; a field restricted onto the
! unisolvent points of the basis (Figure 14).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

!=====================================================================!
! An example family of the continuous manifold, polynomial, enriched
! in order, element by element; the contract holds only the abstract
! basis and nodal.
!=====================================================================!

module operation_polynomial

  use iso_fortran_env, only : dp => real64
  use operation_field, only : basis, manifold, abstract_field

  implicit none

  private
  public :: polynomial

  !=====================================================================!
  ! Type that models a polynomial family: enriched in order, element by
  ! element; its unisolvent points made from the order it has
  !=====================================================================!

  type, extends(basis) :: polynomial
   contains
     procedure :: enrich            => polynomial_enrich
     procedure :: unisolvent_points => polynomial_unisolvent_points
  end type polynomial

contains

  function polynomial_enrich(this, z, g, goal_error) result(enriched)

    class(polynomial)    , intent(inout) :: this
    class(abstract_field), intent(in)    :: z, g
    real(dp)             , intent(in)    :: goal_error
    logical                              :: enriched

    enriched = .false.
    error stop

  end function polynomial_enrich

  function polynomial_unisolvent_points(this) result(unisolvent_points)

    class(polynomial), intent(in)  :: this
    class(manifold)  , allocatable :: unisolvent_points

    error stop

  end function polynomial_unisolvent_points

end module operation_polynomial

program front_end

  use operation_field                , only : abstract_field, continuous_field, manifold
  use operation_manifold             , only : continuous_manifold
  use operation_polynomial           , only : polynomial
  use operation_lagrangian           , only : lagrangian
  use operation_continuous_lagrangian, only : continuous_lagrangian
  use operation_newton               , only : newton
  use operation_linear_solver        , only : gmres, inner_solve, leading_part
  use operation_partitioner          , only : minimum_cut

  implicit none

  type(continuous_manifold), target  :: omega
  class(manifold), allocatable, target :: omega_h
  type(continuous_lagrangian)        :: L, physics, network
  type(continuous_field), target     :: u, lambda, mu
  type(continuous_field)             :: misfit, motion, activation
  class(abstract_field), allocatable :: z, g, v, Hv, uh, zh, dz, Lh

  ! Omega, its basis a polynomial family, and its unisolvent points,
  ! the discrete manifold, omega_h
  allocate(polynomial :: omega % basis)
  omega_h = omega % basis % unisolvent_points()

  ! The physics: its law and its multiplier; u, which the law fixes, is
  ! a state
  call physics % pair(motion, lambda)

  ! The network: its activation a law with its multiplier, its misfit
  ! in the objective; act, which the activation fixes, is a state; w,
  ! which no law fixes, is the design
  call network % pair(activation, mu)
  allocate(continuous_field :: network % J)
  call network % J % add(misfit)

  ! One Lagrangian, the parts added
  call L % add(physics)
  call L % add(network)

  ! The default, a partitioner given, and a study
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
