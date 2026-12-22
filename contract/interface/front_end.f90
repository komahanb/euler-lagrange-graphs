!=====================================================================!
! The front end of the contract: a physics and a network composed
! into one Lagrangian and minimized; a study with its own minimizer;
! a field restricted onto the discrete sibling of the basis (Figure 14).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program front_end

  use operation_field                , only : abstract_field, continuous_field
  use operation_manifold             , only : continuous_manifold
  use operation_basis                , only : polynomial
  use operation_lagrangian           , only : lagrangian
  use operation_continuous_lagrangian, only : continuous_lagrangian
  use operation_newton               , only : newton
  use operation_linear_solver        , only : gmres, inner_solve, leading_part
  use operation_partitioner          , only : minimum_cut

  implicit none

  type(continuous_manifold), target  :: omega
  type(continuous_lagrangian)        :: L, physics, network
  type(continuous_field), target     :: u, lambda, mu
  type(continuous_field)             :: misfit, motion, activation
  class(abstract_field), allocatable :: z, g, v, Hv, uh, zh, dz, Lh

  ! Omega, its basis a polynomial family, which places its unisolvent
  ! points, the discrete sibling
  allocate(polynomial :: omega % basis)
  call omega % basis % place()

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

  ! A field restricted onto the discrete sibling, and prolonged back
  uh = u % restriction(omega % basis % sibling)
  zh = z % restriction(omega % basis % sibling)
  dz = zh % prolongation(omega)

  ! The Lagrangian restricted, and its facts on the sibling
  Lh = L % restriction(omega % basis % sibling)
  select type (Lh)
  class is (lagrangian)
     g  = Lh % stationarity(zh)
     v  = g
     Hv = Lh % second_partial(zh, v)
  end select

end program front_end
