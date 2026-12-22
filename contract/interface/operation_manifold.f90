!=====================================================================!
! Module for the two manifolds: the continuous one, whose inner
! product is an integral, and the discrete one, its points, whose
! inner product is a quadrature.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_manifold

  use iso_fortran_env, only : dp => real64
  use graph_incidence, only : incidence_graph
  use operation_field, only : manifold, abstract_field

  implicit none

  private
  public :: continuous_manifold, discrete_manifold

  type, extends(manifold) :: discrete_manifold
   contains
     procedure :: inner_product => quadrature
     procedure :: graph         => discrete_graph
  end type discrete_manifold

  type, extends(manifold) :: continuous_manifold
     class(discrete_manifold), allocatable :: points
   contains
     procedure :: inner_product => integration
     procedure :: graph         => continuous_graph     ! the graph of its points
  end type continuous_manifold

contains

  function quadrature(this, x, y) result(s)

    class(discrete_manifold), intent(in) :: this
    class(abstract_field)   , intent(in) :: x, y
    real(dp)                             :: s

    s = 0.0_dp
    error stop

  end function quadrature

  function integration(this, x, y) result(s)

    class(continuous_manifold), intent(in) :: this
    class(abstract_field)     , intent(in) :: x, y
    real(dp)                               :: s

    s = 0.0_dp
    error stop

  end function integration

  function discrete_graph(this) result(g)

    class(discrete_manifold), intent(in)  :: this
    class(incidence_graph)  , allocatable :: g

    error stop

  end function discrete_graph

  function continuous_graph(this) result(g)

    class(continuous_manifold), intent(in)  :: this
    class(incidence_graph)    , allocatable :: g

    error stop

  end function continuous_graph
end module operation_manifold
