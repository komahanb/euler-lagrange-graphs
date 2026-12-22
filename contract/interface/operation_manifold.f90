!=====================================================================!
! Module for the two manifolds: the continuous one, whose inner
! product is an integral, and the discrete one, its points, whose
! inner product is a quadrature.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_manifold

  use iso_fortran_env, only : dp => real64
  use operation_field, only : manifold, abstract_field

  implicit none

  private
  public :: continuous_manifold, discrete_manifold

  type, extends(manifold) :: discrete_manifold
   contains
     procedure :: inner_product    => quadrature
     procedure :: is_design_factor => discrete_is_design_factor
     procedure :: raise            => discrete_raise
  end type discrete_manifold

  type, extends(manifold) :: continuous_manifold
     class(discrete_manifold), allocatable :: points   ! the fewest Lobatto points where restriction is the identity
   contains
     procedure :: inner_product    => integration
     procedure :: is_design_factor => continuous_is_design_factor
     procedure :: raise            => continuous_raise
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

  function discrete_is_design_factor(this) result(design)

    class(discrete_manifold), intent(in) :: this
    logical                              :: design

    design = .false.
    error stop

  end function discrete_is_design_factor

  function continuous_is_design_factor(this) result(design)

    class(continuous_manifold), intent(in) :: this
    logical                                :: design

    design = .false.
    error stop

  end function continuous_is_design_factor

  ! The points of a discrete Lagrangian are its discretization: their
  ! degree rises on the continuous manifold they are the points of
  function discrete_raise(this, z, g) result(raised)

    class(discrete_manifold), intent(inout) :: this
    class(abstract_field)   , intent(in)    :: z, g
    logical                                  :: raised

    raised = .false.

  end function discrete_raise

  ! Its points, the fewest Lobatto points where the restriction onto
  ! them is the identity at its degree, made again at the raised degree
  function continuous_raise(this, z, g) result(raised)

    class(continuous_manifold), intent(inout) :: this
    class(abstract_field)     , intent(in)    :: z, g
    logical                                    :: raised

    raised = .false.
    error stop

  end function continuous_raise

end module operation_manifold
