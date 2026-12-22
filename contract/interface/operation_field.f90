!=====================================================================!
! Module for fields and the manifold they are defined on.
!
! A field is defined on a manifold. The manifold owns the measure, so
! the inner product is its binding. A field restricts itself onto
! another manifold and prolongs itself back; the target is the
! argument, so a continuous field restricted onto the points of a
! mesh is a discrete field. The laws and the Lagrangian are fields
! too: the laws are a field paired with their multiplier, and the
! Lagrangian extends abstract_field (operation_lagrangian).
!
! The field and the manifold name each other, so they share one
! module.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_field

  use iso_fortran_env, only : dp => real64
  use graph_incidence, only : incidence_graph

  implicit none

  private
  public :: outcome, manifold, abstract_field, continuous_field, discrete_field

  !=====================================================================!
  ! Type that models what a minimization reports of a field: the norm
  ! of its stationarity, and the estimate of its error, to which the
  ! stationarity is reduced; zero until a discretization estimates it
  !=====================================================================!

  type :: outcome
     real(dp) :: stationarity = huge(1.0_dp)
     real(dp) :: estimate     = 0.0_dp
  end type outcome

  !=====================================================================!
  ! Type that models a manifold: the measure of the fields defined on
  ! it, and the incidence graph of its points (side A) and their faces
  ! (side B), which a partitioner reads
  !=====================================================================!

  type, abstract :: manifold

   contains

     procedure(inner_product_interface), deferred :: inner_product
     procedure(graph_interface)        , deferred :: graph

  end type manifold

  !=====================================================================!
  ! Type that models a field on a manifold
  !=====================================================================!

  type, abstract :: abstract_field

     class(manifold), pointer :: manifold => null()
     type(outcome)            :: outcome

   contains

     procedure(add_interface)     , deferred :: add            ! this = this + other
     procedure(multiply_interface), deferred :: multiply       ! this = a this
     procedure(map_interface)     , deferred :: restriction    ! this, onto omega
     procedure(map_interface)     , deferred :: prolongation   ! this, back onto omega

  end type abstract_field

  abstract interface

     function inner_product_interface(this, x, y) result(s)
       import :: manifold, abstract_field, dp
       class(manifold)      , intent(in) :: this
       class(abstract_field), intent(in) :: x, y
       real(dp)                          :: s
     end function inner_product_interface

     function graph_interface(this) result(g)
       import :: manifold, incidence_graph
       class(manifold)       , intent(in)  :: this
       class(incidence_graph), allocatable :: g
     end function graph_interface

     subroutine add_interface(this, other)
       import :: abstract_field
       class(abstract_field), intent(inout) :: this
       class(abstract_field), intent(in)    :: other
     end subroutine add_interface

     subroutine multiply_interface(this, a)
       import :: abstract_field, dp
       class(abstract_field), intent(inout) :: this
       real(dp)             , intent(in)    :: a
     end subroutine multiply_interface

     ! The field on omega: a restriction onto a coarser manifold, or a
     ! prolongation onto a finer one. On the field's own manifold both
     ! are the identity.
     function map_interface(this, omega) result(y)
       import :: abstract_field, manifold
       class(abstract_field), intent(in)         :: this
       class(manifold)      , intent(in), target :: omega
       class(abstract_field), allocatable        :: y
     end function map_interface

  end interface

  !=====================================================================!
  ! Type that models a continuous field: a function of the coordinates
  !=====================================================================!

  type, extends(abstract_field) :: continuous_field
   contains
     procedure :: add          => continuous_add
     procedure :: multiply     => continuous_multiply
     procedure :: restriction  => continuous_restriction
     procedure :: prolongation => continuous_prolongation
  end type continuous_field

  !=====================================================================!
  ! Type that models a discrete field: its values at the points of a mesh
  !=====================================================================!

  type, extends(abstract_field) :: discrete_field
   contains
     procedure :: add          => discrete_add
     procedure :: multiply     => discrete_multiply
     procedure :: restriction  => discrete_restriction
     procedure :: prolongation => discrete_prolongation
  end type discrete_field

contains

  subroutine continuous_add(this, other)

    class(continuous_field) , intent(inout) :: this
    class(abstract_field), intent(in)    :: other

    error stop

  end subroutine continuous_add

  subroutine continuous_multiply(this, a)

    class(continuous_field) , intent(inout) :: this
    real(dp)             , intent(in)    :: a

    error stop

  end subroutine continuous_multiply

  function continuous_restriction(this, omega) result(y)

    class(continuous_field) , intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(abstract_field), allocatable        :: y

    error stop

  end function continuous_restriction

  function continuous_prolongation(this, omega) result(y)

    class(continuous_field) , intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(abstract_field), allocatable        :: y

    error stop

  end function continuous_prolongation

  subroutine discrete_add(this, other)

    class(discrete_field)   , intent(inout) :: this
    class(abstract_field), intent(in)    :: other

    error stop

  end subroutine discrete_add

  subroutine discrete_multiply(this, a)

    class(discrete_field)   , intent(inout) :: this
    real(dp)             , intent(in)    :: a

    error stop

  end subroutine discrete_multiply

  function discrete_restriction(this, omega) result(y)

    class(discrete_field)   , intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(abstract_field), allocatable        :: y

    error stop

  end function discrete_restriction

  function discrete_prolongation(this, omega) result(y)

    class(discrete_field)   , intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(abstract_field), allocatable        :: y

    error stop

  end function discrete_prolongation

end module operation_field
