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

  use iso_fortran_env, only : dp => real64, int64
  use graph_incidence, only : incidence_graph
  use operation_cost , only : cost

  implicit none

  private
  public :: outcome, manifold, abstract_field, continuous_field, discrete_field

  !=====================================================================!
  ! Type that models what a minimizer hands back of z beside z itself,
  ! the solution and the multipliers: the norm of its stationarity, and
  ! the estimate of the discretization's error in the objective; zero
  ! until a discretization estimates it
  !=====================================================================!

  type :: outcome
     real(dp) :: stationarity = huge(1.0_dp)
     real(dp) :: estimate     = 0.0_dp
  end type outcome

  !=====================================================================!
  ! Type that models a manifold: the measure of the fields defined on
  ! it, whether it is the design factor, whose fields are design, and
  ! its degree, which rises by the residual of L against the goal error
  !=====================================================================!

  type, abstract :: manifold

   contains

     procedure(inner_product_interface)   , deferred :: inner_product
     procedure(is_design_factor_interface), deferred :: is_design_factor
     procedure(raise_interface)           , deferred :: raise

  end type manifold

  !=====================================================================!
  ! Type that models a field on a manifold, split by a share of the
  ! problem when one is set: each part owns the values of the members
  ! of side A it owns, and reads those of its halo, through the share's
  ! owned and halo. The share is the partition of L % structure(), the
  ! same for every field of one minimization
  !=====================================================================!

  type, abstract :: abstract_field

     class(manifold)       , pointer :: manifold => null()
     class(incidence_graph), pointer :: share    => null()
     type(outcome)                   :: outcome

   contains

     procedure(add_interface)     , deferred :: add            ! this = this + other
     procedure(multiply_interface), deferred :: multiply       ! this = a this
     procedure(map_interface)     , deferred :: restriction    ! this, onto omega
     procedure(map_interface)     , deferred :: prolongation   ! this, back onto omega
     procedure(cost_interface)    , deferred :: cost           ! one exchange of a part's halo

  end type abstract_field

  abstract interface

     function inner_product_interface(this, x, y) result(s)
       import :: manifold, abstract_field, dp
       class(manifold)      , intent(in) :: this
       class(abstract_field), intent(in) :: x, y
       real(dp)                          :: s
     end function inner_product_interface

     function is_design_factor_interface(this) result(design)
       import :: manifold
       class(manifold), intent(in) :: this
       logical                     :: design
     end function is_design_factor_interface

     ! The degree raised by the residual of L, g, against the goal error,
     ! z % outcome % estimate: at the points where g weighted by z, the
     ! point's term of inner_product(z, g), is above an equal share of
     ! the goal error; no knob. Its points then are the fewest Lobatto
     ! points where the restriction onto them is the identity at the
     ! degree. True when the degree rose anywhere
     function raise_interface(this, z, g) result(raised)
       import :: manifold, abstract_field
       class(manifold)      , intent(inout) :: this
       class(abstract_field), intent(in)    :: z, g
       logical                              :: raised
     end function raise_interface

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

     ! One exchange of the halo of a part of the share: one exchange, and
     ! the bytes it sends, the values its halo reads; the part holds as
     ! many bytes of the halo
     function cost_interface(this, part) result(c)
       import :: abstract_field, cost, int64
       class(abstract_field), intent(in) :: this
       integer(int64)       , intent(in) :: part
       type(cost)                        :: c
     end function cost_interface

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
     procedure :: cost         => continuous_cost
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
     procedure :: cost         => discrete_cost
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

  function continuous_cost(this, part) result(c)

    class(continuous_field), intent(in) :: this
    integer(int64)       , intent(in) :: part
    type(cost)                        :: c

    error stop

  end function continuous_cost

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

  function discrete_cost(this, part) result(c)

    class(discrete_field), intent(in) :: this
    integer(int64)       , intent(in) :: part
    type(cost)                        :: c

    error stop

  end function discrete_cost

end module operation_field
