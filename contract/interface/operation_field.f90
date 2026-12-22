!=====================================================================!
! Module for fields and the manifold they are defined on.
!
! A field is defined on a manifold. Both manifolds, continuous and
! discrete, have one interface: one member, the basis, and the inner
! product, with its quadrature points. The continuous manifold's
! basis is its family (polynomial, spline, Fourier); the discrete
! manifold's basis is nodal, one function a point, one at its own
! point and zero at the others. A basis owns its unisolvent points,
! one a basis function, where restriction is the identity: they are
! the discrete manifold. A basis enriches as its family allows. A field restricts itself onto another manifold
! and prolongs itself back; the target is the argument, so a
! continuous field restricted onto the unisolvent points of its basis
! is a discrete field. The laws and the Lagrangian are fields too: the
! laws are a field paired with their multiplier, and the Lagrangian
! extends abstract_field (operation_lagrangian).
!
! The field, the manifold and the basis name each other, so they
! share one module, with their concretions: the continuous and
! discrete field, the continuous and discrete manifold, and nodal,
! the discrete manifold's basis. A family of the continuous manifold
! is the example's (front_end).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_field

  use iso_fortran_env, only : dp => real64, int64
  use graph_incidence, only : incidence_graph
  use operation_cost , only : cost

  implicit none

  private
  public :: outcome, manifold, basis, abstract_field, continuous_field, discrete_field
  public :: continuous_manifold, discrete_manifold, nodal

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
  ! Type that models a manifold: its basis, and the inner product of
  ! the fields defined on it. Between the manifold and the unisolvent
  ! points of its basis stand restriction R, a continuous field
  ! evaluated at each unisolvent point, and prolongation P, each
  ! discrete value times its nodal function, summed; M is the inner
  ! product here, M_h the unisolvent points'. Two axioms: the left
  ! inverse, R P = I, and adjointness, R^T M_h = M P; P R is then the
  ! M-orthogonal projection onto the basis. Their three errors, and
  ! enrich, are written once, from R, P and the inner products alone
  !=====================================================================!

  type, abstract :: manifold

     class(basis), allocatable :: basis

   contains

     procedure(inner_product_interface)        , deferred :: inner_product
     procedure(add_quadrature_points_interface), deferred :: add_quadrature_points
     procedure, non_overridable                         :: inverse_error
     procedure, non_overridable                         :: adjoint_error
     procedure, non_overridable                         :: projection_error
     procedure, non_overridable                         :: enrich

  end type manifold

  !=====================================================================!
  ! Type that models the basis of a manifold: its family (polynomial,
  ! spline, Fourier), and its unisolvent points, where restriction is
  ! the identity, which are the discrete manifold. A nodal basis is the
  ! basis of the discrete manifold, one function a point, one at its own
  ! point and zero at the others: its unisolvent points are the
  ! discrete manifold that holds it. The manifold's enrich calls the
  ! basis's
  !=====================================================================!

  type, abstract :: basis

   contains

     procedure(enrich_interface)           , deferred :: enrich
     procedure(unisolvent_points_interface), deferred :: unisolvent_points

  end type basis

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

     ! The inner product of x and y over the manifold: the exact
     ! integral where the expression closes, otherwise a quadrature at
     ! points it owns, enough to integrate exactly. Those may coincide
     ! with the unisolvent points of the basis; nothing forces it
     function inner_product_interface(this, x, y) result(s)
       import :: manifold, abstract_field, dp
       class(manifold)      , intent(in) :: this
       class(abstract_field), intent(in) :: x, y
       real(dp)                          :: s
     end function inner_product_interface

     ! The basis enriched as its family allows (in order, by knot
     ! insertion, in modes) by the residual of L, g, against the goal
     ! error: where a member's share of <z, g>, the member being what
     ! the family enriches (an element, a knot span, a mode), exceeds an
     ! equal share of the goal error; no knob. True when it enriched
     ! anywhere; a nodal basis enriches nothing
     function enrich_interface(this, z, g, goal_error) result(enriched)
       import :: basis, abstract_field, dp
       class(basis)         , intent(inout) :: this
       class(abstract_field), intent(in)    :: z, g
       real(dp)             , intent(in)    :: goal_error
       logical                              :: enriched
     end function enrich_interface

     ! Its unisolvent points, where restriction is the identity: the
     ! discrete manifold, one point a basis function, chosen so as to
     ! drive inverse_error down on the basis as it stands. Unallocated
     ! for a nodal basis, whose unisolvent points are the discrete
     ! manifold that holds it
     function unisolvent_points_interface(this) result(unisolvent_points)
       import :: basis, manifold
       class(basis)   , intent(in)  :: this
       class(manifold), allocatable :: unisolvent_points
     end function unisolvent_points_interface

     ! The inner product's quadrature points, more added: enrich calls
     ! it while adjoint_error, adjointness, fails above round-off; no
     ! knob.
     ! A discrete inner product is exact at its points and adds none
     subroutine add_quadrature_points_interface(this)
       import :: manifold
       class(manifold), intent(inout) :: this
     end subroutine add_quadrature_points_interface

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

     ! The field on omega. Restriction R onto the unisolvent points of a
     ! basis evaluates a continuous field at each unisolvent point;
     ! prolongation P from it sums each discrete value times its nodal
     ! function. On the field's own manifold both are the identity.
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
  ! Type that models a continuous field: its coefficients in a family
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
  ! Type that models a discrete field: its coefficients in a nodal basis
  !=====================================================================!

  type, extends(abstract_field) :: discrete_field
   contains
     procedure :: add          => discrete_add
     procedure :: multiply     => discrete_multiply
     procedure :: restriction  => discrete_restriction
     procedure :: prolongation => discrete_prolongation
     procedure :: cost         => discrete_cost
  end type discrete_field

  !=====================================================================!
  ! Type that models the discrete manifold: its basis nodal, its inner
  ! product M_h a sum over its points, exact there
  !=====================================================================!

  type, extends(manifold) :: discrete_manifold
   contains
     procedure :: inner_product         => quadrature
     procedure :: add_quadrature_points => discrete_add_quadrature_points
  end type discrete_manifold

  !=====================================================================!
  ! Type that models the continuous manifold, Omega: its basis a family,
  ! its inner product M the exact integral where the expression closes,
  ! quadrature at its own quadrature points otherwise
  !=====================================================================!

  type, extends(manifold) :: continuous_manifold
   contains
     procedure :: inner_product         => integration
     procedure :: add_quadrature_points => continuous_add_quadrature_points
  end type continuous_manifold

  !=====================================================================!
  ! Type that models a nodal basis: one function a point, one at its own
  ! point and zero at the others. It enriches nothing, and its
  ! unisolvent points are the discrete manifold that holds it
  !=====================================================================!

  type, extends(basis) :: nodal
   contains
     procedure :: enrich            => nodal_enrich
     procedure :: unisolvent_points => nodal_unisolvent_points
  end type nodal

contains

  !=====================================================================!
  ! inverse_error, the left inverse, R P = I.
  ! Start discrete. Prolong, then restrict. You get the same discrete
  ! field. The error is the distance from the start, in M_h:
  ! || R P uh - uh ||_{M_h}, on the unisolvent points uh is defined
  ! on. It drives the unisolvent points: whenever it rises, enrich
  ! calls unisolvent_points again. Zero on a nodal basis
  !=====================================================================!

  function inverse_error(this, uh) result(e)

    class(manifold)      , intent(in), target :: this
    class(abstract_field), intent(in)         :: uh
    real(dp)                                  :: e

    class(abstract_field), allocatable :: u, vh

    u  = uh % prolongation(this)
    vh = u % restriction(uh % manifold)
    call vh % multiply(-1.0_dp)
    call vh % add(uh)
    e = sqrt(uh % manifold % inner_product(vh, vh))

  end function inverse_error

  !=====================================================================!
  ! adjoint_error, adjointness, R^T M_h = M P.
  ! Start with one field on each side. Restrict the continuous one and
  ! take the discrete inner product. Prolong the discrete one and take
  ! the continuous inner product. You get the same number. The error
  ! is the gap between the two numbers:
  ! | <R u, vh>_{M_h} - <u, P vh>_M |, on the unisolvent points vh is
  ! defined on. It drives the quadrature points: above round-off, enrich
  ! calls add_quadrature_points. Zero on a nodal basis
  !=====================================================================!

  function adjoint_error(this, u, vh) result(e)

    class(manifold)      , intent(in), target :: this
    class(abstract_field), intent(in)         :: u, vh
    real(dp)                                  :: e

    class(abstract_field), allocatable :: uh, v

    uh = u % restriction(vh % manifold)
    v  = vh % prolongation(this)
    e  = abs(vh % manifold % inner_product(uh, vh) - this % inner_product(u, v))

  end function adjoint_error

  !=====================================================================!
  ! projection_error, the projection, P R.
  ! Start continuous. Restrict, then prolong. You get the projection of
  ! the field onto the basis. The error is the distance from the start,
  ! in M: || (I - P R) u ||_M, the discretization error. It drives
  ! enrichment. Zero on a nodal basis
  !=====================================================================!

  function projection_error(this, u) result(e)

    class(manifold)      , intent(in), target :: this
    class(abstract_field), intent(in)         :: u
    real(dp)                                  :: e

    class(manifold)      , allocatable, target :: unisolvent_points
    class(abstract_field), allocatable         :: uh, v

    e = 0.0_dp
    unisolvent_points = this % basis % unisolvent_points()
    if (.not. allocated(unisolvent_points)) return

    uh = u % restriction(unisolvent_points)
    v  = uh % prolongation(this)
    call v % multiply(-1.0_dp)
    call v % add(u)
    e = sqrt(this % inner_product(v, v))

  end function projection_error

  !=====================================================================!
  ! Enrichment, written once, of z against the goal error: while the
  ! projection error of z is above the goal error, the basis enriches
  ! by the residual g; whenever inverse_error then rises above
  ! round-off on the unisolvent points as they stood, enrich calls
  ! unisolvent_points again; while adjoint_error is above round-off, it
  ! calls add_quadrature_points. It stops when an enrichment no longer
  ! lowers the projection error. True when the basis enriched anywhere;
  ! a nodal basis enriches nothing
  !=====================================================================!

  function enrich(this, z, g, goal_error) result(enriched)

    class(manifold)      , intent(inout), target :: this
    class(abstract_field), intent(in)            :: z, g
    real(dp)             , intent(in)            :: goal_error
    logical                                      :: enriched

    class(manifold)      , allocatable, target :: unisolvent_points
    class(abstract_field), allocatable         :: zh
    real(dp)                                   :: e

    enriched = .false.

    do

       ! The discretization error against the goal error
       e = this % projection_error(z)
       if (e <= goal_error) exit

       ! z on the unisolvent points as they stand
       unisolvent_points = this % basis % unisolvent_points()
       zh = z % restriction(unisolvent_points)

       ! The basis enriched where a member's share of <z, g> exceeds an
       ! equal share of the goal error
       if (.not. this % basis % enrich(z, g, goal_error)) exit
       enriched = .true.

       ! The left inverse, R P = I: the unisolvent points chosen again
       ! whenever inverse_error rises above round-off on the enriched
       ! basis
       if (this % inverse_error(zh) > epsilon(1.0_dp) * sqrt(unisolvent_points % inner_product(zh, zh))) then
          unisolvent_points = this % basis % unisolvent_points()
          zh = z % restriction(unisolvent_points)
       end if

       ! Adjointness, R^T M_h = M P, to round-off
       do while (this % adjoint_error(z, zh) > epsilon(1.0_dp) * sqrt(this % inner_product(z, z)))
          call this % add_quadrature_points()
       end do

       ! An enrichment no longer lowering the projection error ends it
       if (this % projection_error(z) >= e) exit

    end do

  end function enrich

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

  function quadrature(this, x, y) result(s)

    class(discrete_manifold), intent(in) :: this
    class(abstract_field)   , intent(in) :: x, y
    real(dp)                             :: s

    s = 0.0_dp
    error stop

  end function quadrature

  ! A sum over its points is exact: no quadrature point is added
  subroutine discrete_add_quadrature_points(this)

    class(discrete_manifold), intent(inout) :: this

  end subroutine discrete_add_quadrature_points

  function integration(this, x, y) result(s)

    class(continuous_manifold), intent(in) :: this
    class(abstract_field)     , intent(in) :: x, y
    real(dp)                               :: s

    s = 0.0_dp
    error stop

  end function integration

  subroutine continuous_add_quadrature_points(this)

    class(continuous_manifold), intent(inout) :: this

    error stop

  end subroutine continuous_add_quadrature_points

  function nodal_enrich(this, z, g, goal_error) result(enriched)

    class(nodal)         , intent(inout) :: this
    class(abstract_field), intent(in)    :: z, g
    real(dp)             , intent(in)    :: goal_error
    logical                              :: enriched

    enriched = .false.

  end function nodal_enrich

  ! Unallocated: the discrete manifold that holds it is its unisolvent
  ! points
  function nodal_unisolvent_points(this) result(unisolvent_points)

    class(nodal)   , intent(in)  :: this
    class(manifold), allocatable :: unisolvent_points

  end function nodal_unisolvent_points

end module operation_field
