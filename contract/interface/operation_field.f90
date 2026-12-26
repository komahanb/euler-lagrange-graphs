!=====================================================================!
! Module for fields and the manifold they are defined on.
!
! A field is defined on a manifold. Both manifolds, continuous and
! discrete, have one interface: one member, the basis, and the inner
! product, with its quadrature points. The basis of the continuous
! manifold is its family (polynomial, spline, Fourier). The basis of
! the discrete manifold is nodal: one function per point, equal to one
! at its own point and zero at the others. A basis owns its unisolvent
! points, one per basis function, where restriction is the identity;
! they are the discrete manifold. A basis enriches as its family
! allows.
!
! A field restricts itself onto another manifold and prolongs itself
! back, with the target manifold as the argument, so a continuous field
! restricted onto the unisolvent points of its basis is a discrete
! field. The laws and the Lagrangian are fields too: the laws are a
! field paired with their multiplier, and the Lagrangian extends
! field (operation_lagrangian).
!
! The field, the manifold and the basis name each other, so they share
! one module, together with their concretions: the continuous and
! discrete field, the continuous and discrete manifold, and nodal, the
! basis of the discrete manifold. A family of the continuous manifold
! belongs to the example (front_end).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_field

  use iso_fortran_env, only : dp => real64, int64
  use graph_incidence, only : incidence_graph, GRAPH_SIDE_A
  use operation_cost , only : cost

  implicit none

  private
  public :: outcome, manifold, basis, field, continuous_field, discrete_field
  public :: continuous_manifold, discrete_manifold, nodal

  !=====================================================================!
  ! Type that models what a minimizer reports about z besides z itself
  ! (the solution and the multipliers): the norm of the stationarity,
  ! the estimate of the discretization error in the objective, which is
  ! zero until a discretization estimates it, and the adjoint error left
  ! where enrich's adjointness loop stopped above round-off, zero when
  ! it reached round-off.
  !=====================================================================!

  type :: outcome
     real(dp) :: stationarity  = huge(1.0_dp)   ! the norm of the stationarity
     real(dp) :: estimate      = 0.0_dp         ! the discretization error in the objective
     real(dp) :: adjoint_error = 0.0_dp         ! left where adjointness stopped above round-off
  end type outcome

  !=====================================================================!
  ! Type that models a manifold: its basis, and the inner product of the
  ! fields defined on it. Two maps join the manifold and the unisolvent
  ! points of its basis. Restriction R evaluates a continuous field at
  ! each unisolvent point. Prolongation P sums each discrete value times
  ! its nodal function. M is the inner product on the manifold, and M_h
  ! the inner product on the unisolvent points. Two axioms hold: the
  ! left inverse, R P = I, and adjointness, R^T M_h = M P. P R is then
  ! the M-orthogonal projection onto the basis. The three errors of
  ! these axioms, and enrich, are written here once, from R, P and the
  ! two inner products alone.
  !=====================================================================!

  type, abstract :: manifold

     class(basis), allocatable :: basis   ! a family, or nodal on the discrete manifold

   contains

     procedure(inner_product_interface)        , deferred        :: inner_product
     procedure(add_quadrature_points_interface), deferred        :: add_quadrature_points
     procedure                                 , non_overridable :: inverse_error
     procedure                                 , non_overridable :: adjoint_error
     procedure                                 , non_overridable :: projection_error
     procedure                                 , non_overridable :: enrich

  end type manifold

  !=====================================================================!
  ! Type that models the basis of a manifold: its family (polynomial,
  ! spline, Fourier), and its unisolvent points, where restriction is
  ! the identity. The unisolvent points are the discrete manifold. A
  ! nodal basis is the basis of the discrete manifold: one function per
  ! point, equal to one at its own point and zero at the others, so its
  ! unisolvent points are the discrete manifold that contains it. The
  ! enrich of the manifold calls the enrich of the basis.
  !=====================================================================!

  type, abstract :: basis

   contains

     procedure(enrich_interface)                   , deferred :: enrich
     procedure(unisolvent_points_interface)        , deferred :: unisolvent_points
     procedure(number_of_basis_functions_interface), deferred :: number_of_basis_functions

  end type basis

  !=====================================================================!
  ! Type that models a field on a manifold. When a share of the problem
  ! is set, the field is split by it: each part owns the values of the
  ! members of side A that it owns, and reads the values of its halo,
  ! through owned and halo of the share. The share is the partition of L
  ! % structure(), the same for every field of one minimization.
  !
  ! A field lives on its manifold, and the number of its values is the
  ! number of basis functions of the basis of its own manifold, through
  ! its own manifold pointer, manifold % basis %
  ! number_of_basis_functions(), read every time; a field keeps no count
  ! of its own, and is never counted by another field's basis. So when
  ! its manifold is enriched, the field is resized through that
  ! connection.
  !=====================================================================!

  type, abstract :: field

     class(manifold)       , pointer :: manifold => null()   ! the manifold it is defined on
     class(incidence_graph), pointer :: share    => null()   ! the partition it is split by, when set
     type(outcome)                   :: outcome              ! what a minimizer reports besides z

   contains

     procedure(add_interface)     , deferred        :: add                  ! this = this + other
     procedure(multiply_interface), deferred        :: multiply             ! this = factor * this
     procedure(map_interface)     , deferred        :: restriction          ! this, restricted onto omega
     procedure(map_interface)     , deferred        :: prolongation         ! this, prolonged onto omega
     procedure                    , non_overridable :: cost => field_cost   ! one exchange of a part's halo

  end type field

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the inner product of left and right over the
     ! manifold: the exact integral where the expression has a closed
     ! form, and otherwise a quadrature at points the inner product
     ! owns, enough to integrate exactly. These quadrature points may
     ! coincide with the unisolvent points of the basis, but nothing
     ! requires it.
     !----------------------------------------------------------------!

     pure function inner_product_interface(this, left, right) result(product)

       import :: manifold, field, dp

       class(manifold), intent(in) :: this
       class(field)   , intent(in) :: left, right
       real(dp)                    :: product

     end function inner_product_interface

     !----------------------------------------------------------------!
     ! Interface for the enrichment of the basis, as its family allows:
     ! in order, by knot insertion, or in modes. The residual of L, g,
     ! drives it against the goal error: the basis enriches each member
     ! (an element, a knot span, a mode) whose share of <z, g> exceeds
     ! an equal share of the goal error. There is no knob. True when the
     ! basis enriched anywhere; a nodal basis enriches nothing.
     !----------------------------------------------------------------!

     impure function enrich_interface(this, z, g, goal_error) result(enriched)

       import :: basis, field, dp

       class(basis), intent(inout) :: this
       class(field), intent(in)    :: z, g
       real(dp)    , intent(in)    :: goal_error
       logical                     :: enriched

     end function enrich_interface

     !----------------------------------------------------------------!
     ! Interface for the unisolvent points of the basis, where
     ! restriction is the identity. They are the discrete manifold, one
     ! point per basis function, chosen to drive inverse_error down on
     ! the basis as it is. Unallocated for a nodal basis, whose
     ! unisolvent points are the discrete manifold that contains it.
     !----------------------------------------------------------------!

     pure function unisolvent_points_interface(this) result(unisolvent_points)

       import :: basis, manifold

       class(basis)   , intent(in)  :: this
       class(manifold), allocatable :: unisolvent_points

     end function unisolvent_points_interface

     !----------------------------------------------------------------!
     ! Interface for the number of basis functions, read every time
     ! from the basis as it is. It is the number of the values of every
     ! field on a manifold with this basis, and of its unisolvent
     ! points.
     !----------------------------------------------------------------!

     pure function number_of_basis_functions_interface(this) result(number_of_basis_functions)

       import :: basis, int64

       class(basis)  , intent(in) :: this
       integer(int64)             :: number_of_basis_functions

     end function number_of_basis_functions_interface

     !----------------------------------------------------------------!
     ! Interface for adding quadrature points to the inner product.
     ! enrich calls it while adjoint_error is above round-off and
     ! falls. There is no knob. A discrete inner product is exact at
     ! its points and adds none.
     !----------------------------------------------------------------!

     pure subroutine add_quadrature_points_interface(this)

       import :: manifold

       class(manifold), intent(inout) :: this

     end subroutine add_quadrature_points_interface

     !----------------------------------------------------------------!
     ! Interface for adding another field to this one: this = this +
     ! other. other must be on the manifold and the basis of this; add
     ! never changes a basis. Prolongation onto an enriched basis is
     ! enrich's alone.
     !----------------------------------------------------------------!

     pure subroutine add_interface(this, other)

       import :: field

       class(field), intent(inout) :: this
       class(field), intent(in)    :: other

     end subroutine add_interface

     !----------------------------------------------------------------!
     ! Interface for scaling this field by factor: this = factor * this.
     !----------------------------------------------------------------!

     pure subroutine multiply_interface(this, factor)

       import :: field, dp

       class(field), intent(inout) :: this
       real(dp)    , intent(in)    :: factor

     end subroutine multiply_interface

     !----------------------------------------------------------------!
     ! Interface for the field on omega. Restriction R onto the
     ! unisolvent points of a basis evaluates a continuous field at each
     ! unisolvent point. Prolongation P from those points sums each
     ! discrete value times its nodal function. On the manifold of the
     ! field itself, both maps are the identity.
     !----------------------------------------------------------------!

     pure function map_interface(this, omega) result(mapped)

       import :: field, manifold

       class(field)   , intent(in)         :: this
       class(manifold), intent(in), target :: omega
       class(field)   , allocatable        :: mapped

     end function map_interface

  end interface

  !=====================================================================!
  ! Type that models a continuous field: its coefficients in a family.
  !=====================================================================!

  type, extends(field) :: continuous_field
   contains
     procedure :: add          => continuous_add
     procedure :: multiply     => continuous_multiply
     procedure :: restriction  => continuous_restriction
     procedure :: prolongation => continuous_prolongation
  end type continuous_field

  !=====================================================================!
  ! Type that models a discrete field: its coefficients in a nodal
  ! basis.
  !=====================================================================!

  type, extends(field) :: discrete_field
   contains
     procedure :: add          => discrete_add
     procedure :: multiply     => discrete_multiply
     procedure :: restriction  => discrete_restriction
     procedure :: prolongation => discrete_prolongation
  end type discrete_field

  !=====================================================================!
  ! Type that models the continuous manifold, Omega. Its basis is a
  ! family. Its inner product M is the exact integral where the
  ! expression has a closed form, and a quadrature at its own quadrature
  ! points otherwise.
  !=====================================================================!

  type, extends(manifold) :: continuous_manifold
   contains
     procedure :: inner_product         => continuous_inner_product
     procedure :: add_quadrature_points => continuous_add_quadrature_points
  end type continuous_manifold

  !=====================================================================!
  ! Type that models the discrete manifold. Its basis is nodal, and its
  ! inner product M_h is a sum over its points, exact there.
  !=====================================================================!

  type, extends(manifold) :: discrete_manifold
   contains
     procedure :: inner_product         => discrete_inner_product
     procedure :: add_quadrature_points => discrete_add_quadrature_points
  end type discrete_manifold

  !=====================================================================!
  ! Type that models a nodal basis: one function per point, equal to one
  ! at its own point and zero at the others. It enriches nothing, and
  ! its unisolvent points are the discrete manifold that contains it.
  !=====================================================================!

  type, extends(basis) :: nodal
   contains
     procedure :: enrich                    => nodal_enrich
     procedure :: unisolvent_points         => nodal_unisolvent_points
     procedure :: number_of_basis_functions => nodal_number_of_basis_functions
  end type nodal

contains

  !=====================================================================!
  ! inverse_error: the left inverse, R P = I.
  ! Start discrete. Prolong, then restrict. You get the same discrete
  ! field.
  ! The error is the distance from the start in M_h, || R P uh - uh
  ! ||_{M_h}, on the unisolvent points that uh is defined on. It checks
  ! a pick of unisolvent points: after every enrichment, enrich picks
  ! the points again, and inverse_error on the new pick must be at
  ! round-off. It is zero on a nodal basis.
  !=====================================================================!

  pure function inverse_error(this, uh) result(distance)

    class(manifold), intent(in), target :: this
    class(field)   , intent(in)         :: uh
    real(dp)                            :: distance
    class(field)   , allocatable        :: u, vh

    u  = uh % prolongation(this)
    vh = u % restriction(uh % manifold)
    call vh % multiply(-1.0_dp)
    call vh % add(uh)
    distance = sqrt(uh % manifold % inner_product(vh, vh))

  end function inverse_error

  !=====================================================================!
  ! adjoint_error: adjointness, R^T M_h = M P.
  ! Start with one field on each side. Restrict the continuous one and
  ! take the discrete inner product. Prolong the discrete one and take
  ! the continuous inner product. You get the same number.
  ! The error is the gap between the two numbers, | <R u, vh>_{M_h} -
  ! <u, P vh>_M |, on the unisolvent points that vh is defined on. It
  ! drives the quadrature points: while it is above round-off and falls,
  ! enrich calls add_quadrature_points. It is zero on a nodal basis.
  !=====================================================================!

  pure function adjoint_error(this, u, vh) result(gap)

    class(manifold), intent(in), target :: this
    class(field)   , intent(in)         :: u, vh
    real(dp)                            :: gap
    class(field)   , allocatable        :: uh, v

    uh  = u % restriction(vh % manifold)
    v   = vh % prolongation(this)
    gap = abs(vh % manifold % inner_product(uh, vh) - this % inner_product(u, v))

  end function adjoint_error

  !=====================================================================!
  ! projection_error: the projection, P R.
  ! Start continuous. Restrict, then prolong. You get the projection of
  ! the field onto the basis.
  ! The error is the distance from the start in M, || (I - P R) u ||_M:
  ! the discretization error. It drives enrichment: enrich returns
  ! without enriching when it is at round-off, the same test as
  ! inverse_error and adjoint_error. It is zero on a nodal basis.
  !=====================================================================!

  pure function projection_error(this, u) result(distance)

    class(manifold), intent(in), target  :: this
    class(field)   , intent(in)          :: u
    real(dp)                             :: distance
    class(manifold), allocatable, target :: unisolvent_points
    class(field)   , allocatable         :: uh, v

    distance          = 0.0_dp
    unisolvent_points = this % basis % unisolvent_points()

    if (.not. allocated(unisolvent_points)) return

    uh = u % restriction(unisolvent_points)
    v  = uh % prolongation(this)
    call v % multiply(-1.0_dp)
    call v % add(u)
    distance = sqrt(this % inner_product(v, v))

  end function projection_error

  !=====================================================================!
  ! One enrichment of the basis, written once, for z on this manifold
  ! against the goal error. When the projection error of z is at
  ! round-off, there is nothing to enrich and enrich returns false.
  ! Otherwise the basis enriches by the residual g, and enrich returns
  ! whether it did; a nodal basis enriches nothing.
  !
  ! The basis enriches in place, so enrich is the only place that holds
  ! both bases: while the basis enriches, z keeps the basis it is on in
  ! a copy of the manifold. There is one unisolvent point per basis
  ! function, and an enrichment adds basis functions, so the old points
  ! are never unisolvent on the enriched basis: enrich calls
  ! unisolvent_points again and restricts z, on the basis it is on, onto
  ! the new points. inverse_error on the new pick checks only that it
  ! holds R P = I to round-off. Then, before it returns, enrich prolongs
  ! z from the new points onto the enriched basis, so the next
  ! minimization starts from z on the enriched basis: z is put on the
  ! enriched manifold first, which resizes it to the enriched basis,
  ! since a field reads the number of its values from its manifold's
  ! basis, and the prolonged field, on the same manifold and basis, is
  ! added to it; add changes no basis.
  !
  ! While adjoint_error is above round-off and falls, enrich calls
  ! add_quadrature_points: the loop stops at round-off, or when an
  ! addition no longer lowers the adjoint error, the same exit as the
  ! enrichment loop in minimize, so it ends when the integrand does not
  ! close. There is no knob and no tolerance.
  !
  ! enrich does not loop over enrichments: the minimization is the only
  ! loop over enrichments, and it stops on the estimate.
  !=====================================================================!

  impure function enrich(this, z, g, goal_error) result(enriched)

    class(manifold), intent(inout), target :: this
    class(field)   , intent(inout)         :: z
    class(field)   , intent(in)            :: g
    real(dp)       , intent(in)            :: goal_error
    logical                                :: enriched
    class(manifold), allocatable, target   :: unisolvent_points
    class(field)   , allocatable           :: zh
    real(dp)                               :: gap, previous

    ! Nothing to enrich when the projection error of z is at round-off
    enriched = .false.

    if (this % projection_error(z) <= epsilon(1.0_dp) * sqrt(this % inner_product(z, z))) return

    ! z keeps the basis it is on, in a copy of the manifold, while the
    ! basis enriches where a member's share of <z, g> exceeds an equal
    ! share of the goal error
    allocate(z % manifold, source = this)
    enriched = this % basis % enrich(z, g, goal_error)

    ! The unisolvent points of the enriched basis, picked again, and z
    ! on them, from the basis it is on
    if (enriched) unisolvent_points = this % basis % unisolvent_points()
    if (enriched) zh                = z % restriction(unisolvent_points)

    ! The copy goes, and z is on the manifold again: its values are as
    ! many as the enriched basis has, read through that connection
    deallocate(z % manifold)
    z % manifold => this

    if (.not. enriched) return

    ! The new pick holds the left inverse, R P = I, to round-off
    if (this % inverse_error(zh) > epsilon(1.0_dp) * sqrt(unisolvent_points % inner_product(zh, zh))) &
         & error stop 'enrich: the unisolvent points do not hold R P = I'

    ! z, restricted onto the new unisolvent points, prolonged onto the
    ! enriched basis: z, resized through its manifold, is on the
    ! enriched basis, and the prolonged field is on it too, so both are
    ! on one basis when it is added
    call z % multiply(0.0_dp)
    call z % add(zh % prolongation(this))

    ! Adjointness, R^T M_h = M P: quadrature points are added until the
    ! adjoint error is at round-off or no longer falls, the same exit
    ! as the enrichment loop in minimize; no knob, no tolerance. Where
    ! it stops above round-off, the adjoint error left is reported in
    ! z % outcome
    previous = huge(1.0_dp)

    adjointness: do

       gap = this % adjoint_error(z, zh)

       if (gap <= epsilon(1.0_dp) * sqrt(this % inner_product(z, z))) exit
       if (gap >= previous) exit

       previous = gap
       call this % add_quadrature_points()

    end do adjointness

    ! The adjoint error left, when the loop stopped above round-off
    z % outcome % adjoint_error = merge(gap, 0.0_dp, gap >= previous)

  end function enrich

  !=====================================================================!
  ! The cost of one exchange of the halo of a part of the share: one
  ! exchange, sending the bytes of the values that the halo reads, one
  ! real(dp) for each side-A member of the halo. This is exact: the
  ! share is the partitioned structure, whose side-A members are the
  ! unknowns, one scalar each, as extent counts them; a field with
  ! several components at a point has one side-A member for each
  ! component. It depends only on the share, not on whether the field is
  ! continuous or discrete, so it is written once for every field. A
  ! field with no share has no halo.
  !=====================================================================!

  pure function field_cost(this, part) result(expense)

    class(field)  , intent(in) :: this
    integer(int64), intent(in) :: part
    type(cost)                 :: expense

    if (.not. associated(this % share)) return

    expense % num_exchanges = 1
    expense % bytes         = real(size(this % share % halo(GRAPH_SIDE_A, part), kind = int64), dp) * real(storage_size(1.0_dp) / 8, dp)

  end function field_cost

  !=====================================================================!
  ! Adds another field to this continuous field.
  !=====================================================================!

  pure subroutine continuous_add(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    error stop 'continuous_add: its body is not written yet; the interface states only its contract'

  end subroutine continuous_add

  !=====================================================================!
  ! Scales this continuous field by factor.
  !=====================================================================!

  pure subroutine continuous_multiply(this, factor)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: factor

    error stop 'continuous_multiply: its body is not written yet; the interface states only its contract'

  end subroutine continuous_multiply

  !=====================================================================!
  ! Restricts this continuous field onto omega: its values at the
  ! unisolvent points.
  !=====================================================================!

  pure function continuous_restriction(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped

    error stop 'continuous_restriction: its body is not written yet; the interface states only its contract'

  end function continuous_restriction

  !=====================================================================!
  ! Prolongs this continuous field onto omega.
  !=====================================================================!

  pure function continuous_prolongation(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped

    error stop 'continuous_prolongation: its body is not written yet; the interface states only its contract'

  end function continuous_prolongation

  !=====================================================================!
  ! Adds another field to this discrete field.
  !=====================================================================!

  pure subroutine discrete_add(this, other)

    class(discrete_field), intent(inout) :: this
    class(field)         , intent(in)    :: other

    error stop 'discrete_add: its body is not written yet; the interface states only its contract'

  end subroutine discrete_add

  !=====================================================================!
  ! Scales this discrete field by factor.
  !=====================================================================!

  pure subroutine discrete_multiply(this, factor)

    class(discrete_field), intent(inout) :: this
    real(dp)             , intent(in)    :: factor

    error stop 'discrete_multiply: its body is not written yet; the interface states only its contract'

  end subroutine discrete_multiply

  !=====================================================================!
  ! Restricts this discrete field onto omega.
  !=====================================================================!

  pure function discrete_restriction(this, omega) result(mapped)

    class(discrete_field), intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(field)         , allocatable        :: mapped

    error stop 'discrete_restriction: its body is not written yet; the interface states only its contract'

  end function discrete_restriction

  !=====================================================================!
  ! Prolongs this discrete field onto omega: each value times its nodal
  ! function, summed.
  !=====================================================================!

  pure function discrete_prolongation(this, omega) result(mapped)

    class(discrete_field), intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(field)         , allocatable        :: mapped

    error stop 'discrete_prolongation: its body is not written yet; the interface states only its contract'

  end function discrete_prolongation

  !=====================================================================!
  ! The continuous inner product M: the exact integral where the
  ! expression has a closed form, and a quadrature at the quadrature
  ! points otherwise.
  !=====================================================================!

  pure function continuous_inner_product(this, left, right) result(product)

    class(continuous_manifold), intent(in) :: this
    class(field)              , intent(in) :: left, right
    real(dp)                               :: product

    product = 0.0_dp

    error stop 'continuous_inner_product: its body is not written yet; the interface states only its contract'

  end function continuous_inner_product

  !=====================================================================!
  ! Adds quadrature points to the continuous inner product.
  !=====================================================================!

  pure subroutine continuous_add_quadrature_points(this)

    class(continuous_manifold), intent(inout) :: this

    error stop 'continuous_add_quadrature_points: its body is not written yet; the interface states only its contract'

  end subroutine continuous_add_quadrature_points

  !=====================================================================!
  ! The discrete inner product M_h: a sum over the points of the
  ! discrete manifold.
  !=====================================================================!

  pure function discrete_inner_product(this, left, right) result(product)

    class(discrete_manifold), intent(in) :: this
    class(field)            , intent(in) :: left, right
    real(dp)                             :: product

    product = 0.0_dp

    error stop 'discrete_inner_product: its body is not written yet; the interface states only its contract'

  end function discrete_inner_product

  !=====================================================================!
  ! A sum over the points is exact, so the discrete inner product adds
  ! no quadrature point.
  !=====================================================================!

  pure subroutine discrete_add_quadrature_points(this)

    class(discrete_manifold), intent(inout) :: this

  end subroutine discrete_add_quadrature_points

  !=====================================================================!
  ! A nodal basis enriches nothing.
  !=====================================================================!

  impure function nodal_enrich(this, z, g, goal_error) result(enriched)

    class(nodal), intent(inout) :: this
    class(field), intent(in)    :: z, g
    real(dp)    , intent(in)    :: goal_error
    logical                     :: enriched

    enriched = .false.

  end function nodal_enrich

  !=====================================================================!
  ! Unallocated: the unisolvent points of a nodal basis are the discrete
  ! manifold that contains it.
  !=====================================================================!

  pure function nodal_unisolvent_points(this) result(unisolvent_points)

    class(nodal)   , intent(in)  :: this
    class(manifold), allocatable :: unisolvent_points

  end function nodal_unisolvent_points

  !=====================================================================!
  ! The number of basis functions of a nodal basis: one per point of the
  ! discrete manifold that contains it.
  !=====================================================================!

  pure function nodal_number_of_basis_functions(this) result(number_of_basis_functions)

    class(nodal)  , intent(in) :: this
    integer(int64)             :: number_of_basis_functions

    number_of_basis_functions = 0

    error stop 'nodal_number_of_basis_functions: its body is not written yet; the interface states only its contract'

  end function nodal_number_of_basis_functions

end module operation_field
