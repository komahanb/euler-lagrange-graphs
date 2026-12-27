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
! field. The laws and the Lagrangian are special fields: a residual is
! the laws, each zero on a slice of the manifold, and the Lagrangian
! extends field (operation_lagrangian).
!
! One type, the law, serves them all. A law is an equation that is zero,
! or at most zero, on a manifold. The manifold satisfies it by its
! points: omega % slice(t - 2) is where the equation is zero. A field
! satisfies it by its values: omega % residual(u - 1) states it. The
! Lagrangian gives it a multiplier: lambda * r for a residual, kappa *
! face for a slice.
!
! The operators + - * / ** and the assignment = state a problem as
! mathematics writes it, and they are the only generics of the contract.
! The operators are declared on the manifold and on the field, and a
! residual and a Lagrangian inherit those of the field. The operators of
! a field are written once, for every kind, from the bindings that each
! kind supplies. Those that ask the kind of an operand have their bodies
! in a submodule, operation_field_arithmetic.
!
! What an operator makes is assigned by =. A manifold and a field take
! the assignment of Fortran. What an operator makes of residuals or of
! Lagrangians is declared a field, which Fortran does not assign to
! either of them, so = is defined for the two: L = J + lambda * r. It is
! not defined for the others, since gfortran 15 and 16 release what an
! operator made after the assignment of Fortran, and not after a defined
! one.
!
! No name stands on both sides of an assignment: h = f + g makes a new
! field, and f % add(g) adds in place. f = f + g is Fortran too, but
! gfortran 13 to 16 release a polymorphic f before they read the right
! side, so the result is wrong. omega = omega * line is the same case.
! tools/check_format.py refuses both.
!
! Four errors tell whether a manifold and its basis can be trusted. Each
! is one call on any kind of manifold, written once, and zero to
! round-off where its property is satisfied. Use them before a result is
! believed, and again after a mesh, a basis, a scheme or a shape is
! changed. The tables state what each one checks on the manifolds of an
! application.
!
! inverse_error(uh): restriction undoes prolongation, R P = I. A field
! given by its values gives the same values back.
!
!  manifold      zero when                  a larger value shows
!  ------------- -------------------------- --------------------------
!  time          the values at the          instants that coincide, or
!                instants determine the     a wrong order of the
!                polynomial of the scheme   stages
!  finite        the reconstruction in a    a reconstruction that
!  volumes       cell keeps the value of    loses mass
!                the cell
!  finite        a shape function is one    a wrong shape function, or
!  elements      at its own node and zero   nodes numbered in a wrong
!                at the others              order
!  splines       the points determine       a point missing in a knot
!                every control value        span
!  tiers         a rigid motion, read back  a coarse tier that its
!                from the elastic body, is  fine tier does not contain
!                the same motion
!  processors    a value sent to a halo     a halo that names the
!                and read back is the same  wrong member
!                value
!  design        the shape gives back the   two sets of numbers that
!                numbers it was made from   make one shape.
!
! adjoint_error(u, vh): restriction and prolongation are adjoint,
! R^T M_h = M P. The two inner products of a field and a discrete field
! are the same number.
!
!  manifold      zero when                  a larger value shows
!  ------------- -------------------------- --------------------------
!  time          the weights of the         a reverse march that is
!                instants are those of the  not the adjoint of the
!                scheme                     march
!  finite        a cell weighs its value    wrong volumes of the cells
!  volumes       by its volume
!  finite        the loads at the nodes do  too few quadrature points,
!  elements      the work of the load on    or loads that are not
!                the element                consistent
!  tiers         the force passed down      work gained or lost
!                does the work of the       between two fidelities
!                motion passed up
!  shared skin   the load on the structure  energy made where fluid
!                does the work of the flow  and structure meet
!                on it
!  processors    the sum of the shares is   a share that is lost, or
!                the adjoint of the copy    counted twice
!                to the halo
!  design        the gradient at the        a wrong gradient of the
!                points is passed to the    objective, with a correct
!                numbers by the adjoint of  state
!                the shape.
!
! projection_error(u): what the basis loses of a field, the norm of
! (I - P R) u. It is the discretization error, so it need not be zero:
! it must fall when the basis is enriched.
!
!  manifold      small when                 a large value shows
!  ------------- -------------------------- --------------------------
!  time          the polynomials of the     steps too long for a fast
!                scheme contain the motion  change
!  finite        the reconstruction         cells too large at a shock
!  volumes       contains the field         or in a boundary layer
!  finite        the shape functions        elements too large, or a
!  elements      contain the field          degree too low
!  shape         the mesh contains the      cells too large where the
!                curved skin and its        skin bends, or at a joint
!                joints
!  tiers         the coarse tier contains   a motion that needs the
!                the motion                 finer tier
!  design        the numbers can make the   an optimum that the
!                shape                      numbers cannot reach.
!
! closure_error(u, x): the manifold is closed by its boundary. The
! integral of a derivative is that of the values on the boundary,
! < du/dx, 1 > = < u, n_x >, which is Gauss's theorem.
!
!  manifold      zero when                  a larger value shows
!  ------------- -------------------------- --------------------------
!  time          the integral of du/dt is   a derivative and a
!                u(T) - u(0)                quadrature of the scheme
!                                           that do not match
!  finite        the normals of a cell add  a uniform flow that
!  volumes       up to zero                 produces a false force
!  finite        integration by parts is    too few quadrature points,
!  elements      satisfied                  or a wrong boundary term
!  space * time  the change inside is the   mass gained or lost as the
!                flux through the walls     mesh moves
!  processors    the faces that two parts   a face that is missing, or
!                share cancel               counted twice
!  design        the integral of dJ/ds is   a wrong derivative of the
!                the difference of J at     objective
!                the two ends.
!
! On a nodal basis restriction and prolongation change nothing, so the
! first three are zero there and show nothing: call them on the manifold
! whose basis is a family. The first two show that the discrete side
! agrees with itself, not that it is accurate. projection_error can fall
! while the derivative by a design variable stays wrong, when the pieces
! do not meet: closure_error and its derivative by that variable show
! it. No error shows that a law is stated wrongly; a second computation,
! apart from the first, does.
!
! The field, the manifold and the basis name each other, so they share
! one module, together with their concretions: the continuous and
! discrete field, the continuous and discrete residual, the continuous
! and discrete manifold, and nodal, the basis of the discrete manifold.
! A family of the continuous manifold belongs to the example
! (front_end).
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
  public :: law, residual, continuous_residual, discrete_residual
  public :: continuous_manifold, discrete_manifold, nodal
  public :: assignment(=)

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
  !
  ! A manifold has an orientation, the order in which its points and its
  ! coordinates are taken. The line from a to b and the line from b to a
  ! have the same points and are two manifolds, each the negative of the
  ! other.
  !
  ! The operators make a manifold of others and keep the orientation of
  ! each. A + B joins A and B along the points they share; a part that
  ! both have is there once, and cancels when its orientations are
  ! opposite. A sum of parts that overlap depends on their order: (A +
  ! A) - A is empty, and A + (A - A) is A.
  !
  ! A - B is A + (-B), so it takes B out of A only when B is a part of
  ! A. When the two overlap in part, the rest of B stays, reversed, and
  ! is measured with A: wing - fuselage is not the wing without the
  ! fuselage. A - A % slice(r) is A without its points that satisfy the
  ! law r, whether or not other points satisfy it too. The boundaries
  ! need the rule as it is: for a part C of A, boundary(A - C) is
  ! boundary(A) - boundary(C), where the faces that both have cancel.
  !
  ! A * B is the product, whose coordinates are those of A, then those
  ! of B. B * A has the same points, and the opposite orientation when A
  ! and B both have an odd dimension, as two lines have. A / B is the
  ! factor whose product with B is A. A ** n is the product of A with
  ! itself, n times.
  !
  ! So lines that each start where the one before them ends make a
  ! loop, ab + bc + cd + da, which has no boundary. With dc in place of
  ! cd it has one.
  !
  ! The coordinates of time, of space and of the design are those of
  ! three factors, time, space and design. A field of a factor is a
  ! field of the product, constant along the other factors, so an
  ! unknown of time alone is an unknown of the factor time.
  !
  ! A portion of a manifold is a manifold too, defined in one of two
  ! ways. The implicit one is by an equation: slice takes the points
  ! where it is zero, one dimension less, or at most zero, of the same
  ! dimension and ending where it is zero. The explicit one is by a
  ! formula: parametrization takes the points whose coordinates are the
  ! given fields of another manifold, whose own coordinates are the
  ! parameters.
  !
  ! boundary is where the manifold ends. A manifold is made of pieces:
  ! those that its laws bound, or the cells of a discrete manifold. Its
  ! wireframe is where the pieces end and meet, one dimension less, and
  ! incidence tells which pieces meet at which part of it. So a surface
  ! has a wireframe of lines, a volume one of surfaces, and a line one
  ! of points. The lines that are drawn for a volume are the wireframe
  ! of its boundary. The boundary is the parts of the wireframe that
  ! belong to one piece alone. When A and B share no more than their
  ! boundaries, that of A + B is the sum of the two. That of A * B is
  ! boundary(A) * B plus A * boundary(B), or minus when A has an odd
  ! dimension.
  !
  ! One inner product measures every portion. That of one with one is
  ! the volume, the area, the length or the number of points, and that
  ! of a field with one is its integral there. Gauss's theorem joins the
  ! portion M and its boundary, for each coordinate x along M, with n
  ! the normal:
  !
  !      < df/dx, 1 >  on M   =   < f, n_x >  on the boundary of M.
  !=====================================================================!

  type, abstract :: manifold

     class(basis), allocatable :: basis      ! a family, or nodal on the discrete manifold
     class(field), allocatable :: equation   ! of a slice: the one equation zero at its points

   contains

     procedure(inner_product_interface)        , deferred :: inner_product
     procedure(add_quadrature_points_interface), deferred :: add_quadrature_points

     ! The fields of the manifold, and the laws stated on it
     procedure(coordinate_interface), deferred :: coordinate   ! a coordinate, by its name
     procedure(unknown_interface)   , deferred :: unknown      ! an unknown, by its name
     procedure(normal_interface)    , deferred :: normal       ! a component of its unit normal
     procedure(law_interface)       , deferred :: residual     ! the law that an equation is zero here
     procedure(law_interface)       , deferred :: inequality   ! the law that it is at most zero here

     ! The portions of the manifold, and its factors
     procedure(slice_interface)          , deferred :: slice             ! the points that satisfy an equation
     procedure(parametrization_interface), deferred :: parametrization   ! the points at given coordinates
     procedure(portion_interface)        , deferred :: boundary          ! where the manifold ends
     procedure(portion_interface)        , deferred :: wireframe         ! where its pieces end and meet
     procedure(incidence_interface)      , deferred :: incidence         ! which pieces meet where
     procedure(factor_interface)         , deferred :: time              ! the factor of the instants
     procedure(factor_interface)         , deferred :: space             ! the factor of the places
     procedure(factor_interface)         , deferred :: design            ! the factor of the design variables

     ! The manifolds made of others
     procedure(manifold_interface), deferred        :: sum
     procedure(negative_interface), deferred        :: negative   ! the opposite orientation
     procedure(manifold_interface), deferred        :: product
     procedure(manifold_interface), deferred        :: quotient
     procedure                                      :: difference => manifold_difference
     procedure                                      :: power      => manifold_power
     procedure                    , non_overridable :: inverse_error
     procedure                    , non_overridable :: adjoint_error
     procedure                    , non_overridable :: projection_error
     procedure                    , non_overridable :: closure_error
     procedure                    , non_overridable :: enrich

     ! The operators on manifolds
     generic :: operator(+)  => sum
     generic :: operator(-)  => difference, negative
     generic :: operator(*)  => product
     generic :: operator(/)  => quotient
     generic :: operator(**) => power

  end type manifold

  !=====================================================================!
  ! Type that models the basis of a manifold: its family (polynomial,
  ! spline, Fourier), and its unisolvent points, where restriction is
  ! the identity. The time families, the finite elements, the finite
  ! volumes and the splines of the library are all kinds of basis. The
  ! unisolvent points are the discrete manifold. A nodal basis is the
  ! basis of the discrete manifold: one function per point, equal to one
  ! at its own point and zero at the others, so its unisolvent points
  ! are the discrete manifold that contains it. The enrich of the
  ! manifold calls the enrich of the basis.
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
  !
  ! The operators make a new field, whose value at a point is the
  ! operator on the values of the operands there; a real is a constant
  ! field. Both operands are on one manifold. Restriction keeps the
  ! operators: the restriction of f + g is the sum of the restrictions
  ! of f and g, and so for the other four. The operators copy their
  ! operands, and a copy of an unknown is the same unknown. A solver
  ! updates its fields in place, by add and multiply.
  !
  ! The specific procedures of the operators are private and not
  ! non_overridable: gfortran calls a non_overridable one through an
  ! empty address when the operands are class(field).
  !=====================================================================!

  type, abstract :: field

     class(manifold)       , pointer :: manifold => null()   ! the manifold it is defined on
     class(incidence_graph), pointer :: share    => null()   ! the partition it is split by, when set
     type(outcome)                   :: outcome              ! what a minimizer reports besides z

   contains

     procedure(add_interface)         , deferred        :: add                  ! this = this + other
     procedure(multiply_interface)    , deferred        :: multiply             ! this = factor * this
     procedure(add_constant_interface), deferred        :: add_constant         ! this = this + value
     procedure(field_interface)       , deferred        :: multiply_field       ! this = this * other
     procedure(field_interface)       , deferred        :: divide_field         ! this = this / other
     procedure(raise_interface)       , deferred        :: raise                ! this = this ** exponent
     procedure(derivative_interface)  , deferred        :: derivative           ! along one coordinate or several
     procedure(partial_interface)     , deferred        :: partial              ! in the unknown z
     procedure(dot_interface)         , deferred        :: dot                  ! the products of the components, summed
     procedure(value_interface)       , deferred        :: value                ! this, where the unknowns are those of z
     procedure(values_interface)      , deferred        :: values               ! its numbers, point after point
     procedure(map_interface)         , deferred        :: restriction          ! this, restricted onto omega
     procedure(map_interface)         , deferred        :: prolongation         ! this, prolonged onto omega
     procedure                        , non_overridable :: cost => field_cost   ! one exchange of a part's halo

     ! The operators, for two fields, a field and a real, and a real
     ! and a field
     procedure, private              :: field_sum
     procedure, private              :: field_real_sum
     procedure, private, pass(right) :: real_field_sum
     procedure, private              :: field_difference
     procedure, private              :: field_real_difference
     procedure, private, pass(right) :: real_field_difference
     procedure, private              :: field_negative
     procedure, private              :: field_product
     procedure, private              :: field_manifold_product
     procedure, private              :: field_real_product
     procedure, private, pass(right) :: real_field_product
     procedure, private              :: field_quotient
     procedure, private              :: field_real_quotient
     procedure, private, pass(right) :: real_field_quotient
     procedure, private              :: field_integer_power
     procedure, private              :: field_real_power

     generic :: operator(+)  => field_sum, field_real_sum, real_field_sum
     generic :: operator(-)  => field_difference, field_real_difference, real_field_difference, field_negative
     generic :: operator(*)  => field_product, field_manifold_product, field_real_product, real_field_product
     generic :: operator(/)  => field_quotient, field_real_quotient, real_field_quotient
     generic :: operator(**) => field_integer_power, field_real_power

  end type field

  !=====================================================================!
  ! Type that models one law, the implicit definition: its equation is
  ! zero on a slice of the manifold, or at most zero when the law is an
  ! inequality. A residual is made of laws, which its fields satisfy. A
  ! slice of a manifold satisfies a law by its points, and keeps the
  ! equation alone, from which residual states the law. In both, a
  ! multiplier makes the law a term of a Lagrangian.
  !=====================================================================!

  type :: law

     class(field)   , allocatable :: equation               ! zero where the law applies
     class(manifold), allocatable :: slice                  ! where the law applies, a copy that the law keeps
     logical                      :: inequality = .false.   ! at most zero, in place of zero

  end type law

  !=====================================================================!
  ! Type that models a residual: the laws. A residual is a special
  ! field: its values are those of the equations, and it states that
  ! they vanish. So its operators are those of a field, with a law's
  ! meaning:
  !
  !      r + s           the laws of both, joined
  !      r - s           the laws of r without those of s
  !      r * s, r / s    the equations, multiplied or divided one by one
  !      r ** n          the equations, raised, as in least squares
  !      a * r, r / a    the equations, scaled by a number
  !      lambda * r      the term of a law and its multiplier.
  !
  ! An inequality is scaled by a positive number alone. Only a law joins
  ! a law, so neither a field nor a number is added to one. Joined laws
  ! apply together, so omega % slice(r + s) is where both are satisfied.
  !=====================================================================!

  type, abstract, extends(field) :: residual

     type(law), allocatable :: laws(:)   ! in the order they are joined

   contains

     procedure, non_overridable :: add            => residual_add              ! the laws of other, joined
     procedure, non_overridable :: multiply       => residual_multiply         ! the equations, scaled
     procedure, non_overridable :: add_constant   => residual_add_constant     ! refused: only a law joins a law
     procedure, non_overridable :: multiply_field => residual_multiply_field   ! the equations, one by one
     procedure, non_overridable :: divide_field   => residual_divide_field     ! the equations, one by one
     procedure, non_overridable :: raise          => residual_raise            ! the equations, one by one
     procedure, non_overridable :: derivative     => residual_derivative       ! the equations, one by one
     procedure, non_overridable :: partial        => residual_partial          ! the equations, one by one
     procedure, non_overridable :: dot            => residual_dot              ! the equations, one by one
     procedure, non_overridable :: value          => residual_value            ! the equations, one by one
     procedure, non_overridable :: values         => residual_values           ! the equations, one after another
     procedure, non_overridable :: restriction    => residual_restriction      ! each law, on omega
     procedure, non_overridable :: prolongation   => residual_prolongation     ! each law, on omega
     procedure, private         :: refuse_inequality

  end type residual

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

     impure function unisolvent_points_interface(this) result(unisolvent_points)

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
     ! Interface for a coordinate of the manifold, by its name.
     !----------------------------------------------------------------!

     impure function coordinate_interface(this, name) result(coordinate)

       import :: manifold, field

       class(manifold) , intent(in), target :: this
       character(len=*), intent(in)         :: name
       class(field)    , allocatable        :: coordinate

     end function coordinate_interface

     !----------------------------------------------------------------!
     ! Interface for an unknown of the manifold, by its name: a field of
     ! num_components components, or of one when it is absent, whose
     ! values a minimization finds. One name is one unknown.
     !----------------------------------------------------------------!

     impure function unknown_interface(this, name, num_components) result(unknown)

       import :: manifold, field

       class(manifold) , intent(in), target   :: this
       character(len=*), intent(in)           :: name
       integer         , intent(in), optional :: num_components
       class(field)    , allocatable          :: unknown

     end function unknown_interface

     !----------------------------------------------------------------!
     ! Interface for the slice of this manifold by an equation: the
     ! points where the equation is zero, of one dimension less. The
     ! equation reads coordinates, design variables or unknowns, so a
     ! slice follows the design and the state. A residual is taken as
     ! its laws, one after the other: an inequality keeps the points
     ! where its equation is at most zero, of the same dimension, and
     ! two laws keep the points that satisfy both.
     !
     ! A slice belongs to its points, not to the way its equation is
     ! written: 2 g gives the slice of g, and -g the same points with
     ! the opposite normal and orientation. An equation that is zero
     ! nowhere, or whose gradient is zero where it is, as g ** 2,
     ! defines no slice and stops the program; an inequality that is
     ! satisfied nowhere has no point. The gradient is along the
     ! coordinates of space, or of time when the equation reads time
     ! alone, never along the design.
     !
     ! A slice A keeps the equation that is zero at its points, so it
     ! has a multiplier: kappa * A. Points that satisfy two equations
     ! have two multipliers, so A keeps neither, and each law is stated
     ! by itself: kappa * A % residual(g). The order of the laws changes
     ! nothing, nor does slicing a slice in place of both at once.
     !----------------------------------------------------------------!

     impure function slice_interface(this, equation) result(slice)

       import :: manifold, field

       class(manifold), intent(in)  :: this
       class(field)   , intent(in)  :: equation
       class(manifold), allocatable :: slice

     end function slice_interface

     !----------------------------------------------------------------!
     ! Interface for the points of this manifold at given coordinates.
     ! There is one field for each coordinate of this manifold, in their
     ! order. All are fields of one other manifold, whose coordinates
     ! are the parameters: plane % parametrization(r cos(a), r sin(a))
     ! is a circle, whose parameter is the angle a. The points take the
     ! orientation of the parameters, so a mirror image has the opposite
     ! one, and joins what it mirrors by -. Two parts of the parameters
     ! may have the same points, as the two ends of the circle do; they
     ! are added as two manifolds are.
     !----------------------------------------------------------------!

     impure function parametrization_interface(this, first, second, third, fourth) result(points)

       import :: manifold, field

       class(manifold), intent(in)           :: this
       class(field)   , intent(in)           :: first
       class(field)   , intent(in), optional :: second, third, fourth
       class(manifold), allocatable          :: points

     end function parametrization_interface

     !----------------------------------------------------------------!
     ! Interface for the boundary or the wireframe of the manifold, of
     ! one dimension less. The boundary has no boundary of its own. The
     ! wireframe has each of its parts once, however many pieces meet
     ! there. Followed by the orientation of the boundary, the outward
     ! normal gives that of the manifold.
     !----------------------------------------------------------------!

     impure function portion_interface(this) result(portion)

       import :: manifold

       class(manifold), intent(in)  :: this
       class(manifold), allocatable :: portion

     end function portion_interface

     !----------------------------------------------------------------!
     ! Interface for the incidence of the pieces of the manifold, side
     ! A, and the parts of its wireframe, side B: the faces of cells, or
     ! the edges of surfaces. Two pieces that meet at a face have
     ! opposite roles there, so what leaves one enters the other: the
     ! face leaves its tail, of role +1, and enters its head, of role
     ! -1. So a line has the role +1 at the point where it ends and -1
     ! at the point where it starts. A face with one piece alone is on
     ! the boundary. The mesh of a discrete manifold is a kind of
     ! incidence graph.
     !----------------------------------------------------------------!

     impure function incidence_interface(this) result(incidence)

       import :: manifold, incidence_graph

       class(manifold)       , intent(in)  :: this
       class(incidence_graph), allocatable :: incidence

     end function incidence_interface

     !----------------------------------------------------------------!
     ! Interface for a factor of the manifold: time, whose points are
     ! the instants, space, whose points are the places, or design,
     ! whose points are the values of the design variables. The manifold
     ! is their product, in the order in which it was written. A
     ! manifold without that factor stops the program.
     !----------------------------------------------------------------!

     impure function factor_interface(this) result(factor)

       import :: manifold

       class(manifold), intent(in)  :: this
       class(manifold), allocatable :: factor

     end function factor_interface

     !----------------------------------------------------------------!
     ! Interface for the component of the unit normal along a
     ! coordinate, a field of this manifold. The normal of a slice is
     ! along the gradient of its equation. That of a boundary points
     ! outward and lies in the manifold that the boundary belongs to:
     ! that of the ends of a line lies along the line. In each case, the
     ! normal and then the orientation of the slice or of the boundary
     ! give the orientation of the manifold it was taken from, and this
     ! rule also gives the normal of a parametrization among the
     ! coordinates, of a negative, which is the opposite one, and of a
     ! product: that of face * time points outward, and that of time *
     ! face inward.
     !----------------------------------------------------------------!

     impure function normal_interface(this, coordinate) result(component)

       import :: manifold, field

       class(manifold), intent(in), target :: this
       class(field)   , intent(in)         :: coordinate
       class(field)   , allocatable        :: component

     end function normal_interface

     !----------------------------------------------------------------!
     ! Interface for the law that an equation is zero on this manifold,
     ! or at most zero on it.
     !----------------------------------------------------------------!

     impure function law_interface(this, equation) result(law)

       import :: manifold, field, residual

       class(manifold), intent(in)  :: this
       class(field)   , intent(in)  :: equation
       class(residual), allocatable :: law

     end function law_interface

     !----------------------------------------------------------------!
     ! Interface for a manifold made of this manifold and other, in this
     ! order: their sum, product or quotient. Both are of one kind, and
     ! the result is of that kind.
     !----------------------------------------------------------------!

     impure function manifold_interface(this, other) result(made)

       import :: manifold

       class(manifold), intent(in)  :: this, other
       class(manifold), allocatable :: made

     end function manifold_interface

     !----------------------------------------------------------------!
     ! Interface for the points of this manifold with the opposite
     ! orientation. The slice by g becomes the slice by -g.
     !----------------------------------------------------------------!

     impure function negative_interface(this) result(negative)

       import :: manifold

       class(manifold), intent(in)  :: this
       class(manifold), allocatable :: negative

     end function negative_interface

     !----------------------------------------------------------------!
     ! Interface for adding another field to this one: this = this +
     ! other. other must be on the manifold and the basis of this; add
     ! never changes a basis. Prolongation onto an enriched basis is
     ! enrich's alone. An empty field is zero and takes the manifold of
     ! other, so add is impure.
     !----------------------------------------------------------------!

     impure subroutine add_interface(this, other)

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
     ! Interface for adding a constant to this field: this = this +
     ! value. Added to an empty field, which is zero, value makes the
     ! constant field.
     !----------------------------------------------------------------!

     pure subroutine add_constant_interface(this, value)

       import :: field, dp

       class(field), intent(inout) :: this
       real(dp)    , intent(in)    :: value

     end subroutine add_constant_interface

     !----------------------------------------------------------------!
     ! Interface for the product or the quotient with another field at
     ! each point: this = this * other, or this = this / other. other is
     ! on the manifold of this. A Lagrangian joins the laws of other, so
     ! the interface is impure, as that of add.
     !----------------------------------------------------------------!

     impure subroutine field_interface(this, other)

       import :: field

       class(field), intent(inout) :: this
       class(field), intent(in)    :: other

     end subroutine field_interface

     !----------------------------------------------------------------!
     ! Interface for the power of this field at each point: this = this
     ! ** exponent. An exponent that is a whole number multiplies, so
     ! the values may be negative.
     !----------------------------------------------------------------!

     pure subroutine raise_interface(this, exponent)

       import :: field, dp

       class(field), intent(inout) :: this
       real(dp)    , intent(in)    :: exponent

     end subroutine raise_interface

     !----------------------------------------------------------------!
     ! Interface for the derivative of this field along a coordinate, or
     ! along several, one after the other: u % derivative(t, t) is the
     ! second derivative in time.
     !----------------------------------------------------------------!

     impure function derivative_interface(this, first, second, third, fourth) result(derivative)

       import :: field

       class(field), intent(in)           :: this
       class(field), intent(in)           :: first
       class(field), intent(in), optional :: second, third, fourth
       class(field), allocatable          :: derivative

     end function derivative_interface

     !----------------------------------------------------------------!
     ! Interface for the partial derivative of this field in the unknown
     ! z, taken at the values that z has. That of a Lagrangian, in the
     ! field of all its unknowns, is dL/dz, over the three blocks alike.
     ! Stationarity is the condition that it vanishes, which Newton
     ! drives to the estimate.
     !----------------------------------------------------------------!

     impure function partial_interface(this, z) result(g)

       import :: field

       class(field), intent(in)  :: this, z
       class(field), allocatable :: g

     end function partial_interface

     !----------------------------------------------------------------!
     ! Interface for the dot product with another field at each point:
     ! the products of their components, summed. It has one component.
     !----------------------------------------------------------------!

     impure function dot_interface(this, other) result(product)

       import :: field

       class(field), intent(in)  :: this, other
       class(field), allocatable :: product

     end function dot_interface

     !----------------------------------------------------------------!
     ! Interface for this field, where each unknown that it reads has
     ! the values of that unknown in z, a solution or an estimate of
     ! one. An unknown reads its own values: u % value(z).
     !----------------------------------------------------------------!

     impure function value_interface(this, z) result(value)

       import :: field

       class(field), intent(in)  :: this, z
       class(field), allocatable :: value

     end function value_interface

     !----------------------------------------------------------------!
     ! Interface for the numbers of this field, point after point, the
     ! components of each point together. A field that still reads an
     ! unknown without values has none and stops the program.
     !----------------------------------------------------------------!

     pure function values_interface(this) result(values)

       import :: field, dp

       class(field), intent(in)  :: this
       real(dp)    , allocatable :: values(:)

     end function values_interface

     !----------------------------------------------------------------!
     ! Interface for the field on omega. Restriction R onto the
     ! unisolvent points of a basis evaluates a continuous field at each
     ! unisolvent point. Prolongation P from those points sums each
     ! discrete value times its nodal function. On the manifold of the
     ! field itself, both maps are the identity.
     !----------------------------------------------------------------!

     impure function map_interface(this, omega) result(mapped)

       import :: field, manifold

       class(field)   , intent(in)         :: this
       class(manifold), intent(in), target :: omega
       class(field)   , allocatable        :: mapped

     end function map_interface

  end interface

  !=====================================================================!
  ! The assignment of what an operator makes of residuals.
  !=====================================================================!

  interface assignment(=)
     module procedure assign_residual
  end interface assignment(=)

  interface

     !----------------------------------------------------------------!
     ! Interface for f + g; its body is in operation_field_arithmetic,
     ! since the sum of a field and a Lagrangian is a Lagrangian.
     !----------------------------------------------------------------!

     module impure function field_sum(left, right) result(sum)
       class(field), intent(in)  :: left, right
       class(field), allocatable :: sum
     end function field_sum

     !----------------------------------------------------------------!
     ! Interface for f - g; its body is in operation_field_arithmetic,
     ! since the difference of two residuals removes laws.
     !----------------------------------------------------------------!

     module impure function field_difference(left, right) result(difference)
       class(field), intent(in)  :: left, right
       class(field), allocatable :: difference
     end function field_difference

     !----------------------------------------------------------------!
     ! Interface for f * g; its body is in operation_field_arithmetic,
     ! since the product of a field and a law is a Lagrangian.
     !----------------------------------------------------------------!

     module impure function field_product(left, right) result(product)
       class(field), intent(in)  :: left, right
       class(field), allocatable :: product
     end function field_product

     !----------------------------------------------------------------!
     ! Interface for f * A, for a slice A; its body is in
     ! operation_field_arithmetic, since the product of a multiplier and
     ! the law of a slice is a Lagrangian.
     !----------------------------------------------------------------!

     module impure function field_manifold_product(left, right) result(product)
       class(field)   , intent(in)  :: left
       class(manifold), intent(in)  :: right
       class(field)   , allocatable :: product
     end function field_manifold_product

     !----------------------------------------------------------------!
     ! Interface for f / g; its body is in operation_field_arithmetic,
     ! since a field divided by a Lagrangian is a Lagrangian.
     !----------------------------------------------------------------!

     module impure function field_quotient(left, right) result(quotient)
       class(field), intent(in)  :: left, right
       class(field), allocatable :: quotient
     end function field_quotient

     !----------------------------------------------------------------!
     ! Interface for f / a; its body is in operation_field_arithmetic,
     ! which makes the constant field a.
     !----------------------------------------------------------------!

     module impure function field_real_quotient(left, right) result(quotient)
       class(field), intent(in)  :: left
       real(dp)    , intent(in)  :: right
       class(field), allocatable :: quotient
     end function field_real_quotient

     !----------------------------------------------------------------!
     ! Interface for a / f; its body is in operation_field_arithmetic,
     ! which makes the constant field a.
     !----------------------------------------------------------------!

     module impure function real_field_quotient(left, right) result(quotient)
       real(dp)    , intent(in)  :: left
       class(field), intent(in)  :: right
       class(field), allocatable :: quotient
     end function real_field_quotient

  end interface

  !=====================================================================!
  ! Type that models a continuous field: its coefficients in a family,
  ! or the expression that the operators make of other fields.
  !=====================================================================!

  type, extends(field) :: continuous_field
   contains
     procedure :: add            => continuous_add
     procedure :: multiply       => continuous_multiply
     procedure :: add_constant   => continuous_add_constant
     procedure :: multiply_field => continuous_multiply_field
     procedure :: divide_field   => continuous_divide_field
     procedure :: raise          => continuous_raise
     procedure :: derivative     => continuous_derivative
     procedure :: partial        => continuous_partial
     procedure :: dot            => continuous_dot
     procedure :: value          => continuous_value
     procedure :: values         => continuous_values
     procedure :: restriction    => continuous_restriction
     procedure :: prolongation   => continuous_prolongation
  end type continuous_field

  !=====================================================================!
  ! Type that models a discrete field: its coefficients in a nodal
  ! basis.
  !=====================================================================!

  type, extends(field) :: discrete_field
   contains
     procedure :: add            => discrete_add
     procedure :: multiply       => discrete_multiply
     procedure :: add_constant   => discrete_add_constant
     procedure :: multiply_field => discrete_multiply_field
     procedure :: divide_field   => discrete_divide_field
     procedure :: raise          => discrete_raise
     procedure :: derivative     => discrete_derivative
     procedure :: partial        => discrete_partial
     procedure :: dot            => discrete_dot
     procedure :: value          => discrete_value
     procedure :: values         => discrete_values
     procedure :: restriction    => discrete_restriction
     procedure :: prolongation   => discrete_prolongation
  end type discrete_field

  !=====================================================================!
  ! Type that models a continuous residual: laws whose equations are
  ! continuous fields. All it does is written once, in residual.
  !=====================================================================!

  type, extends(residual) :: continuous_residual
  end type continuous_residual

  !=====================================================================!
  ! Type that models a discrete residual: laws whose equations are
  ! discrete fields. All it does is written once, in residual.
  !=====================================================================!

  type, extends(residual) :: discrete_residual
  end type discrete_residual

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
     procedure :: coordinate            => continuous_coordinate
     procedure :: unknown               => continuous_unknown
     procedure :: normal                => continuous_normal
     procedure :: residual              => continuous_law
     procedure :: inequality            => continuous_inequality
     procedure :: slice                 => continuous_slice
     procedure :: parametrization       => continuous_parametrization
     procedure :: boundary              => continuous_boundary
     procedure :: wireframe             => continuous_wireframe
     procedure :: incidence             => continuous_incidence
     procedure :: time                  => continuous_time
     procedure :: space                 => continuous_space
     procedure :: design                => continuous_design
     procedure :: sum                   => continuous_sum
     procedure :: negative              => continuous_negative
     procedure :: product               => continuous_product
     procedure :: quotient              => continuous_quotient
  end type continuous_manifold

  !=====================================================================!
  ! Type that models the discrete manifold. Its basis is nodal, and its
  ! inner product M_h is a sum over its points, exact there.
  !=====================================================================!

  type, extends(manifold) :: discrete_manifold
   contains
     procedure :: inner_product         => discrete_inner_product
     procedure :: add_quadrature_points => discrete_add_quadrature_points
     procedure :: coordinate            => discrete_coordinate
     procedure :: unknown               => discrete_unknown
     procedure :: normal                => discrete_normal
     procedure :: residual              => discrete_law
     procedure :: inequality            => discrete_inequality
     procedure :: slice                 => discrete_slice
     procedure :: parametrization       => discrete_parametrization
     procedure :: boundary              => discrete_boundary
     procedure :: wireframe             => discrete_wireframe
     procedure :: incidence             => discrete_incidence
     procedure :: time                  => discrete_time
     procedure :: space                 => discrete_space
     procedure :: design                => discrete_design
     procedure :: sum                   => discrete_sum
     procedure :: negative              => discrete_negative
     procedure :: product               => discrete_product
     procedure :: quotient              => discrete_quotient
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

  impure function inverse_error(this, uh) result(distance)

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

  impure function adjoint_error(this, u, vh) result(gap)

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

  impure function projection_error(this, u) result(distance)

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
  ! closure_error: Gauss's theorem, < du/dx, 1 > = < u, n_x >.
  ! Differentiate u along a coordinate and integrate over the manifold.
  ! Take u on the boundary and integrate it times the component of the
  ! outward normal along that coordinate. You get the same number.
  ! The error is the gap between the two numbers. It is above round-off
  ! when the derivative, the quadrature, the normal and the boundary do
  ! not belong together.
  !
  ! For u = 1 the derivative is zero, so the normals of the boundary add
  ! up to zero. A skin that has no volume behind it is checked by that
  ! sum alone, skin % inner_product(skin % normal(x), one): for any
  ! other u on a curved skin the theorem has a term in the curvature.
  !
  ! The sum must be zero for every design, so its derivative by a design
  ! variable must be zero too. Check both where components are joined: a
  ! gap that falls with the mesh can still move with the design.
  !=====================================================================!

  impure function closure_error(this, u, coordinate) result(gap)

    class(manifold), intent(in), target  :: this
    class(field)   , intent(in)          :: u, coordinate
    real(dp)                             :: gap
    class(manifold), allocatable, target :: ends
    class(field)   , allocatable         :: slope, one, edge, component

    slope     = u % derivative(coordinate)
    one       = u ** 0
    ends      = this % boundary()
    edge      = u % restriction(ends)
    component = ends % normal(coordinate)
    gap       = abs(this % inner_product(slope, one) - ends % inner_product(edge, component))

  end function closure_error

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
  ! A - B: B is added with the opposite orientation.
  !=====================================================================!

  impure function manifold_difference(this, other) result(difference)

    class(manifold), intent(in)  :: this, other
    class(manifold), allocatable :: difference

    difference = this % sum(other % negative())

  end function manifold_difference

  !=====================================================================!
  ! A ** n: the product of this manifold with itself, exponent times.
  !=====================================================================!

  impure function manifold_power(this, exponent) result(power)

    class(manifold), intent(in)  :: this
    integer        , intent(in)  :: exponent
    class(manifold), allocatable :: power, longer
    integer                      :: factor

    if (exponent < 1) error stop 'manifold_power: a manifold is multiplied with itself once at least'

    allocate(power, source = this)

    factors: do factor = 2, exponent

       longer = power % product(this)
       call move_alloc(longer, power)

    end do factors

  end function manifold_power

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
  ! f + a: the constant a is added to a copy of f.
  !=====================================================================!

  impure function field_real_sum(left, right) result(sum)

    class(field), intent(in)  :: left
    real(dp)    , intent(in)  :: right
    class(field), allocatable :: sum

    allocate(sum, source = left)
    call sum % add_constant(right)

  end function field_real_sum

  !=====================================================================!
  ! a + f: the constant a is added to a copy of f.
  !=====================================================================!

  impure function real_field_sum(left, right) result(sum)

    real(dp)    , intent(in)  :: left
    class(field), intent(in)  :: right
    class(field), allocatable :: sum

    allocate(sum, source = right)
    call sum % add_constant(left)

  end function real_field_sum

  !=====================================================================!
  ! f - a: the constant -a is added to a copy of f.
  !=====================================================================!

  impure function field_real_difference(left, right) result(difference)

    class(field), intent(in)  :: left
    real(dp)    , intent(in)  :: right
    class(field), allocatable :: difference

    allocate(difference, source = left)
    call difference % add_constant(-right)

  end function field_real_difference

  !=====================================================================!
  ! a - f: the constant a is added to the negative of f.
  !=====================================================================!

  impure function real_field_difference(left, right) result(difference)

    real(dp)    , intent(in)  :: left
    class(field), intent(in)  :: right
    class(field), allocatable :: difference

    allocate(difference, source = right)
    call difference % multiply(-1.0_dp)
    call difference % add_constant(left)

  end function real_field_difference

  !=====================================================================!
  ! -f: a copy of f, scaled by -1.
  !=====================================================================!

  impure function field_negative(this) result(negative)

    class(field), intent(in)  :: this
    class(field), allocatable :: negative

    allocate(negative, source = this)
    call negative % multiply(-1.0_dp)

  end function field_negative

  !=====================================================================!
  ! f * a: a copy of f, scaled by a.
  !=====================================================================!

  impure function field_real_product(left, right) result(product)

    class(field), intent(in)  :: left
    real(dp)    , intent(in)  :: right
    class(field), allocatable :: product

    allocate(product, source = left)
    call product % multiply(right)

  end function field_real_product

  !=====================================================================!
  ! a * f: a copy of f, scaled by a.
  !=====================================================================!

  impure function real_field_product(left, right) result(product)

    real(dp)    , intent(in)  :: left
    class(field), intent(in)  :: right
    class(field), allocatable :: product

    allocate(product, source = right)
    call product % multiply(left)

  end function real_field_product

  !=====================================================================!
  ! f ** n, for an integer n: a copy of f, raised.
  !=====================================================================!

  impure function field_integer_power(left, right) result(power)

    class(field), intent(in)  :: left
    integer     , intent(in)  :: right
    class(field), allocatable :: power

    allocate(power, source = left)
    call power % raise(real(right, dp))

  end function field_integer_power

  !=====================================================================!
  ! f ** a: a copy of f, raised.
  !=====================================================================!

  impure function field_real_power(left, right) result(power)

    class(field), intent(in)  :: left
    real(dp)    , intent(in)  :: right
    class(field), allocatable :: power

    allocate(power, source = left)
    call power % raise(right)

  end function field_real_power

  !=====================================================================!
  ! r = f, where f is what an operator made of residuals: declared a
  ! field, it is a residual. The copy is made before the left side is
  ! released, so the right side may read it.
  !=====================================================================!

  impure subroutine assign_residual(left, right)

    class(residual), allocatable, intent(inout) :: left
    class(field)   , intent(in)                 :: right
    class(residual), allocatable                :: copy

    select type (right)
    class is (residual)
       allocate(copy, source = right)
    class default

       error stop 'residual: only a law is assigned to a residual'

    end select

    call move_alloc(copy, left)

  end subroutine assign_residual

  !=====================================================================!
  ! Joins the laws of other after these, so that all of them apply. A
  ! law that both have, the same equation on the same slice, enters
  ! once. Only a law joins a law: a field that is added to a residual is
  ! a law that misses its slice.
  !=====================================================================!

  impure subroutine residual_add(this, other)

    class(residual), intent(inout) :: this
    class(field)   , intent(in)    :: other

    select type (other)
    class is (residual)

       error stop 'residual_add: its body is not written yet; the interface states only its contract'

    class default

       error stop 'residual: only a law joins a law'

    end select

  end subroutine residual_add

  !=====================================================================!
  ! Scales each equation by factor. An inequality keeps its sense only
  ! under a positive factor.
  !=====================================================================!

  pure subroutine residual_multiply(this, factor)

    class(residual), intent(inout) :: this
    real(dp)       , intent(in)    :: factor
    integer                        :: number

    scale: do number = 1, size(this % laws)

       if (this % laws(number) % inequality .and. factor <= 0.0_dp) &
            & error stop 'residual: an inequality is scaled by a positive factor'

       call this % laws(number) % equation % multiply(factor)

    end do scale

  end subroutine residual_multiply

  !=====================================================================!
  ! Refused: a constant is not a law.
  !=====================================================================!

  pure subroutine residual_add_constant(this, value)

    class(residual), intent(inout) :: this
    real(dp)       , intent(in)    :: value

    error stop 'residual: only a law joins a law'

  end subroutine residual_add_constant

  !=====================================================================!
  ! Multiplies each equation by other. Another residual has as many
  ! laws, and its equations multiply those of this one by one.
  !=====================================================================!

  impure subroutine residual_multiply_field(this, other)

    class(residual), intent(inout) :: this
    class(field)   , intent(in)    :: other
    integer                        :: number

    call this % refuse_inequality()

    select type (other)
    class is (residual)

       if (size(this % laws) /= size(other % laws)) error stop 'residual: the laws are as many on both sides'

       matching: do number = 1, size(this % laws)
          call this % laws(number) % equation % multiply_field(other % laws(number) % equation)
       end do matching

    class default

       every: do number = 1, size(this % laws)
          call this % laws(number) % equation % multiply_field(other)
       end do every

    end select

  end subroutine residual_multiply_field

  !=====================================================================!
  ! Divides each equation by other. Another residual has as many laws,
  ! and its equations divide those of this one by one.
  !=====================================================================!

  impure subroutine residual_divide_field(this, other)

    class(residual), intent(inout) :: this
    class(field)   , intent(in)    :: other
    integer                        :: number

    call this % refuse_inequality()

    select type (other)
    class is (residual)

       if (size(this % laws) /= size(other % laws)) error stop 'residual: the laws are as many on both sides'

       matching: do number = 1, size(this % laws)
          call this % laws(number) % equation % divide_field(other % laws(number) % equation)
       end do matching

    class default

       every: do number = 1, size(this % laws)
          call this % laws(number) % equation % divide_field(other)
       end do every

    end select

  end subroutine residual_divide_field

  !=====================================================================!
  ! Raises each equation to exponent.
  !=====================================================================!

  pure subroutine residual_raise(this, exponent)

    class(residual), intent(inout) :: this
    real(dp)       , intent(in)    :: exponent
    integer                        :: number

    call this % refuse_inequality()

    power: do number = 1, size(this % laws)
       call this % laws(number) % equation % raise(exponent)
    end do power

  end subroutine residual_raise

  !=====================================================================!
  ! Refuses an inequality: only a positive number keeps its sense, so
  ! its equation is neither multiplied by a field, nor divided by one,
  ! nor raised.
  !=====================================================================!

  pure subroutine refuse_inequality(this)

    class(residual), intent(in) :: this

    if (any(this % laws % inequality)) error stop 'residual: an inequality is scaled by a positive number alone'

  end subroutine refuse_inequality

  !=====================================================================!
  ! The derivative of each equation, on its own slice: a law that is
  ! zero along a coordinate has a derivative along it that is zero too.
  !=====================================================================!

  impure function residual_derivative(this, first, second, third, fourth) result(derivative)

    class(residual), intent(in)           :: this
    class(field)   , intent(in)           :: first
    class(field)   , intent(in), optional :: second, third, fourth
    class(field)   , allocatable          :: derivative
    integer                               :: number

    allocate(derivative, source = this)

    select type (derivative)
    class is (residual)

       every: do number = 1, size(this % laws)

          deallocate(derivative % laws(number) % equation)
          allocate(derivative % laws(number) % equation, &
               & source = this % laws(number) % equation % derivative(first, second, third, fourth))

       end do every

    end select

  end function residual_derivative

  !=====================================================================!
  ! The partial derivative of each equation in the unknown z, on its own
  ! slice.
  !=====================================================================!

  impure function residual_partial(this, z) result(g)

    class(residual), intent(in)  :: this
    class(field)   , intent(in)  :: z
    class(field)   , allocatable :: g
    integer                      :: number

    allocate(g, source = this)

    select type (g)
    class is (residual)

       every: do number = 1, size(this % laws)

          deallocate(g % laws(number) % equation)
          allocate(g % laws(number) % equation, source = this % laws(number) % equation % partial(z))

       end do every

    end select

  end function residual_partial

  !=====================================================================!
  ! The dot product of each equation with other. Another residual has as
  ! many laws, and its equations are taken one by one.
  !=====================================================================!

  impure function residual_dot(this, other) result(product)

    class(residual), intent(in)  :: this
    class(field)   , intent(in)  :: other
    class(field)   , allocatable :: product
    integer                      :: number

    call this % refuse_inequality()

    select type (other)
    class is (residual)
       if (size(this % laws) /= size(other % laws)) error stop 'residual: the laws are as many on both sides'
    end select

    allocate(product, source = this)

    select type (product)
    class is (residual)

       every: do number = 1, size(this % laws)

          deallocate(product % laws(number) % equation)

          select type (other)
          class is (residual)
             allocate(product % laws(number) % equation, &
                  & source = this % laws(number) % equation % dot(other % laws(number) % equation))
          class default
             allocate(product % laws(number) % equation, source = this % laws(number) % equation % dot(other))
          end select

       end do every

    end select

  end function residual_dot

  !=====================================================================!
  ! The equations, where their unknowns have the values of those of z.
  ! They are zero where the laws hold.
  !=====================================================================!

  impure function residual_value(this, z) result(value)

    class(residual), intent(in)  :: this
    class(field)   , intent(in)  :: z
    class(field)   , allocatable :: value
    integer                      :: number

    allocate(value, source = this)

    select type (value)
    class is (residual)

       every: do number = 1, size(this % laws)

          deallocate(value % laws(number) % equation)
          allocate(value % laws(number) % equation, source = this % laws(number) % equation % value(z))

       end do every

    end select

  end function residual_value

  !=====================================================================!
  ! The numbers of the equations, one law after another.
  !=====================================================================!

  pure function residual_values(this) result(values)

    class(residual), intent(in)  :: this
    real(dp)       , allocatable :: values(:)
    integer                      :: number

    allocate(values(0))

    every: do number = 1, size(this % laws)
       values = [values, this % laws(number) % equation % values()]
    end do every

  end function residual_values

  !=====================================================================!
  ! Restricts each law onto omega: its equation, on the slice of omega
  ! where the law applies. The residual is of the kind of omega.
  !=====================================================================!

  impure function residual_restriction(this, omega) result(mapped)

    class(residual), intent(in)         :: this
    class(manifold), intent(in), target :: omega
    class(field)   , allocatable        :: mapped

    error stop 'residual_restriction: its body is not written yet; the interface states only its contract'

  end function residual_restriction

  !=====================================================================!
  ! Prolongs each law onto omega: its equation, on the slice of omega
  ! where the law applies. The residual is of the kind of omega.
  !=====================================================================!

  impure function residual_prolongation(this, omega) result(mapped)

    class(residual), intent(in)         :: this
    class(manifold), intent(in), target :: omega
    class(field)   , allocatable        :: mapped

    error stop 'residual_prolongation: its body is not written yet; the interface states only its contract'

  end function residual_prolongation

  !=====================================================================!
  ! Adds another field to this continuous field.
  !=====================================================================!

  impure subroutine continuous_add(this, other)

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
  ! Adds a constant to this continuous field.
  !=====================================================================!

  pure subroutine continuous_add_constant(this, value)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: value

    error stop 'continuous_add_constant: its body is not written yet; the interface states only its contract'

  end subroutine continuous_add_constant

  !=====================================================================!
  ! Multiplies this continuous field by other at each point.
  !=====================================================================!

  pure subroutine continuous_multiply_field(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    error stop 'continuous_multiply_field: its body is not written yet; the interface states only its contract'

  end subroutine continuous_multiply_field

  !=====================================================================!
  ! Divides this continuous field by other at each point.
  !=====================================================================!

  pure subroutine continuous_divide_field(this, other)

    class(continuous_field), intent(inout) :: this
    class(field)           , intent(in)    :: other

    error stop 'continuous_divide_field: its body is not written yet; the interface states only its contract'

  end subroutine continuous_divide_field

  !=====================================================================!
  ! Raises this continuous field to exponent at each point.
  !=====================================================================!

  pure subroutine continuous_raise(this, exponent)

    class(continuous_field), intent(inout) :: this
    real(dp)               , intent(in)    :: exponent

    error stop 'continuous_raise: its body is not written yet; the interface states only its contract'

  end subroutine continuous_raise

  !=====================================================================!
  ! The derivative of a continuous field along a coordinate, or along
  ! several.
  !=====================================================================!

  impure function continuous_derivative(this, first, second, third, fourth) result(derivative)

    class(continuous_field), intent(in)           :: this
    class(field)           , intent(in)           :: first
    class(field)           , intent(in), optional :: second, third, fourth
    class(field)           , allocatable          :: derivative

    error stop 'continuous_derivative: its body is not written yet; the interface states only its contract'

  end function continuous_derivative

  !=====================================================================!
  ! The partial derivative of this continuous field in the unknown z.
  !=====================================================================!

  impure function continuous_partial(this, z) result(g)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: z
    class(field)           , allocatable :: g

    error stop 'continuous_partial: its body is not written yet; the interface states only its contract'

  end function continuous_partial

  !=====================================================================!
  ! The dot product of this continuous field with other at each point.
  !=====================================================================!

  impure function continuous_dot(this, other) result(product)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: other
    class(field)           , allocatable :: product

    error stop 'continuous_dot: its body is not written yet; the interface states only its contract'

  end function continuous_dot

  !=====================================================================!
  ! This continuous field, where its unknowns have the values of those
  ! of z.
  !=====================================================================!

  impure function continuous_value(this, z) result(value)

    class(continuous_field), intent(in)  :: this
    class(field)           , intent(in)  :: z
    class(field)           , allocatable :: value

    error stop 'continuous_value: its body is not written yet; the interface states only its contract'

  end function continuous_value

  !=====================================================================!
  ! The numbers of this continuous field, point after point.
  !=====================================================================!

  pure function continuous_values(this) result(values)

    class(continuous_field), intent(in)  :: this
    real(dp)               , allocatable :: values(:)

    allocate(values(0))

    error stop 'continuous_values: its body is not written yet; the interface states only its contract'

  end function continuous_values

  !=====================================================================!
  ! Restricts this continuous field onto omega: its values at the
  ! unisolvent points.
  !=====================================================================!

  impure function continuous_restriction(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped

    error stop 'continuous_restriction: its body is not written yet; the interface states only its contract'

  end function continuous_restriction

  !=====================================================================!
  ! Prolongs this continuous field onto omega.
  !=====================================================================!

  impure function continuous_prolongation(this, omega) result(mapped)

    class(continuous_field), intent(in)         :: this
    class(manifold)        , intent(in), target :: omega
    class(field)           , allocatable        :: mapped

    error stop 'continuous_prolongation: its body is not written yet; the interface states only its contract'

  end function continuous_prolongation

  !=====================================================================!
  ! Adds another field to this discrete field.
  !=====================================================================!

  impure subroutine discrete_add(this, other)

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
  ! Adds a constant to this discrete field.
  !=====================================================================!

  pure subroutine discrete_add_constant(this, value)

    class(discrete_field), intent(inout) :: this
    real(dp)             , intent(in)    :: value

    error stop 'discrete_add_constant: its body is not written yet; the interface states only its contract'

  end subroutine discrete_add_constant

  !=====================================================================!
  ! Multiplies this discrete field by other at each point.
  !=====================================================================!

  pure subroutine discrete_multiply_field(this, other)

    class(discrete_field), intent(inout) :: this
    class(field)         , intent(in)    :: other

    error stop 'discrete_multiply_field: its body is not written yet; the interface states only its contract'

  end subroutine discrete_multiply_field

  !=====================================================================!
  ! Divides this discrete field by other at each point.
  !=====================================================================!

  pure subroutine discrete_divide_field(this, other)

    class(discrete_field), intent(inout) :: this
    class(field)         , intent(in)    :: other

    error stop 'discrete_divide_field: its body is not written yet; the interface states only its contract'

  end subroutine discrete_divide_field

  !=====================================================================!
  ! Raises this discrete field to exponent at each point.
  !=====================================================================!

  pure subroutine discrete_raise(this, exponent)

    class(discrete_field), intent(inout) :: this
    real(dp)             , intent(in)    :: exponent

    error stop 'discrete_raise: its body is not written yet; the interface states only its contract'

  end subroutine discrete_raise

  !=====================================================================!
  ! The derivative of a discrete field along a coordinate, or along
  ! several.
  !=====================================================================!

  impure function discrete_derivative(this, first, second, third, fourth) result(derivative)

    class(discrete_field), intent(in)           :: this
    class(field)         , intent(in)           :: first
    class(field)         , intent(in), optional :: second, third, fourth
    class(field)         , allocatable          :: derivative

    error stop 'discrete_derivative: its body is not written yet; the interface states only its contract'

  end function discrete_derivative

  !=====================================================================!
  ! The partial derivative of this discrete field in the unknown z.
  !=====================================================================!

  impure function discrete_partial(this, z) result(g)

    class(discrete_field), intent(in)  :: this
    class(field)         , intent(in)  :: z
    class(field)         , allocatable :: g

    error stop 'discrete_partial: its body is not written yet; the interface states only its contract'

  end function discrete_partial

  !=====================================================================!
  ! The dot product of this discrete field with other at each point.
  !=====================================================================!

  impure function discrete_dot(this, other) result(product)

    class(discrete_field), intent(in)  :: this
    class(field)         , intent(in)  :: other
    class(field)         , allocatable :: product

    error stop 'discrete_dot: its body is not written yet; the interface states only its contract'

  end function discrete_dot

  !=====================================================================!
  ! This discrete field, where its unknowns have the values of those of
  ! z.
  !=====================================================================!

  impure function discrete_value(this, z) result(value)

    class(discrete_field), intent(in)  :: this
    class(field)         , intent(in)  :: z
    class(field)         , allocatable :: value

    error stop 'discrete_value: its body is not written yet; the interface states only its contract'

  end function discrete_value

  !=====================================================================!
  ! The numbers of this discrete field, point after point.
  !=====================================================================!

  pure function discrete_values(this) result(values)

    class(discrete_field), intent(in)  :: this
    real(dp)             , allocatable :: values(:)

    allocate(values(0))

    error stop 'discrete_values: its body is not written yet; the interface states only its contract'

  end function discrete_values

  !=====================================================================!
  ! Restricts this discrete field onto omega.
  !=====================================================================!

  impure function discrete_restriction(this, omega) result(mapped)

    class(discrete_field), intent(in)         :: this
    class(manifold)      , intent(in), target :: omega
    class(field)         , allocatable        :: mapped

    error stop 'discrete_restriction: its body is not written yet; the interface states only its contract'

  end function discrete_restriction

  !=====================================================================!
  ! Prolongs this discrete field onto omega: each value times its nodal
  ! function, summed.
  !=====================================================================!

  impure function discrete_prolongation(this, omega) result(mapped)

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
  ! A coordinate of the continuous manifold, by its name.
  !=====================================================================!

  impure function continuous_coordinate(this, name) result(coordinate)

    class(continuous_manifold), intent(in), target :: this
    character(len=*)          , intent(in)         :: name
    class(field)              , allocatable        :: coordinate

    error stop 'continuous_coordinate: its body is not written yet; the interface states only its contract'

  end function continuous_coordinate

  !=====================================================================!
  ! An unknown of the continuous manifold, by its name.
  !=====================================================================!

  impure function continuous_unknown(this, name, num_components) result(unknown)

    class(continuous_manifold), intent(in), target   :: this
    character(len=*)          , intent(in)           :: name
    integer                   , intent(in), optional :: num_components
    class(field)              , allocatable          :: unknown

    error stop 'continuous_unknown: its body is not written yet; the interface states only its contract'

  end function continuous_unknown

  !=====================================================================!
  ! The factor time of the continuous manifold: the instants.
  !=====================================================================!

  impure function continuous_time(this) result(factor)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: factor

    error stop 'continuous_time: its body is not written yet; the interface states only its contract'

  end function continuous_time

  !=====================================================================!
  ! The factor space of the continuous manifold: the places.
  !=====================================================================!

  impure function continuous_space(this) result(factor)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: factor

    error stop 'continuous_space: its body is not written yet; the interface states only its contract'

  end function continuous_space

  !=====================================================================!
  ! The factor design of the continuous manifold: the values of the
  ! design variables.
  !=====================================================================!

  impure function continuous_design(this) result(factor)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: factor

    error stop 'continuous_design: its body is not written yet; the interface states only its contract'

  end function continuous_design

  !=====================================================================!
  ! The slice of the continuous manifold by an equation. An equation
  ! that is one coordinate less a number is read as such, so the slice
  ! is the exact face, with no root to find.
  !=====================================================================!

  impure function continuous_slice(this, equation) result(slice)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(manifold)           , allocatable :: slice

    error stop 'continuous_slice: its body is not written yet; the interface states only its contract'

  end function continuous_slice

  !=====================================================================!
  ! The points of the continuous manifold at given coordinates.
  !=====================================================================!

  impure function continuous_parametrization(this, first, second, third, fourth) result(points)

    class(continuous_manifold), intent(in)           :: this
    class(field)              , intent(in)           :: first
    class(field)              , intent(in), optional :: second, third, fourth
    class(manifold)           , allocatable          :: points

    error stop 'continuous_parametrization: its body is not written yet; the interface states only its contract'

  end function continuous_parametrization

  !=====================================================================!
  ! Where the continuous manifold ends: the sum, over its inequalities,
  ! of the points where each is zero.
  !=====================================================================!

  impure function continuous_boundary(this) result(portion)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: portion

    error stop 'continuous_boundary: its body is not written yet; the interface states only its contract'

  end function continuous_boundary

  !=====================================================================!
  ! Where the pieces of the continuous manifold end and meet. Its pieces
  ! are bounded by its laws, so the boundary of a cube has six faces,
  ! its wireframe is the twelve edges, and that of the edges the eight
  ! corners.
  !=====================================================================!

  impure function continuous_wireframe(this) result(portion)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: portion

    error stop 'continuous_wireframe: its body is not written yet; the interface states only its contract'

  end function continuous_wireframe

  !=====================================================================!
  ! Which pieces of the continuous manifold meet at which part of its
  ! wireframe.
  !=====================================================================!

  impure function continuous_incidence(this) result(incidence)

    class(continuous_manifold), intent(in)  :: this
    class(incidence_graph)    , allocatable :: incidence

    error stop 'continuous_incidence: its body is not written yet; the interface states only its contract'

  end function continuous_incidence

  !=====================================================================!
  ! A component of the unit normal of the continuous manifold.
  !=====================================================================!

  impure function continuous_normal(this, coordinate) result(component)

    class(continuous_manifold), intent(in), target :: this
    class(field)              , intent(in)         :: coordinate
    class(field)              , allocatable        :: component

    error stop 'continuous_normal: its body is not written yet; the interface states only its contract'

  end function continuous_normal

  !=====================================================================!
  ! The law that an equation is zero on the continuous manifold.
  !=====================================================================!

  impure function continuous_law(this, equation) result(law)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(residual)           , allocatable :: law

    error stop 'continuous_law: its body is not written yet; the interface states only its contract'

  end function continuous_law

  !=====================================================================!
  ! The law that an equation is at most zero on the continuous
  ! manifold.
  !=====================================================================!

  impure function continuous_inequality(this, equation) result(law)

    class(continuous_manifold), intent(in)  :: this
    class(field)              , intent(in)  :: equation
    class(residual)           , allocatable :: law

    error stop 'continuous_inequality: its body is not written yet; the interface states only its contract'

  end function continuous_inequality

  !=====================================================================!
  ! Two continuous manifolds joined along the points they share. A part
  ! that both have in opposite orientations cancels.
  !=====================================================================!

  impure function continuous_sum(this, other) result(made)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , intent(in)  :: other
    class(manifold)           , allocatable :: made

    error stop 'continuous_sum: its body is not written yet; the interface states only its contract'

  end function continuous_sum

  !=====================================================================!
  ! The continuous manifold with the opposite orientation.
  !=====================================================================!

  impure function continuous_negative(this) result(negative)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , allocatable :: negative

    error stop 'continuous_negative: its body is not written yet; the interface states only its contract'

  end function continuous_negative

  !=====================================================================!
  ! The product of two continuous manifolds, in this order.
  !=====================================================================!

  impure function continuous_product(this, other) result(made)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , intent(in)  :: other
    class(manifold)           , allocatable :: made

    error stop 'continuous_product: its body is not written yet; the interface states only its contract'

  end function continuous_product

  !=====================================================================!
  ! The factor of the continuous manifold that is left without other.
  !=====================================================================!

  impure function continuous_quotient(this, other) result(made)

    class(continuous_manifold), intent(in)  :: this
    class(manifold)           , intent(in)  :: other
    class(manifold)           , allocatable :: made

    error stop 'continuous_quotient: its body is not written yet; the interface states only its contract'

  end function continuous_quotient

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
  ! A coordinate of the discrete manifold, by its name.
  !=====================================================================!

  impure function discrete_coordinate(this, name) result(coordinate)

    class(discrete_manifold), intent(in), target :: this
    character(len=*)        , intent(in)         :: name
    class(field)            , allocatable        :: coordinate

    error stop 'discrete_coordinate: its body is not written yet; the interface states only its contract'

  end function discrete_coordinate

  !=====================================================================!
  ! An unknown of the discrete manifold, by its name.
  !=====================================================================!

  impure function discrete_unknown(this, name, num_components) result(unknown)

    class(discrete_manifold), intent(in), target   :: this
    character(len=*)        , intent(in)           :: name
    integer                 , intent(in), optional :: num_components
    class(field)            , allocatable          :: unknown

    error stop 'discrete_unknown: its body is not written yet; the interface states only its contract'

  end function discrete_unknown

  !=====================================================================!
  ! The factor time of the discrete manifold: the instants.
  !=====================================================================!

  impure function discrete_time(this) result(factor)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , allocatable :: factor

    error stop 'discrete_time: its body is not written yet; the interface states only its contract'

  end function discrete_time

  !=====================================================================!
  ! The factor space of the discrete manifold: the places.
  !=====================================================================!

  impure function discrete_space(this) result(factor)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , allocatable :: factor

    error stop 'discrete_space: its body is not written yet; the interface states only its contract'

  end function discrete_space

  !=====================================================================!
  ! The factor design of the discrete manifold: the values of the design
  ! variables.
  !=====================================================================!

  impure function discrete_design(this) result(factor)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , allocatable :: factor

    error stop 'discrete_design: its body is not written yet; the interface states only its contract'

  end function discrete_design

  !=====================================================================!
  ! The slice of the discrete manifold by an equation:
  ! each cell is cut where the values of the equation change sign.
  !=====================================================================!

  impure function discrete_slice(this, equation) result(slice)

    class(discrete_manifold), intent(in)  :: this
    class(field)            , intent(in)  :: equation
    class(manifold)         , allocatable :: slice

    error stop 'discrete_slice: its body is not written yet; the interface states only its contract'

  end function discrete_slice

  !=====================================================================!
  ! The points of the discrete manifold at given coordinates.
  !=====================================================================!

  impure function discrete_parametrization(this, first, second, third, fourth) result(points)

    class(discrete_manifold), intent(in)           :: this
    class(field)            , intent(in)           :: first
    class(field)            , intent(in), optional :: second, third, fourth
    class(manifold)         , allocatable          :: points

    error stop 'discrete_parametrization: its body is not written yet; the interface states only its contract'

  end function discrete_parametrization

  !=====================================================================!
  ! Where the discrete manifold ends: the parts of its wireframe that
  ! belong to one cell alone.
  !=====================================================================!

  impure function discrete_boundary(this) result(portion)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , allocatable :: portion

    error stop 'discrete_boundary: its body is not written yet; the interface states only its contract'

  end function discrete_boundary

  !=====================================================================!
  ! Where the cells of the discrete manifold end and meet: the faces of
  ! volumes, the edges of surfaces, or the points of lines.
  !=====================================================================!

  impure function discrete_wireframe(this) result(portion)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , allocatable :: portion

    error stop 'discrete_wireframe: its body is not written yet; the interface states only its contract'

  end function discrete_wireframe

  !=====================================================================!
  ! Which pieces of the discrete manifold meet at which part of its
  ! wireframe.
  !=====================================================================!

  impure function discrete_incidence(this) result(incidence)

    class(discrete_manifold), intent(in)  :: this
    class(incidence_graph)  , allocatable :: incidence

    error stop 'discrete_incidence: its body is not written yet; the interface states only its contract'

  end function discrete_incidence

  !=====================================================================!
  ! A component of the unit normal of the discrete manifold.
  !=====================================================================!

  impure function discrete_normal(this, coordinate) result(component)

    class(discrete_manifold), intent(in), target :: this
    class(field)            , intent(in)         :: coordinate
    class(field)            , allocatable        :: component

    error stop 'discrete_normal: its body is not written yet; the interface states only its contract'

  end function discrete_normal

  !=====================================================================!
  ! The law that an equation is zero on the discrete manifold.
  !=====================================================================!

  impure function discrete_law(this, equation) result(law)

    class(discrete_manifold), intent(in)  :: this
    class(field)            , intent(in)  :: equation
    class(residual)         , allocatable :: law

    error stop 'discrete_law: its body is not written yet; the interface states only its contract'

  end function discrete_law

  !=====================================================================!
  ! The law that an equation is at most zero on the discrete
  ! manifold.
  !=====================================================================!

  impure function discrete_inequality(this, equation) result(law)

    class(discrete_manifold), intent(in)  :: this
    class(field)            , intent(in)  :: equation
    class(residual)         , allocatable :: law

    error stop 'discrete_inequality: its body is not written yet; the interface states only its contract'

  end function discrete_inequality

  !=====================================================================!
  ! The points and the cells of two discrete manifolds, each once. Cells
  ! that both have with opposite roles cancel.
  !=====================================================================!

  impure function discrete_sum(this, other) result(made)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , intent(in)  :: other
    class(manifold)         , allocatable :: made

    error stop 'discrete_sum: its body is not written yet; the interface states only its contract'

  end function discrete_sum

  !=====================================================================!
  ! The discrete manifold with the role of every cell reversed.
  !=====================================================================!

  impure function discrete_negative(this) result(negative)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , allocatable :: negative

    error stop 'discrete_negative: its body is not written yet; the interface states only its contract'

  end function discrete_negative

  !=====================================================================!
  ! Every point of this discrete manifold with every point of other.
  !=====================================================================!

  impure function discrete_product(this, other) result(made)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , intent(in)  :: other
    class(manifold)         , allocatable :: made

    error stop 'discrete_product: its body is not written yet; the interface states only its contract'

  end function discrete_product

  !=====================================================================!
  ! The points of the factor that is left without other.
  !=====================================================================!

  impure function discrete_quotient(this, other) result(made)

    class(discrete_manifold), intent(in)  :: this
    class(manifold)         , intent(in)  :: other
    class(manifold)         , allocatable :: made

    error stop 'discrete_quotient: its body is not written yet; the interface states only its contract'

  end function discrete_quotient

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

  impure function nodal_unisolvent_points(this) result(unisolvent_points)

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
