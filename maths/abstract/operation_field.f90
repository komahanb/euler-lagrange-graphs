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
! One type, the law, serves them all. A law is an equation that is
! zero, or at most zero, on a manifold. The manifold satisfies it by
! its points: omega % slice(t - 2) is where the equation is zero. A
! field satisfies it by its values: omega % residual(u - 1) states it.
! The Lagrangian gives it a multiplier: lambda * constraints for a
! residual, kappa * face for a slice.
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
! either of them, so = is defined for the two: problem = objective +
! lambda * constraints. It is not defined for the others, since
! gfortran 15 and 16 release what an operator made after the assignment
! of Fortran, and not after a defined one.
!
! No name stands on both sides of an assignment: sum = left + right
! makes a new field, and left % add(right) adds in place. left = left +
! right is Fortran too, but gfortran 13 to 16 release a polymorphic f
! before they read the right side, so the result is wrong. omega =
! omega * line is the same case. tools/check_format.py refuses both.
!
! The axioms of the manifold say what its procedures are to each other.
! Each is an error, one call on any kind of manifold, written once from
! those procedures, and zero where the axiom is true:
!
!  axiom                  what is the same                 ties
!  ---------------------- -------------------------------- ------------
!  inverse_error          R P = I                          restriction,
!                                                          prolongation
!  adjoint_error          R^T M_h = M P                    the two and
!                                                          the inner
!                                                          product
!  unit_error             a point counts one, and a law    inner
!                         is zero on its own slice         product,
!                                                          residual
!  closure_error          < du/dx, 1 > = < u, n_x >        derivative,
!                                                          boundary,
!                                                          normal
!  sum_error              A + (-B) is A less B, and        sum,
!                         A + (-A) is empty                negative
!  product_error          < f g, 1 > on A * B is that of   product,
!                         f on A times that of g on B,     quotient
!                         and (A * B) / B is A
!  slice_error            the part of A where g <= 0 ends  slice,
!                         where A does, and where g = 0    inequality
!  parametrization_error  A at the places that cover it    parametriza-
!                         is A                             tion
!  structure_error        the faces of the pieces, each    structure,
!                         with its role, add up to the     wireframe
!                         boundary.
!
! They are part of the type. Before this module is compiled for use, the
! bodies of maths/concrete compute each axiom at points that are
! unisolvent for it (maths/concrete/axioms.f90), and give the errors to
! the module manifold_axioms, as integers. The integers of a manifold
! have a kind only where all of them are zero. So when an axiom is
! false, or a procedure that it reads is removed or has no body, there
! is no manifold, and nothing that names one is compiled.
!
! They leave no choice for the integral: a point counts one, the closure
! gives a line from its two ends, the product gives the rest, and the
! sum and the parametrization join and place it. A procedure that no
! axiom reads is a composition of others, or an axiom is missing.
!
! Four errors tell whether a manifold and its basis can be trusted in an
! application, projection_error and the first three above. Use them
! before a result is believed, and again after a mesh, a basis, a scheme
! or a shape is changed. The tables state what each one checks on the
! manifolds of an application.
!
! inverse_error(nodal_field): restriction undoes prolongation, R P = I.
! A field given by its values gives the same values back.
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
! adjoint_error(whole_field, other_nodal_field): restriction and
! prolongation are adjoint, R^T M_h = M P. The two inner products of a
! field and a discrete field are the same number.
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
! projection_error(whole_field): what the basis loses of a field, the
! norm of (I - P R) whole_field. It is the discretization error, so it
! need not be zero: it must fall when the basis is enriched.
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
! closure_error(whole_field, x): the manifold is closed by its
! boundary. The integral of a derivative is that of the values on the
! boundary, < du/dx, 1 > = < u, n_x >, which is Gauss's theorem. Each
! face has its orientation, which tells where the manifold ends from
! where it starts, so the normal does not tell it again.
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
!                the difference of objective at the two designs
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
! one module. Their kinds are apart from them, in maths/concrete: the
! continuous ones in operation_continuous_field, the discrete ones with
! the nodal basis in operation_discrete_field, and the families of the
! continuous manifold each in its own module.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_field

  use iso_fortran_env, only : dp => real64, int64
  use graph_incidence, only : incidence_graph, GRAPH_SIDE_A, GRAPH_SIDE_B
  use operation_cost , only : cost
  use manifold_axioms, only : axiom_error

  implicit none

  private
  public :: outcome, manifold, basis, field, residual
  public :: assignment(=)
  public :: SUM, PRODUCT, QUOTIENT, GREATER, POWER
  public :: SINE, COSINE, EXPONENTIAL, LOGARITHM, TANGENT, ROOT, HEAVISIDE, NORMALIZED_COSH

  ! The operations of transform: first those of two operands, then, from
  ! POWER on, those of one. A node of an expression has the same
  ! numbers, after those of its variables and its constants
  integer, parameter :: SUM             = 5    ! left + right
  integer, parameter :: PRODUCT         = 6    ! left * right
  integer, parameter :: QUOTIENT        = 7    ! left / right
  integer, parameter :: GREATER         = 8    ! the greater of two
  integer, parameter :: POWER           = 9    ! left to its number
  integer, parameter :: SINE            = 10   ! of the left operand
  integer, parameter :: COSINE          = 11   ! of the left operand
  integer, parameter :: EXPONENTIAL     = 12   ! of the left operand
  integer, parameter :: LOGARITHM       = 13   ! the natural one
  integer, parameter :: TANGENT         = 14   ! the hyperbolic one
  integer, parameter :: ROOT            = 15   ! the square root
  integer, parameter :: HEAVISIDE       = 16   ! one where the left operand is positive, else zero
  integer, parameter :: NORMALIZED_COSH = 17   ! 2 (cosh(x) - 1) / x ** 2, or its derivative of the order in its number

  !=====================================================================!
  ! Type that models what a minimizer reports about the solution
  ! besides its values (the fields and the multipliers): the
  ! norm of the stationarity, the projection error of the Lagrangian,
  ! which is the discretization error in the objective and is zero
  ! until a Lagrangian states it, and the adjoint error that the
  ! enrichment found, zero when it is at round-off. Where the minimizer
  ! could not advance, the solution is not stationary, and what the
  ! basis leaves out is not known.
  !=====================================================================!

  type :: outcome
     logical               :: is_stationary    = .false.        ! whether the minimizer reached stationarity
     real(dp)              :: stationarity     = huge(1.0_dp)   ! the norm of the stationarity
     real(dp)              :: projection_error = 0.0_dp         ! what the basis leaves out, in the objective
     real(dp)              :: rounding         = 0.0_dp         ! of the terms that the Lagrangian adds: the objective is known no better
     real(dp)              :: adjoint_error    = 0.0_dp         ! that enrich found, above round-off
     real(dp), allocatable :: share(:)                          ! of each member of the basis in the projection error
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
  ! these axioms are written here once, from R, P and the two inner
  ! products alone.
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
  ! A) + (-A) is empty, and A + (A + (-A)) is A.
  !
  ! A + (-B) takes B out of A only when B is a part of A. When the two
  ! overlap in part, the rest of B stays, reversed, and is measured with
  ! A: wing + (-fuselage) is not the wing without the fuselage. A +
  ! (-A % slice(law)) is A without its points that satisfy the law,
  ! whether or not other points satisfy it too. The boundaries need the
  ! rule as it is: for a part C of A, the boundary of A + (-C) is that
  ! of A and the negative of that of C, where the faces that both have
  ! cancel.
  !
  ! A * B is the product, whose coordinates are those of A, then those
  ! of B. B * A has the same points, and the opposite orientation when A
  ! and B both have an odd dimension, as two lines have. A / B is the
  ! factor whose product with B is A.
  !
  ! So lines that each start where the one before them ends make a
  ! loop, ab + bc + cd + da, which has no boundary. With dc in place of
  ! cd it has one.
  !
  ! A field of a factor is a field of the product, constant along the
  ! other factors, so a field of one coordinate alone is a field
  ! of the factor that has this coordinate.
  !
  ! A manifold keeps the laws that its points satisfy, and they alone
  ! determine its region. So a slice joins a law, a product joins the
  ! laws of its two factors, and a quotient takes those of a factor
  ! away: each is the operation of a residual, written once here, and a
  ! child states only bound, the region that the laws leave. A sum keeps
  ! its portions, each joined to the one before it, and the integral
  ! over it is the sum of theirs, each with its orientation.
  !
  ! A portion of a manifold is a manifold too, defined in one of two
  ! ways. The implicit one is by an equation: slice takes the points
  ! where it is zero, one dimension less, or at most zero, of the same
  ! dimension and ending where it is zero. The explicit one is by a
  ! formula: parametrization takes the points whose coordinates are the
  ! given fields of another manifold, whose own coordinates are the
  ! parameters.
  !
  ! A less B is the sum with the negative of B, and A with itself is a
  ! product, so neither has a procedure of its own.
  !
  ! boundary is where the manifold ends. A manifold is made of pieces:
  ! those that its laws bound, or the cells of a discrete manifold. Its
  ! wireframe is where the pieces end and meet, one dimension less, and
  ! structure tells which pieces meet at which part of it. So a surface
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
  !
  ! A manifold may be the points of another, omega, as the
  ! unisolvent points of a basis are. What is asked of the points is
  ! asked of the manifold that they are on, and restricted. So the inner
  ! product, the integral, the coordinates, the fields, the normal and
  ! the region of the points are written once here, and a kind that is
  ! not the points of another states its own.
  !=====================================================================!

  type, abstract :: manifold

     class(basis)   , allocatable :: basis    ! a family, or nodal on the discrete manifold
     class(residual), allocatable :: laws     ! that its points satisfy, in order
     class(manifold), allocatable :: joined   ! the next portion of a sum
     class(manifold), allocatable :: omega    ! the manifold that its points are on, in the positive orientation

     ! There is a manifold only where its axioms are true: an integer
     ! has no kind -1
     integer(kind = merge(kind(1), -1, all(axiom_error == 0))) :: orientation = 1   ! or -1, the opposite, or 0, empty or cancelled

   contains

     procedure :: inner_product => manifold_inner_product   ! of two fields on it
     procedure :: integral      => manifold_integral        ! of a field over it, a field without a coordinate
     procedure :: bound         => manifold_bound           ! its region, by its laws

     ! The fields of the manifold, and the laws stated on it
     procedure                          :: coordinate => manifold_coordinate   ! a coordinate, by its name
     procedure                          :: field      => manifold_field        ! a field, by its name
     procedure                          :: normal     => manifold_normal       ! a component of its unit normal
     procedure(law_interface), deferred :: residual                            ! the law that an equation is zero here
     procedure                          :: inequality => manifold_inequality   ! the law that it is at most zero here

     ! The portions of the manifold
     procedure :: slice           => manifold_slice             ! the points that satisfy an equation
     procedure :: boundary        => manifold_boundary          ! where the manifold ends
     procedure :: parametrization => manifold_parametrization   ! the points at given coordinates
     procedure :: wireframe       => manifold_wireframe         ! where its pieces end and meet
     procedure :: structure       => manifold_structure         ! which pieces meet where

     ! The manifolds made of others
     procedure :: sum      => manifold_sum
     procedure :: negative => manifold_negative   ! the opposite orientation
     procedure :: product  => manifold_product
     procedure :: quotient => manifold_quotient

     ! The axioms, zero where the procedures above are true together
     procedure, non_overridable :: inverse_error           ! R P = I
     procedure, non_overridable :: adjoint_error           ! R^T M_h = M P
     procedure, non_overridable :: unit_error              ! a point counts one, and a law is zero on its slice
     procedure, non_overridable :: closure_error           ! a derivative over it, and the values on its boundary
     procedure, non_overridable :: sum_error               ! sum and negative
     procedure, non_overridable :: product_error           ! product and quotient
     procedure, non_overridable :: slice_error             ! slice and inequality
     procedure, non_overridable :: parametrization_error   ! parametrization and coordinates
     procedure, non_overridable :: structure_error         ! structure and wireframe

     ! What its basis leaves out of a field, which need not be zero
     procedure :: projection_error

     ! The operators on manifolds
     generic :: operator(+)  => sum
     generic :: operator(-)  => negative
     generic :: operator(*)  => product
     generic :: operator(/)  => quotient

  end type manifold

  !=====================================================================!
  ! Type that models the basis of a manifold: its family (polynomial,
  ! spline, Fourier), and its unisolvent points, where restriction is
  ! the identity. The families that march, the finite elements, the
  ! finite volumes and the splines of the library are all kinds of
  ! basis. The unisolvent points are the discrete manifold. A nodal
  ! basis is the basis of the discrete manifold: one function per point,
  ! equal to one at its own point and zero at the others, so its
  ! unisolvent points are the discrete manifold that contains it. The
  ! minimization of a Lagrangian enriches the basis.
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
  ! through owned and halo of the share. The share is the partition of
  ! the Lagrangian % structure(), the same for every field of one
  ! minimization.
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
  ! operators: the restriction of left + right is the sum of the
  ! restrictions of left and right, and so for the other four. The
  ! operators copy their operands, and a copy of a field is the same
  ! field. A solver updates its fields in place, by add and multiply.
  !
  ! The specific procedures of the operators are private and not
  ! non_overridable: gfortran calls a non_overridable one through an
  ! empty address when the operands are class(field).
  !
  ! A field on the points of a manifold is the restriction of one on
  ! that manifold. What is not an operation on its numbers is that of
  ! the field prolonged onto the manifold that its points are on, the
  ! omega of its manifold, restricted back. So its slope, its partial,
  ! its value, the values that it provides and its restriction onto
  ! other points are written once here, and a kind on a manifold that
  ! is not the points of another states its own.
  !=====================================================================!

  type, abstract :: field

     class(manifold)       , pointer     :: manifold => null()   ! the manifold it is defined on
     real(dp)              , allocatable :: numbers(:)           ! its coefficients in the basis of the manifold; an expression has none
     class(incidence_graph), pointer     :: share    => null()   ! the partition it is split by, when set
     type(outcome)                       :: outcome              ! what a minimizer reports besides the solution

   contains

     procedure(add_interface)      , deferred        :: add                                        ! this = this + other
     procedure(multiply_interface) , deferred        :: multiply                                   ! this = factor * this
     procedure                                       :: add_constant    => field_add_constant      ! this = this + value
     procedure                                       :: multiply_field  => field_multiply_field    ! this = this * other
     procedure                                       :: divide_field    => field_divide_field      ! this = this / other
     procedure                                       :: raise           => field_raise             ! this = this ** exponent
     procedure(transform_interface), deferred        :: transform                                  ! this = a function of this
     procedure                                       :: equals          => field_equals            ! whether other is the same field
     procedure                                       :: derivative      => field_derivative        ! along one coordinate or several
     procedure                                       :: slope           => field_slope             ! along one coordinate
     procedure                                       :: partial         => field_partial           ! in a field
     procedure                                       :: dot             => field_dot               ! the products of the components, summed
     procedure                                       :: value           => field_value             ! this, where the fields are those of the solution
     procedure                                       :: values          => field_values            ! its numbers, point after point
     procedure                                       :: combine_numbers => field_combine_numbers   ! this = factor * this + other, both of numbers
     procedure                                       :: provide_values  => field_provide_values    ! to the fields of the solution
     procedure                                       :: restriction     => field_restriction       ! this, restricted onto omega
     procedure(map_interface)      , deferred        :: prolongation                               ! this, prolonged onto omega
     procedure                     , non_overridable :: cost            => field_cost              ! one exchange of a part's halo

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
  ! Type that models a residual, the implicit definition: its equation
  ! is zero on a slice of the manifold, or at most zero when it is an
  ! inequality. This is a law. A residual joins the next one, as a
  ! manifold joins its next portion, and all of them apply. A manifold
  ! satisfies its laws by its points, and it keeps them, each without a
  ! slice, since they apply at its own points. With a multiplier a law
  ! is a term of a Lagrangian.
  !
  ! The slice is a copy and not the manifold that a field points to: it
  ! is often what an operator made, as the slice at the first instant,
  ! which is gone after the statement that made it.
  !
  ! A residual is a special field: its values are those of the
  ! equations, and it states that they vanish. So its operators are
  ! those of a field, with a law's meaning:
  !
  !      law + other     the laws of both, joined
  !      law - other     the laws of law without those of other
  !      law * other     the equations, multiplied one by one
  !      law / other     the equations, divided one by one
  !      law ** power    the equations, raised, as in least squares
  !      number * law    the equations, scaled
  !      lambda * law    the term of a law and its multiplier.
  !
  ! An inequality is scaled by a positive number alone. Only a law
  ! joins a law, so neither a field nor a number is added to one.
  ! Joined laws apply together, so omega % slice(law + other) is where
  ! both are satisfied.
  !=====================================================================!

  type, abstract, extends(field) :: residual

     class(field)   , allocatable :: equation               ! zero where the law applies
     class(manifold), allocatable :: slice                  ! where the law applies, a copy that the residual keeps
     logical                      :: inequality = .false.   ! at most zero, in place of zero
     class(residual), allocatable :: joined                 ! the next law, with those after it

   contains

     procedure, non_overridable :: num_laws       => residual_num_laws         ! of this one and those it joins
     procedure, non_overridable :: law            => residual_law              ! one of them, with those after it
     procedure, non_overridable :: construct      => residual_construct        ! the law of an equation on a slice
     procedure, non_overridable :: add            => residual_add              ! the laws of other, joined
     procedure, non_overridable :: multiply       => residual_multiply         ! the equations, scaled
     procedure, non_overridable :: add_constant   => residual_add_constant     ! refused: only a law joins a law
     procedure, non_overridable :: transform      => residual_transform        ! the equations, one by one
     procedure, non_overridable :: equals         => residual_equals           ! the equations, one by one
     procedure, non_overridable :: slope          => residual_slope            ! the equations, one by one
     procedure, non_overridable :: partial        => residual_partial          ! the equations, one by one
     procedure, non_overridable :: value          => residual_value            ! the equations, one by one
     procedure, non_overridable :: values         => residual_values           ! the equations, one after another
     procedure                  :: provide_values => residual_provide_values   ! the values where the laws hold
     procedure, non_overridable :: restriction    => residual_restriction      ! each law, on omega
     procedure, non_overridable :: prolongation   => residual_prolongation     ! each law, on omega
     procedure, private         :: map            => residual_map              ! each law restricted or prolonged

  end type residual

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the enrichment of the basis, as its family allows:
     ! in order, by knot insertion, or in modes. share has, for each
     ! member of the basis (an element, a knot span, a mode), its share
     ! of the projection error of the Lagrangian, which is what the
     ! basis leaves out. The members whose share exceeds an equal share
     ! are the support of the error. Where the support is small, the
     ! basis enriches there alone, and where it is wide, everywhere: of
     ! the two, the one that adds fewer functions. There is no knob.
     ! True when the basis enriched anywhere; a locked basis, and a
     ! nodal one, enrich nothing.
     !----------------------------------------------------------------!

     impure function enrich_interface(this, share) result(enriched)

       import :: basis, dp

       class(basis), intent(inout) :: this
       real(dp)    , intent(in)    :: share(:)
       logical                     :: enriched

     end function enrich_interface

     !----------------------------------------------------------------!
     ! Interface for the unisolvent points of the basis on omega, where
     ! restriction is the identity. They are the discrete manifold, one
     ! point per basis function, chosen to drive inverse_error down on
     ! the basis as it is. A nodal basis has no others to pick: its own
     ! are the discrete manifold that contains it.
     !----------------------------------------------------------------!

     impure function unisolvent_points_interface(this, omega) result(unisolvent_points)

       import :: basis, manifold

       class(basis)   , intent(in)  :: this
       class(manifold), intent(in)  :: omega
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
     ! Interface for the law that an equation is zero on this manifold.
     !----------------------------------------------------------------!

     impure function law_interface(this, equation) result(law)

       import :: manifold, field, residual

       class(manifold), intent(in)  :: this
       class(field)   , intent(in)  :: equation
       class(residual), allocatable :: law

     end function law_interface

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
     ! Interface for an operation on this field at each point: this =
     ! operation(this), or this = operation(this, number), or this =
     ! operation(this, other). operation is one of those of this
     ! module, as SINE, POWER or PRODUCT. A child states this one
     ! alone: the sum with a constant, the power, the product, the
     ! quotient and the functions of a field are made of it.
     !----------------------------------------------------------------!

     pure subroutine transform_interface(this, operation, number, other)

       import :: field, dp

       class(field), intent(inout)        :: this
       integer     , intent(in)           :: operation
       real(dp)    , intent(in), optional :: number
       class(field), intent(in), optional :: other

     end subroutine transform_interface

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
     ! Interface for left + right; its body is in
     ! operation_field_arithmetic, since the sum of a field and a
     ! Lagrangian is a Lagrangian.
     !----------------------------------------------------------------!

     module impure function field_sum(left, right) result(sum)
       class(field), intent(in)  :: left, right
       class(field), allocatable :: sum
     end function field_sum

     !----------------------------------------------------------------!
     ! Interface for left - right; its body is in
     ! operation_field_arithmetic, since the difference of two
     ! residuals removes laws.
     !----------------------------------------------------------------!

     module impure function field_difference(left, right) result(difference)
       class(field), intent(in)  :: left, right
       class(field), allocatable :: difference
     end function field_difference

     !----------------------------------------------------------------!
     ! Interface for left * right; its body is in
     ! operation_field_arithmetic, since the product of a field and a
     ! law is a Lagrangian.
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
       class(field)   , intent(in)         :: left
       class(manifold), intent(in), target :: right
       class(field)   , allocatable        :: product
     end function field_manifold_product

     !----------------------------------------------------------------!
     ! Interface for left / right; its body is in
     ! operation_field_arithmetic, since a field divided by a
     ! Lagrangian is a Lagrangian.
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

contains

  !=====================================================================!
  ! inverse_error: the left inverse, R P = I. Start discrete. Prolong,
  ! then restrict. You get the same discrete field. The error is the
  ! distance from the start in M_h, || R P nodal_field - nodal_field
  ! ||_{M_h}, on the unisolvent points that nodal_field is defined on.
  ! It checks a pick of unisolvent points: after every enrichment,
  ! enrich picks the points again, and inverse_error on the new pick
  ! must be at round-off. It is zero on a nodal basis.
  !=====================================================================!

  impure function inverse_error(this, nodal_field) result(distance)

    class(manifold), intent(in), target :: this
    class(field)   , intent(in)         :: nodal_field
    real(dp)                            :: distance
    class(field)   , allocatable        :: whole_field, other_nodal_field

    whole_field       = nodal_field % prolongation(this)
    other_nodal_field = whole_field % restriction(nodal_field % manifold)
    call other_nodal_field % multiply(-1.0_dp)
    call other_nodal_field % add(nodal_field)
    distance = sqrt(nodal_field % manifold % inner_product(other_nodal_field, other_nodal_field))

  end function inverse_error

  !=====================================================================!
  ! adjoint_error: adjointness, R^T M_h = M P. Start with one field on
  ! each side. Restrict the continuous one and take the discrete inner
  ! product. Prolong the discrete one and take the continuous inner
  ! product. You get the same number. The error is the gap between the
  ! two numbers, | <R whole_field, other_nodal_field>_{M_h} -
  ! <whole_field, P other_nodal_field>_M |, on the unisolvent points
  ! that other_nodal_field is defined on. enrich reports
  ! it when it is above round-off. It is zero on a nodal basis.
  !=====================================================================!

  impure function adjoint_error(this, whole_field, other_nodal_field) result(gap)

    class(manifold), intent(in), target :: this
    class(field)   , intent(in)         :: whole_field, other_nodal_field
    real(dp)                            :: gap
    class(field)   , allocatable        :: nodal_field, other_field

    nodal_field = whole_field % restriction(other_nodal_field % manifold)
    other_field = other_nodal_field % prolongation(this)
    gap         = abs(other_nodal_field % manifold % inner_product(nodal_field, other_nodal_field) - this % inner_product(whole_field, other_field))

  end function adjoint_error

  !=====================================================================!
  ! projection_error: the projection, P R. Start continuous. Restrict,
  ! then prolong. You get the projection of the field onto the basis.
  ! The error is the distance from the start in M, || (I - P R)
  ! whole_field ||_M: the discretization error. It drives enrichment:
  ! enrich returns without enriching when it is at round-off, the same
  ! test as inverse_error and adjoint_error. It is zero on a nodal
  ! basis.
  !=====================================================================!

  impure function projection_error(this, whole_field) result(distance)

    class(manifold), intent(in), target  :: this
    class(field)   , intent(in)          :: whole_field
    real(dp)                             :: distance
    class(manifold), allocatable, target :: unisolvent_points
    class(field)   , allocatable         :: nodal_field, other_field

    unisolvent_points = this % basis % unisolvent_points(this)
    nodal_field       = whole_field % restriction(unisolvent_points)
    other_field       = nodal_field % prolongation(this)
    call other_field % multiply(-1.0_dp)
    call other_field % add(whole_field)
    distance = sqrt(this % inner_product(other_field, other_field))

  end function projection_error

  !=====================================================================!
  ! unit_error: a point counts one, and a law is zero on its own slice.
  ! For this line, equation is zero at one point. There, whole_field
  ! times equation, plus one, is one. The other axioms are of the same
  ! number on both sides, which is also so when every number is zero.
  !=====================================================================!

  impure function unit_error(this, whole_field, equation) result(gap)

    class(manifold), intent(in), target  :: this
    class(field)   , intent(in)          :: whole_field, equation
    real(dp)                             :: gap
    class(manifold), allocatable, target :: point
    class(field)   , allocatable         :: unit

    point = this % slice(equation)
    unit  = whole_field * equation + 1.0_dp
    gap   = abs(amount(point, unit) - 1.0_dp)

  end function unit_error

  !=====================================================================!
  ! closure_error: Gauss's theorem, < du/dx, 1 > = < whole_field, n_x
  ! >. Differentiate whole_field along a coordinate and integrate over
  ! the manifold. Take whole_field on the boundary and integrate it
  ! times the component of the normal along that coordinate, face after
  ! face. You get the same number. The error is the gap between the two
  ! numbers. It is above round-off when the derivative, the quadrature,
  ! the normal and the boundary do not belong together.
  !
  ! For whole_field = 1 the derivative is zero, so the normals of the
  ! boundary add up to zero. A skin that has no volume behind it is
  ! checked by that sum alone: for any other whole_field on a curved
  ! skin the theorem has a term in the curvature.
  !
  ! The sum must be zero for every shape, so its derivative by a number
  ! of the shape must be zero too. Check both where components are
  ! joined: a gap that falls with the mesh can still move with the
  ! shape.
  !=====================================================================!

  impure function closure_error(this, whole_field, coordinate) result(gap)

    class(manifold), intent(in), target  :: this
    class(field)   , intent(in)          :: whole_field, coordinate
    real(dp)                             :: gap
    class(manifold), allocatable, target :: ends
    class(field)   , allocatable         :: slope

    slope = whole_field % derivative(coordinate)
    ends  = this % boundary()
    gap   = abs(amount(this, slope) - flux(ends, whole_field, coordinate))

  end function closure_error

  !=====================================================================!
  ! sum_error: the integral over A + (-B) is that over A less that over
  ! B, for this manifold A and another one B. Where the two are one
  ! manifold, nothing is left of it: its orientation is 0.
  !=====================================================================!

  impure function sum_error(this, other, whole_field) result(gap)

    class(manifold), intent(in), target  :: this, other
    class(field)   , intent(in)          :: whole_field
    real(dp)                             :: gap
    class(manifold), allocatable, target :: both, nothing, opposite, own_opposite

    opposite     = -other
    own_opposite = -this
    both         = this + opposite
    nothing      = this + own_opposite
    gap          = abs(amount(both, whole_field) - amount(this, whole_field) + amount(other, whole_field)) + abs(nothing % orientation)

  end function sum_error

  !=====================================================================!
  ! product_error: the integral over A * B of the product of a field of
  ! each is the product of the two integrals, for this manifold A and
  ! another one B, and the integral over (A * B) / B is that over A.
  !=====================================================================!

  impure function product_error(this, other, whole_field, other_field) result(gap)

    class(manifold), intent(in), target  :: this, other
    class(field)   , intent(in)          :: whole_field, other_field
    real(dp)                             :: gap, total
    class(manifold), allocatable, target :: both, factor
    class(field)   , allocatable         :: both_fields

    both        = this * other
    factor      = both / other
    both_fields = whole_field * other_field
    total       = amount(this, whole_field)
    gap         = abs(amount(both, both_fields) - total * amount(other, other_field)) + abs(amount(factor, whole_field) - total)

  end function product_error

  !=====================================================================!
  ! slice_error: the part of this manifold where an equation is at most
  ! zero ends where the manifold does, as far as the equation is at most
  ! zero there, and where the equation is zero, which is the slice. The
  ! normal of the slice gives the orientation of that end.
  !=====================================================================!

  impure function slice_error(this, whole_field, equation) result(gap)

    class(manifold), intent(in), target  :: this
    class(field)   , intent(in)          :: whole_field, equation
    real(dp)                             :: gap
    class(manifold), allocatable, target :: part, ends, other_ends, face
    class(residual), allocatable         :: law

    allocate(law, source = this % inequality(equation))
    part       = this % slice(law)
    ends       = part % boundary()
    part       = this % boundary()
    other_ends = part % slice(law)
    face       = this % slice(equation)
    gap        = abs(amount(ends, whole_field) - amount(other_ends, whole_field) - flux(face, whole_field, equation))

  end function slice_error

  !=====================================================================!
  ! parametrization_error: this manifold, at the places given for its
  ! coordinates, is itself, where the places cover it once. So the
  ! integral of a field of its coordinates is the same: the field reads
  ! the places, and the lengths are those of the places.
  !=====================================================================!

  impure function parametrization_error(this, whole_field, first, second, third, fourth) result(gap)

    class(manifold), intent(in), target   :: this
    class(field)   , intent(in)           :: whole_field, first
    class(field)   , intent(in), optional :: second, third, fourth
    real(dp)                              :: gap
    class(manifold), allocatable, target  :: points

    points = this % parametrization(first, second, third, fourth)
    gap    = abs(amount(points, whole_field) - amount(this, whole_field))

  end function parametrization_error

  !=====================================================================!
  ! structure_error: the boundary of the pieces is the boundary of the
  ! manifold. The faces of the structure are the pieces of the
  ! wireframe, portion after portion. The roles of a face, one for each
  ! piece that meets there, add up to zero inside and to one on the
  ! boundary. So the portions of the wireframe, each times that sum, add
  ! up to the boundary. A face that no piece has, or that more than two
  ! have, or a number of faces that is not that of the wireframe, makes
  ! the structure that of no manifold.
  !=====================================================================!

  impure function structure_error(this, whole_field) result(gap)

    class(manifold)       , intent(in), target  :: this
    class(field)          , intent(in)          :: whole_field
    real(dp)                                    :: gap, total
    class(manifold)       , allocatable, target :: lines, ends, alone
    class(manifold)       , pointer             :: portion
    class(incidence_graph), allocatable         :: pieces, faces
    integer(int64)        , allocatable         :: meeting(:)
    integer(int64)                              :: face, last_face, item
    integer                                     :: role

    pieces = this % structure()
    lines  = this % wireframe()
    ends   = this % boundary()
    portion => lines
    total     = 0.0_dp
    last_face = 0
    gap       = huge(1.0_dp)

    portions: do

       allocate(alone, source = portion)

       if (allocated(alone % joined)) deallocate(alone % joined)

       faces = alone % structure()

       if (last_face + faces % count(GRAPH_SIDE_A) > pieces % count(GRAPH_SIDE_B)) return

       role = 0

       together: do face = last_face + 1, last_face + faces % count(GRAPH_SIDE_A)

          meeting = pieces % incident(GRAPH_SIDE_B, face)

          if (size(meeting) < 1 .or. size(meeting) > 2) return

          roles: do item = 1, size(meeting)
             role = role + pieces % incidence_role(GRAPH_SIDE_B, face, meeting(item))
          end do roles
       end do together

       last_face = last_face + faces % count(GRAPH_SIDE_A)

       if (role /= 0) total = total + real(role, dp) / faces % count(GRAPH_SIDE_A) * amount(alone, whole_field)

       deallocate(alone)

       if (.not. allocated(portion % joined)) exit portions

       portion => portion % joined

    end do portions

    if (last_face == pieces % count(GRAPH_SIDE_B)) gap = abs(total - amount(ends, whole_field))

  end function structure_error

  !=====================================================================!
  ! The integral of a field over a manifold, as a number: that of the
  ! field restricted onto it. An empty one has none.
  !=====================================================================!

  impure function amount(portion, whole_field) result(total)

    class(manifold), intent(in), target :: portion
    class(field)   , intent(in)         :: whole_field
    real(dp)                            :: total
    class(field)   , allocatable        :: here, one

    here  = whole_field % restriction(portion)
    one   = here ** 0
    total = portion % inner_product(here, one)

  end function amount

  !=====================================================================!
  ! The integral of a field times the component of the normal along a
  ! coordinate, over faces that are joined, each with its own normal.
  !=====================================================================!

  impure function flux(faces, whole_field, coordinate) result(total)

    class(manifold), intent(in), target  :: faces
    class(field)   , intent(in)          :: whole_field, coordinate
    real(dp)                             :: total
    class(manifold), allocatable, target :: face
    class(manifold), pointer             :: portion
    class(field)   , allocatable         :: edge, along, component

    portion => faces
    total = 0.0_dp

    portions: do

       allocate(face, source = portion)

       if (allocated(face % joined)) deallocate(face % joined)

       edge      = whole_field % restriction(face)
       along     = coordinate % restriction(face)
       component = face % normal(along)

       if (face % orientation /= 0) total = total + face % inner_product(edge, component)

       deallocate(face)

       if (.not. allocated(portion % joined)) exit portions

       portion => portion % joined

    end do portions

  end function flux

  !=====================================================================!
  ! The inner product of left and right over the manifold: the integral
  ! of left * right, by the integral of the manifold. It is a quadrature
  ! at points the inner product owns, enough to integrate exactly. These
  ! quadrature points may coincide with the unisolvent points of the
  ! basis, but nothing requires it.
  !
  ! That of the points of a manifold is M_h = P^T M P: that of the two
  ! fields, prolonged. So R^T M_h = M P, and the points need no weights.
  !=====================================================================!

  recursive impure function manifold_inner_product(this, left, right) result(product)

    class(manifold), intent(in) :: this
    class(field)   , intent(in) :: left, right
    real(dp)                    :: product

    if (.not. allocated(this % omega)) error stop 'manifold_inner_product: that of a manifold that is not the points of another is its own'

    product = this % orientation * this % omega % inner_product(left % prolongation(this % omega), right % prolongation(this % omega))

    if (allocated(this % joined)) product = product + this % joined % inner_product(left, right)

  end function manifold_inner_product

  !=====================================================================!
  ! The region of this manifold, by all its laws, one after another.
  ! When second_factor is given, the last laws are those of this second
  ! factor of a product, whose coordinates are not those of the first. A
  ! factor that has a basis keeps it along its coordinates, so the basis
  ! of a product is the product of the bases.
  !
  ! When end_law is given, the region is the end that this law gives to
  ! that of the others. The orientation is then that of the end: an
  ! upper end keeps it, a lower one reverses it, and so does each line
  ! before that of the law. It is 0 when the law gives no end: another
  ! law ends the line before it, or the line is a point.
  !
  ! The region of the points of a manifold is that of the manifold that
  ! they are on, by the same laws, prolonged.
  !=====================================================================!

  recursive impure subroutine manifold_bound(this, second_factor, end_law)

    class(manifold), intent(inout), target   :: this
    class(manifold), intent(in)   , optional :: second_factor
    integer        , intent(in)   , optional :: end_law

    if (.not. allocated(this % omega)) error stop 'manifold_bound: that of a manifold that is not the points of another is its own'

    if (allocated(this % laws)) this % omega % laws = this % laws % prolongation(this % omega)

    this % omega % orientation = this % orientation

    factors: if (.not. present(second_factor)) then
       call this % omega % bound(end_law = end_law)
    else

       if (.not. allocated(second_factor % omega)) error stop 'manifold_bound: that of points and a continuous manifold is not written yet'

       call this % omega % bound(second_factor % omega)

    end if factors

    this % orientation         = this % omega % orientation
    this % omega % orientation = 1

  end subroutine manifold_bound

  !=====================================================================!
  ! A coordinate of the manifold, by its name. That of the points of a
  ! manifold is that of the manifold, restricted.
  !=====================================================================!

  recursive impure function manifold_coordinate(this, name) result(coordinate)

    class(manifold) , intent(in), target :: this
    character(len=*), intent(in)         :: name
    class(field)    , allocatable        :: coordinate, whole

    if (.not. allocated(this % omega)) error stop 'manifold_coordinate: that of a manifold that is not the points of another is its own'

    allocate(whole, source = this % omega % coordinate(name))
    allocate(coordinate, source = whole % restriction(this))

  end function manifold_coordinate

  !=====================================================================!
  ! A field of the manifold, by its name, of num_components components,
  ! or of one when it is absent. One name is one field. Whether it is
  ! fixed or free is told by the laws that read it, so by the
  ! Lagrangian, and not by the field. That of the points of a manifold
  ! is that of the manifold, restricted.
  !=====================================================================!

  recursive impure function manifold_field(this, name, num_components) result(quantity)

    class(manifold) , intent(in), target   :: this
    character(len=*), intent(in)           :: name
    integer         , intent(in), optional :: num_components
    class(field)    , allocatable          :: quantity, whole

    if (.not. allocated(this % omega)) error stop 'manifold_field: that of a manifold that is not the points of another is its own'

    allocate(whole, source = this % omega % field(name, num_components))
    allocate(quantity, source = whole % restriction(this))

  end function manifold_field

  !=====================================================================!
  ! The component of the unit normal along a coordinate, a field of this
  ! manifold, which is a slice, or one face of a boundary. The normal of
  ! a slice is along the gradient of its equation. That of a face has
  ! the sign that Gauss's theorem gives it (closure_error): the face has
  ! an orientation, which tells where the manifold ends from where it
  ! starts, so the normal does not tell it again. That of the points of
  ! a manifold is that of the manifold, restricted.
  !=====================================================================!

  recursive impure function manifold_normal(this, coordinate) result(component)

    class(manifold), intent(in), target :: this
    class(field)   , intent(in)         :: coordinate
    class(field)   , allocatable        :: component, whole

    if (.not. allocated(this % omega)) error stop 'manifold_normal: that of a manifold that is not the points of another is its own'

    allocate(whole, source = this % omega % normal(coordinate % prolongation(this % omega)))
    allocate(component, source = whole % restriction(this))

  end function manifold_normal

  !=====================================================================!
  ! The points of this manifold at given coordinates. There is one field
  ! for each coordinate of this manifold, in their order. All are fields
  ! of one other manifold, whose coordinates are the parameters: plane %
  ! parametrization(r cos(a), r sin(a)) is a circle, whose parameter is
  ! the angle a. The points take the orientation of the parameters, so a
  ! mirror image has the opposite one, and joins what it mirrors by -.
  ! Two parts of the parameters may have the same points, as the two
  ! ends of the circle do; they are added as two manifolds are.
  !
  ! For the points of a manifold, the places are fields on points too:
  ! the result is the points of the parametrization of the manifold.
  !=====================================================================!

  recursive impure function manifold_parametrization(this, first, second, third, fourth) result(points)

    class(manifold), intent(in)           :: this
    class(field)   , intent(in)           :: first
    class(field)   , intent(in), optional :: second, third, fourth
    class(manifold), allocatable          :: points, whole
    class(field)   , allocatable          :: first_place, second_place, third_place, fourth_place

    if (.not. allocated(this % omega)) error stop 'manifold_parametrization: that of a manifold that is not the points of another is its own'

    allocate(first_place, source = first % prolongation(first % manifold % omega))

    if (present(second)) allocate(second_place, source = second % prolongation(second % manifold % omega))
    if (present(third))  allocate(third_place, source = third % prolongation(third % manifold % omega))
    if (present(fourth)) allocate(fourth_place, source = fourth % prolongation(fourth % manifold % omega))

    allocate(whole, source = this % omega % parametrization(first_place, second_place, third_place, fourth_place))
    allocate(points, source = whole % basis % unisolvent_points(whole))

  end function manifold_parametrization

  !=====================================================================!
  ! The wireframe of this manifold: where its pieces end and meet, of
  ! one dimension less, as a mesh is drawn. It has each of its parts
  ! once, in the positive orientation, however many pieces meet there.
  ! That of the points of a manifold is the points of that of the
  ! manifold.
  !=====================================================================!

  recursive impure function manifold_wireframe(this) result(portion)

    class(manifold), intent(in)  :: this
    class(manifold), allocatable :: portion, whole

    if (.not. allocated(this % omega)) error stop 'manifold_wireframe: that of a manifold that is not the points of another is its own'

    allocate(whole, source = this % omega % wireframe())
    allocate(portion, source = whole % basis % unisolvent_points(whole))

  end function manifold_wireframe

  !=====================================================================!
  ! The structure of the pieces of this manifold, side A, and the pieces
  ! of its wireframe, side B, portion after portion: the faces of cells,
  ! or the edges of surfaces. It is the connectivity of the pieces. The
  ! role is the sign of the face in the boundary of the piece, so a line
  ! has the role +1 at the point where it ends and -1 at the point where
  ! it starts. Two pieces that meet at a face have opposite roles there:
  ! what leaves one enters the other. A face with one piece alone is on
  ! the boundary. That of the points of a manifold is that of the
  ! manifold.
  !=====================================================================!

  recursive impure function manifold_structure(this) result(structure)

    class(manifold)       , intent(in)  :: this
    class(incidence_graph), allocatable :: structure

    if (.not. allocated(this % omega)) error stop 'manifold_structure: that of a manifold that is not the points of another is its own'

    allocate(structure, source = this % omega % structure())

  end function manifold_structure

  !=====================================================================!
  ! The integral of a field over this manifold: a field without a
  ! coordinate, which is an objective. That over a sum is the sum of
  ! those over its portions, each with the sign of its orientation. A
  ! Lagrangian is a field too: its integral is its objective and, for
  ! each law, the integral of the law times its multiplier over the
  ! slice of the law. That over the points of a manifold is that of the
  ! field prolonged.
  !=====================================================================!

  recursive impure function manifold_integral(this, integrand) result(total)

    class(manifold), intent(in), target :: this
    class(field)   , intent(in)         :: integrand
    class(field)   , allocatable        :: total, whole

    if (.not. allocated(this % omega)) error stop 'manifold_integral: that of a manifold that is not the points of another is its own'

    allocate(whole, source = this % omega % integral(integrand % prolongation(this % omega)))
    allocate(total, source = whole % restriction(this))

    if (this % orientation /= 1) call total % multiply(real(this % orientation, dp))
    if (allocated(this % joined)) call total % add(this % joined % integral(integrand))

  end function manifold_integral

  !=====================================================================!
  ! The points of this manifold that satisfy equation: zero there, or
  ! each law of a residual. They satisfy the laws of this manifold too.
  ! That of a sum is the sum of those of its portions, without the
  ! portions that have no such point.
  !=====================================================================!

  impure function manifold_slice(this, equation) result(slice)

    class(manifold), intent(in), target  :: this
    class(field)   , intent(in)          :: equation
    class(manifold), allocatable         :: slice, piece, pieces
    class(manifold), pointer             :: portion
    class(residual), allocatable, target :: laws
    class(residual), pointer             :: law
    integer                              :: item

    select type (equation)
    class is (residual)
       allocate(laws, source = equation)
    class default
       allocate(laws, source = this % residual(equation))
    end select

    ! The laws apply at the points of the slice itself
    applications: do item = 1, laws % num_laws()

       law => laws % law(item)

       if (allocated(law % slice)) deallocate(law % slice)

    end do applications

    portion => this

    portions: do

       allocate(piece, source = portion)

       if (allocated(piece % joined)) deallocate(piece % joined)

       joined_laws: if (allocated(piece % laws)) then
          call piece % laws % add(laws)
       else
          allocate(piece % laws, source = laws)
       end if joined_laws

       call piece % bound()

       joined_pieces: if (piece % orientation == 0 .and. portion % orientation /= 0) then
          deallocate(piece)
       else if (.not. allocated(slice)) then
          call move_alloc(piece, slice)
       else

          allocate(pieces, source = slice % sum(piece))
          deallocate(piece, slice)
          call move_alloc(pieces, slice)

       end if joined_pieces

       if (.not. allocated(portion % joined)) exit portions

       portion => portion % joined

    end do portions

    if (.not. allocated(slice)) error stop 'manifold_slice: no point satisfies the laws'

  end function manifold_slice

  !=====================================================================!
  ! The product of two manifolds, in this order: the points that satisfy
  ! the laws of both, along the coordinates of the first and then those
  ! of the second. The orientation is the product of the two, and so is
  ! the basis: each factor keeps its own along its coordinates.
  !=====================================================================!

  impure function manifold_product(this, other) result(product)

    class(manifold), intent(in)  :: this, other
    class(manifold), allocatable :: product

    if (allocated(this % joined) .or. allocated(other % joined)) error stop 'manifold_product: that of a sum is not written yet'

    allocate(product, source = this)
    product % orientation = this % orientation * other % orientation

    second_factor: if (allocated(product % laws) .and. allocated(other % laws)) then
       call product % laws % add(other % laws)
    else if (allocated(other % laws)) then
       allocate(product % laws, source = other % laws)
    end if second_factor

    call product % bound(second_factor = other)

  end function manifold_product

  !=====================================================================!
  ! The factor of this manifold that is left without other: its laws
  ! without those of other.
  !=====================================================================!

  impure function manifold_quotient(this, other) result(quotient)

    class(manifold), intent(in)  :: this, other
    class(manifold), allocatable :: quotient

    if (allocated(this % joined) .or. allocated(other % joined)) error stop 'manifold_quotient: that of a sum is not written yet'
    if (.not. (allocated(this % laws) .and. allocated(other % laws))) error stop 'manifold_quotient: a factor is known by its laws'

    allocate(quotient, source = this)
    quotient % orientation = this % orientation * other % orientation
    quotient % laws        = this % laws - other % laws
    call quotient % bound()

  end function manifold_quotient

  !=====================================================================!
  ! The two manifolds joined: the portions of the first, then those of
  ! the second. A portion that both have is there once, and cancels when
  ! its two orientations are opposite. Two portions are one when their
  ! laws are equal, in the same order.
  !=====================================================================!

  impure function manifold_sum(this, other) result(sum)

    class(manifold), intent(in)          :: this
    class(manifold), intent(in), target  :: other
    class(manifold), allocatable, target :: sum
    class(manifold), pointer             :: portion, place

    allocate(sum, source = this)
    portion => other

    portions: do

       if (.not. allocated(portion % laws)) error stop 'manifold_sum: a portion is known by its laws'

       place => sum

       places: do

          if (.not. allocated(place % laws)) error stop 'manifold_sum: a portion is known by its laws'

          same_portion: if (place % laws % equals(portion % laws)) then

             place % orientation = max(-1, min(1, place % orientation + portion % orientation))
             exit places

          else if (.not. allocated(place % joined)) then

             allocate(place % joined, source = portion)

             if (allocated(place % joined % joined)) deallocate(place % joined % joined)

             exit places

          end if same_portion

          place => place % joined

       end do places

       if (.not. allocated(portion % joined)) exit portions

       portion => portion % joined

    end do portions

  end function manifold_sum

  !=====================================================================!
  ! Where this manifold ends: the sum, over the inequalities of each
  ! portion, of the points where each is zero, with the orientation that
  ! bound gives it. An end that two portions share cancels, so the
  ! boundary has no boundary: every portion of that has the orientation
  ! 0. A manifold without an end gives itself, with the orientation 0.
  !=====================================================================!

  impure function manifold_boundary(this) result(boundary)

    class(manifold), intent(in), target  :: this
    class(manifold), allocatable         :: boundary, ends
    class(manifold), allocatable, target :: end_portion
    class(manifold), pointer             :: portion
    class(residual), pointer             :: law
    integer                              :: item

    portion => this

    portions: do

       if (.not. allocated(portion % laws)) error stop 'manifold_boundary: a portion is known by its laws'

       laws: do item = 1, portion % laws % num_laws()

          law => portion % laws % law(item)

          if (.not. law % inequality) cycle laws

          ! The points of the portion where the inequality is zero
          allocate(end_portion, source = portion)

          if (allocated(end_portion % joined)) deallocate(end_portion % joined)

          law => end_portion % laws % law(item)
          law % inequality = .false.
          call end_portion % bound(end_law = item)

          joined_ends: if (end_portion % orientation /= 0 .and. allocated(boundary)) then

             allocate(ends, source = boundary % sum(end_portion))
             deallocate(boundary)
             call move_alloc(ends, boundary)

          else if (end_portion % orientation /= 0) then
             allocate(boundary, source = end_portion)
          end if joined_ends

          deallocate(end_portion)

       end do laws

       if (.not. allocated(portion % joined)) exit portions

       portion => portion % joined

    end do portions

    if (allocated(boundary)) return

    allocate(boundary, source = this)

    if (allocated(boundary % joined)) deallocate(boundary % joined)

    boundary % orientation = 0

  end function manifold_boundary

  !=====================================================================!
  ! This manifold with the opposite orientation of every portion.
  !=====================================================================!

  impure function manifold_negative(this) result(negative)

    class(manifold), intent(in)          :: this
    class(manifold), allocatable, target :: negative
    class(manifold), pointer             :: portion

    allocate(negative, source = this)
    portion => negative

    portions: do

       portion % orientation = -portion % orientation

       if (.not. allocated(portion % joined)) exit portions

       portion => portion % joined

    end do portions

  end function manifold_negative

  !=====================================================================!
  ! The cost of one exchange of the halo of a part of the share: one
  ! exchange, sending the bytes of the values that the halo reads, one
  ! real(dp) for each side-A member of the halo. This is exact: the
  ! share is the partitioned structure, whose side-A members are the
  ! fields, one scalar each, as extent counts them; a field with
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
  ! law = result, where result is what an operator made of residuals:
  ! declared a field, it is a residual. The copy is made before the
  ! left side is released, so the right side may read it.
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
  ! Adds a constant to this field at each point: this = this + value.
  ! Added to an empty field, which is zero, value makes the constant
  ! field.
  !=====================================================================!

  pure subroutine field_add_constant(this, value)

    class(field), intent(inout) :: this
    real(dp)    , intent(in)    :: value

    call this % transform(SUM, number = value)

  end subroutine field_add_constant

  !=====================================================================!
  ! Multiplies this field by other at each point: this = this * other,
  ! where other is on the manifold of this. A Lagrangian joins the laws
  ! of other, so it is impure.
  !=====================================================================!

  impure subroutine field_multiply_field(this, other)

    class(field), intent(inout) :: this
    class(field), intent(in)    :: other

    call this % transform(PRODUCT, other = other)

  end subroutine field_multiply_field

  !=====================================================================!
  ! Divides this field by other at each point: this = this / other.
  !=====================================================================!

  impure subroutine field_divide_field(this, other)

    class(field), intent(inout) :: this
    class(field), intent(in)    :: other

    call this % transform(QUOTIENT, other = other)

  end subroutine field_divide_field

  !=====================================================================!
  ! Raises this field to exponent at each point: this = this **
  ! exponent. An exponent that is a whole number multiplies, so the
  ! values may be negative.
  !=====================================================================!

  pure subroutine field_raise(this, exponent)

    class(field), intent(inout) :: this
    real(dp)    , intent(in)    :: exponent

    call this % transform(POWER, number = exponent)

  end subroutine field_raise

  !=====================================================================!
  ! The derivative of a field along a coordinate, or along several, one
  ! after another.
  !=====================================================================!

  recursive impure function field_derivative(this, first, second, third, fourth) result(derivative)

    class(field), intent(in)           :: this
    class(field), intent(in)           :: first
    class(field), intent(in), optional :: second, third, fourth
    class(field), allocatable          :: derivative, slope

    allocate(slope, source = this % slope(first))

    orders: if (present(second)) then
       allocate(derivative, source = slope % derivative(second, third, fourth))
    else
       call move_alloc(slope, derivative)
    end if orders

  end function field_derivative

  !=====================================================================!
  ! The derivative of this field along one coordinate. That along
  ! several is written once, in derivative. That of a field that was
  ! restricted is that of the whole one, restricted back.
  !=====================================================================!

  recursive impure function field_slope(this, coordinate) result(slope)

    class(field), intent(in)  :: this, coordinate
    class(field), allocatable :: slope
    class(field), allocatable :: prolonged, mapped

    if (.not. allocated(this % manifold % omega)) error stop 'field_slope: that of a field on a manifold that is not the points of another is its own'

    allocate(prolonged, source = this % prolongation(this % manifold % omega))
    allocate(mapped, source = prolonged % slope(coordinate % prolongation(prolonged % manifold)))
    allocate(slope, source = mapped % restriction(this % manifold))

  end function field_slope

  !=====================================================================!
  ! The partial derivative of this field in the fields that it reads,
  ! taken at the values that they have in the solution. That of a
  ! Lagrangian, in all of its fields, is dL/dz, over the three blocks
  ! alike. Stationarity is the condition that it vanishes, which Newton
  ! drives to the projection error. That of a density, in one field, is
  ! the law
  ! of that field inside the manifold: a derivative of the field is
  ! moved by parts onto the partial in it, and the terms on the boundary
  ! are left out. That of a field that was restricted is that of the
  ! whole one, restricted back.
  !=====================================================================!

  recursive impure function field_partial(this, solution) result(gradient)

    class(field), intent(in)  :: this, solution
    class(field), allocatable :: gradient
    class(field), allocatable :: prolonged, mapped

    if (.not. allocated(this % manifold % omega)) error stop 'field_partial: that of a field on a manifold that is not the points of another is its own'

    allocate(prolonged, source = this % prolongation(this % manifold % omega))
    allocate(mapped, source = prolonged % partial(solution % prolongation(prolonged % manifold)))
    allocate(gradient, source = mapped % restriction(this % manifold))

  end function field_partial

  !=====================================================================!
  ! This field, where each field that it reads has the values that it
  ! has in the solution, or in an estimate of one. A field reads its own
  ! values: u % value(solution). That of a field that was restricted is
  ! that of the whole one, restricted back.
  !=====================================================================!

  recursive impure function field_value(this, solution) result(value)

    class(field), intent(in)  :: this, solution
    class(field), allocatable :: value
    class(field), allocatable :: prolonged, mapped

    if (.not. allocated(this % manifold % omega)) error stop 'field_value: that of a field on a manifold that is not the points of another is its own'

    allocate(prolonged, source = this % prolongation(this % manifold % omega))
    allocate(mapped, source = prolonged % value(solution % prolongation(prolonged % manifold)))
    allocate(value, source = mapped % restriction(this % manifold))

  end function field_value

  !=====================================================================!
  ! Gives the fields of the solution the values of this field: another
  ! solution gives its own, laws give those where they hold, and a
  ! Lagrangian gives those of its minimum. A field of the solution that
  ! is not given keeps its values. A field that was restricted gives
  ! those of the whole one.
  !=====================================================================!

  recursive impure subroutine field_provide_values(this, solution)

    class(field), intent(in)    :: this
    class(field), intent(inout) :: solution
    class(field), allocatable   :: prolonged

    if (.not. allocated(this % manifold % omega)) error stop 'field_provide_values: those of a field on a manifold that is not the points of another are its own'

    allocate(prolonged, source = this % prolongation(this % manifold % omega))
    call prolonged % provide_values(solution)

  end subroutine field_provide_values

  !=====================================================================!
  ! Restricts this field onto omega. Restriction R onto the unisolvent
  ! points of a basis evaluates a continuous field at each unisolvent
  ! point. On the manifold of the field itself, it is the identity. A
  ! field that was restricted is restricted onto other points from the
  ! whole one.
  !=====================================================================!

  recursive impure function field_restriction(this, omega) result(mapped)

    class(field)   , intent(in)         :: this
    class(manifold), intent(in), target :: omega
    class(field)   , allocatable        :: mapped
    class(field)   , allocatable        :: prolonged

    if (.not. allocated(this % manifold % omega)) error stop 'field_restriction: that of a field on a manifold that is not the points of another is its own'

    allocate(prolonged, source = this % prolongation(this % manifold % omega))
    allocate(mapped, source = prolonged % restriction(omega))

  end function field_restriction

  !=====================================================================!
  ! Scales the numbers of this field by factor, and adds those of
  ! another field, when it is present.
  !=====================================================================!

  pure subroutine field_combine_numbers(this, factor, other)

    class(field), intent(inout)        :: this
    real(dp)    , intent(in)           :: factor
    class(field), intent(in), optional :: other

    if (.not. allocated(this % numbers)) error stop 'field_combine_numbers: the numbers of fields and an expression are not added'

    this % numbers = factor * this % numbers

    if (.not. present(other)) return

    if (.not. allocated(other % numbers)) error stop 'field_combine_numbers: the numbers of fields and an expression are not added'
    if (size(this % numbers) /= size(other % numbers)) error stop 'field_combine_numbers: the two fields are on two bases, or on two sets of points'

    this % numbers = this % numbers + other % numbers

  end subroutine field_combine_numbers

  !=====================================================================!
  ! The numbers of this field, point after point.
  !=====================================================================!

  pure function field_values(this) result(values)

    class(field), intent(in)  :: this
    real(dp)    , allocatable :: values(:)

    if (.not. allocated(this % numbers)) error stop 'field_values: an expression has values once its fields have'

    values = this % numbers

  end function field_values

  !=====================================================================!
  ! Whether other is the same field. Two fields of numbers are, when
  ! their numbers are equal.
  !=====================================================================!

  recursive pure function field_equals(this, other) result(equals)

    class(field), intent(in) :: this, other
    logical                  :: equals

    equals = .false.

    if (.not. (allocated(this % numbers) .and. allocated(other % numbers))) return
    if (size(this % numbers) /= size(other % numbers)) return

    equals = all(this % numbers == other % numbers)

  end function field_equals

  !=====================================================================!
  ! The dot product of two fields at each point. Each has one component,
  ! so it is their product.
  !=====================================================================!

  impure function field_dot(this, other) result(product)

    class(field), intent(in)  :: this, other
    class(field), allocatable :: product

    allocate(product, source = this)
    call product % multiply_field(other)

  end function field_dot

  !=====================================================================!
  ! The law that equation is at most zero on this manifold.
  !=====================================================================!

  impure function manifold_inequality(this, equation) result(law)

    class(manifold), intent(in)  :: this
    class(field)   , intent(in)  :: equation
    class(residual), allocatable :: law

    allocate(law, source = this % residual(equation))
    law % inequality = .true.

  end function manifold_inequality

  !=====================================================================!
  ! The number of the laws, zero for an empty residual.
  !=====================================================================!

  recursive pure function residual_num_laws(this) result(num_laws)

    class(residual), intent(in) :: this
    integer                     :: num_laws

    num_laws = merge(1, 0, allocated(this % equation))

    if (allocated(this % joined)) num_laws = num_laws + this % joined % num_laws()

  end function residual_num_laws

  !=====================================================================!
  ! One of the laws, with those that it joins after it.
  !=====================================================================!

  recursive impure function residual_law(this, item) result(law)

    class(residual), intent(in), target :: this
    integer        , intent(in)         :: item
    class(residual), pointer            :: law

    if (item == 1) law => this
    if (item > 1)  law => this % joined % law(item - 1)

  end function residual_law

  !=====================================================================!
  ! Makes this residual the one law that equation is zero on slice, or
  ! at the points of the manifold that keeps the law.
  !=====================================================================!

  impure subroutine residual_construct(this, equation, slice)

    class(residual), intent(inout)        :: this
    class(field)   , intent(in)           :: equation
    class(manifold), intent(in), optional :: slice

    if (allocated(this % equation)) deallocate(this % equation)
    if (allocated(this % slice))    deallocate(this % slice)
    if (allocated(this % joined))   deallocate(this % joined)

    this % inequality = .false.
    allocate(this % equation, source = equation)

    if (.not. present(slice)) return
    if (allocated(slice % joined)) error stop 'residual_construct: a law on a sum is not written yet'
    if (slice % orientation == 0)  error stop 'residual_construct: a cancelled manifold has no points for a law'

    allocate(this % slice, source = slice)

  end subroutine residual_construct

  !=====================================================================!
  ! Joins the laws of other after these, so that all of them apply. A
  ! law that both have, the same equation on the same slice, enters
  ! once; that is not written yet, so such a law enters twice. Only a
  ! law joins a law: a field that is added to a residual is a law that
  ! misses its slice.
  !=====================================================================!

  recursive impure subroutine residual_add(this, other)

    class(residual), intent(inout) :: this
    class(field)   , intent(in)    :: other

    select type (other)
    class is (residual)

       places: if (other % num_laws() == 0) then
          return
       else if (this % num_laws() == 0) then

          allocate(this % equation, source = other % equation)
          this % inequality = other % inequality

          if (allocated(other % slice))  allocate(this % slice , source = other % slice)
          if (allocated(other % joined)) allocate(this % joined, source = other % joined)

       else if (allocated(this % joined)) then
          call this % joined % add(other)
       else
          allocate(this % joined, source = other)
       end if places

    class default

       error stop 'residual: only a law joins a law'

    end select

  end subroutine residual_add

  !=====================================================================!
  ! Scales each equation by factor. An inequality keeps its sense only
  ! under a positive factor.
  !=====================================================================!

  recursive pure subroutine residual_multiply(this, factor)

    class(residual), intent(inout) :: this
    real(dp)       , intent(in)    :: factor

    if (this % inequality .and. factor <= 0.0_dp) error stop 'residual: an inequality is scaled by a positive factor'

    if (allocated(this % equation)) call this % equation % multiply(factor)
    if (allocated(this % joined))   call this % joined % multiply(factor)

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
  ! Transforms each equation by a function of it, and of other. Its
  ! products, its quotients and its powers are made of this one. An
  ! inequality is refused, since only a positive number keeps its sense.
  !=====================================================================!

  recursive pure subroutine residual_transform(this, operation, number, other)

    class(residual), intent(inout)        :: this
    integer        , intent(in)           :: operation
    real(dp)       , intent(in), optional :: number
    class(field)   , intent(in), optional :: other

    if (this % inequality) error stop 'residual: an inequality is scaled by a positive number alone'

    operands: if (present(other)) then

       ! Another residual has as many laws, taken one by one
       select type (other)
       class is (residual)

          if (this % num_laws() /= other % num_laws()) error stop 'residual: the laws are as many on both sides'

          if (allocated(this % equation)) call this % equation % transform(operation, number, other % equation)
          if (allocated(this % joined))   call this % joined % transform(operation, number, other % joined)

          return

       end select

    end if operands

    if (allocated(this % equation)) call this % equation % transform(operation, number, other)
    if (allocated(this % joined))   call this % joined % transform(operation, number, other)

  end subroutine residual_transform

  !=====================================================================!
  ! Whether other states the same laws, in the same order.
  !=====================================================================!

  recursive pure function residual_equals(this, other) result(equals)

    class(residual), intent(in) :: this
    class(field)   , intent(in) :: other
    logical                     :: equals

    equals = .false.

    select type (other)
    class is (residual)

       equals = this % num_laws() == other % num_laws() .and. (this % inequality .eqv. other % inequality)

       if (equals .and. allocated(this % equation)) equals = this % equation % equals(other % equation)
       if (equals .and. allocated(this % joined))   equals = this % joined % equals(other % joined)

    end select

  end function residual_equals

  !=====================================================================!
  ! The derivative of each equation, on its own slice: a law that is
  ! zero along a coordinate has a derivative along it that is zero too.
  !=====================================================================!

  impure function residual_slope(this, coordinate) result(slope)

    class(residual), intent(in)          :: this
    class(field)   , intent(in)          :: coordinate
    class(field)   , allocatable         :: slope, equation
    class(residual), allocatable, target :: slopes
    class(residual), pointer             :: law
    integer                              :: item

    allocate(slopes, source = this)

    equations: do item = 1, this % num_laws()

       law => slopes % law(item)
       allocate(equation, source = law % equation % slope(coordinate))
       call move_alloc(equation, law % equation)

    end do equations

    call move_alloc(slopes, slope)

  end function residual_slope

  !=====================================================================!
  ! The partial derivative of each equation in a field, on its own
  ! slice.
  !=====================================================================!

  impure function residual_partial(this, solution) result(gradient)

    class(residual), intent(in)          :: this
    class(field)   , intent(in)          :: solution
    class(field)   , allocatable         :: gradient, equation
    class(residual), allocatable, target :: partials
    class(residual), pointer             :: law
    integer                              :: item

    allocate(partials, source = this)

    equations: do item = 1, this % num_laws()

       law => partials % law(item)
       allocate(equation, source = law % equation % partial(solution))
       call move_alloc(equation, law % equation)

    end do equations

    call move_alloc(partials, gradient)

  end function residual_partial

  !=====================================================================!
  ! The equations, where their fields have the values of those of the
  ! solution. They are zero where the laws hold.
  !=====================================================================!

  impure function residual_value(this, solution) result(value)

    class(residual), intent(in)          :: this
    class(field)   , intent(in)          :: solution
    class(field)   , allocatable         :: value, equation
    class(residual), allocatable, target :: evaluated
    class(residual), pointer             :: law
    integer                              :: item

    allocate(evaluated, source = this)

    equations: do item = 1, this % num_laws()

       law => evaluated % law(item)
       allocate(equation, source = law % equation % value(solution))
       call move_alloc(equation, law % equation)

    end do equations

    call move_alloc(evaluated, value)

  end function residual_value

  !=====================================================================!
  ! The numbers of the equations, one law after another.
  !=====================================================================!

  recursive pure function residual_values(this) result(values)

    class(residual), intent(in)  :: this
    real(dp)       , allocatable :: values(:)

    allocate(values(0))

    if (allocated(this % equation)) values = this % equation % values()
    if (allocated(this % joined))   values = [values, this % joined % values()]

  end function residual_values

  !=====================================================================!
  ! Gives the fields of the solution the values where these laws hold.
  ! A kind states its own. Those of laws on the points of a manifold
  ! are those of the laws prolonged onto that manifold, the omega of
  ! the manifold of the solution, at the solution prolonged.
  !=====================================================================!

  recursive impure subroutine residual_provide_values(this, solution)

    class(residual), intent(in)    :: this
    class(field)   , intent(inout) :: solution
    class(field)   , allocatable   :: laws, values

    if (.not. allocated(solution % manifold % omega)) error stop 'residual_provide_values: those of laws on a manifold that is not the points of another are their own'

    allocate(values, source = solution % prolongation(solution % manifold % omega))
    allocate(laws, source = this % prolongation(values % manifold))
    call laws % provide_values(values)
    solution % numbers = values % values()

  end subroutine residual_provide_values

  !=====================================================================!
  ! Restricts or prolongs each law onto omega: its equation, on the
  ! slice of omega where the law applies. The residual is of the kind of
  ! omega.
  !=====================================================================!

  recursive impure function residual_map(this, omega, is_restriction) result(mapped)

    class(residual), intent(in)         :: this
    class(manifold), intent(in), target :: omega
    logical        , intent(in)         :: is_restriction
    class(field)   , allocatable        :: mapped, equation
    class(residual), allocatable        :: law

    if (.not. allocated(this % equation)) error stop 'residual: one without a law is not mapped'

    if (is_restriction)       allocate(equation, source = this % equation % restriction(omega))
    if (.not. is_restriction) allocate(equation, source = this % equation % prolongation(omega))

    ! A law of the kind of omega, where this law applies
    allocate(law, source = omega % residual(equation))
    call law % construct(equation, this % slice)
    law % inequality = this % inequality

    if (allocated(this % joined)) call law % add(this % joined % map(omega, is_restriction))

    call move_alloc(law, mapped)

  end function residual_map

  !=====================================================================!
  ! Restricts each law onto omega.
  !=====================================================================!

  impure function residual_restriction(this, omega) result(mapped)

    class(residual), intent(in)         :: this
    class(manifold), intent(in), target :: omega
    class(field)   , allocatable        :: mapped

    allocate(mapped, source = this % map(omega, is_restriction = .true.))

  end function residual_restriction

  !=====================================================================!
  ! Prolongs each law onto omega.
  !=====================================================================!

  impure function residual_prolongation(this, omega) result(mapped)

    class(residual), intent(in)         :: this
    class(manifold), intent(in), target :: omega
    class(field)   , allocatable        :: mapped

    allocate(mapped, source = this % map(omega, is_restriction = .false.))

  end function residual_prolongation

end module operation_field
