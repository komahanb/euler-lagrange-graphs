# Locked interfaces: hand-off for the integration

This file is the instruction set for completing the integration of the contract sketch into euler-lagrange-graphs. It arrives as the last commit of the patch series `contract-sketch-series.patch`, which applies on master 44937037 ("Partial solve: the reduced derivative tested, several components and images") with `git am`. The series adds the folder `contract/` (the sketch, its tests and their outputs) and changes one file of `src/` (Section 3). Nothing is pushed, and nothing is to be merged into master without Komahan's review.

A second series, `unify-stationarity.patch` (two commits, from the thread that unified the stationarity paths), removes the engine's seeded-multiplier path and fixes the factor bug on master. Apply that series first, then this one, and resolve any conflict in favour of the rule in Section 0. Whether the two series apply cleanly together was not checked here.

## 0. The rule

One Lagrangian, three blocks of unknowns (multipliers, states, design), stationarity in each alike, and no special path for any block. The code cannot know what an adjoint or a tangent is; it cannot know whether a time scheme is single, chained, heterogeneous or windowed; and it cannot know whether a decision has the reach of a step, a window or the horizon. The sketch owns no scheme and no discretization: every scheme, every space discretization and every solve is supplied by the existing modules. Vocabulary: stationarity (not derivative), assembly (not join), prolongation and restriction (not lifting or reconstruction), inner product, integration and quadrature as defined in Section 1.1. The design with the fewest lines of code wins every tie.

## 1. Interfaces

### 1.1 Inner product

The inner product is the interface; integration is what it does; quadrature is only the numerical way of integrating. Two fields and a manifold go in, and a number comes out. The integration is analytic where the expression closes and numerical otherwise; the expression decides, and no flag exists. The manifold or its discretization supplies the rule: element Gauss rules for FEM and IGA, face sums for FVM, the chain's `step_quadrature` in time. FD supplies the rule of the instants it is placed on.

```fortran
! operation_pairing
interface inner_product
   module procedure inner_product_of
end interface inner_product

function inner_product_of(a, b, over) result(this)
  type(continuous_field)   , intent(in) :: a, b
  class(continuous_support), intent(in) :: over
  type(continuous_field)                :: this     ! the integral of a*b over `over`, symbolic until evaluated
end function inner_product_of

! operation_manifold (continuous_support) and every discretization:
! the rule of integration of one integrand
function integration_rule(this, integrand) result(rule)
  class(continuous_support), intent(in) :: this
  type(continuous_field)   , intent(in) :: integrand
  type(quadrature_rule)                 :: rule     ! operation_reference_element's type
end function integration_rule
```

The analytic integration already exists: `manifold % integrate(f, along, over)` (operation_manifold.f90, near line 1180) integrates a polynomial, or a polynomial on each piece such as a spline, by the Gauss rule of the fewest points exact for its degree, to the arithmetic. The inner product calls it where the integrand is polynomial in the coordinate, and the support's own rule otherwise. The sketch's `rule_of` repeats this decision and is deleted.

Callers: `integrated_pairing` becomes `inner_product(lambda, r, over)`; `integral(f, over, from, to)` (operation_field.f90, line 833) becomes `inner_product(f, one, over)` with the window carried as today. Neither keeps an integration of its own.

### 1.2 Lagrangian contract

The Lagrangian goes in. The stationarity residual of L in all its unknowns taken alike comes out, together with the second partials of L, as entries or as their action. The contract carries no knowledge of adjoint or tangent, of single, chained or windowed schemes, or of step, window or horizon. The contract is the library's `operation` (operation_action.f90): `apply` is the stationarity residual ∂L/∂z, `partial_action` is the action of the second partials ∂²L/∂z², and `explicit_jacobian` gives their entries. One addition carries the leading part:

```fortran
! operation_action (type operation)
procedure :: leading_jacobian => operation_explicit_jacobian   ! default: the whole second partial
```

A Lagrangian's operation overrides `leading_jacobian` with the leading part of each law in each measure, read from the expression: the highest-order partial of each law in each unknown, as decided by the sketch's `leading()` (lagrangian_contract.f90). The discrete side already provides `apply` and the entries through `discrete_minimand`; the continuous side adds them through 1.4.

### 1.3 Rung

The rung joins one continuous Lagrangian and its discrete image. It has one map up and two maps down, because a field and a residual are restricted differently.

```fortran
type, abstract :: rung
   class(continuous_lagrangian), allocatable :: continuous
   type(discrete_lagrangian)   , allocatable :: discrete    ! restriction(continuous, onto=omega_h), 1.8
 contains
   procedure(map_of), deferred :: restriction            ! field: coefficients -> values at the instants (sampling)
   procedure(map_of), deferred :: prolongation           ! field: values -> coefficients (weighted least squares)
   procedure(map_of), deferred :: residual_restriction   ! residual: the transpose of the prolongation
   procedure, non_overridable  :: identity               ! |P(R c) - c|, prolongation after restriction
end type rung

abstract interface
   function map_of(this, x) result(y)
     import :: rung, dp
     class(rung), intent(in) :: this
     real(dp)   , intent(in) :: x(:)
     real(dp), allocatable   :: y(:)
   end function map_of
end interface
```

The prolongation is the least-squares fit onto the manifold's basis with trapezoid weights over the instants. The sketch's `basis_rung`, `restricted` and `prolonged` (sketch_galerkin.f90) are the reference implementation. The two field maps are the generics `restriction` and `prolongation` of 1.8, so the rung holds no maps of its own but the transpose for the residual. The library's `restriction` and `prolongation` types (operation_field.f90, lines 340 and 366) map named fields between two statements by an expression; whether the rung's maps become members of those types or stay separate is open item 9.

### 1.4 Continuous minimize in the manifold basis

The manifold supplies the basis; the Lagrangian never chooses it. The continuous minimize decomposes the fields in that basis, multipliers at the manifold's full degree, laws in weak form (integrated by parts, so that the condition multipliers are the momenta of L at the boundary), and returns one type: a continuous field on the manifold. Its exactness is the stationarity residual of L evaluated on that field; no flag says exact or projected.

```fortran
type, abstract :: manifold_basis
 contains
   procedure(count_of) , deferred :: count            ! number of functions
   procedure(values_of), deferred :: values           ! values(t, r): every function's r-th rate at t
   procedure(field_of) , deferred :: field            ! field(c, manifold): the continuous field of coefficients c
end type manifold_basis
! implementations: Legendre polynomials (sketch's polynomial_basis); the library's
! spline_patch and isogeometric bases

! operation_lagrangian (type continuous_lagrangian)
procedure :: stationarity => lagrangian_stationarity   ! the operation of 1.2 on a basis
procedure :: minimize     => continuous_minimize   ! 1.7

function lagrangian_stationarity(this, basis) result(g)
  class(continuous_lagrangian), intent(in) :: this
  class(manifold_basis)       , intent(in) :: basis
  class(operation), allocatable            :: g
end function lagrangian_stationarity

! minimize: the one call of 1.7; the basis is the one the manifold of L supplies
```

The variation of L on any field (the sketch's `variation`) is the check of a solution: it is the stationarity residual of L against every function of a test basis.

### 1.5 Continuous leading part as the preconditioner of the discrete minimize

Inside the one minimize call of 1.7, the discrete minimizer is built from the facts of L: `discrete_minimizer(L_bar, newton(gmres(preconditioner=dense_direct()), preconditioner=linear_approximation(leading_derivative())))` where the leading part differs from the whole second partial, and the exact jacobian otherwise. One type is new in operation_newton:

```fortran
type, extends(derivative_construction) :: leading_derivative
 contains
   procedure :: formed_at_each_iterate => leading_formed    ! .true.
   procedure :: updated_by_each_step   => leading_updated   ! .false.
   procedure :: name                   => leading_name      ! 'leading'
end type leading_derivative
```

In `inner_stated` (operation_newton.f90, near line 1352), where the construction is a `leading_derivative`, the preconditioning rows come from `this % action % leading_jacobian(...)` and not from the jacobian of the first step. The preconditioner must keep the operator it was stated on: gmres called directly re-states its preconditioner on its own operator (open item 3).

### 1.5a DIRK stages

The stages of a DIRK step are always stated as unknowns of L, each with its multiplier. Keeping them or eliminating them within the step is the existing elimination axis inside the minimizer (how the choice is made is open item 1 of Section 6), with `no_elimination`, `linear_elimination` (Schur complement) or `nonlinear_elimination` (variable projection), types in operation_newton.f90 and the minimizer `elimination` in operation_elimination.f90. It is the same choice as for the rates q̇: no DIRK flag exists, and nothing branches on the scheme.

### 1.6 The ladder: the outer Krylov loop between continuous and discrete, one call

The whole two-level solve is the continuous `minimize` of 1.7 itself: `call L % minimize(field, on=omega_h)` on a continuous Lagrangian runs it, and there is no separate entry point. The `ladder` type below is internal to that call. Newton runs on the continuous L. Each linear step is a Krylov solve on the second partials of L in the manifold basis, preconditioned by the rung: restrict the residual, solve the discrete image with the leading part as its preconditioner (1.5), and prolong. The ladder has no tunable constant; two rules decide what a ratio or an increment would otherwise fix.

- Instants. The instants are the fewest Chebyshev–Lobatto points of the degree p at which the rung is an identity: prolongation after restriction returns every coefficient vector to round-off, |P(R c) − c| at the level of the arithmetic, which the type finds by stopping where adding points no longer lowers it. The type runs this test each time the degree changes. (At p = 24 the identity was 2.7e-12 at 24 instants, 1.3e-14 at 32 and about 1e-15 from 40.)
- Degree. After each converged solve, the stationarity residual of L is evaluated on the prolonged field and compared with the discretization-error estimate the library already has: `goal_error` (operation_lagrangian.f90), the local error of each step weighted by its influence on the objective through the multipliers, or `design_error` where the design is free. The degree is raised only where the residual exceeds the estimate, and the ladder stops where it is below. The size of the raise follows from the residual: the residual's coefficients in the basis decay at an observed ratio ρ between successive degrees, and the new degree is the least one at which the tail ρ^Δp times the residual falls below the estimate. With one basis over the horizon the raise is global; with a spline basis it is per patch.

```fortran
type :: ladder
   class(rung), allocatable :: rung
   type(newton)             :: outer          ! inner = gmres(preconditioner=rung_preconditioner(rung))
 contains
   procedure :: minimize => ladder_minimize
end type ladder

subroutine ladder_minimize(this, estimate, solution, converged)
  class(ladder), intent(inout) :: this
  real(dp)     , intent(in)    :: estimate(:)   ! coefficients
  real(dp)     , intent(out)   :: solution(:)
  logical      , intent(out)   :: converged
end subroutine ladder_minimize

! the rung as a preconditioner: x = P( K_h^{-1} ( P^T rhs ) )
type, extends(minimizer) :: rung_preconditioner
   class(rung), allocatable :: rung
 contains
   procedure :: solve => rung_solve
   procedure :: state => rung_state
end type rung_preconditioner
```

Already present: the rung (commit 911b612e; sketch_galerkin.f90 `basis_rung`), the continuous Krylov solve preconditioned by restrict, discrete solve and prolong (test_krylov.f90, commit 8e54dd53), and the instants at Chebyshev–Lobatto points (test_ratio.f90 with the argument `clustered`, commit 655ab7ee). The tests use a local LAPACK GMRES and a Newton loop of their own.

To build: the `ladder` and `rung_preconditioner` types above, private to operation_lagrangian, on the library's newton and gmres; a Chebyshev–Lobatto member of `instant_placement` (reach of the horizon) whose count is set by the rung's identity test; and the raising of the degree by the rule above, which is not built or tested anywhere yet.

Check: van der Pol (d), 6 Newton steps at every degree, and Krylov iterations per Newton step flat in p at the instants the identity test chooses (Section 4, step 4). The study measured only the ratios 4p, 8p and 16p: 16p gave 13 to 15 and 8p 16 to 19, flat, while 4p crept from 23 to 28. If the count at the chosen instants creeps in p, the agent reports it rather than adding a ratio.

### 1.7 One minimize, mirrored on both sides

The Lagrangian states facts; the minimizer is chosen from them; nothing in the call chooses it. A continuous and a discrete Lagrangian, a residual, and an assembly of several on one design take the same one call, and the two sides mirror: the continuous one returns a field on the manifold (function space), the discrete one a vector of values at the points (vector space). Each solution carries the states with their jets, every multiplier under its name, the design, and its outcome.

```fortran
call L     % minimize(field, on=omega_h) ! continuous_lagrangian: a continuous_field on the manifold,
                                        ! preconditioned by restriction(L, onto=omega_h); on= is required
call L_bar % minimize(values)           ! discrete_lagrangian, discrete_residual: a discrete_field
call L_bar % minimize(values, from=start)
A = assembly([L1, L2]);  call A % minimize(values_of_parts, from=starts)   ! several on one design

subroutine minimize(this, solution, from)        ! the same on each type
  class(<the Lagrangian's type>), intent(in)           :: this
  type(<its field type>)        , intent(out)          :: solution
  type(<its field type>)        , intent(in), optional :: from   ! a start, and a march to continue

type :: outcome                                  ! a component of continuous_field and discrete_field
   logical  :: converged    = .false.
   real(dp) :: stationarity = huge(1.0_dp)       ! the stationarity residual of L at the solution
   real(dp) :: estimate     = huge(1.0_dp)       ! the discretization-error estimate it was held to
end type outcome
```

Removed from the public call, each with what decides it now:

| Removed | Decided by |
|---|---|
| `by=` (the minimizer) | the facts of L: linearity (one factorisation, the chord), block forms (zero, dense, sparse, matrix-free) and size (direct or Krylov), the leading part (the preconditioner), and memory |
| `tolerance` inside `by=` | the discretization-error estimate (`goal_error`, `design_error` where the design is free): the algebra is solved below it, and to round-off where the estimate is below round-off |
| `design_iterations`, `design_tolerance` | the outcome: the design loop stops where its stationarity is below `design_error`, or where the merit no longer decreases at round-off, which the outcome reports as not converged |
| `checkpoint`, `snapshots` | memory: the number of stored instants is the largest that fits |
| `continued`, `start`, `start_of_space` | the state carried in `from=`: a solution passed as the start continues its march where it ended |
| `converged` | `solution % outcome % converged` |
| `predictor`, `predictor_minimizer`, `restrictions`, `prolongations` | facts of the problem, stated on L: `minimand` already holds `coarser`, `restrictions` and `prolongations` |
| `monitors`, `units`, `amplitudes` | facts of the problem, stated on L |
| `against`, `cuts`, `shares`, `quiet` (partition Lagrangian) | data of that problem, stated on it |
| `minimize_on_points`, `minimize_on_parts`, `minimize_together`, the generic `minimize_field` and `minimize_fields` | deleted: the one call, on a Lagrangian or an assembly |

Two removed choices cannot be decided from L or memory alone; they are listed in Section 6 for Komahan.

### 1.8 No discretize on a Lagrangian: restriction

A Lagrangian has no discretize method. The discrete Lagrangian is the restriction of the continuous L onto a discrete manifold, and that restriction is the same concept as the rung's: one generic `restriction` for a Lagrangian, a residual and a field, beside the library's existing restriction of a predictor's fields. Its mirror is `prolongation`. The front end states only manifolds: the discrete manifold carries the points, the mesh, the design's expansion, the chain of time schemes, the space approximation and the placement of the instants.

```fortran
! operation_manifold: the discrete manifold carries the scheme and the method
function manifold_discretize(this, time, space, design, scheme, method, placement) result(image)
  class(continuous_manifold)     , intent(in)           :: this
  type(points)                   , intent(in), optional :: time
  class(*)                       , intent(in), optional :: space       ! mesh(...)
  type(expansion)                , intent(in), optional :: design
  type(chain)                    , intent(in), optional :: scheme      ! today L % discretize(time=...)
  class(derivative_approximation), intent(in), optional :: method      ! today L % discretize(space=...)
  class(instant_placement)       , intent(in), optional :: placement   ! today L % discretize(placement=...)
  type(discrete_manifold)                               :: image
end function manifold_discretize

! one generic for every restriction (operation_field, extended in operation_lagrangian)
interface restriction
   module procedure restriction_of          ! existing: restriction(of=c, from=...), a predictor's field
   module procedure lagrangian_restricted   ! restriction(L, onto=omega_h)  -> discrete_lagrangian
   module procedure residual_restricted     ! restriction(R, onto=omega_h)  -> discrete_residual
   module procedure field_restricted        ! restriction(f, onto=omega_h)  -> discrete_field, by sampling
end interface restriction

interface prolongation
   module procedure prolongation_of         ! existing
   module procedure field_prolonged         ! prolongation(f_h, onto=omega) -> continuous_field, least squares
end interface prolongation
```

`lagrangian_discretize` and `residual_discretize` (operation_lagrangian.f90, near lines 771 and 1076) are renamed to `lagrangian_restricted` and `residual_restricted`, and read the chain, the method and the placement from the discrete manifold. `discretize` on a continuous field (today `rest % discretize(manifold_bar)`) becomes `field_restricted`. `discretize` on a manifold stays: making a mesh and placing points is a discretization of the manifold.

Schemes live only on the discrete manifold, and every object restricted onto it inherits them. The continuous minimize is therefore preconditioned by `restriction(L, onto=omega_h)` on the discrete manifold the front end states with `on=`, which is required: no scheme default exists. The rung's identity test of 1.6 checks that the instants of `omega_h` suffice for the degree, and the outcome reports where they do not.

Before and after, test/graph-scheme/taylor_green_study.f90 (lines 104, 143 to 158):

```fortran
! before
omega_h = omega % discretize(time=points(num_instants), space=mesh(trim(mesh_file)))
L_h     = L % discretize(omega_h, time=chain(schemes, from=from), space=finite_volume(order=order))
R_h     = residual % discretize(omega_h, time=chain(schemes, from=from), space=finite_volume(order=order))
estimate = exact % discretize(omega_h)

! after
omega_h = omega % discretize(time=points(num_instants), space=mesh(trim(mesh_file)), &
                             scheme=chain(schemes, from=from), method=finite_volume(order=order))
L_h     = restriction(L, onto=omega_h)
R_h     = restriction(residual, onto=omega_h)
estimate = restriction(exact, onto=omega_h)
```

The case of finite differences is the same with `method=finite_difference(order=order)`; the select on the method moves to the statement of `omega_h`.

Before and after, physics/van_der_pol/van_der_pol.f90 (lines 503 to 505 and 854):

```fortran
! before
manifold_bar = manifold % discretize(time=points(num_instants), design=expansion(order=order))
estimate     = rest % discretize(manifold_bar)
L_bar        = L % discretize(manifold_bar, time=chain([(dirk(2), k = 1, 3), (blended, k = 4, num_instants)], &
                              from=[(k, k = 1, num_instants)]))

! after
manifold_bar = manifold % discretize(time=points(num_instants), design=expansion(order=order), &
                  scheme=chain([(dirk(2), k = 1, 3), (blended, k = 4, num_instants)], from=[(k, k = 1, num_instants)]))
estimate     = restriction(rest, onto=manifold_bar)
L_bar        = restriction(L, onto=manifold_bar)
```

van_der_pol.f90 restricts L onto the same `manifold_bar` with several chains (lines 854, 886 and 907); after the change, it states one discrete manifold per chain.

## 2. What survives and what is deleted

### 2.1 Survives, and where it goes

| From the sketch | Goes to |
|---|---|
| `rule_of` (exact rule per term) | deleted: `manifold % integrate` already decides it; the inner product calls it |
| `leading()` (leading part per law and measure) | `leading_jacobian` override of 1.2 |
| `variation`, weak form, momenta at the boundary | `lagrangian_stationarity` of 1.4, built on the library's `field % stationarity` (operation_field.f90, line 279) and `boundary_terms` (operation_expression.f90, near line 2440), which already give the Euler–Lagrange density and the momenta at each end; the sketch's own derivation is deleted |
| `polynomial_basis` | an implementation of `manifold_basis`, beside spline_patch and isogeometric |
| `basis_rung`, `restricted`, `prolonged`, `identity` | `rung` of 1.3 |
| continuous Krylov of test_krylov and test_ratio | `ladder` and `rung_preconditioner` of 1.6 |
| tests (closed form, basis, rung, families, library vdP) | ported to the library's API under test/ |

### 2.2 Deleted from the sketch

- `sketch_discrete.f90` entirely: `scheme_lagrangian`, `scheme_row`, `placed`, `block_minimizer`, `counted_direct`, `solved`. The library's discretize, families and solvers replace it.
- `sketch_spectral.f90` entirely (a rejected design).
- `sketch_continuous.f90`: kept only as the fixture of the closed-form test, or deleted once that test is written on the library's API.
- In `lagrangian_contract.f90`: the expression machinery of the abstract `lagrangian` (`declare`, `add`, `assemble`, `partial`, `second_partial`, `vanishes`, `constant_in_unknowns`), which the library's expressions and pairings already provide; the sketch's `quadrature_rule` (the library's in operation_reference_element is the one); the `minimizer`, `continuous_minimizer` and `discrete_minimizer` types with their Newton loop and halving (`newton_step`); the flags `FORM_*`, `SOLVE_*` and `PRECONDITION_*`; the sketch's `discrete_lagrangian` (points, grouping, `scheme_family`, rule, `forms`, `block_entries`, `preconditioner_entries`, `extent`, `nonzeros`).
- In `sketch_galerkin.f90`: `galerkin_minimizer` (dgesv) and `basis_lagrangian`'s own term loops (`laid_out`, `system_coefficients`), which read the sketch's terms and are rewritten on the library's expressions in 1.4.
- The local GMRES copies in test_ratio.f90 and test_krylov.f90.

### 2.3 Duplicates in the library

- `integral` (operation_field.f90, line 833) and `integrated_pairing` (operation_pairing.f90, line 141) as integrations of their own: both become callers of `inner_product`, with their signatures unchanged.
- The deferred `adjoint_begun`, `adjoint_right_side`, `adjoint_received`, `adjoint_placed` and `adjoint_solution` of `minimand` (operation_minimization.f90, lines 179 to 246): a special path for the multiplier block. After `unify-stationarity.patch`, delete whatever of this path remains and solve the multipliers through the same stationarity as the states and the design.
- `joined_zero_at_design` (operation_design_stationarity.f90) and `scheduled_march` and `scheduled_sweeps` (operation_discrete_minimand.f90), which on master drop the term (dt/ds)ᵀπ of the design gradient: the single-manifold path (`design_multipliers_of`, operation_discrete_minimand.f90) is correct, so the assembly must call it rather than keep its own read-out. Check first whether `unify-stationarity.patch` already removed these.

## 3. The gfortran fix in operation_design_stationarity

gfortran 14 does not resolve the function call inside the selector of an `associate`, so the library did not build with it. The fix reads the slot first. It is the only change to `src/` in the series, and it is harmless under gfortran 15.

```fortran
  ! merit_measured
    class(design_merit), intent(in)  :: this
    real(dp)           , intent(in)  :: x(:)
    real(dp)           , intent(out) :: f, h
    integer :: slot

    ! the slot read first: gfortran 14 does not resolve the function
    ! inside the selector of an associate
    slot = this % slot_at(x)
    associate (at => this % record % evaluation(slot))

  ! merit_foretold
    class(design_merit), intent(in) :: this
    real(dp)           , intent(in) :: x(:), p(:)
    integer :: slot

    slot = this % slot_at(x)
    associate (at => this % record % evaluation(slot))
```

Each replaces `associate (at => this % record % evaluation(this % slot_at(x)))`. gfortran 14 builds the library with it but crashes at run time inside the default initialization of `discrete_lagrangian` and inside `discretize`, as does physics/van_der_pol; gfortran 15 is therefore required for every run below.

## 4. Ordered steps, each with its check

1. Before applying anything, build master with gfortran 15 and record the output of every front-end program and test suite listed in Section 5: this is the baseline. Then build with both series applied. Check: the library builds; the existing suites give their numbers from the unify-stationarity report (execution suite 1 failure against 12 on master; other suites as master; demos 5 of 5); `verify.sh` passes for the physics programs.
2. Build contract/ against the library and run test_contract and test_basis. Check: the closed form reproduces `contract/test_output.txt` (continuous about 1e-15, discrete 2e-14, order 1); test_basis reproduces `test_basis_output.txt` (basis containing the solution: field 4e-15, variation 3.9e-13; by-parts against undone 2e-14; van der Pol ν = 1.48375238552171 with variation 1.6e-8 at p = 24).
3. Run test_library_vdp (van der Pol (d) through `discretize` and `newton`). Check, against ν* = 1.48375238552171, n from 50 to 400 doubling: bdf(1) error 2.92e-2 to 3.31e-3, order 1; bdf(2) 1.32e-3 to 2.08e-5, order 2.00; adams(2) 1.04e-4 to 1.02e-6, order 2.4 falling to 2.08; bdf(3) with `START_BY_DIRK`, order 3 expected (the sketch's own start gave order 2); dirk(2) single; the chain `chain([dirk(2), bdf(2), adams(2)], from=[1, 3, 8])`, order 2 expected. Then the same problem with the placement's reach at the step and at the horizon: the same ν to the solver's tolerance. Then dirk(2) with its stages kept (`no_elimination`) and eliminated (`linear_elimination`, then `nonlinear_elimination`): the same ν to the solver's tolerance.
4. Build 1.1 to 1.7 in the library, delete the duplicates of Section 2, and rerun steps 1 to 3. Then run the continuous minimize, which is the ladder, on van der Pol (d). Check against `test_ratio_clustered_output.txt`: 6 Newton steps everywhere; Krylov iterations per Newton step at Chebyshev–Lobatto instants:

   | p | 4p | 8p | 16p | none |
   |---|---|---|---|---|
   | 12 | 23 | 16 | 13 | 27 |
   | 16 | 23 | 17 | 14 | 35 |
   | 20 | 24 | 18 | 14 | 43 |
   | 24 | 25 | 18 | 14 | 51 |
   | 32 | 27 | 19 | 15 | 67 |
   | 40 | 28 | 19 | – | 83 |

   The stationarity residual of L is 1.6e-7 at p = 24 and 8e-10 at p = 32. The rung's identity is 2.7e-12 at 24 instants, 1.3e-14 at 32 and about 1e-15 from 40. The ν error falls from 2.9e-2 (bdf(1), n = 50) to the Galerkin value as p grows.
5. Rewrite every call site of `contract/CALL_SITES.md`: minimize to the one call, moving the facts the removed arguments carried onto the Lagrangians, and discretize on a Lagrangian, residual or field to restriction, moving the chain, method and placement onto the discrete manifold. Check: each front end builds, and the check of Section 5 holds.
6. Build contract/van_der_pol_locked.f90 against the library. Check: the numbers of Section 5a.
7. Run Taylor–Green (test/graph-scheme/taylor_green_study.f90) with `space=finite_difference(order)` and `space=finite_volume(order)` through the contract. Check: the numbers of the study on master, unchanged to round-off, with the integration rule supplied by each space discretization.

## 5. Front-end programs

Front ends change in two places: every minimize call (1.7), 170 sites in 53 files, and every discretize on a Lagrangian, a residual or a field, which becomes restriction (1.8), 191 sites in 51 files; the manifolds those restrict onto gain the chain, the method and the placement. Every site is listed with its line, the call before and the call after in `contract/CALL_SITES.md`. Every other front-end call keeps its signature, and the rest of what is new (`inner_product`, `manifold_basis`, `leading_derivative`, `rung`) is internal or additive. The patch series itself changes no front end; the second series changes only application/module_graph_time_integrator.f90 and the execution propositions under test/graph-execution.

| Programs | Other calls they make | Change besides minimize and restriction |
|---|---|---|
| physics/van_der_pol (van_der_pol, _schemes, _studies, _placement, _stiff, _cost, _pendulum, coupled_, stochastic_) | `unknown`, `multiplier`, `parameter`, `integral(f, over=, from=, to=)`, `lambda*r`, `discrete_minimizer(..., newton(...))`, `% minimize`, `eliminating=` | none |
| physics/van_der_pol_neural | the same, with `minimize_together` and `field % stationarity` | none |
| physics/forced_oscillator, mass_on_circle, pais_uhlenbeck, stem, constraint_tiers | the same set | none |
| physics/beam, cantilever | the same set, with `minimize_together` | none |
| physics/body/material_body | `material % integrate(of, along=, over=)`, `field % stationarity`, `integral` | none; `integrate` stays the exact integration the inner product calls |
| physics/airfoil, flight-dynamics, rotorcraft-dynamics | the same set, with assemblies of several manifolds | source none; see the expected numeric change below |
| physics/satellite-dynamics | the same set, with `predictor=`, `predictor_minimizer=` and `restriction(of=, from=)` | none; the library's `restriction` and `prolongation` types stay as they are |
| physics/taylor_green, test/graph-scheme/taylor_green_study | `omega % discretize(...)` with the chain and the space method moving onto it, `integral(..., over=omega % space())` | none |
| physics/image_ranks | `% discretize`, `% minimize`, `minimize_together` | none |
| test/finite-element (second_, fourth_, sixth_order, flow_elements) | `% discretize` with FEM spaces, `integral`, `% minimize` | none |
| test/graph-scheme (march_estimates, pairing_and_stationarity, bdf_blend, van_der_pol_*, heat_conduction_study, euler_bernoulli_beam_grid) | the same set; march_estimates with `preconditioner=` and `predictor=`; pairing_and_stationarity with `pointwise_pairing` | none |
| test/graph-minimization, graph-partition, graph-network | `newton(...)`, `eliminating=`, `unknown` | none |

No front end extends `minimand`, `discretization` or `discrete_minimand`, and none calls `adjoint_begun`, `adjoint_right_side`, `adjoint_received`, `adjoint_placed`, `adjoint_solution`, `joined_zero_at_design`, `scheduled_march` or `scheduled_sweeps`, so the deletions of Section 2.3 are internal. The word adjoint in the front ends names local variables and checks, not library calls. No new public name clashes with a name declared in a front end.

One numeric change is expected, and only one. Where several manifolds are assembled, a design is free and the instants move with the design, master drops the term (dt/ds)ᵀπ of the design gradient; with the assembly calling `design_multipliers_of`, those gradients change because they were wrong. Every other number stays the same to round-off.

Check (the last step, after step 7): every front end builds with no change to its source but the call sites of `contract/CALL_SITES.md`, and its output matches the baseline of step 1 to round-off. Any difference is listed with its program, and is accepted only where it is the term (dt/ds)ᵀπ above, confirmed against a finite-difference gradient.

## 5a. Van der Pol in the locked interfaces

`contract/van_der_pol_locked.f90` restates problems (a)-(d) of physics/van_der_pol/van_der_pol.f90 in these interfaces, with the program's statement, chain, comment style and print-out. Nothing in it asks for an adjoint, a tangent or an optimizer: what is stated on L and on the manifold decides what the one minimize returns.

| Question | What is stated | The call |
|---|---|---|
| (a) forward | L = λω·rω + λic·ric + λs·rs, no J | `call L_bar % minimize(solution, from=estimate)`; the multipliers return zero |
| (b) adjoint | add J to L | the same call; the multipliers return the sensitivities of J (λic = −(∂J/∂u0, ∂J/∂u̇0), λs = −∂J/∂ν) |
| (c) tangent | `design=expansion(order=order)` on the discrete manifold | the same solve as (b); every field carries its derivatives along ν |
| (d) optimization | remove λs·rs | the same call finds ν where ∂J/∂ν = 0; `call L % minimize(field, on=manifold_bar)` does the same in the function space |

Before and after, the calls that change:

| Before (van_der_pol.f90) | After (van_der_pol_locked.f90) |
|---|---|
| `manifold_bar = manifold % discretize(time=points(n), design=expansion(order=order))` | the same, with `scheme=chain(...)` of the program's chain |
| `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` |
| `L_bar = discrete_image(L)`, which called `L % discretize(manifold_bar, time=chain(...), placement=...)` | `L_bar = restriction(L, onto=manifold_bar)`; the function `discrete_image` is deleted |
| `M_bar = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=newton_tolerance))`, with a select on the elimination | deleted |
| `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` |
| `eta = L_bar % disagreement(solution, by=M_bar)`; `sum(eta)` | `solution % outcome % estimate`; where the contributions per instant are needed, as in (e), `L_bar % disagreement(solution)` |
| `print tree(M_bar)` | deleted, since no minimizer is stated |
| none | `solution % outcome % converged` printed in (a) and (d) |

Numbers to reproduce, at the defaults (11 instants, u0 = 2, u̇0 = 0, order 1), recorded in the header of van_der_pol.f90; they could not be run here, since the interfaces are not yet built and the run needs gfortran 15:

- (a) max |λω| = 0, u(T) = 0.28956442931103255.
- (b) J = 3.1359469045650852 (3.135946904565068 in the program's note on the elimination, within the Newton tolerance); λic = (−1.3713603200629496, −0.10396244132847343).
- (c) at 21 instants and order three (`21 2 0 3`): ∂u(T)/∂ν = 1.2504570, ∂J/∂ν = −0.6567586, ∂²J/∂ν² = 1.548994, ∂³J/∂ν³ = 1.0204; the state less the multipliers 2.2e-16, 2.2e-16, 2.2e-15.
- (d) ν = 1.5272289792, J = 2.9652827, with |∂J/∂ν| falling 7.09e-1, 3.89e-2, 1.86e-3, 5.13e-6, 3.92e-11; the continuous minimize, ν = 1.48375238552171 (degree 24 in the sketch), against 1.4837523856 from the order-three chain at 2561 instants.

All four questions are stated without a new argument. Three things of the old program have no place yet:

1. The eighth command-line value, the elimination of the tying rows (tying, none, linear, nonlinear), awaits open item 1. The old program shows that the four members give the same J, so the choice is one of cost.
2. The sixth, Newton's tolerance, is decided by the estimate and is dropped.
3. Reading the design from a continuous solution needs `value()` on a field of the design factor, a number; `fields([...])` mirrors the discrete read-out.

Problems (e)-(l) follow the same patterns: (e)-(h) state their placement on the discrete manifold (`placement=equidistribution(...)`), (i) states the blend's chain on its own discrete manifold, and (j)-(k) state the trim law on L and the assembly with `assembly([...])`.

## 6. Decided, and what stays open

Decided:

1. DIRK stages: always unknowns of L, kept or eliminated by the elimination axis (1.5a).
2. Degree raise and instants per degree: the two rules of 1.6, with no tunable constant.
3. Schemes: only on the discrete manifold, inherited by every object restricted onto it; `on=` is required on the continuous minimize, with no scheme default.
4. The preconditioner of gmres: stated once, by newton's `inner_stated`, on the leading rows; gmres re-states it on its own operator only where no operator was stated, so the leading part is never replaced by the exact jacobian.
5. Dense systems: `dense_direct` takes the leading entries as a dense matrix, factorised once per version with LAPACK, and the stencil of n² entries is not built; the stencil stays the path of sparse systems.
6. The rung's identity: prolongation after restriction on the coefficients, |P(R c) − c|. Restriction after prolongation on the instants is a projection, which equals the identity only for fields in the basis span, so it is no test of the maps.
7. One restriction: the rung's field maps, the restriction of a Lagrangian or residual and the library's restriction of a predictor's fields are specifics of one generic `restriction`, with `prolongation` as its mirror (1.8).
8. Iteration counts: the count the library's gmres reports is the reference; the tables of Section 4 were matched to it after the sketch's offset of one was removed.

Open, for Komahan to decide:

1. Elimination of unknowns (no_elimination, linear_elimination, nonlinear_elimination). The answer is the same either way, so the choice is one of cost, which the block structure could decide; he wants to keep DIRK stages in some runs and eliminate them in others, so this choice may need a statement on L. Three call sites set it today (van_der_pol.f90, graph-minimization, graph-partition).
2. Studies that compare members of the minimizer on purpose: `design_convexity`, `design_trust`, `design_splits` (van_der_pol_neural.f90, graph-network), `block_triangular`, `equilibrated` (cantilever, stem, airfoil, rotorcraft, beam, graph-dense-direct, graph-partition), `restart` (beam, rotorcraft, taylor_green, march_estimates and five tests). The proposal: one member chosen by the facts, and a study that compares members builds the minimizer through the library's internal interface, outside the public call.
3. Analytic integration where the expression closes but is not a polynomial, for example an exponential. `manifold % integrate` is exact for polynomials and piecewise polynomials and refuses any other integrand; the inner product then falls to the support's rule.
4. The paper's flowchart and the words restriction and prolongation, outside this hand-off.
