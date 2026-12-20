!=====================================================================!
! Module that states Newton's iteration: a minimizer like every other.
!
! One family, one protocol: state a statement, drive its residual to
! zero. The linear members reach the solution in the statement's own
! space; newton reaches it by linearising at the current iterate,
!
!      J(q) dq = rhs - action(q)          q <- q + dq
!
! and it is not a different kind of object for that: it extends the
! same base, implements the same operation interface, and implements
! the same solve(rhs, x, achieved). A network's training loop would
! join the family the same way, as another concrete type of the one
! interface.
!
! Newton contains no derivative mathematics. The jacobian is a level-1
! member, the linearisation operator, and newton only controls the
! iteration: freeze the linearisation at the current iterate, pass the
! linear system to the inner minimizer, step.
!
!      q --> F(q) = action(q) - rhs --> freeze J(q) --> inner solve
!      ^                                                 J dq = -F
!      |                                                     |
!      +---- q + factor dq <---- halve factor until the -----+
!                                residual decreases (Armijo)
!
! The linearisation is determined by the statement's type: a
! differentiable statement linearises itself exactly, any other is
! differenced. That is the contract the family declares, implemented
! by one dispatch, and the iteration control below it never changes.
!
! The Halley-Chebyshev family. A statement that reports max_degree
! above one can return more than its jacobian, and
! higher_order_jacobian_product is the order a run requests. Above the
! plain Newton step delta_1, solving J delta_1 = -R, each further order
! s = 2, ..., p adds
!
!      J delta_s  =  - B^(s) / s! ,
!
! B^(s) the s-th total derivative of R composed with the path whose
! k-th derivative is k! delta_k for k < s: the chain rule's own
! composition, assembled by operation_chain_rule, with delta_s left
! unoccupied, so the one term that would need it is not assembled. That
! missing term is exactly the J delta_s being solved for. The step
! taken is delta_1 + delta_2 + ... + delta_p.
!
!      J delta_1  =  -R              +-----------------------------+
!      J delta_2  =  -B^(2) / 2!     |  one jacobian, frozen, and  |
!         ...                        |  where the inner minimizer  |
!      J delta_p  =  -B^(p) / p!     |  factors, factored once     |
!                                    +-----------------------------+
!
! p = 1 is Newton unchanged; p = 2 is Halley's method, cubically
! convergent; each further p adds one more derivative of R and one
! more solve against the same jacobian. The higher orders are
! additional right hand sides against one linear system, not a second
! one.
!
! The expansion is asymptotic: it is valid only where delta_1 is
! already an accurate local model of the root, and far from there a
! higher-order term can be larger than the one before it rather than
! smaller, which is the expansion leaving the regime it describes
! rather than refining within it. Each delta_s is retained only while
! its norm is no larger than that of delta_(s-1); the first that is not
! ends the correction there, so the step taken is never longer than
! the Newton step this extends, and the check is on the correction's
! own decrease, not a magnitude chosen from outside it.
!
! When the iteration diverges. A statement need not have a solution
! near the initial iterate, and one that does not moves the iterate
! away from any root rather than toward one. Left to run, that reaches
! a jacobian the inner minimizer cannot factor, and a direct one stops
! the program there, so a caller loses the whole run to one statement
! that has no solution.
!
! So a residual that grows far past the residual of the initial
! iterate, or that is not a number, is classified by the family's
! termination test as a diverging statement, and the iteration returns
! with that residual rather than continuing. The caller then receives
! what it would have received from any other failure to converge,
! which is a residual above tolerance, and may report so and continue.
!
! The factor is large by design. Newton's first steps on a difficult
! statement often increase the residual before it decreases, and this
! is not a line search; it is only the difference between reporting a
! failure and stopping the program.
!
! The chord method. With chord, the jacobian formed at the first step,
! and under a direct inner minimizer its factorisation, serves the
! steps after it, J_0 dq = -F(q), each a residual and a substitution
! where Newton forms and factorises the jacobian of every iterate. The
! rate is linear, ||I - J_0^-1 J(q)||, where Newton's is quadratic. A
! step the line search shortens is one along which J_0 no longer gives
! a decrease of the residual, and the jacobian of the step after it is
! formed again:
!
!      step          1      2      3      4      5
!      jacobian      J_0    J_0    J_0    J_3    J_3
!      factor        1      1      1/2    1      1
!                                   |      ^
!                                   +------+  shortened, so formed again
!
! The Halley correction is of the jacobian at the iterate, and is not
! taken with it.
!
! The tolerance is balanced, neither relative nor absolute: measured
! against the residual the iteration began at and the scale of the
! terms the residual sums together,
!
!      |F| <= tol (|F_0| + || |J| |x| + |rhs| ||)
!
! A start far from the solution is reduced by the tolerance; a start
! near it, the solution at the instant before in a march or a coarse
! tier's prolonged, is resolved to the tolerance's digits of its own
! terms, rather than reduced from a residual already small. The scale
! is of the jacobian the step solved against, explicit and of one
! component at each unknown, and zero otherwise, where the tolerance
! is relative.
!
! At the rounding of the residual. A relative tolerance alone, or a
! tolerance below the digits of the terms, lies below the rounding of
! the residual's own evaluation where the iterate begins near the
! solution, and no step reaches it.
!
!      |F|
!       | *
!       |    *  *  *  *  *      the rounding of F's evaluation
!       |
!       |- - - - - - - - - -    tolerance x |F_0|: no step reaches it
!       +--------------------- step
!
! There no halving of the step decreases the residual, and the full
! step is below half the digits of the iterate: the iterate is the
! solution to the rounding, and the iteration ends converged at it.
!
! The step's length does not mark that rounding where the jacobian is
! ill conditioned: the rounding of F, of the order epsilon times the
! magnitude of its terms, solved through J^-1, gives steps of the order
! kappa epsilon |x|, above half the digits of the iterate where kappa
! exceeds 1 / sqrt(epsilon). On the C2 triangles of the order four at
! 8 cells a side, one block took 59 steps at |F| = 65 and did not end,
! its full steps near 1e-3. The residual marks it instead: each row of
! F sums terms whose magnitudes sum to (|J| |x| + |rhs|)_i, and a
! residual below epsilon times the norm of those magnitudes is of the
! size of the rounding of its own terms; there the floor was 0.005 of
! that level at 4 cells a side and 0.05 at 8. Where no halving of the
! step decreases the residual, a residual within that level marks the
! rounding as a full step below half the digits does, the jacobian
! explicit and of one component at each unknown:
!
!      |F|
!       | *
!       |    *
!       |- - - - - - - - - -    epsilon || |J| |x| + |rhs| ||
!       |       *  *  o         the rounding of F's evaluation; at o
!       |                       no halving decreases |F|: ends there
!       |- - - - - - - - - -    tolerance x |F_0|: no step reaches it
!       +--------------------- step
!
! A residual within the level that a step still decreases is not yet
! at the rounding, which lies below the level, and the iteration goes
! on to the digits its steps still gain. An iteration that ended
! before ends at the same step; one that a step longer than half the
! digits did not end ends at the first step no halving decreases.
!
! An inner minimizer that iterates ends at its limit of cycles, or
! where its residual has flattened, with a step that is only near the
! step of the linear system. Along it the residual need not decrease,
! and the iteration then ends at no root. Where the jacobian is a
! matrix and the solve is on one image, that step is solved again by a
! direct inner minimizer, and so is each later step of the block: the
! inner minimizer becomes dense_direct(equilibrated, block_triangular).
! It factorises the jacobian from the stencil's entries, permuted to
! its block triangular form: each diagonal block is factorised dense,
! the entries below the blocks are stored by rows, and no array of the
! order of the system squared is formed (util_factorisation). The
! storage is the sum of the squares of the blocks' orders, so that a
! block coupling every unknown of a stage stores that stage's order
! squared. The minimizer of each block is a copy of the one stated, so
! that the next block starts again from the iterative minimizer. The
! program prints once in a run that a step was solved again, with the
! iterative minimizer's name, its cycles and the reduction of its
! residual. At verbosity one the row of each step names the jacobian
! of its solve, dense after the change; where the rows are cut over
! the images, the parts' direct solve, substructured (direct_over).
! Where the jacobian is a matrix-vector product alone, the step is the
! iteration's, and the program prints so once.
!
!      the inner minimizer    a matrix                  a product alone
!      converged              the step                  the step
!      at its limit           solved again directly,    the step, printed
!                             and the block's later
!                             steps directly, printed
!      flattened              the same                  the step, printed
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_newton

  use iso_fortran_env        , only : int64
  use util_precision         , only : dp, half_digits
  use operation_minimizer    , only : minimizer, restrict, solve_result, SOLVE_INNER_FAILED, SOLVE_CONVERGED
  use operation_minimizer    , only : coarse_space
  use operation_minimizer    , only : SOLVE_EXHAUSTED, SOLVE_STAGNATED, balanced, relative, absolute
  use operation_gmres        , only : gmres
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use operation_stencil      , only : stencil
  use relation_correspondence, only : many_to_one
  use util_tally             , only : newton_solves, primal_loops, tally
  use util_verbosity         , only : verbosity
  use operation_dense_direct , only : dense_direct
  use operation_elimination  , only : elimination
  use util_factorisation     , only : dense_factorisation
  use operation_substructured, only : substructured, direct_over
  use field_stored           , only : stored_field, typed_field_domain
  use field_calculus         , only : field
  use operation_linearization, only : linearization, jacobian_of
  use operation_chain_rule   , only : total_derivative, derivative_of, argument_path

  implicit none

  private

  public :: newton
  public :: approximation, linear_approximation, quadratic_approximation
  public :: operator_form, dense_form, sparse_form, matrix_free_form
  public :: step_control, line_search, trust_region, pseudo_time, step_merit
  public :: derivative_construction, exact_derivative, frozen_derivative, secant_derivative, leading_derivative
  public :: unknown_elimination, no_elimination, linear_elimination, nonlinear_elimination

  ! The jacobians the chord method forms, numbered from one: a direct
  ! inner minimizer retains a factorisation for the jacobian of its own
  ! number alone, and factorises one of number zero at every solve
  integer, save :: jacobians_formed = 0

  ! Whether the program has printed that an iterative inner minimizer
  ! ended short of its tolerance
  logical, save :: short_printed = .false.

  !-------------------------------------------------------------------!
  ! Type that models the construction of the derivative of F that the
  ! local model reads: how A follows the iterate
  !
  !                formed at each   updated by
  !                iterate          each step
  !      exact     yes              no          A = F'(z_k)
  !      frozen    no               no          A formed once, solved
  !                                             against at the iterates
  !                                             after it
  !      secant    no               yes         A updated from the step
  !                                             and the change of F along
  !                                             it, by Broyden's update
  !      leading   yes              no          A the leading part of
  !                                             F'(z_k), the partials of
  !                                             highest order, which a
  !                                             preconditioner reads
  !-------------------------------------------------------------------!

  type, abstract :: derivative_construction
   contains
     procedure(construction_follows), deferred :: formed_at_each_iterate
     procedure(construction_follows), deferred :: updated_by_each_step
     procedure(construction_name)   , deferred :: name
  end type derivative_construction

  abstract interface
     pure logical function construction_follows(this) result(follows)
       import :: derivative_construction
       class(derivative_construction), intent(in) :: this
     end function construction_follows
     pure function construction_name(this) result(name)
       import :: derivative_construction
       class(derivative_construction), intent(in) :: this
       character(len=:), allocatable              :: name
     end function construction_name
  end interface

  type, extends(derivative_construction) :: exact_derivative
   contains
     procedure :: formed_at_each_iterate => exact_formed
     procedure :: updated_by_each_step   => exact_updated
     procedure :: name                   => exact_name
  end type exact_derivative

  type, extends(derivative_construction) :: frozen_derivative
   contains
     procedure :: formed_at_each_iterate => frozen_formed
     procedure :: updated_by_each_step   => frozen_updated
     procedure :: name                   => frozen_name
  end type frozen_derivative

  type, extends(derivative_construction) :: secant_derivative
   contains
     procedure :: formed_at_each_iterate => secant_formed
     procedure :: updated_by_each_step   => secant_updated_by_step
     procedure :: name                   => secant_name
  end type secant_derivative

  type, extends(derivative_construction) :: leading_derivative
   contains
     procedure :: formed_at_each_iterate => leading_formed
     procedure :: updated_by_each_step   => leading_updated
     procedure :: name                   => leading_name
  end type leading_derivative

  !-------------------------------------------------------------------!
  ! Type that models the approximation: the local model of F about the
  ! iterate z that each step solves, and the construction of the first
  ! derivative of F, the jacobian A, exact where none is stated; the
  ! derivatives above it are formed at the iterate
  !
  !      linear      F + A p                     Newton's
  !      quadratic   F + A p + F''[p, p] / 2     Halley's: a second
  !                                              solve against the
  !                                              same A, F''[p, p] the
  !                                              directional product
  !-------------------------------------------------------------------!

  type, abstract :: approximation
     class(derivative_construction), allocatable :: construction
   contains
     procedure(approximation_order), deferred :: order
     procedure :: formed_at_each_iterate => approximation_formed
     procedure :: updated_by_each_step   => approximation_updated
  end type approximation

  abstract interface
     pure integer function approximation_order(this) result(order)
       import :: approximation
       class(approximation), intent(in) :: this
     end function approximation_order
  end interface

  !-------------------------------------------------------------------!
  ! Type that models the linear approximation, Newton's
  !-------------------------------------------------------------------!

  type, extends(approximation) :: linear_approximation
   contains
     procedure :: order => linear_order
  end type linear_approximation

  interface linear_approximation
     module procedure linear_by
  end interface linear_approximation

  !-------------------------------------------------------------------!
  ! Type that models the quadratic approximation and the orders of the
  ! Halley-Chebyshev family above it: degree two is Halley's, and each
  ! degree more is one more derivative of F along the path, solved
  ! against the same A
  !-------------------------------------------------------------------!

  type, extends(approximation) :: quadratic_approximation
     integer :: degree = 2
   contains
     procedure :: order => quadratic_order
  end type quadratic_approximation

  interface quadratic_approximation
     module procedure quadratic_by
  end interface quadratic_approximation

  !-------------------------------------------------------------------!
  ! Type that models the operator form: how A is passed to the inner
  ! minimizer of each step
  !
  !      dense          A's entries, which a direct inner minimizer
  !                     compiles to a full matrix
  !      sparse         A's entries, as a stencil
  !      matrix-free    the linearization, a product A v with no
  !                     matrix, on which the inner minimizer iterates
  !-------------------------------------------------------------------!

  type, abstract :: operator_form
   contains
     procedure(form_entries), deferred :: entries
     procedure(form_name)   , deferred :: name
  end type operator_form

  abstract interface
     pure logical function form_entries(this) result(by_entries)
       import :: operator_form
       class(operator_form), intent(in) :: this
     end function form_entries
     pure function form_name(this) result(name)
       import :: operator_form
       class(operator_form), intent(in) :: this
       character(len=:), allocatable    :: name
     end function form_name
  end interface

  type, extends(operator_form) :: dense_form
   contains
     procedure :: entries => dense_entries
     procedure :: name    => dense_name
  end type dense_form

  type, extends(operator_form) :: sparse_form
   contains
     procedure :: entries => sparse_entries
     procedure :: name    => sparse_name
  end type sparse_form

  type, extends(operator_form) :: matrix_free_form
   contains
     procedure :: entries => matrix_free_entries
     procedure :: name    => matrix_free_name
  end type matrix_free_form

  !-------------------------------------------------------------------!
  ! Type that models the control of the step. Each step solves
  !
  !      (A + mu M - delta P) p = -F,      z <- z + alpha p,
  !
  ! the stationarity in p and in the multipliers' step of the Newton
  ! Lagrangian
  !
  !      L_N = m(p) + (mu/2) (p' M p - r^2) - (delta/2) |dlambda|^2,
  !
  ! m the approximation's model, M the metric of the step's length,
  ! P the projection on the rows of multipliers and dlambda their
  ! step. The control states four numbers:
  !
  !      shift mu         the multiplier of the step's length
  !      regularization   delta, on the multipliers' rows
  !      forcing eta      |A p + F| <= eta |F|, the inner minimizer's
  !                       stopping test; zero, the inner's own
  !      length alpha     the fraction of p taken
  !
  ! and each member chooses mu and alpha its own way:
  !
  !      line search    mu stated, alpha halved until |F| decreases,
  !                     or until a merit's filter accepts the trial
  !      trust region   mu the multiplier of p'Mp <= r^2, alpha one;
  !                     r narrowed after a step whose decrease of
  !                     |F|^2 the model did not foretell, widened after
  !                     one it did
  !      pseudo-time    mu = 1/tau, alpha one, tau widened as |F|
  !                     falls (switched evolution relaxation), M the
  !                     mass
  !
  ! With convex, mu is at least the least shift that makes A + mu M
  ! positive definite on M's rows: the step of a minimization, which
  ! descends, rather than of a root. No penalty and no barrier enters
  ! the step: an inequality is a row of F, and a tolerance is a
  ! stopping test, never a row.
  !-------------------------------------------------------------------!

  type, abstract :: step_control
     real(dp) :: shift          = 0.0_dp
     real(dp) :: regularization = 0.0_dp
     real(dp) :: forcing        = 0.0_dp
     logical  :: convex         = .false.
   contains
     procedure(control_name), deferred :: name
  end type step_control

  abstract interface
     pure function control_name(this) result(name)
       import :: step_control
       class(step_control), intent(in) :: this
       character(len=:), allocatable   :: name
     end function control_name
  end interface

  !-------------------------------------------------------------------!
  ! Type that models the measures by which a line search accepts a step
  ! where its statement is the stationarity of an objective f under
  ! laws: f and the violation h of the laws at a point the statement was
  ! last applied at, and the fall of f that the linear model foretells
  ! along a step, -grad f . p. A filter of the pairs (h, f) accepts the
  ! trial, and no penalty weighs one against the other (Fletcher and
  ! Leyffer; the line search of Wachter and Biegler): the trial lowers
  ! h or f against the iterate and against every pair the filter has
  ! taken, and where the violation is slight and the model foretells a
  ! fall of f that it does not outweigh, f falls by a part of the fall
  ! foretold, Armijo's condition, and the filter takes no pair.
  !
  ! A merit may state laws of its own that depend on the iterate, as
  ! those of a null space do (operation_split_law). It states them again
  ! at each iterate accepted (restated), which changes F there and may
  ! move x where f does not change. A step under laws it can still ease
  ! (by_fall) is taken whole where f falls by it, and otherwise
  ! withdrawn, the laws eased (eased) and the step solved again. The
  ! merits that state none change nothing.
  !-------------------------------------------------------------------!

  type, abstract :: step_merit
   contains
     procedure(merit_measured), deferred :: measured
     procedure(merit_foretold), deferred :: foretold
     procedure :: restated => merit_unchanged
     procedure :: eased    => merit_not_eased
     procedure :: by_fall  => merit_by_filter
  end type step_merit

  abstract interface
     subroutine merit_measured(this, x, f, h)
       import :: step_merit, dp
       class(step_merit), intent(in)  :: this
       real(dp)         , intent(in)  :: x(:)
       real(dp)         , intent(out) :: f, h
     end subroutine merit_measured
     real(dp) function merit_foretold(this, x, p)
       import :: step_merit, dp
       class(step_merit), intent(in) :: this
       real(dp)         , intent(in) :: x(:), p(:)
     end function merit_foretold
  end interface

  !-------------------------------------------------------------------!
  ! Type that models the line search: the step halved until |F| falls
  ! by the sufficient fraction of the step, Armijo's condition, or,
  ! where a merit is stated, until its filter accepts the trial
  !-------------------------------------------------------------------!

  type, extends(step_control) :: line_search
     integer                        :: halvings   = 8
     real(dp)                       :: sufficient = 1.0e-4_dp
     class(step_merit), allocatable :: merit
   contains
     procedure :: name => line_search_name
  end type line_search

  !-------------------------------------------------------------------!
  ! Type that models the trust region: the radius r of the step's
  ! length in M, unbounded at first, so that a step the model foretells
  ! is taken whole
  !-------------------------------------------------------------------!

  type, extends(step_control) :: trust_region
     real(dp) :: radius = huge(1.0_dp)
   contains
     procedure :: name    => trust_region_name
     procedure :: widened => trust_region_widened
  end type trust_region

  !-------------------------------------------------------------------!
  ! Type that models the pseudo-time: the step of a march in a time
  ! tau that is not the physics', M the mass, tau widened by the fall
  ! of |F| and at most longest
  !-------------------------------------------------------------------!

  type, extends(step_control) :: pseudo_time
     real(dp) :: tau     = 1.0_dp
     real(dp) :: longest = huge(1.0_dp)
   contains
     procedure :: name    => pseudo_time_name
     procedure :: relaxed => pseudo_time_relaxed
  end type pseudo_time

  !-------------------------------------------------------------------!
  ! Type that models the elimination: how the unknowns x_E, declared to
  ! enter their own rows F_E linearly, leave the step, K the others
  !
  !                 the step             the point
  !      none       of every unknown     x + p
  !      linear     of x_K, by the       x + p, the same: the same steps
  !                 complement
  !                 S = A_KK - A_KE A_EE^-1 A_EK
  !      nonlinear  the same S           x_K + p_K, and x_E the zero of
  !                                      F_E there: variable projection
  !                                      (Golub and Pereyra)
  !
  ! At a point where F_E is zero the step p_K is Newton's on the rows F_K
  ! read as functions of x_K alone, x_E(x_K) differentiated, so that the
  ! nonlinear elimination is the linear one with x_E solved again at each
  ! point. One solve finds that zero where F_E is linear in x_E, as the
  ! declaration states. Where it is not, Newton's steps on x_E are
  ! repeated to the zero, and their count, printed, shows it. F, its
  ! zeros and the Lagrangian it is the stationarity of do not change.
  !
  ! Each solve for x_E begins from a whole point: the estimate, its x_E
  ! as they are stated, and then the point x + alpha p of the linear
  ! elimination, alpha the length of the trial. The point it gives
  ! replaces the one it began from only where it reaches the zero of F_E
  ! and |F|, or the merit of the step control, accepts it. Elsewhere the
  ! iteration begins from the estimate itself, and the trial is the linear
  ! elimination's, before alpha is reduced. The steps so taken are counted
  ! in linear_steps. An estimate whose x_E are nearer the solution than
  ! those its x_K give is therefore not lost.
  !
  ! Where A_EE is singular to half the digits, F_E does not determine x_E
  ! and the complement does not exist, though the step of every unknown
  ! may. Nothing is eliminated there: that step is none's, and its point
  ! x + alpha p. The steps so solved are counted in whole_steps.
  !
  ! The unknowns declared are their numbers in x, of every component of
  ! every unknown. Unallocated, they are those of the tying rows of the
  ! statement, which its pairing states (operation_minimization).
  !
  ! Over rows cut on several images the numbers are the whole's, and the
  ! unknowns declared are solved for by one block, theirs, each image
  ! adding the entries of the rows it owns: the order of the block is
  ! their count over every image. The step there is solved for every
  ! unknown, over the parts (operation_minimization, parted). It is the
  ! complement's step, and no image forms A_EE^-1 A_EK, whose rows read
  ! unknowns beyond its halo. A linear elimination is there none's.
  !
  ! The solve for x_E ends where |F_E| is at most the tolerance, or a
  ! hundred units of round-off where that is larger, of the terms its
  ! rows sum. Where F is the gradient of J, J read at that x_E as a
  ! function of x_K alone has the derivative F_K up to F_E . dx_E/dx_K,
  ! of the first order in what the solve leaves, and its value is that at
  ! the zero of F_E up to the second.
  !-------------------------------------------------------------------!

  type, abstract :: unknown_elimination
     integer, allocatable :: unknowns(:)
     real(dp)             :: tolerance = 0.0_dp
   contains
     procedure(elimination_reads), deferred :: by_complement
     procedure(elimination_reads), deferred :: solved_at_each_point
     procedure(elimination_name) , deferred :: name
  end type unknown_elimination

  abstract interface
     pure logical function elimination_reads(this) result(does)
       import :: unknown_elimination
       class(unknown_elimination), intent(in) :: this
     end function elimination_reads
     pure function elimination_name(this) result(name)
       import :: unknown_elimination
       class(unknown_elimination), intent(in) :: this
       character(len=:), allocatable  :: name
     end function elimination_name
  end interface

  type, extends(unknown_elimination) :: no_elimination
   contains
     procedure :: by_complement        => none_by_complement
     procedure :: solved_at_each_point => none_solved
     procedure :: name                 => none_name
  end type no_elimination

  type, extends(unknown_elimination) :: linear_elimination
   contains
     procedure :: by_complement        => linear_by_complement
     procedure :: solved_at_each_point => linear_solved
     procedure :: name                 => linear_name
  end type linear_elimination

  type, extends(unknown_elimination) :: nonlinear_elimination
   contains
     procedure :: by_complement        => nonlinear_by_complement
     procedure :: solved_at_each_point => nonlinear_solved
     procedure :: name                 => nonlinear_name
  end type nonlinear_elimination

  !-------------------------------------------------------------------!
  ! Type that models Newton's iteration: one component beyond the
  ! family, the minimizer it controls one level down, passed one linear
  ! system per step
  !
  !      newton            the iteration: linearise, step, damp
  !        `-- inner       the minimizer of each step's linear system
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: newton

     ! Whether the jacobian is taken explicit where the statement
     ! provides it. When false, the linearization is stated, a
     ! matrix-vector product with no stored matrix, and the inner
     ! minimizer must iterate.
     logical :: explicit = .true.

     ! The order of the Halley-Chebyshev family taken: one is Newton
     ! unchanged, and the statement's own max_degree is the upper bound
     ! on this order
     integer :: higher_order_jacobian_product = 1

     ! The jacobian the inner minimizer was last stated with, by its
     ! entries, and whether the next solve begins against it: a solve
     ! of rows of as many unknowns as the solve before it, one step of
     ! a march later, whose first step solves against the factors of
     ! its inner minimizer rather than forming them again (reused)
     logical               :: jacobian_reused = .false.
     integer , allocatable :: jacobian_rows(:), jacobian_columns(:)
     real(dp), allocatable :: jacobian_weights(:)
     ! The chord method: the jacobian of the first step for the steps
     ! after it, formed again after a step the line search shortens;
     ! across blocks, the jacobian last formed by the solve of the block
     ! before for the first step of the next, of as many unknowns, by
     ! default where it measured fastest, the march of the rotor of four
     ! beams by splines in 12 steps 2.8 s where it took 3.2 s
     logical :: chord = .false.
     logical :: chord_across_blocks = .true.
     ! With the chord method, its jacobian formed again after a step
     ! against it that does not halve the residual, at any residual
     ! (solve, slowed), by default as the safeguard of the reuse across
     ! blocks: a block whose rows the reused jacobian does not contract
     ! forms its own at its second step. On the march of the rotor of
     ! four beams by splines in 12 steps, both by default 2.8 s; across
     ! blocks without it 3.5 s, 244 Newton steps where it took 138;
     ! within each block alone 3.2 s with it or without, 163 steps
     ! against 194
     logical :: chord_halving = .true.
     ! With the chord method across blocks, the expansions of a march
     ! along the design solved against the factors of the chord's
     ! jacobian, refined by the exact jacobian's products to the
     ! tolerance, in place of factors of their own
     ! (operation_minimization, chord_substituted)
     logical :: chord_tangents = .false.

     ! The minimizer of each step's linear system
     class(minimizer), allocatable :: inner

     ! The members, by composition. Stated, each governs its part of
     ! every step; unstated, each is formed at the start of a solve from
     ! the components above, so that a newton stated by its components
     ! alone iterates as it always has:
     !
     !      model            linear, or quadratic of the degree
     !                       higher_order_jacobian_product; its
     !                       jacobian frozen under chord, exact
     !                       otherwise
     !      form             matrix-free where not explicit, dense
     !                       where the inner minimizer is dense_direct,
     !                       sparse otherwise
     !      preconditioner   none: the inner minimizer's own
     !      control          a line search of eight halvings
     !      eliminating      linear where the inner minimizer is the
     !                       complement of operation_elimination, none
     !                       otherwise
     !
     ! The preconditioner is an approximation of the same F, coarser:
     ! frozen, its jacobian the one formed at the first step, which the
     ! preconditioner of an iterative inner minimizer is stated with in
     ! place of the jacobian of each step
     class(approximation), allocatable :: model
     class(operator_form), allocatable :: form
     class(approximation), allocatable :: preconditioner
     class(step_control) , allocatable :: control
     class(unknown_elimination), allocatable :: eliminating

     ! The solves for the unknowns eliminated, over the last solve, and
     ! the factors of their own block A_EE, by whose inverse their rows
     ! are read where the caller declares them
     integer                           :: elimination_solves = 0
     ! The steps of the last solve that a nonlinear elimination took by
     ! the linear one, its own point not accepted
     integer                           :: linear_steps = 0
     ! The steps of the last solve solved for every unknown, the block of
     ! those declared singular there
     integer                           :: whole_steps = 0

     ! Whether the form of the solve gives no entries
     logical, private                  :: products_alone = .false.
     ! The place of each unknown among those eliminated, in the order of
     ! their numbers in the whole, zero where it is not, and their count
     integer, allocatable, private     :: place(:)
     integer, private                  :: num_eliminated = 0
     type(dense_factorisation), private :: own_block

     ! M, the metric of the step's length that the shift weighs, by its
     ! entries; unallocated, the identity on every row
     integer , allocatable :: metric_rows(:), metric_columns(:)
     real(dp), allocatable :: metric_weights(:)

     ! The rows whose unknowns are multipliers, on which the
     ! regularization acts; unallocated, none
     integer , allocatable :: multiplier_rows(:)

   contains

     procedure :: name            => newton_name
     procedure :: restrict        => newton_restrict
     procedure :: spanned         => newton_spanned
     procedure :: bind_account    => newton_bind_account
     procedure :: storage_entries => newton_storage_entries
     procedure :: reads_products  => newton_reads_products
     procedure :: solve

     procedure, private, non_overridable :: print_short
     procedure, private, non_overridable :: reported
     procedure, private, non_overridable :: scale_of_terms
     procedure, private, non_overridable :: halley_correction
     procedure :: matrix_free
     procedure, private, non_overridable :: members_formed
     procedure, private, non_overridable :: controlled_solve
     procedure, private, non_overridable :: restated_at
     procedure, private, non_overridable :: shifted_entries
     procedure, private, non_overridable :: convexity_shift
     procedure, private, non_overridable :: metric_length
     procedure, private, non_overridable :: product_of
     procedure, private, non_overridable :: unknowns_eliminated
     procedure, private, non_overridable :: rows_eliminated
     procedure, private, non_overridable :: own_rows_united
     procedure, private, non_overridable :: own_block_read
     procedure, private, non_overridable :: own_right_side
     procedure, private, non_overridable :: projected
     procedure, private, non_overridable :: begun
     procedure, private, non_overridable :: taken_linearly
  end type newton

  ! A newton stated by its inner minimizer and its options
  interface newton
     module procedure newton_of
  end interface newton

contains

  !===================================================================!
  ! Returns the name of this minimizer
  !===================================================================!

  pure function newton_name(this) result(name)

    class(newton)   , intent(in)  :: this
    character(len=:), allocatable :: name

    associate (u1 => this); end associate

    name = 'newton'

  end function newton_name

  !===================================================================!
  ! Restricts the minimizer to the selected unknowns. The linear system
  ! of every step is over the same unknowns as the statement, so the
  ! inner minimizer is restricted by the selection itself.
  !===================================================================!

  subroutine newton_restrict(this, selected)

    class(newton), intent(inout) :: this
    integer      , intent(in)    :: selected(:)

    integer :: i

    call restrict(this, selected)
    if (allocated(this % inner)) call this % inner % restrict(selected)
    if (.not. allocated(this % eliminating)) return
    if (.not. allocated(this % eliminating % unknowns)) return
    this % eliminating % unknowns = pack([(i, i = 1, size(selected))], &
         & [(any(this % eliminating % unknowns == selected(i)), i = 1, size(selected))])

  end subroutine newton_restrict

  !===================================================================!
  ! States the coarse space of the unknowns on the inner minimizer,
  ! which solves the linear system of every step over the same unknowns
  !===================================================================!

  subroutine newton_spanned(this, by)

    class(newton)     , intent(inout) :: this
    type(coarse_space), intent(in)    :: by

    if (allocated(this % inner)) call this % inner % spanned(by)

  end subroutine newton_spanned

  !===================================================================!
  ! Returns the inner minimizer's stored entries over the same unknowns
  !===================================================================!

  pure integer(int64) function newton_storage_entries(this, num_unknowns) result(entries)

    class(newton), intent(in) :: this
    integer      , intent(in) :: num_unknowns

    entries = 0_int64
    if (allocated(this % inner)) entries = this % inner % storage_entries(num_unknowns)

  end function newton_storage_entries

  ! Newton reads no product of its statement: it evaluates the residual
  ! and passes the jacobian's system to its inner minimizer
  logical function newton_reads_products(this)
    class(newton), intent(in) :: this
    associate (unused => this)
    end associate
    newton_reads_products = .false.
  end function newton_reads_products

  !===================================================================!
  ! Drives action(q) toward rhs from the given q: Newton's iteration,
  ! each step's linear system passed to the inner minimizer, the step
  ! damped by halving, until the family's termination test is met
  !===================================================================!

  subroutine solve(this, rhs, x, achieved)

    class(newton), intent(inout) :: this
    real(dp)     , intent(in)    :: rhs(:)
    real(dp)     , intent(inout) :: x(:)
    real(dp)     , intent(out)   :: achieved

    type(linearization)             :: linearized
    type(stencil)                   :: jacobian
    type(stored_field), allocatable :: inputs(:)
    integer           , allocatable :: rows(:), columns(:)
    real(dp)          , allocatable :: weights(:)
    logical                         :: jacobian_defined, failed, decreased, forming, at_rounding, formed_at_start
    logical                         :: at_iterate, slowed, reused
    real(dp)          , allocatable :: residual(:), y(:), dq(:)
    real(dp)                        :: linear_achieved, initial, factor, previous, step_norm, full_step, level
    integer                         :: nonzeros
    real(dp)          , allocatable :: trial(:)
    integer                         :: it, halving
    type(solve_result)              :: outcome
    class(approximation), allocatable :: model
    class(operator_form), allocatable :: form
    class(step_control) , allocatable :: control
    logical                           :: frozen, secant, explicit
    integer                           :: order, halvings
    real(dp)                          :: sufficient
    real(dp)          , allocatable   :: before_step(:)
    integer           , allocatable   :: preconditioning_rows(:), preconditioning_columns(:)
    real(dp)          , allocatable   :: preconditioning_weights(:)
    integer                           :: preconditioning_version
    integer           , allocatable   :: eliminated(:)
    logical                           :: projecting, solved, united, regular, at_zero, every
    real(dp)          , allocatable   :: right(:)

    call this % record_event(newton_solves)

    ! The unknowns eliminated, and whether they are solved at each point
    call this % unknowns_eliminated(size(x), eliminated, projecting, united, every)
    regular = .true.

    ! The members: those stated, and each other formed from the
    ! components; a trust region or a pseudo-time controls its own steps
    call this % members_formed(model, form, control)
    this % products_alone = .not. form % entries()
    halvings   = 8
    sufficient = 1.0e-4_dp
    select type (control)
    type is (line_search)
       halvings   = control % halvings
       sufficient = control % sufficient
       if (allocated(control % merit)) then
          call this % controlled_solve(rhs, x, achieved, model, form, control)
          return
       end if
    class default
       call this % controlled_solve(rhs, x, achieved, model, form, control)
       return
    end select
    secant   = model % updated_by_each_step()
    frozen   = .not. (model % formed_at_each_iterate() .or. secant)
    order    = model % order()
    explicit = form % entries()

    if ((frozen .or. secant) .and. order > 1) then
       error stop 'operation_newton: the chord method solves against the jacobian of an earlier step; the &
            &Halley correction is formed with the jacobian at the step'
    end if

    allocate(dq(size(x)))

    call this % initialize_residual_history()

    solved = .true.
    if (projecting) call this % begun(eliminated, rhs, x, control % convex, solved)
    call this % evaluate(x, y, inputs)
    residual = y - rhs
    ! A measure that reads the jacobian is informed of it at the start,
    ! so that every residual of the iteration is measured alike; the
    ! jacobian so formed is the first step's, at the same iterate
    formed_at_start = .false.
    linearized = jacobian_of(this % action, this % action % argument(1))
    jacobian_defined = .false.
    nonzeros = 0
    ! a reused jacobian: its entries, for the scale of the terms, and
    ! its factors in the inner minimizer, for the first step
    reused = frozen .and. this % jacobian_reused .and. allocated(this % jacobian_weights)
    this % jacobian_reused = .false.
    if (reused) then
       rows             = this % jacobian_rows
       columns          = this % jacobian_columns
       weights          = this % jacobian_weights
       jacobian_defined = .true.
       nonzeros         = size(rows)
    end if
    if (allocated(this % measure)) then
       if (.not. this % measure % informed(size(residual))) then
          call jacobian_formed()
          formed_at_start = .true.
       end if
    end if
    achieved = this % measured(residual)
    initial  = achieved
    ! the scale of the terms, unmeasured before a jacobian of this solve
    this % scale = 0.0_dp
    if (verbosity >= 1) then
       print '(a)', ' step          |F|     |F|/|F0|          |dq|   factor    rows  nonzeros  jacobian' // &
            & '  factorised  halley   cycles          |r|     |r|/|r0|  linear solve'
       print '(i5,es13.4)', 0, achieved
    end if
    if (allocated(this % observer)) call this % observer % observed(x, 0)
    if (this % terminated(achieved, 0)) return
    if (projecting .and. every) then
       call this % record_result(achieved, 0, merge(SOLVE_CONVERGED, SOLVE_STAGNATED, solved))
       return
    end if

    factor   = 1.0_dp
    slowed   = .false.

    do it = 1, this % max_iterations

       call this % record_event(primal_loops)

       ! The jacobian is formed at this step: at every step, and under
       ! the chord method at the first, unless the solve reuses the
       ! jacobian of the solve before it, and after a step the line
       ! search shortened, or after a step that slowed; otherwise the
       ! inner minimizer solves the system it was stated with. The
       ! jacobian is at the iterate where formed at this step's own iterate
       forming = .not. (frozen .or. secant) .or. it == 1 .or. factor < 1.0_dp .or. slowed
       if (it == 1 .and. formed_at_start) forming = .false.
       if (it == 1 .and. reused) forming = .false.
       at_iterate = forming .or. (it == 1 .and. .not. reused)

       if (forming) call jacobian_formed()
       ! the forcing: the inner minimizer stops where |A p + F| <= eta |F|
       if (control % forcing > 0.0_dp) then
          this % inner % tolerance = control % forcing
          this % inner % criterion = relative
       end if
       dq = 0.0_dp
       if (united .and. regular .and. jacobian_defined) then
          right = -residual
          call this % own_right_side(eliminated, right)
          call this % inner % solve(right, dq, linear_achieved)
       else
          call this % inner % solve(-residual, dq, linear_achieved)
       end if
       ! The step is owned in parts: every image gathers the whole before
       ! the residual is evaluated
       call this % distribution % gather(dq)

       ! An inner minimizer that encountered a singular jacobian reports
       ! a residual no completed solve produces, and one that overflowed
       ! reports a value that is not a number. Neither yields a step.
       outcome = this % inner % result()
       ! An iterative inner minimizer at its limit or flattened: with the
       ! jacobian a matrix, this step and each after it are solved
       ! directly, over the parts where the rows are cut (direct_over)
       if (iterates(this % inner) .and. (outcome % reason == SOLVE_EXHAUSTED .or. &
            & outcome % reason == SOLVE_STAGNATED)) then
          if (jacobian_defined) then
             call this % print_short(outcome, directly=.true.)
             this % inner = direct_over(dense_direct(equilibrated=.true., block_triangular=.true.), &
                  & this % distribution)
             this % inner % distribution = this % distribution
             if (allocated(this % coupling)) then
                call this % inner % state(jacobian, jacobian % pattern, this % unknown_domain, &
                     & this % num_unknowns, num_components = this % num_components, &
                     & coupling = this % coupling)
             else
                call this % inner % state(jacobian, jacobian % pattern, this % unknown_domain, &
                     & this % num_unknowns, num_components = this % num_components, &
                     & coupling = jacobian % pattern)
             end if
             dq = 0.0_dp
             call this % inner % solve(-residual, dq, linear_achieved)
             outcome = this % inner % result()
          else
             call this % print_short(outcome, directly=.false.)
          end if
       end if
       failed = outcome % failed() .or. .not. ieee_is_finite(linear_achieved) .or. &
            & linear_achieved > huge(1.0_dp) / 2.0_dp
       if (.not. failed .and. order > 1) then
          call this % halley_correction(inputs, dq, linear_achieved, order)
          outcome = this % inner % result()
          failed = outcome % failed() .or. .not. ieee_is_finite(linear_achieved) .or. &
               & linear_achieved > huge(1.0_dp) / 2.0_dp
       end if
       if (failed) then
          call this % record_result(achieved, it - 1, SOLVE_INNER_FAILED)
          return
       end if

       ! The step is damped where the full step does not decrease the
       ! residual: the factor is halved until |F(x + factor dq)| is
       ! below (1 - 1e-4 factor) |F(x)|, the Armijo condition, or the
       ! halvings are exhausted, after which the last trial is taken
       ! where the step was solved against the jacobian at its iterate.
       ! A step solved against a jacobian of another iterate, the
       ! chord's or one reused from the solve before, of another block
       ! and perhaps another family, that no halving decreases reads
       ! that jacobian alone: it is withdrawn, the residual evaluated
       ! again at the iterate, and the next step, its factor below one,
       ! forms the jacobian there. The reported residual and the next
       ! jacobian use the same updated state. The count is the number
       ! of completed steps.
       !
       !      factor    1     1/2     1/4    ...    1/2^8
       !      trial     x + factor dq, until the residual decreases
       !      none decreases, jacobian not at the iterate: x unchanged
       previous    = achieved
       before_step = residual
       factor      = 1.0_dp
       full_step   = this % norm(dq)
       at_zero     = .false.
       do halving = 0, halvings
          ! a nonlinear elimination's point first, x_E at the zero of F_E;
          ! where it does not decrease the residual, the linear one's
          if (projecting) then
             trial = x + factor * dq
             call this % projected(eliminated, rhs, trial, control % convex, solved)
             if (solved) then
                call this % evaluate(trial, y, inputs)
                residual = y - rhs
                achieved = this % measured(residual)
                at_zero  = achieved <= (1.0_dp - sufficient * factor) * previous
             end if
             decreased = at_zero
             if (decreased) exit
          end if
          trial = x + factor * dq
          call this % evaluate(trial, y, inputs)
          residual  = y - rhs
          achieved  = this % measured(residual)
          decreased = achieved <= (1.0_dp - sufficient * factor) * previous
          if (decreased) exit
          if (halving == halvings) exit
          factor = 0.5_dp * factor
       end do
       if (.not. decreased .and. .not. at_iterate) then
          trial = x
          call this % evaluate(trial, y, inputs)
          residual = y - rhs
          achieved = previous
          dq       = 0.0_dp
       end if
       if (at_zero) then
          dq = trial - x
       else
          dq = factor * dq
          if (projecting) call this % taken_linearly()
       end if
       x = trial
       ! The secant: the jacobian solved against updated by this step and
       ! the change of F along it, Broyden's update, for the step after
       if (secant .and. decreased .and. jacobian_defined) call secant_updated(dq, residual - before_step)
       ! The norm of the step is a reduction over the images, taken by
       ! every image whether or not it prints
       step_norm = this % norm(dq)
       if (verbosity >= 1) call this % reported(it, achieved, initial, step_norm, factor, jacobian_defined, nonzeros, &
            & forming, outcome, order)
       if (allocated(this % observer)) call this % observer % observed(x, it)
       ! At the rounding of the residual: no halving of the step
       ! decreases the residual, and the full step is below half the
       ! digits of the iterate, or the residual before it is within the
       ! rounding of its terms, where the jacobian is explicit, the
       ! jacobian of this step or under the chord method the one it
       ! solves against, its stencil numbering one unknown at each of
       ! its points; the step's length is no measure of the rounding
       ! where the jacobian is ill conditioned. The residual is the
       ! rounding of its own evaluation, which no step reduces, and the
       ! iterate before the step is the solution: converged, whatever
       ! the residual the iteration began at. Every image takes the same
       ! decision, each norm a reduction over the images taken by all
       ! At the rounding of the residual where a step slows: a residual
       ! already below half the digits of the first, which the step does
       ! not halve. Newton's step from a jacobian formed at its own
       ! iterate, explicit and solved directly, gains digits
       ! quadratically there; a step an iterative inner minimizer solves
       ! to its own tolerance may contract by less above the rounding,
       ! and goes on. One exact step that gains less than half reads the
       ! rounding of the residual's evaluation rather than its error:
       ! converged, at the better of the iterates before and after the
       ! step. A step under the chord method that
       ! slows is solved again against the jacobian formed at its
       ! iterate before the iteration ends: a chord step that slows may
       ! still move the iterate by more than its rounding
       !
       !      |F_k| <= sqrt(eps) |F_0|  and  |F_k+1| > |F_k| / 2
       !      jacobian at iterate  converged
       !      chord jacobian       the next step forms the jacobian
       !
       ! Where chord_halving, a step against a jacobian of an earlier
       ! iterate, the chord's or a reused one, that does not halve the
       ! residual slows at any residual: its jacobian no longer contracts
       ! the residual as a jacobian at the iterate would, and the next
       ! step forms one
       !
       !      |F_k+1| > |F_k| / 2, jacobian not of this step's iterate
       !                           the next step forms the jacobian
       slowed = achieved > 0.5_dp * previous .and. (previous <= half_digits * initial .or. &
            & (this % chord_halving .and. .not. at_iterate))
       if (slowed .and. at_iterate .and. jacobian_defined .and. .not. iterates(this % inner)) then
          if (.not. decreased) then
             x        = x - dq
             achieved = previous
          end if
          call this % record_result(achieved, it, SOLVE_CONVERGED)
          return
       end if
       ! The scale of the terms the residual sums, against which and the
       ! residual begun at the tolerance is balanced, measured with the
       ! jacobian the step solved against
       this % scale = 0.0_dp
       if (jacobian_defined .and. this % num_components == 1) then
          this % scale = this % scale_of_terms(rows, columns, weights, x, rhs)
       end if
       if (.not. decreased) then
          at_rounding = full_step <= half_digits * this % norm(x)
          if (jacobian_defined .and. this % num_components == 1) then
             level       = epsilon(1.0_dp) * this % scale
             at_rounding = at_rounding .or. previous <= level
          end if
          if (at_rounding) then
             x        = x - dq
             achieved = previous
             call this % record_result(achieved, it, SOLVE_CONVERGED)
             return
          end if
       end if
       if (this % terminated(achieved, it)) return

    end do

  contains

    !-----------------------------------------------------------------!
    ! Forms the jacobian in the unknown's argument at the iterate the
    ! residual was evaluated at, informs the measure of it, and states
    ! the inner minimizer with it. Which mode it uses is determined by
    ! the statement, and no dispatch is defined here.
    !-----------------------------------------------------------------!

    subroutine jacobian_formed()

      ! The linear system at this iterate, solved by the inner
      ! minimizer: the jacobian is frozen at the same input tuple the
      ! residual was evaluated on, stored inputs included
      call linearized % freeze(inputs, base=y)

      ! A statement whose jacobian is explicit passes the inner
      ! minimizer a stencil. The coupling a structured minimizer
      ! sweeps by is the one this solver was stated with, when one
      ! was, and the stencil's pattern otherwise: a row that reads
      ! every unknown, the integral of a field over the region, lies
      ! in the pattern but couples no two points, and a colouring
      ! taken from the pattern gives its block a colour of its own
      ! and the others one colour fewer, under which the sweep
      ! converges at half the rate (255 against 117 preconditioner
      ! applications on the 16 x 16 vortex). Any other statement is
      ! passed the linearization, a matrix-vector product.
      jacobian_defined = .false.
      if (explicit) then
         call this % action % explicit_jacobian(this % graph, this % action % bind(inputs), &
              & 1, rows, columns, &
              & weights, jacobian_defined)
      end if
      nonzeros = 0
      if (jacobian_defined) nonzeros = size(rows)
      if (jacobian_defined) then
         call inner_stated(rows, columns, weights, frozen .or. secant)
      else
         call products_stated()
      end if
      if (jacobian_defined .and. allocated(this % measure)) &
           & call this % measure % linearized(rows, columns, weights, size(residual))
      if (jacobian_defined .and. (frozen .or. secant)) then
         this % jacobian_rows    = rows
         this % jacobian_columns = columns
         this % jacobian_weights = weights
      end if

    end subroutine jacobian_formed

    !-----------------------------------------------------------------!
    ! States the inner minimizer with A as its product, over the
    ! coupling this solver was stated with. An elimination of unknowns
    ! declared inverts their own block by its products, and solves the
    ! whole system at an iterate where the block is singular, as
    ! own_rows_united does by the entries.
    !-----------------------------------------------------------------!

    subroutine products_stated()

      integer :: i

      if (control % shift /= 0.0_dp .or. control % regularization /= 0.0_dp .or. control % convex) &
           & error stop 'operation_newton: a shift of A is added to its entries, which the matrix-free form does not give'
      this % inner % distribution = this % distribution
      if (united) then
         select type (inner => this % inner)
         type is (elimination)
            inner % coupled    = .true.
            inner % eliminated = [(any(eliminated == i), i = 1, this % num_unknowns * this % num_components)]
         end select
      end if
      if (allocated(this % coupling)) then
         call this % inner % state(linearized, this % graph, this % unknown_domain, &
              & this % num_unknowns, num_components = this % num_components, coupling = this % coupling)
      else
         call this % inner % state(linearized, this % graph, this % unknown_domain, &
              & this % num_unknowns, num_components = this % num_components)
      end if
      if (united) then
         select type (inner => this % inner)
         type is (elimination)
            if (inner % whole) this % whole_steps = this % whole_steps + 1
         end select
      end if

    end subroutine products_stated

    !-----------------------------------------------------------------!
    ! States the inner minimizer with A by its entries, shifted where
    ! the control states a shift or a regularization, or a convex step:
    ! A + mu M - delta P. Its preconditioner, where the newton states
    ! one and the inner minimizer preconditions, is stated with the
    ! jacobian of the first step of the solve, the coarser
    ! approximation. With numbered, the stencil takes the next number of
    ! the jacobians formed, as a jacobian of an earlier iterate does,
    ! rather than the statement's version
    !-----------------------------------------------------------------!

    subroutine inner_stated(a_rows, a_columns, a_weights, numbered)

      integer , intent(in) :: a_rows(:), a_columns(:)
      real(dp), intent(in) :: a_weights(:)
      logical , intent(in) :: numbered

      integer , allocatable :: s_rows(:), s_columns(:)
      real(dp), allocatable :: s_weights(:)
      real(dp)              :: mu
      logical               :: leading_defined
      type(stencil)         :: preconditioning

      mu = control % shift
      if (control % convex) mu = max(mu, this % convexity_shift(a_rows, a_columns, a_weights))
      if (mu /= 0.0_dp .or. control % regularization /= 0.0_dp) then
         call this % shifted_entries(a_rows, a_columns, a_weights, mu, control % regularization, &
              & s_rows, s_columns, s_weights)
      else
         s_rows    = a_rows
         s_columns = a_columns
         s_weights = a_weights
      end if
      if (united) call this % own_rows_united(eliminated, s_rows, s_columns, s_weights, regular)
      jacobian = stencil(s_rows, s_columns, s_weights, &
           & spread(0.0_dp, 1, this % num_unknowns), 'explicit jacobian')
      if (numbered) then
         jacobians_formed = jacobians_formed + 1
         call jacobian % versioned(jacobians_formed)
      else
         call jacobian % versioned(this % action % version(), this % action % transpose_version())
      end if
      this % inner % distribution = this % distribution
      if (allocated(this % coupling)) then
         call this % inner % state(jacobian, jacobian % pattern, this % unknown_domain, &
              & this % num_unknowns, num_components = this % num_components, &
              & coupling = this % coupling)
      else
         call this % inner % state(jacobian, jacobian % pattern, this % unknown_domain, &
              & this % num_unknowns, num_components = this % num_components, &
              & coupling = jacobian % pattern)
      end if

      ! the preconditioner, coarser: the jacobian of the solve's first
      ! step, frozen, in place of this step's
      if (.not. allocated(this % preconditioner)) return
      if (.not. allocated(preconditioning_rows) .or. &
           & this % preconditioner % formed_at_each_iterate()) then
         preconditioning_rows    = s_rows
         preconditioning_columns = s_columns
         preconditioning_weights = s_weights
         select type (construction => this % preconditioner % construction)
         type is (leading_derivative)
            call this % action % leading_jacobian(this % graph, this % action % bind(inputs), 1, &
                 & preconditioning_rows, preconditioning_columns, preconditioning_weights, leading_defined)
            if (.not. leading_defined) error stop 'operation_newton: the action states no leading part of its jacobian'
         end select
         jacobians_formed        = jacobians_formed + 1
         preconditioning_version = jacobians_formed
      end if
      select type (inner => this % inner)
      type is (gmres)
         if (allocated(inner % preconditioner)) then
            preconditioning = stencil(preconditioning_rows, preconditioning_columns, preconditioning_weights, &
                 & spread(0.0_dp, 1, this % num_unknowns), 'preconditioning jacobian')
            call preconditioning % versioned(preconditioning_version)
            call inner % preconditioner % state(preconditioning, preconditioning % pattern, this % unknown_domain, &
                 & this % num_unknowns, num_components = this % num_components, &
                 & coupling = preconditioning % pattern)
         end if
      end select

    end subroutine inner_stated

    !-----------------------------------------------------------------!
    ! Updates the jacobian solved against by Broyden's update along the
    ! step and the change of F it made, and states the inner minimizer
    ! with it:
    !
    !      A <- A + (dF - A dq) dq' / (dq' dq)
    !
    ! The update fills A: its entries are those of a full matrix
    !-----------------------------------------------------------------!

    subroutine secant_updated(step, change)

      real(dp), intent(in) :: step(:), change(:)

      real(dp), allocatable :: a(:,:), miss(:)
      real(dp)              :: length2
      integer               :: i, j, k

      length2 = dot_product(step, step)
      if (.not. length2 > 0.0_dp) return
      allocate(a(size(change), size(step)), source=0.0_dp)
      do k = 1, size(rows)
         a(rows(k), columns(k)) = a(rows(k), columns(k)) + weights(k)
      end do
      miss = change - matmul(a, step)
      do j = 1, size(step)
         a(:, j) = a(:, j) + miss * step(j) / length2
      end do
      rows     = [((i, i = 1, size(a, 1)), j = 1, size(a, 2))]
      columns  = [((j, i = 1, size(a, 1)), j = 1, size(a, 2))]
      weights  = reshape(a, [size(a)])
      nonzeros = size(rows)
      call inner_stated(rows, columns, weights, .true.)
      this % jacobian_rows    = rows
      this % jacobian_columns = columns
      this % jacobian_weights = weights

    end subroutine secant_updated

  end subroutine solve

  !===================================================================!
  ! Returns whether a minimizer iterates toward its tolerance: a direct
  ! one does not, nor an elimination or a substructured solve by a
  ! direct one
  !===================================================================!

  recursive pure logical function iterates(m) result(iterative)

    class(minimizer), intent(in) :: m

    select type (m)
    type is (dense_direct)
       iterative = .false.
    type is (elimination)
       iterative = .true.
       if (allocated(m % inner)) iterative = iterates(m % inner)
    type is (substructured)
       iterative = .true.
       if (allocated(m % inner)) iterative = iterates(m % inner)
    class default
       iterative = .true.
    end select

  end function iterates

  !===================================================================!
  ! Prints once in a run, on the first image, that the iterative inner
  ! minimizer ended short of its tolerance: its name, its cycles, the
  ! reduction of its residual and why it ended, and whether the step is
  ! solved again directly
  !===================================================================!

  subroutine print_short(this, outcome, directly)

    class(newton)     , intent(in)    :: this
    type(solve_result), intent(in)    :: outcome
    logical           , intent(in)    :: directly

    character(len=400) :: line
    real(dp)           :: reduction

    if (short_printed) return
    short_printed = .true.
    if (this_image() /= 1) return
    reduction = outcome % residual
    if (outcome % initial_residual > 0.0_dp) reduction = outcome % residual / outcome % initial_residual
    write(line, '(a, i0, a, es10.3, a)') 'newton: the inner minimizer ' // this % inner % name() // ' ended at ', &
         & outcome % iterations, ' cycles, |r|/|r0| = ', reduction, ', ' // outcome % description()
    if (directly) then
       print '(a)', trim(line) // '; the step is solved again by dense_direct(equilibrated, block_triangular), and &
            &so is each later step of its block; printed once'
    else
       print '(a)', trim(line) // '; the jacobian is no matrix on one image, so that the step is the iteration''s; &
            &printed once'
    end if

  end subroutine print_short

  !===================================================================!
  ! Prints one row per Newton step at verbosity one, under a header
  ! printed with step zero:
  !
  !      step             the step, zero for the initial residual
  !      |F|, |F|/|F0|    the residual after the step, absolute and
  !                       relative to the first
  !      |dq|, factor     the step's norm, and the factor the line
  !                       search took it by
  !      rows             the jacobian's order, one row per unknown
  !                       component
  !      nonzeros         its entries
  !      jacobian         sparse   the explicit stencil formed at this
  !                                step
  !                       dense    that stencil compiled to a full
  !                                matrix by a direct inner minimizer
  !                       free     no matrix: the directional
  !                                derivatives of the linearization
  !      factorised       yes      formed at this step, and by a direct
  !                                inner minimizer factorised
  !                       no       solved against the jacobian of an
  !                                earlier step (the chord method)
  !      halley           the Halley correction's order, or none
  !      cycles, |r|,     the inner solve's restart cycles, residual
  !      |r|/|r0|,        absolute and relative to its own first, and
  !      linear solve     outcome
  !===================================================================!

  subroutine reported(this, it, achieved, initial, step_norm, factor, jacobian_defined, nonzeros, formed, outcome, order)

    class(newton)     , intent(in) :: this
    integer           , intent(in) :: it, order
    real(dp)          , intent(in) :: achieved, initial, step_norm, factor
    logical           , intent(in) :: jacobian_defined, formed
    integer           , intent(in) :: nonzeros
    type(solve_result), intent(in) :: outcome

    character(len=12) :: jacobian, halley, factorised
    real(dp)          :: relative, linear_relative

    jacobian = 'free'
    if (jacobian_defined) then
       jacobian = 'sparse'
       select type (inner => this % inner)
       type is (dense_direct)
          jacobian = 'dense'
       end select
    end if
    factorised = merge('yes', 'no ', formed)
    halley = 'none'
    if (order > 1) then
       write(halley,'(a,i0)') 'order ', order
    end if
    relative = 0.0_dp
    if (initial > 0.0_dp) relative = achieved / initial
    linear_relative = 0.0_dp
    if (outcome % initial_residual > 0.0_dp) linear_relative = outcome % residual / outcome % initial_residual
    print '(i5,3es13.4,f9.4,i8,i10,2x,a8,2x,a10,2x,a6,i7,2es13.4,2x,a)', it, achieved, relative, step_norm, factor, &
         & this % num_unknowns * this % num_components, nonzeros, jacobian, factorised, halley, outcome % iterations, &
         & outcome % residual, linear_relative, trim(outcome % description())

  end subroutine reported

  !===================================================================!
  ! Returns the norm of the magnitudes of the terms each row of
  ! F = J x + c - rhs sums, (|J| |x| + |rhs|)_i, the jacobian by its
  ! entries (rows(k), columns(k), weights(k)); a constant c of the
  ! action, which J does not read, is left out, so that the scale is
  ! that of the terms J reads and no higher. The norm is the
  ! minimizer's, over the images the norm of each image's own rows.
  ! Epsilon times it is the rounding of the residual; the tolerance
  ! times it the part of a balanced tolerance the start does not set.
  !
  !      row i    J_i1 x_1  +  J_i2 x_2  +  ...  -  rhs_i  =  F_i
  !      terms   |J_i1 x_1| + |J_i2 x_2| +  ...  + |rhs_i|
  !      scale    || terms ||
  !===================================================================!

  real(dp) function scale_of_terms(this, rows, columns, weights, x, rhs) result(magnitude)

    class(newton), intent(in) :: this
    integer      , intent(in) :: rows(:), columns(:)
    real(dp)     , intent(in) :: weights(:), x(:), rhs(:)

    real(dp), allocatable :: terms(:)
    type(many_to_one)     :: by_column, by_row

    ! |rhs|, and |J| |x| added by the transfer along J's pairs
    terms     = abs(rhs)
    by_column = many_to_one(of=columns, from=size(columns), to=size(x))
    by_row    = many_to_one(of=rows, from=size(rows), to=size(rhs))
    call by_row % product(along=by_column, weights=abs(weights), x=abs(x), into=terms, adding=.true.)
    magnitude = this % measured(terms)

  end function scale_of_terms

  !===================================================================!
  ! Adds delta_2, ..., delta_p to the Newton step delta already solved,
  ! each against the same frozen jacobian this % inner is already
  ! stated with. achieved is the maximum over the additional solves,
  ! checked by the same guard condition the caller applies to the
  ! Newton solve.
  !
  !      s       path seeded                  right hand side
  !      2       1! delta_1                   -B^(2) / 2!
  !      3       1! delta_1, 2! delta_2       -B^(3) / 3!
  !      ...
  !===================================================================!

  subroutine halley_correction(this, inputs, delta, achieved, order)

    class(newton)     , intent(inout) :: this
    type(stored_field), intent(in)    :: inputs(:)
    real(dp)          , intent(inout) :: delta(:)
    real(dp)          , intent(out)   :: achieved
    integer           , intent(in)    :: order

    type(total_derivative)    :: total
    type(argument_path)       :: path
    class(field), allocatable :: out
    type(stored_field)        :: seeded
    real(dp)    , allocatable :: b(:), correction(:), individual(:,:)
    real(dp)                  :: fact, one_achieved
    integer                   :: s, p
    type(solve_result)        :: outcome

    p = order
    achieved = 0.0_dp

    allocate(individual(size(delta), p))
    individual(:, 1) = delta

    allocate(correction(size(delta)))
    path = argument_path(this % action % argument(1), p - 1)
    fact = 1.0_dp

    do s = 2, p

       ! derivative(m) stores m! delta_m; fact stores (s-1)! when
       ! derivative(s-1) is set, so this line and no other requires a
       ! factorial's value
       fact = fact * real(s - 1, dp)
       seeded = stored_field('correction', this % unknown_domain, size(delta))
       call seeded % set_real_vector(fact * individual(:, s - 1))
       path % derivative(s - 1) % occupied  = .true.
       path % derivative(s - 1) % direction = seeded

       ! The derivative of the statement, of this order, along this
       ! path: an operation, applied like any other
       total = derivative_of(this % action, s, [path])
       call total % apply(this % graph, total % bind(inputs), out)
       call out % real_vector(b)

       correction = 0.0_dp
       call this % inner % solve(-b / (fact * real(s, dp)), correction, one_achieved)
       outcome = this % inner % result()
       achieved = max(achieved, one_achieved)
       if (outcome % failed()) return
       if (one_achieved /= one_achieved) return
       if (one_achieved > huge(1.0_dp) / 2.0_dp) return

       ! The series is valid only while it is decreasing: a correction
       ! no smaller than the one before it indicates the local model has
       ! left the regime a truncated expansion describes, and adding it
       ! would perturb rather than refine. What was already accumulated
       ! is retained; at s = 2 that is delta_1, Newton's own step, so
       ! this is never larger than Newton. The norm is the family's,
       ! reduced over the images, so every image takes the same
       ! decision.
       if (this % norm(correction) >= this % norm(individual(:, s - 1))) return

       individual(:, s) = correction
       delta = delta + correction

    end do

  end subroutine halley_correction


  !===================================================================!
  ! Forms the members of a solve: each one stated, and each other from
  ! the components, as a newton stated by its components alone has
  ! always iterated. A form stated is refused with an inner minimizer
  ! it does not suit: the dense form with one that is not direct, which
  ! does not compile the entries to a full matrix; the matrix-free form
  ! with a direct one, which factorises entries the form does not give
  !===================================================================!

  subroutine members_formed(this, model, form, control)

    class(newton)                    , intent(in)  :: this
    class(approximation), allocatable, intent(out) :: model
    class(operator_form), allocatable, intent(out) :: form
    class(step_control) , allocatable, intent(out) :: control

    if (allocated(this % model)) then
       allocate(model, source=this % model)
    else
       if (this % higher_order_jacobian_product > 1) then
          allocate(quadratic_approximation :: model)
          select type (model)
          type is (quadratic_approximation)
             model % degree = this % higher_order_jacobian_product
          end select
       else
          allocate(linear_approximation :: model)
       end if
       if (this % chord) then
          allocate(frozen_derivative :: model % construction)
       else
          allocate(exact_derivative :: model % construction)
       end if
    end if

    if (allocated(this % form)) then
       allocate(form, source=this % form)
       select type (form)
       type is (dense_form)
          if (iterates(this % inner)) error stop 'operation_newton: the dense form is compiled to a full matrix by &
               &a direct inner minimizer, dense_direct'
       type is (matrix_free_form)
          if (.not. iterates(this % inner)) error stop 'operation_newton: the matrix-free form gives no entries for &
               &a direct inner minimizer to factorise'
       end select
    else if (.not. this % explicit) then
       allocate(matrix_free_form :: form)
    else
       select type (inner => this % inner)
       type is (dense_direct)
          allocate(dense_form :: form)
       class default
          allocate(sparse_form :: form)
       end select
    end if

    if (allocated(this % control)) then
       allocate(control, source=this % control)
    else
       allocate(line_search :: control)
    end if

  end subroutine members_formed

  !===================================================================!
  ! Returns whether each step's system is passed as its product alone,
  ! by the form stated or the one formed from the components: the form
  ! the adjoint's transposed system takes as well
  ! (operation_minimization, factorised)
  !===================================================================!

  logical function matrix_free(this)

    class(newton), intent(in) :: this

    class(approximation), allocatable :: model
    class(operator_form), allocatable :: form
    class(step_control) , allocatable :: control

    call this % members_formed(model, form, control)
    matrix_free = .not. form % entries()

  end function matrix_free

  !===================================================================!
  ! Drives action(q) toward rhs from the given q by steps whose shift
  ! and length the control chooses, a trust region's, a pseudo-time's,
  ! or a line search's whose trials a merit's filter accepts,
  !
  !      (A + mu M - delta P) p = -F,      q <- q + alpha p,
  !
  ! A by its entries at each iterate, or under a frozen construction
  ! the first step's. The agreement rho of the fall of |F|^2 with the
  ! model's, |F|^2 - |F + A p|^2, decides a trust region's step:
  ! below 1e-4, or a trial at which F is not a number, the step is
  ! refused, the radius narrowed to a quarter of its length and the
  ! shift raised; above three quarters, a step the radius bounded, its
  ! shift raised for its length or after a refusal, widens it twice. A
  ! pseudo-time's step is refused where F at the trial is not a number
  ! or ten times |F|, tau then quartered; otherwise tau grows by the
  ! fall of |F|. A line search with a merit solves its step once and
  ! halves alpha until the filter of the pairs (h, f) accepts the
  ! trial, at most its halvings. A shift that leaves the step longer
  ! than the radius, or the shifted system singular, is raised
  ! fourfold, from a thousandth of A's largest diagonal entry where it
  ! is zero. The iteration ends by the family's test of |F|, or at a
  ! step refused sixty times, or halved past the line search's
  ! halvings, stagnated at the iterate before it.
  !
  !      rho = (|F|^2 - |F(q + p)|^2) / (|F|^2 - |F + A p|^2)
  !
  !      trust region   rho < 1e-4      refused, r = |p|_M / 4
  !                     rho > 3/4       r = 2 r where the step was bounded
  !      pseudo-time    |F(q + p)| > 10 |F|   refused, tau = tau / 4
  !                     otherwise       tau = tau |F| / |F(q + p)|
  !      line search    the filter's pairs below 10^4 max(1, h_0) at
  !      with a merit   first; where h <= 10^-4 max(1, h_0) and
  !                     alpha fall^2.3 > h^1.1, f falls by 10^-4 alpha
  !                     fall; elsewhere h falls by 10^-5 h or f by
  !                     10^-5 h, and the filter takes the pair; each
  !                     fall less 10 epsilon of its reference value
  !===================================================================!

  subroutine controlled_solve(this, rhs, x, achieved, model, form, control)

    class(newton)       , intent(inout) :: this
    real(dp)            , intent(in)    :: rhs(:)
    real(dp)            , intent(inout) :: x(:)
    real(dp)            , intent(out)   :: achieved
    class(approximation), intent(in)    :: model
    class(operator_form), intent(in)    :: form
    class(step_control) , intent(inout) :: control

    type(stored_field), allocatable :: inputs(:), trial_inputs(:)
    type(stencil)                   :: shifted
    class(step_merit) , allocatable :: merit
    integer           , allocatable :: rows(:), columns(:), s_rows(:), s_columns(:)
    real(dp)          , allocatable :: weights(:), s_weights(:), y(:), residual(:), trial(:), trial_residual(:)
    real(dp)          , allocatable :: p(:), filter_h(:), filter_f(:)
    real(dp)                        :: initial, previous, mu, least, floor, length, predicted, actual, agreement
    real(dp)                        :: linear_achieved, reach, alpha, f, h, f_trial, h_trial, fall, slight
    real(dp), parameter             :: roundoff = 10.0_dp * epsilon(1.0_dp)
    ! the rise of f, of its own value, that a step of laws restated may
    ! leave, for along those laws f is flat to its evaluation alone
    real(dp), parameter             :: fall_roundoff = 1.0e-10_dp
    logical                         :: defined, refused, bounded, solved, accepted, switched
    integer                         :: it, attempt, halvings, at_zeros
    type(solve_result)              :: outcome
    integer           , allocatable :: eliminated(:)
    real(dp)          , allocatable :: right(:)
    logical                         :: projecting, united, regular, projection_solved, at_zero, by_fall, changed, every

    call this % unknowns_eliminated(size(x), eliminated, projecting, united, every)

    if (.not. form % entries()) error stop 'operation_newton: a trust region, a pseudo-time or a filter solves &
         &A + mu M by its entries, which the matrix-free form does not give'

    ! a line search's merit and halvings
    halvings = 0
    select type (control)
    type is (line_search)
       if (allocated(control % merit)) allocate(merit, source=control % merit)
       halvings = control % halvings
    end select

    call this % initialize_residual_history()
    projection_solved = .true.
    if (projecting) call this % begun(eliminated, rhs, x, control % convex, projection_solved)
    call this % evaluate(x, y, inputs)
    if (allocated(merit)) call this % restated_at(merit, x, y, inputs, changed)
    residual = y - rhs
    achieved = this % measured(residual)
    initial  = achieved
    this % scale = 0.0_dp

    ! the filter at first: every pair whose violation is below 10^4 the
    ! first's, and f may fall alone where the violation is below 10^-4
    ! of it (Wachter and Biegler)
    if (allocated(merit)) then
       call merit % measured(x, f, h)
       filter_h = [1.0e4_dp * max(1.0_dp, h)]
       filter_f = [-huge(1.0_dp)]
       slight   = 1.0e-4_dp * max(1.0_dp, h)
    end if
    if (verbosity >= 1) then
       print '(a)', ' step          |F|     |F|/|F0|          |p|           mu  r, tau, alpha          rho'
       print '(i5,es13.4)', 0, achieved
    end if
    if (allocated(this % observer)) call this % observer % observed(x, 0)
    if (this % terminated(achieved, 0)) return
    if (projecting .and. every) then
       call this % record_result(achieved, 0, merge(SOLVE_CONVERGED, SOLVE_STAGNATED, projection_solved))
       return
    end if

    defined = .false.
    allocate(p(size(x)))
    do it = 1, this % max_iterations

       call this % record_event(primal_loops)

       ! Where the merit restates laws of its own at each iterate, a step
       ! of laws it can ease that does not lower f is withdrawn, and solved
       ! again under the laws eased, until they are eased no further
       do
          by_fall = .false.
          if (allocated(merit)) by_fall = merit % by_fall()

          ! A by its entries at the iterate, or under a frozen construction
          ! the first step's. A secant's is formed at the iterate too: its
          ! update is of an A solved against without a shift
          if (.not. defined .or. model % formed_at_each_iterate() .or. model % updated_by_each_step()) then
             call this % action % explicit_jacobian(this % graph, this % action % bind(inputs), 1, rows, columns, &
                  & weights, defined)
             if (.not. defined) error stop 'operation_newton: a trust region, a pseudo-time or a filter solves &
                  &A + mu M by its entries, which the statement does not give'
          end if

          ! the shift: the control's, at least the least that makes A + mu M
          ! positive definite on M's rows where the step is a minimization's
          least = 0.0_dp
          if (control % convex) least = this % convexity_shift(rows, columns, weights)
          select type (control)
          type is (pseudo_time)
             mu = max(1.0_dp / control % tau, control % shift, least)
          class default
             mu = max(control % shift, least)
          end select
          floor = 1.0e-3_dp * max(1.0e-12_dp, maxval(abs(weights), mask=rows == columns))

          previous = achieved
          refused  = .true.
          bounded  = .false.
          solved   = .false.
          alpha    = 1.0_dp
          ! at_zero, the trial with x_E at the zero of F_E, and at_zeros, the
          ! trials so refused, each followed by the linear one's, no halving
          at_zero  = projecting
          at_zeros = 0
          do attempt = 1, 60
             ! the step against the shifted entries; a line search with a
             ! merit solves it once and halves it
             if (.not. solved) then
                call this % shifted_entries(rows, columns, weights, mu, control % regularization, s_rows, s_columns, &
                     & s_weights)
                right   = -residual
                regular = .true.
                if (united) call this % own_rows_united(eliminated, s_rows, s_columns, s_weights, regular)
                if (united .and. regular) call this % own_right_side(eliminated, right)
                jacobians_formed = jacobians_formed + 1
                shifted = stencil(s_rows, s_columns, s_weights, spread(0.0_dp, 1, this % num_unknowns), 'shifted jacobian')
                call shifted % versioned(jacobians_formed)
                this % inner % distribution = this % distribution
                call this % inner % state(shifted, shifted % pattern, this % unknown_domain, this % num_unknowns, &
                     & num_components = this % num_components, coupling = shifted % pattern)
                if (control % forcing > 0.0_dp) then
                   this % inner % tolerance = control % forcing
                   this % inner % criterion = relative
                end if
                p = 0.0_dp
                call this % inner % solve(right, p, linear_achieved)
                call this % distribution % gather(p)
                outcome = this % inner % result()
                if (outcome % failed() .or. .not. ieee_is_finite(linear_achieved)) then
                   mu = max(4.0_dp * mu, floor)
                   cycle
                end if
                length = this % metric_length(p)
                if (allocated(merit)) then
                   solved = .true.
                   call merit % measured(x, f, h)
                   fall = merit % foretold(x, p)
                end if
             end if
             ! a step longer than the radius: the shift raised
             select type (control)
             type is (trust_region)
                if (length > control % radius) then
                   mu = max(4.0_dp * mu, floor)
                   bounded = .true.
                   cycle
                end if
             end select
             ! the trial
             trial = x + alpha * p
             projection_solved = .true.
             if (at_zero) call this % projected(eliminated, rhs, trial, control % convex, projection_solved)
             call this % evaluate(trial, y, trial_inputs)
             trial_residual = y - rhs
             ! a nonlinear elimination's point not solved for: the linear one's
             if (at_zero .and. .not. (projection_solved .and. all(ieee_is_finite(trial_residual)))) then
                at_zero  = .false.
                at_zeros = at_zeros + 1
                cycle
             end if
             ! a trial at which F is not a number, a statement not defined
             ! there: refused before it is measured
             if (.not. all(ieee_is_finite(trial_residual))) then
                at_zero = projecting
                select type (control)
                type is (trust_region)
                   control % radius = length / 4.0_dp
                   mu = max(4.0_dp * mu, floor)
                   bounded = .true.
                type is (pseudo_time)
                   control % tau = control % tau / 4.0_dp
                   mu = max(1.0_dp / control % tau, mu)
                class default
                   if (allocated(merit)) then
                      if (by_fall .or. attempt - at_zeros > halvings) exit
                      alpha = alpha / 2.0_dp
                   else
                      mu = max(4.0_dp * mu, floor)
                   end if
                end select
                cycle
             end if
             achieved = this % measured(trial_residual)

             ! a line search with a merit: the trial below each of the
             ! filter's pairs in h or in f; where the violation is slight and
             ! the fall of f foretold outweighs it, f falls by a part of it,
             ! and elsewhere h or f falls against the iterate, each fall less
             ! ten units of round-off of its reference value, so that near
             ! the zero of F a fall below the round-off of f or h does not
             ! refuse the step (Wachter and Biegler)
             if (allocated(merit)) then
                call merit % measured(trial, f_trial, h_trial)
                accepted = all(h_trial < filter_h .or. f_trial < filter_f)
                switched = h <= slight .and. fall > 0.0_dp .and. alpha * fall**2.3_dp > h**1.1_dp
                if (by_fall) then
                   accepted = accepted .and. f_trial <= f - 1.0e-4_dp * max(fall, 0.0_dp) + fall_roundoff * abs(f)
                else if (switched) then
                   accepted = accepted .and. f_trial <= f - 1.0e-4_dp * alpha * fall + roundoff * abs(f)
                else
                   accepted = accepted .and. ((h > 0.0_dp .and. h_trial <= (1.0_dp - 1.0e-5_dp) * h + roundoff * h) &
                        & .or. f_trial <= f - 1.0e-5_dp * h + roundoff * abs(f))
                end if
                ! the trial at verbosity 2: alpha, f and h there and at the
                ! iterate, the fall foretold, the switch and the acceptance
                if (verbosity >= 2) print '(a, i3, 6es13.4, 2l2)', '   trial', attempt, alpha, f_trial, &
                     & h_trial, f, h, fall, switched, accepted
                if (.not. accepted .and. at_zero) then
                   at_zero  = .false.
                   at_zeros = at_zeros + 1
                   cycle
                end if
                if (.not. accepted) then
                   if (by_fall .or. attempt - at_zeros > halvings) exit
                   alpha   = alpha / 2.0_dp
                   at_zero = projecting
                   cycle
                end if
                if (.not. (switched .or. by_fall)) then
                   filter_h = [filter_h, (1.0_dp - 1.0e-5_dp) * h]
                   filter_f = [filter_f, f - 1.0e-5_dp * h]
                end if
                length    = alpha * length
                reach     = alpha
                agreement = 0.0_dp
                if (fall > 0.0_dp) agreement = (f - f_trial) / (alpha * fall)
                refused = .false.
                exit
             end if

             ! the agreement of the fall of |F|^2 with the model's
             predicted = previous**2 - this % measured(residual + this % product_of(rows, columns, weights, p))**2
             actual    = previous**2 - achieved**2
             agreement = 0.0_dp
             if (predicted > 0.0_dp) agreement = actual / predicted
             ! the trial at verbosity 2: mu, |p|_M, |F| there, the fall of
             ! |F|^2 foretold and rho
             if (verbosity >= 2) print '(a, i3, 5es13.4)', '   trial', attempt, mu, length, achieved, predicted, agreement
             if (at_zero .and. .not. (agreement > 1.0e-4_dp)) then
                at_zero  = .false.
                at_zeros = at_zeros + 1
                cycle
             end if
             select type (control)
             type is (trust_region)
                if (.not. agreement > 1.0e-4_dp) then
                   at_zero = projecting
                   control % radius = length / 4.0_dp
                   mu = max(4.0_dp * mu, floor)
                   bounded = .true.
                   cycle
                end if
                call control % widened(agreement, bounded)
                reach = control % radius
             type is (pseudo_time)
                if (.not. achieved <= 10.0_dp * previous) then
                   at_zero = projecting
                   control % tau = control % tau / 4.0_dp
                   mu = max(1.0_dp / control % tau, mu)
                   cycle
                end if
                call control % relaxed(previous, achieved)
                reach = control % tau
             class default
                reach = 0.0_dp
             end select
             refused = .false.
             exit
          end do
          if (.not. (refused .and. by_fall)) exit
          if (.not. merit % eased(x)) exit
          call this % evaluate(x, y, inputs)
          residual = y - rhs
          achieved = this % measured(residual)
          defined  = .false.
       end do
       if (refused) then
          achieved = previous
          call this % record_result(achieved, it - 1, SOLVE_STAGNATED)
          return
       end if
       if (projecting .and. .not. at_zero) call this % taken_linearly()

       x        = trial
       residual = trial_residual
       inputs   = trial_inputs
       if (allocated(merit)) then
          call this % restated_at(merit, x, y, inputs, changed)
          if (changed) then
             residual = y - rhs
             achieved = this % measured(residual)
          end if
       end if
       if (verbosity >= 1) print '(i5,6es13.4)', it, achieved, achieved / max(initial, tiny(1.0_dp)), &
            & length, mu, reach, agreement
       if (allocated(this % observer)) call this % observer % observed(x, it)
       if (this % terminated(achieved, it)) return

    end do

  end subroutine controlled_solve

  !===================================================================!
  ! Has the merit state its laws again at the iterate x, where F was
  ! evaluated, and evaluates F there under them; again where the merit
  ! moved x, along which its f does not change. changed is false where
  ! the merit has no laws of its own, and nothing is evaluated.
  !===================================================================!

  subroutine restated_at(this, merit, x, y, inputs, changed)

    class(newton)                  , intent(inout) :: this
    class(step_merit)              , intent(inout) :: merit
    real(dp)                       , intent(inout) :: x(:)
    real(dp)          , allocatable, intent(inout) :: y(:)
    type(stored_field), allocatable, intent(inout) :: inputs(:)
    logical                        , intent(out)   :: changed

    logical :: moved

    do
       call merit % restated(x, changed, moved)
       if (.not. changed) return
       call this % evaluate(x, y, inputs)
       if (.not. moved) return
    end do

  end subroutine restated_at

  !===================================================================!
  ! The laws of a merit that states none of its own: unchanged at every
  ! iterate, never eased, and each trial accepted by the filter
  !===================================================================!

  subroutine merit_unchanged(this, x, changed, moved)

    class(step_merit), intent(inout) :: this
    real(dp)         , intent(inout) :: x(:)
    logical          , intent(out)   :: changed, moved

    associate (u1 => this, u2 => x); end associate
    changed = .false.
    moved   = .false.

  end subroutine merit_unchanged

  logical function merit_not_eased(this, x) result(eased)

    class(step_merit), intent(inout) :: this
    real(dp)         , intent(inout) :: x(:)

    associate (u1 => this, u2 => x); end associate
    eased = .false.

  end function merit_not_eased

  logical function merit_by_filter(this) result(by_fall)

    class(step_merit), intent(in) :: this

    associate (u1 => this); end associate
    by_fall = .false.

  end function merit_by_filter

  !===================================================================!
  ! Returns the entries of A + mu M - delta P: A's, M's times mu, the
  ! identity's where M is not stated, and minus delta on the diagonal
  ! of each row of a multiplier
  !===================================================================!

  subroutine shifted_entries(this, rows, columns, weights, mu, delta, s_rows, s_columns, s_weights)

    class(newton)        , intent(in)  :: this
    integer              , intent(in)  :: rows(:), columns(:)
    real(dp)             , intent(in)  :: weights(:), mu, delta
    integer , allocatable, intent(out) :: s_rows(:), s_columns(:)
    real(dp), allocatable, intent(out) :: s_weights(:)

    integer :: n, k

    s_rows    = rows
    s_columns = columns
    s_weights = weights
    if (mu /= 0.0_dp) then
       if (allocated(this % metric_rows)) then
          s_rows    = [s_rows, this % metric_rows]
          s_columns = [s_columns, this % metric_columns]
          s_weights = [s_weights, mu * this % metric_weights]
       else
          n         = this % num_unknowns * this % num_components
          s_rows    = [s_rows, (k, k = 1, n)]
          s_columns = [s_columns, (k, k = 1, n)]
          s_weights = [s_weights, spread(mu, 1, n)]
       end if
    end if
    if (delta /= 0.0_dp .and. allocated(this % multiplier_rows)) then
       s_rows    = [s_rows, this % multiplier_rows]
       s_columns = [s_columns, this % multiplier_rows]
       s_weights = [s_weights, spread(-delta, 1, size(this % multiplier_rows))]
    end if

  end subroutine shifted_entries

  !===================================================================!
  ! Returns the least shift mu under which A + mu M is positive
  ! definite on the rows of M along the laws that bind, its symmetric
  ! part read: zero where it already is, and otherwise from a
  ! thousandth of its largest diagonal entry there, raised fourfold
  ! until its factor by Cholesky exists. The laws that bind are the
  ! rows of the multipliers whose entry in their own multiplier is at
  ! most a half: an equality's, zero, and an inequality's by phi where
  ! its multiplier is the larger part of its length. The model of the
  ! step is then convex on the null space Z of their rows B in the
  ! columns of M,
  !
  !      Z' (H + mu M) Z  positive definite,
  !
  ! tested as P (H + mu M) P + Q' Q, Q an orthonormal basis of the
  ! rows of B and P = I - Q' Q. Where no row of a multiplier is
  ! stated, it is tested on the whole of the rows of M.
  !===================================================================!

  real(dp) function convexity_shift(this, rows, columns, weights) result(shift)

    class(newton), intent(in) :: this
    integer      , intent(in) :: rows(:), columns(:)
    real(dp)     , intent(in) :: weights(:)

    real(dp), allocatable :: block(:,:), metric(:,:), basis(:,:), law(:), projector(:,:), range(:,:)
    integer , allocatable :: place(:), on(:)
    real(dp)              :: stated
    integer               :: n, k, i, j, attempt, r, bound

    n = this % num_unknowns * this % num_components
    allocate(place(n), source=0)
    if (allocated(this % metric_rows)) then
       on = pack([(k, k = 1, n)], [(any(this % metric_rows == k), k = 1, n)])
    else
       on = [(k, k = 1, n)]
    end if
    do i = 1, size(on)
       place(on(i)) = i
    end do
    allocate(block(size(on), size(on)), metric(size(on), size(on)), source=0.0_dp)
    do k = 1, size(rows)
       if (place(rows(k)) > 0 .and. place(columns(k)) > 0) &
            & block(place(rows(k)), place(columns(k))) = block(place(rows(k)), place(columns(k))) + weights(k)
    end do
    if (allocated(this % metric_rows)) then
       do k = 1, size(this % metric_rows)
          metric(place(this % metric_rows(k)), place(this % metric_columns(k))) = &
               & metric(place(this % metric_rows(k)), place(this % metric_columns(k))) + this % metric_weights(k)
       end do
    else
       do i = 1, size(on)
          metric(i, i) = 1.0_dp
       end do
    end if

    ! the rows of the laws that bind, in the columns of M, made
    ! orthonormal one by one, a row dependent on those before dropped
    bound = 0
    r     = 0
    if (allocated(this % multiplier_rows)) r = size(this % multiplier_rows)
    allocate(basis(r, size(on)), law(size(on)), source=0.0_dp)
    if (allocated(this % multiplier_rows)) then
       do i = 1, size(this % multiplier_rows)
          r = this % multiplier_rows(i)
          if (abs(sum(weights, mask=rows == r .and. columns == r)) > 0.5_dp) cycle
          law = 0.0_dp
          do k = 1, size(rows)
             if (rows(k) == r .and. place(columns(k)) > 0) law(place(columns(k))) = law(place(columns(k))) + weights(k)
          end do
          stated = norm2(law)
          if (.not. stated > 0.0_dp) cycle
          do attempt = 1, 2
             do j = 1, bound
                law = law - dot_product(basis(j, :), law) * basis(j, :)
             end do
          end do
          if (.not. norm2(law) > 1.0e-10_dp * stated) cycle
          bound = bound + 1
          basis(bound, :) = law / norm2(law)
       end do
    end if
    range     = matmul(transpose(basis(1:bound, :)), basis(1:bound, :))
    projector = -range
    do i = 1, size(on)
       projector(i, i) = projector(i, i) + 1.0_dp
    end do

    shift = 0.0_dp
    if (positive_definite(matmul(projector, matmul(block, projector)) + range)) return
    shift = 1.0e-3_dp * max(1.0_dp, maxval(abs([(block(i, i), i = 1, size(on))])))
    do attempt = 1, 60
       if (positive_definite(matmul(projector, matmul(block + shift * metric, projector)) + range)) return
       shift = 4.0_dp * shift
    end do

  end function convexity_shift

  !===================================================================!
  ! Returns the length of a step in the metric M, sqrt(p' M p), or its
  ! Euclidean length where M is not stated
  !===================================================================!

  real(dp) function metric_length(this, p) result(length)

    class(newton), intent(in) :: this
    real(dp)     , intent(in) :: p(:)

    integer :: k

    if (.not. allocated(this % metric_rows)) then
       length = this % norm(p)
       return
    end if
    length = 0.0_dp
    do k = 1, size(this % metric_rows)
       length = length + p(this % metric_rows(k)) * this % metric_weights(k) * p(this % metric_columns(k))
    end do
    length = sqrt(max(length, 0.0_dp))

  end function metric_length

  !===================================================================!
  ! Returns A p, A by its entries
  !===================================================================!

  function product_of(this, rows, columns, weights, p) result(ap)

    class(newton), intent(in) :: this
    integer      , intent(in) :: rows(:), columns(:)
    real(dp)     , intent(in) :: weights(:), p(:)
    real(dp)                  :: ap(size(p))

    integer :: k

    associate (u1 => this); end associate
    ap = 0.0_dp
    do k = 1, size(rows)
       ap(rows(k)) = ap(rows(k)) + weights(k) * p(columns(k))
    end do

  end function product_of

  !===================================================================!
  ! Returns whether h is positive definite, its symmetric part read:
  ! its factor by Cholesky exists
  !===================================================================!

  pure logical function positive_definite(h)

    real(dp), intent(in) :: h(:,:)

    real(dp) :: l(size(h, 1), size(h, 1)), s
    integer  :: i, j

    l = 0.0_dp
    positive_definite = .false.
    do j = 1, size(h, 1)
       s = h(j, j) - sum(l(j, 1:j - 1)**2)
       if (.not. s > 0.0_dp) return
       l(j, j) = sqrt(s)
       do i = j + 1, size(h, 1)
          l(i, j) = ((h(i, j) + h(j, i)) / 2.0_dp - sum(l(i, 1:j - 1) * l(j, 1:j - 1))) / l(j, j)
       end do
    end do
    positive_definite = .true.

  end function positive_definite

  !===================================================================!
  ! Returns the unknowns eliminated of the n of a solve, in ascending
  ! order, none where every unknown is stepped; projecting, whether they
  ! are solved at each point; united, whether the caller declared them,
  ! so that their rows are read by the inverse of their own block
  ! (own_rows_united), the form the complement eliminates; and every,
  ! whether they are all the unknowns there are. The flags of the
  ! complement are set for unknowns declared, and are otherwise the ones
  ! its pairing set.
  !
  ! Over rows cut on the images n is the part's count, its halo included,
  ! the unknowns declared are numbered in the whole, and their places are
  ! those of the whole, the same on every image. The step is solved for
  ! every unknown, by an inner minimizer that solves the parts.
  !
  ! Invalid input: an unknown declared outside the solve's or twice; none
  ! declared and no tying rows paired; every unknown declared to a linear
  ! elimination; over rows cut, none declared, or the complement, which
  ! reads whole rows.
  !===================================================================!

  subroutine unknowns_eliminated(this, n, eliminated, projecting, united, every)

    class(newton)       , intent(inout) :: this
    integer             , intent(in)    :: n
    integer, allocatable, intent(out)   :: eliminated(:)
    logical             , intent(out)   :: projecting, united, every

    integer, allocatable :: numbers(:), place_whole(:)
    logical, allocatable :: flag(:), marked(:)
    integer              :: i, count_whole
    logical              :: cut

    allocate(eliminated(0))
    projecting = .false.
    united     = .false.
    every      = .false.
    this % num_eliminated     = 0
    this % elimination_solves = 0
    this % linear_steps       = 0
    this % whole_steps        = 0
    if (.not. allocated(this % eliminating)) return
    if (.not. this % eliminating % by_complement()) return
    projecting = this % eliminating % solved_at_each_point()

    ! each unknown's number in the whole, and the count of the whole
    cut         = .not. this % distribution % identity
    numbers     = [(i, i = 1, n)]
    count_whole = n
    if (cut) then
       count_whole = size(this % distribution % assembled(spread(0.0_dp, 1, n)))
       if (count_whole /= n .or. allocated(this % distribution % whole_index)) then
          numbers = nint(this % distribution % restriction([(real(i, dp), i = 1, count_whole)]))
       end if
    end if

    ! the unknowns declared, or the flags the pairing set
    if (allocated(this % eliminating % unknowns)) then
       associate (declared => this % eliminating % unknowns)
         if (size(declared) < 1) error stop 'operation_newton: an elimination declares an unknown at least'
         if (any(declared < 1) .or. any(declared > count_whole)) error stop 'operation_newton: an unknown declared to &
              &an elimination is one of the statement''s'
         allocate(marked(count_whole), source=.false.)
         marked(declared) = .true.
         if (count(marked) /= size(declared)) error stop 'operation_newton: an unknown is declared to an &
              &elimination once'
       end associate
       flag = marked(numbers)
    end if
    select type (inner => this % inner)
    type is (elimination)
       if (cut) error stop 'operation_newton: the complement reads whole rows; over rows cut on the images the step is &
            &solved for every unknown, by a minimizer of the parts'
       if (allocated(flag)) then
          inner % eliminated = flag
          united = .true.
       else
          if (.not. allocated(inner % eliminated)) error stop 'operation_newton: an elimination that declares no &
               &unknown is paired with rows that state their tying ones'
          flag   = inner % eliminated
          marked = flag
       end if
    class default
       if (.not. cut) error stop 'operation_newton: an elimination solves the step by the complement of &
            &operation_elimination'
       if (.not. allocated(flag)) error stop 'operation_newton: over rows cut on the images an elimination declares &
            &its unknowns'
    end select
    every = all(marked)
    if (every .and. .not. projecting) error stop 'operation_newton: a linear elimination leaves the step an unknown &
         &at least'

    ! their places, ascending in the numbers of the whole
    eliminated             = pack([(i, i = 1, n)], flag)
    this % num_eliminated  = count(marked)
    allocate(place_whole(count_whole), source=0)
    place_whole(pack([(i, i = 1, count_whole)], marked)) = [(i, i = 1, this % num_eliminated)]
    this % place = place_whole(numbers)

  end subroutine unknowns_eliminated

  !===================================================================!
  ! Returns the entries of a vector at the unknowns eliminated, in the
  ! order of their places: over the images, each the entry of the image
  ! that owns it
  !===================================================================!

  function rows_eliminated(this, y) result(r)

    class(newton), intent(in) :: this
    real(dp)     , intent(in) :: y(:)
    real(dp), allocatable     :: r(:)

    integer :: i

    allocate(r(this % num_eliminated), source=0.0_dp)
    do i = 1, this % distribution % num_owned(size(y))
       if (this % place(i) > 0) r(this % place(i)) = y(i)
    end do
    call this % distribution % summed(r)

  end function rows_eliminated

  !===================================================================!
  ! Reads the rows of the unknowns eliminated by the inverse of their
  ! own block,
  !
  !      [ A_EK  A_EE ]  ->  [ A_EE^-1 A_EK   I ],
  !
  ! the unit block the complement of operation_elimination is stated on,
  ! whatever the couplings among them. Where the block is singular to
  ! half the digits regular is false, the rows are left as they are and
  ! the complement's flags cleared, so that it solves for every unknown.
  ! The factors are stored for the right sides (own_right_side).
  !===================================================================!

  subroutine own_rows_united(this, eliminated, rows, columns, weights, regular)

    class(newton)        , intent(inout) :: this
    integer              , intent(in)    :: eliminated(:)
    integer , allocatable, intent(inout) :: rows(:), columns(:)
    real(dp), allocatable, intent(inout) :: weights(:)
    logical              , intent(out)   :: regular

    real(dp), allocatable :: own(:,:), united(:)
    integer , allocatable :: place(:)
    logical , allocatable :: others(:)
    integer               :: n, e, j, k

    n = this % num_unknowns
    allocate(place(n), source=0)
    place(eliminated) = [(e, e = 1, size(eliminated))]
    allocate(own(size(eliminated), n), source=0.0_dp)
    do k = 1, size(rows)
       if (place(rows(k)) > 0) own(place(rows(k)), columns(k)) = own(place(rows(k)), columns(k)) + weights(k)
    end do
    call this % own_block % factorise(own(:, eliminated), half_digits, equilibrated=.true.)
    regular = .not. this % own_block % singular()
    select type (inner => this % inner)
    type is (elimination)
       inner % eliminated = place > 0 .and. regular
    end select
    if (.not. regular) then
       this % whole_steps = this % whole_steps + 1
       return
    end if
    others    = place(rows) == 0
    rows    = [pack(rows, others), eliminated]
    columns = [pack(columns, others), eliminated]
    weights = [pack(weights, others), spread(1.0_dp, 1, size(eliminated))]
    do j = 1, n
       if (place(j) > 0) cycle
       if (all(own(:, j) == 0.0_dp)) cycle
       call this % own_block % substitute(own(:, j), united, .false.)
       rows    = [rows, eliminated]
       columns = [columns, spread(j, 1, size(eliminated))]
       weights = [weights, united]
    end do

  end subroutine own_rows_united

  !===================================================================!
  ! Reads the right side of the unknowns eliminated by the inverse of
  ! their own block, as their rows are
  !===================================================================!

  subroutine own_right_side(this, eliminated, b)

    class(newton), intent(in)    :: this
    integer      , intent(in)    :: eliminated(:)
    real(dp)     , intent(inout) :: b(:)

    real(dp), allocatable :: united(:)

    call this % own_block % substitute(b(eliminated), united, .false.)
    b(eliminated) = united

  end subroutine own_right_side

  !===================================================================!
  ! Solves the rows F_E of the unknowns eliminated for them, the others
  ! as they are in x,
  !
  !      A_EE d = -F_E,      x_E <- x_E + alpha d,
  !
  ! to the rounding of the terms the rows sum, or a tenth of an absolute
  ! tolerance where that is larger: once where F_E is linear in x_E, and
  ! again until it is zero where it is not, alpha halved until |F_E|
  ! falls. With convex, A_EE is shifted by the least that makes it
  ! positive definite along the laws among the rows that bind, as the
  ! step's own system is (convexity_shift). solved is false where the
  ! block A_EE is singular to half the digits at the point begun from,
  ! which is then left as it is, the steps do not decrease |F_E| above the rounding
  ! of its evaluation, or fifty do not reach its zero. Each solve is
  ! counted in elimination_solves. The elimination's tolerance, where it
  ! states one, ends the solve at that part of the terms. Over the images
  ! the block and F_E are the whole's, so that every image takes the same
  ! d, and x_E at the halo moves with its owner's. Invalid input: a convex
  ! step over rows cut, whose shift reads the whole metric.
  !===================================================================!

  subroutine projected(this, eliminated, rhs, x, convex, solved)

    class(newton), intent(inout) :: this
    integer      , intent(in)    :: eliminated(:)
    real(dp)     , intent(in)    :: rhs(:)
    real(dp)     , intent(inout) :: x(:)
    logical      , intent(in)    :: convex
    logical      , intent(out)   :: solved

    type(newton)                    :: within
    type(dense_factorisation)       :: factors
    type(stored_field), allocatable :: inputs(:), trial_inputs(:)
    integer           , allocatable :: rows(:), columns(:), s_rows(:), s_columns(:), at(:)
    real(dp)          , allocatable :: weights(:), s_weights(:), y(:), r(:), terms(:), d(:), trial(:), block(:,:), own(:,:)
    real(dp)                        :: previous, achieved, first, alpha, mu
    integer                         :: ne, k, count, halving

    if (convex .and. .not. this % distribution % identity) error stop 'operation_newton: a convex step of the unknowns &
         &eliminated reads the whole metric, which rows cut on the images do not give'
    ne = this % num_eliminated

    ! the metric and the rows of multipliers among the unknowns
    ! eliminated, which the shift of their block reads
    within % num_unknowns = ne
    if (allocated(this % metric_rows)) then
       at = pack([(k, k = 1, size(this % metric_rows))], this % place(this % metric_rows) > 0 .and. &
            & this % place(this % metric_columns) > 0)
       within % metric_rows    = this % place(this % metric_rows(at))
       within % metric_columns = this % place(this % metric_columns(at))
       within % metric_weights = this % metric_weights(at)
    end if
    if (allocated(this % multiplier_rows)) then
       within % multiplier_rows = pack(this % place(this % multiplier_rows), this % place(this % multiplier_rows) > 0)
    end if

    solved = .false.
    count  = 0
    call this % evaluate(x, y, inputs)
    r = this % rows_eliminated(y - rhs)
    if (all(ieee_is_finite(r))) then
       achieved = norm2(r)
       first    = achieved
       do
          ! the rows' own block at x, and the terms they sum: by the
          ! entries, or by products where they are not formed
          call this % own_block_read(inputs, x, rows, columns, weights, terms)
          terms = terms + abs(this % rows_eliminated(rhs))
          solved = achieved <= max(100.0_dp * epsilon(1.0_dp), this % eliminating % tolerance) * norm2(terms)
          if (this % criterion == absolute) solved = solved .or. achieved <= 0.1_dp * this % tolerance
          if (solved .or. count == 50) exit

          ! the step of the unknowns eliminated
          mu = 0.0_dp
          if (count == 0) then
             own = spread(spread(0.0_dp, 1, ne), 2, ne)
             do k = 1, size(rows)
                own(rows(k), columns(k)) = own(rows(k), columns(k)) + weights(k)
             end do
             call factors % factorise(own, half_digits, equilibrated=.true.)
             if (factors % singular()) exit
          end if
          if (convex) mu = within % convexity_shift(rows, columns, weights)
          call within % shifted_entries(rows, columns, weights, mu, 0.0_dp, s_rows, s_columns, s_weights)
          if (allocated(block)) deallocate(block)
          allocate(block(ne, ne), source=0.0_dp)
          do k = 1, size(s_rows)
             block(s_rows(k), s_columns(k)) = block(s_rows(k), s_columns(k)) + s_weights(k)
          end do
          call factors % factorise(block, 10.0_dp * epsilon(1.0_dp), equilibrated=.true.)
          if (factors % singular()) exit
          call factors % substitute(-r, d, .false.)
          count = count + 1

          ! taken by the fraction that decreases |F_E|
          previous = achieved
          alpha    = 1.0_dp
          do halving = 0, 20
             trial = x
             trial(eliminated) = x(eliminated) + alpha * d(this % place(eliminated))
             call this % evaluate(trial, y, trial_inputs)
             r = this % rows_eliminated(y - rhs)
             achieved = huge(1.0_dp)
             if (all(ieee_is_finite(r))) achieved = norm2(r)
             if (achieved <= (1.0_dp - 1.0e-4_dp * alpha) * previous) exit
             alpha = alpha / 2.0_dp
          end do
          if (.not. achieved <= (1.0_dp - 1.0e-4_dp * alpha) * previous) then
             ! no fraction decreases it: the rounding of its evaluation,
             ! or no zero along the steps
             achieved = previous
             solved   = previous <= half_digits * first
             exit
          end if
          x      = trial
          inputs = trial_inputs
       end do
    end if
    this % elimination_solves = this % elimination_solves + count
    if (verbosity >= 1) print '(a, i0, a, es10.3, a)', '   the unknowns eliminated: ', count, ' solves, |F_E| ', &
         & achieved, merge('       ', ', short', solved)

  end subroutine projected

  !===================================================================!
  ! Returns the own block A_EE of the unknowns eliminated at the inputs,
  ! as triples in the numbering of their places, and the sum of the
  ! magnitudes of the terms of each of their rows,
  !
  !      by the entries     sum over c of |A(r, c) x(c)|
  !      by products        sum over c in E of |A(r, c) x(c)|
  !                         + |A_E x - A_EE x_E|
  !
  ! The columns of the block are products of A, as many as the unknowns
  ! eliminated, where the statement gives no entries, the form is
  ! matrix-free or an unknown has several components. Over the images
  ! each adds the entries of the rows it owns.
  !===================================================================!

  subroutine own_block_read(this, inputs, x, rows, columns, weights, terms)

    class(newton)        , intent(in)  :: this
    type(stored_field)   , intent(in)  :: inputs(:)
    real(dp)             , intent(in)  :: x(:)
    integer , allocatable, intent(out) :: rows(:), columns(:)
    real(dp), allocatable, intent(out) :: weights(:), terms(:)

    type(linearization)   :: linearized
    real(dp), allocatable :: own(:,:), y(:), x_own(:)
    logical , allocatable :: read(:)
    integer               :: i, j, k, ne, owned
    logical               :: defined

    ne = this % num_eliminated
    allocate(terms(ne), source=0.0_dp)
    defined = .false.
    if (.not. this % products_alone .and. this % num_components == 1) then
       call this % action % explicit_jacobian(this % graph, this % action % bind(inputs), 1, rows, columns, weights, defined)
    end if
    if (defined) then
       owned = this % distribution % num_owned(size(x))
       read  = this % place(rows) > 0 .and. rows <= owned
       do k = 1, size(rows)
          if (read(k)) terms(this % place(rows(k))) = terms(this % place(rows(k))) + abs(weights(k) * x(columns(k)))
       end do
       read    = read .and. this % place(columns) > 0
       rows    = this % place(pack(rows, read))
       columns = this % place(pack(columns, read))
       weights = pack(weights, read)
       if (this % distribution % identity) return
       call this % distribution % summed(terms)
       allocate(own(ne, ne), source=0.0_dp)
       do k = 1, size(rows)
          own(rows(k), columns(k)) = own(rows(k), columns(k)) + weights(k)
       end do
       call this % distribution % summed(own)
    else
       linearized = jacobian_of(this % action, this % action % argument(1))
       call linearized % freeze(inputs)
       allocate(own(ne, ne))
       do j = 1, ne
          call product_along(merge(1.0_dp, 0.0_dp, this % place == j), y)
          own(:, j) = this % rows_eliminated(y)
       end do
       call product_along(x, y)
       x_own = this % rows_eliminated(x)
       terms = abs(this % rows_eliminated(y) - matmul(own, x_own)) + matmul(abs(own), abs(x_own))
    end if
    rows    = [((i, i = 1, ne), j = 1, ne)]
    columns = [((j, i = 1, ne), j = 1, ne)]
    weights = reshape(own, [ne * ne])

  contains

    ! A v at the inputs
    subroutine product_along(v, av)
      real(dp), intent(in)               :: v(:)
      real(dp), allocatable, intent(out) :: av(:)
      type(typed_field_domain)           :: unknowns
      type(stored_field)                 :: given(1)
      class(field), allocatable          :: image
      unknowns = typed_field_domain(this % unknown_domain, this % num_unknowns, this % num_components)
      given(1) = unknowns % direction(v)
      call linearized % apply(this % graph, linearized % bind(given), image)
      call image % real_vector(av)
    end subroutine product_along

  end subroutine own_block_read

  !===================================================================!
  ! Begins a nonlinear elimination from the estimate x: the unknowns
  ! eliminated solved for from it, and x replaced by the point they give
  ! only where |F| there is not above |F| at the estimate
  !===================================================================!

  subroutine begun(this, eliminated, rhs, x, convex, solved)

    class(newton), intent(inout) :: this
    integer      , intent(in)    :: eliminated(:)
    real(dp)     , intent(in)    :: rhs(:)
    real(dp)     , intent(inout) :: x(:)
    logical      , intent(in)    :: convex
    logical      , intent(out)   :: solved

    type(stored_field), allocatable :: inputs(:)
    real(dp)          , allocatable :: y(:), point(:)
    real(dp)                        :: stated, given

    call this % evaluate(x, y, inputs)
    stated = this % norm(y - rhs)
    point  = x
    call this % projected(eliminated, rhs, point, convex, solved)
    if (.not. solved) return
    call this % evaluate(point, y, inputs)
    given  = this % norm(y - rhs)
    if (given <= stated) then
       x = point
    else if (verbosity >= 1) then
       print '(a, 2(es10.3, a))', '   the iteration begins from the estimate as stated, |F| ', stated, ' against ', &
            & given, ' with the unknowns eliminated solved for'
    end if

  end subroutine begun

  !===================================================================!
  ! Counts a step of a nonlinear elimination taken by the linear one, in
  ! linear_steps, and prints it at verbosity 1
  !===================================================================!

  subroutine taken_linearly(this)

    class(newton), intent(inout) :: this

    this % linear_steps = this % linear_steps + 1
    if (verbosity >= 1) print '(a)', '   the step taken by the linear elimination'

  end subroutine taken_linearly

  !===================================================================!
  ! Return whether each elimination steps by the complement, whether it
  ! solves its unknowns at each point, and its name
  !===================================================================!

  pure logical function none_by_complement(this) result(does)

    class(no_elimination), intent(in) :: this

    associate (u1 => this); end associate
    does = .false.

  end function none_by_complement

  pure logical function none_solved(this) result(does)

    class(no_elimination), intent(in) :: this

    associate (u1 => this); end associate
    does = .false.

  end function none_solved

  pure function none_name(this) result(name)

    class(no_elimination), intent(in) :: this
    character(len=:), allocatable :: name

    associate (u1 => this); end associate
    name = 'none'

  end function none_name

  pure logical function linear_by_complement(this) result(does)

    class(linear_elimination), intent(in) :: this

    associate (u1 => this); end associate
    does = .true.

  end function linear_by_complement

  pure logical function linear_solved(this) result(does)

    class(linear_elimination), intent(in) :: this

    associate (u1 => this); end associate
    does = .false.

  end function linear_solved

  pure function linear_name(this) result(name)

    class(linear_elimination), intent(in) :: this
    character(len=:), allocatable :: name

    associate (u1 => this); end associate
    name = 'linear'

  end function linear_name

  pure logical function nonlinear_by_complement(this) result(does)

    class(nonlinear_elimination), intent(in) :: this

    associate (u1 => this); end associate
    does = .true.

  end function nonlinear_by_complement

  pure logical function nonlinear_solved(this) result(does)

    class(nonlinear_elimination), intent(in) :: this

    associate (u1 => this); end associate
    does = .true.

  end function nonlinear_solved

  pure function nonlinear_name(this) result(name)

    class(nonlinear_elimination), intent(in) :: this
    character(len=:), allocatable :: name

    associate (u1 => this); end associate
    name = 'nonlinear'

  end function nonlinear_name

  !===================================================================!
  ! Create the linear and the quadratic approximation, of the degree
  ! given, two where none is, whose jacobian is formed by the
  ! construction, exact where none is stated. Each constructor is a
  ! function, since the compiler in use leaves the type of a polymorphic
  ! component unset in a structure constructor passed as an argument.
  !===================================================================!

  function linear_by(construction) result(this)

    class(derivative_construction), intent(in), optional :: construction
    type(linear_approximation)                           :: this

    if (present(construction)) allocate(this % construction, source=construction)

  end function linear_by

  function quadratic_by(construction, degree) result(this)

    class(derivative_construction), intent(in), optional :: construction
    integer                       , intent(in), optional :: degree
    type(quadratic_approximation)                        :: this

    if (present(construction)) allocate(this % construction, source=construction)
    if (present(degree)) this % degree = degree

  end function quadratic_by

  !===================================================================!
  ! Return whether the jacobian the model reads is formed at each
  ! iterate, and whether it is updated by each step: its construction's,
  ! exact where none is stated
  !===================================================================!

  pure logical function approximation_formed(this) result(formed)

    class(approximation), intent(in) :: this

    formed = .true.
    if (allocated(this % construction)) formed = this % construction % formed_at_each_iterate()

  end function approximation_formed

  pure logical function approximation_updated(this) result(updated)

    class(approximation), intent(in) :: this

    updated = .false.
    if (allocated(this % construction)) updated = this % construction % updated_by_each_step()

  end function approximation_updated

  !===================================================================!
  ! Return whether each construction forms A at each iterate, whether
  ! it updates A by each step, and its name
  !===================================================================!

  pure logical function exact_formed(this) result(formed)

    class(exact_derivative), intent(in) :: this

    associate (u1 => this); end associate
    formed = .true.

  end function exact_formed

  pure logical function exact_updated(this) result(updated)

    class(exact_derivative), intent(in) :: this

    associate (u1 => this); end associate
    updated = .false.

  end function exact_updated

  pure function exact_name(this) result(name)

    class(exact_derivative), intent(in) :: this
    character(len=:), allocatable     :: name

    associate (u1 => this); end associate
    name = 'exact'

  end function exact_name

  pure logical function frozen_formed(this) result(formed)

    class(frozen_derivative), intent(in) :: this

    associate (u1 => this); end associate
    formed = .false.

  end function frozen_formed

  pure logical function frozen_updated(this) result(updated)

    class(frozen_derivative), intent(in) :: this

    associate (u1 => this); end associate
    updated = .false.

  end function frozen_updated

  pure function frozen_name(this) result(name)

    class(frozen_derivative), intent(in) :: this
    character(len=:), allocatable      :: name

    associate (u1 => this); end associate
    name = 'frozen'

  end function frozen_name

  pure logical function secant_formed(this) result(formed)

    class(secant_derivative), intent(in) :: this

    associate (u1 => this); end associate
    formed = .false.

  end function secant_formed

  pure logical function secant_updated_by_step(this) result(updated)

    class(secant_derivative), intent(in) :: this

    associate (u1 => this); end associate
    updated = .true.

  end function secant_updated_by_step

  pure function secant_name(this) result(name)

    class(secant_derivative), intent(in) :: this
    character(len=:), allocatable      :: name

    associate (u1 => this); end associate
    name = 'secant'

  end function secant_name

  pure logical function leading_formed(this) result(formed)

    class(leading_derivative), intent(in) :: this

    associate (u1 => this); end associate
    formed = .true.

  end function leading_formed

  pure logical function leading_updated(this) result(updated)

    class(leading_derivative), intent(in) :: this

    associate (u1 => this); end associate
    updated = .false.

  end function leading_updated

  pure function leading_name(this) result(name)

    class(leading_derivative), intent(in) :: this
    character(len=:), allocatable       :: name

    associate (u1 => this); end associate
    name = 'leading'

  end function leading_name

  !===================================================================!
  ! Returns the order of the linear approximation, one
  !===================================================================!

  pure integer function linear_order(this) result(order)

    class(linear_approximation), intent(in) :: this

    associate (u1 => this); end associate
    order = 1

  end function linear_order

  !===================================================================!
  ! Returns the order of the quadratic approximation, its degree
  !===================================================================!

  pure integer function quadratic_order(this) result(order)

    class(quadratic_approximation), intent(in) :: this

    order = max(2, this % degree)

  end function quadratic_order

  !===================================================================!
  ! Return whether each operator form passes A by its entries, and its
  ! name
  !===================================================================!

  pure logical function dense_entries(this) result(by_entries)

    class(dense_form), intent(in) :: this

    associate (u1 => this); end associate
    by_entries = .true.

  end function dense_entries

  pure function dense_name(this) result(name)

    class(dense_form), intent(in) :: this
    character(len=:), allocatable :: name

    associate (u1 => this); end associate
    name = 'dense'

  end function dense_name

  pure logical function sparse_entries(this) result(by_entries)

    class(sparse_form), intent(in) :: this

    associate (u1 => this); end associate
    by_entries = .true.

  end function sparse_entries

  pure function sparse_name(this) result(name)

    class(sparse_form), intent(in) :: this
    character(len=:), allocatable  :: name

    associate (u1 => this); end associate
    name = 'sparse'

  end function sparse_name

  pure logical function matrix_free_entries(this) result(by_entries)

    class(matrix_free_form), intent(in) :: this

    associate (u1 => this); end associate
    by_entries = .false.

  end function matrix_free_entries

  pure function matrix_free_name(this) result(name)

    class(matrix_free_form), intent(in) :: this
    character(len=:), allocatable       :: name

    associate (u1 => this); end associate
    name = 'matrix-free'

  end function matrix_free_name

  !===================================================================!
  ! Return the name of each control of the step
  !===================================================================!

  pure function line_search_name(this) result(name)

    class(line_search), intent(in) :: this
    character(len=:), allocatable   :: name

    associate (u1 => this); end associate
    name = 'line search'

  end function line_search_name

  pure function trust_region_name(this) result(name)

    class(trust_region), intent(in) :: this
    character(len=:), allocatable    :: name

    associate (u1 => this); end associate
    name = 'trust region'

  end function trust_region_name

  pure function pseudo_time_name(this) result(name)

    class(pseudo_time), intent(in) :: this
    character(len=:), allocatable   :: name

    associate (u1 => this); end associate
    name = 'pseudo-time'

  end function pseudo_time_name

  !===================================================================!
  ! Widens the radius twice after a step it bounded, a step whose shift
  ! was raised for its length or after a refusal, whose fall of |F|^2
  ! the model foretold to three quarters
  !===================================================================!

  pure subroutine trust_region_widened(this, agreement, bounded)

    class(trust_region), intent(inout) :: this
    real(dp)           , intent(in)    :: agreement
    logical            , intent(in)    :: bounded

    if (agreement > 0.75_dp .and. bounded .and. this % radius < huge(1.0_dp) / 2.0_dp) &
         & this % radius = 2.0_dp * this % radius

  end subroutine trust_region_widened

  !===================================================================!
  ! Relaxes tau by the fall of |F| over the step, switched evolution
  ! relaxation, at most longest
  !===================================================================!

  pure subroutine pseudo_time_relaxed(this, previous, achieved)

    class(pseudo_time), intent(inout) :: this
    real(dp)          , intent(in)    :: previous, achieved

    if (achieved > 0.0_dp) this % tau = min(this % tau * previous / achieved, this % longest)

  end subroutine pseudo_time_relaxed

  !===================================================================!
  ! Binds the account of this minimizer and of its children
  !===================================================================!

  subroutine newton_bind_account(this, account)

    class(newton)       , intent(inout) :: this
    type(tally), pointer, intent(in)    :: account

    this % account => account
    if (allocated(this % inner)) call this % inner % bind_account(account)

  end subroutine newton_bind_account

  !===================================================================!
  ! Creates a newton over its inner minimizer, to the tolerance, by the
  ! chord method where chord, its jacobian formed again after a step
  ! that does not halve the residual where chord_halving, and across
  ! the blocks of a march where chord_across_blocks, both by default,
  ! and the expansions along the design against the chord's factors
  ! where chord_tangents;
  ! its tolerance balanced, measured
  ! against the residual begun at and the scale of the residual's terms
  ! together, neither the start alone nor the residual alone. Each
  ! member stated governs its part of the step, the others formed from
  ! the components:
  !
  !      newton(dense_direct(), control=trust_region())
  !      newton(gmres(preconditioner=dense_direct()), &
  !           & preconditioner=linear_approximation(frozen_derivative()))
  !      newton(dense_direct(), model=quadratic_approximation())
  !      newton(dense_direct(), eliminating=nonlinear_elimination([1, 3]))
  !
  ! An elimination, linear or nonlinear, solves its step by the
  ! complement, the inner minimizer stated solving the unknowns left:
  ! newton(m, eliminating=linear_elimination()) is
  ! newton(elimination(m)), the elimination of operation_elimination.
  !===================================================================!

  function newton_of(inner, tolerance, chord, chord_across_blocks, chord_halving, chord_tangents, model, &
       & form, preconditioner, control, eliminating) result(this)

    class(minimizer)    , intent(in)           :: inner
    real(dp)            , intent(in), optional :: tolerance
    logical             , intent(in), optional :: chord, chord_across_blocks, chord_halving, chord_tangents
    class(approximation), intent(in), optional :: model, preconditioner
    class(operator_form), intent(in), optional :: form
    class(step_control) , intent(in), optional :: control
    class(unknown_elimination), intent(in), optional :: eliminating
    type(newton)                               :: this

    allocate(this % inner, source=inner)
    if (present(eliminating)) then
       allocate(this % eliminating, source=eliminating)
       select type (inner)
       type is (elimination)
          if (.not. eliminating % by_complement()) error stop 'operation_newton: an inner minimizer that is the &
               &complement eliminates its unknowns; newton without an elimination is stated by the minimizer inside it'
       class default
          if (eliminating % by_complement()) then
             deallocate(this % inner)
             allocate(this % inner, source=elimination(inner))
          end if
       end select
    end if
    if (present(model))          allocate(this % model, source=model)
    if (present(form))           allocate(this % form, source=form)
    if (present(preconditioner)) allocate(this % preconditioner, source=preconditioner)
    if (present(control))        allocate(this % control, source=control)
    this % criterion = balanced
    if (present(tolerance))           this % tolerance           = tolerance
    if (present(chord))               this % chord               = chord
    if (present(chord_across_blocks)) this % chord_across_blocks = chord_across_blocks
    if (present(chord_halving))       this % chord_halving       = chord_halving
    if (present(chord_tangents))      this % chord_tangents      = chord_tangents

  end function newton_of

end module operation_newton
