!=====================================================================!
! Module that states the residual and the Lagrangian, continuous and
! discrete.
!
! Residual. Equations on a manifold, one entry per equation: a vector.
! The sum of two residuals is their conditions in the order summed.
!
! Lagrangian. A scalar: the objective J and each residual paired with
! its multiplier, a field on the residual's manifold with one
! component per equation, by the integral over that manifold, an
! integrated pairing (operation_pairing). The multiplier is an
! unknown of the Lagrangian, not of the residual.
! Pairing and stationarity are inverse in the multiplier; stationarity
! in the state is the adjoint residual, in the design the design
! condition.
!
!                   lambda * r, the integral over r's manifold
!    residual  ---------------------------------------->  Lagrangian
!        ^                                                    |
!        +-----------------------  grad  <--------------------+
!      dL/dlambda = r,  dL/dq = the adjoint residual,
!      dL/ds = the design condition
!
! A residual and a Lagrangian are not added: a vector and a scalar.
!
! Closure. Analysis closes on the cycle residual -> Lagrangian ->
! residual. The stationarity of a Lagrangian is residuals again, whose
! unknowns include its multipliers: the adjoint residual reads lambda,
! and the reaction of a joint is an unknown of the Euler-Lagrange
! residual of the bodies. These residuals pair again: a second-order
! adjoint is eta * grad L. So a multiplier may be an unknown of
! another residual, and a pairing requires dL/dlambda = r alone: the
! residual does not read its own multiplier.
!
! Discrete. Either, discretized on the points of a discrete manifold
! (the families of a chain along time, the derivative approximations
! along space), is the discrete residual or the discrete Lagrangian:
! the rows of each block of the chain (operation_residual_operator),
! the sources of every order of the expansion and, for a Lagrangian,
! of the adjoint, the data of its minimization, a minimand
! (operation_minimization). The two are one discretization
! (operation_discretization), on one manifold or joined of parts
! (operation_join), with one march (operation_discrete_minimand);
! neither is the other. The discrete residual is solved at the design
! its pins fix. The discrete Lagrangian is minimized over the design
! its pins leave free, over the instants its placement moves and over
! the families of its pool: the iterations on them are stated here,
! and read the discrete minimand through its public bindings.
!
!      continuous_residual R            continuous_lagrangian L
!            |  discretize                    |  discretize
!            v                                v
!      discrete_residual R_h            discrete_lagrangian L_h
!            |  minimize                      |  minimize
!            v                                v
!      its unknowns and their jets      the states and their jets, the
!                                       multipliers, the design and
!                                       its jet
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_lagrangian

  use util_precision                    , only : dp
  use graph_fractal                     , only : graph
  use field_calculus                    , only : field
  use operation_stencil                 , only : stencil
  use operation_expression              , only : multiplier, represented_component
  use operation_expression              , only : paired
  use operation_expression              , only : operator(+), operator(-), operator(*)
  use operation_expression              , only : FIRST_COORDINATE
  use operation_expression              , only : coordinate
  use util_derivative_terms             , only : value
  use util_derivative_terms             , only : operator(*)
  use token_identity                    , only : token
  use operation_field                   , only : continuous_field, discrete_field, WHOLE, TIME_FACE
  use operation_field                   , only : restriction, prolongation
  use operation_field                   , only : operator(+)
  use operation_manifold                , only : continuous_manifold, discrete_manifold, points, placement_rule
  use operation_functional              , only : functional_sum
  use operation_pairing                 , only : residual_term, integrated_pairing
  use operation_pairing                 , only : stated_term, stated_laws, stated_pairs, united_terms
  use operation_pairing                 , only : read_unknowns, declared_unknowns
  use operation_expansion               , only : expansion
  use operation_family                  , only : family, chain, refinement
  use operation_family_pool             , only : family_pool, curvature_expansion
  use operation_discretization          , only : discretized
  use operation_basis                   , only : basis_stationarity, polynomial_basis, manifold_basis
  use operation_ladder                  , only : ladder, rung, highest_supported
  use operation_discrete_minimand       , only : discrete_minimand, step_choice
  use operation_derivative_approximation, only : derivative_approximation
  use util_verbosity                    , only : verbosity, set_verbosity
  use operation_minimization            , only : minimand, discrete_minimizer
  use operation_minimization            , only : merit_penalty, refusal
  use operation_design_stationarity     , only : design_stationarity
  use relation_correspondence           , only : identity

  implicit none

  private
  public :: continuous_residual, discrete_residual, continuous_lagrangian, discrete_lagrangian
  public :: assembly, joined_lagrangian, joined_residual, restriction, prolongation
  public :: instant_placement, equidistribution, fixed_steps, stability_limit, error_controller
  public :: error_measure, local_error, goal_error, design_error

  !-------------------------------------------------------------------!
  ! The restriction of a continuous object onto a discrete manifold,
  ! one word for each: of a field its values at the points
  ! (operation_field), of a residual and of a Lagrangian its laws with
  ! the derivatives by the manifold's scheme and method, its instants
  ! moved by the manifold's placement
  !
  !      L_h = restriction(L, onto=omega_h)
  !-------------------------------------------------------------------!

  interface restriction
     module procedure residual_restricted
     module procedure lagrangian_restricted
  end interface restriction

  ! The mirror: the prolongation of a discrete field onto a continuous
  ! manifold of time, the polynomials its instants determine nearest it
  !
  !      f = prolongation(f_h, onto=omega)
  interface prolongation
     module procedure field_prolonged
  end interface prolongation

  interface joined_residual
     module procedure joined_discrete
     module procedure joined_pieces
  end interface joined_residual

  interface joined_lagrangian
     module procedure joined_discrete_lagrangians
     module procedure joined_lagrangian_pieces
  end interface joined_lagrangian
  public :: operator(+), operator(*), sum

  !-------------------------------------------------------------------!
  ! Type that models the continuous residual: one or more conditions,
  ! each a list of equations, each a scalar field, on one manifold. A
  ! vector, one entry per equation. The sum of two residuals is the
  ! residual of their conditions in the order summed. The equations of
  ! a condition on a part of a manifold (a face at an instant, the
  ! time factor) read the unknowns of the parent. A condition declares
  ! its multiplier, a field on its manifold with one component per
  ! equation (multiplier), an unknown of the Lagrangian it is paired
  ! in and not of the residual it multiplies; it may be an unknown of
  ! another residual (closure, above). The unknowns of a residual are
  ! those its laws read, numbered as its manifold declares them; an
  ! unknown declared after them that no law reads is not its own.
  ! unknowns(read) names them, and those no law reads (not read), so
  ! that its printed formula shows the state it solves for and a state
  ! whose law is missing. Minimizing a residual returns its unknowns
  ! and their jets, whatever they denote, and no multiplier.
  !-------------------------------------------------------------------!

  type :: continuous_residual

     type(residual_term), allocatable :: term(:)
     ! the coarser tier this residual composes, the restrictions of
     ! the coarser's fields this one does not name, and the
     ! prolongations of this one's fields the coarser does not name
     ! (a continuous residual, stated unlimited, as the minimand's)
     class(*)                 , allocatable :: coarser
     type(restriction)        , allocatable :: restrictions(:)
     type(prolongation)       , allocatable :: prolongations(:)

   contains

     procedure :: partition  => residual_partition
     procedure :: multiplier => residual_multiplier
     procedure :: unknowns   => residual_unknowns

  end type continuous_residual

  ! The residual of a finer tier composes its coarser tier through its
  ! constructor, and the coarser tier may compose its own:
  !
  !      lumped = continuous_residual(of=lumped_laws, coarser=centre_laws, prolongations=[...])
  !      parts  = continuous_residual(of=parts_laws, coarser=lumped, restrictions=[...])
  !
  ! The discrete image of the finer tier is the image of each tier on
  ! the finer tier's instants and chain, so that every march of it is
  ! predicted along the graded chain of its tiers
  interface continuous_residual
     module procedure create_continuous
     module procedure lagrangian_laws
     module procedure residual_composing_continuous
  end interface continuous_residual

  !-------------------------------------------------------------------!
  ! Type that models the continuous Lagrangian: a scalar, the objective
  ! J, the sum of one or more functionals, and the integrated pairings, each a residual of one condition
  ! paired with its multiplier by the integral over the condition's
  ! manifold: the total virtual work. Its stationarity in a multiplier
  ! is that condition, in the state the adjoint equation, and the
  ! multipliers are the sensitivities of J to their equalities.
  !
  !      L  =  J          +  lambda_r * r  +  lambda * g  +  ...
  !            objective     pairing          pairing
  !
  ! The objective is a list of pieces, each integrated over its own
  ! factor and window (functional_sum), and the sum of two Lagrangians
  ! has the pieces of both, so that a subsystem adds its own
  ! objective to the sum as it adds its laws:
  !
  !      L_a + L_b  =  (J_a + J_b) + lambda_a * r_a + lambda_b * r_b
  !
  ! The sum is of one order as of the other: each law is the row of the
  ! unknown its multiplier declares (operation_pairing, row_of).
  !
  ! Every condition of a Lagrangian is paired, and a residual and a
  ! Lagrangian are not added. Two pairings on one multiplier are the
  ! pairing of the sum of their laws, lambda r_1 + lambda r_2 =
  ! lambda (r_1 + r_2), so that a law stated in parts by several
  ! Lagrangians, a part reading unknowns declared after the
  ! multiplier, has its rows once. Minimizing a Lagrangian returns the
  ! states and their jets, each multiplier under its name, and the
  ! design and its jet.
  !-------------------------------------------------------------------!

  type :: continuous_lagrangian

     type(integrated_pairing), allocatable :: pair(:)
     type(functional_sum)    , allocatable :: objective

   contains

     procedure :: partition  => lagrangian_partition
     procedure :: unknowns   => lagrangian_unknowns
     procedure :: minimize   => lagrangian_minimized

  end type continuous_lagrangian

  ! The sums and the pairing read their arguments by class: an
  ! extension of a Lagrangian, a residual or a discrete Lagrangian
  ! enters as its parent does, and the result is of the parent's type.
  interface operator(+)
     module procedure residual_sum
     module procedure lagrangian_sum
     module procedure objective_sum
     module procedure discrete_sum
  end interface operator(+)

  interface operator(*)
     module procedure paired_term
  end interface operator(*)

  ! The sum of many Lagrangians at once, each pairing copied once
  interface sum
     module procedure lagrangian_sum_of
  end interface sum

  !-------------------------------------------------------------------!
  ! Type that models the measure of the error a placement of the
  ! instants reads: of a solution on its instants, each point's part of
  ! the error, the uncertainty of their sum, and the scale a tolerance
  ! is relative to. The members:
  !
  !      local_error    the local error of each step, the enrichment's
  !                     step from the solution's values behind it less
  !                     the solution's own (local_errors); relative to
  !                     the largest value of the unknowns, at least one
  !      goal_error     the error of the objective, each step's part of
  !                     the disagreement along time (time_disagreement);
  !                     relative to the objective
  !      design_error   the error of the design found, the design free
  !                     (design_disagreement), relative to the design;
  !                     the design pinned, the error of the gradient of
  !                     the objective in the design, each step's part of
  !                     the disagreement expanded along each design
  !                     coordinate, relative to the gradient
  !
  ! A placement that states no measure reads the error of the
  ! objective, and of the design found where the design is free. The
  ! goal and the design weigh the local error of each step by its
  ! influence on the objective; the local error is read alone
  ! (weighted).
  !-------------------------------------------------------------------!

  type, abstract :: error_measure
   contains
     procedure(error_contributions), deferred :: contributions
     procedure :: weighted => measure_weighted
  end type error_measure

  type, extends(error_measure) :: local_error
   contains
     procedure :: contributions => local_contributions
     procedure :: weighted      => local_weighted
  end type local_error

  type, extends(error_measure) :: goal_error
   contains
     procedure :: contributions => goal_contributions
  end type goal_error

  type, extends(error_measure) :: design_error
   contains
     procedure :: contributions => design_contributions
  end type design_error

  !-------------------------------------------------------------------!
  ! Type that models a placement of the instants of the manifold's
  ! image, which minimize moves; the Lagrangian reads neither the
  ! member nor its measure. Each member declares its reach, the span of
  ! time one decision of the placement reads:
  !
  !      REACH_STEP      one step, decided after the step is solved,
  !                      from the march behind it alone (causal)
  !      REACH_WINDOW    a window of steps
  !      REACH_HORIZON   the whole horizon, decided from a solution at
  !                      every instant
  !
  ! The members: equidistribution and fixed_steps of the horizon;
  ! stability_limit and error_controller of one step; none of a window
  ! yet. The measure is a second axis, independent of the first: any
  ! member reads any measure (error_measure). With a tolerance, the
  ! placement places as many instants as place the sum of the measure's
  ! parts within the tolerance times the measure's scale, or within the
  ! tolerance where absolute.
  !-------------------------------------------------------------------!

  integer, parameter, public :: REACH_STEP = 1, REACH_WINDOW = 2, REACH_HORIZON = 3

  type, abstract, extends(placement_rule) :: instant_placement
     class(error_measure), allocatable :: measure
     real(dp)                          :: tolerance = 0.0_dp
     logical                           :: absolute  = .false.
   contains
     procedure(placement_reach) , deferred :: reach
     procedure(instants_placed) , deferred :: placed
     procedure :: measure_of
     procedure :: round_measured
  end type instant_placement

  abstract interface

     subroutine error_contributions(this, image, solution, enriched, eta, round, part, uncertainty, scale, work, by)
       import :: error_measure, discrete_minimand, discrete_field, discrete_minimizer, dp
       class(error_measure)    , intent(in)           :: this
       class(discrete_minimand), intent(in)           :: image
       type(discrete_field)    , intent(in)           :: solution, enriched
       real(dp)                , intent(in)           :: eta(:)
       integer                 , intent(in)           :: round
       real(dp), allocatable   , intent(out)          :: part(:)
       real(dp)                , intent(out)          :: uncertainty, scale
       integer                 , intent(inout)        :: work
       type(discrete_minimizer), intent(in), optional :: by
     end subroutine error_contributions

     pure integer function placement_reach(this)
       import :: instant_placement
       class(instant_placement), intent(in) :: this
     end function placement_reach

     subroutine instants_placed(this, image, estimate, solution, work, by)
       import :: instant_placement, discrete_minimand, discrete_field, discrete_minimizer
       class(instant_placement), intent(in)            :: this
       class(discrete_minimand), intent(in)            :: image
       type(discrete_field)    , intent(in)            :: estimate
       type(discrete_field)    , intent(out)           :: solution
       integer                 , intent(out), optional :: work
       type(discrete_minimizer), intent(in) , optional :: by
     end subroutine instants_placed

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the equidistribution, a placement of the instants
  ! of the whole horizon: minimize moves the instants of the manifold's
  ! image until the measure of the error is the same over every step
  ! of the chain, the step density proportional to the density of the
  ! measure to the power 1/(p + 1), p the order of the step's family.
  !
  !      e(t)       ___/\_______/\___
  !      instants   |  |||  |  |||  |      denser where e(t) is
  !                                         larger
  !
  ! With a tolerance the count is free: the instants are as many as
  ! place the measure within the tolerance, relative to its scale. With
  ! a pool of families, each step's family is chosen from the pool with
  ! the instants (pool_iteration), to the least work within a
  ! tolerance, or to the least error at a work, a number of solves.
  !-------------------------------------------------------------------!

  type, extends(instant_placement) :: equidistribution
     type(family), allocatable :: pool(:)
     integer                   :: work      = 0
     ! the decay rate sigma of the fastest mode, an expression of the
     ! state: with it, a family of the pool is chosen at a step only at
     ! a step length h with h max(sigma, 0) within its interval of
     ! absolute stability, so that n_f >= max(sigma, 0) / s_f
     type(continuous_field), allocatable :: stiffness
     ! the measure by which a family is chosen at a step: lagrangian, the
     ! stationary value of the pool's Lagrangian per unit time,
     ! w_f n_f + lambda a_f n_f^(-p_f), at the steps per unit time n_f
     ! after the stability bound; or accuracy, (1 + 1/p_f) w_f n_f, which
     ! equals it where the accuracy sets n_f and exceeds it by less than
     ! the factor 1 + 1/p_f where the stability does
     character(len=12) :: ranking = 'lagrangian'
   contains
     procedure :: reach  => equidistribution_reach
     procedure :: placed => equidistribution_placed
     procedure, private :: pool_iteration
  end type equidistribution

  !-------------------------------------------------------------------!
  ! Type that models equal steps, a placement of the whole horizon: the
  ! instants equally spaced over the interval, at the image's count or,
  ! with a tolerance, at the count whose measure meets it
  !-------------------------------------------------------------------!

  type, extends(instant_placement) :: fixed_steps
   contains
     procedure :: reach  => fixed_steps_reach
     procedure :: placed => fixed_steps_placed
  end type fixed_steps

  !-------------------------------------------------------------------!
  ! Type that models the stability limit, a placement of one step: each
  ! step the longest at which the next step's family does not amplify
  ! the fastest mode, h max(sigma, 0) within the family's interval of
  ! absolute stability s_f, sigma the decay rate the stiffness states
  ! at the state just solved, and at most the longest step,
  !
  !      h_(n+1) = min(longest, s_f / max(sigma(q_n), 0)),
  !
  ! the longest the image's first step where none is stated. The
  ! measure does not move a step; with a tolerance it shortens the
  ! longest step until the sum of its parts meets the tolerance.
  !-------------------------------------------------------------------!

  type, extends(instant_placement) :: stability_limit
     type(continuous_field), allocatable :: stiffness
     real(dp)                            :: longest = 0.0_dp
   contains
     procedure :: reach  => stability_limit_reach
     procedure :: placed => stability_limit_placed
  end type stability_limit

  !-------------------------------------------------------------------!
  ! Type that models the error controller, a placement of one step: a
  ! PI controller of the error per unit step (Gustafsson), each step
  ! accepted or refused by the local error of an embedded pair, the
  ! enrichment's step from the same values, and the next step's ratio
  ! to it bounded as the step is taken: by the least and largest
  ! ratios, by one after a refusal, and by the bound the next step's
  ! family states. The gains are of the error to the power one over the
  ! order of the step's family.
  !-------------------------------------------------------------------!

  type, extends(instant_placement) :: error_controller
     real(dp) :: safety            = 0.9_dp
     real(dp) :: least_ratio       = 0.2_dp
     real(dp) :: largest_ratio     = 5.0_dp
     real(dp) :: integral_gain     = 0.7_dp
     real(dp) :: proportional_gain = 0.4_dp
   contains
     procedure :: reach  => error_controller_reach
     procedure :: placed => error_controller_placed
  end type error_controller

  !-------------------------------------------------------------------!
  ! Type that models the choice of each step by the stability limit
  ! (stability_limit), which reads no local error
  !-------------------------------------------------------------------!

  type, extends(step_choice) :: stability_steps
     type(continuous_field), allocatable :: stiffness
     real(dp)                            :: longest = 0.0_dp
   contains
     procedure :: chosen      => stability_step_chosen
     procedure :: reads_error => stability_reads_error
  end type stability_steps

  !-------------------------------------------------------------------!
  ! Type that models the choice of each step by the error controller
  ! (error_controller): the local error allowed per unit time, the
  ! controller's constants, the weight of the local error along time
  ! from the sweep before (unallocated, one), and the controller's
  ! memory, the error of the step accepted before and whether the step
  ! before was refused
  !-------------------------------------------------------------------!

  type, extends(step_choice) :: controlled_steps
     real(dp)              :: allowed           = 0.0_dp
     real(dp)              :: t_last            = 0.0_dp
     real(dp)              :: safety            = 0.9_dp
     real(dp)              :: least_ratio       = 0.2_dp
     real(dp)              :: largest_ratio     = 5.0_dp
     real(dp)              :: integral_gain     = 0.7_dp
     real(dp)              :: proportional_gain = 0.4_dp
     real(dp), allocatable :: weight_instant(:), weight(:)
     real(dp)              :: error_before      = 1.0_dp
     logical               :: refused           = .false.
     integer               :: num_refused       = 0
   contains
     procedure :: chosen => controlled_step_chosen
  end type controlled_steps

  !-------------------------------------------------------------------!
  ! Type that models the discrete residual: a residual discretized,
  ! whose minimization returns its unknowns and their jets, solved at
  ! the design its pins fix, as the discrete minimand is minimized
  !-------------------------------------------------------------------!

  type, extends(discrete_minimand) :: discrete_residual
  end type discrete_residual

  ! The discrete residual of a finer tier, composing its coarser tier
  ! and the maps between them:
  !
  !      R_II = discrete_residual(of=R_h, coarser=P_h, restrictions=[...], prolongations=[...])
  !
  ! and a coarser tier composed of its own, R_III of R_II of R_I, the
  ! graded chain each march of R_III predicts its blocks along
  interface discrete_residual
     module procedure residual_composing
  end interface discrete_residual

  !-------------------------------------------------------------------!
  ! Type that models the discrete Lagrangian: a Lagrangian discretized,
  ! whose minimization returns the states and their jets, the
  ! multipliers, and the design and its jet, minimized over the design
  ! its pins leave free, the instants its placement moves and the
  ! families of its pool; its disagreement with another discretization
  ! estimates the error of the objective
  !-------------------------------------------------------------------!

  type, extends(discrete_minimand) :: discrete_lagrangian
     ! the terms as stated, each with its chain: the sum of two
     ! discrete Lagrangians is the image of all their terms
     type(stated_term)     , allocatable :: stated(:)
     ! the placement of the instants, minimize moving them, a member
     ! of the placements with its measure, which the Lagrangian does
     ! not read; unallocated, the instants are the image's
     class(instant_placement), allocatable :: placement
   contains
     procedure :: disagreement
     procedure, private :: image_of
     ! The minimization over the instants the placement moves, the
     ! families of its pool and the design the pins leave free
     procedure :: solved_on_points => lagrangian_solved_on_points
     procedure :: solved_on_parts  => lagrangian_solved_on_parts
  end type discrete_lagrangian

  !-------------------------------------------------------------------!
  ! Type that models the assembly of several Lagrangians on one design,
  ! each on a discrete manifold with its own scheme, method and
  ! placement: the scenarios of one design. Its minimization is the one
  ! call, on one solution for each member (minimize).
  !
  !      A = assembly([L_1h, L_2h])
  !      call A % minimize(solutions, from=estimates)
  !-------------------------------------------------------------------!

  type, extends(discrete_lagrangian) :: assembly
     type(discrete_lagrangian), allocatable :: member(:)
   contains
     procedure :: minimized          => assembly_minimized
     procedure :: minimized_on_parts => assembly_minimized_on_parts
  end type assembly

  interface assembly
     module procedure assembly_of
  end interface assembly

  ! The discrete Lagrangian of a finer tier, composing its coarser tier
  ! and the maps between them, as the discrete residual composes its
  interface discrete_lagrangian
     module procedure lagrangian_composing
  end interface discrete_lagrangian

contains

  !===================================================================!
  ! Creates a term: the equations on a manifold; with inequality, on
  ! the design factor, each equation at most zero. Invalid input: an
  ! equation that is not a scalar field, or one on neither the
  ! manifold nor its parent; an inequality on another part.
  !===================================================================!

  function create_continuous(manifold, equations, inequality) result(this)

    class(continuous_manifold), intent(in)           :: manifold
    type(continuous_field)    , intent(in)           :: equations(:)
    logical                   , intent(in), optional :: inequality
    type(continuous_residual)                        :: this

    integer            :: k
    character(len=250) :: message

    allocate(this % term(1))
    this % term(1) % manifold = manifold
    this % term(1) % equation = equations
    if (present(inequality)) this % term(1) % inequality = inequality
    if (this % term(1) % inequality .and. .not. manifold % is_design_factor()) then
       error stop 'operation_lagrangian: an inequality is a condition on the design factor'
    end if
    do k = 1, size(equations)
       ! a smooth maximum of several components is a scalar
       if (equations(k) % num_components() /= 1 .and. .not. equations(k) % weight > 0.0_dp) then
          write(message,'(a,i0,a,i0)') 'operation_lagrangian: an equation is a scalar field; equation ', &
               & k, ' has components = ', equations(k) % num_components()
          error stop trim(message)
       end if
       if (.not. (manifold % same_support(equations(k) % on) .or. manifold % parent % matches(equations(k) % on))) then
          write(message,'(a,i0,a)') 'operation_lagrangian: equation ', k, ' is a field on neither the &
               &manifold given nor its parent'
          error stop trim(message)
       end if
    end do

  end function create_continuous

  !===================================================================!
  ! Creates the laws of a Lagrangian, its stationarity in its
  ! multipliers: the law of each pairing unpaired, in the order of the
  ! pairings, the laws paired with one multiplier summed in the place
  ! of the first, each in the row of the unknown its multiplier
  ! declares (united_terms), so that the i-th equation of the physics is
  ! the row of the i-th unknown, as in the Lagrangian.
  ! Minimizing them returns the state that minimizing the Lagrangian
  ! returns, without the multipliers and without the adjoint's sweep.
  ! The objective, a function of the state, enters no law.
  !
  !      L = J + lambda r_1 + mu g + lambda r_2  ->  R = [r_1 + r_2, g]
  !===================================================================!

  function lagrangian_laws(L) result(this)

    class(continuous_lagrangian), intent(in) :: L
    type(continuous_residual)                :: this

    type(stated_term), allocatable :: united(:)
    character(len=32), allocatable :: names(:)
    integer                        :: physics, k

    call united_terms(stated_pairs(L % pair), united, physics, names)
    allocate(this % term(size(united)))
    do k = 1, size(united)
       this % term(k) % manifold   = united(k) % manifold
       this % term(k) % equation   = united(k) % equation
       this % term(k) % inequality = united(k) % inequality
    end do

  end function lagrangian_laws

  !===================================================================!
  ! Returns the sum of two residuals: the conditions of both in the
  ! order summed
  !===================================================================!

  function residual_sum(a, b) result(this)

    class(continuous_residual), intent(in) :: a, b
    type(continuous_residual)              :: this

    this % term = [a % term, b % term]

  end function residual_sum

  !===================================================================!
  ! Returns the sum of two Lagrangians: the pairings of both and the
  ! pieces of the objectives of both, in the order summed
  !===================================================================!

  function lagrangian_sum(a, b) result(this)

    class(continuous_lagrangian), intent(in) :: a, b
    type(continuous_lagrangian)              :: this

    this % pair = [a % pair, b % pair]
    call pieces_added(this % objective, a % objective)
    call pieces_added(this % objective, b % objective)

  end function lagrangian_sum

  !===================================================================!
  ! Adds the pieces of an objective to another's, after its own; where
  ! neither is given, none is
  !===================================================================!

  subroutine pieces_added(objective, other)

    type(functional_sum), intent(inout), allocatable :: objective
    type(functional_sum), intent(in)   , optional    :: other

    if (.not. present(other)) return
    if (allocated(objective)) then
       objective % piece = [objective % piece, other % piece]
    else
       objective = other
    end if

  end subroutine pieces_added

  !===================================================================!
  ! Returns the sum of Lagrangians: the pairings of all in the order
  ! summed, each copied once, and the pieces of their objectives. A sum
  ! taken a term at a time copies
  ! the pairings before each term again, so that n terms copy the
  ! first n times.
  !
  !      sum([L_1, L_2, L_3])   =   (L_1 + L_2) + L_3
  !===================================================================!

  function lagrangian_sum_of(terms) result(this)

    class(continuous_lagrangian), intent(in) :: terms(:)
    type(continuous_lagrangian)              :: this

    integer :: k, n

    n = 0
    do k = 1, size(terms)
       if (allocated(terms(k) % pair)) n = n + size(terms(k) % pair)
    end do
    allocate(this % pair(n))
    n = 0
    do k = 1, size(terms)
       if (allocated(terms(k) % pair)) then
          this % pair(n + 1:n + size(terms(k) % pair)) = terms(k) % pair
          n = n + size(terms(k) % pair)
       end if
       call pieces_added(this % objective, terms(k) % objective)
    end do

  end function lagrangian_sum_of

  !===================================================================!
  ! Returns the objective added to a Lagrangian, J + lambda * r: a
  ! scalar field, the integral of a function of the state over the
  ! manifold, or the smooth maximum of several, the first piece of the
  ! sum where the Lagrangian has an objective already. Invalid input: a
  ! field that is neither.
  !===================================================================!

  function objective_sum(objective, lagrangian) result(this)

    type(continuous_field)      , intent(in) :: objective
    class(continuous_lagrangian), intent(in) :: lagrangian
    type(continuous_lagrangian)              :: this

    if (.not. objective % is_integral()) then
       error stop 'operation_lagrangian: the objective is the integral of a field over the manifold, or its &
            &smooth maximum'
    end if
    if (objective % num_components() /= 1 .and. .not. objective % weight > 0.0_dp) then
       error stop 'operation_lagrangian: the objective is the integral of a scalar field'
    end if
    this = lagrangian
    if (allocated(this % objective)) deallocate(this % objective)
    this % objective = functional_sum([objective])
    call pieces_added(this % objective, lagrangian % objective)

  end function objective_sum

  !===================================================================!
  ! Returns the multiplier of a residual of one condition, declared by
  ! its law (operation_pairing): a field on the law's manifold with one
  ! component per equation, an unknown of the Lagrangian it is paired
  ! in, not of the residual, which is unchanged. With row_of, the
  ! unknowns its law determines, in whose rows its equations are.
  ! Invalid input: a residual of several terms, or the name of one of
  ! the law's unknowns.
  !===================================================================!

  function residual_multiplier(this, name, arguments, row_of) result(lambda)

    class(continuous_residual), intent(in)           :: this
    character(len=*)          , intent(in)           :: name
    type(continuous_field)    , intent(in), optional :: arguments(:), row_of(:)
    type(continuous_field)                           :: lambda

    if (size(this % term) /= 1) then
       error stop 'operation_lagrangian: a multiplier is declared by one term; declare it before summing'
    end if
    lambda = this % term(1) % multiplier(name, arguments, row_of)

  end function residual_multiplier

  !===================================================================!
  ! Returns the pairing lambda * g, a Lagrangian of one integrated
  ! pairing (operation_pairing): the integral over the residual's
  ! manifold of the multiplier times the equations. The multiplier
  ! joins the unknowns of the Lagrangian; the residual's are unchanged,
  ! and it may be an unknown of another residual, as the adjoint
  ! residual's lambda is. Invalid input: a residual of several terms,
  ! or a pair the integrated pairing refuses.
  !===================================================================!

  function paired_term(lambda, g) result(this)

    type(continuous_field)     , intent(in) :: lambda
    class(continuous_residual) , intent(in) :: g
    type(continuous_lagrangian)             :: this

    if (size(g % term) /= 1) then
       error stop 'operation_lagrangian: a multiplier pairs with one term; pair each term before summing'
    end if
    this % pair = [integrated_pairing(lambda, g % term(1))]

  end function paired_term

  !===================================================================!
  ! Returns the restriction of a residual onto a discrete manifold, the
  ! discrete residual: the derivatives along time by the manifold's
  ! scheme and along space by its method
  !===================================================================!

  recursive function residual_restricted(laws, onto) result(image)

    class(continuous_residual), intent(in) :: laws
    type(discrete_manifold)   , intent(in) :: onto
    type(discrete_residual)                :: image

    call discretized(image, stated_laws(laws % term, onto % scheme), onto, onto % method)
    ! the coarser tier on the same instants and the same scheme, and
    ! the maps between the two
    if (allocated(laws % coarser)) then
       select type (coarser => laws % coarser)
       type is (continuous_residual)
          allocate(image % coarser, source=residual_restricted(coarser, instants_matched(coarser, onto)))
       class default
          error stop 'operation_lagrangian: the coarser tier of a continuous residual is a continuous residual'
       end select
       image % restrictions  = laws % restrictions
       image % prolongations = laws % prolongations
    end if

  end function residual_restricted

  !===================================================================!
  ! Returns a residual composing its coarser tier: the laws of, with
  ! the coarser residual whose solution at each block begins its own,
  ! the restrictions of the coarser's fields it does not name, and the
  ! prolongations of its fields the coarser does not name, none where
  ! absent. The coarser tier is discretized with it, on its instants
  ! and its chain; a coarser tier of a region or a design is stated
  ! with its own points, at the discrete level (residual_composing).
  !===================================================================!

  function residual_composing_continuous(of, coarser, restrictions, prolongations) result(this)

    class(continuous_residual), intent(in)           :: of
    class(continuous_residual), intent(in)           :: coarser
    type(restriction)         , intent(in), optional :: restrictions(:)
    type(prolongation)        , intent(in), optional :: prolongations(:)
    type(continuous_residual)                        :: this

    this % term = of % term
    allocate(this % coarser, source=coarser)
    if (present(restrictions)) then
       this % restrictions = restrictions
    else
       allocate(this % restrictions(0))
    end if
    if (present(prolongations)) then
       this % prolongations = prolongations
    else
       allocate(this % prolongations(0))
    end if

  end function residual_composing_continuous

  !===================================================================!
  ! Returns the points of a coarser tier's manifold at the instants of
  ! the finer tier's points: its whole manifold, of time alone,
  ! discretized at as many instants, and those instants set to the
  ! finer's. Invalid input: a coarser tier whose manifold has a region
  ! or a design, whose points the finer's do not imply.
  !===================================================================!

  function instants_matched(coarser, finer) result(image)

    class(continuous_residual), intent(in) :: coarser
    type(discrete_manifold)   , intent(in) :: finer
    type(discrete_manifold)                :: image

    integer :: k

    do k = 1, size(coarser % term)
       if (coarser % term(k) % manifold % part == WHOLE) exit
    end do
    if (k > size(coarser % term)) error stop 'operation_lagrangian: no term states the coarser tier''s equations &
         &on its whole manifold'
    associate (whole => coarser % term(k) % manifold)
      if (whole % with_space .or. whole % with_design .or. .not. whole % with_time) then
         error stop 'operation_lagrangian: a coarser tier of a region or a design is discretized by its own points; &
              &compose it at the discrete level'
      end if
      image = whole % discretize(time=points(finer % num_instants()), scheme=finer % scheme)
    end associate
    call image % set_instants(finer % instant)

  end function instants_matched

  !===================================================================!
  ! Returns a discrete residual composing its coarser tier: the
  ! residual of, with the coarser minimand whose solution at each block
  ! begins its own, the restrictions of the coarser's fields it does not
  ! name, and the prolongations of its fields the coarser does not name,
  ! none where absent. A march of the result is predicted by the
  ! coarser tier, and by that tier's own coarser one, with no predictor
  ! stated to its minimizer. Invalid input: a residual of an extension
  ! of the discrete residual, whose components the result would drop.
  !===================================================================!

  function residual_composing(of, coarser, restrictions, prolongations) result(image)

    class(discrete_residual), intent(in)           :: of
    class(minimand)         , intent(in)           :: coarser
    type(restriction)       , intent(in), optional :: restrictions(:)
    type(prolongation)      , intent(in), optional :: prolongations(:)
    type(discrete_residual)                        :: image

    select type (of)
    type is (discrete_residual)
       image = of
    class default
       error stop 'operation_lagrangian: a discrete residual composes its coarser tier as a discrete residual'
    end select
    call image % composes(coarser, restrictions, prolongations)

  end function residual_composing

  !===================================================================!
  ! Returns a discrete Lagrangian composing its coarser tier, as
  ! residual_composing composes a residual's. Invalid input: a
  ! Lagrangian of an extension of the discrete Lagrangian.
  !===================================================================!

  function lagrangian_composing(of, coarser, restrictions, prolongations) result(image)

    class(discrete_lagrangian), intent(in)           :: of
    class(minimand)           , intent(in)           :: coarser
    type(restriction)         , intent(in), optional :: restrictions(:)
    type(prolongation)        , intent(in), optional :: prolongations(:)
    type(discrete_lagrangian)                        :: image

    select type (of)
    type is (discrete_lagrangian)
       image = of
    class default
       error stop 'operation_lagrangian: a discrete Lagrangian composes its coarser tier as a discrete Lagrangian'
    end select
    call image % composes(coarser, restrictions, prolongations)

  end function lagrangian_composing

  !===================================================================!
  ! Returns the residual on each part of a partition of its manifold
  ! (manifold_partition), the restriction of each term: a law on the
  ! whole manifold is a law on each part; a condition on a face of time,
  ! or on a face of the region along another coordinate than the cuts',
  ! is on that face of each part, and one on a face along the cuts'
  ! coordinate on that face of the part whose end it is; a law on the
  ! region's factor is on each part's region, a condition on the time
  ! factor or an inequality on the design the first part's, stated once,
  ! and a pin of the design every part's (term_restricted). The parts
  ! declare the unknowns of the manifold in its order, so that each
  ! equation reads them on a part as it read them on the whole, the
  ! equation itself unchanged. At each cut the pullback of the later
  ! part makes the field continuous, and the join of the parts' images
  ! balances its flux there (joined_pieces): the parts' rows add to the
  ! whole's.
  !
  !      R on B  ->  R_p on B_p,    sum over p of R_p = R
  !
  ! Invalid input: parts not cut from the manifold of every term; an
  ! equation that integrates over a factor, whose sum over the parts is
  ! not stated; a condition where faces of the region meet.
  !===================================================================!

  function residual_partition(this, parts) result(pieces)

    class(continuous_residual), intent(in)  :: this
    type(continuous_manifold) , intent(in)  :: parts(:)
    type(continuous_residual) , allocatable :: pieces(:)

    type(residual_term), allocatable :: taken(:)
    type(residual_term)              :: t
    integer                          :: p, k
    logical                          :: on_part

    if (size(parts) < 1) error stop 'operation_lagrangian: a partition has one part at least'
    allocate(pieces(size(parts)))
    do p = 1, size(parts)
       allocate(taken(0))
       do k = 1, size(this % term)
          call this % term(k) % restricted(parts(p), p == 1, t, on_part)
          if (on_part) taken = [taken, t]
       end do
       pieces(p) % term = taken
       deallocate(taken)
    end do

  end function residual_partition

  !===================================================================!
  ! Returns the Lagrangian on each part of a partition of its manifold
  ! (manifold_partition): each pairing's law restricted to the part as
  ! a residual's term is (term_restricted), paired with its multiplier
  ! on the part's manifold of the law, of the same declaration, so that
  ! the pairings on one multiplier pair the sum of their laws on each
  ! part as on the whole; and the objective's integral over the part
  ! (objective_restricted). The join of the parts' images adds their
  ! rows at each cut, and its objective is the sum of its parts', the
  ! pieces of one smooth maximum their union's value (joined_objective):
  !
  !      L on B  ->  L_p on B_p,    J = sum over p of J_p
  !===================================================================!

  function lagrangian_partition(this, parts) result(pieces)

    class(continuous_lagrangian), intent(in)  :: this
    type(continuous_manifold)   , intent(in)  :: parts(:)
    type(continuous_lagrangian) , allocatable :: pieces(:)

    type(integrated_pairing), allocatable :: taken(:)
    type(residual_term)                   :: t
    type(continuous_field)                :: lambda
    integer                               :: p, k
    logical                               :: on_part

    if (size(parts) < 1) error stop 'operation_lagrangian: a partition has one part at least'
    allocate(pieces(size(parts)))
    do p = 1, size(parts)
       allocate(taken(0))
       do k = 1, size(this % pair)
          call this % pair(k) % integrand % law % restricted(parts(p), p == 1, t, on_part)
          if (.not. on_part) cycle
          lambda      = this % pair(k) % integrand % multiplier
          lambda % on = t % manifold % identity
          taken = [taken, integrated_pairing(lambda, t)]
       end do
       pieces(p) % pair = taken
       deallocate(taken)
       if (.not. allocated(this % objective)) cycle
       pieces(p) % objective = this % objective
       do k = 1, this % objective % num_pieces()
          pieces(p) % objective % piece(k) = objective_restricted(this % objective % piece(k), parts(p))
       end do
    end do

  end function lagrangian_partition

  !===================================================================!
  ! Returns the restriction of an objective to a part of a partition of
  ! its manifold: its integral over the part, or over the part's face
  ! at its instant, the integrand unchanged, so that the parts'
  ! integrals sum to the whole's.
  ! Invalid input: an objective integrated over a factor of a product,
  ! which a part of the region does not cover.
  !===================================================================!

  function objective_restricted(objective, part) result(piece)

    type(continuous_field)   , intent(in) :: objective
    type(continuous_manifold), intent(in) :: part
    type(continuous_field)                :: piece

    type(continuous_manifold) :: face

    piece = objective
    select case (objective % integrated_part)
    case (WHOLE)
       if (.not. objective % integrated_over % matches(part % cut_from)) then
          error stop 'operation_lagrangian: a partition restricts an objective on the manifold it cuts'
       end if
       if (piece % on % matches(part % cut_from)) piece % on = part % identity
       piece % integrated_over = part % identity
    case (TIME_FACE)
       if (.not. objective % integrated_parent % matches(part % cut_from)) then
          error stop 'operation_lagrangian: a partition restricts an objective on the manifold it cuts'
       end if
       face = part % boundary(part % coordinate('t'), objective % integrated_time)
       if (piece % on % matches(part % cut_from)) then
          piece % on = part % identity
       else if (piece % on % matches(objective % integrated_over)) then
          piece % on = face % identity
       end if
       piece % integrated_over   = face % identity
       piece % integrated_parent = part % identity
    case default
       error stop 'operation_lagrangian: a partition restricts an objective integrated over the whole manifold or &
            &over its face at an instant'
    end select

  end function objective_restricted

  !===================================================================!
  ! Returns the unknowns of the residual, read, the state it solves
  ! for, or those its manifold declares that no law reads, not read
  ! (declared_unknowns)
  !===================================================================!

  function residual_unknowns(this, read) result(names)

    class(continuous_residual), intent(in)  :: this
    logical                   , intent(in)  :: read
    character(len=32)         , allocatable :: names(:)

    names = declared_unknowns(stated_laws(this % term), read)

  end function residual_unknowns

  !===================================================================!
  ! Returns the restriction of a Lagrangian onto a discrete manifold,
  ! the discrete Lagrangian: its laws and its objective with the
  ! derivatives by the manifold's scheme and method, and with its
  ! placement the instants placed by the error of the objective
  ! (image_of)
  !===================================================================!

  function lagrangian_restricted(lagrangian, onto) result(image)

    class(continuous_lagrangian), intent(in) :: lagrangian
    type(discrete_manifold)     , intent(in) :: onto
    type(discrete_lagrangian)                :: image

    image % stated = stated_pairs(lagrangian % pair, onto % scheme)
    if (allocated(lagrangian % objective)) image % objective = lagrangian % objective
    if (allocated(onto % placement)) then
       select type (placement => onto % placement)
       class is (instant_placement)
          call image % image_of(onto, onto % method, placement)
       class default
          error stop 'operation_lagrangian: the instants of a manifold are moved by a placement of the instants'
       end select
    else
       call image % image_of(onto, onto % method)
    end if

  end function lagrangian_restricted

  !===================================================================!
  ! Returns the prolongation of a discrete field onto a continuous
  ! manifold of time: each component the polynomial of the highest
  ! degree the instants determine, by least squares in their
  ! trapezoidal weights (rung)
  !===================================================================!

  function field_prolonged(of, onto) result(prolonged)

    type(discrete_field)     , intent(in) :: of
    type(continuous_manifold), intent(in) :: onto
    type(continuous_field)                :: prolonged

    class(manifold_basis) , allocatable :: basis
    type(continuous_field), allocatable :: part(:)
    type(rung)                          :: step
    integer                             :: k

    if (onto % with_space .or. .not. onto % with_time) error stop &
         &'operation_lagrangian: a field is prolonged onto a manifold of time'
    select type (points => of % on)
    type is (discrete_manifold)
       basis = highest_supported(polynomial_basis(from=onto % span % a, to=onto % span % b, degree=1), points % instant)
       step  = rung(basis, points % instant)
    class default
       error stop 'operation_lagrangian: a field is prolonged from the instants of a manifold'
    end select
    allocate(part(size(of % value, 2)))
    do k = 1, size(part)
       part(k) = basis % field(step % prolongation(of % value(:, k)), onto)
    end do
    prolonged                  = continuous_field(onto, part)
    prolonged % component_name = of % name

  end function field_prolonged

  !===================================================================!
  ! Minimizes a Lagrangian in the functions of time on its manifold:
  ! its restriction onto the discrete manifold is minimized, and its
  ! solution, prolonged to the polynomials its instants determine,
  ! begins Newton's method on the stationarity of L in them, whose
  ! linear steps the restriction preconditions. The degree is raised
  ! while the stationarity exceeds the estimate of the error of the
  ! restriction (operation_ladder).
  !
  !      call L % minimize(field, on=omega_h)
  !      u = field % fields(['u'])
  !===================================================================!

  subroutine lagrangian_minimized(this, solution, on)

    class(continuous_lagrangian), intent(in)  :: this
    type(continuous_field)      , intent(out) :: solution
    type(discrete_manifold)     , intent(in)  :: on

    type(discrete_lagrangian) :: restricted
    type(discrete_field)      :: values, one
    type(ladder)              :: climb
    type(rung)                :: step
    real(dp), allocatable     :: z(:)
    logical                   :: converged
    integer                   :: f, n, k, m

    if (.not. allocated(on % scheme)) error stop 'operation_lagrangian: a Lagrangian is minimized on a discrete &
         &manifold with a chain'
    restricted = restriction(this, onto=on)
    call restricted % minimize(values)
    climb % scheme = on % scheme
    climb % on     = on % instant
    if (allocated(this % objective)) then
       climb % continuous = basis_stationarity(stated_pairs(this % pair), &
            & highest_supported(polynomial_basis(from=on % instant(1), to=on % instant(size(on % instant)), &
            & degree=1), on % instant), this % objective)
    else
       climb % continuous = basis_stationarity(stated_pairs(this % pair), &
            & highest_supported(polynomial_basis(from=on % instant(1), to=on % instant(size(on % instant)), &
            & degree=1), on % instant))
    end if
    associate (g => climb % continuous)
      n    = g % basis % count()
      step = rung(g % basis, on % instant)
      allocate(z(g % num_unknowns()), source=0.0_dp)
      do f = 1, size(g % names)
         one = values % fields([g % names(f)])
         k   = count(g % names(:f) == g % names(f))
         m   = g % first(f)
         if (f <= g % num_expanded()) then
            z(m:m + n - 1) = step % prolongation(one % value(:, k))
         else
            z(m) = one % value(1, k)
         end if
      end do
    end associate
    call climb % minimize(z, values % outcome % estimate, converged)
    solution = climb % continuous % solution(z)
    solution % outcome % converged    = converged
    solution % outcome % stationarity = climb % stationarity
    solution % outcome % estimate     = values % outcome % estimate

  end subroutine lagrangian_minimized

  !===================================================================!
  ! Returns the sum of two discrete Lagrangians on one manifold: the
  ! image of the terms of both in the order summed, each law with its
  ! own chain, the i-th law of the physics the row of the i-th unknown
  ! (united_terms). The points, the approximation along space and the
  ! placement are those of the first; the second shares them, and the
  ! objective has the pieces of both. On the points of two manifolds, or
  ! where either is a join, the sum is their join (joined_lagrangian).
  !
  !      L1_h + L2_h + Lc_h       the laws of u1, u2 and f
  !      L_T,h + L_B,h            the join of the parts on T_h and B_h
  !===================================================================!

  recursive function discrete_sum(a, b) result(this)

    class(discrete_lagrangian), intent(in) :: a, b
    type(discrete_lagrangian)              :: this

    integer :: k

    if (allocated(a % parts) .or. allocated(b % parts) .or. .not. a % points % identity % matches(b % points % identity)) then
       call part_added(this, a)
       call part_added(this, b)
       call this % joined_checked()
       return
    end if
    if (a % points % num_instants() /= b % points % num_instants()) then
       error stop 'operation_lagrangian: discrete Lagrangians are summed on the points of one manifold'
    end if
    if (any([(a % points % instant(k) /= b % points % instant(k), k = 1, a % points % num_instants())]) .or. &
         & (allocated(a % differences) .neqv. allocated(b % differences)) .or. allocated(b % placement)) then
       error stop 'operation_lagrangian: discrete Lagrangians are summed at the instants and with the approximation &
            &along space and the placement of the first'
    end if
    this % stated = [a % stated, b % stated]
    call pieces_added(this % objective, a % objective)
    call pieces_added(this % objective, b % objective)
    if (allocated(a % placement)) then
       call this % image_of(a % points, a % differences, a % placement)
    else
       call this % image_of(a % points, a % differences)
    end if

  end function discrete_sum

  !===================================================================!
  ! Returns the join of discrete Lagrangians on manifolds of one time,
  ! in the order of the terms: the terms on the points of one manifold
  ! summed into one part, a join entering by its parts. Of one term,
  ! the join of that term alone. Every part is at the instants and on
  ! the chain of blocks of the first, and reads its design.
  !
  !      [L_T,h, L_B,h]    the join of the parts on T_h and on B_h
  !===================================================================!

  function joined_discrete_lagrangians(terms) result(this)

    class(discrete_lagrangian), intent(in) :: terms(:)
    type(discrete_lagrangian)              :: this

    integer :: k

    if (size(terms) == 0) error stop 'operation_lagrangian: a join has one part at least'
    do k = 1, size(terms)
       call part_added(this, terms(k))
    end do
    call this % joined_checked()

  end function joined_discrete_lagrangians

  !===================================================================!
  ! Returns the join of the pieces of a Lagrangian on the parts of a
  ! partition (lagrangian_partition), each restricted onto the image of
  ! its part (discrete_partition), which has the whole's scheme and method:
  ! the assembly of the parts, whose rows the join adds at each cut and
  ! whose objectives it sums
  !
  !      L_h = [L_1,h, ..., L_P,h],   L_p,h = restriction(L_p, onto=B_p,h)
  !===================================================================!

  function joined_lagrangian_pieces(pieces, images) result(this)

    type(continuous_lagrangian)    , intent(in)           :: pieces(:)
    type(discrete_manifold)        , intent(in)           :: images(:)
    type(discrete_lagrangian)                             :: this

    type(discrete_lagrangian), allocatable :: parts(:)
    integer                                :: p

    if (size(pieces) /= size(images)) then
       error stop 'operation_lagrangian: the pieces of a partition are discretized on one image each'
    end if
    allocate(parts(size(pieces)))
    do p = 1, size(pieces)
       parts(p) = restriction(pieces(p), onto=images(p))
    end do
    this = joined_discrete_lagrangians(parts)

  end function joined_lagrangian_pieces

  !===================================================================!
  ! Returns the join of discrete residuals on manifolds of one time, in
  ! the order of the terms, one on the points of each manifold, a join
  ! entering by its parts
  !
  !      [R_T,h, R_B,h]    the join of the parts on T_h and on B_h
  !===================================================================!

  function joined_discrete(terms) result(this)

    class(discrete_residual), intent(in) :: terms(:)
    type(discrete_residual)              :: this

    integer :: k

    if (size(terms) == 0) error stop 'operation_lagrangian: a join has one part at least'
    do k = 1, size(terms)
       call part_added(this, terms(k))
    end do
    call this % joined_checked()

  end function joined_discrete

  !===================================================================!
  ! Returns the join of the pieces of a residual on the parts of a
  ! partition (residual_partition), each restricted onto the image of
  ! its part (discrete_partition), which has the whole's scheme and method:
  ! the assembly of the parts, whose rows the join adds at each cut
  !
  !      R_h = [R_1,h, ..., R_P,h],   R_p,h = restriction(R_p, onto=B_p,h)
  !===================================================================!

  function joined_pieces(pieces, images) result(this)

    type(continuous_residual)      , intent(in)           :: pieces(:)
    type(discrete_manifold)        , intent(in)           :: images(:)
    type(discrete_residual)                               :: this

    type(discrete_residual), allocatable :: parts(:)
    integer                              :: p

    if (size(pieces) /= size(images)) then
       error stop 'operation_lagrangian: the pieces of a partition are discretized on one image each'
    end if
    allocate(parts(size(pieces)))
    do p = 1, size(pieces)
       parts(p) = restriction(pieces(p), onto=images(p))
    end do
    this = joined_discrete(parts)

  end function joined_pieces

  !===================================================================!
  ! Adds a discretization to a join: a part of its own after the
  ! others, or, a discrete Lagrangian on the points of a part's
  ! manifold, summed into that part by their terms as stated; a join
  ! enters by its parts. Each part is stored as a discrete Lagrangian,
  ! its terms as stated those of a discrete Lagrangian added, none
  ! those of a discrete residual, whose march in the join is the
  ! discretization's either way.
  !===================================================================!

  recursive subroutine part_added(join, term)

    class(discrete_minimand)  , intent(inout) :: join
    class(discrete_minimand)  , intent(in)    :: term

    class(minimand), allocatable :: previous(:)
    type(discrete_lagrangian)    :: one
    integer                      :: p, n

    if (allocated(term % parts)) then
       select type (inner => term % parts)
       type is (discrete_lagrangian)
          do p = 1, size(inner)
             call part_added(join, inner(p))
          end do
       end select
       return
    end if
    ! the term's discretization, and its terms as stated where it is a
    ! discrete Lagrangian
    one % discrete_minimand = term
    select type (term)
    class is (discrete_lagrangian)
       if (allocated(term % stated)) one % stated = term % stated
    end select
    n = 0
    if (allocated(join % parts)) n = size(join % parts)
    ! on the points of a part's manifold, summed into that part
    if (n > 0) then
       select type (old => join % parts)
       type is (discrete_lagrangian)
          do p = 1, n
             if (.not. old(p) % points % identity % matches(one % points % identity)) cycle
             if (.not. (allocated(old(p) % stated) .and. allocated(one % stated))) then
                error stop 'operation_lagrangian: a join has one discrete residual on the points of each manifold'
             end if
             old(p) = discrete_sum(old(p), one)
             return
          end do
       end select
    end if
    ! otherwise a part of its own after the others
    call move_alloc(join % parts, previous)
    allocate(discrete_lagrangian :: join % parts(n + 1))
    select type (grown => join % parts)
    type is (discrete_lagrangian)
       if (n > 0) then
          select type (previous)
          type is (discrete_lagrangian)
             grown(1:n) = previous
          end select
       end if
       grown(n + 1) = one
    end select

  end subroutine part_added

  !===================================================================!
  ! Sets the image of the terms stated on the points: discretized where
  ! the laws state a law for every unknown they read, one equation per
  ! unknown read; otherwise the points, the approximation along space
  ! and the placement alone, the laws formed in a sum that states the
  ! others. Invalid input: a placement of the instants of laws of
  ! several chains, on a manifold without time, or of a Lagrangian
  ! without an objective.
  !===================================================================!

  subroutine image_of(this, points, space, placement)

    class(discrete_lagrangian)     , intent(inout)        :: this
    type(discrete_manifold)        , intent(in)           :: points
    class(derivative_approximation), intent(in), optional :: space
    class(instant_placement)       , intent(in), optional :: placement

    type(stated_term)     , allocatable :: stated(:), term(:)
    type(functional_sum)  , allocatable :: objective
    character(len=32)     , allocatable :: names(:)
    logical               , allocatable :: reads(:)
    integer                             :: physics, nf

    stated = this % stated
    if (allocated(this % objective)) objective = this % objective
    call united_terms(stated, term, physics, names)
    if (physics > 0) then
       call read_unknowns(term, physics, reads, nf, objective)
       if (nf <= size(reads) .and. size(term(physics) % equation) < nf) then
          this % points = points
          if (present(space)) allocate(this % differences, source=space)
          if (present(placement)) then
             if (allocated(this % placement)) deallocate(this % placement)
             allocate(this % placement, source=placement)
          end if
          this % over_images = identity(1, everywhere=.true.)
          return
       end if
    end if
    call discretized(this, stated, points, space, objective)

    ! the placement, of the instants of laws of one chain, by the error
    ! of the objective or of the steps
    if (present(placement)) then
       if (allocated(this % unknown_schemes)) then
          error stop 'operation_lagrangian: a placement places the instants of laws of one chain'
       end if
       if (.not. this % with_chain) then
          error stop 'operation_lagrangian: a placement places instants; the manifold has no time'
       end if
       if (.not. allocated(this % objective)) then
          error stop 'operation_lagrangian: a placement places the instants by the error of the objective; &
               &the Lagrangian has none'
       end if
       if (allocated(this % placement)) deallocate(this % placement)
       allocate(this % placement, source=placement)
    end if

  end subroutine image_of

  !===================================================================!
  ! Returns the unknowns of the state of the Lagrangian, read, those
  ! its laws and its objective read, or those its manifold declares
  ! that none reads, not read (declared_unknowns); its multipliers and
  ! its design are its unknowns as well, written in its formula
  !===================================================================!

  function lagrangian_unknowns(this, read) result(names)

    class(continuous_lagrangian), intent(in)  :: this
    logical                     , intent(in)  :: read
    character(len=32)           , allocatable :: names(:)

    if (allocated(this % objective)) then
       names = declared_unknowns(stated_pairs(this % pair), read, this % objective)
    else
       names = declared_unknowns(stated_pairs(this % pair), read)
    end if

  end function lagrangian_unknowns

  !===================================================================!
  ! Minimizes the discrete Lagrangian on the points of its manifold,
  ! the march as stated: over the instants its placement moves, and
  ! over the design its pins leave free, at the design where dJ/ds = 0
  ! along the free coordinates, the stationarity of L_h in the design
  ! once the pins that would fix them are removed.
  !
  !      a placement         its member places the instants (placed)
  !      every coordinate    zero_at_design
  !        pinned
  !      a free coordinate   newton on the stationarity of the design
  !        or an inequality    (design_stationarity)
  !
  ! Free design. The design is found by newton on the stationarity of
  ! the design (design_stationarity), from the value the manifold
  ! states, each iterate the zero with the design prescribed there, the
  ! gradient -kappa and the hessian -dkappa/ds from the expansion of
  ! order one along each design coordinate: the reduced-space method.
  ! Its unknowns are z = (s, mu), the design and one multiplier for each
  ! law on the design, and its rows
  !
  !      F(z) = [ dJ/ds + A^T mu                         ]
  !             [ c_k                    each equality   ]
  !             [ phi(mu_k, -c_k)        each inequality ]
  !
  !      phi(a, b) = a + b - sqrt(a^2 + b^2),   Fischer and Burmeister,
  !
  ! zero where mu_k >= 0, c_k <= 0 and mu_k c_k = 0. No penalty and no
  ! barrier enters it: an inequality is a row of F. Each step solves
  !
  !      (A + sigma M) p = -F,    z <- z + alpha p,
  !
  ! A the jacobian of F, M the identity on the design rows and sigma
  ! the least shift that makes the hessian positive definite along the
  ! laws that bind, alpha halved until a filter of J and the violation
  ! of the laws accepts the trial (Fletcher and Leyffer; Wachter and
  ! Biegler).
  !
  ! The stop. The iteration ends where |F| is below the tolerance of the
  ! design times the larger of one and |dJ/ds + A^T mu| at the start,
  ! and the solution is the zero at that design. The discrete minimizer
  ! by states the tolerance of the design and the most iterates, 1e-10
  ! and 50 where by is absent or does not state them. An iteration that
  ! reaches the most iterates unconverged, or whose every trial from an
  ! iterate is refused, prints so and returns an outcome not converged
  ! with the last design accepted: the solution is the
  ! zero at that design, and the multipliers are those of that iterate.
  ! They are not the rates of J, which the multipliers are at a
  ! stationary point alone. The conditions reached are printed with the
  ! iteration.
  !
  !      reached              outcome             solution
  !      the tolerance        converged           at the zero
  !      the most iterates    not converged       at the last design
  !                                               accepted
  !
  ! The multipliers are returned under the law's name, those of the
  ! design returned. A free design requires an objective or a law on the
  ! design, the equations paired with their multiplier, and the
  ! expansion of order one along each design coordinate.
  !
  ! Pins. An equality on the design pins design coordinates at the
  ! values the manifold states, nu_k - nu_k0 = 0. The step is along
  ! the free coordinates alone: a pinned one has a zero gradient, the
  ! unit row and column in the hessian, and a zero column in A. The
  ! multiplier of each pin is returned under its name, the stationarity
  ! of L in its coordinate, minus the rate of the least J along nu_k0,
  ! the free coordinates found again at each value:
  !
  !      lambda_k = -(dJ/dnu_k + (A^T mu)_k)
  !
  ! With every coordinate pinned the iteration ends at its first
  ! iterate, where each inequality is met with mu = 0.
  !
  ! The multipliers of the laws on the design are zero at the first
  ! iterate, or those of the minimizer's design_multipliers: with the
  ! hessian by the expansion, the first iterate's is the Lagrangian's at
  ! them, so that a design begun from an earlier iteration's weights
  ! and multipliers takes Newton's step of the Lagrangian at once.
  !
  ! An inequality on a functional of the state (an integral or a smooth
  ! maximum over the manifold) has its value and its gradient from the
  ! expansion of the state, and enters the reverse sweep times its
  ! multiplier: the hessian of the model is that of the Lagrangian
  ! J + mu . c.
  !
  ! A design at which a state is not solved, a block of its march whose
  ! Newton iteration does not converge, is no iterate: F there is not a
  ! number, and the trial to it is refused and halved. The state not
  ! solved at the design the iteration starts from stops the program,
  ! no step having led there.
  !===================================================================!

  recursive subroutine lagrangian_solved_on_points(this, solution, estimate, by)

    class(discrete_lagrangian), intent(in)           :: this
    type(discrete_field)      , intent(out)          :: solution
    type(discrete_field)      , intent(in)           :: estimate
    type(discrete_minimizer)  , intent(in), optional :: by

    type(discrete_minimand)               :: iterate(1)
    type(discrete_field)                  :: estimates(1), solutions(1)
    type(discrete_lagrangian)             :: on_instants
    class(instant_placement), allocatable :: placement
    type(design_stationarity)             :: stationarity

    ! the instants placed by the placement, which reads the Lagrangian
    ! on the instants as they stand
    if (allocated(this % placement)) then
       if (present(by)) then
          if (by % checkpoint > 0 .or. by % snapshots > 0) then
             error stop 'operation_lagrangian: a placement of the instants reads the stages of every step, which a &
                  &checkpoint or snapshot schedule does not retain'
          end if
       end if
       on_instants = this
       call move_alloc(on_instants % placement, placement)
       call placement % placed(on_instants, estimate, solution, by=by)
       return
    end if
    if (.not. this % seeks_design()) then
       call this % discrete_minimand % solved_on_points(solution, estimate, by)
       return
    end if
    if (.not. (this % with_adjoint .and. (allocated(this % objective) .or. this % constrained_design()))) then
       error stop 'operation_lagrangian: a design coordinate that no pin fixes is free, and is found where &
            &dJ/ds = 0, which requires an objective or a law on the design, and the equations paired with &
            &their multiplier'
    end if
    iterate(1) = this % discrete_minimand
    ! the estimate in an array of its own: a constructor passed straight
    ! as an argument is a temporary the compiler in use mishandles
    estimates(1) = estimate
    stationarity = design_stationarity(iterate, estimates, by)
    call stationarity % zero(solutions)
    solution = solutions(1)

  end subroutine lagrangian_solved_on_points

  !===================================================================!
  ! Minimizes a join of discrete Lagrangians on the points of its
  ! parts, the march as stated: where a design coordinate is fixed by
  ! the pin of no part, or a part states a law that constrains the
  ! design, the design is found by the iteration on it, each part a
  ! member (design_stationarity); otherwise the join is solved at the
  ! design its pins state, the image's own minimization. Invalid input:
  ! a part with a placement, which would move its instants.
  !===================================================================!

  recursive subroutine lagrangian_solved_on_parts(this, solutions, estimates, by)

    class(discrete_lagrangian), intent(in)            :: this
    type(discrete_field)      , intent(out)           :: solutions(:)
    type(discrete_field)      , intent(in)            :: estimates(:)
    type(discrete_minimizer)  , intent(in) , optional :: by

    type(discrete_minimand)   :: iterates(1)
    type(design_stationarity) :: stationarity
    integer                   :: p

    select type (parts => this % parts)
    type is (discrete_lagrangian)
       do p = 1, size(parts)
          if (allocated(parts(p) % placement)) then
             error stop 'operation_lagrangian: a join is solved at the instants of its parts, which no placement moves'
          end if
       end do
    end select
    if (.not. this % seeks_design()) then
       call this % discrete_minimand % solved_on_parts(solutions, estimates, by)
       return
    end if

    ! a design coordinate that a pin of no part fixes, or a law on the
    ! design: the iteration on the design, each part a member of it
    iterates(1) = this % discrete_minimand
    stationarity = design_stationarity(iterates, estimates, by)
    call stationarity % zero(solutions)

  end subroutine lagrangian_solved_on_parts

  !===================================================================!
  ! Returns the reach of each member of the placements: the whole
  ! horizon, an equidistribution's and equal steps'; one step, the
  ! stability limit's and the error controller's
  !===================================================================!

  pure integer function equidistribution_reach(this) result(reach)

    class(equidistribution), intent(in) :: this

    reach = REACH_HORIZON

  end function equidistribution_reach

  pure integer function fixed_steps_reach(this) result(reach)

    class(fixed_steps), intent(in) :: this

    reach = REACH_HORIZON

  end function fixed_steps_reach

  pure integer function stability_limit_reach(this) result(reach)

    class(stability_limit), intent(in) :: this

    reach = REACH_STEP

  end function stability_limit_reach

  pure integer function error_controller_reach(this) result(reach)

    class(error_controller), intent(in) :: this

    reach = REACH_STEP

  end function error_controller_reach

  !===================================================================!
  ! Returns whether a measure weighs the local error of each step by
  ! its influence: the goal's and the design's do, the local error's is
  ! the local error itself
  !===================================================================!

  pure logical function measure_weighted(this)

    class(error_measure), intent(in) :: this

    measure_weighted = .true.

  end function measure_weighted

  pure logical function local_weighted(this)

    class(local_error), intent(in) :: this

    local_weighted = .false.

  end function local_weighted

  !===================================================================!
  ! Returns the measure of a placement: the one it states, or without
  ! one the error of the objective, and of the design found where the
  ! design is free
  !===================================================================!

  function measure_of(this, image) result(measure)

    class(instant_placement), intent(in) :: this
    class(discrete_minimand), intent(in) :: image
    class(error_measure), allocatable    :: measure

    if (allocated(this % measure)) then
       allocate(measure, source=this % measure)
    else if (image % free_design()) then
       allocate(design_error :: measure)
    else
       allocate(goal_error :: measure)
    end if

  end function measure_of

  !===================================================================!
  ! Measures the error of a solution of the Lagrangian on its own
  ! instants by the placement's measure: each point's part, the
  ! uncertainty of their sum and the scale, one where absolute. Every
  ! measure may read the solution's disagreement along time and the
  ! enrichment solved on the same instants at the design found, Q+;
  ! work adds the solves of the enrichment's march and of the measure.
  !
  !      placement round r: instants n  measure A  sum eta S
  !                         J+(Q+) - J D  uncertainty U
  !===================================================================!

  recursive subroutine round_measured(this, image, solution, part, uncertainty, scale, round, work, by)

    class(instant_placement), intent(in)           :: this
    class(discrete_minimand), intent(in)           :: image
    type(discrete_field)    , intent(in)           :: solution
    real(dp), allocatable   , intent(out)          :: part(:)
    real(dp)                , intent(out)          :: uncertainty, scale
    integer                 , intent(in)           :: round
    integer                 , intent(inout)        :: work
    type(discrete_minimizer), intent(in), optional :: by

    class(discrete_minimand), allocatable :: on_points
    class(error_measure)    , allocatable :: measure
    type(discrete_minimand)               :: plus
    type(discrete_field)                  :: at_points, enriched, objective_field
    real(dp), allocatable                 :: eta(:), total(:), total_plus(:)
    character(len=32), allocatable        :: names(:)
    integer                               :: nf, count

    ! the Lagrangian on the solution's instants, its chain of as many
    ! blocks
    allocate(on_points, source=image)
    select type (on => solution % on)
    type is (discrete_manifold)
       on_points % points = on
    end select
    count = on_points % points % num_instants()
    if (on_points % schemes % num_blocks() /= count) on_points % schemes = on_points % schemes % extension(count)
    nf = on_points % manifold % num_unknowns
    allocate(names(nf))
    names = on_points % manifold % unknown_name(1:nf)
    eta   = on_points % time_disagreement(solution, by=by)

    ! the enrichment solved on the same instants, at the design found
    plus = on_points
    plus % schemes      = on_points % chain_of_enrichment()
    plus % with_adjoint = .false.
    at_points = discrete_field(plus % points, solution % value(:, 1:nf), names)
    call plus % zero_at_design(at_points, enriched, by=by)
    work = work + plus % schemes % work()

    ! the measure's parts, the uncertainty and the scale
    allocate(measure, source=this % measure_of(on_points))
    call measure % contributions(on_points, solution, enriched, eta, round, part, uncertainty, scale, work, by=by)
    if (this % absolute) scale = 1.0_dp
    objective_field = on_points % objective % at(solution)
    total           = objective_field % value(1, :)
    objective_field = plus % objective % at(enriched)
    total_plus      = objective_field % value(1, :)
    if (verbosity >= 1) print '(a, i0, a, i0, a, es12.4, a, es12.4, a, es12.4, a, es10.2)', 'placement round ', &
         & round, ': instants ', count, '  measure ', sum(part), '  sum eta ', sum(eta), '  J+(Q+) - J ', &
         & total_plus(1) - total(1), '  uncertainty ', uncertainty

  end subroutine round_measured

  !===================================================================!
  ! Returns the parts of the local error: at each point the local error
  ! of the step into it (local_errors), its uncertainty none, its scale
  ! the largest value of the unknowns, at least one
  !===================================================================!

  subroutine local_contributions(this, image, solution, enriched, eta, round, part, uncertainty, scale, work, by)

    class(local_error)      , intent(in)           :: this
    class(discrete_minimand), intent(in)           :: image
    type(discrete_field)    , intent(in)           :: solution, enriched
    real(dp)                , intent(in)           :: eta(:)
    integer                 , intent(in)           :: round
    real(dp), allocatable   , intent(out)          :: part(:)
    real(dp)                , intent(out)          :: uncertainty, scale
    integer                 , intent(inout)        :: work
    type(discrete_minimizer), intent(in), optional :: by

    integer :: solves, nf

    part        = image % local_errors(solution, work=solves, by=by)
    work        = work + solves
    uncertainty = 0.0_dp
    nf          = image % manifold % num_unknowns
    scale       = max(1.0_dp, maxval(abs(solution % value(:, 1:nf))))

  end subroutine local_contributions

  !===================================================================!
  ! Returns the parts of the error of the objective: at each point
  ! |eta|, its part of the disagreement along time; the uncertainty the
  ! difference of the sum of eta from J+(Q+) - J(Q); the scale |J| for
  ! an objective on a face or weighted, the sum of |w f| over the
  ! quadrature's nodes otherwise
  !===================================================================!

  subroutine goal_contributions(this, image, solution, enriched, eta, round, part, uncertainty, scale, work, by)

    class(goal_error)       , intent(in)           :: this
    class(discrete_minimand), intent(in)           :: image
    type(discrete_field)    , intent(in)           :: solution, enriched
    real(dp)                , intent(in)           :: eta(:)
    integer                 , intent(in)           :: round
    real(dp), allocatable   , intent(out)          :: part(:)
    real(dp)                , intent(out)          :: uncertainty, scale
    integer                 , intent(inout)        :: work
    type(discrete_minimizer), intent(in), optional :: by

    type(discrete_field)  :: objective_field
    real(dp), allocatable :: total(:), total_plus(:)

    part            = abs(eta)
    objective_field = image % objective % at(solution)
    total           = objective_field % value(1, :)
    objective_field = image % objective % at(enriched)
    total_plus      = objective_field % value(1, :)
    uncertainty     = abs(sum(eta) - (total_plus(1) - total(1)))
    scale           = objective_scale(image % objective, solution, image % points % instant)

  end subroutine goal_contributions

  !===================================================================!
  ! Returns the scale a tolerance on the error of an objective is
  ! relative to: the sum over the steps of |w f| over the quadrature's
  ! nodes, f the sum of the integrands of its integrals along time, and
  ! the magnitude of each piece on a face of time or weighted
  !===================================================================!

  function objective_scale(objective, solution, instant) result(scale)

    type(functional_sum), intent(in) :: objective
    type(discrete_field), intent(in) :: solution
    real(dp)            , intent(in) :: instant(:)
    real(dp)                         :: scale

    real(dp), allocatable :: gradient(:,:,:), partial(:,:), density(:), one(:)
    type(discrete_field)  :: value
    integer               :: k

    scale = 0.0_dp
    do k = 1, objective % num_pieces()
       associate (piece => objective % piece(k))
         if (piece % integrated_part == TIME_FACE .or. piece % weight > 0.0_dp) then
            value = piece % at(solution)
            scale = scale + abs(value % value(1, 1))
            cycle
         end if
         call piece % differential(solution, gradient, partial, one)
       end associate
       if (allocated(density)) then
          density = density + one
       else
          density = one
       end if
    end do
    if (allocated(density)) scale = scale + &
         & stepwise_scale(solution % node_weight, density, solution % node_position, instant)

  end function objective_scale

  !===================================================================!
  ! Returns the parts of the error of the design. The design free, the
  ! error of the design found (design_disagreement): at each point
  ! |H^(-1) d eta / dnu|, the uncertainty of their sum, and the scale
  ! the norm of the design. The design pinned, the error of the
  ! gradient of the objective in the design: at each point the norm of
  ! d eta / dnu, its part of the disagreement expanded along each design
  ! coordinate; the uncertainty the distance of their sum from the
  ! difference of the gradients of J+ at Q+ and of J at Q; the scale
  ! the norm of the gradient. Invalid input: the design pinned, an
  ! expansion other than one of order one at least along each design
  ! coordinate.
  !===================================================================!

  subroutine design_contributions(this, image, solution, enriched, eta, round, part, uncertainty, scale, work, by)

    class(design_error)     , intent(in)           :: this
    class(discrete_minimand), intent(in)           :: image
    type(discrete_field)    , intent(in)           :: solution, enriched
    real(dp)                , intent(in)           :: eta(:)
    integer                 , intent(in)           :: round
    real(dp), allocatable   , intent(out)          :: part(:)
    real(dp)                , intent(out)          :: uncertainty, scale
    integer                 , intent(inout)        :: work
    type(discrete_minimizer), intent(in), optional :: by

    type(discrete_field)  :: objective_field
    real(dp), allocatable :: total(:), total_plus(:), slope(:), slope_plus(:), shift(:), derivative(:,:), again(:)
    integer , allocatable :: column(:)
    integer               :: nd, i, p

    objective_field = image % objective % at(solution)
    total           = objective_field % value(1, :)
    objective_field = image % objective % at(enriched)
    total_plus      = objective_field % value(1, :)
    nd         = size(image % points % expansion % at)
    slope      = [(total(1 + image % points % expansion % column(i, 1)), i = 1, nd)]
    slope_plus = [(total_plus(1 + image % points % expansion % column(i, 1)), i = 1, nd)]
    if (image % free_design()) then
       call image % design_disagreement(solution, slope, slope_plus, part, uncertainty, shift, by=by)
       work = work + image % schemes % work()
       if (verbosity >= 1) print '(a, i0, a, *(es12.4))', 'placement round ', round, ': nu* - nu_h estimated ', shift
       scale = norm2(image % points % expansion % at)
       return
    end if

    ! the design pinned: the error of the gradient
    if (.not. image % points % expansion % along_each_coordinate() .or. image % points % expansion % order < 1) then
       error stop 'operation_lagrangian: the error of the gradient in a pinned design is read by the expansion along &
            &each design coordinate, of order one at least'
    end if
    again  = image % time_disagreement(solution, derivative=derivative, by=by)
    column = [(image % points % expansion % column(i, 1), i = 1, nd)]
    allocate(part(size(derivative, 1)))
    do p = 1, size(derivative, 1)
       part(p) = norm2(derivative(p, column))
    end do
    uncertainty = norm2(sum(derivative(:, column), dim=1) - (slope_plus - slope))
    scale       = norm2(slope)

  end subroutine design_contributions

  !===================================================================!
  ! Places the instants by the rounds of an equidistribution. Each
  ! round solves the Lagrangian on the instants as they stand (the
  ! design free, from the design the round before found) and measures
  ! the error of its solution, step by step, by the placement's measure
  ! (round_measured): e_k, the uncertainty of their sum and the scale.
  ! A = e_1 + e_2 + ... is the measure the placement lowers. Stated no
  ! measure, e_k is |eta_k|, the disagreement along time, its
  ! uncertainty the difference of eta_1 + eta_2 + ... from J+(Q+) -
  ! J(Q), Q+ the solution of the enrichment on the same instants; with
  ! the design free, the error of the design found, its part of each
  ! step and its uncertainty by design_disagreement.
  !
  !      solve on the instants --> e_k --> A --> place the instants
  !        ^                                            |
  !        +--------------------------------------------+
  !
  ! At a count of instants the rounds place them again
  ! (placement_instants), each solving from the solution's values at
  ! the same points, until a round does not lower A (rejected, the
  ! round before taken) or lowers it by less than the uncertainty
  ! (taken): the placement at that count is then settled.
  !
  ! To a tolerance the settled placement is returned, met, where its A
  ! is within the tolerance times the measure's scale. Otherwise the
  ! count of steps is raised to the one at which A, falling as the
  ! steps to the power -r, would meet the tolerance, at least by one, r
  ! the lowest order of the chain's families until two counts observe
  ! the order themselves;
  !
  !      steps' = max(steps + 1, ceil(steps (A / (tol scale))^(1/r)))
  !
  ! the chain is extended to it (chain % extension), the instants
  ! placed at that count, and the next round solves from the solution's
  ! values interpolated along time. A settled A that does not fall
  ! below that of the count before returns the count before, and one
  ! within the uncertainty of the estimate is returned: the outcome is
  ! unmet, the refinement no longer resolved by the estimate.
  !
  ! A density zero over every step returns the placement. No stop is a
  ! chosen number. work is the solves of the marches of every round,
  ! the solution's at the design found and the enrichment's, and of
  ! the measure's; with a pool, which counts its own, none. Invalid
  ! input: with a pool, a measure other than the error of the
  ! objective, by which the pool chooses its families.
  !===================================================================!

  recursive subroutine equidistribution_placed(this, image, estimate, solution, work, by)

    class(equidistribution) , intent(in)            :: this
    class(discrete_minimand), intent(in)            :: image
    type(discrete_field)    , intent(in)            :: estimate
    type(discrete_field)    , intent(out)           :: solution
    integer                 , intent(out), optional :: work
    type(discrete_minimizer), intent(in) , optional :: by

    class(discrete_minimand), allocatable :: iterate
    type(discrete_field)                  :: start, trial, settled
    real(dp), allocatable                 :: goal(:), accepted_goal(:), position(:)
    character(len=32), allocatable        :: names(:)
    real(dp)                              :: measure, measure_before, accepted, uncertainty, accepted_uncertainty
    real(dp)                              :: scale, accepted_scale, settled_measure, rate
    integer                               :: round, rounds, nf, b, count, settled_count, solves

    if (present(work)) work = 0
    if (allocated(this % pool)) then
       if (allocated(this % measure)) then
          select type (measure => this % measure)
          type is (goal_error)
          class default
             error stop 'operation_lagrangian: a pool of families is chosen by the error of the objective (goal_error)'
          end select
       end if
       call this % pool_iteration(image, estimate, solution, by=by)
       return
    end if
    if (this % work > 0) then
       error stop 'operation_lagrangian: the least error at a work is chosen with a pool of families'
    end if
    allocate(iterate, source=image)
    nf    = iterate % manifold % num_unknowns
    allocate(names(nf))
    names = iterate % manifold % unknown_name(1:nf)
    ! the order A falls at with the count of steps until two counts
    ! observe one: the lowest of the chain's families
    rate = lowest_accuracy(iterate % schemes)
    start = estimate
    settled_count = 0
    round  = 0
    rounds = 0
    solves = 0
    measure_before = huge(1.0_dp)
    do
       round  = round + 1
       rounds = rounds + 1
       count  = iterate % points % num_instants()
       call iterate % minimized(trial, start, by)
       solves = solves + iterate % schemes % work()
       call this % round_measured(iterate, trial, goal, uncertainty, scale, rounds, solves, by=by)
       measure = sum(goal)

       ! at the count: the round taken, or the round before
       if (round == 1 .or. measure < measure_before) then
          solution = trial
          accepted = measure
          accepted_goal = goal
          accepted_uncertainty = uncertainty
          accepted_scale = scale
          if (.not. (round > 1 .and. measure_before - measure < accepted_uncertainty)) then
             measure_before = measure
             position = iterate % placement_instants(solution, accepted_goal, count)
             if (size(position) == 0) then
                if (verbosity >= 1) print '(a)', 'placement: the estimate is zero over every step'
                exit
             end if
             call place(position)
             cycle
          end if
       end if

       ! the placement at the count settled
       if (this % tolerance <= 0.0_dp) exit
       if (settled_count > 0) then
          if (accepted >= settled_measure) then
             solution = settled
             if (verbosity >= 1) print '(a)', 'placement unmet: the refinement does not lower the measure; the &
                  &count before returned'
             exit
          end if
          rate = log(settled_measure / accepted) / log(real(count - 1, dp) / real(settled_count - 1, dp))
       end if
       if (accepted <= this % tolerance * accepted_scale) then
          if (verbosity >= 1) print '(a)', 'placement met: the measure is within the tolerance'
          exit
       end if
       if (accepted <= accepted_uncertainty) then
          if (verbosity >= 1) print '(a)', 'placement unmet: the measure is within the uncertainty of the estimate'
          exit
       end if
       settled         = solution
       settled_measure = accepted
       settled_count   = count
       count = 1 + max(count, ceiling(real(count - 1, dp) * (accepted / (this % tolerance * accepted_scale)) &
            & **(1.0_dp / rate)))
       position = iterate % placement_instants(solution, accepted_goal, count)
       if (size(position) == 0) then
          if (verbosity >= 1) print '(a)', 'placement: the estimate is zero over every step'
          exit
       end if
       call place(position)
       round = 0
       measure_before = huge(1.0_dp)
    end do
    if (present(work)) work = solves

  contains

    !-----------------------------------------------------------------!
    ! Sets the instants placed at their count, the chain extended to
    ! it, and the next estimate the solution's values along time there
    !-----------------------------------------------------------------!

    subroutine place(t)

      real(dp), intent(in) :: t(:)

      select type (on => solution % on)
      type is (discrete_manifold)
         iterate % points = on
      end select
      if (size(t) /= iterate % points % num_instants()) iterate % schemes = iterate % schemes % extension(size(t))
      call iterate % points % set_instants(t)
      start = discrete_field(iterate % points, values_along(solution, iterate % points, nf), names)

    end subroutine place

  end subroutine equidistribution_placed

  !===================================================================!
  ! Places the instants at equal steps over the interval, at the count
  ! of the image's instants, or with a tolerance at the count whose
  ! measure meets it: each round solves the Lagrangian at equal steps
  ! and measures the error of its solution (round_measured), and the
  ! count is raised as an equidistribution raises it, by the order the
  ! measure falls at with the count, the lowest of the chain's families
  ! until two counts observe it,
  !
  !      steps' = max(steps + 1, ceil(steps (A / (tol scale))^(1/r))).
  !
  ! A measure that does not fall returns the count before, and one
  ! within the uncertainty of its estimate is returned, both unmet.
  ! work is the solves of every round's marches and measures.
  !===================================================================!

  recursive subroutine fixed_steps_placed(this, image, estimate, solution, work, by)

    class(fixed_steps)      , intent(in)            :: this
    class(discrete_minimand), intent(in)            :: image
    type(discrete_field)    , intent(in)            :: estimate
    type(discrete_field)    , intent(out)           :: solution
    integer                 , intent(out), optional :: work
    type(discrete_minimizer), intent(in) , optional :: by

    class(discrete_minimand), allocatable :: iterate
    type(discrete_field)                  :: start, trial, before
    real(dp), allocatable                 :: part(:)
    character(len=32), allocatable        :: names(:)
    real(dp)                              :: measure, measure_before, uncertainty, scale, rate, t_first, t_last
    integer                               :: nf, count, count_before, rounds, solves

    allocate(iterate, source=image)
    nf = iterate % manifold % num_unknowns
    allocate(names(nf))
    names   = iterate % manifold % unknown_name(1:nf)
    rate    = lowest_accuracy(iterate % schemes)
    count   = iterate % points % num_instants()
    t_first = iterate % points % instant(1)
    t_last  = iterate % points % instant(count)
    count_before   = 0
    measure_before = huge(1.0_dp)
    rounds = 0
    solves = 0
    call equal_steps(count, estimate)
    do
       rounds = rounds + 1
       call iterate % minimized(trial, start, by)
       solves = solves + iterate % schemes % work()
       solution = trial
       if (this % tolerance <= 0.0_dp) exit
       call this % round_measured(iterate, trial, part, uncertainty, scale, rounds, solves, by=by)
       measure = sum(part)
       if (count_before > 0) then
          if (measure >= measure_before) then
             solution = before
             if (verbosity >= 1) print '(a)', 'equal steps unmet: the refinement does not lower the measure; the count &
                  &before returned'
             exit
          end if
          rate = log(measure_before / measure) / log(real(count - 1, dp) / real(count_before - 1, dp))
       end if
       if (measure <= this % tolerance * scale) then
          if (verbosity >= 1) print '(a)', 'equal steps met: the measure is within the tolerance'
          exit
       end if
       if (measure <= uncertainty) then
          if (verbosity >= 1) print '(a)', 'equal steps unmet: the measure is within the uncertainty of the estimate'
          exit
       end if
       before         = trial
       measure_before = measure
       count_before   = count
       count = 1 + max(count, ceiling(real(count - 1, dp) * (measure / (this % tolerance * scale))**(1.0_dp / rate)))
       call equal_steps(count, trial)
    end do
    if (present(work)) work = solves

  contains

    !-----------------------------------------------------------------!
    ! Sets n instants equally spaced over the interval, the chain
    ! extended to them, and the estimate a field's values along time
    ! there
    !-----------------------------------------------------------------!

    subroutine equal_steps(n, from)

      integer             , intent(in) :: n
      type(discrete_field), intent(in) :: from

      integer :: k

      if (n /= iterate % points % num_instants()) iterate % schemes = iterate % schemes % extension(n)
      call iterate % points % set_instants([(t_first + (t_last - t_first) * real(k - 1, dp) / real(n - 1, dp), k = 1, n)])
      start = discrete_field(iterate % points, values_along(from, iterate % points, nf), names)

    end subroutine equal_steps

  end subroutine fixed_steps_placed

  !===================================================================!
  ! Places the instants one step at a time at the stability limit
  ! (stability_steps), the march stepped (stepped_march) from the
  ! image's first instant, its first step the longest; the design free,
  ! the Lagrangian is then minimized on the instants placed. With a
  ! tolerance, the solution's measure (round_measured) shortens the
  ! longest step by the order it falls at, as fixed steps raise their
  ! count,
  !
  !      longest' = longest min((n - 1) / n, (tol scale / A)^(1/r)),
  !
  ! until the measure meets the tolerance; a measure that does not fall,
  ! or a count that does not change, the limit setting every step,
  ! returns the placement before, unmet. work is the solves of every
  ! march and measure.
  !===================================================================!

  recursive subroutine stability_limit_placed(this, image, estimate, solution, work, by)

    class(stability_limit)  , intent(in)            :: this
    class(discrete_minimand), intent(in)            :: image
    type(discrete_field)    , intent(in)            :: estimate
    type(discrete_field)    , intent(out)           :: solution
    integer                 , intent(out), optional :: work
    type(discrete_minimizer), intent(in) , optional :: by

    class(discrete_minimand), allocatable :: iterate
    type(stability_steps)                 :: choice
    type(discrete_field)                  :: start, trial, before
    real(dp), allocatable                 :: part(:)
    character(len=32), allocatable        :: names(:)
    real(dp)                              :: measure, measure_before, uncertainty, scale, rate, longest
    integer                               :: nf, count, count_before, rounds, solves, marched

    allocate(iterate, source=image)
    nf = iterate % manifold % num_unknowns
    allocate(names(nf))
    names   = iterate % manifold % unknown_name(1:nf)
    rate    = lowest_accuracy(iterate % schemes)
    longest = this % longest
    if (longest <= 0.0_dp) longest = iterate % points % instant(2) - iterate % points % instant(1)
    if (allocated(this % stiffness)) choice % stiffness = this % stiffness
    count_before   = 0
    measure_before = huge(1.0_dp)
    rounds = 0
    solves = 0
    do
       rounds = rounds + 1
       choice % longest = longest
       call first_step_set(iterate, estimate, longest, names, start)
       call iterate % stepped_march(start, choice, solution=trial, work=marched, by=by)
       solves = solves + marched
       call design_found(iterate, trial, names, solves, by)
       count = instants_of(trial)
       if (verbosity >= 1) print '(a, i0, a, i0, a, es12.4)', 'stability limit round ', rounds, ': instants ', count, &
            & '  longest step ', longest
       solution = trial
       if (this % tolerance <= 0.0_dp) exit
       call this % round_measured(iterate, trial, part, uncertainty, scale, rounds, solves, by=by)
       measure = sum(part)
       if (count_before > 0) then
          if (measure >= measure_before .or. count == count_before) then
             solution = before
             if (verbosity >= 1) print '(a)', 'stability limit unmet: a shorter longest step does not lower the &
                  &measure; the placement before returned'
             exit
          end if
          rate = log(measure_before / measure) / log(real(count - 1, dp) / real(count_before - 1, dp))
       end if
       if (measure <= this % tolerance * scale) then
          if (verbosity >= 1) print '(a)', 'stability limit met: the measure is within the tolerance'
          exit
       end if
       if (measure <= uncertainty) then
          if (verbosity >= 1) print '(a)', 'stability limit unmet: the measure is within the uncertainty of the &
               &estimate'
          exit
       end if
       before         = trial
       measure_before = measure
       count_before   = count
       longest = longest * min(real(count - 1, dp) / real(count, dp), (this % tolerance * scale / measure)**(1.0_dp / rate))
    end do
    if (present(work)) work = solves

  end subroutine stability_limit_placed

  !===================================================================!
  ! Places the instants one step at a time by the error controller, the
  ! march stepped (stepped_march) from the image's first instant. After
  ! each step, solved with its local error l_n, the enrichment's step
  ! from the same values, the step is accepted where its error per
  ! unit step relative to the error allowed is at most one,
  !
  !      e_n = w(t_n) l_n / (allowed h_n),
  !      allowed = tol scale / (t_N - t_1),
  !
  ! so that the parts of the steps sum within the tolerance, and the
  ! next step is (Gustafsson; Hairer and Wanner, Solving Ordinary
  ! Differential Equations II, Section IV.2)
  !
  !      h_(n+1) = h_n fac e_n^(-alpha) e_(n-1)^beta,
  !      alpha = 0.7 / p, beta = 0.4 / p,
  !
  ! p the order of the step's family, the ratio between the least and
  ! the largest, at most one after a refusal, and at most the bound
  ! the next step's family states on its ratio to the step before,
  ! applied as the march goes, never by revisiting a step. A step
  ! refused is taken again at h_n fac e_n^(-1/p). Where the interval
  ! left is less than two steps the last two are made equal.
  !
  ! The weight. Of the local error, w is one, and one sweep places the
  ! instants, its scale the estimate's. Of the objective or the design,
  ! w is c_k / l_k, the measure's part of each step over its local error
  ! there, from the sweep before, linear in t between its instants: the
  ! first sweep solves the image's instants and measures them, each
  ! sweep after it is the controller's, measured in turn
  ! (round_measured). The sweeps end where a sweep's measure meets the
  ! tolerance, where the count of instants does not change, or where a
  ! sweep does not lower the measure, the sweep before returned. The
  ! design free, the Lagrangian is minimized on the instants of each
  ! sweep. work is the solves of every march, refused steps and the
  ! enrichment's steps included, and of every measure. Invalid input:
  ! a tolerance of zero.
  !===================================================================!

  recursive subroutine error_controller_placed(this, image, estimate, solution, work, by)

    class(error_controller) , intent(in)            :: this
    class(discrete_minimand), intent(in)            :: image
    type(discrete_field)    , intent(in)            :: estimate
    type(discrete_field)    , intent(out)           :: solution
    integer                 , intent(out), optional :: work
    type(discrete_minimizer), intent(in) , optional :: by

    class(discrete_minimand), allocatable :: iterate
    class(error_measure)    , allocatable :: measure
    type(controlled_steps)                :: choice
    type(discrete_field)                  :: start, trial, before
    real(dp), allocatable                 :: part(:), local(:), t(:)
    character(len=32), allocatable        :: names(:)
    real(dp)                              :: total, total_before, uncertainty, scale, first
    integer                               :: nf, sweeps, solves, marched, count, count_before
    logical                               :: weighted

    if (this % tolerance <= 0.0_dp) then
       error stop 'operation_lagrangian: an error controller places the steps to a tolerance, greater than zero'
    end if
    allocate(iterate, source=image)
    allocate(measure, source=this % measure_of(image))
    weighted = measure % weighted()
    nf = iterate % manifold % num_unknowns
    allocate(names(nf))
    names = iterate % manifold % unknown_name(1:nf)
    t     = iterate % points % instant
    first = t(2) - t(1)
    choice % t_last            = t(size(t))
    choice % safety            = this % safety
    choice % least_ratio       = this % least_ratio
    choice % largest_ratio     = this % largest_ratio
    choice % integral_gain     = this % integral_gain
    choice % proportional_gain = this % proportional_gain
    solves = 0

    ! the scale, and the weight of the first sweep: of the local error,
    ! the estimate's largest value; of the objective or the design, the
    ! image's instants solved and measured
    if (weighted) then
       call iterate % minimized(trial, estimate, by)
       solves = solves + iterate % schemes % work()
       local  = iterate % local_errors(trial, work=marched, by=by)
       solves = solves + marched
       call this % round_measured(iterate, trial, part, uncertainty, scale, 0, solves, by=by)
       call weighed(trial, part, local)
    else
       scale = max(1.0_dp, maxval(abs(estimate % value(:, 1:nf))))
       if (this % absolute) scale = 1.0_dp
    end if

    ! the sweeps of the controller
    count_before = 0
    total_before = huge(1.0_dp)
    sweeps = 0
    do
       sweeps = sweeps + 1
       choice % allowed      = this % tolerance * scale / (choice % t_last - t(1))
       choice % error_before = 1.0_dp
       choice % refused      = .false.
       choice % num_refused  = 0
       call first_step_set(iterate, estimate, first, names, start)
       call iterate % stepped_march(start, choice, solution=trial, errors=local, work=marched, by=by)
       solves = solves + marched
       call design_found(iterate, trial, names, solves, by)
       count = instants_of(trial)
       if (verbosity >= 1) print '(a, i0, a, i0, a, i0, a, es12.4)', 'error controller sweep ', sweeps, ': instants ', &
            & count, '  refused ', choice % num_refused, '  sum of local errors ', sum(local)
       if (.not. weighted) then
          solution = trial
          exit
       end if
       call this % round_measured(iterate, trial, part, uncertainty, scale, sweeps, solves, by=by)
       total = sum(part)
       if (sweeps > 1 .and. total >= total_before) then
          solution = before
          if (verbosity >= 1) print '(a)', 'error controller unmet: the sweep does not lower the measure; the sweep &
               &before returned'
          exit
       end if
       solution = trial
       if (total <= this % tolerance * scale) then
          if (verbosity >= 1) print '(a)', 'error controller met: the measure is within the tolerance'
          exit
       end if
       if (count == count_before) then
          if (verbosity >= 1) print '(a)', 'error controller settled: the count of instants does not change'
          exit
       end if
       if (total <= uncertainty) then
          if (verbosity >= 1) print '(a)', 'error controller unmet: the measure is within the uncertainty of the &
               &estimate'
          exit
       end if
       before       = trial
       total_before = total
       count_before = count
       call weighed(trial, part, local)
       select type (on => trial % on)
       type is (discrete_manifold)
          first = on % instant(2) - on % instant(1)
       end select
    end do
    if (present(work)) work = solves

  contains

    !-----------------------------------------------------------------!
    ! Sets the weight of the local error along time, c_k / l_k at the
    ! instants of a solution where its local error is not zero
    !-----------------------------------------------------------------!

    subroutine weighed(field, part, local)

      type(discrete_field), intent(in) :: field
      real(dp)            , intent(in) :: part(:), local(:)

      real(dp), allocatable :: s(:), c(:), l(:)
      integer               :: k, i, ncells

      select type (on => field % on)
      type is (discrete_manifold)
         s      = on % instant
         ncells = on % num_cells()
         allocate(c(size(s)), l(size(s)), source=0.0_dp)
         do k = 1, size(s)
            do i = 1, ncells
               c(k) = c(k) + part(on % point_of(k, i))
               l(k) = l(k) + local(on % point_of(k, i))
            end do
         end do
      end select
      if (.not. any(l > 0.0_dp)) then
         if (allocated(choice % weight)) deallocate(choice % weight, choice % weight_instant)
         return
      end if
      choice % weight_instant = pack(s, l > 0.0_dp)
      choice % weight         = pack(c, l > 0.0_dp) / pack(l, l > 0.0_dp)

    end subroutine weighed

  end subroutine error_controller_placed

  !===================================================================!
  ! Chooses the step after step b at the stability limit: every step
  ! accepted, the next the longest, or s_f / sigma where shorter, sigma
  ! the largest decay rate over the cells at instant b and s_f the
  ! interval of absolute stability of the next step's family
  !===================================================================!

  subroutine stability_step_chosen(this, march, solved, b, error, accepted, next)

    class(stability_steps)  , intent(inout) :: this
    class(discrete_minimand), intent(in)    :: march
    type(discrete_field)    , intent(in)    :: solved
    integer                 , intent(in)    :: b
    real(dp)                , intent(in)    :: error
    logical                 , intent(out)   :: accepted
    real(dp)                , intent(out)   :: next

    type(discrete_field) :: sigma_field
    real(dp)             :: sigma, bound
    integer              :: c

    accepted = .true.
    next     = this % longest
    if (.not. allocated(this % stiffness)) return
    sigma_field = this % stiffness % at(solved)
    sigma = 0.0_dp
    do c = 1, march % points % num_cells()
       sigma = max(sigma, sigma_field % value(march % points % point_of(b, c), 1))
    end do
    bound = march % schemes % scheme(min(b + 1, march % schemes % num_blocks())) % stability_bound()
    if (sigma > 0.0_dp .and. bound < huge(1.0_dp)) next = min(next, bound / sigma)

  end subroutine stability_step_chosen

  !===================================================================!
  ! Returns that the stability limit reads no local error
  !===================================================================!

  pure logical function stability_reads_error(this)

    class(stability_steps), intent(in) :: this

    stability_reads_error = .false.

  end function stability_reads_error

  !===================================================================!
  ! Chooses the step after step b by the controller (error_controller):
  ! accepted where e_b, the weighted local error per unit step relative
  ! to the error allowed, is at most one, and the next step, or the
  ! step again where refused
  !===================================================================!

  subroutine controlled_step_chosen(this, march, solved, b, error, accepted, next)

    class(controlled_steps) , intent(inout) :: this
    class(discrete_minimand), intent(in)    :: march
    type(discrete_field)    , intent(in)    :: solved
    integer                 , intent(in)    :: b
    real(dp)                , intent(in)    :: error
    logical                 , intent(out)   :: accepted
    real(dp)                , intent(out)   :: next

    real(dp) :: h, w, e, p, ratio, left
    integer  :: nb

    h  = march % points % instant(b) - march % points % instant(b - 1)
    nb = march % schemes % num_blocks()
    p  = real(max(1, march % schemes % scheme(b) % accuracy()), dp)
    w  = 1.0_dp
    if (allocated(this % weight)) w = weight_along(this % weight_instant, this % weight, march % points % instant(b))
    e  = w * error / (this % allowed * h)
    accepted = e <= 1.0_dp
    if (.not. accepted) then
       ! refused: the step again, shorter
       this % refused     = .true.
       this % num_refused = this % num_refused + 1
       next = h * max(this % least_ratio, min(1.0_dp, this % safety * e**(-1.0_dp / p)))
       return
    end if

    ! accepted: the next step by the PI controller, its ratio bounded
    if (e > 0.0_dp) then
       ratio = this % safety * e**(-this % integral_gain / p) * this % error_before**(this % proportional_gain / p)
    else
       ratio = this % largest_ratio
    end if
    ratio = min(this % largest_ratio, max(this % least_ratio, ratio))
    if (this % refused) ratio = min(ratio, 1.0_dp)
    ratio = min(ratio, march % schemes % scheme(min(b + 1, nb)) % step_ratio_bound())
    this % refused      = .false.
    this % error_before = max(e, 1.0e-4_dp)
    next = h * ratio

    ! the end of the interval: the last two steps equal
    left = this % t_last - march % points % instant(b)
    if (left > next .and. left < 2.0_dp * next) next = 0.5_dp * left

  end subroutine controlled_step_chosen

  !===================================================================!
  ! Returns the lowest order of the families of a chain
  !===================================================================!

  real(dp) function lowest_accuracy(schemes) result(rate)

    class(chain), intent(in) :: schemes

    integer :: b

    rate = real(huge(1), dp)
    do b = 1, schemes % num_blocks()
       rate = min(rate, real(schemes % scheme(b) % accuracy(), dp))
    end do

  end function lowest_accuracy

  !===================================================================!
  ! Returns the count of instants of a field's manifold
  !===================================================================!

  integer function instants_of(field) result(n)

    class(discrete_field), intent(in) :: field

    n = 0
    select type (on => field % on)
    type is (discrete_manifold)
       n = on % num_instants()
    end select

  end function instants_of

  !===================================================================!
  ! Returns a weight given at instants, at t: linear between them, the
  ! nearest one's beyond them
  !===================================================================!

  pure real(dp) function weight_along(instant, weight, t) result(w)

    real(dp), intent(in) :: instant(:), weight(:), t

    integer :: k

    if (t <= instant(1)) then
       w = weight(1)
       return
    end if
    if (t >= instant(size(instant))) then
       w = weight(size(weight))
       return
    end if
    k = 1
    do while (instant(k + 1) < t)
       k = k + 1
    end do
    w = weight(k) + (weight(k + 1) - weight(k)) * (t - instant(k)) / (instant(k + 1) - instant(k))

  end function weight_along

  !===================================================================!
  ! Sets the instants a march stepped one step at a time begins from
  ! (stepped_march): the estimate's first instant, a first step after
  ! it, at most half the interval, and the interval's end, the instants
  ! between equally spaced and as many as the chain has blocks; and
  ! returns the estimate, the values the given one has at its first
  ! instant, at every instant. Invalid input: a chain of fewer than
  ! three blocks.
  !===================================================================!

  subroutine first_step_set(iterate, estimate, first, names, start)

    class(discrete_minimand), intent(inout) :: iterate
    class(discrete_field)   , intent(in)    :: estimate
    real(dp)                , intent(in)    :: first
    character(len=*)        , intent(in)    :: names(:)
    type(discrete_field)    , intent(out)   :: start

    real(dp), allocatable :: s(:), t(:), v(:,:), at_first(:,:)
    real(dp)              :: h
    integer               :: n, k, c, nf, ncells

    n  = iterate % schemes % num_blocks()
    nf = size(names)
    if (n < 3) error stop 'operation_lagrangian: a march stepped one step at a time begins from three instants'
    select type (on => estimate % on)
    type is (discrete_manifold)
       s      = on % instant
       ncells = on % num_cells()
       allocate(at_first(ncells, nf))
       do c = 1, ncells
          at_first(c, :) = estimate % value(on % point_of(1, c), 1:nf)
       end do
    class default
       error stop 'operation_lagrangian: a march stepped one step at a time begins from an estimate on a manifold'
    end select
    h = min(first, 0.5_dp * (s(size(s)) - s(1)))
    t = [s(1), s(1) + h, (s(1) + h + (s(size(s)) - s(1) - h) * real(k - 2, dp) / real(n - 2, dp), k = 3, n)]
    t(n) = s(size(s))
    call iterate % points % set_instants(t)
    allocate(v(iterate % points % num_points(), nf))
    do k = 1, n
       do c = 1, ncells
          v(iterate % points % point_of(k, c), :) = at_first(c, :)
       end do
    end do
    start = discrete_field(iterate % points, v, names)

  end subroutine first_step_set

  !===================================================================!
  ! Minimizes the Lagrangian on the instants of a solution where its
  ! design is free, from the solution's values, and returns the
  ! solution at the design found; work adds the solves of a march. The
  ! design pinned, the solution is the one given.
  !===================================================================!

  recursive subroutine design_found(iterate, solution, names, work, by)

    class(discrete_minimand), intent(inout)        :: iterate
    type(discrete_field)    , intent(inout)        :: solution
    character(len=*)        , intent(in)           :: names(:)
    integer                 , intent(inout)        :: work
    type(discrete_minimizer), intent(in), optional :: by

    type(discrete_field) :: start, found
    integer              :: n

    if (.not. iterate % free_design()) return
    select type (on => solution % on)
    type is (discrete_manifold)
       iterate % points = on
    end select
    n = iterate % points % num_instants()
    if (iterate % schemes % num_blocks() /= n) iterate % schemes = iterate % schemes % extension(n)
    start = discrete_field(iterate % points, solution % value(:, 1:size(names)), names)
    call iterate % minimized(found, start, by)
    work     = work + iterate % schemes % work()
    solution = found

  end subroutine design_found

  !===================================================================!
  ! Returns the unknowns of a field on the points of another manifold
  ! of the same cells, at its instants t, linear along time between
  ! the field's instants s
  !
  !      v(t_j) = (1 - w) field(s_k) + w field(s_(k+1)),
  !      w = (t_j - s_k) / (s_(k+1) - s_k)
  !===================================================================!

  function values_along(field, to, nf) result(v)

    class(discrete_field)   , intent(in) :: field
    class(discrete_manifold), intent(in) :: to
    integer                 , intent(in) :: nf
    real(dp), allocatable                :: v(:,:)

    real(dp), allocatable :: s(:), t(:)
    integer , allocatable :: point(:,:)
    real(dp)              :: w
    integer               :: j, k, c, ncells

    ! the field's point of each cell at each instant
    select type (on => field % on)
    type is (discrete_manifold)
       s = on % instant
       ncells = on % num_cells()
       point = reshape([((on % point_of(k, c), c = 1, ncells), k = 1, size(s))], [ncells, size(s)])
    end select
    t = to % instant
    allocate(v(to % num_points(), nf))
    k = 1
    do j = 1, size(t)
       do while (k < size(s) - 1 .and. s(k + 1) < t(j))
          k = k + 1
       end do
       w = (t(j) - s(k)) / (s(k + 1) - s(k))
       do c = 1, ncells
          v(to % point_of(j, c), :) = (1.0_dp - w) * field % value(point(c, k), 1:nf) &
               & + w * field % value(point(c, k + 1), 1:nf)
       end do
    end do

  end function values_along

  !===================================================================!
  ! Minimizes by the choice of each step's family from a pool, with
  ! the instants.
  !
  ! The design and the stationarity. The design of the discrete image
  ! along time is s = (t_2 .. t_(N-1), c_(k,f)), the instants and at
  ! each step the weight of each family of the pool; its Lagrangian L_s
  ! is the work with the error of J within the tolerance, or the error
  ! with the work within a work, and its stationarity places the
  ! instants and chooses the family of each step at a multiplier lambda
  ! (family_pool).
  !
  ! The error of every family at every step. J does not depend on s,
  ! so every derivative of J_h along s is minus that of J - J_h, and
  ! the error of a design s is E(s0) - (J_h(s) - J_h(s0)) from any base
  ! s0. The base family (of one step, of the highest order in the pool)
  ! is solved on the instants, pinned, and the derivatives of the pins'
  ! multipliers along three colours give the curvature of J_h, and with
  ! it the error of each of its steps (curvature_errors), and its
  ! uncertainty, the residual of the curvature's sum over the steps.
  ! The change of J_h were step k's family that of a chain of f, the
  ! disagreement with that chain, is the derivative along c_(k,f) to
  ! first order, so that e_k(f) = e_k(base) less it. The errors of a
  ! family reach as far below the base family's as the curvature
  ! resolves the base family's own.
  !
  ! The rounds. Each round solves the base family on the instants as
  ! they stand, measures the error and the work of the present design,
  ! and places the instants and chooses the families by the conditions
  ! above.
  !
  !      solve the base family, pinned --> e_k(f) of every family
  !        ^                                        |
  !        |                                        v
  !      place the instants and the   <-- measure the design, then
  !      families at lambda               lambda by pool_choice
  !
  ! The step control is that of the design's own iteration: the merit
  ! of a design is its work plus its error beyond the tolerance times
  ! the penalty, at least twice the multiplier lambda; a design whose
  ! merit falls by less than a tenth of the fall the model of the
  ! design accepted before it predicted (its error density over each
  ! step times the step to the power p + 1), or on which the base
  ! family does not converge, is refused, and the design halfway to it
  ! in the logarithm of the step density is measured in its place.
  !
  ! The end. The rounds end where a design placed is one measured
  ! before, where the design meets the tolerance and the placement does
  ! not lower its work, where a design solved fails the tolerance after
  ! one that met it, or where the design halfway has the count of the
  ! design accepted. The design returned is, of those measured, the one
  ! of least work that met the tolerance, or of least error where none
  ! did, solved with its own families from the base family's values,
  ! the user's expansion along the design restored; its error is
  ! E(base) - (J_h - J_h(base)). Invalid input: a free design, a pool
  ! without a family of one step, a chain of other than one block per
  ! instant, fewer than four instants.
  !===================================================================!

  subroutine pool_iteration(this, image, estimate, solution, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(equidistribution)   , intent(in)           :: this
    class(discrete_minimand)  , intent(in)           :: image
    type(discrete_field)      , intent(in)           :: estimate
    type(discrete_field)      , intent(out)          :: solution

    ! a design of the rounds: its instants and chain, its solves, and
    ! its error by the errors of the round that measured it
    type :: design_record
       real(dp)   , allocatable :: instants(:)
       type(chain)              :: schemes
       integer                  :: work = 0
       real(dp)                 :: error = 0.0_dp
       logical                  :: met = .false.
       real(dp)                 :: tolerance = 0.0_dp
    end type design_record

    type(discrete_minimand)          :: iterate, base_residual
    type(discrete_field)             :: start, base_solution, objective_field, accepted_solution
    type(design_record), allocatable :: designs(:)
    type(family_pool)                :: measured
    type(expansion)                  :: original
    type(family)                     :: base
    type(chain)                      :: proposed_schemes

    real(dp), allocatable          :: e_base(:), eta(:)
    type(discrete_field)           :: sigma_field
    real(dp), allocatable          :: proposed(:), accepted_t(:), accepted_e(:,:)
    integer , allocatable          :: proposed_family(:)
    character(len=32), allocatable :: names(:)
    real(dp)                       :: scale, tol, error_current, j_base, j_final, uncertainty, lambda, penalty, predicted, decrease
    integer                        :: nf, top, g, n, k, round, returned, level, accepted
    logical                        :: converged, refused, at_work

    if (image % free_design()) then
       error stop 'operation_lagrangian: a pool of families is chosen for a design fixed by an equality'
    end if
    if ((this % tolerance > 0.0_dp) .eqv. (this % work > 0)) then
       error stop 'operation_lagrangian: a pool of families is chosen to a tolerance on the error of J or at a work, &
            &a number of solves, one of the two'
    end if
    at_work = this % work > 0
    if (.not. allocated(image % objective)) then
       error stop 'operation_lagrangian: a pool of families is chosen by the error of the objective; the residual &
            &has none'
    end if
    if (.not. image % with_adjoint) then
       error stop 'operation_lagrangian: a pool of families reads the multipliers of the pins of the instants; the &
            &equations are paired with their multiplier'
    end if
    iterate = image
    nf   = iterate % manifold % num_unknowns
    top  = iterate % rule % top_degree(nf)
    allocate(names(nf))
    names = iterate % manifold % unknown_name(1:nf)
    ! the pool, and its base family: of one step, the highest order, the
    ! fewest stages
    measured = family_pool(this % pool, top, this % ranking, this % work)
    base     = measured % member(measured % base)
    original = iterate % points % expansion
    if (iterate % schemes % num_blocks() /= iterate % points % num_instants()) then
       error stop 'operation_lagrangian: a pool of families chooses the family of each step, a chain of one block &
            &per instant'
    end if

    ! the rounds print their own lines, their solves none
    level = verbosity
    call set_verbosity(0)
    start = estimate
    round = 0
    accepted = 0
    penalty = 0.0_dp
    predicted = 0.0_dp
    allocate(designs(0))
    do
       round = round + 1
       measured % instant = iterate % points % instant
       n = size(measured % instant)
       if (n < 4) then
          error stop 'operation_lagrangian: the curvature of J_h gives the error of each step from four instants'
       end if
       call solve_base(converged)
       if (converged) then
          ! the decay rate of the fastest mode at each instant, where stated
          if (allocated(this % stiffness)) then
             sigma_field = this % stiffness % at(base_solution)
             measured % decay = [(max(sigma_field % value(k, 1), 0.0_dp), k = 1, n)]
          end if
          ! the error of each family at each step, and of the present design
          if (allocated(measured % error)) deallocate(measured % error)
          allocate(measured % error(n, size(measured % member)))
          do g = 1, size(measured % member)
             eta = base_residual % time_disagreement(base_solution, chain([(base, k = 1, min(measured % depth(g), n)), &
                  & (measured % member(g), k = measured % depth(g) + 1, n)], from=[(k, k = 1, n)]), by=by)
             measured % error(:, g) = e_base - eta
          end do
          eta = base_residual % time_disagreement(base_solution, iterate % schemes, by=by)
          error_current = sum(abs(e_base(2:n) - eta(2:n)))

          ! the tolerance, relative to the sum over the steps of |w f|
          ! over the base family's nodes of the step, unless absolute
          scale = 1.0_dp
          if (.not. this % absolute) then
             scale = objective_scale(base_residual % objective, base_solution, measured % instant)
          end if
          tol = this % tolerance * scale
          designs = [designs, design_record(measured % instant, iterate % schemes, iterate % schemes % work(), &
               & error_current, error_current <= tol, tol)]
          if (at_work) designs(round) % met = designs(round) % work <= this % work
          if (level >= 1 .and. at_work) then
             print '(a, i0, a, i0, a, es12.4, a, es10.2, a, i0, a, i0)', 'pool round ', round, ': instants ', n, &
                  & '  error ', error_current, '  uncertainty ', uncertainty, '  work ', this % work, &
                  & '  solves ', designs(round) % work
          else if (level >= 1) then
             print '(a, i0, a, i0, a, es12.4, a, es10.2, a, es12.4, a, i0)', 'pool round ', round, ': instants ', n, &
                  & '  error ', error_current, '  uncertainty ', uncertainty, '  tolerance ', tol, '  solves ', &
                  & designs(round) % work
          end if
       else
          ! a design on which the base family does not converge fails the
          ! tolerance, no error measured
          if (accepted == 0) then
             error stop 'operation_lagrangian: the base family of the pool does not converge on the instants given'
          end if
          designs = [designs, design_record(measured % instant, iterate % schemes, iterate % schemes % work(), &
               & huge(1.0_dp), .false., huge(1.0_dp))]
          if (level >= 1) print '(a, i0, a, i0, a)', 'pool round ', round, ': instants ', n, &
               & '  the base family does not converge'
       end if

       ! a design solved that fails the tolerance after one that met it
       ! ends the rounds; one not solved is refused, as before any met
       if (converged .and. .not. designs(round) % met .and. any(designs(1:round - 1) % met)) exit
       ! the step control, as of the design's own iteration: a design
       ! that does not converge, or whose merit falls by less than a
       ! tenth of the fall the model of the design accepted predicted,
       ! is refused, and the design halfway from that one to it measured
       ! in its place
       if (accepted > 0) then
          refused = .not. converged
          if (converged) then
             decrease = merit(designs(accepted)) - merit(designs(round))
             refused  = refusal(decrease, predicted, merit(designs(accepted)))
             if (refused .and. level >= 1) print '(a, i0, a, es12.4, a, es12.4)', 'pool round ', round, &
                  & ': refused, the merit fell by ', decrease, ' where the model predicted ', predicted
          end if
          if (refused) then
             measured % instant = accepted_t
             n = size(accepted_t)
             measured % error = accepted_e
             call measured % place_halfway(proposed, proposed_family)
             ! the step shortened to the count of the design accepted, or
             ! to a design measured, ends the rounds
             if (size(proposed) == n) exit
             if (any([(same_design(designs(k)), k = 1, size(designs))])) exit
             proposed_schemes = chain([(measured % member(proposed_family(k)), k = 1, size(proposed))], &
                  & from=[(k, k = 1, size(proposed))])
             if (level >= 1) then
                print '(a, i0, a, i0, a, i0, a, a)', 'pool round ', round, ': halfway ', size(proposed), &
                     & '  solves ', proposed_schemes % work(), '  steps', proposed_schemes % family_runs()
             end if
             predicted = merit(designs(accepted)) - modelled_merit(proposed, proposed_family)
             call iterate % points % set_instants(proposed)
             iterate % schemes = proposed_schemes
             start = discrete_field(iterate % points, values_at(accepted_solution, accepted_t, proposed, nf), names)
             cycle
          end if
       end if
       accepted          = round
       accepted_solution = base_solution
       accepted_t        = measured % instant
       accepted_e        = measured % error
       if (all(measured % error == 0.0_dp)) then
          if (level >= 1) print '(a)', 'pool: the error is zero at every step'
          exit
       end if

       ! the placement and the families by the stationarity of L_s, each
       ! penalty of the merit at least twice the multiplier of the error
       call measured % choose_design(tol, proposed, proposed_family, lambda)
       ! the multiplier of the work, where the work is given, is 1/lambda
       if (at_work) then
          penalty = merit_penalty(penalty, 1.0_dp / lambda)
       else
          penalty = merit_penalty(penalty, lambda)
       end if
       proposed_schemes = chain([(measured % member(proposed_family(k)), k = 1, size(proposed))], &
            & from=[(k, k = 1, size(proposed))])
       if (level >= 1) then
          print '(a, i0, a, i0, a, i0, a, a)', 'pool round ', round, ': placed ', size(proposed), &
               & '  solves ', proposed_schemes % work(), '  steps', proposed_schemes % family_runs()
       end if
       if (any([(same_design(designs(k)), k = 1, size(designs))])) exit
       if (designs(round) % met .and. at_work) then
          if (measured % modelled_error(proposed, proposed_family) >= designs(round) % error) exit
       else if (designs(round) % met) then
          if (proposed_schemes % work() >= designs(round) % work) exit
       end if
       predicted = merit(designs(accepted)) - modelled_merit(proposed, proposed_family)
       call iterate % points % set_instants(proposed)
       iterate % schemes = proposed_schemes
       start = discrete_field(iterate % points, values_at(base_solution, measured % instant, proposed, nf), names)
    end do

    ! the design returned: of the designs measured, the one of least
    ! work that met the tolerance, the latest of equal work, or the one
    ! of least error where none met it; at a work, the one of least
    ! error within it, or of least work where none is
    returned = size(designs)
    if (any(designs % met)) then
       do k = size(designs), 1, -1
          if (.not. designs(k) % met) cycle
          if (.not. designs(returned) % met) then
             returned = k
          else if (at_work) then
             if (designs(k) % error < designs(returned) % error) returned = k
          else if (designs(k) % work < designs(returned) % work) then
             returned = k
          end if
       end do
    else if (at_work) then
       returned = minloc(designs % work, dim=1)
    else
       returned = minloc(designs % error, dim=1)
    end if
    if (returned /= size(designs)) then
       call iterate % points % set_instants(designs(returned) % instants)
       iterate % schemes = designs(returned) % schemes
       start = discrete_field(iterate % points, values_at(accepted_solution, accepted_t, designs(returned) % instants, &
            & nf), names)
       measured % instant = iterate % points % instant
       n = size(measured % instant)
       call solve_base(converged)
       if (.not. converged) then
          error stop 'operation_lagrangian: the base family of the pool does not converge again on a design it converged on'
       end if
    end if
    start = discrete_field(iterate % points, values_at(base_solution, measured % instant, measured % instant, nf), names)
    iterate % points % expansion = original
    call set_verbosity(level)
    call iterate % zero_at_design(start, solution, by=by)
    objective_field = iterate % objective % at(solution)
    j_final = objective_field % value(1, 1)
    if (level >= 1) then
       print '(a, i0, a, i0, a, a)', 'pool: instants ', iterate % points % num_instants(), &
            & '  solves ', iterate % schemes % work(), '  steps', iterate % schemes % family_runs()
       if (at_work) then
          print '(a, es12.4, a, es10.2, a, i0)', 'pool: the error of J estimated ', sum(e_base) - (j_final - j_base), &
               & '  uncertainty ', uncertainty, '  work ', this % work
       else
          print '(a, es12.4, a, es10.2, a, es12.4)', 'pool: the error of J estimated ', sum(e_base) - (j_final - j_base), &
               & '  uncertainty ', uncertainty, '  tolerance ', tol
       end if
    end if

  contains

    !-----------------------------------------------------------------!
    ! Solves the base family on the instants t, by the curvature
    ! expansion: its solution, the error of each of its steps and its
    ! J_h, or converged false
    !-----------------------------------------------------------------!

    subroutine solve_base(converged)

      logical, intent(out) :: converged

      base_residual = iterate
      base_residual % schemes      = chain([(base, k = 1, n)], from=[(k, k = 1, n)])
      ! the instants pinned, the curvature their multipliers' derivatives
      base_residual % instant_multiplier = 'pin of the instants'
      base_residual % points % expansion = curvature_expansion(original, n)
      call base_residual % zero_at_design(start, base_solution, converged=converged, by=by)
      if (.not. converged) return
      e_base = base_residual % curvature_errors(base_solution, base % accuracy(), uncertainty)
      objective_field = base_residual % objective % at(base_solution)
      j_base = objective_field % value(1, 1)

    end subroutine solve_base

    !-----------------------------------------------------------------!
    ! Returns whether the design placed is the design recorded: its
    ! families, and its instants to the rounding
    !-----------------------------------------------------------------!

    logical function same_design(record)

      type(design_record), intent(in) :: record

      same_design = same_families(record)
      if (.not. same_design) return
      same_design = all(abs(record % instants - proposed) <= 4.0_dp * epsilon(1.0_dp) * maxval(abs(proposed)))

    end function same_design

    !-----------------------------------------------------------------!
    ! Returns whether the steps placed are as many as recorded, each
    ! of the family recorded
    !-----------------------------------------------------------------!

    logical function same_families(record)

      type(design_record), intent(in) :: record

      integer :: k

      same_families = size(record % instants) == size(proposed)
      if (.not. same_families) return
      do k = 2, size(proposed)
         same_families = same_families .and. trim(record % schemes % scheme(k) % name()) &
              & == trim(measured % member(proposed_family(k)) % name()) .and. record % schemes % scheme(k) % accuracy() &
              & == measured % member(proposed_family(k)) % accuracy()
      end do

    end function same_families

    !-----------------------------------------------------------------!
    ! Returns the merit of a design measured: its work, and its error
    ! beyond the tolerance at the penalty; at a work, its error, and
    ! its work beyond the work at the penalty
    !
    !      to a tolerance   work + penalty max(error - tolerance, 0)
    !      at a work        error + penalty max(work - W, 0)
    !-----------------------------------------------------------------!

    real(dp) function merit(record)

      type(design_record), intent(in) :: record

      if (at_work) then
         merit = record % error + penalty * max(real(record % work - this % work, dp), 0.0_dp)
      else
         merit = real(record % work, dp) + penalty * max(record % error - record % tolerance, 0.0_dp)
      end if

    end function merit

    !-----------------------------------------------------------------!
    ! Returns the merit of a design placed, its error by the model of
    ! the design accepted
    !-----------------------------------------------------------------!

    real(dp) function modelled_merit(placed, families)

      real(dp), intent(in) :: placed(:)
      integer , intent(in) :: families(:)

      integer :: work, j

      work = sum([(measured % member(families(j)) % num_stages(), j = 2, size(placed))])
      if (at_work) then
         modelled_merit = measured % modelled_error(placed, families) &
              & + penalty * max(real(work - this % work, dp), 0.0_dp)
      else
         modelled_merit = real(work, dp) + penalty * max(measured % modelled_error(placed, families) &
              & - designs(accepted) % tolerance, 0.0_dp)
      end if

    end function modelled_merit

  end subroutine pool_iteration

  !===================================================================!
  ! Returns the values of a solution's first nf components, its
  ! unknowns, at the instants placed, linear along time between the
  ! instants t it is solved at
  !
  !      v(placed_j) = (1 - w) field(t_k) + w field(t_(k+1)),
  !      w = (placed_j - t_k) / (t_(k+1) - t_k)
  !===================================================================!

  function values_at(field, t, placed, nf) result(v)

    type(discrete_field), intent(in) :: field
    real(dp)            , intent(in) :: t(:), placed(:)
    integer             , intent(in) :: nf
    real(dp), allocatable            :: v(:,:)

    real(dp) :: w
    integer  :: j, k

    allocate(v(size(placed), nf))
    k = 1
    do j = 1, size(placed)
       do while (k < size(t) - 1 .and. t(k + 1) < placed(j))
          k = k + 1
       end do
       w = (placed(j) - t(k)) / (t(k + 1) - t(k))
       v(j, :) = (1.0_dp - w) * field % value(k, 1:nf) + w * field % value(k + 1, 1:nf)
    end do

  end function values_at

  !===================================================================!
  ! Creates the assembly of Lagrangians on one design, on manifolds of
  ! the same design coordinates
  !===================================================================!

  function assembly_of(lagrangians) result(this)

    type(discrete_lagrangian), intent(in) :: lagrangians(:)
    type(assembly)                        :: this

    if (size(lagrangians) == 0) error stop 'operation_lagrangian: an assembly has one member at least'
    this % discrete_lagrangian = lagrangians(1)
    this % member = lagrangians

  end function assembly_of

  !===================================================================!
  ! Minimizes an assembly from one estimate for each member. The design
  ! is found where the sum of the Lagrangians is stationary in it: the
  ! sum of their objectives, any of which may have none, least under
  ! the inequalities of all, every Lagrangian's forward and reverse
  ! sweeps at each iterate and its multipliers returned with its
  ! solution. A coordinate a pin of any of them fixes does not move.
  ! Where one Lagrangian pins it, the pin's multiplier is the
  ! stationarity of the sum in the coordinate, minus the rate of the
  ! least sum of the objectives along its value. Where several pin it,
  ! each pin's multiplier is its own Lagrangian's share, and their sum
  ! is that rate. A member may be a join: its parts are members of the
  ! design as the Lagrangians on one manifold are, marched together,
  ! and the estimates and the solutions are one on the manifold of each
  ! Lagrangian on one manifold and of each part of a join in turn.
  !
  !      L = L_1 + L_2 + ... on one design s,    dL/ds = 0
  !
  ! Invalid input: not one estimate and one solution for each member;
  ! members of different design coordinates, or none with an
  ! objective (design_stationarity).
  !===================================================================!

  recursive subroutine assembly_minimized_on_parts(this, solutions, estimates, by)

    class(assembly)         , intent(in)           :: this
    type(discrete_field)    , intent(out)          :: solutions(:)
    type(discrete_field)    , intent(in)           :: estimates(:)
    type(discrete_minimizer), intent(in), optional :: by

    type(discrete_minimand), allocatable :: iterates(:)
    type(design_stationarity)            :: stationarity
    integer                              :: k

    allocate(iterates(size(this % member)))
    do k = 1, size(iterates)
       iterates(k) = this % member(k) % discrete_minimand
       call iterates(k) % validate()
       if (present(by)) call iterates(k) % continues(by % continued, by % start, by % start_of_space)
    end do
    stationarity = design_stationarity(iterates, estimates, by)
    call stationarity % zero(solutions)

  end subroutine assembly_minimized_on_parts

  !===================================================================!
  ! Refuses one solution of an assembly, which has one for each member
  !===================================================================!

  recursive subroutine assembly_minimized(this, solution, estimate, by)

    class(assembly)         , intent(in)           :: this
    type(discrete_field)    , intent(out)          :: solution
    type(discrete_field)    , intent(in)           :: estimate
    type(discrete_minimizer), intent(in), optional :: by

    error stop 'operation_lagrangian: an assembly is minimized to one solution for each of its members'

  end subroutine assembly_minimized

  !===================================================================!
  ! Returns the scale of a tolerance on an integral over time, the sum
  ! over the steps of the magnitude of each step's quadrature, the
  ! nodes of a step those within it: a tableau whose weights change
  ! sign within a step (Hairer and Wanner's five stages, whose weights
  ! sum to 17 in magnitude) then scales as a tableau of positive
  ! weights, for which the sum is that of |w f| over the nodes. A node
  ! at an instant belongs to the step that ends there.
  !===================================================================!

  pure function stepwise_scale(weight, density, position, t) result(scale)

    real(dp), intent(in) :: weight(:), density(:), position(:,:), t(:)
    real(dp)             :: scale

    real(dp), allocatable :: term(:)
    integer               :: nn, k

    allocate(term(size(t)), source=0.0_dp)
    do nn = 1, size(weight)
       k = 1
       do while (k < size(t))
          if (position(1, nn) - t(k) <= 64.0_dp * epsilon(1.0_dp) * max(abs(t(k)), abs(t(k + 1) - t(k)))) exit
          k = k + 1
       end do
       term(k) = term(k) + weight(nn) * density(nn)
    end do
    scale = sum(abs(term))

  end function stepwise_scale

  !===================================================================!
  ! Returns the disagreement of another representation with a solution:
  ! for each law of a stated representation along space, d^k w - w_(k)
  ! = 0 in the row of the component w_(k), the other concretion's
  ! derivative of the solution's values less the solution's component
  ! at every point of every instant, times the law's multiplier there,
  ! negated. The solution satisfies its own representation; were the
  ! other one exact, the solution's rows would be perturbed by these
  ! mismatches, and the work of a row, its multiplier times its measure
  ! m (represented_measure), is -dJ/d(its datum), so the contributions,
  ! one per point, sum to an estimate of J(other) - J(solution).
  !
  !      contribution(p) = -m(p) lambda(p) (D^k w(p) - w_(k)(p))
  !      contribution(1) + contribution(2) + ...
  !                      ~ J(other) - J(solution)
  !
  ! On an open line the row of a law is the method's relation of a
  ! segment (segment_relations), and its mismatch is that relation
  ! evaluated on the other concretion's jet of the solution's values,
  ! at the segment's head; at the first instant the rows are the closed ones. Invalid
  ! input: a solution without the multipliers of a representation along
  ! space. Without other, the disagreement along time with the
  ! enrichment of the residual's chain, or with the chain of families
  ! given (time_disagreement), and with derivatives its derivative in
  ! each column of the expansion above zero, of order one along each;
  ! with by, the blocks of the enrichment are solved by the minimizer
  ! of by.
  !===================================================================!

  function disagreement(this, solution, other, schemes, derivatives, by) result(contribution)

    class(discrete_lagrangian)     , intent(in)            :: this
    type(discrete_field)           , intent(in)            :: solution
    class(derivative_approximation), intent(in), optional  :: other
    type(chain)                    , intent(in), optional  :: schemes
    real(dp), allocatable          , intent(out), optional :: derivatives(:,:)
    type(discrete_minimizer)       , intent(in), optional  :: by
    real(dp), allocatable                                  :: contribution(:)

    type(stencil)         :: rows, lower_rows
    type(discrete_field)  :: multipliers
    real(dp), allocatable :: values(:), derivative(:), lower(:), measure(:,:,:), lower_weight(:,:), upper_weight(:,:)
    integer , allocatable :: tail(:), head(:)
    integer               :: ncells, ninst, j, i, k, c, f, law(3), point, axis
    logical               :: stated, open_line

    if (.not. present(other)) then
       contribution = this % time_disagreement(solution, schemes, derivatives, by=by)
       return
    end if

    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    allocate(contribution(this % points % num_points()), source=0.0_dp)
    open_line = this % open_line()
    if (open_line) call this % differences % segment_relations(this % points % cells, tail, head, lower_weight, &
         & upper_weight)
    stated = .false.
    if (allocated(this % representation)) then
       do j = 1, size(this % representation)
          law = represented_component(this % representation(j) % equation(1) % graph(1))
          if (this % manifold % with_time .and. law(3) == FIRST_COORDINATE) cycle
          stated = .true.
          multipliers = solution % fields([this % representation(j) % multiplier % name])
          do i = 1, size(this % representation(j) % equation)
             law  = represented_component(this % representation(j) % equation(i) % graph(1))
             f    = law(1)
             axis = law(3) - merge(1, 0, this % manifold % with_time)
             ! the multiplier is the field: its row's work, mu, is the
             ! field times the row's measure
             if (.not. allocated(measure)) allocate(measure(ninst, ncells, 0:this % points % expansion % num_columns() - 1))
             measure = this % represented_measure(law)
             rows = other % derivative_rows(this % points % cells, axis, law(2))
             if (law(2) > 1) lower_rows = other % derivative_rows(this % points % cells, axis, law(2) - 1)
             allocate(values(ncells), derivative(ncells), lower(ncells))
             do k = 1, ninst
                values = solution % jet(this % rule % offset_of_field(f) + 1, [(this % points % point_of(k, c), c = 1, ncells)], 1)
                call rows % row_product([(c, c = 1, ncells)], values, derivative)
                if (open_line .and. k > 1) then
                   ! the other jet's order law(2) - 1, the values at order
                   ! zero, in the method's relation of each segment
                   lower = values
                   if (law(2) > 1) call lower_rows % row_product([(c, c = 1, ncells)], values, lower)
                   do c = 1, size(tail)
                      point = this % points % point_of(k, head(c))
                      contribution(point) = contribution(point) - multipliers % value(point, i) &
                           & * measure(k, head(c), 0) * (lower_weight(1, c) * lower(head(c)) &
                           & + lower_weight(2, c) * lower(tail(c)) + upper_weight(1, c) * derivative(head(c)) &
                           & + upper_weight(2, c) * derivative(tail(c)))
                   end do
                   cycle
                end if
                do c = 1, ncells
                   point = this % points % point_of(k, c)
                   contribution(point) = contribution(point) - multipliers % value(point, i) * measure(k, c, 0) &
                        & * (derivative(c) - solution % jet(this % rule % component_at(law(3), law(2), f) + 1, point, 1))
                end do
             end do
             deallocate(values, derivative, lower)
          end do
       end do
    end if
    if (.not. stated) then
       error stop 'operation_lagrangian: the disagreement reads the multipliers of a representation along space, &
            &stated as a residual and paired'
    end if

  end function disagreement
end module operation_lagrangian
