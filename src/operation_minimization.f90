!=====================================================================!
! Module that states the discrete minimizer M_h of a discrete
! Lagrangian L_h.
!
! L_h is solved block by block along its chain of instants. M_h pairs
! the rows of every block with a minimizer. The pairing is like that of
! a condition with its multiplier in L. The minimizer of a block may
! contain inner minimizers. tree(M_h) prints the whole structure:
!
!      (march)            over the blocks, forward for the state,
!         |               in reverse for the multipliers
!      [R_b] - (newton)   the rows of block b
!                 |
!              [J_b] - (elimination)       the jacobian of the rows
!                         |
!                      [S_b] - (dense direct)   the rows that remain
!                                               after the elimination
!
! The pairing. The minimizer stated for M_h is copied to every block.
! Each copy reads from the block's rows what it needs. The elimination
! reads the tying rows: the rows that define a derivative from other
! unknowns, such as a velocity from the positions by the time scheme.
! Rows without tying rows are refused, and the reason is named. Where
! no minimizer is stated, the rows of each block choose the default
! (default_minimizer).
!
! The minimand is the data M_h reads from L_h. It is an abstract type,
! and the discrete Lagrangian extends it. It states the blocks, and the
! earlier blocks each one reads. It gives the rows of a block at the
! state. It gives the right sides of every order of the expansion and
! of the adjoint. It places the multipliers and assembles the solution.
! M_h reads nothing else of L_h. Its estimate and its solution are one
! field for each manifold of L_h, which M_h passes to it and reads
! nothing in.
!
! The factors of a block. The jacobian of the rows of a block at its
! solution is formed once. It serves every order of the expansion
! along every direction. Its transpose is formed once, and serves every
! order of the adjoint. A direct solve factorises each of them once.
! Every later right side is substituted against those factors. Over
! several images the rows of a block may be cut into parts. Each
! image then forms the jacobian of its part alone, the rows it owns at
! the solution, and its transpose, the pattern reversed once the terms
! of its own columns that the neighbours state are received. The
! block's exchange gives the part (block_exchange), the whole where one
! image forms the rows: the expansions and the adjoint are written once
! over it, for any number of images.
!
!      forward, block by block      R_b(q_b) = 0          by M_b
!                                   J_b x    = rhs(d, m)  every column
!      reverse, block by block      J_b^T x  = rhs(o, d)  every order
!
! The schedule of the reverse sweep. The reverse sweep reads the state
! at every block. Where the forward sweep stores it at some boundaries
! only, the schedule states which it stores, and the reverse sweep's
! actions in order: restore, advance, store, reverse
! (reversal_schedule).
!
! The step of a free design. An iteration on a free design reads, of
! this module, the step of a quadratic model under the design's laws
! (quadratic_step), the update of the model's hessian and its shift
! (bfgs_update, positive_definite, shifted), the penalty of the merit
! (merit_penalty) and the test that refuses a step (refusal), by the
! rules stated below.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_minimization

  use util_precision             , only : dp
  use util_verbosity             , only : verbosity, set_verbosity
  use operation_execution        , only : execution_vertex, EXEC_VERTEX_LEAF, EXEC_VERTEX_INTEGER_POWER
  use operation_execution_lagrangian, only : execution_costs, execution_lagrangian, execution_optimum, &
       &                                  EXEC_STATUS_OPTIMAL, EXEC_STATUS_INFEASIBLE, EXEC_STATUS_UNSUPPORTED
  use operation_minimizer        , only : minimizer, solve_result, coarse_space, iterate_observer, balanced
  use operation_newton           , only : newton, unknown_elimination
  use operation_split_law        , only : split_law
  use operation_start            , only : history_extension, polynomial_extension, last_instant
  use operation_dense_direct     , only : dense_direct
  use operation_elimination      , only : elimination, entry_bytes
  use util_tally                 , only : memory_of_an_image, require_memory
  use operation_substructured    , only : substructured, direct_over
  use operation_gmres            , only : gmres
  use operation_gauss_seidel     , only : gauss_seidel
  use operation_spanning_tree    , only : spanning_tree
  use operation_stencil          , only : stencil
  use operation_linearization    , only : linearization, jacobian_of
  use operation_exchange         , only : exchange, replicated, blocked
  use operation_traversal        , only : traversal, TRAVERSAL_DEPTH
  use operation_residual_operator, only : residual_operator, chain_block
  use operation_field            , only : discrete_field, restriction, prolongation, monitor
  use field_calculus             , only : field
  use field_stored               , only : stored_field, typed_field_domain
  use view_directed_stored       , only : stored_directed_graph
  use operation_driver           , only : driver
  use view_read_write            , only : bipartite_digraph, FIRST_PART, SECOND_PART

  implicit none

  private

  public :: minimand, march_state, block_facts, discrete_minimizer
  public :: starting_guess, given_estimate, history_start, predicted_start
  public :: default_minimizer, minimizer_of, system_solution, rows_evaluated, products_alone
  public :: quadratic_step, positive_definite, bfgs_update, shifted, linear_solution, merit_penalty, refusal
  public :: reversal_schedule

  !-------------------------------------------------------------------!
  ! The rules of the iteration on a free design, each a choice of the
  ! discrete minimizer, the first of each its default:
  !
  !      the first hessian of the BFGS update, the identity times
  !        BFGS_START_STEP      s.y / s.s, the curvature along the first
  !                             step
  !        BFGS_START_GRADIENT  y.y / s.y, the largest curvature the
  !                             first step reads
  !
  ! The design is found by newton on its stationarity, z = (s, mu)
  ! (operation_design_stationarity): an inequality is a row of F by
  ! Fischer-Burmeister, the step is convex along the laws that bind, and
  ! a filter of J and the violation of the laws accepts its trials, with
  ! no penalty and no trust radius. The rules of the iteration it
  ! replaces, the penalty of the merit (PENALTY_AVERAGED,
  ! PENALTY_RISING), the refused step (REFUSAL_BY_RADIUS,
  ! REFUSAL_BY_SHIFT), the model's convexity (CONVEXITY_BY_SHIFT,
  ! CONVEXITY_ALONG_LAWS) and the trust radius (TRUST_BY_DOUBLING,
  ! TRUST_BY_CURVATURE), are retired: a minimizer that states them is
  ! accepted, and they choose nothing.
  !-------------------------------------------------------------------!

  integer, parameter, public :: PENALTY_AVERAGED = 1, PENALTY_RISING = 2
  integer, parameter, public :: REFUSAL_BY_RADIUS = 1, REFUSAL_BY_SHIFT = 2
  integer, parameter, public :: BFGS_START_STEP = 1, BFGS_START_GRADIENT = 2
  integer, parameter, public :: CONVEXITY_BY_SHIFT = 1, CONVEXITY_ALONG_LAWS = 2
  integer, parameter, public :: TRUST_BY_DOUBLING = 1, TRUST_BY_CURVATURE = 2

  ! The solves of a block's linear system, compared by their cost
  ! (least_solve): direct, its tying rows retained or eliminated, or
  ! iterated
  integer, parameter :: RETAINED_DIRECT = 1, ELIMINATED_DIRECT = 2, ITERATED = 3

  ! The bytes of a real
  real(dp), parameter :: word = real(storage_size(1.0_dp) / 8, dp)

  ! The actions of a scheduled reverse sweep (reversal_schedule)
  integer, parameter, public :: ACTION_RESTORE = 1, ACTION_ADVANCE = 2, ACTION_STORE = 3, ACTION_REVERSE = 4

  !-------------------------------------------------------------------!
  ! Type that models the state of a march: the data the blocks read and
  ! write (the tuples of every column at the instants and the stages,
  ! and the multipliers) as the minimand lays them out. The
  ! minimization passes it and reads nothing in it.
  !-------------------------------------------------------------------!

  type, abstract :: march_state
     ! the largest residual of the rows of a block at the march's
     ! solution
     real(dp) :: stationarity = 0.0_dp
  end type march_state

  !-------------------------------------------------------------------!
  ! Type that models the facts a block's default minimizer is chosen
  ! from:
  !
  !      with_space    whether the manifold has space
  !      whole_line    whether a block is the whole line at one moment
  !      continued     whether the march continues from the instant
  !                    before each block
  !      tying         whether the rows have tying rows
  !      cells, width  the number of cells, and the components of a
  !                    point
  !-------------------------------------------------------------------!

  type :: block_facts
     logical :: with_space = .false.
     logical :: whole_line = .false.
     logical :: continued  = .false.
     logical :: tying      = .false.
     integer :: cells      = 1
     integer :: width      = 1
  end type block_facts

  !-------------------------------------------------------------------!
  ! Type that models the minimand, the data of a minimization. A
  ! minimand may compose a coarser tier: a minimand of the same instants
  ! and blocks, of fewer fields, whose solution at each block, prolonged
  ! to this one's fields, begins this one's iteration there; with the
  ! restrictions of the coarser's fields this one does not name, and the
  ! prolongations of this one's fields the coarser does not name. The
  ! coarser tier may compose its own, so that a graded chain of tiers,
  !
  !      tier III  composes  tier II  composes  tier I
  !
  ! is one statement repeated: each block is solved from the coarsest
  ! tier up, each tier's solution beginning the next finer one's.
  !-------------------------------------------------------------------!

  type, abstract :: minimand
     ! the coarser tier, a minimand; stated unlimited, since a type that
     ! names its own class in an allocatable component is not assigned
     ! or deallocated correctly by gfortran 15.2 (a program of thirty
     ! lines faults on its second assignment)
     class(*)          , allocatable :: coarser
     type(restriction) , allocatable :: restrictions(:)
     type(prolongation), allocatable :: prolongations(:)
   contains
     ! Stops the program where the data cannot be minimized
     procedure(validation)        , deferred :: validate
     ! The blocks of the march, the blocks whose instants block b reads
     ! as its history, and the line a block is announced by, empty for
     ! none
     procedure(count_of_blocks)   , deferred :: num_blocks
     procedure(blocks_read)       , deferred :: history_of
     procedure(announcement)      , deferred :: block_label
     ! The facts a default minimizer is chosen from, and the image
     ! owning each unknown of a block's rows
     procedure(facts_of_blocks)   , deferred :: facts
     procedure(owners_of_rows)    , deferred :: unknown_owners
     ! The state from the estimates; block b's rows at the state, its
     ! estimate, its design and its owners, at the solution, with the
     ! jets of every column, where reversed; a column of the block
     ! written into the state
     procedure(state_of_estimate) , deferred :: begun
     procedure(rows_at_state)     , deferred :: block_system
     procedure(column_written)    , deferred :: written
     ! The columns of the expansion, (d, m, column), and the right side
     ! of order m along d at a block, the lower orders read from the
     ! state
     procedure(columns_of_expansion), deferred :: expansion_columns
     procedure(expansion_side)    , deferred :: expansion_right_side
     ! The solutions of the march, the state at every point of each
     ! manifold
     procedure(solution_of_state) , deferred :: march_solution
     ! Whether the equations are paired with their multiplier, and the
     ! adjoint: its data from the solutions, the right side of order o
     ! along d at a block, the multiplier of that order received, the
     ! multipliers of the block placed, the solutions with them
     procedure(pairing_stated)    , deferred :: equation_pairing
     procedure(adjoint_of_solution), deferred :: adjoint_begun
     procedure(adjoint_side)      , deferred :: adjoint_right_side
     procedure(multiplier_received), deferred :: adjoint_received
     procedure(multipliers_placed), deferred :: adjoint_placed
     procedure(solution_with_multipliers), deferred :: adjoint_solution
     ! The solution from an estimate, by a minimizer stated or, absent,
     ! by the one the facts choose, on one manifold and on the manifold
     ! of each part of a join
     procedure(minimand_solution) , deferred :: minimized
     procedure(minimand_solutions), deferred :: minimized_on_parts
     ! A predictor: matched to the data, its instants, blocks and
     ! continuation the data's, its own fields each restricted by one
     ! of the restrictions, and the data's fields it does not have
     ! prolonged by the prolongations; its estimates restricted from the
     ! data's; block b's history restricted from the data's state to the
     ! predictor's, and its solution at block b prolonged from the
     ! predictor's state to the data's, by name and by the prolongations
     procedure(predictor_matched) , deferred :: matched
     procedure(estimates_restricted), deferred :: restricted_estimates
     procedure(history_restricted), deferred :: restricted
     procedure(solution_prolonged), deferred :: prolonged
     ! the coarse space of block b's unknowns that the predictor's
     ! solution, prolonged onto the state, spans: the derivatives of
     ! what it wrote by the unknowns of the predictor's block
     procedure(space_spanned)     , deferred :: spanning
     ! The observer of a block's iterates that follows the rates of the
     ! monitors over the block
     procedure(block_monitored)   , deferred :: monitoring
     ! Composes a coarser tier, with the maps between its fields and
     ! this minimand's
     procedure :: composes
  end type minimand

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the check that the data can be minimized
     !----------------------------------------------------------------!

     subroutine validation(this)
       import :: minimand
       class(minimand), intent(in) :: this
     end subroutine validation

     !----------------------------------------------------------------!
     ! Interface for the number of blocks
     !----------------------------------------------------------------!

     integer function count_of_blocks(this)
       import :: minimand
       class(minimand), intent(in) :: this
     end function count_of_blocks

     !----------------------------------------------------------------!
     ! Interface for the blocks block b reads as its history
     !----------------------------------------------------------------!

     function blocks_read(this, b) result(read)
       import :: minimand
       class(minimand), intent(in) :: this
       integer        , intent(in) :: b
       integer, allocatable        :: read(:)
     end function blocks_read

     !----------------------------------------------------------------!
     ! Interface for the line block b is announced by
     !----------------------------------------------------------------!

     function announcement(this, b) result(line)
       import :: minimand
       class(minimand) , intent(in)  :: this
       integer         , intent(in)  :: b
       character(len=:), allocatable :: line
     end function announcement

     !----------------------------------------------------------------!
     ! Interface for the facts a default minimizer is chosen from
     !----------------------------------------------------------------!

     function facts_of_blocks(this) result(facts)
       import :: minimand, block_facts
       class(minimand), intent(in) :: this
       type(block_facts)           :: facts
     end function facts_of_blocks

     !----------------------------------------------------------------!
     ! Interface for the image owning each unknown of a block's rows
     !----------------------------------------------------------------!

     function owners_of_rows(this, blk) result(owner)
       import :: minimand, chain_block
       class(minimand)  , intent(in) :: this
       type(chain_block), intent(in) :: blk
       integer, allocatable          :: owner(:)
     end function owners_of_rows

     !----------------------------------------------------------------!
     ! Interface for the state of the march from the estimates, one on
     ! each manifold
     !----------------------------------------------------------------!

     subroutine predictor_matched(this, predictor, by, prolonging)
       import :: minimand, restriction, prolongation
       class(minimand)   , intent(in)    :: this
       class(minimand)   , intent(inout) :: predictor
       type(restriction) , intent(in)    :: by(:)
       type(prolongation), intent(in)    :: prolonging(:)
     end subroutine predictor_matched

     subroutine estimates_restricted(this, estimates, to, restricted, by)
       import :: minimand, discrete_field, restriction
       class(minimand)                  , intent(in)  :: this
       type(discrete_field)             , intent(in)  :: estimates(:)
       class(minimand)                  , intent(in)  :: to
       type(discrete_field), allocatable, intent(out) :: restricted(:)
       type(restriction)                , intent(in)  :: by(:)
     end subroutine estimates_restricted

     subroutine history_restricted(this, b, state, to, onto, by)
       import :: minimand, march_state, restriction
       class(minimand)   , intent(in)    :: this
       integer           , intent(in)    :: b
       class(march_state), intent(in)    :: state
       class(minimand)   , intent(in)    :: to
       class(march_state), intent(inout) :: onto
       type(restriction) , intent(inout) :: by(:)
     end subroutine history_restricted

     subroutine space_spanned(this, b, state, blk, from, space)
       import :: minimand, march_state, chain_block, coarse_space
       class(minimand)   , intent(in)    :: this
       integer           , intent(in)    :: b
       class(march_state), intent(inout) :: state
       type(chain_block) , intent(in)    :: blk, from
       type(coarse_space), intent(out)   :: space
     end subroutine space_spanned

     subroutine block_monitored(this, b, state, blk, monitors, observer)
       import :: minimand, march_state, chain_block, monitor, iterate_observer
       class(minimand)                     , intent(in)    :: this
       integer                             , intent(in)    :: b
       class(march_state)                  , intent(in)    :: state
       type(chain_block)                   , intent(in)    :: blk
       type(monitor)                       , intent(inout) :: monitors(:)
       class(iterate_observer), allocatable, intent(out)   :: observer
     end subroutine block_monitored

     subroutine solution_prolonged(this, b, state, to, onto, by)
       import :: minimand, march_state, prolongation
       class(minimand)   , intent(in)    :: this
       integer           , intent(in)    :: b
       class(march_state), intent(in)    :: state
       class(minimand)   , intent(in)    :: to
       class(march_state), intent(inout) :: onto
       type(prolongation), intent(inout) :: by(:)
     end subroutine solution_prolonged

     !----------------------------------------------------------------!
     ! Interface for the state from the estimates
     !----------------------------------------------------------------!

     subroutine state_of_estimate(this, estimates, state)
       import :: minimand, march_state, discrete_field
       class(minimand)                , intent(in)  :: this
       type(discrete_field)           , intent(in)  :: estimates(:)
       class(march_state), allocatable, intent(out) :: state
     end subroutine state_of_estimate

     !----------------------------------------------------------------!
     ! Interface for block b's rows at the state
     !----------------------------------------------------------------!

     subroutine rows_at_state(this, b, state, reversed, blk)
       import :: minimand, march_state, chain_block
       class(minimand)   , intent(in)    :: this
       integer           , intent(in)    :: b
       class(march_state), intent(inout) :: state
       logical           , intent(in)    :: reversed
       type(chain_block) , intent(out)   :: blk
     end subroutine rows_at_state

     !----------------------------------------------------------------!
     ! Interface for a column of a block written into the state
     !----------------------------------------------------------------!

     subroutine column_written(this, blk, x, column, state)
       import :: minimand, march_state, chain_block, dp
       class(minimand)   , intent(in)    :: this
       type(chain_block) , intent(in)    :: blk
       real(dp)          , intent(in)    :: x(:)
       integer           , intent(in)    :: column
       class(march_state), intent(inout) :: state
     end subroutine column_written

     !----------------------------------------------------------------!
     ! Interface for the columns of the expansion, (d, m, column)
     !----------------------------------------------------------------!

     function columns_of_expansion(this) result(columns)
       import :: minimand
       class(minimand), intent(in) :: this
       integer, allocatable        :: columns(:,:)
     end function columns_of_expansion

     !----------------------------------------------------------------!
     ! Interface for the right side of order m along d at a block
     !----------------------------------------------------------------!

     subroutine expansion_side(this, blk, d, m, state, rhs)
       import :: minimand, march_state, chain_block, dp
       class(minimand)      , intent(in)    :: this
       type(chain_block)    , intent(in)    :: blk
       integer              , intent(in)    :: d, m
       class(march_state)   , intent(inout) :: state
       real(dp), allocatable, intent(out)   :: rhs(:)
     end subroutine expansion_side

     !----------------------------------------------------------------!
     ! Interface for the solutions of the march, one on each manifold
     !----------------------------------------------------------------!

     subroutine solution_of_state(this, state, solutions)
       import :: minimand, march_state, discrete_field
       class(minimand)     , intent(in)    :: this
       class(march_state)  , intent(inout) :: state
       type(discrete_field), intent(out)   :: solutions(:)
     end subroutine solution_of_state

     !----------------------------------------------------------------!
     ! Interface for whether the equations are paired with their
     ! multiplier
     !----------------------------------------------------------------!

     logical function pairing_stated(this)
       import :: minimand
       class(minimand), intent(in) :: this
     end function pairing_stated

     !----------------------------------------------------------------!
     ! Interface for the adjoint's data from the solutions
     !----------------------------------------------------------------!

     subroutine adjoint_of_solution(this, solutions, state)
       import :: minimand, march_state, discrete_field
       class(minimand)     , intent(in)    :: this
       type(discrete_field), intent(in)    :: solutions(:)
       class(march_state)  , intent(inout) :: state
     end subroutine adjoint_of_solution

     !----------------------------------------------------------------!
     ! Interface for the adjoint's right side of order o along d at a
     ! block
     !----------------------------------------------------------------!

     subroutine adjoint_side(this, blk, o, d, state, rhs)
       import :: minimand, march_state, chain_block, dp
       class(minimand)      , intent(in)    :: this
       type(chain_block)    , intent(in)    :: blk
       integer              , intent(in)    :: o, d
       class(march_state)   , intent(inout) :: state
       real(dp), allocatable, intent(out)   :: rhs(:)
     end subroutine adjoint_side

     !----------------------------------------------------------------!
     ! Interface for the multiplier of an order received
     !----------------------------------------------------------------!

     subroutine multiplier_received(this, blk, o, d, x, state)
       import :: minimand, march_state, chain_block, dp
       class(minimand)   , intent(in)    :: this
       type(chain_block) , intent(in)    :: blk
       integer           , intent(in)    :: o, d
       real(dp)          , intent(in)    :: x(:)
       class(march_state), intent(inout) :: state
     end subroutine multiplier_received

     !----------------------------------------------------------------!
     ! Interface for the multipliers of a block placed
     !----------------------------------------------------------------!

     subroutine multipliers_placed(this, blk, state)
       import :: minimand, march_state, chain_block
       class(minimand)   , intent(in)    :: this
       type(chain_block) , intent(inout) :: blk
       class(march_state), intent(inout) :: state
     end subroutine multipliers_placed

     !----------------------------------------------------------------!
     ! Interface for the solutions completed with the multipliers
     !----------------------------------------------------------------!

     subroutine solution_with_multipliers(this, state, solutions)
       import :: minimand, march_state, discrete_field
       class(minimand)     , intent(in)    :: this
       class(march_state)  , intent(inout) :: state
       type(discrete_field), intent(inout) :: solutions(:)
     end subroutine solution_with_multipliers

  end interface

  !-------------------------------------------------------------------!
  ! Type that every starting guess extends: what a block of a march reads
  ! the point its minimizer starts from, without reading which kind it
  ! was given. A guess is begun on the data with the march and gives
  ! the rows of block b at its start:
  !
  !      begun         the guess readied for the march, from the estimates
  !      at_block      blk, the rows of block b and the unknowns they
  !                    start from; where the guess solved another problem
  !                    for them, the imbalance before it, against which
  !                    the block's tolerance is measured, and the coarse
  !                    space it spans; met, false where it did not
  !                    converge
  !      extensions    the extensions of the history the rows' unknowns
  !                    start from, unallocated from the estimate
  !      predicts      whether it solves another problem for them
  !
  ! Without more, the rows start where the data's own march states them.
  !-------------------------------------------------------------------!

  type, abstract :: starting_guess
   contains
     procedure :: begun    => guess_begun
     procedure :: at_block => guess_at_block
     procedure :: predicts => guess_predicts
     procedure(extensions_stated), deferred :: extensions
  end type starting_guess

  !-------------------------------------------------------------------!
  ! Type that starts every block from the estimate of the whole march
  !-------------------------------------------------------------------!

  type, extends(starting_guess) :: given_estimate
   contains
     procedure :: extensions => estimate_extensions
  end type given_estimate

  !-------------------------------------------------------------------!
  ! Type that starts every block after the first from the history before
  ! it, extended (operation_start): of_time, the unknowns of time alone,
  ! and of_space, the fields of space
  !
  !      history_start()                             the polynomial, and
  !                                                  the last instant
  !      history_start(of_time=taylor_extension())
  !-------------------------------------------------------------------!

  type, extends(starting_guess) :: history_start
     class(history_extension), allocatable :: of_time, of_space
   contains
     procedure :: extensions => history_extensions
  end type history_start

  interface history_start
     module procedure history_start_of
  end interface history_start

  !-------------------------------------------------------------------!
  ! Type that models the discrete minimizer: the minimizer stated for
  ! the rows of every block, or none, where the rows of each block
  ! choose the default. The march visits the blocks in the order of the
  ! digraph of the blocks and the data each one writes and reads.
  !
  ! A free design is found by newton on its stationarity above the
  ! march, each iterate one march at the design. Its stop is stated here
  ! as a block's minimizer states its own: at most design_iterations
  ! iterates, and the conditions of Karush, Kuhn and Tucker met, |F| of
  ! the stationarity, each equality and each inequality by
  ! Fischer-Burmeister below design_tolerance times the larger of one
  ! and the first stationarity.
  !-------------------------------------------------------------------!

  type :: discrete_minimizer
     class(minimizer) , allocatable :: block
     type(driver)     , allocatable :: march
     ! What each block starts from; unallocated, the estimate
     class(starting_guess), allocatable :: start
     ! the fields whose rate over each block the block's minimizer
     ! follows at each iterate
     type(monitor), allocatable :: monitors(:)
     type(block_facts)              :: facts
     integer                        :: blocks = 0
     integer                        :: design_iterations = 50
     real(dp)                       :: design_tolerance  = 1.0e-10_dp
     ! the rules of the iteration on a free design: the penalty of its
     ! merit, a refused step and the first hessian of the BFGS update
     integer                        :: design_penalty    = PENALTY_AVERAGED
     integer                        :: design_refusal    = REFUSAL_BY_RADIUS
     integer                        :: bfgs_start        = BFGS_START_STEP
     integer                        :: design_convexity  = CONVEXITY_BY_SHIFT
     integer                        :: design_trust      = TRUST_BY_DOUBLING
     ! the multipliers of the laws on the design at the first iterate,
     ! in their order; zero where absent
     real(dp), allocatable          :: design_multipliers(:)
     ! The elimination of the design coordinates it declares to enter the
     ! stationarity linearly, by their numbers; unallocated, none
     class(unknown_elimination), allocatable :: design_elimination
     ! The split laws of the design, one for each slot whose force is a
     ! sum of units; unallocated, none
     type(split_law), allocatable   :: design_splits(:)
     ! Whether the program stated the stop of the design, which the tree
     ! then prints
     logical                        :: design_stated = .false.
     ! The blocks between the states a reverse sweep stores, or the
     ! states it stores by the binomial schedule; zero, every state
     integer                        :: checkpoint = 0
     integer                        :: snapshots  = 0
   contains
     procedure, private :: minimizer_solution
     procedure, private :: minimizer_solutions
     generic   :: minimize => minimizer_solution, minimizer_solutions
     procedure :: marched  => minimization_marched
     procedure :: reversed => minimization_reversed
     procedure :: tree     => minimizer_tree
     procedure, private :: block_solved
     procedure, private :: start_residual
     procedure :: predicts  => minimizer_predicts
     procedure, private :: start_on
     procedure, private, non_overridable :: block_exchange
     procedure, private, non_overridable :: inputs_ensured
     procedure, private, non_overridable :: factorised
     procedure, private, non_overridable :: linearized_solution
  end type discrete_minimizer

  abstract interface

     !----------------------------------------------------------------!
     ! Interfaces for the solution from an estimate, with its outcome
     !----------------------------------------------------------------!

     recursive subroutine minimand_solution(this, solution, estimate, by)
       import :: minimand, discrete_field, discrete_minimizer
       class(minimand)         , intent(in)           :: this
       type(discrete_field)    , intent(out)          :: solution
       type(discrete_field)    , intent(in)           :: estimate
       type(discrete_minimizer), intent(in), optional :: by
     end subroutine minimand_solution

     recursive subroutine minimand_solutions(this, solutions, estimates, by)
       import :: minimand, discrete_field, discrete_minimizer
       class(minimand)         , intent(in)           :: this
       type(discrete_field)    , intent(out)          :: solutions(:)
       type(discrete_field)    , intent(in)           :: estimates(:)
       type(discrete_minimizer), intent(in), optional :: by
     end subroutine minimand_solutions

  end interface

  !-------------------------------------------------------------------!
  ! Type that models a tier of a predicted march: its minimand, its
  ! state, the maps from the next finer tier and onto it, the rows of
  ! its present block, the residual of that block at the start its
  ! history gives, and its minimizer
  !-------------------------------------------------------------------!

  type :: predicted_tier
     class(minimand)   , allocatable :: data
     class(march_state), allocatable :: state
     type(restriction) , allocatable :: restrictions(:)
     type(prolongation), allocatable :: prolongations(:)
     ! its estimates, restricted from the finer tier's
     type(discrete_field), allocatable :: estimates(:)
     type(chain_block)               :: blk
     real(dp)          , allocatable :: reference(:)
     type(discrete_minimizer)        :: minimizer
  end type predicted_tier

  !-------------------------------------------------------------------!
  ! Type that starts every block from the solution of a cheaper problem
  ! on the same instants and blocks, the predictor, whose own block is
  ! begun by the history, as a history_start states it: none, from the
  ! estimate. The predictor's solution at each block is prolonged to the
  ! data's fields of the same names. Without a predictor, it is the
  ! coarser tier the data composes.
  !
  !      predicted_start(P_h, solver=newton(dense_direct()), &
  !           & restrictions=[restriction(of=c, from=(x1 + x2) / 2.0_dp)], &
  !           & prolongations=[prolongation(of=x1, from=c - d)], from=history_start())
  !-------------------------------------------------------------------!

  type, extends(history_start) :: predicted_start
     class(minimand)   , allocatable :: predictor
     ! the minimizer of the predictor's blocks; unallocated, that of the
     ! data's
     class(minimizer)  , allocatable :: solver
     ! the restriction of each field of the predictor's that the data
     ! does not have, from the data's fields, and the prolongation of
     ! each field of the data's that the predictor does not have, from
     ! the predictor's
     type(restriction) , allocatable :: restrictions(:)
     type(prolongation), allocatable :: prolongations(:)
     ! the tiers of the prediction once begun, the coarser the later
     type(predicted_tier), allocatable, private :: tiers(:)
   contains
     procedure :: begun    => prediction_begun
     procedure :: at_block => prediction_at_block
     procedure :: predicts => prediction_predicts
     procedure, private :: tiers_of
  end type predicted_start

  interface predicted_start
     module procedure predicted_start_of
  end interface predicted_start

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the extensions of the history a guess starts from
     !----------------------------------------------------------------!

     subroutine extensions_stated(this, of_time, of_space)
       import :: starting_guess, history_extension
       class(starting_guess)                , intent(in)  :: this
       class(history_extension), allocatable, intent(out) :: of_time, of_space
     end subroutine extensions_stated

  end interface

  interface discrete_minimizer
     module procedure discrete_minimizer_of
  end interface discrete_minimizer

  ! The systems stated for their factors to be retained, numbered from
  ! one: a direct minimizer retains a factorisation for the system of
  ! its own number alone
  integer, save :: systems_stated = 0

contains

  !===================================================================!
  ! Creates the discrete minimizer of a minimand, with the minimizer
  ! stated for the rows of every block, or with none for the default,
  ! and the stop of a free design, design_iterations and
  ! design_tolerance, and the first hessian of its BFGS update,
  ! bfgs_start, each at its default where absent:
  !
  !      discrete_minimizer(L_h, design_iterations=100)
  !
  ! design_penalty, design_refusal, design_convexity and design_trust,
  ! the rules of the iteration that newton on the stationarity of the
  ! design replaces, are retired: a minimizer that states them is
  ! accepted, and they choose nothing.
  !
  ! The multipliers of the laws on the design start from
  ! design_multipliers, one for each law in the order the Lagrangian
  ! states them, or from zero where absent. With the hessian by the
  ! expansion, the first iterate's is then the Lagrangian's at those
  ! multipliers, J + mu . c, rather than J's alone; a design begun near
  ! a stationary point of the Lagrangian, from the weights and the
  ! multipliers of an earlier iteration, is begun from both:
  !
  !      discrete_minimizer(L_h, design_multipliers=[2.35_dp])
  !
  ! The design coordinates that design_elimination declares, by their
  ! numbers, leave newton's step on the design by its complement, and
  ! under a nonlinear elimination are solved at every iterate
  ! (operation_newton, unknown_elimination), with the multipliers of the laws
  ! that read them alone:
  !
  !      discrete_minimizer(L_h, design_elimination=nonlinear_elimination([1, 4]))
  !
  ! The weights of the units of a slot, whose sum alone the motion
  ! reads, are the nearest to a reference, zero where none is stated,
  ! by the split law of each slot (operation_split_law), the units'
  ! coordinates by column and the amplitude of each:
  !
  !      discrete_minimizer(L_h, design_splits=[split_law(reshape([1, 2, 3, 4], [2, 2]), [2, 4])])
  !
  ! Each block starts from the estimate, or from the starting guess
  ! stated, an object of one of the kinds of starting_guess:
  !
  !      discrete_minimizer(L_h, block, start=history_start())
  !      discrete_minimizer(L_h, block, start=predicted_start(P_h, from=history_start()))
  !
  ! The rate of a field over each block, such as the power the scheme
  ! gives it, the rate of the defect of the work-energy theorem, is
  ! printed at each iterate of the block's minimizer, for each monitor:
  !
  !      discrete_minimizer(L_h, block, monitors=[monitor(of=E - W, named='power of the scheme')])
  !
  ! The march has
  ! one rule per block. Rule b writes the datum of block b. It reads the
  ! data of the blocks in the history of block b. For a chain, each
  ! block reading the one before it:
  !
  !      rule 1 --writes--> datum 1 --read by--> rule 2 --writes--> datum 2 --read by--> rule 3
  !===================================================================!

  function discrete_minimizer_of(data, block, design_iterations, design_tolerance, start, monitors, &
       & design_penalty, design_refusal, bfgs_start, design_multipliers, &
       & checkpoint, snapshots, design_convexity, design_trust, design_elimination, design_splits) result(this)

    class(minimand) , intent(in)           :: data
    class(minimizer), intent(in), optional :: block
    integer         , intent(in), optional :: design_iterations
    real(dp)        , intent(in), optional :: design_tolerance
    class(starting_guess), intent(in), optional :: start
    type(monitor)   , intent(in), optional :: monitors(:)
    integer         , intent(in), optional :: design_penalty, design_refusal, bfgs_start, design_convexity
    integer         , intent(in), optional :: design_trust
    real(dp)        , intent(in), optional :: design_multipliers(:)
    class(unknown_elimination), intent(in), optional :: design_elimination
    type(split_law) , intent(in), optional :: design_splits(:)
    integer         , intent(in), optional :: checkpoint, snapshots
    type(discrete_minimizer)               :: this

    integer, allocatable    :: from_part(:), from_vertex(:), to_part(:), to_vertex(:), read(:)
    type(bipartite_digraph) :: over
    type(newton)            :: plain
    integer                 :: b

    if (present(block)) allocate(this % block, source=block)
    if (present(start)) allocate(this % start, source=start)
    if (present(monitors)) then
       this % monitors = monitors
    else
       allocate(this % monitors(0))
    end if
    if (present(design_iterations)) then
       if (design_iterations < 1) error stop 'operation_minimization: a design is found in one iterate at least'
       this % design_iterations = design_iterations
    end if
    if (present(design_tolerance)) then
       if (.not. (design_tolerance > 0.0_dp)) error stop 'operation_minimization: the tolerance of a design is positive'
       this % design_tolerance = design_tolerance
    end if
    if (present(design_penalty)) then
       if (design_penalty /= PENALTY_AVERAGED .and. design_penalty /= PENALTY_RISING) error stop &
            & 'operation_minimization: the penalty of a design''s merit is PENALTY_AVERAGED or PENALTY_RISING'
       this % design_penalty = design_penalty
    end if
    if (present(design_refusal)) then
       if (design_refusal /= REFUSAL_BY_RADIUS .and. design_refusal /= REFUSAL_BY_SHIFT) error stop &
            & 'operation_minimization: a refused step of a design is taken again by REFUSAL_BY_RADIUS or REFUSAL_BY_SHIFT'
       this % design_refusal = design_refusal
    end if
    if (present(bfgs_start)) then
       if (bfgs_start /= BFGS_START_STEP .and. bfgs_start /= BFGS_START_GRADIENT) error stop &
            & 'operation_minimization: the BFGS update starts by BFGS_START_STEP or BFGS_START_GRADIENT'
       this % bfgs_start = bfgs_start
    end if
    if (present(design_convexity)) then
       if (design_convexity /= CONVEXITY_BY_SHIFT .and. design_convexity /= CONVEXITY_ALONG_LAWS) error stop &
            & 'operation_minimization: the model of a design''s step is convex by CONVEXITY_BY_SHIFT or &
            &CONVEXITY_ALONG_LAWS'
       this % design_convexity = design_convexity
    end if
    if (present(design_trust)) then
       if (design_trust /= TRUST_BY_DOUBLING .and. design_trust /= TRUST_BY_CURVATURE) error stop &
            & 'operation_minimization: the trust radius of a design''s step is by TRUST_BY_DOUBLING or &
            &TRUST_BY_CURVATURE'
       this % design_trust = design_trust
    end if
    if (present(design_multipliers)) then
       if (.not. all(abs(design_multipliers) <= huge(1.0_dp))) error stop &
            & 'operation_minimization: the multipliers a design starts from are finite'
       this % design_multipliers = design_multipliers
    end if
    if (present(design_elimination)) allocate(this % design_elimination, source=design_elimination)
    if (present(design_splits)) this % design_splits = design_splits
    if (present(checkpoint)) this % checkpoint = checkpoint
    if (present(snapshots))  this % snapshots  = snapshots
    this % design_stated = present(design_iterations) .or. present(design_tolerance) .or. present(design_penalty) &
         & .or. present(design_refusal) .or. present(bfgs_start) .or. present(design_multipliers) &
         & .or. present(design_convexity) .or. present(design_trust) .or. present(design_elimination) &
         & .or. present(design_splits)
    this % facts  = data % facts()
    this % blocks = data % num_blocks()
    allocate(from_part(0), from_vertex(0), to_part(0), to_vertex(0))
    do b = 1, this % blocks
       read        = data % history_of(b)
       from_part   = [from_part, FIRST_PART, spread(SECOND_PART, 1, size(read))]
       from_vertex = [from_vertex, b, read]
       to_part     = [to_part, SECOND_PART, spread(FIRST_PART, 1, size(read))]
       to_vertex   = [to_vertex, b, spread(b, 1, size(read))]
    end do
    over = bipartite_digraph(this % blocks, this % blocks, from_part, from_vertex, to_part, to_vertex)
    if (allocated(this % block)) then
       this % march = driver(this % block, over)
    else
       plain % criterion = balanced
       this % march = driver(plain, over)
    end if

  end function discrete_minimizer_of

  !===================================================================!
  ! Minimizes the data by this minimizer, from an estimate: the one
  ! field of a manifold, or one on the manifold of each part of a join.
  ! A program that states its own minimizer calls it so; every other
  ! calls the minimization of its Lagrangian, whose facts choose one.
  !
  !      call M_h % minimize(L_h, solution, from=estimate)
  !===================================================================!

  recursive subroutine minimizer_solution(this, data, solution, from)

    class(discrete_minimizer), intent(in)  :: this
    class(minimand)          , intent(in)  :: data
    type(discrete_field)     , intent(out) :: solution
    type(discrete_field)     , intent(in)  :: from

    call data % minimized(solution, from, by=this)

  end subroutine minimizer_solution

  recursive subroutine minimizer_solutions(this, data, solutions, from)

    class(discrete_minimizer), intent(in)  :: this
    class(minimand)          , intent(in)  :: data
    type(discrete_field)     , intent(out) :: solutions(:)
    type(discrete_field)     , intent(in)  :: from(:)

    call data % minimized_on_parts(solutions, from, by=this)

  end subroutine minimizer_solutions

  !===================================================================!
  ! Marches. Forward, each block's rows at the state solved
  ! by its minimizer, the solution written, and each column of the
  ! expansion solved against the factors of the jacobian at the
  ! solution; the solutions assembled, one on each manifold of the
  ! data; with the equations paired, the adjoint in reverse (reversed)
  ! and the solutions completed with the multipliers. converged
  ! present, a block whose rows do not converge returns it false at
  ! once; state present, the state of the march.
  !===================================================================!

  subroutine minimization_marched(this, data, estimates, solutions, converged, state)

    class(discrete_minimizer)      , intent(in)            :: this
    class(minimand)                , intent(in)            :: data
    type(discrete_field)           , intent(in)            :: estimates(:)
    type(discrete_field)           , intent(out)           :: solutions(:)
    logical                        , intent(out), optional :: converged
    class(march_state), allocatable, intent(out), optional :: state

    class(march_state), allocatable :: march
    class(starting_guess), allocatable :: start
    type(chain_block)               :: blk
    class(minimizer)  , allocatable :: system
    ! the solver of the block before, with the factors of the last
    ! jacobian it formed
    class(minimizer)  , allocatable :: preceding
    type(exchange)                  :: part
    character(len=:)  , allocatable :: label
    integer           , allocatable :: order(:), columns(:,:)
    real(dp)          , allocatable :: rhs(:), x(:)
    logical                         :: met, chorded, refined
    real(dp)                        :: tolerance
    integer                         :: solves
    integer                         :: tick, tock, rate
    real(dp), allocatable           :: reference(:)
    type(coarse_space), allocatable :: space
    type(monitor)     , allocatable :: monitors(:)
    class(iterate_observer), allocatable :: observer
    integer                         :: i, b, j
    real(dp)                        :: residual

    call data % validate()
    if (allocated(this % monitors)) then
       monitors = this % monitors
    else
       allocate(monitors(0))
    end if
    if (present(converged)) converged = .true.
    call data % begun(estimates, march)
    columns = data % expansion_columns()
    ! what each block starts from
    call this % start_on(data, start)
    call start % begun(data, estimates, this)

    order = this % march % visits()
    do i = 1, size(order)
       b = order(i)
       label = data % block_label(b)
       if (verbosity >= 1 .and. len(label) > 0) print '(a)', label
       call start % at_block(b, data, march, this, blk, reference, space, met)
       if (.not. met) then
          if (present(converged)) then
             converged = .false.
             if (present(state)) call move_alloc(march, state)
             return
          end if
          error stop 'operation_minimization: the predictor did not converge on the rows of a block'
       end if
       ! the observer of the block's iterates, where monitors are stated
       if (size(monitors) > 0) then
          call data % monitoring(b, march, blk, monitors, observer)
       else if (allocated(observer)) then
          deallocate(observer)
       end if
       if (allocated(space)) then
          ! the block corrected along the space the predictor spans,
          ! where its minimizer corrects along one
          call this % block_solved(data, blk, met, reference, space, observer, residual=residual)
       else
          call this % block_solved(data, blk, met, observer=observer, preceding=preceding, residual=residual)
       end if
       if (.not. met) then
          if (present(converged)) then
             converged = .false.
             if (present(state)) call move_alloc(march, state)
             return
          end if
          error stop 'operation_minimization: minimize did not converge on the rows of a block'
       end if
       call data % written(blk, blk % q, 0, march)
       march % stationarity = max(march % stationarity, residual)
       if (size(columns, 2) == 0) cycle
       part = this % block_exchange(data, blk)
       call this % factorised(data, blk, part, .false., system, tolerance)
       ! against the chord's factors where the block's newton states it
       ! and shares them with the whole
       chorded = chord_factors_shared(preceding, part)
       do j = 1, size(columns, 2)
          call system_clock(tick, rate)
          call data % expansion_right_side(blk, columns(1, j), columns(2, j), march, rhs)
          ! against the chord's factors, or, where they stall short of
          ! the tolerance, against the exact jacobian's own
          refined = .false.
          if (chorded) call chord_substituted(system, preceding, part, rhs, tolerance, x, solves, refined)
          if (.not. refined) call substituted(system, part, rhs, tolerance, x, solves)
          call system_clock(tock)
          if (verbosity >= 1) print '(a,i0,a,i0,a,i0,a,a,f9.3,a)', 'expansion ', columns(1, j), &
               & ' along the design, order ', columns(2, j), ': ', solves, ' solves', &
               & trim(merge(' against the chord''s factors', ' against its own factors    ', refined)), &
               & real(tock - tick, dp) / real(rate, dp), ' s'
          call data % written(blk, x, columns(3, j), march)
       end do
    end do
    call data % march_solution(march, solutions)

    if (data % equation_pairing()) then
       call this % reversed(data, solutions, march)
       call data % adjoint_solution(march, solutions)
    end if
    if (present(state)) call move_alloc(march, state)

  end subroutine minimization_marched

  !===================================================================!
  ! Composes a coarser tier into a minimand: the coarser minimand, the
  ! restrictions of the coarser's fields this one does not name, and
  ! the prolongations of this one's fields the coarser does not name,
  ! none where absent. A coarser tier composed before is replaced.
  !===================================================================!

  subroutine composes(this, coarser, restrictions, prolongations)

    class(minimand)   , intent(inout)        :: this
    class(minimand)   , intent(in)           :: coarser
    type(restriction) , intent(in), optional :: restrictions(:)
    type(prolongation), intent(in), optional :: prolongations(:)

    if (allocated(this % coarser)) deallocate(this % coarser)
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

  end subroutine composes

  !===================================================================!
  ! Returns the tiers that predict a march of the data, the coarser the
  ! later: the predictor stated to this start with its maps, or, if
  ! none is stated, the data's coarser tier with the data's maps; then
  ! the coarser tier of each, with its maps; none where neither is
  !===================================================================!

  function tiers_of(this, data) result(tiers)

    class(predicted_start), intent(in) :: this
    class(minimand)       , intent(in) :: data
    type(predicted_tier), allocatable  :: tiers(:)

    integer :: k, n

    n = 0
    if (allocated(this % predictor)) then
       n = 1 + depth_of(this % predictor)
    else if (allocated(data % coarser)) then
       n = depth_of(data)
    end if
    allocate(tiers(n))
    if (n == 0) return
    if (allocated(this % predictor)) then
       allocate(tiers(1) % data, source=this % predictor)
       tiers(1) % restrictions  = maps_restricting(this % restrictions)
       tiers(1) % prolongations = maps_prolonging(this % prolongations)
    else
       call tier_data(data % coarser, tiers(1) % data)
       tiers(1) % restrictions  = maps_restricting(data % restrictions)
       tiers(1) % prolongations = maps_prolonging(data % prolongations)
    end if
    do k = 2, n
       call tier_data(tiers(k - 1) % data % coarser, tiers(k) % data)
       tiers(k) % restrictions  = maps_restricting(tiers(k - 1) % data % restrictions)
       tiers(k) % prolongations = maps_prolonging(tiers(k - 1) % data % prolongations)
    end do

  contains

    ! the number of coarser tiers beneath a minimand
    recursive integer function depth_of(tier) result(depth)
      class(minimand), intent(in) :: tier
      depth = 0
      if (.not. allocated(tier % coarser)) return
      select type (below => tier % coarser)
      class is (minimand)
         depth = 1 + depth_of(below)
      class default
         error stop 'operation_minimization: the coarser tier of a minimand is a minimand'
      end select
    end function depth_of

    ! a coarser tier, a minimand, as the data of a tier of the march
    subroutine tier_data(coarser, data)
      class(*)       , intent(in)               :: coarser
      class(minimand), intent(out), allocatable :: data
      select type (coarser)
      class is (minimand)
         allocate(data, source=coarser)
      class default
         error stop 'operation_minimization: the coarser tier of a minimand is a minimand'
      end select
    end subroutine tier_data

    pure function maps_restricting(by) result(maps)
      type(restriction), intent(in), allocatable :: by(:)
      type(restriction), allocatable             :: maps(:)
      if (allocated(by)) then
         maps = by
      else
         allocate(maps(0))
      end if
    end function maps_restricting

    pure function maps_prolonging(by) result(maps)
      type(prolongation), intent(in), allocatable :: by(:)
      type(prolongation), allocatable             :: maps(:)
      if (allocated(by)) then
         maps = by
      else
         allocate(maps(0))
      end if
    end function maps_prolonging

  end function tiers_of

  !===================================================================!
  ! Begins a tier of a predicted march from the next finer one: matched
  ! to it, validated, begun from the finer's estimates restricted to its
  ! fields, and given its minimizer, the predictor's minimizer stated,
  ! else the data's
  !===================================================================!

  subroutine tier_begun(finer, estimates, tier, solver, by)

    class(minimand)          , intent(in)    :: finer
    type(discrete_field)     , intent(in)    :: estimates(:)
    type(predicted_tier)     , intent(inout) :: tier
    class(minimizer)         , intent(in), allocatable :: solver
    class(discrete_minimizer), intent(in)    :: by

    call finer % matched(tier % data, tier % restrictions, tier % prolongations)
    call tier % data % validate()
    call finer % restricted_estimates(estimates, tier % data, tier % estimates, tier % restrictions)
    call tier % data % begun(tier % estimates, tier % state)
    if (allocated(solver)) then
       tier % minimizer = discrete_minimizer(tier % data, solver)
    else if (allocated(by % block)) then
       tier % minimizer = discrete_minimizer(tier % data, by % block)
    else
       tier % minimizer = discrete_minimizer(tier % data)
    end if

  end subroutine tier_begun

  !===================================================================!
  ! Returns whether a block's start is another problem solved for it
  !===================================================================!

  logical function minimizer_predicts(this) result(predicts)

    class(discrete_minimizer), intent(in) :: this

    predicts = .false.

    if (allocated(this % start)) predicts = this % start % predicts()

  end function minimizer_predicts

  !===================================================================!
  ! Sets what the blocks of a march of the data start from: the guess
  ! stated, or the estimate where none is; and where the data composes
  ! a coarser tier and the guess solves none, that tier, begun by the
  ! guess
  !===================================================================!

  subroutine start_on(this, data, start)

    class(discrete_minimizer)         , intent(in)  :: this
    class(minimand)                   , intent(in)  :: data
    class(starting_guess), allocatable, intent(out) :: start

    type(predicted_start) :: tiered

    if (allocated(data % coarser) .and. .not. this % predicts()) then

       ! the data's own coarser tier, begun by the guess stated
       if (allocated(this % start)) call this % start % extensions(tiered % of_time, tiered % of_space)
       allocate(start, source=tiered)

    else if (allocated(this % start)) then

       allocate(start, source=this % start)

    else

       allocate(given_estimate :: start)

    end if

  end subroutine start_on

  !===================================================================!
  ! Readies a guess that solves no other problem: nothing to ready
  !===================================================================!

  subroutine guess_begun(this, data, estimates, by)

    class(starting_guess)    , intent(inout) :: this
    class(minimand)          , intent(in)    :: data
    type(discrete_field)     , intent(in)    :: estimates(:)
    class(discrete_minimizer), intent(in)    :: by

    associate (unread => this, unread_data => data, unread_estimates => estimates, unread_by => by); end associate

  end subroutine guess_begun

  !===================================================================!
  ! The start of block b by a guess that solves no other problem: the
  ! rows of the block where the data's march states them, from the
  ! estimate or from the history extended
  !===================================================================!

  subroutine guess_at_block(this, b, data, march, by, blk, reference, space, met)

    class(starting_guess)          , intent(inout) :: this
    integer                        , intent(in)    :: b
    class(minimand)                , intent(in)    :: data
    class(march_state)             , intent(inout) :: march
    class(discrete_minimizer)      , intent(in)    :: by
    type(chain_block)              , intent(out)   :: blk
    real(dp)          , allocatable, intent(out)   :: reference(:)
    type(coarse_space), allocatable, intent(out)   :: space
    logical                        , intent(out)   :: met

    associate (unread => this, unread_by => by); end associate

    call data % block_system(b, march, .false., blk)

    met = .true.

  end subroutine guess_at_block

  !===================================================================!
  ! Returns false: a guess solves no other problem unless its kind
  ! states it
  !===================================================================!

  logical function guess_predicts(this) result(predicts)

    class(starting_guess), intent(in) :: this

    associate (unread => this); end associate

    predicts = .false.

  end function guess_predicts

  !===================================================================!
  ! Returns no extension: every block starts from the estimate
  !===================================================================!

  subroutine estimate_extensions(this, of_time, of_space)

    class(given_estimate)                , intent(in)  :: this
    class(history_extension), allocatable, intent(out) :: of_time, of_space

    associate (unread => this); end associate

  end subroutine estimate_extensions

  !===================================================================!
  ! Creates the start from the history: the extension of the unknowns
  ! of time alone, the polynomial where absent, and that of the fields
  ! of space, the last instant where absent
  !===================================================================!

  function history_start_of(of_time, of_space) result(this)

    class(history_extension), intent(in), optional :: of_time, of_space
    type(history_start)                            :: this

    ! the unknowns of time alone
    if (present(of_time)) then
       allocate(this % of_time, source=of_time)
    else
       allocate(polynomial_extension :: this % of_time)
    end if

    ! the fields of space
    if (present(of_space)) then
       allocate(this % of_space, source=of_space)
    else
       allocate(last_instant :: this % of_space)
    end if

  end function history_start_of

  !===================================================================!
  ! Returns the extensions of the history the start states
  !===================================================================!

  subroutine history_extensions(this, of_time, of_space)

    class(history_start)                 , intent(in)  :: this
    class(history_extension), allocatable, intent(out) :: of_time, of_space

    if (allocated(this % of_time))  allocate(of_time , source=this % of_time)
    if (allocated(this % of_space)) allocate(of_space, source=this % of_space)

  end subroutine history_extensions

  !===================================================================!
  ! Creates the start from a predictor. Invalid input: maps between the
  ! fields of a predictor that is not stated.
  !===================================================================!

  function predicted_start_of(predictor, solver, restrictions, prolongations, from) result(this)

    class(minimand)    , intent(in), optional :: predictor
    class(minimizer)   , intent(in), optional :: solver
    type(restriction)  , intent(in), optional :: restrictions(:)
    type(prolongation) , intent(in), optional :: prolongations(:)
    type(history_start), intent(in), optional :: from
    type(predicted_start)                     :: this

    if ((present(restrictions) .or. present(prolongations)) .and. .not. present(predictor)) error stop &
         & 'operation_minimization: restrictions and prolongations are stated with the predictor whose fields they map'

    ! the predictor and its minimizer
    if (present(predictor)) allocate(this % predictor, source=predictor)
    if (present(solver))    allocate(this % solver   , source=solver)

    ! the maps between its fields and the data's
    allocate(this % restrictions(0), this % prolongations(0))
    if (present(restrictions))  this % restrictions  = restrictions
    if (present(prolongations)) this % prolongations = prolongations

    ! where the predictor's own blocks start
    if (present(from)) call from % extensions(this % of_time, this % of_space)

  end function predicted_start_of

  !===================================================================!
  ! Returns true: the predictor is another problem solved for a block
  !===================================================================!

  logical function prediction_predicts(this) result(predicts)

    class(predicted_start), intent(in) :: this

    associate (unread => this); end associate

    predicts = .true.

  end function prediction_predicts

  !===================================================================!
  ! Readies the tiers of the prediction: the predictor stated, or the
  ! data's own coarser tier, and each one's coarser after it; each
  ! matched to the next finer and begun from its estimates restricted
  ! to its fields
  !===================================================================!

  subroutine prediction_begun(this, data, estimates, by)

    class(predicted_start)   , intent(inout) :: this
    class(minimand)          , intent(in)    :: data
    type(discrete_field)     , intent(in)    :: estimates(:)
    class(discrete_minimizer), intent(in)    :: by

    integer :: k

    if (.not. allocated(this % predictor) .and. .not. allocated(data % coarser)) error stop &
         & 'operation_minimization: a predicted start states its predictor, or begins data that composes a coarser tier'

    if (allocated(this % tiers)) deallocate(this % tiers)
    this % tiers = this % tiers_of(data)

    do k = 1, size(this % tiers)
       if (k == 1) then
          call tier_begun(data, estimates, this % tiers(1), this % solver, by)
       else
          call tier_begun(this % tiers(k - 1) % data, this % tiers(k - 1) % estimates, this % tiers(k), &
               &          this % solver, by)
       end if
    end do

  end subroutine prediction_begun

  !===================================================================!
  ! The start of block b from the solution of its predictor: the block
  ! solved on each tier from the coarsest up, each tier's solution
  ! prolonged to the next finer one's start, the finest the data's
  !===================================================================!

  subroutine prediction_at_block(this, b, data, march, by, blk, reference, space, met)

    class(predicted_start)         , intent(inout) :: this
    integer                        , intent(in)    :: b
    class(minimand)                , intent(in)    :: data
    class(march_state)             , intent(inout) :: march
    class(discrete_minimizer)      , intent(in)    :: by
    type(chain_block)              , intent(out)   :: blk
    real(dp)          , allocatable, intent(out)   :: reference(:)
    type(coarse_space), allocatable, intent(out)   :: space
    logical                        , intent(out)   :: met

    integer :: k, n

    allocate(space)

    associate (tiers => this % tiers)

      n = size(tiers)

      ! the imbalance at the start the history gives, against which the
      ! block's tolerance is measured
      call data % block_system(b, march, .false., blk)
      reference = by % start_residual(data, blk)

      ! the history restricted to every tier, each from the next finer
      call data % restricted(b, march, tiers(1) % data, tiers(1) % state, tiers(1) % restrictions)

      do k = 2, n
         call tiers(k - 1) % data % restricted(b, tiers(k - 1) % state, tiers(k) % data, tiers(k) % state, &
              &                                tiers(k) % restrictions)
      end do

      ! the same imbalance on every tier a coarser one begins
      do k = 1, n
         call tiers(k) % data % block_system(b, tiers(k) % state, .false., tiers(k) % blk)
         if (k < n) tiers(k) % reference = tiers(k) % minimizer % start_residual(tiers(k) % data, tiers(k) % blk)
      end do

      ! the block solved from the coarsest tier up, each solution
      ! prolonged to the next finer tier
      do k = n, 1, -1

         if (k == n) then
            call tiers(k) % minimizer % block_solved(tiers(k) % data, tiers(k) % blk, met)
         else
            call tiers(k) % data % block_system(b, tiers(k) % state, .false., tiers(k) % blk)
            call tiers(k) % data % spanning(b, tiers(k) % state, tiers(k) % blk, tiers(k + 1) % blk, space)
            call tiers(k) % minimizer % block_solved(tiers(k) % data, tiers(k) % blk, met, tiers(k) % reference, space)
         end if

         if (.not. met) return

         call tiers(k) % data % written(tiers(k) % blk, tiers(k) % blk % q, 0, tiers(k) % state)

         if (k == 1) then
            call tiers(1) % data % prolonged(b, tiers(1) % state, data, march, tiers(1) % prolongations)
         else
            call tiers(k) % data % prolonged(b, tiers(k) % state, tiers(k - 1) % data, tiers(k - 1) % state, &
                 &                           tiers(k) % prolongations)
         end if

      end do

      ! the data's rows at the start the predictor gives, and the coarse
      ! space it spans
      call data % block_system(b, march, .false., blk)
      call data % spanning(b, march, blk, tiers(1) % blk, space)

    end associate

  end subroutine prediction_at_block

  !===================================================================!
  ! Solves the adjoint of a march, on its state: in reverse, each
  ! block's transposed rows at the solution, every order of the adjoint
  ! along every direction the march expanded, column zero first, solved
  ! against their factors, the multipliers of each order received and
  ! the block's placed. A right side that is zero has the zero
  ! solution, which no factorisation forms: a block is factorised at
  ! its first right side not zero, so that the sweep of a functional
  ! that reads no unknown, whose right sides are all zero, factorises
  ! nothing. The right side is zero when it is zero on every image that
  ! forms the block's rows, the block's exchange deciding: one maximum
  ! over the images where the rows are cut, none where an image forms
  ! them whole, alone or with others. The transpose of rows that read
  ! every point is not formed in parts (factorised): each right side is
  ! then solved on the rows linearized at the solution.
  !
  !      orders(:, 1)    (1, 0, 0)     the multipliers of the solution
  !      orders(:, 2:)   the columns of the expansion, (d, m, column)
  !===================================================================!

  subroutine minimization_reversed(this, data, solutions, state)

    class(discrete_minimizer), intent(in)    :: this
    class(minimand)          , intent(in)    :: data
    type(discrete_field)     , intent(in)    :: solutions(:)
    class(march_state)       , intent(inout) :: state

    type(chain_block)             :: blk
    class(minimizer), allocatable :: system
    type(exchange)                :: part
    character(len=:), allocatable :: label
    integer         , allocatable :: order(:), columns(:,:), orders(:,:)
    real(dp)        , allocatable :: rhs(:), x(:)
    logical                       :: factors
    real(dp)                      :: tolerance, nonzero
    integer                       :: i, b, j

    columns = data % expansion_columns()
    allocate(orders(3, 1 + size(columns, 2)))
    orders(:, 1)  = [1, 0, 0]
    orders(:, 2:) = columns
    call data % adjoint_begun(solutions, state)
    order = this % march % visits()
    do i = size(order), 1, -1
       b = order(i)
       label = data % block_label(b)
       if (verbosity >= 1 .and. len(label) > 0) print '(a)', 'adjoint  ' // label
       call data % block_system(b, state, .true., blk)
       part    = this % block_exchange(data, blk)
       factors = .false.
       do j = 1, size(orders, 2)
          if (verbosity >= 1 .and. orders(2, j) > 0) print '(a,i0,a,i0)', 'adjoint expansion ', orders(1, j), &
               & ' along the design, order ', orders(2, j)
          call data % adjoint_right_side(blk, orders(2, j), orders(1, j), state, rhs)
          ! zero on every image that forms the rows, the same decision
          ! on each
          nonzero = part % maximum(merge(1.0_dp, 0.0_dp, any(rhs /= 0.0_dp)))
          if (nonzero == 0.0_dp) then
             x = spread(0.0_dp, 1, size(rhs))
          else
             if (.not. factors) call this % factorised(data, blk, part, .true., system, tolerance)
             factors = .true.
             if (allocated(system)) then
                call substituted(system, part, rhs, tolerance, x)
             else
                call this % linearized_solution(data, blk, .true., rhs, x)
             end if
          end if
          call data % adjoint_received(blk, orders(2, j), orders(1, j), x, state)
       end do
       call data % adjoint_placed(blk, state)
    end do

  end subroutine minimization_reversed

  !===================================================================!
  ! Solves the rows of a block by the minimizer of the block, from the
  ! estimate of the block. The minimizer is the one stated, or the
  ! default of the rows; preceding, the solver of the block before,
  ! reused where it solves as many unknowns (system_solution).
  !===================================================================!

  subroutine block_solved(this, data, blk, converged, reference, spanned, observer, preceding, residual)

    class(discrete_minimizer), intent(in)           :: this
    class(minimand)          , intent(in)           :: data
    type(chain_block)        , intent(inout)        :: blk
    logical                  , intent(out)          :: converged
    real(dp)                 , intent(in), optional :: reference(:)
    type(coarse_space)       , intent(in), optional :: spanned
    class(iterate_observer)  , intent(in), optional, allocatable :: observer
    class(minimizer), allocatable, intent(inout), optional :: preceding
    real(dp)                 , intent(out), optional :: residual

    class(minimizer), allocatable :: M_b

    call minimizer_of(blk % rows, data % facts(), M_b, this)
    if (present(reference)) M_b % reference = reference
    if (present(spanned)) call M_b % spanned(spanned)
    if (present(observer)) then
       if (allocated(observer)) allocate(M_b % observer, source=observer)
    end if
    call system_solution(M_b, blk % rows, data % facts(), blk % design, blk % q, converged, &
         & owners=data % unknown_owners(blk), preceding=preceding, residual=residual)

  end subroutine block_solved

  !===================================================================!
  ! Returns the residual of a block's rows at its start: the reference
  ! of a block begun from a predictor, taken at the start the march's
  ! history gives, which its minimizer measures as it measures its own
  !===================================================================!

  function start_residual(this, data, blk) result(residual)

    class(discrete_minimizer), intent(in) :: this
    class(minimand)          , intent(in) :: data
    type(chain_block)        , intent(in) :: blk

    real(dp), allocatable :: residual(:)

    class(minimizer), allocatable :: M_b
    type(stored_field), allocatable :: inputs(:)

    call minimizer_of(blk % rows, data % facts(), M_b, this)
    call stated(M_b, blk % rows, blk % design)
    call M_b % evaluate(blk % q, residual, inputs)

  end function start_residual

  !===================================================================!
  ! Returns the exchange of rows solved by M_b: the part of the rows
  ! this image forms, and the restriction and the assembly that pass a
  ! vector of the rows to the part and back. Where the owners of the
  ! unknowns are several, the cells of a region, the instants of a
  ! block or the parts of a join divided among the images, and M_b
  ! solves a part (distributed), the part the rows cut by those owners
  ! (cut): the partitioner's cut of the coupling of the rows' points,
  ! or of a join's unknowns; elsewhere the whole, which each image that
  ! forms the rows forms whole (replicated), its restriction and
  ! assembly the identity, reading no other image and of no width per
  ! point, since a join, whose parts store points of their own strides,
  ! has none. The same on every image.
  !===================================================================!

  function rows_exchange(M_b, rows, owners) result(part)
    class(minimizer)       , intent(in)           :: M_b
    type(residual_operator), intent(in)           :: rows
    integer                , intent(in), optional :: owners(:)
    type(exchange)                                :: part
    if (present(owners)) then
       if (minval(owners) /= maxval(owners) .and. distributed(M_b, rows % is_join())) then
          part = rows % cut(owners)
          return
       end if
    end if
    part = replicated(rows % num_unknowns())
  end function rows_exchange

  !===================================================================!
  ! Returns the exchange of a block (rows_exchange), its unknowns'
  ! owners the block's
  !===================================================================!

  function block_exchange(this, data, blk) result(part)
    class(discrete_minimizer), intent(in) :: this
    class(minimand)          , intent(in) :: data
    type(chain_block)        , intent(in) :: blk
    type(exchange)                        :: part
    class(minimizer), allocatable         :: M_b
    call minimizer_of(blk % rows, data % facts(), M_b, this)
    part = rows_exchange(M_b, blk % rows, data % unknown_owners(blk))
  end function block_exchange

  !===================================================================!
  ! Returns the minimizer of rows over the part of an exchange, the
  ! strategy of the solve chosen by the minimizer stated:
  !
  !      a minimizer that solves a part    itself, iterated over the
  !      (gmres, gauss-seidel)             parts, the halo exchanged at
  !                                        each product
  !      newton over a direct solve        the direct solve over the
  !                                        part (direct_over): itself
  !                                        on the whole, substructured
  !                                        where the rows are cut
  !      newton that declares an           over rows cut, the step of every
  !      elimination                       unknown, by the minimizer inside
  !                                        the complement over the part, the
  !                                        unknowns eliminated those
  !                                        declared, or the tying rows, in
  !                                        the whole's numbers
  !                                        (operation_newton)
  !      any other                         itself, the part the whole
  !
  ! The program states its method once, a direct solve or an iterated
  ! one, and the method solves the parts: no program states how its
  ! rows are cut.
  !===================================================================!

  function parted(M_b, part, rows) result(P_b)
    class(minimizer)       , intent(in) :: M_b
    type(exchange)         , intent(in) :: part
    type(residual_operator), intent(in) :: rows
    class(minimizer), allocatable       :: P_b
    class(minimizer), allocatable       :: direct
    integer                             :: i
    allocate(P_b, source=M_b)
    select type (P_b)
    type is (newton)
       if (.not. allocated(P_b % inner)) return
       if (.not. part % identity .and. allocated(P_b % eliminating)) then
          select type (inner => P_b % inner)
          type is (elimination)
             if (.not. allocated(P_b % eliminating % unknowns) .and. allocated(rows % tying)) &
                  & P_b % eliminating % unknowns = pack([(i, i = 1, size(rows % tying))], rows % tying)
             allocate(direct, source=inner % inner)
          end select
          if (allocated(direct)) call move_alloc(direct, P_b % inner)
       end if
       select type (inner => P_b % inner)
       type is (dense_direct)
          allocate(direct, source=direct_over(inner, part))
       end select
       if (allocated(direct)) call move_alloc(direct, P_b % inner)
    end select
  end function parted

  !===================================================================!
  ! Returns whether a minimizer solves its part of rows cut over the
  ! images, of a join where joined. Newton solves a part where its inner
  ! minimizer does, and over a direct solve, substructured (parted); a
  ! newton that declares an elimination, where the minimizer inside the
  ! complement does, which solves the step of every unknown there.
  ! GMRES solves a part where its preconditioner does, or without one.
  ! Gauss-Seidel solves a part where its blocks are the exchange's, the
  ! tuples of the points: not of a join, whose sweeps relax its moments,
  ! which no cut by its parts keeps whole (paired_with), as no cut keeps
  ! the line of an open line whole. A substructured solve solves a part.
  ! An elimination and a direct solve alone factorise whole rows only.
  !===================================================================!

  recursive logical function distributed(M_b, joined) result(parts)
    class(minimizer), intent(in) :: M_b
    logical         , intent(in) :: joined
    parts = .false.
    select type (M_b)
    type is (newton)
       if (.not. allocated(M_b % inner)) return
       parts = distributed(M_b % inner, joined)
       select type (inner => M_b % inner)
       type is (dense_direct)
          parts = .true.
       type is (elimination)
          if (allocated(M_b % eliminating) .and. allocated(inner % inner)) then
             select type (own => inner % inner)
             type is (dense_direct)
                parts = .true.
             class default
                parts = distributed(own, joined)
             end select
          end if
       end select
    type is (gmres)
       parts = .true.
       if (allocated(M_b % preconditioner)) parts = distributed(M_b % preconditioner, joined)
    type is (gauss_seidel)
       parts = .not. joined
    type is (substructured)
       parts = .true.
    end select
  end function distributed

  !===================================================================!
  ! Returns the minimizer of rows: a copy of the minimizer of by,
  ! paired with the rows. Without by, or where by states no minimizer,
  ! the default the rows choose.
  !===================================================================!

  subroutine minimizer_of(rows, facts, M_b, by)

    type(residual_operator)      , intent(in)           :: rows
    type(block_facts)            , intent(in)           :: facts
    class(minimizer), allocatable, intent(out)          :: M_b
    type(discrete_minimizer)     , intent(in), optional :: by

    if (present(by)) then
       if (allocated(by % block)) then
          allocate(M_b, source=by % block)
          call paired_with(M_b, rows, facts)
          return
       end if
    end if
    call default_minimizer(facts, M_b, rows)

  end subroutine minimizer_of

  !===================================================================!
  ! Returns whether the minimizer of rows passes its linear systems as
  ! products alone, so that the rows linearized for it form no entry
  !===================================================================!

  logical function products_alone(rows, facts, by)

    type(residual_operator) , intent(in)           :: rows
    type(block_facts)       , intent(in)           :: facts
    type(discrete_minimizer), intent(in), optional :: by

    class(minimizer), allocatable :: M_b

    call minimizer_of(rows, facts, M_b, by)
    products_alone = by_products_alone(M_b)

  end function products_alone

  !===================================================================!
  ! Pairs a minimizer with rows: each minimizer in it reads from the
  ! rows what it needs.
  !
  !      newton          its inner minimizer, paired in turn; where it
  !                      declares the unknowns it eliminates and the rows
  !                      state no tying ones, the minimizer inside the
  !                      complement, whose flags newton sets
  !      elimination     the tying rows to remove; rows without them
  !                      are refused, and the reason is named
  !      gmres           its preconditioner, paired in turn
  !      gauss-seidel    the width of a block of the sweeps: the
  !                      components a point of the rows stores, the
  !                      primary law's and the connected law's (stride),
  !                      or the whole line at one moment where the rows
  !                      couple every point of a moment through the line;
  !                      of a join, the parts' unknowns of one moment
  !                      (moment_width); and the reactions of an integral
  !                      over the region, which no block relaxes
  !
  ! The sweeps and the exchange read one count of the components of a
  ! point: over several images the exchange's block is a point's tuple
  ! (system_solution), and the sweeps relax one block at a time, the
  ! block's owner and colour the exchange's,
  !
  !      unknowns   [ q_1  q'_1 | q_2  q'_2 | ... ]    stride 2
  !      exchange   [  block 1  |  block 2  | ... ]    width 2
  !      sweeps     [  block 1  |  block 2  | ... ]    block_width 2
  !
  ! so that a point whose primary law states fewer components than it
  ! stores is one block of both.
  !===================================================================!

  recursive subroutine paired_with(M_b, rows, facts)

    class(minimizer)       , intent(inout) :: M_b
    type(residual_operator), intent(in)    :: rows
    type(block_facts)      , intent(in)    :: facts

    select type (M_b)
    type is (newton)
       if (declared_alone()) return
       if (allocated(M_b % inner)) call paired_with(M_b % inner, rows, facts)
    type is (elimination)
       if (.not. allocated(rows % tying)) then
          error stop 'operation_minimization: an elimination removes the tying rows of the rows it is paired with, &
               &and these rows state none'
       end if
       M_b % eliminated = rows % tying
       if (allocated(M_b % inner)) call paired_with(M_b % inner, rows, facts)
    type is (gmres)
       if (allocated(M_b % preconditioner)) call paired_with(M_b % preconditioner, rows, facts)
    type is (gauss_seidel)
       M_b % block_width = width_of_a_block(rows, facts)
       ! the reactions of an integral over the region, whose rows read
       ! every point of their moment: out of their blocks
       if (allocated(rows % reaction_rows)) M_b % unrelaxed = rows % reaction_rows
    type is (spanning_tree)
       M_b % block_width = width_of_a_block(rows, facts)
       if (allocated(rows % reaction_rows)) M_b % unrelaxed = rows % reaction_rows
    end select

  contains

    ! whether a newton declares its unknowns on rows without tying ones,
    ! the minimizer inside its complement then paired
    logical function declared_alone()
      declared_alone = .false.
      if (allocated(rows % tying)) return
      select type (M_b)
      type is (newton)
         if (.not. allocated(M_b % eliminating)) return
         if (.not. allocated(M_b % eliminating % unknowns)) return
         select type (inner => M_b % inner)
         type is (elimination)
            if (allocated(inner % inner)) call paired_with(inner % inner, rows, facts)
            declared_alone = .true.
         end select
      end select
    end function declared_alone

  end subroutine paired_with

  !===================================================================!
  ! Returns the width of a block a relaxation takes: the components of
  ! a moment where the rows state moments, else of a point, and of the
  ! whole line where the line is one block
  !===================================================================!

  pure integer function width_of_a_block(rows, facts) result(width)

    type(residual_operator), intent(in) :: rows
    type(block_facts)      , intent(in) :: facts

    if (rows % moment_width() > 0) then
       width = rows % moment_width()
    else
       width = rows % stride()
       if (facts % whole_line) width = rows % stride() * facts % cells
    end if

  end function width_of_a_block

  !===================================================================!
  ! Returns the default minimizer of the rows of a block.
  !
  !      space  tying  continued   the minimizer
  !      no     no                 newton(dense direct), 1e-13
  !      no     yes                newton(elimination(dense direct)), 1e-13
  !      yes    yes                newton(elimination(dense direct,
  !                                       equilibrated)), 1e-13, or
  !                                newton(gmres(gauss-seidel(4), 60,
  !                                       1e-3)), 1e-13, by their cost
  !      yes    no     yes         newton(gmres(gauss-seidel(4), 60,
  !                                       1e-3)), 1e-13
  !      yes    no     no          newton(gmres(gauss-seidel(4), 60,
  !                                       1e-3)), newton's default
  !      a join, with space, no tying  newton(dense direct,
  !                                    equilibrated, block triangular),
  !                                    1e-13 continued, newton's default
  !                                    otherwise
  !
  ! Without space: Newton over a direct solve. Where the rows have tying
  ! rows, the elimination removes them first if the execution of the
  ! solve costs less so (least_solve). Newton converges
  ! quadratically to round-off. The sensitivities read the converged
  ! state, so the tolerance is 1e-13.
  !
  ! With space: Newton over GMRES, restarted every 60 iterations. GMRES
  ! stops at a relative residual of 1e-3, the constant forcing term of
  ! Dembo, Eisenstat and Steihaug. GMRES is preconditioned by four block
  ! Gauss-Seidel sweeps. With two sweeps, GMRES(60) stagnates on the
  ! 32 x 32 box. Four sweeps solve that box in 26 s. A restart of 120
  ! with two sweeps takes 27 s, at twice the storage. A block of the
  ! sweeps is the components of one point. It is the whole line at one
  ! moment where the rows couple the points of a moment through the
  ! line: the conditions at one end of an open line, or a law projected
  ! on the cells of a line. A march continued from the instant before
  ! begins near the solution, so its first residual is not the scale of
  ! the law. Its tolerance is 1e-13, the rounding of the residual.
  !
  ! A join with space and without tying rows: Newton over a direct
  ! solve, the one Newton turns to where an iterative step stalls,
  ! factorised from the jacobian's entries by its block triangular form,
  ! the moments in the order they read each other, which over the
  ! join's parts on several images is the
  ! substructured solve (parted), each image's parts its interior and
  ! the points the cuts share its interface, the domain decomposition by
  ! the Schur complement. The sweeps of a join relax its moments, which
  ! no cut by its parts keeps whole (distributed).
  !
  ! With space and tying rows: the elimination, then a direct solve.
  ! These rows mix positions, rotations and reactions, of different
  ! units. The direct solve scales the rows, then the columns, to a
  ! largest entry of one before the LU factorisation (equilibrated).
  ! Where its iterations cost less than the factors, the GMRES of the
  ! rows without tying ones, on every unknown (least_solve): on the
  ! vortex with the mean of its pressure fixed, elements of degree 2 on
  ! 16 x 16 cells, 5121 unknowns are left after the elimination and the
  ! direct solve takes 906 s, the iterative one 10.8 s. The tolerance is
  ! the same, the choice one of cost alone.
  !
  ! Without rows, the default of the facts alone, not paired.
  !===================================================================!

  subroutine default_minimizer(facts, M_b, rows)

    type(block_facts)            , intent(in)           :: facts
    class(minimizer), allocatable, intent(out)          :: M_b
    type(residual_operator)      , intent(in), optional :: rows

    type(block_facts) :: own
    type(gmres)       :: krylov
    logical           :: joined

    krylov = gmres(gauss_seidel(4), restart=60, tolerance=1.0e-3_dp)
    own    = facts
    joined = .false.
    if (present(rows)) then
       own % tying = allocated(rows % tying)
       joined      = rows % is_join()
    end if
    if (own % with_space) then
       call require_images()
       if (own % tying) then
          M_b = newton(elimination(dense_direct(equilibrated=.true.)), tolerance=1.0e-13_dp)
       else if (joined .and. own % continued) then
          M_b = newton(dense_direct(equilibrated=.true., block_triangular=.true.), tolerance=1.0e-13_dp)
       else if (joined) then
          M_b = newton(dense_direct(equilibrated=.true., block_triangular=.true.))
       else if (own % continued) then
          M_b = newton(krylov, tolerance=1.0e-13_dp)
       else
          M_b = newton(krylov)
       end if
    else if (own % tying) then
       M_b = newton(elimination(dense_direct()), tolerance=1.0e-13_dp)
    else
       M_b = newton(dense_direct(), tolerance=1.0e-13_dp)
    end if
    if (.not. present(rows)) return
    if (own % tying) then
       select case (least_solve(rows, own, krylov))
       case (RETAINED_DIRECT)
          call retain_tying_rows()
       case (ITERATED)
          M_b = newton(krylov, tolerance=1.0e-13_dp)
       end select
    end if
    call paired_with(M_b, rows, own)

  contains

    ! the minimizer inside the elimination in its place
    subroutine retain_tying_rows()
      class(minimizer), allocatable :: inside
      select type (M_b)
      type is (newton)
         select type (complement => M_b % inner)
         type is (elimination)
            allocate(inside, source=complement % inner)
         end select
         if (allocated(inside)) call move_alloc(inside, M_b % inner)
      end select
    end subroutine retain_tying_rows

  end subroutine default_minimizer

  !===================================================================!
  ! Returns the solve of a block's linear system that costs least, its
  ! tying rows retained or eliminated before a direct solve, or the
  ! whole iterated by krylov: the objectives of their execution
  ! Lagrangians compared, the parts of each solve the vertices of its
  ! graph, one after the other, each with the count of its operations,
  !
  !      retained      pivot k of n               m + 2 m^2 , m = n - k
  !      eliminated    tying row i, read r_i,     2 r_i c_i
  !                    read by c_i rows
  !                    pivot k of the n - e left  m + 2 m^2 , m = n - e - k
  !      iterated      pivot k of the block of    m + 2 m^2 , m = w - k
  !                    each of the n / w points
  !                    direction j of a cycle     4 n j
  !                    the applies, one vertex    2 z + s (2 z + 2 w n
  !                    of as many iterations as   + 4 n g)
  !                    rows between points
  !
  ! z the entries of the rows, w the unknowns of a point, s the sweeps
  ! and g the reactions moved after each. An apply is one product with
  ! the operator and s sweeps, each a product and the substitution of
  ! every point's block.
  !
  ! The iterations are the points between the two of the block farthest
  ! from each other by its coupling, the global points left out, which
  ! every point reads and whose rows are met after every sweep: a
  ! product takes an unknown to the points that read it, so that a
  ! residual at one point corrects the unknowns of another after as many
  ! products as lie between them. It is an estimate read from the rows alone; measured on
  ! the vortex, two to ten iterations reach the tolerance of 1e-3. Where
  ! they do not suffice, newton solves the step directly.
  !
  ! The iterated solve is a candidate with space, whose points the sweeps
  ! relax, where the rows of every point determine its unknowns
  ! (relaxed_by_points), and not of a join.
  !
  ! The cost is minimized under the law of memory of the execution
  ! Lagrangian, M_r + sum of m_i - M <= 0, every value stored for the
  ! substitutions: M_r the system as the solve reads it, m_i what vertex
  ! i stores, M the memory of an image (util_tally). A solve that does
  ! not meet it is no candidate, whatever its count; where none meets
  ! it, the program stops before the storage is allocated.
  !
  !      bytes          reserved                  a vertex stores
  !      retained       8 n^2, the matrix         8 (2 m + 1), m = n - k
  !      eliminated     8 (n - e)^2, the          tying row i, 12 (2 r_i
  !                     complement                + c_i + 1); pivot k,
  !                                               8 (2 m + 1)
  !      iterated       12 z, the entries         pivot k of the points'
  !                                               blocks, twice 8 (n / w)
  !                                               (2 m + 1); a direction
  !                                               of one cycle, 8 n; the
  !                                               applies, 8 n (1 + 2 g)
  !
  ! The counts of a direct solve are without fill left out, the same on
  ! both sides. The comparison is a function of the numbers of facts
  ! alone, so that each is formed once and then read by them: the blocks
  ! of two chains, the solution's and that of its estimate, alternate
  ! between a few. It decides how the system is solved, not the minimizer
  ! inside an elimination.
  !===================================================================!

  integer function least_solve(rows, facts, krylov) result(least)

    type(residual_operator), intent(in) :: rows
    type(block_facts)      , intent(in) :: facts
    type(gmres)            , intent(in) :: krylov

    ! the comparisons formed, a column of their numbers each, and what
    ! each found
    real(dp), allocatable, save :: compared(:,:)
    integer , allocatable, save :: found(:)

    ! the coupling of the unknowns, and how many each reads and is read by
    type(stored_directed_graph) :: over
    integer , allocatable       :: reads(:), read_by(:)

    ! the operations and the bytes of each vertex of a solve
    real(dp), allocatable :: eliminated(:), applies(:), tied(:)

    real(dp) :: numbers(6), cost(3), bytes(3)
    logical  :: iterable
    integer  :: n, e, g, w, sweeps, i, k, at

    n    = rows % num_unknowns()
    e    = count(rows % tying)
    over = rows % coupling(by_rules=.true.)

    ! the unknowns each reads and is read by, itself aside
    allocate(reads(n), read_by(n), source=0)

    do k = 1, over % num_edges()
       if (over % edge_tail(k) == over % edge_head(k)) cycle
       reads(over % edge_head(k))   = reads(over % edge_head(k)) + 1
       read_by(over % edge_tail(k)) = read_by(over % edge_tail(k)) + 1
    end do

    eliminated = pack(2.0_dp * real(reads, dp) * real(read_by, dp), rows % tying)
    iterable   = facts % with_space .and. .not. rows % is_join()

    ! the width of a point and the reactions
    w = 0
    g = 0
    if (iterable) w = width_of_a_block(rows, facts)
    if (allocated(rows % reaction_rows)) g = size(rows % reaction_rows)

    ! a block of the same numbers as one compared before, the same choice
    numbers = [real(n, dp), real(e, dp), sum(eliminated), real(over % num_edges(), dp), real(w, dp), real(g, dp)]

    if (.not. allocated(found)) allocate(compared(size(numbers), 0), found(0))

    do at = 1, size(found)
       if (any(numbers /= compared(:, at))) cycle
       least = found(at)
       return
    end do

    cost  = huge(1.0_dp)
    bytes = huge(1.0_dp)

    ! the entries a tying row's elimination keeps: its own, as they are
    ! and substituted, its diagonal, and those of the rows that read it
    tied = pack(real(entry_bytes, dp) * (2.0_dp * real(reads, dp) + real(read_by, dp) + 1.0_dp), rows % tying)

    ! the direct solves: of every row, and of the rows the elimination
    ! of the tying rows leaves
    call executed(RETAINED_DIRECT, [(pivot(n - i), i = 1, n)], [(factors(n - i), i = 1, n)], &
         &        reserved=word * real(n, dp)**2)
    call executed(ELIMINATED_DIRECT, [eliminated, [(pivot(n - e - i), i = 1, n - e)]], &
         &        [tied, [(factors(n - e - i), i = 1, n - e)]], reserved=word * real(n - e, dp)**2)

    ! the iterated solve, where a sweep by the points relaxes the block
    if (iterable) iterable = relaxed_by_points(over, w, rows % tying, rows % reaction_rows)

    if (iterable) then

       k      = iterations()
       sweeps = 0
       if (allocated(krylov % preconditioner)) sweeps = krylov % preconditioner % max_iterations

       ! the blocks of the points, the directions of each cycle made
       ! orthogonal, and the applies
       applies = [[(real(n / w, dp) * pivot(w - i), i = 1, w)], &
            &     [(4.0_dp * real(n, dp) * real(modulo(i - 1, krylov % restart) + 1, dp), i = 1, k)], &
            &     2.0_dp * real(over % num_edges(), dp) + real(sweeps, dp) * (2.0_dp * real(over % num_edges(), dp) &
            &      + 2.0_dp * real(w, dp) * real(n, dp) + 4.0_dp * real(n, dp) * real(g, dp))]

       ! the blocks of the points and their factors; the directions of
       ! one cycle, which the next cycles overwrite; the residual and
       ! the response of a sweep to each reaction, with its product
       call executed(ITERATED, applies, [[(2.0_dp * real(n / w, dp) * factors(w - i), i = 1, w)], &
            &        [(merge(word * real(n, dp), 0.0_dp, i <= krylov % restart), i = 1, k)], &
            &        word * real(n, dp) * real(1 + 2*g, dp)], reserved=real(entry_bytes, dp) * real(over % num_edges(), dp), &
            &        iterations=[(merge(k, 1, i == size(applies)), i = 1, size(applies))])

    end if

    ! none within the memory of an image
    if (all(cost == huge(1.0_dp))) call require_memory('operation_minimization: the linear system of a block, by the &
         &solve that takes least,', minval(bytes))

    ! the least, the elimination where two cost the same
    least = ELIMINATED_DIRECT

    do i = 1, size(cost)
       if (cost(i) < cost(least)) least = i
    end do

    found    = [found, least]
    compared = reshape([compared, numbers], [size(numbers), size(found)])

  contains

    !-----------------------------------------------------------------!
    ! Returns the operations of a pivot with m rows after it
    !-----------------------------------------------------------------!

    pure real(dp) function pivot(m)

      integer, intent(in) :: m

      pivot = real(m, dp) + 2.0_dp * real(m, dp)**2

    end function pivot

    !-----------------------------------------------------------------!
    ! Returns the bytes of the row and the column of the factors a
    ! pivot writes, m rows after it
    !-----------------------------------------------------------------!

    pure real(dp) function factors(m)

      integer, intent(in) :: m

      factors = word * (2.0_dp * real(m, dp) + 1.0_dp)

    end function factors

    !-----------------------------------------------------------------!
    ! Returns the points between the two farthest from each other, the
    ! farthest from the first point taken as one of them, in the part
    ! of the points where they are farthest
    !-----------------------------------------------------------------!

    integer function iterations()

      type(stored_directed_graph)   :: points
      type(traversal)               :: outward
      class(field)    , allocatable :: image
      integer         , allocatable :: depth(:)
      logical         , allocatable :: reached(:)
      integer         , allocatable :: head(:), tail(:)
      logical         , allocatable :: global(:), between(:)
      integer                       :: first, width

      iterations = 1
      width      = rows % stride()

      ! the coupling between the points, the global ones aside
      head = [(over % edge_head(i), i = 1, over % num_edges())]
      tail = [(over % edge_tail(i), i = 1, over % num_edges())]

      allocate(global(n / width), source=.false.)
      global(rows % global_points()) = .true.

      between = .not. (global((head - 1) / width + 1) .or. global((tail - 1) / width + 1))
      points  = blocked(stored_directed_graph(n, tails=pack(tail, between), heads=pack(head, between)), w)

      ! each part: from its first point to the farthest, and from there
      ! to the farthest again
      allocate(reached(points % num_vertices()), source=.false.)

      do while (.not. all(reached))

         first   = findloc(reached, .false., dim=1)
         outward = traversal(TRAVERSAL_DEPTH, seed=first)

         call outward % apply(points, output=image)
         call image % integer_vector(depth)

         reached = reached .or. depth >= 0
         outward = traversal(TRAVERSAL_DEPTH, seed=maxloc(depth, dim=1))

         call outward % apply(points, output=image)
         call image % integer_vector(depth)

         iterations = max(iterations, maxval(depth))

      end do

    end function iterations

    !-----------------------------------------------------------------!
    ! Sets the least cost of executing the vertices of a solve, each
    ! after the one before it, its operations as often as it iterates,
    ! and the bytes it takes: reserved, the system as it is read, and
    ! what each vertex stores, every one stored until the
    ! substitutions. A solve that takes more than an image may is left
    ! out, at no finite cost.
    !-----------------------------------------------------------------!

    subroutine executed(solve, operations, stored, reserved, iterations)

      integer , intent(in)           :: solve
      real(dp), intent(in)           :: operations(:)
      real(dp), intent(in)           :: stored(:)
      real(dp), intent(in)           :: reserved
      integer , intent(in), optional :: iterations(:)

      type(execution_vertex)     :: vertex(size(operations))
      type(execution_costs)      :: costs
      type(execution_lagrangian) :: execution
      type(execution_optimum)    :: optimum
      integer                    :: v

      bytes(solve) = reserved + sum(stored)

      if (size(operations) == 0) then
         cost(solve) = 0.0_dp
         return
      end if

      ! the vertices, each reading the one before
      do v = 1, size(operations)
         vertex(v) = execution_vertex(merge(EXEC_VERTEX_LEAF, EXEC_VERTEX_INTEGER_POWER, v == 1), v - 1, 0, &
              &                       0, 0, 0, 0, 1.0_dp)
      end do

      ! their operations, their bytes, and the memory of an image
      costs % cost_unit       = 'operation'
      costs % per_vertex_unit = 'operation'
      costs % per_vertex      = operations
      costs % memory_unit     = 'byte'
      costs % stored          = stored
      costs % reserved        = reserved
      costs % capacity        = memory_of_an_image()
      if (present(iterations)) costs % iterations = iterations

      execution = execution_lagrangian(vertex, [size(operations)], costs)
      optimum   = execution % optimum()

      ! no schedule of every value retained within the memory, whether
      ! counted or beyond the size the time expansion is formed at
      if (optimum % status == EXEC_STATUS_INFEASIBLE .or. optimum % status == EXEC_STATUS_UNSUPPORTED) return
      if (optimum % status /= EXEC_STATUS_OPTIMAL) error stop &
           & 'operation_minimization: the execution of a block''s solve has no certified schedule'

      cost(solve) = optimum % objective

    end subroutine executed

  end function least_solve

  !===================================================================!
  ! Returns whether the rows of every point determine its unknowns, the
  ! reactions left out, as a block of a sweep solves them: whether each
  ! row of a point is paired with one of its unknowns that it reads,
  ! no unknown with two rows. Where a point's is not, its block is
  ! singular whatever the numbers: the row of a joint's reaction, that
  ! reads the motion of another point alone.
  !
  !      rows of a point    reads            paired
  !      1                  q1  q2           q2
  !      2                  q1               q1      row 1 moved to q2
  !===================================================================!

  logical function relaxed_by_points(over, width, tying, reaction_rows) result(relaxed)

    type(stored_directed_graph), intent(in)           :: over
    integer                    , intent(in)           :: width
    logical                    , intent(in)           :: tying(:)
    integer                    , intent(in), optional :: reaction_rows(:)

    logical, allocatable :: reads(:,:,:), unrelaxed(:), tried(:)
    integer, allocatable :: row_of(:)
    integer :: k, p, r, head, tail

    allocate(reads(width, width, over % num_vertices() / width), unrelaxed(over % num_vertices()), source=.false.)
    if (present(reaction_rows)) unrelaxed(reaction_rows) = .true.
    do k = 1, over % num_edges()
       head = over % edge_head(k); tail = over % edge_tail(k)
       if ((head - 1) / width /= (tail - 1) / width) cycle
       reads(modulo(head - 1, width) + 1, modulo(tail - 1, width) + 1, (head - 1) / width + 1) = &
            & .not. (unrelaxed(head) .or. unrelaxed(tail))
    end do
    ! a tying row has its own unknown on its diagonal, which the
    ! coupling does not list
    do k = 1, size(tying)
       if (.not. tying(k) .or. unrelaxed(k)) cycle
       r = modulo(k - 1, width) + 1
       reads(r, r, (k - 1) / width + 1) = .true.
    end do
    relaxed = .true.
    allocate(row_of(width), tried(width))
    do p = 1, size(reads, 3)
       row_of = 0
       do r = 1, width
          if (unrelaxed((p - 1) * width + r)) cycle
          tried   = .false.
          relaxed = paired(r)
          if (.not. relaxed) return
       end do
    end do

  contains

    ! whether row r is paired with an unknown, the row paired with it
    ! before moved to another of its own
    recursive logical function paired(r) result(found)
      integer, intent(in) :: r
      integer :: c
      found = .false.
      do c = 1, width
         if (.not. reads(r, c, p) .or. tried(c)) cycle
         tried(c) = .true.
         found = row_of(c) == 0
         if (.not. found) found = paired(row_of(c))
         if (.not. found) cycle
         row_of(c) = r
         return
      end do
    end function paired

  end function relaxed_by_points

  !===================================================================!
  ! Solves a system by its minimizer M_b, from q, on the part of the
  ! rows' exchange (rows_exchange) with the owners of their unknowns:
  ! where they are several, each image solves its part of the rows, the
  ! partitioner's cut of the coupling of the rows' points, and the
  ! parts' owned entries are assembled whole; elsewhere, or without
  ! owners, the part is the whole. M_b, in its form over the part
  ! (parted), is paired with the part's rows, which it solves, from the
  ! facts of the block, and stated on them with their design as the
  ! stored input, its distribution the part. The state and the design,
  ! fields on the points, reach the part along the relation the cut
  ! wrote, and the state returns along it, the design of a join's part
  ! its parts' slices (part_design). inputs present, the rows' inputs
  ! at the solution, from which their jacobian there is formed.
  !
  !      q (whole) --restriction--> local --solve--> local --assembled--> q
  !      design    --restricted---> the part's design
  !
  ! preceding present, the solver of the system before, which this
  ! solver replaces on return: a chord Newton of M_b's kind, across
  ! blocks (operation_newton, chord_across_blocks), that solved
  ! as many unknowns whole, one step of a march before, solves this
  ! system from the factors of the jacobian it last formed, and forms
  ! another where a step against them does not halve the residual
  ! (operation_newton); otherwise M_b over the part, as above. The
  ! jacobian of a block changes by one step of the march from the
  ! block before, and its factors contract the rows of the next block
  ! as the chord method's contract the iterates of one block. Rows of
  ! another pattern or family of as many unknowns are solved against
  ! the factors too, and the halving re-forms the jacobian at their
  ! first step that does not contract.
  !===================================================================!

  subroutine system_solution(M_b, rows, facts, design, q, converged, owners, inputs, preceding, residual)

    class(minimizer)               , intent(in)            :: M_b
    type(residual_operator)        , intent(in)            :: rows
    type(block_facts)              , intent(in)            :: facts
    type(stored_field)             , intent(in)            :: design
    real(dp)                       , intent(inout)         :: q(:)
    logical                        , intent(out)           :: converged
    integer                        , intent(in) , optional :: owners(:)
    type(stored_field), allocatable, intent(out), optional :: inputs(:)
    class(minimizer), allocatable, intent(inout), optional :: preceding
    real(dp)                       , intent(out), optional :: residual

    class(minimizer), allocatable :: solver
    type(solve_result)            :: outcome
    type(exchange)                :: part
    type(residual_operator)       :: sub
    real(dp)        , allocatable :: local(:), y(:)
    real(dp)                      :: achieved

    part = rows_exchange(M_b, rows, owners)
    if (reuses(part)) then
       call move_alloc(preceding, solver)
       if (allocated(solver % observer)) deallocate(solver % observer)
       if (allocated(M_b % observer)) allocate(solver % observer, source=M_b % observer)
       select type (solver)
       type is (newton)
          solver % jacobian_reused = .true.
       end select
    else
       allocate(solver, source=parted(M_b, part, rows))
    end if
    ! the rows themselves where the part is the whole, not a copy
    if (part % identity) then
       call stated_on(rows)
    else
       sub = rows % part_of(part)
       call stated_on(sub)
    end if
    local = part % restriction(q)
    call solver % solve(spread(0.0_dp, 1, size(local)), local, achieved)
    q = part % assembled(local)
    outcome   = solver % result()
    converged = outcome % converged()
    if (present(residual)) residual = achieved
    if (present(inputs) .and. converged) call rows_evaluated(rows, design, q, y, inputs)
    if (present(preceding)) call move_alloc(solver, preceding)

  contains

    ! whether the solver of the system before solves this one: a chord
    ! Newton of M_b's kind across blocks, of as many unknowns, the part
    ! the whole
    logical function reuses(whole)
      type(exchange), intent(in) :: whole
      reuses = .false.
      if (.not. present(preceding)) return
      if (.not. allocated(preceding)) return
      if (.not. whole % identity .or. .not. same_type_as(preceding, M_b)) return
      if (preceding % num_unknowns /= rows % num_unknowns()) return
      select type (preceding)
      type is (newton)
         reuses = preceding % chord .and. preceding % chord_across_blocks
      end select
    end function reuses

    ! the solver paired with the part's rows and stated on them, the
    ! part its distribution
    subroutine stated_on(part_rows)
      type(residual_operator), intent(in) :: part_rows
      call paired_with(solver, part_rows, facts)
      solver % distribution = part
      call stated(solver, part_rows, part_rows % part_design(part, design))
    end subroutine stated_on

  end subroutine system_solution

  !===================================================================!
  ! Returns the rows at q, y, and their inputs there, from which their
  ! jacobian at q is formed
  !===================================================================!

  subroutine rows_evaluated(rows, design, q, y, inputs)
    type(residual_operator)        , intent(in)  :: rows
    type(stored_field)             , intent(in)  :: design
    real(dp)                       , intent(in)  :: q(:)
    real(dp), allocatable          , intent(out) :: y(:)
    type(stored_field), allocatable, intent(out) :: inputs(:)
    type(newton)                                 :: solver
    call stated(solver, rows, design)
    call solver % evaluate(q, y, inputs)
  end subroutine rows_evaluated

  !===================================================================!
  ! States a minimizer on rows: their unknowns, their design the stored
  ! input, their coupling the sweeps' colouring; after an elimination a
  ! direct solve has no sweep, and an elimination by products reads its
  ! order from the coupling
  !===================================================================!

  subroutine stated(solver, rows, design)
    class(minimizer)       , intent(inout) :: solver
    type(residual_operator), intent(in)    :: rows
    type(stored_field)     , intent(in)    :: design
    if (allocated(rows % tying) .and. .not. by_products_alone(solver)) then
       call solver % state(rows, rows % unknown_graph(), rows % unknown_domain(), rows % num_unknowns(), &
            & stored_inputs=[design])
    else
       call solver % state(rows, rows % unknown_graph(), rows % unknown_domain(), rows % num_unknowns(), &
            & stored_inputs=[design], coupling=rows % coupling(by_rules=allocated(rows % tying)))
    end if
  end subroutine stated

  !===================================================================!
  ! Ensures the rows' inputs at the block's unknowns, where the block
  ! has none
  !===================================================================!

  subroutine inputs_ensured(this, data, blk)
    class(discrete_minimizer), intent(in)    :: this
    class(minimand)          , intent(in)    :: data
    type(chain_block)        , intent(inout) :: blk
    real(dp), allocatable                    :: y(:)
    associate (u1 => this, u2 => data); end associate
    if (allocated(blk % inputs)) return
    call rows_evaluated(blk % rows, blk % design, blk % q, y, blk % inputs)
  end subroutine inputs_ensured

  !===================================================================!
  ! Returns the factors of a block: the jacobian of its rows at the
  ! solution on the part the block's exchange gives this image,
  ! transposed for the adjoint, stated on the inner minimizer of the
  ! block's newton. The part is the whole where an image forms the rows
  ! whole, and otherwise the rows it owns, formed from the part's
  ! inputs alone. The transpose reads the operator by its columns,
  ! which the terms the neighbours state in the rows of the halo
  ! complete (columns_completed): it is then the pattern reversed, on
  ! any number of images. The minimizer is its form over the part
  ! (parted), paired with the part's rows, its distribution the part.
  ! The jacobian is numbered, so that a direct
  ! minimizer keeps its factorisation for every right side substituted
  ! after. tolerance is the one of the block's newton; the solves are
  ! refined to it. The rows that read every point (summed rows) read
  ! beyond the halo once transposed: cut over the images, their
  ! transpose is not formed by its entries, and system is returned
  ! unallocated.
  !
  ! The form is the step's (operation_newton): where the block's newton
  ! passes its inner minimizer the product J v, no entry of J is formed
  ! here either. The system stated is the rows' tangent at the solution,
  ! or its transpose, each a product over the part, the summed rows'
  ! terms returned to the owners of their columns.
  !
  !                         by the entries              by products
  !      J                  the stencil                 the tangent
  !      J^T                the stencil completed       the tangent
  !                         and reversed                reversed
  !
  !      q (whole)  --restriction-->  local  --rows-->  J, owned rows
  !===================================================================!

  subroutine factorised(this, data, blk, part, transposed, system, tolerance)

    class(discrete_minimizer)    , intent(in)    :: this
    class(minimand)              , intent(in)    :: data
    type(chain_block)            , intent(in)    :: blk
    type(exchange)               , intent(inout) :: part
    logical                      , intent(in)    :: transposed
    class(minimizer), allocatable, intent(out)   :: system
    real(dp)                     , intent(out)   :: tolerance

    class(minimizer)  , allocatable :: M_b, P_b
    type(residual_operator)         :: sub
    type(stencil)                   :: jacobian
    type(linearization)             :: tangent
    type(stored_field), allocatable :: inputs(:)
    integer           , allocatable :: rows(:), columns(:)
    real(dp)          , allocatable :: weights(:), local(:), y(:)
    logical                         :: defined, by_products

    call minimizer_of(blk % rows, data % facts(), M_b, this)
    tolerance   = M_b % tolerance
    by_products = by_products_alone(M_b)
    sub = blk % rows % part_of(part)
    if (transposed .and. allocated(part % summed_row) .and. .not. by_products) then
       if (size(part % summed_row) > 0) return
    end if
    local = part % restriction(blk % q)
    call rows_evaluated(sub, sub % part_design(part, blk % design), local, y, inputs)
    systems_stated = systems_stated + 1
    if (by_products) then
       tangent = jacobian_of(sub)
       call tangent % freeze(inputs, base=y)
       call tangent % versioned(systems_stated)
       if (transposed) call tangent % reverse()
       call inner_paired()
       call system % state(tangent, sub % unknown_graph(), sub % unknown_domain(), size(local), &
            & coupling=sub % coupling(by_rules=allocated(sub % tying)))
       return
    end if
    call sub % explicit_jacobian(sub % unknown_graph(), sub % bind(inputs), 1, rows, columns, weights, defined)
    if (.not. defined) then
       error stop 'operation_minimization: the rows of a block state no explicit jacobian to factorise'
    end if
    if (transposed) call part % columns_completed(rows, columns, weights)
    jacobian = stencil(rows, columns, weights, spread(0.0_dp, 1, size(local)), 'explicit jacobian')
    if (transposed) call jacobian % reverse()
    call jacobian % versioned(systems_stated)
    call inner_paired()
    ! The coupling newton gives its inner minimizer: the rows' own, the
    ! jacobian's pattern after an elimination
    if (allocated(sub % tying)) then
       call system % state(jacobian, jacobian % pattern, sub % unknown_domain(), size(local), &
            & coupling=jacobian % pattern)
    else
       call system % state(jacobian, jacobian % pattern, sub % unknown_domain(), size(local), &
            & coupling=sub % coupling())
    end if

  contains

    ! the inner minimizer of the block's newton, its form over the part,
    ! paired with the part's rows
    subroutine inner_paired()
      allocate(P_b, source=parted(M_b, part, blk % rows))
      call move_alloc(P_b, M_b)
      call paired_with(M_b, sub, data % facts())
      select type (M_b)
      type is (newton)
         ! a complement whose unknowns newton declares reads their rows by
         ! the inverse of their own block, which an adjoint's rows are not:
         ! its inner minimizer solves every unknown
         select type (inner => M_b % inner)
         type is (elimination)
            if (.not. allocated(inner % eliminated)) allocate(system, source=inner % inner)
         end select
         if (.not. allocated(system)) call move_alloc(M_b % inner, system)
      class default
         call move_alloc(M_b, system)
      end select
      system % distribution = part
    end subroutine inner_paired

  end subroutine factorised

  !===================================================================!
  ! Returns whether a minimizer passes its linear systems as products
  ! alone: a newton of the matrix-free form
  !===================================================================!

  logical function by_products_alone(M_b)

    class(minimizer), intent(in) :: M_b

    by_products_alone = .false.
    select type (M_b)
    type is (newton)
       by_products_alone = M_b % matrix_free()
    end select

  end function by_products_alone

  !===================================================================!
  ! Returns the solution x of the system stated, J x = rhs, refined,
  ! x <- x + dx with J dx = rhs - J x by the system's own solve, until
  ! the imbalance is below the tolerance relative to the first, as
  ! newton drives a linear system: a direct system meets it at the
  ! first solve, an iterative one (GMRES to a relative residual of its
  ! own) in a few. A refinement that does not decrease the imbalance is
  ! at its rounding, and ends it. The system is stated on the block's
  ! part: it solves the part's entries of rhs, the restriction, and x
  ! is assembled whole from the parts' owned entries, both the identity
  ! where the part is the whole.
  !
  !      x = 0,  r = rhs - J x
  !      J dx = r,  x <- x + dx,  r = rhs - J x    until |r| <= tol |r_0|
  !                                                or |r| stops falling
  !===================================================================!

  subroutine substituted(system, part, rhs, tolerance, x, solves)

    class(minimizer)     , intent(inout)         :: system
    type(exchange)       , intent(in)            :: part
    real(dp)             , intent(in)            :: rhs(:), tolerance
    real(dp), allocatable, intent(out)           :: x(:)
    integer              , intent(out), optional :: solves

    type(solve_result)    :: outcome
    real(dp), allocatable :: b(:), r(:), dx(:), local(:)
    real(dp)              :: achieved, initial, imbalance, previous
    integer               :: it

    b = part % restriction(rhs)
    allocate(local(size(b)), dx(size(b)), source=0.0_dp)
    call system % imbalance(b, local, r)
    initial   = system % norm(r)
    imbalance = initial
    do it = 1, system % max_iterations
       if (imbalance <= tolerance * initial) exit
       dx = 0.0_dp
       call system % solve(r, dx, achieved)
       outcome = system % result()
       if (outcome % failed()) then
          error stop 'operation_minimization: a block''s linear system was not solved: ' // outcome % description()
       end if
       local = local + dx
       previous = imbalance
       call system % imbalance(b, local, r)
       imbalance = system % norm(r)
       if (imbalance >= previous) exit
    end do
    if (present(solves)) solves = it - 1
    x = part % assembled(local)

  end subroutine substituted

  !===================================================================!
  ! Returns whether the solver of the block, preceding, shares the
  ! chord's factors for the expansions along the design: a chord
  ! newton across blocks with chord_tangents, the part the whole
  !===================================================================!

  logical function chord_factors_shared(preceding, part)

    class(minimizer), allocatable, intent(in) :: preceding
    type(exchange)               , intent(in) :: part

    chord_factors_shared = .false.
    if (.not. allocated(preceding) .or. .not. part % identity) return
    select type (preceding)
    type is (newton)
       chord_factors_shared = preceding % chord .and. preceding % chord_across_blocks .and. preceding % chord_tangents .and. &
            & allocated(preceding % inner)
    end select

  end function chord_factors_shared

  !===================================================================!
  ! Returns the solution x of the system stated, J x = rhs, refined
  ! against the factors of the chord's jacobian J_c that the block's
  ! newton has formed, x <- x + dx with J_c dx = rhs - J x, J x the exact
  ! jacobian's product, until the imbalance is below the tolerance
  ! relative to the first, met, or stops falling short of it, not met:
  ! the exact solution to the tolerance, as substituted's, with no
  ! factors of J formed. The refinement contracts as the chord's steps
  ! contract the block.
  !
  !      x = 0,  r = rhs - J x
  !      J_c dx = r,  x <- x + dx,  r = rhs - J x  until |r| <= tol |r_0|
  !                                                or |r| stops falling
  !===================================================================!

  subroutine chord_substituted(system, chord, part, rhs, tolerance, x, solves, met)

    class(minimizer)             , intent(inout) :: system
    class(minimizer), allocatable, intent(inout) :: chord
    type(exchange)               , intent(in)    :: part
    real(dp)                     , intent(in)    :: rhs(:), tolerance
    real(dp), allocatable        , intent(out)   :: x(:)
    integer                      , intent(out)   :: solves
    logical                      , intent(out)   :: met

    type(solve_result)    :: outcome
    real(dp), allocatable :: b(:), r(:), dx(:), local(:)
    real(dp)              :: achieved, initial, imbalance, previous
    integer               :: it

    b = part % restriction(rhs)
    allocate(local(size(b)), dx(size(b)), source=0.0_dp)
    call system % imbalance(b, local, r)
    initial   = system % norm(r)
    imbalance = initial
    select type (chord)
    type is (newton)
       do it = 1, system % max_iterations
          if (imbalance <= tolerance * initial) exit
          dx = 0.0_dp
          call chord % inner % solve(r, dx, achieved)
          outcome = chord % inner % result()
          if (outcome % failed()) then
             error stop 'operation_minimization: an expansion was not solved against the chord''s factors: ' // &
                  & outcome % description()
          end if
          local = local + dx
          previous = imbalance
          call system % imbalance(b, local, r)
          imbalance = system % norm(r)
          if (imbalance >= previous) exit
       end do
    class default
       error stop 'operation_minimization: the chord''s factors are a newton''s'
    end select
    solves = it - 1
    met    = imbalance <= tolerance * initial
    x = part % assembled(local)

  end subroutine chord_substituted

  !===================================================================!
  ! Returns the solution x of J x = rhs, transposed for the adjoint, by
  ! the minimizer of the block on its rows linearized at the solution,
  ! part by part over the images: the transpose of rows that read every
  ! point, which no part forms alone. The linearized rows are a frozen
  ! matrix that reads no design: their stored input is the design their
  ! own declaration accepts, never the design of the rows they freeze,
  ! whose components per point the matrix does not declare.
  !===================================================================!

  subroutine linearized_solution(this, data, blk, transposed, rhs, x)
    class(discrete_minimizer), intent(in)    :: this
    class(minimand)          , intent(in)    :: data
    type(chain_block)        , intent(inout) :: blk
    logical                  , intent(in)    :: transposed
    real(dp)                 , intent(in)    :: rhs(:)
    real(dp), allocatable    , intent(out)   :: x(:)
    type(residual_operator)                  :: lin
    type(typed_field_domain)                 :: designs
    class(minimizer), allocatable            :: M_b
    logical                                  :: met
    integer                                  :: level
    call this % inputs_ensured(data, blk)
    lin = blk % rows % linearize(blk % rows % unknown_graph(), blk % rows % bind(blk % inputs), rhs, &
         & transposed=transposed, version_number=blk % rows % version(), &
         & by_products=products_alone(blk % rows, data % facts(), this))
    call minimizer_of(lin, data % facts(), M_b, this)
    allocate(x(size(rhs)), source=0.0_dp)
    designs = lin % design_fields()
    ! the solve prints no line, as a substitution against factors prints
    ! none
    level = verbosity
    call set_verbosity(0)
    call system_solution(M_b, lin, data % facts(), &
         & designs % design(spread(0.0_dp, 1, size(lin % at) * lin % designs)), x, met, owners=data % unknown_owners(blk))
    call set_verbosity(level)
    if (.not. met) error stop 'operation_minimization: a block''s linear system was not solved over its parts'
  end subroutine linearized_solution

  !===================================================================!
  ! Returns the tree of M_h: the march, then the minimizer of the rows
  ! of a block. Each inner minimizer is printed under the one it
  ! serves. The data each minimizer solves are printed in brackets
  ! above it.
  !===================================================================!

  function minimizer_tree(this) result(text)

    class(discrete_minimizer), intent(in)  :: this
    character(len=:)         , allocatable :: text

    class(minimizer), allocatable :: M_b
    character(len=24)             :: count

    text = ''
    if (this % design_stated) then
       write(count, '(i0)') this % design_iterations
       text = '(design) newton on its stationarity, at most ' // trim(count) // ' iterates, each a march at the &
            &design, tolerance '
       write(count, '(es9.2)') this % design_tolerance
       text = text // trim(adjustl(count)) // ' of the first stationarity; the step convex along the laws that bind, &
            &its trials accepted by a filter of J and the violation of the laws'
       text = text // ', a BFGS update, where one, from the identity times '
       text = text // merge('s.y / s.s', 'y.y / s.y', this % bfgs_start == BFGS_START_STEP)
       if (allocated(this % design_multipliers)) then
          write(count, '(i0)') size(this % design_multipliers)
          text = text // '; the multipliers of its ' // trim(count) // ' laws from those stated'
       end if
       if (allocated(this % design_elimination)) then
          text = text // '; ' // this % design_elimination % name() // ' elimination of the coordinates declared'
       end if
       if (allocated(this % design_splits)) then
          write(count, '(i0)') size(this % design_splits)
          text = text // '; the split law of ' // trim(count) // ' slots of units'
       end if
       text = text // new_line('a')
    end if
    write(count, '(i0)') this % blocks
    text = text // '(march) over ' // trim(count) // ' blocks, forward for the state, in reverse for the multipliers'
    if (allocated(this % block)) then
       text = text // minimizer_lines(this % block, 1, 'the rows of block b')
    else
       call default_minimizer(this % facts, M_b)
       text = text // minimizer_lines(M_b, 1, 'the rows of block b, the default minimizer')
    end if

  end function minimizer_tree

  !===================================================================!
  ! Returns the lines of M_b and of its inner minimizers, each line
  ! begun on a new line, indented three spaces a depth
  !===================================================================!

  recursive function minimizer_lines(M_b, depth, data) result(text)

    class(minimizer), intent(in)  :: M_b
    integer         , intent(in)  :: depth
    character(len=*), intent(in)  :: data
    character(len=:), allocatable :: text

    character(len=:), allocatable :: indent, line
    character(len=24)             :: number

    indent = new_line('a') // repeat('   ', depth)
    text   = indent // '[' // data // ']'
    write(number, '(es9.2)') M_b % tolerance
    select type (M_b)
    type is (newton)
       line = '(newton) tolerance ' // trim(adjustl(number))
       if (M_b % chord) line = line // ', the chord method'
       if (allocated(M_b % eliminating)) line = line // ', ' // M_b % eliminating % name() // ' elimination'
       text = text // indent // line
       if (allocated(M_b % inner)) text = text // minimizer_lines(M_b % inner, depth + 1, 'the jacobian of the rows')
    type is (elimination)
       text = text // indent // '(elimination) of the tying rows'
       if (allocated(M_b % inner)) text = text // minimizer_lines(M_b % inner, depth + 1, 'the rows that remain')
    type is (gmres)
       write(number, '(i0)') M_b % restart
       text = text // indent // '(gmres) restarted every ' // trim(number)
       if (allocated(M_b % preconditioner)) then
          text = text // minimizer_lines(M_b % preconditioner, depth + 1, 'the linear system')
       end if
    type is (gauss_seidel)
       write(number, '(i0)') M_b % max_iterations
       text = text // indent // '(gauss-seidel) ' // trim(number) // ' sweeps'
    type is (dense_direct)
       if (M_b % equilibrated) then
          text = text // indent // '(dense direct) rows, then columns, scaled to a largest entry of one'
       else
          text = text // indent // '(dense direct)'
       end if
       if (M_b % block_triangular) text = text // ', the diagonal blocks of its block triangular form factorised'
    class default
       text = text // indent // '(' // M_b % name() // ')'
    end select

  end function minimizer_lines

  !===================================================================!
  ! Requires images: a build of one image under a launcher of several
  ! would run the whole problem once per process, and is refused. The
  ! launcher is read from OMPI_COMM_WORLD_SIZE or PMI_SIZE.
  !===================================================================!

  subroutine require_images()

    character(len=32) :: value
    integer           :: status, ranks

    if (num_images() > 1) return
    ranks = 1
    call get_environment_variable('OMPI_COMM_WORLD_SIZE', value, status=status)
    if (status /= 0) call get_environment_variable('PMI_SIZE', value, status=status)
    if (status == 0) read(value, *, iostat=status) ranks
    if (ranks > 1) then
       error stop 'operation_minimization: this program was built for one image, but the launcher &
            &started several processes; run it on one process, or build it with COARRAY=lib'
    end if

  end subroutine require_images

  !===================================================================!
  ! Returns whether a step is refused, by the step control of an
  ! iteration on a design, the design's own (design_iteration) and the
  ! rounds of a pool's (pool_iteration): a step whose merit falls by
  ! less than a tenth of the fall its model predicted is refused, a
  ! fall predicted below the rounding of the merit, of size scale, not
  ! tested
  !===================================================================!

  pure logical function refusal(fall, predicted, scale)

    real(dp), intent(in) :: fall, predicted, scale

    refusal = fall < 0.1_dp * predicted .and. predicted > 1.0e-12_dp * max(1.0_dp, scale)

  end function refusal

  !===================================================================!
  ! Returns each penalty of the merit, at least twice its multiplier and
  ! its last value, or by the rule PENALTY_AVERAGED the mean of its last
  ! value and twice the multiplier (Powell's), at least twice it: a
  ! penalty that follows a falling multiplier down, and settles where
  ! the multipliers settle
  !
  !      rising     p' = max(p, 2 mu)
  !      averaged   p' = max(2 mu, (p + 2 mu) / 2)
  !===================================================================!

  elemental real(dp) function merit_penalty(penalty, multiplier, rule)

    real(dp), intent(in)           :: penalty, multiplier
    integer , intent(in), optional :: rule

    merit_penalty = max(penalty, 2.0_dp * multiplier)
    if (present(rule)) then
       if (rule == PENALTY_AVERAGED) merit_penalty = max(2.0_dp * multiplier, (penalty + 2.0_dp * multiplier) / 2.0_dp)
    end if

  end function merit_penalty

  !===================================================================!
  ! Returns the step of the design under its laws: the minimizer of
  ! g . d + d . H d / 2 over the steps with c + A d <= 0, and c + A d = 0
  ! where equal, H positive definite, and the multiplier of each law,
  ! an inequality's nonnegative and zero where it is not active, an
  ! equality's of either sign; solvable false where no step meets the
  ! laws. The equalities are active from the start and never leave.
  !
  ! By the dual method of Goldfarb and Idnani: from the minimizer
  ! without inequalities, d = -H^-1 g, the most violated inequality p
  ! joins the active set by raising its multiplier t from zero, the
  ! active ones remaining equalities (the step moves by -t z and their
  ! multipliers by -t r, H z + N r = a_p and N^T z = 0, N the active
  ! normals) until p is met; where an active multiplier vanishes first,
  ! that inequality leaves and p goes on joining.
  !
  !      d = -H^(-1) g, none active
  !      repeat   p = the most violated inequality
  !               raise its multiplier t:  d -> d - t z,  u -> u - t r
  !                 an active multiplier vanishes first   it leaves
  !                 p is met                              p joins
  !      until every inequality is met
  !
  ! The active normals stay independent: a_p depends on them where its
  ! part normal to them, a_p less its projection on their span, is
  ! below 1e-6 of |a_p|, a test of the normals alone, and only the
  ! multipliers then move; and no step exists where p is not
  ! met and no active multiplier vanishes, (1, -r) on p and the active
  ! set then the weights of the inequalities whose normals cancel and
  ! whose constants sum to more than zero. At every move the step and
  ! the multipliers are those of one solve of the active set's
  ! equalities, not the sum of the moves.
  !
  ! Of 2000 random problems: summed, and the dependence at 1e-12, an
  ! inequality nearly dependent raised the multipliers to 1e15 and the
  ! active values away from zero; at 1e-8, two nearly dependent in turn
  ! made five normals active in four dimensions; at 1e-6 every step
  ! meets its conditions to 1.3e-11, and each of the 230 without one
  ! has the weights to 1.4e-5. That test of dependence was a_p . z = z . H
  ! z against 1e-6 of a_p . H^-1 a_p, of H's metric: on a hessian of
  ! condition 2e8, the partition's incidence, an independent normal
  ! fell below it, and the partial steps that follow it cycled for the
  ! 2991 iterations; of 2000 random problems of dimension 2 to 6 and
  ! condition up to 1e9, half with a repeated and a nearly dependent
  ! normal, it refused 94 that are feasible, and the test of the
  ! normals alone none, settling 1654, each as the linear programme
  ! finds. The active inequalities are met by the
  ! solve, to its rounding: on the partition's incidence, a hessian of
  ! condition 9e8 met an active one to 1.2e-12 of terms of 1.7e-12, and
  ! the settled step is tested by the inactive ones alone. Where the
  ! primal active set it replaces
  ! settled, 1738 of them, the step and the multipliers are its own to
  ! every digit; it took dependent normals in, and the rotor's three
  ! scenarios at 2 cm, its eight upper bounds active and three smooth
  ! maxima violated, made its system singular.
  !===================================================================!

  subroutine quadratic_step(hessian, gradient, c, a, step, mu, solvable, equal)

    real(dp)             , intent(in)  :: hessian(:,:), gradient(:), c(:), a(:,:)
    real(dp), allocatable, intent(out) :: step(:), mu(:)
    logical              , intent(out) :: solvable
    logical              , intent(in)  :: equal(:)

    real(dp), allocatable :: u(:), r(:), z(:)
    integer , allocatable :: set(:)
    logical               :: active(size(c))
    real(dp)              :: tolerance, t1, t2, joining, met
    integer               :: j, p, leaving, iteration

    tolerance = 1.0e-12_dp * max(1.0_dp, maxval(abs(c)))
    allocate(mu(size(c)), source=0.0_dp)
    active   = equal
    solvable = .true.
    do iteration = 1, 10 * (size(c) + size(gradient) + 1)
       set = pack([(j, j = 1, size(c))], active)
       call active_solution(set, 0, 0.0_dp, step, u)
       if (all(active)) exit
       p = maxloc(c + matmul(a, step), dim=1, mask=.not. active)
       if (c(p) + dot_product(a(p, :), step) <= tolerance) exit
       ! p joins: its multiplier raised from zero until it is met
       joining = 0.0_dp
       do
          call active_solution(set, p, joining, step, u, z, r)
          met = c(p) + dot_product(a(p, :), step)
          ! the largest rise before an active multiplier vanishes, and the
          ! rise that meets p, none where a_p depends on the active normals
          t1      = huge(1.0_dp)
          leaving = 0
          do j = 1, size(set)
             if (r(j) > 0.0_dp .and. .not. equal(set(j))) then
                if (u(j) / r(j) < t1) then
                   t1      = u(j) / r(j)
                   leaving = j
                end if
             end if
          end do
          t2 = huge(1.0_dp)
          if (norm2(normal_part(set, p)) > 1.0e-6_dp * norm2(a(p, :))) t2 = met / dot_product(a(p, :), z)
          if (leaving == 0 .and. t2 == huge(1.0_dp)) then
             solvable = .false.
             return
          end if
          joining = joining + min(t1, t2)
          if (t2 <= t1) then
             active(p) = .true.
             exit
          end if
          active(set(leaving)) = .false.
          set = pack([(j, j = 1, size(c))], active)
       end do
    end do
    ! the inactive inequalities met to the tolerance they are chosen
    ! against; the active ones are met by the solve, to its rounding,
    ! which on a hessian of large condition exceeds that tolerance
    if (size(c) > 0) then
       if (maxval(c + matmul(a, step), mask=.not. active) > tolerance) then
          error stop 'operation_minimization: the dual method on the inequalities of the design does not settle'
       end if
    end if
    mu(set) = merge(u, max(u, 0.0_dp), equal(set))

  contains

    !-----------------------------------------------------------------!
    ! Returns the part of a_p normal to the active normals, a_p less its
    ! projection on their span, by one solve of
    !
    !      [ I    N ] [ v ]   [ a_p ]
    !      [ N^T  0 ] [ y ] = [ 0   ]
    !-----------------------------------------------------------------!

    function normal_part(set, p) result(v)

      integer, intent(in)   :: set(:), p
      real(dp), allocatable :: v(:)

      real(dp), allocatable :: system(:,:), x(:)
      integer               :: n, i

      n = size(gradient)
      allocate(system(n + size(set), n + size(set)), source=0.0_dp)
      do i = 1, n
         system(i, i) = 1.0_dp
      end do
      system(1:n, n + 1:) = transpose(a(set, :))
      system(n + 1:, 1:n) = a(set, :)
      x = linear_solution(system, [a(p, :), (0.0_dp, i = 1, size(set))])
      v = x(1:n)

    end function normal_part

    !-----------------------------------------------------------------!
    ! Returns the step and the multipliers of the active set with the
    ! multiplier joining of p, by one solve of their equalities; and,
    ! given z and r, the directions they move along as p joins
    !
    !      [ H    N ] [ d ]   [ -g - joining a_p ]
    !      [ N^T  0 ] [ u ] = [ -c_N             ]
    !
    !      [ H    N ] [ z ]   [ a_p ]
    !      [ N^T  0 ] [ r ] = [ 0   ]
    !-----------------------------------------------------------------!

    subroutine active_solution(set, p, joining, step, u, z, r)

      integer              , intent(in)            :: set(:), p
      real(dp)             , intent(in)            :: joining
      real(dp), allocatable, intent(out)           :: step(:), u(:)
      real(dp), allocatable, intent(out), optional :: z(:), r(:)

      real(dp), allocatable :: system(:,:), x(:), right(:)
      integer               :: n, i

      n = size(gradient)
      allocate(system(n + size(set), n + size(set)), source=0.0_dp)
      system(1:n, 1:n)    = hessian
      system(1:n, n + 1:) = transpose(a(set, :))
      system(n + 1:, 1:n) = a(set, :)
      right = -gradient
      if (p > 0) right = right - joining * a(p, :)
      x    = linear_solution(system, [right, -c(set)])
      step = x(1:n)
      u    = x(n + 1:)
      if (present(z)) then
         x = linear_solution(system, [a(p, :), (0.0_dp, i = 1, size(set))])
         z = x(1:n)
         r = x(n + 1:)
      end if

    end subroutine active_solution

  end subroutine quadratic_step

  !===================================================================!
  ! Returns whether h + shift I is positive definite, the symmetric
  ! part of h read: its factor by Cholesky exists
  !===================================================================!

  pure logical function positive_definite(h, shift)

    real(dp), intent(in) :: h(:,:), shift

    real(dp) :: l(size(h, 1), size(h, 1)), s
    integer  :: i, j

    l = 0.0_dp
    positive_definite = .false.
    do j = 1, size(h, 1)
       s = h(j, j) + shift - sum(l(j, 1:j - 1)**2)
       if (.not. s > 0.0_dp) return
       l(j, j) = sqrt(s)
       do i = j + 1, size(h, 1)
          l(i, j) = ((h(i, j) + h(j, i)) / 2.0_dp - sum(l(i, 1:j - 1) * l(j, 1:j - 1))) / l(j, j)
       end do
    end do
    positive_definite = .true.

  end function positive_definite

  !===================================================================!
  ! Updates b by the damped BFGS update of the step s and the change y
  ! of the gradient, Powell's: where s.y < s.b s / 5, y is replaced by
  ! theta y + (1 - theta) b s, theta = 0.8 s.b s / (s.b s - s.y), so
  ! that b stays positive definite. A zero b is first the identity
  ! times s.y / s.s, the curvature along the step, or by the rule
  ! BFGS_START_GRADIENT y.y / s.y, the largest curvature the step reads,
  ! and is left zero where s.y is not positive.
  !
  !      b' = b - (b s)(b s)^T / (s . b s) + r r^T / (s . r),
  !      r  = theta y + (1 - theta) b s
  !===================================================================!

  pure subroutine bfgs_update(b, s, y, start)

    real(dp), intent(inout) :: b(:,:)
    real(dp), intent(in)    :: s(:), y(:)
    integer , intent(in)    :: start

    real(dp) :: bs(size(s)), r(size(s)), sbs, sy, theta
    integer  :: i

    sy = dot_product(s, y)
    if (all(b == 0.0_dp)) then
       if (.not. sy > 0.0_dp) return
       do i = 1, size(s)
          b(i, i) = merge(sy / dot_product(s, s), dot_product(y, y) / sy, start == BFGS_START_STEP)
       end do
    end if
    bs  = matmul(b, s)
    sbs = dot_product(s, bs)
    if (.not. sbs > 0.0_dp) return
    theta = 1.0_dp
    if (sy < 0.2_dp * sbs) theta = 0.8_dp * sbs / (sbs - sy)
    r = theta * y + (1.0_dp - theta) * bs
    b = b - spread(bs, 2, size(s)) * spread(bs, 1, size(s)) / sbs &
         & + spread(r, 2, size(s)) * spread(r, 1, size(s)) / dot_product(s, r)

  end subroutine bfgs_update

  !===================================================================!
  ! Returns h + shift I
  !===================================================================!

  pure function shifted(h, shift) result(s)

    real(dp), intent(in) :: h(:,:), shift
    real(dp)             :: s(size(h, 1), size(h, 2))

    integer :: i

    s = h
    if (shift == 0.0_dp) return
    do i = 1, size(h, 1)
       s(i, i) = s(i, i) + shift
    end do

  end function shifted

  !===================================================================!
  ! Returns the solution x of A x = b by elimination with partial
  ! pivoting. A singular A stops the program.
  !===================================================================!

  function linear_solution(A, b) result(x)

    real(dp), intent(in) :: A(:,:), b(:)
    real(dp)             :: x(size(b))

    real(dp) :: M(size(b), size(b) + 1), row(size(b) + 1)
    integer  :: n, k, i, p

    n = size(b)
    M(:, 1:n)   = A
    M(:, n + 1) = b
    do k = 1, n
       p = k - 1 + maxloc(abs(M(k:n, k)), 1)
       if (M(p, k) == 0.0_dp) error stop 'operation_minimization: the hessian of the free design is singular'
       if (p /= k) then
          row     = M(k, :)
          M(k, :) = M(p, :)
          M(p, :) = row
       end if
       do i = k + 1, n
          M(i, k:) = M(i, k:) - M(i, k) / M(k, k) * M(k, k:)
       end do
    end do
    do k = n, 1, -1
       x(k) = (M(k, n + 1) - dot_product(M(k, k + 1:n), x(k + 1:n))) / M(k, k)
    end do

  end function linear_solution

  !===================================================================!
  ! Returns the schedule of a reverse sweep over nb blocks. taken(m) is
  ! the place of the snapshot the forward sweep stores at the boundary
  ! m, zero where it stores none; action(:, i) is the i-th action of
  ! the reverse sweep, (kind, a, b, place):
  !
  !      ACTION_RESTORE   the snapshot of the boundary a restored from
  !                       the place (place zero the beginning, which
  !                       stores nothing)
  !      ACTION_ADVANCE   the blocks a..b-1 solved again
  !      ACTION_STORE     the snapshot of the boundary a stored at the
  !                       place
  !      ACTION_REVERSE   the blocks a..b reversed
  !
  ! With segment = k: a snapshot at the first block of every segment
  ! of k blocks, each segment restored and reversed whole.
  !
  !      segment 3, nb 7   taken: boundary 4 at place 1, 7 at place 2
  !                        restore 7 from 2, reverse 7..7
  !                        restore 4 from 1, reverse 4..6
  !                        restore 1 from 0, reverse 1..3
  !
  ! With shots = s: the binomial schedule. cost(s, n), the least
  ! number of block solves that reverse n blocks from a stored state
  ! with s free places, one block being reversed by one solve, is
  !
  !      cost(s, 1) = 1,     cost(0, n) = n (n + 1) / 2,
  !      cost(s, n) = min over l of l + cost(s - 1, n - l) + cost(s, l),
  !
  ! l blocks solved to the place of a snapshot, the blocks after it
  ! reversed with one place fewer, the blocks before it with all; the
  ! least l that attains the minimum does not decrease with n and grows
  ! by one at most, so that the table is formed from two candidates per
  ! entry. cost(s, n) = t n - C(s + t + 1, t - 1) + n for the least t
  ! with C(s + 1 + t, t) >= n, Griewank's count. The forward sweep is
  ! the first descent: it solves every block once and stores the
  ! snapshots of that descent. again counts the blocks the reverse
  ! sweep solves.
  !===================================================================!

  subroutine reversal_schedule(nb, segment, shots, taken, action, again, optimum)

    integer             , intent(in)  :: nb, segment, shots
    integer, allocatable, intent(out) :: taken(:), action(:,:)
    integer             , intent(out) :: again
    integer(8)          , intent(out) :: optimum

    integer(8), allocatable :: cost(:,:)
    integer   , allocatable :: split(:,:), grown(:,:)
    integer(8)              :: candidate
    integer                 :: count, s, n, l, sg, nseg, b1, b2, i

    allocate(taken(nb + 1), source=0)
    allocate(action(4, 64), source=0)
    count   = 0
    optimum = 0

    if (segment > 0) then
       nseg = (nb + segment - 1) / segment
       do sg = 2, nseg
          taken((sg - 1) * segment + 1) = sg - 1
       end do
       do sg = nseg, 1, -1
          b1 = (sg - 1) * segment + 1
          b2 = min(nb, sg * segment)
          call emitted(ACTION_RESTORE, b1, 0, sg - 1)
          call emitted(ACTION_REVERSE, b1, b2, 0)
       end do
    else
       allocate(cost(0:shots, nb), split(0:shots, nb))
       split = 0
       do n = 1, nb
          cost(0, n) = int(n, 8) * int(n + 1, 8) / 2
       end do
       do s = 1, shots
          cost(s, 1) = 1
          do n = 2, nb
             cost(s, n) = huge(cost)
             do l = max(1, split(s, n - 1)), min(n - 1, split(s, n - 1) + 1)
                candidate = int(l, 8) + cost(s - 1, n - l) + cost(s, l)
                if (candidate < cost(s, n)) then
                   cost(s, n)  = candidate
                   split(s, n) = l
                end if
             end do
          end do
       end do
       optimum = cost(shots, nb)
       call reversal(1, nb + 1, shots, 0, .true.)
    end if

    grown  = action(:, 1:count)
    call move_alloc(grown, action)
    again = 0
    do i = 1, count
       if (action(1, i) == ACTION_ADVANCE) again = again + action(3, i) - action(2, i)
       if (action(1, i) == ACTION_REVERSE) again = again + action(3, i) - action(2, i) + 1
    end do

  contains

    !-----------------------------------------------------------------!
    ! Appends an action, the capacity doubled when it is exhausted
    !-----------------------------------------------------------------!

    subroutine emitted(kind, a, b, place)

      integer, intent(in) :: kind, a, b, place

      if (count == size(action, 2)) then
         allocate(grown(4, 2 * count), source=0)
         grown(:, 1:count) = action
         call move_alloc(grown, action)
      end if
      count = count + 1
      action(:, count) = [kind, a, b, place]

    end subroutine emitted

    !-----------------------------------------------------------------!
    ! Emits the reversal of the blocks a..b-1 from the state of the
    ! boundary a, stored at place_a, with s free places; in the first
    ! descent the solves and the snapshots are the forward sweep's
    !
    !      a ............ m ............ b
    !      reversed       snapshot m,    reversed first, with s - 1
    !      second, with s at place_m     places
    !-----------------------------------------------------------------!

    recursive subroutine reversal(a, b, s, place_a, first_descent)

      integer, intent(in) :: a, b, s, place_a
      logical, intent(in) :: first_descent

      integer :: n, m, j, place_m

      n = b - a
      if (n == 1) then
         call emitted(ACTION_RESTORE, a, 0, place_a)
         call emitted(ACTION_REVERSE, a, a, 0)
         return
      end if
      if (s == 0) then
         do j = b - 1, a, -1
            call emitted(ACTION_RESTORE, a, 0, place_a)
            if (j > a) call emitted(ACTION_ADVANCE, a, j, 0)
            call emitted(ACTION_REVERSE, j, j, 0)
         end do
         return
      end if
      m       = a + split(s, n)
      place_m = shots - s + 1
      if (first_descent) then
         taken(m) = place_m
      else
         call emitted(ACTION_RESTORE, a, 0, place_a)
         call emitted(ACTION_ADVANCE, a, m, 0)
         call emitted(ACTION_STORE, m, 0, place_m)
      end if
      call reversal(m, b, s - 1, place_m, first_descent)
      call reversal(a, m, s, place_a, .false.)

    end subroutine reversal

  end subroutine reversal_schedule

end module operation_minimization
