!=====================================================================!
! The stationarity of a design. Lagrangians on one design, each on its
! manifold or a join of parts, are marched at the design s, and their
! multipliers of the design give the gradient of J and, by the
! expansion of order one, its hessian, or, of order zero, its BFGS
! update. With the laws on the design, c(s) at most zero or zero, and
! their multipliers mu, the design is a zero of
!
!      F(s, mu) = [ dJ/ds + A^T mu
!                   c_k                  each equality
!                   phi(mu_k, -c_k) ]    each inequality
!
!      phi(a, b) = a + b - sqrt(a^2 + b^2),
!
! phi zero exactly where a and b are at least zero and one of them is
! zero, so that an inequality and its multiplier enter F as one row,
! neither a penalty nor a barrier. The operation states F and its
! jacobian, the KKT matrix
!
!      [ H        A^T     ]
!      [ D_b A    D_a     ]      D_a = 1 - mu / r,  D_b = -(1 + c / r),
!
! r = sqrt(mu^2 + c^2), and at r = 0 the element (1 - 1/sqrt 2) of
! the generalized jacobian on both. Newton finds the zero: its step
! (A + mu M) p = -F, the shift that of a trust region on the design
! rows, and its tolerance a stopping test on |F|, never a row.
!
! Where the motion reads the weights of several units by their sum
! alone, the split law of their slot (operation_split_law) adds its
! rows and multipliers eta to F, Z^T (w - wbar) = 0 and Z eta in the
! design's, Z the null space of the rates of the slot's force in the
! weights at the iterate newton last accepted:
!
!      F(s, mu, eta) = [ dJ/ds + A^T mu + Z eta ;  ... ;  Z^T (s - wbar) ]
!
! A design at which a state is not solved, a block of its march whose
! Newton iteration does not converge, gives F not a number, and the
! trust region refuses the step to it.
!=====================================================================!

module operation_design_stationarity

  use util_precision             , only : dp
  use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
  use graph_fractal              , only : graph
  use view_directed              , only : directed_graph
  use view_directed_stored       , only : stored_directed_graph
  use field_calculus             , only : field
  use field_stored               , only : stored_field
  use token_identity             , only : token
  use operation_action           , only : operation, binding, bound_real_vector
  use operation_minimizer        , only : iterate_observer, solve_result, absolute, by_count
  use operation_minimizer        , only : SOLVE_CONVERGED, SOLVE_EXHAUSTED
  use operation_dense_direct     , only : dense_direct
  use operation_newton           , only : newton, line_search, step_merit, unknown_elimination
  use operation_field            , only : discrete_field, union_shares
  use operation_minimization     , only : discrete_minimizer, bfgs_update, linear_solution
  use operation_split_law        , only : split_rows
  use operation_discrete_minimand, only : discrete_minimand
  use util_verbosity             , only : verbosity

  implicit none

  private
  public :: design_stationarity

  !-------------------------------------------------------------------!
  ! Type that models a member of an iteration on a design: a discrete
  ! Lagrangian on one manifold, an iterate of its own or a part of the
  ! join an iterate is, and the iterate whose march solves it
  !-------------------------------------------------------------------!

  type :: design_member
     class(discrete_minimand), pointer :: one     => null()
     integer                           :: iterate = 0
  end type design_member

  !-------------------------------------------------------------------!
  ! Type that models the marches of every member at one point z of the
  ! design and its multipliers: F there, and what the jacobian there
  ! and the multipliers placed at the end read of them, so that neither
  ! marches again. solved is false where a block of a march did not
  ! converge, F then not a number.
  !-------------------------------------------------------------------!

  type :: design_evaluation
     real(dp)            , allocatable :: at(:)
     logical                           :: solved    = .false.
     real(dp)                          :: objective = 0.0_dp
     real(dp)            , allocatable :: residual(:)
     real(dp)            , allocatable :: gradient(:), hessian(:,:)
     real(dp)            , allocatable :: c(:), a(:,:)
     real(dp)            , allocatable :: own(:,:), shared_a(:,:)
     type(discrete_field), allocatable :: solutions(:)
  end type design_evaluation

  !-------------------------------------------------------------------!
  ! Type that models what the operation changes as newton applies it:
  ! the iterates it marches and their members, two evaluations, the
  ! last and the one at the iterate newton last accepted, and the BFGS
  ! update of the hessian. The operation reaches it by a pointer, being
  ! applied with itself intent(in); a copy of the operation reaches the
  ! same record.
  !-------------------------------------------------------------------!

  type :: design_record
     type(discrete_minimand), allocatable :: iterates(:)
     type(design_member)    , allocatable :: members(:)
     type(design_evaluation)              :: evaluation(2)
     integer                              :: last     = 0
     integer                              :: accepted = 0
     real(dp)               , allocatable :: quasi_hessian(:,:)
     ! the rows of the split laws at the iterate accepted; unallocated,
     ! none is stated
     type(split_rows)       , allocatable :: splits
   contains
     procedure :: rates_at => record_rates_at
  end type design_record

  !-------------------------------------------------------------------!
  ! Type that models the stationarity of a design as an operation on
  ! z = (s, mu), whose zero newton finds (zero). Its unknowns are the
  ! design coordinates, then one multiplier for each law on the design:
  ! a law of its own, or the union of the pieces of one declaration;
  ! then those of the split laws, where stated.
  !
  !      entered(k)  the first member of the k-th iterate
  !      first(i)    the first of the i-th member's inequalities
  !      group(q)    the law the q-th inequality is a piece of
  !      rho(g)      the weight of the g-th law, a union of smooth
  !                  maxima, zero otherwise
  !      equal(g)    whether the g-th law is an equality
  !      pins(j)     the members that pin the j-th coordinate
  !      checkpoint  the blocks between the states stored, and the
  !      snapshots   states stored, each unallocated where minimize
  !                  states none, so that the march is told none
  !-------------------------------------------------------------------!

  type, extends(operation) :: design_stationarity
     type(design_record)     , pointer     :: record => null()
     type(discrete_field)    , allocatable :: estimates(:)
     type(discrete_minimizer), allocatable :: by
     integer                 , allocatable :: checkpoint
     integer                 , allocatable :: snapshots
     integer                               :: num_designs   = 0
     integer                               :: bfgs_start    = 0
     logical                               :: quasi         = .false.
     logical                               :: forward_alone = .false.
     integer                 , allocatable :: entered(:), first(:), group(:), pins(:), pin(:)
     logical                 , allocatable :: of_state(:), equal(:)
     real(dp)                , allocatable :: rho(:)
   contains
     ! The operation
     procedure :: name              => stationarity_name
     procedure :: domain            => stationarity_domain
     procedure :: apply             => stationarity_apply
     procedure :: explicit_jacobian => stationarity_jacobian
     procedure :: defined_at_zero   => stationarity_defined_at_zero

     ! Its zero, by newton
     procedure :: zero

     ! The marches at a point, and what is read of them
     procedure, private :: evaluated
     procedure, private :: evaluation_formed
     procedure, private :: marched
     procedure, private :: objective_of
     procedure, private :: united_inequalities
     procedure, private :: grouped
     procedure, private :: multipliers_placed
  end type design_stationarity

  interface design_stationarity
     module procedure stationarity_of
  end interface design_stationarity

  !-------------------------------------------------------------------!
  ! Type that models the merit of a design for newton's line search: J
  ! and the violation of the laws on the design, each equality's
  ! magnitude and each inequality's excess, at a point the stationarity
  ! was evaluated at, and the fall of J that its gradient foretells
  ! along a step, read of the evaluation formed there
  !-------------------------------------------------------------------!

  type, extends(step_merit) :: design_merit
     type(design_record), pointer     :: record      => null()
     integer                          :: num_designs = 0
     ! the unknowns an evaluation is at: the design and the multipliers
     ! of its laws
     integer                          :: num_marched = 0
     logical            , allocatable :: equal(:)
   contains
     procedure :: measured => merit_measured
     procedure :: foretold => merit_foretold
     procedure :: restated => merit_restated
     procedure :: eased    => merit_eased
     procedure :: by_fall  => merit_by_fall
     procedure :: slot_at  => merit_slot_at
  end type design_merit

  !-------------------------------------------------------------------!
  ! Type that models the rows of a design iteration, printed at each
  ! iterate newton accepts, verbosity 1: J and the laws where there are
  ! laws or the hessian is BFGS's, then the stationarity, the design
  ! and the multipliers
  !-------------------------------------------------------------------!

  type, extends(iterate_observer) :: design_rows
     type(design_record), pointer :: record      => null()
     integer                      :: num_designs = 0
     integer                      :: num_marched = 0
     logical                      :: constrained = .false.
     logical                      :: quasi       = .false.
   contains
     procedure :: observed => rows_observed
  end type design_rows

contains

  !===================================================================!
  ! Creates the stationarity of the design of iterates, each a
  ! Lagrangian on one manifold or a join, marched from the estimates,
  ! one on the manifold of each member, each Lagrangian on one manifold
  ! and each part of a join in turn; each block solved by the discrete
  ! minimizer by, and its states stored every checkpoint blocks or at
  ! snapshots. Invalid input: not one estimate for each member; members
  ! of different design coordinates or designs, or without their
  ! multipliers; none with an objective or a law on the design; a
  ! hessian neither by the expansion of order one along each coordinate
  ! nor BFGS's.
  !===================================================================!

  function stationarity_of(iterates, estimates, checkpoint, snapshots, by) result(this)

    class(discrete_minimand) , intent(in)           :: iterates(:)
    class(discrete_field)    , intent(in)           :: estimates(:)
    integer                  , intent(in), optional :: checkpoint, snapshots
    class(discrete_minimizer), intent(in), optional :: by
    type(design_stationarity)                       :: this

    type(discrete_minimizer) :: defaults
    integer, allocatable     :: pin(:)
    integer                  :: k, p, i, j, n

    ! the schedule of the states, the blocks' minimizer and its rule of
    ! the BFGS start
    if (present(checkpoint)) this % checkpoint = checkpoint
    if (present(snapshots))  this % snapshots  = snapshots
    this % bfgs_start = defaults % bfgs_start
    if (present(by)) then
       allocate(this % by, source=by)
       this % bfgs_start = by % bfgs_start
    end if
    allocate(this % estimates(size(estimates)))
    do i = 1, size(estimates)
       this % estimates(i) = estimates(i)
    end do
    allocate(this % record)
    allocate(this % record % iterates(size(iterates)))
    do k = 1, size(iterates)
       this % record % iterates(k) = iterates(k)
    end do

    ! the members, each iterate on one manifold and each part of a join
    ! in turn, entered(k) the first of the k-th iterate's
    allocate(this % entered(size(iterates) + 1))
    this % entered(1) = 1
    do k = 1, size(iterates)
       this % entered(k + 1) = this % entered(k) + 1
       if (allocated(iterates(k) % parts)) this % entered(k + 1) = this % entered(k) + size(iterates(k) % parts)
    end do
    associate (record => this % record, entered => this % entered)
      allocate(record % members(entered(size(iterates) + 1) - 1))
      do k = 1, size(iterates)
         record % members(entered(k):entered(k + 1) - 1) % iterate = k
         if (.not. allocated(record % iterates(k) % parts)) then
            record % members(entered(k)) % one => record % iterates(k)
            cycle
         end if
         ! each member's pointer assigned alone: a member formed by its
         ! constructor in an array constructor stops the compiler in use
         select type (parts => record % iterates(k) % parts)
         class is (discrete_minimand)
            do p = 1, size(parts)
               record % members(entered(k) + p - 1) % one => parts(p)
            end do
         end select
      end do
    end associate

    associate (members => this % record % members)
      if (size(estimates) /= size(members)) then
         error stop 'operation_design_stationarity: a design is marched from one estimate on the manifold of each &
              &member, each Lagrangian on one manifold and each part of a join in turn'
      end if
      do i = 1, size(members)
         if (.not. associated(members(i) % one)) then
            error stop 'operation_design_stationarity: the parts of a join on a design are discretizations'
         end if
         associate (one => members(i) % one)
           if (.not. one % with_adjoint) then
              error stop 'operation_design_stationarity: Lagrangians on one design have their equations paired &
                   &with their multiplier'
           end if
           if (one % points % expansion % num_designs() /= members(1) % one % points % expansion % num_designs()) then
              error stop 'operation_design_stationarity: Lagrangians on one design have the same design coordinates'
           end if
           if (any(one % points % expansion % values() /= members(1) % one % points % expansion % values())) then
              error stop 'operation_design_stationarity: Lagrangians on one design begin at the same design'
           end if
         end associate
      end do
      if (.not. any([(allocated(members(i) % one % objective) .or. members(i) % one % constrained_design(), &
           & i = 1, size(members))])) then
         error stop 'operation_design_stationarity: Lagrangians on one design have an objective, one at least, or &
              &a law on the design'
      end if

      ! the hessian: the expansion's of order one along each design
      ! coordinate, or, of order zero, the damped BFGS update's of the
      ! Lagrangian's gradient, each functional's by its own reverse sweep
      this % quasi = all([(members(i) % one % points % expansion % order == 0, i = 1, size(members))])
      do i = 1, size(members)
         if (.not. this % quasi .and. (members(i) % one % points % expansion % order < 1 .or. &
              & .not. members(i) % one % points % expansion % along_each_coordinate())) then
            error stop 'operation_design_stationarity: a free design is found by Newton''s iteration, whose &
                 &hessian is the expansion of order one along each design coordinate, or, of order zero, its &
                 &BFGS update'
         end if
      end do
      ! with no objective and the hessian by the expansion, the march goes
      ! forward alone: the law's jacobian A is the expansion's, and the
      ! reverse sweep's source, dJ/dq + mu dc/dq, is zero, for dJ/dq is
      ! and the multipliers mu of the laws are too
      this % forward_alone = .not. this % quasi .and. &
           & .not. any([(allocated(members(i) % one % objective), i = 1, size(members))])
      do i = 1, size(members)
         members(i) % one % forward_alone = this % forward_alone
      end do
      if (this % forward_alone .and. verbosity >= 1) print '(a)', '(design) no objective: each march forward &
           &alone, its reverse sweep of no source'
      n = members(1) % one % points % expansion % num_designs()
      this % num_designs = n

      ! the coordinates a pin of any member fixes, pins(j) the number of
      ! members that pin the coordinate j
      allocate(this % pins(n), source=0)
      do i = 1, size(members)
         pin = members(i) % one % pinned_coordinates()
         this % pins(pin) = this % pins(pin) + 1
      end do
      this % pin = pack([(j, j = 1, n)], this % pins > 0)

      ! the inequalities of every member in turn, first(i) the first of
      ! the i-th member's, and the law of the iteration each is (grouped)
      allocate(this % of_state(0), this % first(size(members) + 1))
      this % first(1) = 1
      do i = 1, size(members)
         this % of_state = [this % of_state, members(i) % one % functional_laws()]
         this % first(i + 1) = size(this % of_state) + 1
      end do
    end associate
    call this % grouped()
    call this % declare_arguments(1)

  end function stationarity_of

  !===================================================================!
  ! Finds the design: newton from the design the members state and the
  ! multipliers stated for it, or else their least-squares estimate
  ! there over the laws violated or nearly binding, the others zero, an
  ! inequality's at least zero, to a zero of F, at most
  ! design_iterations iterates and |F| below design_tolerance times the
  ! larger of one and the stationarity |dJ/ds + A^T mu| at the start.
  ! Its step is shifted on the design rows by the least that makes the
  ! hessian positive definite along the laws that bind, and halved until
  ! a filter of J and the violation of the laws accepts the trial
  ! (design_merit). The split laws the minimizer states add their rows,
  ! no larger than round-off at the zero. The coordinates it declares to an
  ! elimination leave the step with the multipliers of the laws that read
  ! them alone, whose rows state no other coordinate.
  ! Returns the solutions at the design found, each member's with its
  ! multipliers of the design (multipliers_placed); converged false
  ! where the iteration stopped short of its tolerance, which stops the
  ! program where converged is absent. The members are left at the
  ! design returned.
  !===================================================================!

  subroutine zero(this, solutions, converged)

    class(design_stationarity), intent(inout)         :: this
    type(discrete_field)      , intent(out)           :: solutions(:)
    logical                   , intent(out), optional :: converged

    type(discrete_minimizer)    :: defaults
    type(newton)                :: design
    type(line_search)           :: control
    type(dense_direct)          :: direct
    type(design_merit)          :: merit
    type(design_rows)           :: rows
    class(unknown_elimination), allocatable :: eliminating
    type(stored_directed_graph) :: unknowns
    type(solve_result)          :: outcome
    real(dp), allocatable       :: z(:), gram(:,:)
    integer , allocatable       :: seeded(:)
    real(dp)                    :: relative, achieved, tolerance, shift
    integer                     :: most, n, m, nz, j, g, slot
    logical                     :: stated
    logical , allocatable       :: owned(:)
    character(len=900)          :: message

    if (present(converged)) converged = .true.
    most     = defaults % design_iterations
    relative = defaults % design_tolerance
    if (allocated(this % by)) then
       most     = this % by % design_iterations
       relative = this % by % design_tolerance
    end if
    n  = this % num_designs
    m  = size(this % rho)
    nz = n + m
    if (allocated(this % by)) then
       if (allocated(this % by % design_splits)) then
          this % record % splits = split_rows(this % by % design_splits, n)
          do j = 1, size(this % pin)
             if (any(this % record % splits % reads(this % pin(j)))) error stop 'operation_design_stationarity: a split &
                  &law reads weights no pin fixes'
          end do
          nz = nz + this % record % splits % num_rows
       end if
    end if
    if (size(solutions) /= size(this % record % members)) then
       error stop 'operation_design_stationarity: a design forms one solution on the manifold of each member'
    end if

    ! the start: the design the members state, and the multipliers
    ! stated for it, the weights of their functionals in its reverse
    ! sweep
    allocate(z(nz), source=0.0_dp)
    z(1:n) = this % record % members(1) % one % points % expansion % values()
    stated = .false.
    if (allocated(this % by)) then
       if (allocated(this % by % design_multipliers)) then
          if (size(this % by % design_multipliers) /= m) error stop 'operation_design_stationarity: the &
               &multipliers a design starts from are one for each law on the design'
          z(n + 1:n + m) = this % by % design_multipliers
          stated    = .true.
       end if
    end if

    ! F at the start, whose length scales the tolerance; newton's first
    ! evaluation reads the same marches again
    call this % evaluated(z, slot)
    if (.not. this % record % evaluation(slot) % solved) then
       error stop 'operation_design_stationarity: a state is not solved at the design the iteration starts from, &
            &which no step led to'
    end if
    tolerance = relative * max(1.0_dp, norm2(this % record % evaluation(slot) % residual(1:n)))

    ! the multipliers no caller stated: dJ/ds + A^T mu = 0 by least
    ! squares at the start over the laws that bind there, each equality
    ! and each inequality violated or within 1e-3 of the larger of one
    ! and |s| of its boundary along its row, an inequality's at least
    ! zero, so that a law slack at the start but binding at the design
    ! enters the first step, which phi at mu = 0 would leave out; a law
    ! farther from its boundary starts at zero, since its least-squares
    ! multiplier would only fit the gradient; the gram matrix shifted by
    ! 1e-12 of its largest diagonal entry, so that a law on pinned
    ! coordinates alone has the multiplier zero
    if (m > 0 .and. .not. stated) then
       associate (start => this % record % evaluation(slot))
         seeded = pack([(g, g = 1, m)], [(this % equal(g) .or. start % c(g) >= -1.0e-3_dp * &
              & max(1.0_dp, norm2(z(1:n))) * norm2(start % a(g, :)), g = 1, m)])
         if (size(seeded) > 0) then
            gram  = matmul(start % a(seeded, :), transpose(start % a(seeded, :)))
            shift = 1.0e-12_dp * max(maxval([(gram(g, g), g = 1, size(seeded))]), tiny(1.0_dp))
            do g = 1, size(seeded)
               gram(g, g) = gram(g, g) + shift
            end do
            z(n + seeded) = linear_solution(gram, -matmul(start % a(seeded, :), start % gradient))
         end if
       end associate
       where (.not. this % equal) z(n + 1:n + m) = max(z(n + 1:n + m), 0.0_dp)
    end if

    ! newton on the stationarity: a line search whose trials a filter of
    ! J and the violation of the laws accepts, its step convex along the
    ! laws that bind, the metric of the shift the design rows, and the
    ! rows of the multipliers those of the laws
    merit % record      => this % record
    merit % num_designs = n
    merit % num_marched = n + m
    merit % equal       = this % equal
    ! a step whose system is singular is taken again with a larger shift
    direct  % singular_reported = .true.
    control % convex    = .true.
    control % halvings  = 20
    allocate(control % merit, source=merit)
    if (allocated(this % by)) then
       if (allocated(this % by % design_elimination)) allocate(eliminating, source=this % by % design_elimination)
    end if
    if (allocated(eliminating)) then
       if (.not. allocated(eliminating % unknowns)) error stop 'operation_design_stationarity: an elimination on a &
            &design declares the numbers of the coordinates it eliminates'
       if (this % quasi .and. eliminating % solved_at_each_point()) error stop 'operation_design_stationarity: a &
            &nonlinear elimination on a design reads its hessian by the expansion of order one, since the BFGS update &
            &reads the iterates newton accepts'
       if (any(eliminating % unknowns < 1) .or. any(eliminating % unknowns > n)) error stop &
            & 'operation_design_stationarity: an elimination on a design declares coordinates of the design'
       associate (a => this % record % evaluation(slot) % a, declared => eliminating % unknowns)
         owned = [(any(a(g, declared) /= 0.0_dp) .and. &
              &    all(a(g, :) == 0.0_dp .or. [(any(declared == j), j = 1, n)]), g = 1, m)]
       end associate
       eliminating % unknowns = [eliminating % unknowns, pack([(n + g, g = 1, m)], owned)]
       design = newton(direct, control=control, eliminating=eliminating)
    else
       design = newton(direct, control=control)
    end if
    design % max_iterations  = most
    design % limit_kind      = by_count
    design % tolerance       = tolerance
    design % criterion       = absolute
    design % metric_rows     = [(j, j = 1, n)]
    design % metric_columns  = [(j, j = 1, n)]
    design % metric_weights  = spread(1.0_dp, 1, n)
    design % multiplier_rows = [(n + g, g = 1, nz - n)]
    rows % record      => this % record
    rows % num_designs = n
    rows % num_marched = n + m
    rows % constrained = m > 0
    rows % quasi       = this % quasi
    allocate(design % observer, source=rows)
    unknowns = stored_directed_graph(nz, tails=[integer ::], heads=[integer ::])
    call design % state(this, unknowns, unknowns % vertex_set(), nz)
    call design % solve(spread(0.0_dp, 1, nz), z, achieved)
    outcome = design % result()
    if (allocated(eliminating) .and. verbosity >= 1) print '(a, i0, 3a, i0, a, i0, a)', &
         & 'operation_design_stationarity: ', outcome % iterations, ' Newton steps on the design, ', eliminating % name(), &
         & ' elimination, ', design % elimination_solves, ' solves of the coordinates eliminated, ', design % whole_steps, &
         & ' steps of every coordinate, their block singular'

    ! the solutions at the design returned, the last evaluation's or the
    ! accepted one's, with the multipliers of the design
    call this % evaluated(z, slot)
    associate (returned => this % record % evaluation(slot))
      do j = 1, size(solutions)
         solutions(j) = returned % solutions(j)
      end do
      call this % multipliers_placed(returned, z(n + 1:n + m), solutions)
    end associate

    ! the stop: the zero of F to the tolerance, or short of it
    if (outcome % reason == SOLVE_CONVERGED) then
       if (verbosity >= 1) print '(a, i0, 2(a, es10.3))', 'operation_design_stationarity: the design iteration &
            &met the conditions of Karush, Kuhn and Tucker at its iterate ', outcome % iterations + 1, &
            & ': |F| is ', achieved, ' against the tolerance ', tolerance
    else
       if (outcome % reason == SOLVE_EXHAUSTED) then
          write(message, '(a, i0, 2(a, es10.3))') 'operation_design_stationarity: the design iteration ended at &
               &its most iterates, ', most, ', short of its tolerance: |F| is ', achieved, ' against the &
               &tolerance ', tolerance
       else
          write(message, '(a, i0, 2(a, es10.3))') 'operation_design_stationarity: the design iteration stopped &
               &at its iterate ', outcome % iterations + 1, ', every step from it refused, short of its &
               &tolerance: |F| is ', achieved, ' against the tolerance ', tolerance
       end if
       message = trim(message) // '. The design returned is the last it accepted. Its multipliers are those of &
            &that iterate, not the rates of J, which they are at a stationary point alone'
       if (.not. present(converged)) error stop trim(message)
       converged = .false.
       if (verbosity >= 1) print '(a)', trim(message)
    end if
    deallocate(this % record)

  end subroutine zero

  !===================================================================!
  ! Returns the name of the operation
  !===================================================================!

  pure function stationarity_name(this) result(name)

    class(design_stationarity), intent(in) :: this
    character(len=:), allocatable          :: name

    associate (u1 => this); end associate
    name = 'design stationarity'

  end function stationarity_name

  !===================================================================!
  ! Returns the domain of F: one entry for each unknown, the vertices
  ! of the graph of the unknowns
  !===================================================================!

  subroutine stationarity_domain(this, input_graph, domain, num_entries)

    class(design_stationarity), intent(in)  :: this
    class(directed_graph)     , intent(in)  :: input_graph
    type(graph)               , intent(out) :: domain
    integer                   , intent(out) :: num_entries

    associate (u1 => this); end associate
    domain      = input_graph % vertex_set()
    num_entries = input_graph % num_vertices()

  end subroutine stationarity_domain

  !===================================================================!
  ! Applies F at the design and multipliers bound to its argument: the
  ! marches there, or those of the last evaluation or the accepted one
  ! where it is the same point
  !===================================================================!

  subroutine stationarity_apply(this, input_graph, inputs, output)

    class(design_stationarity), intent(in)           :: this
    class(directed_graph)     , intent(in)           :: input_graph
    type(binding)             , intent(in), optional :: inputs(:)
    class(field), allocatable , intent(inout)        :: output

    type(stored_field)    :: residual
    real(dp), allocatable :: z(:), f(:)
    integer               :: slot, n

    if (.not. present(inputs)) error stop 'operation_design_stationarity: the stationarity of a design is &
         &applied at a design and its multipliers'
    call bound_real_vector(inputs, this % argument(1), z)
    call this % evaluated(z, slot)
    residual = stored_field('design stationarity', input_graph % vertex_set(), input_graph % num_vertices())
    f = this % record % evaluation(slot) % residual
    if (allocated(this % record % splits)) then
       n = this % num_designs
       f = [f, spread(0.0_dp, 1, size(z) - size(f))]
       associate (excess => this % record % splits % excess(z(1:n), z(size(z) - this % record % splits % num_rows + 1:)))
         f(1:n) = f(1:n) + excess(1:n)
         f(size(z) - size(excess) + n + 1:) = excess(n + 1:)
       end associate
    end if
    call residual % set_real_vector(f)
    if (allocated(output)) deallocate(output)
    allocate(output, source=residual)

  end subroutine stationarity_apply

  !===================================================================!
  ! Returns the jacobian of F at the design and multipliers bound to
  ! its argument, the KKT matrix, as triples. The point is the iterate
  ! newton has accepted: under BFGS, the hessian is updated there by
  ! the step from the iterate accepted before it and the change of the
  ! Lagrangian's gradient, both at the multipliers of the new iterate.
  ! Before the first update, the hessian is J's own curvature along its
  ! gradient, the step to a tenth of the design's length.
  !===================================================================!

  subroutine stationarity_jacobian(this, input_graph, inputs, which, rows, columns, weights, jacobian_defined)

    class(design_stationarity), intent(in)  :: this
    class(directed_graph)     , intent(in)  :: input_graph
    type(binding)             , intent(in)  :: inputs(:)
    integer                   , intent(in)  :: which
    integer , allocatable     , intent(out) :: rows(:), columns(:)
    real(dp), allocatable     , intent(out) :: weights(:)
    logical                   , intent(out) :: jacobian_defined

    real(dp), allocatable :: z(:), h(:,:), mu(:), change(:)
    real(dp)              :: r, along_multiplier, along_law, reach
    integer               :: slot, before, n, m, i, j, g

    associate (u1 => input_graph, u2 => which); end associate
    call bound_real_vector(inputs, this % argument(1), z)
    call this % evaluated(z, slot)
    n  = this % num_designs
    m  = size(this % rho)
    mu = z(n + 1:n + m)
    before = this % record % accepted
    this % record % accepted = slot

    associate (record => this % record, at => this % record % evaluation(slot))
      if (.not. at % solved) error stop 'operation_design_stationarity: the jacobian is formed at a design whose &
           &state is solved'

      ! the hessian: the expansion's, or the BFGS update's along the step
      ! from the iterate accepted before
      if (this % quasi) then
         if (.not. allocated(record % quasi_hessian)) allocate(record % quasi_hessian(n, n), source=0.0_dp)
         if (before > 0 .and. before /= slot) then
            associate (earlier => record % evaluation(before))
              change = at % gradient + matmul(transpose(at % a), mu) - earlier % gradient &
                   & - matmul(transpose(earlier % a), mu)
              call bfgs_update(record % quasi_hessian, at % at(1:n) - earlier % at(1:n), change, this % bfgs_start)
            end associate
         end if
         h = record % quasi_hessian
         if (all(h == 0.0_dp)) then
            reach = norm2(at % gradient) / (0.1_dp * max(1.0_dp, maxval(abs(at % at(1:n)))))
            if (.not. reach > 0.0_dp) reach = abs(at % objective) / max(1.0_dp, maxval(abs(at % at(1:n))))**2
            if (.not. reach > 0.0_dp) reach = 1.0_dp
            do j = 1, n
               h(j, j) = reach
            end do
         end if
         h(this % pin, :) = 0.0_dp
         h(:, this % pin) = 0.0_dp
         do j = 1, size(this % pin)
            h(this % pin(j), this % pin(j)) = 1.0_dp
         end do
      else
         h = at % hessian
      end if

      ! the design rows: the hessian, then A^T in the columns of the
      ! multipliers
      rows    = [((i, i = 1, n), j = 1, n)]
      columns = [((j, i = 1, n), j = 1, n)]
      weights = reshape(h, [n * n])
      do g = 1, m
         rows    = [rows, (j, j = 1, n)]
         columns = [columns, spread(n + g, 1, n)]
         weights = [weights, at % a(g, :)]
      end do

      ! the rows of the laws: an equality's gradient; an inequality's
      ! derivatives of phi(mu_k, -c_k), along its multiplier and along
      ! its law
      do g = 1, m
         if (this % equal(g)) then
            rows    = [rows, spread(n + g, 1, n)]
            columns = [columns, (j, j = 1, n)]
            weights = [weights, at % a(g, :)]
            cycle
         end if
         r = hypot(mu(g), at % c(g))
         if (r > 0.0_dp) then
            along_multiplier = 1.0_dp - mu(g) / r
            along_law        = 1.0_dp + at % c(g) / r
         else
            along_multiplier = 1.0_dp - 1.0_dp / sqrt(2.0_dp)
            along_law        = along_multiplier
         end if
         rows    = [rows, spread(n + g, 1, n), n + g]
         columns = [columns, (j, j = 1, n), n + g]
         weights = [weights, -along_law * at % a(g, :), along_multiplier]
      end do

      ! the split laws: Z in the columns of their multipliers, Z^T in
      ! their rows, and the unit where a multiplier has no law
      if (allocated(record % splits)) then
         associate (splits => record % splits)
           do g = 1, splits % num_rows
              if (splits % active(g)) then
                 rows    = [rows, (j, j = 1, n), spread(n + m + g, 1, n)]
                 columns = [columns, spread(n + m + g, 1, n), (j, j = 1, n)]
                 weights = [weights, splits % basis(:, g), splits % basis(:, g)]
              else
                 rows    = [rows, n + m + g]
                 columns = [columns, n + m + g]
                 weights = [weights, 1.0_dp]
              end if
           end do
         end associate
      end if
    end associate
    jacobian_defined = .true.

  end subroutine stationarity_jacobian

  !===================================================================!
  ! Returns false: the stationarity is not evaluated at the zero state,
  ! a march at a design and multipliers no iteration states
  !===================================================================!

  pure logical function stationarity_defined_at_zero(this) result(defined)

    class(design_stationarity), intent(in) :: this

    associate (u1 => this); end associate
    defined = .false.

  end function stationarity_defined_at_zero

  !===================================================================!
  ! Returns the slot of the evaluation at z: the last, or the one at
  ! the iterate accepted, where z is that point; otherwise the marches
  ! at z, formed in the slot that is not the accepted one. The marches
  ! read no multiplier of a split law, so that a point is its design and
  ! the multipliers of its laws.
  !===================================================================!

  subroutine evaluated(this, z, slot)

    class(design_stationarity), intent(in)  :: this
    real(dp)                  , intent(in)  :: z(:)
    integer                   , intent(out) :: slot

    associate (record => this % record, marched_at => z(1:this % num_designs + size(this % rho)))
      if (record % last > 0) then
         if (same_point(record % evaluation(record % last) % at, marched_at)) then
            slot = record % last
            return
         end if
      end if
      if (record % accepted > 0) then
         if (same_point(record % evaluation(record % accepted) % at, marched_at)) then
            slot = record % accepted
            record % last = slot
            return
         end if
      end if
      slot = merge(2, 1, record % accepted == 1)
      call this % evaluation_formed(marched_at, record % evaluation(slot))
      record % last = slot
    end associate

  contains

    logical function same_point(stated, point)

      real(dp), allocatable, intent(in) :: stated(:)
      real(dp)             , intent(in) :: point(:)

      same_point = .false.
      if (.not. allocated(stated)) return
      if (size(stated) /= size(point)) return
      same_point = all(stated == point)

    end function same_point

  end subroutine evaluated

  !===================================================================!
  ! Forms the evaluation at z = (s, mu): every member at the design s,
  ! the weights of its functionals in the reverse sweep the multipliers
  ! mu of their laws, each iterate marched, and of the marches J, the
  ! gradient of J and its hessian by the expansion, the laws united, and
  ! F. A pinned coordinate does not move: its gradient zero, its row and
  ! column of the hessian the unit's, its column of A zero.
  !===================================================================!

  subroutine evaluation_formed(this, z, at)

    class(design_stationarity), intent(in)    :: this
    real(dp)                  , intent(in)    :: z(:)
    type(design_evaluation)   , intent(inout) :: at

    real(dp), allocatable :: kappa(:,:,:), functional_kappa(:,:,:), ck(:), ak(:,:), cq(:), aq(:,:)
    real(dp), allocatable :: weight(:), mu(:), violation(:)
    integer               :: n, m, k, i, p, j, g
    logical               :: solved

    n  = this % num_designs
    m  = size(this % rho)
    mu = z(n + 1:)
    at % at        = z
    at % solved    = .true.
    at % objective = 0.0_dp
    if (allocated(at % gradient)) deallocate(at % gradient)
    if (allocated(at % hessian))  deallocate(at % hessian)
    if (allocated(at % own))      deallocate(at % own)
    allocate(at % gradient(n), at % hessian(n, n), at % own(n, size(this % record % members)), source=0.0_dp)
    if (.not. allocated(at % solutions)) allocate(at % solutions(size(this % record % members)))
    weight = merge(mu(this % group), 0.0_dp, this % of_state)
    allocate(cq(0), aq(0, n))
    solved = .true.

    associate (members => this % record % members, entered => this % entered, first => this % first)
      do i = 1, size(members)
         members(i) % one % points % expansion % at = z(1:n)
      end do
      do k = 1, size(this % record % iterates)
         ! the elements of each member at the design, where the points move
         ! with it, and the weights of its functionals
         do i = entered(k), entered(k + 1) - 1
            call members(i) % one % elements_at_design()
            call members(i) % one % points % instants_at_design()
            if (.not. this % quasi .and. any(this % of_state(first(i):first(i + 1) - 1))) &
                 & members(i) % one % functional_weight = weight(first(i):first(i + 1) - 1)
         end do
         call this % marched(k, at % solutions, kappa, functional_kappa, solved)
         if (.not. solved) exit
         do i = entered(k), entered(k + 1) - 1
            p = i - entered(k) + 1
            if (this % quasi) then
               call members(i) % one % design_laws_at(at % solutions(i), ck, ak, -functional_kappa(:, :, p))
            else
               call members(i) % one % design_laws_at(at % solutions(i), ck, ak)
            end if
            cq = [cq, ck]
            aq = reshape([transpose(aq), transpose(ak)], [size(cq), n], order=[2, 1])
            ! each member's gradient of J: the Lagrangian's less the
            ! functionals' times the multipliers the reverse sweep read;
            ! forward alone, zero, and no term of the hessian
            if (this % forward_alone) cycle
            at % own(:, i) = -kappa(:, 0, p)
            if (.not. this % quasi) then
               do j = 1, n
                  at % hessian(:, j) = at % hessian(:, j) &
                       & - kappa(:, members(i) % one % points % expansion % column(j, 1), p)
               end do
            end if
         end do
         at % objective = at % objective + this % objective_of(k, at % solutions)
      end do

      ! a design at which a state is not solved: F not a number
      if (.not. solved) then
         at % solved   = .false.
         at % residual = spread(ieee_value(1.0_dp, ieee_quiet_nan), 1, size(z))
         if (verbosity >= 1) print '(a)', 'design iterate: a state is not solved there, and the step to it is &
              &refused'
         return
      end if

      call this % united_inequalities(cq, aq, at % c, at % a, at % shared_a)
      if (any(this % of_state) .and. .not. (this % quasi .or. this % forward_alone)) then
         do i = 1, size(members)
            at % own(:, i) = at % own(:, i) - matmul(weight(first(i):first(i + 1) - 1), &
                 & at % shared_a(first(i):first(i + 1) - 1, :))
         end do
      end if
    end associate
    at % gradient = sum(at % own, dim=2)
    at % gradient(this % pin) = 0.0_dp
    at % hessian(this % pin, :) = 0.0_dp
    at % hessian(:, this % pin) = 0.0_dp
    do j = 1, size(this % pin)
       at % hessian(this % pin(j), this % pin(j)) = 1.0_dp
    end do
    at % a(:, this % pin) = 0.0_dp
    if (all(this % pins > 0) .and. m > 0) then
       violation = merge(abs(at % c), max(at % c, 0.0_dp), this % equal)
       if (maxval(violation) > 1.0e-12_dp * max(1.0_dp, maxval(abs(at % c)))) then
          error stop 'operation_design_stationarity: every design coordinate is pinned and a law on the design is &
               &not met: no free coordinate can meet it'
       end if
    end if

    ! F: the stationarity in the design, each equality, and each
    ! inequality with its multiplier by phi
    at % residual = [at % gradient + matmul(transpose(at % a), mu), &
         & (merge(at % c(g), mu(g) - at % c(g) - hypot(mu(g), at % c(g)), this % equal(g)), g = 1, m)]

  end subroutine evaluation_formed

  !===================================================================!
  ! Marches the k-th iterate at the design into the solutions of its
  ! members: kappa(:, :, p), the multipliers of the design of its p-th
  ! member, and, by BFGS, functional_kappa(:, m, p), -dc_m/ds of the
  ! m-th functional of an inequality of its p-th member; solved false
  ! where a block of its march did not converge, a join stopping the
  ! program there instead
  !===================================================================!

  subroutine marched(this, k, solutions, kappa, functional_kappa, solved)

    class(design_stationarity), intent(in)            :: this
    integer                   , intent(in)            :: k
    type(discrete_field)      , intent(inout)         :: solutions(:)
    real(dp), allocatable     , intent(out)           :: kappa(:,:,:), functional_kappa(:,:,:)
    logical                   , intent(out)           :: solved

    real(dp), allocatable :: one_kappa(:,:), one_functional(:,:)
    integer               :: e1, e2

    solved = .true.
    e1 = this % entered(k)
    e2 = this % entered(k + 1) - 1
    associate (iterate => this % record % iterates(k))
      if (allocated(iterate % parts)) then
         if (allocated(this % checkpoint) .or. allocated(this % snapshots)) then
            error stop 'operation_design_stationarity: a join is solved without a schedule of checkpoints or &
                 &snapshots'
         end if
         if (this % quasi) then
            call iterate % joined_zero_at_design(this % estimates(e1:e2), solutions(e1:e2), kappa, &
                 & functional_kappa, this % by)
         else
            call iterate % joined_zero_at_design(this % estimates(e1:e2), solutions(e1:e2), kappa, by=this % by)
         end if
         return
      end if
      if (this % quasi) then
         call iterate % zero_at_design(this % estimates(e1), solutions(e1), this % checkpoint, this % snapshots, &
              & one_kappa, one_functional, converged=solved, by=this % by)
         if (.not. solved) return
         allocate(functional_kappa(size(one_functional, 1), size(one_functional, 2), 1))
         functional_kappa(:, :, 1) = one_functional
      else
         call iterate % zero_at_design(this % estimates(e1), solutions(e1), this % checkpoint, this % snapshots, &
              & one_kappa, converged=solved, by=this % by)
         if (.not. solved) return
      end if
    end associate
    ! forward alone, no multipliers of the design
    if (.not. allocated(one_kappa)) return
    allocate(kappa(size(one_kappa, 1), 0:ubound(one_kappa, 2), 1))
    kappa(:, :, 1) = one_kappa

  end subroutine marched

  !===================================================================!
  ! Returns the objective of the k-th iterate at the solutions: of one
  ! on one manifold, its objective's value, zero without one; of a
  ! join, the sum of its parts' (joined_objective)
  !===================================================================!

  real(dp) function objective_of(this, k, solutions)

    class(design_stationarity), intent(in) :: this
    integer                   , intent(in) :: k
    type(discrete_field)      , intent(in) :: solutions(:)

    type(discrete_field) :: functional

    associate (iterate => this % record % iterates(k))
      if (allocated(iterate % parts)) then
         objective_of = iterate % joined_objective(solutions(this % entered(k):this % entered(k + 1) - 1))
         return
      end if
      objective_of = 0.0_dp
      if (.not. allocated(iterate % objective)) return
      functional   = iterate % objective % at(solutions(this % entered(k)))
      objective_of = functional % value(1, 1)
    end associate

  end function objective_of

  !===================================================================!
  ! Returns the laws of the iteration from the members' own, cq and aq:
  ! each its own, or the union of the pieces of one, the sum of
  ! integrals or the smooth maximum of the weight rho(g), c_g = U(c_q)
  ! and A_g the sum of shared_a over the pieces, shared_a(q, :) =
  ! pi_q A_q, the share of each piece in the union's gradient. By BFGS a
  ! piece's gradient is its own reverse sweep's, in which the shares
  ! are applied, and shared_a is it.
  !===================================================================!

  subroutine united_inequalities(this, cq, aq, c, a, shared_a)

    class(design_stationarity), intent(in)  :: this
    real(dp)                  , intent(in)  :: cq(:), aq(:,:)
    real(dp), allocatable     , intent(out) :: c(:), a(:,:), shared_a(:,:)

    real(dp), allocatable :: value(:,:), union(:), share(:,:)
    integer , allocatable :: pieces(:)
    integer               :: g, q

    allocate(c(size(this % rho)), a(size(this % rho), size(aq, 2)))
    shared_a = aq
    do g = 1, size(this % rho)
       pieces = pack([(q, q = 1, size(cq))], this % group == g)
       if (.not. this % rho(g) > 0.0_dp .and. size(pieces) == 1) then
          c(g)    = cq(pieces(1))
          a(g, :) = aq(pieces(1), :)
          cycle
       end if
       allocate(value(size(pieces), 1))
       value(:, 1) = cq(pieces)
       call union_shares(this % rho(g), value, union, share)
       deallocate(value)
       c(g) = union(1)
       if (.not. this % quasi) then
          do q = 1, size(pieces)
             shared_a(pieces(q), :) = share(q, 1) * aq(pieces(q), :)
          end do
       end if
       a(g, :) = sum(shared_a(pieces, :), dim=1)
    end do

  end subroutine united_inequalities

  !===================================================================!
  ! Groups the members' inequalities into the iteration's laws:
  ! group(q) the law the q-th is, its own or the union of the
  ! functionals of its declaration, rho(g) the weight of the g-th where
  ! it is a union of smooth maxima, zero where it is a union of
  ! integrals or a law of its own, and equal(g) whether it is an
  ! equality. Invalid input: the pieces of one union on different
  ! iterates.
  !===================================================================!

  subroutine grouped(this)

    class(design_stationarity), intent(inout) :: this

    type(token), allocatable :: declared(:)
    integer    , allocatable :: iterate_of(:)
    integer                  :: q, g, e, m, i, j

    allocate(this % group(size(this % of_state)), declared(0), iterate_of(0))
    allocate(this % rho(0), this % equal(0))
    q = 0
    associate (members => this % record % members)
      do i = 1, size(members)
         associate (one => members(i) % one)
           do j = 1, size(one % condition)
              if (.not. one % condition(j) % constrains_design()) cycle
              do e = 1, size(one % condition(j) % equation)
                 q = q + 1
                 associate (piece => one % condition(j) % equation(e))
                   g = 0
                   if (piece % declaration % declared()) then
                      do m = 1, size(declared)
                         if (declared(m) % matches(piece % declaration)) g = m
                      end do
                   end if
                   if (g == 0) then
                      declared   = [declared, piece % declaration]
                      iterate_of = [iterate_of, members(i) % iterate]
                      this % rho   = [this % rho, 0.0_dp]
                      this % equal = [this % equal, .not. one % condition(j) % inequality]
                      g = size(declared)
                      if (piece % declaration % declared()) this % rho(g) = piece % weight
                   else if (iterate_of(g) /= members(i) % iterate) then
                      error stop 'operation_design_stationarity: the pieces of a union are on the parts of one join'
                   end if
                   this % group(q) = g
                 end associate
              end do
           end do
         end associate
      end do
    end associate

  end subroutine grouped

  !===================================================================!
  ! Writes each member's multipliers of the design into its solution:
  ! the laws' mu, a piece of a union its union's, and each pin's, the
  ! stationarity of L in its coordinate,
  ! lambda_k = -(dJ/dnu_k + (A^T mu)_k). lambda_k is the sum's where
  ! one member pins nu_k, and each member's own share where several do,
  ! a piece's share of A^T mu its own.
  !===================================================================!

  subroutine multipliers_placed(this, at, mu, solutions)

    class(design_stationarity), intent(in)    :: this
    type(design_evaluation)   , intent(in)    :: at
    real(dp)                  , intent(in)    :: mu(:)
    type(discrete_field)      , intent(inout) :: solutions(:)

    real(dp), allocatable :: mu_q(:), own(:,:), lambda(:)
    integer               :: i

    mu_q = mu(this % group)
    own  = at % own
    associate (members => this % record % members, first => this % first)
      do i = 1, size(members)
         own(:, i) = own(:, i) + matmul(mu_q(first(i):first(i + 1) - 1), at % shared_a(first(i):first(i + 1) - 1, :))
      end do
      do i = 1, size(members)
         lambda = -merge(sum(own, dim=2), own(:, i), this % pins == 1)
         call members(i) % one % place_design_multipliers(mu_q(first(i):first(i + 1) - 1), lambda, solutions(i))
      end do
    end associate

  end subroutine multipliers_placed

  !===================================================================!
  ! Prints the rows of the iterate newton accepted, x = (s, mu), at
  ! verbosity 1, from the evaluation there; the iterates are counted
  ! from one at the start
  !===================================================================!

  subroutine rows_observed(this, x, iteration)

    class(design_rows), intent(inout) :: this
    real(dp)          , intent(in)    :: x(:)
    integer           , intent(in)    :: iteration

    character(len=120) :: form
    integer            :: slot, n

    if (verbosity < 1) return
    slot = this % record % last
    if (slot == 0) return
    n = this % num_designs
    associate (at => this % record % evaluation(slot))
      if (.not. allocated(at % residual)) return
      if (this % constrained .or. this % quasi) print '(a, i0, a, es24.16, a, *(es24.16))', 'design iterate ', &
           & iteration + 1, '  J = ', at % objective, '  c = ', at % c
      if (this % constrained) then
         write(form, '(a, i0, a)') '(a, i0, a, es12.4, a, ', n, 'es24.16, a, *(es24.16))'
         print trim(form), 'design iteration ', iteration + 1, '  |dJ/ds + A^T mu| = ', norm2(at % residual(1:n)), &
              & '  s = ', x(1:n), '  mu = ', x(n + 1:this % num_marched)
      else
         print '(a, i0, a, es12.4, a, *(es24.16))', 'design iteration ', iteration + 1, '  |dJ/ds| = ', &
              & norm2(at % gradient), '  s = ', x(1:n)
      end if
    end associate

  end subroutine rows_observed

  !===================================================================!
  ! Returns J and the violation of the laws at x, each equality's
  ! magnitude and each inequality's excess, of the evaluation formed
  ! there, and that of the split laws where every direction they read
  ! is zero to round-off: J is flat along those, and their rows alone
  ! tell a step that meets them from one that does not
  !===================================================================!

  subroutine merit_measured(this, x, f, h)

    class(design_merit), intent(in)  :: this
    real(dp)           , intent(in)  :: x(:)
    real(dp)           , intent(out) :: f, h
    integer :: slot

    ! the slot read first: gfortran 14 does not resolve the function
    ! inside the selector of an associate
    slot = this % slot_at(x)
    associate (at => this % record % evaluation(slot))
      f = at % objective
      h = 0.0_dp
      if (allocated(at % c)) then
         if (size(at % c) > 0) h = sum(merge(abs(at % c), max(at % c, 0.0_dp), this % equal))
      end if
      if (allocated(this % record % splits)) then
         if (.not. this % record % splits % relaxed()) h = h + this % record % splits % violation(x(1:this % num_designs))
      end if
    end associate

  end subroutine merit_measured

  !===================================================================!
  ! Returns the fall of J that its gradient at x foretells along the
  ! step p, -dJ/ds . p
  !===================================================================!

  real(dp) function merit_foretold(this, x, p) result(fall)

    class(design_merit), intent(in) :: this
    real(dp)           , intent(in) :: x(:), p(:)
    integer :: slot

    slot = this % slot_at(x)
    associate (at => this % record % evaluation(slot))
      fall = -dot_product(at % gradient, p(1:this % num_designs))
    end associate

  end function merit_foretold

  !===================================================================!
  ! States the split laws again at the iterate x, their rows formed at
  ! the rates of the physics there and their multipliers those of the
  ! rows before; changed is false where no split law is stated. At the
  ! start the units whose force the others' give are removed first,
  ! which moves x and not its motion. After it none is: the split law
  ! itself makes units alike as it is met, and removing one of them then
  ! would leave a split that depends on round-off.
  !===================================================================!

  subroutine merit_restated(this, x, changed, moved)

    class(design_merit), intent(inout) :: this
    real(dp)           , intent(inout) :: x(:)
    logical            , intent(out)   :: changed, moved

    real(dp), allocatable :: rates(:,:)
    integer               :: slot

    moved   = .false.
    changed = allocated(this % record % splits)
    if (.not. changed) return
    slot  = this % slot_at(x)
    rates = this % record % rates_at(slot)
    associate (splits => this % record % splits, at => this % record % evaluation(slot), n => this % num_designs)
      if (.not. allocated(splits % rates)) call splits % reduced(rates, at % c, at % a, this % equal, x(1:n), moved)
      if (moved) then
         if (verbosity >= 1) print '(a, i0, a)', 'split law: ', splits % num_removed(), ' units removed, their force a sum &
              &of the others'''
         return
      end if
      call splits % spanned(rates, x(this % num_marched + 1:))
      if (verbosity >= 1) print '(a, i0, a, i0, a, es10.3)', 'split law: ', splits % num_null(), ' of ', &
           & splits % num_rows, ' directions of the weights leave the force unchanged, |Z^T (w - wbar)| ', &
           & norm2(matmul(x(1:n) - splits % reference, splits % basis))
    end associate

  end subroutine merit_restated

  !===================================================================!
  ! Eases the split laws at the iterate x by one direction at the least,
  ! and returns false where they read none that is not zero to round-off
  !===================================================================!

  logical function merit_eased(this, x) result(eased)

    class(design_merit), intent(inout) :: this
    real(dp)           , intent(inout) :: x(:)

    eased = .false.
    if (.not. allocated(this % record % splits)) return
    eased = this % record % splits % eased(x(this % num_marched + 1:))
    if (eased .and. verbosity >= 1) print '(a, i0, a)', 'split law: eased to ', this % record % splits % num_null(), &
         & ' directions, J not lowered by the step'

  end function merit_eased

  !===================================================================!
  ! Returns whether the split laws read a direction that is not zero to
  ! round-off, so that a step is accepted by the fall of J
  !===================================================================!

  logical function merit_by_fall(this) result(by_fall)

    class(design_merit), intent(in) :: this

    by_fall = .false.
    if (allocated(this % record % splits)) by_fall = this % record % splits % relaxed()

  end function merit_by_fall

  !===================================================================!
  ! Returns the rates of the physics in the design at an evaluation,
  ! those of every member, one below another
  !===================================================================!

  function record_rates_at(this, slot) result(rates)

    class(design_record), intent(in) :: this
    integer             , intent(in) :: slot
    real(dp), allocatable            :: rates(:,:)

    real(dp), allocatable :: one(:,:)
    integer               :: i, n

    n = size(this % evaluation(slot) % gradient)
    allocate(rates(0, n))
    do i = 1, size(this % members)
       one   = this % members(i) % one % design_rates(this % evaluation(slot) % solutions(i))
       rates = reshape([transpose(rates), transpose(one)], [size(rates, 1) + size(one, 1), n], order=[2, 1])
    end do

  end function record_rates_at

  !===================================================================!
  ! Returns the slot of the evaluation formed at x, the last point
  ! newton evaluated or the iterate it accepted
  !===================================================================!

  integer function merit_slot_at(this, x) result(slot)

    class(design_merit), intent(in) :: this
    real(dp)           , intent(in) :: x(:)

    do slot = 1, size(this % record % evaluation)
       associate (at => this % record % evaluation(slot))
         if (.not. allocated(at % at)) cycle
         if (size(at % at) /= this % num_marched) cycle
         if (all(at % at == x(1:this % num_marched))) return
       end associate
    end do
    error stop 'operation_design_stationarity: the merit reads the evaluation formed at a point newton evaluated, &
         &and none was formed at this one'

  end function merit_slot_at

end module operation_design_stationarity
