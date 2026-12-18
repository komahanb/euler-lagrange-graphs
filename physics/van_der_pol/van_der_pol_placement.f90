!=====================================================================!
! THE PLACEMENT OF THE INSTANTS: EVERY MEMBER UNDER EVERY MEASURE
!
! Consider the Van der Pol oscillator of problem (b) of van_der_pol,
! nu = 1, from u = 2, u_t = 0 over [0, 2], now struck by a narrow
! Gaussian pulse of force that no placement is told:
!
!      u_tt - nu (1 - u^2) u_t + u = f(t),
!      f(t) = A exp(-(t - t_p)^2 / (2 s^2)),   A = 20, t_p = 0.6,
!                                               s = 0.02.
!
! The pulse is narrower than a step of the 21 equal instants the image
! begins from (h = 0.1), so that a placement must find it from the
! error it leaves. The objective is J of (b), the energy integrated
! over [0, 2]; then a goal late in the horizon, the same energy weighed
! by a smooth step that rises at t = 1.5 over a width of 0.05,
!
!      J_late = integral over [0, 2] of s(t) (u^2 + u_t^2)/2,
!      s(t) = e^z / (1 + e^z),   z = (t - 1.5) / 0.05,
!
! which the pulse influences only through the motion it leaves behind.
! A window with sharp ends is not taken: an end cuts a step, and the
! disagreement along time reads a functional's density at the nodes
! step by step, which the library gives of no window.
!
! A placement of the instants is one member of four, each of a reach:
! the equidistribution and equal steps decide from a solution over the
! whole horizon; the stability limit and the error controller decide
! each step after it is solved, from the march behind it alone. It
! reads one measure of three: the local error of each step, the error
! of the goal (the disagreement along time), or the error of the
! design, here the gradient dJ/dnu with nu pinned, read by the
! expansion of order one along nu. Every member runs under every
! measure to one tolerance, called directly so that it reports its
! work: the solves of every march of the state and of the enrichment,
! each the stages of its step's family, refused steps included. The
! error of J is against the chain of order three, dirk(3), bdf(3) and
! adams(3), at the count given (8001 by default), whose own error is
! estimated by the count halved.
!
! Two readings come first. The march stepped one step at a time at the
! image's equal steps gives the J of the march at once, to round-off.
! The disagreement along time, the goal's measure, is printed beside
! the error it estimates on the image's instants: there the pulse lies
! between two instants, the enrichment on the same instants misses it
! as the march does, and the estimate is near a twentieth of the error.
! A placement therefore finds the pulse only as its rounds or its steps
! begin to resolve it.
!
! Two findings follow from the rows. Under this chain, dirk(2), bdf(2)
! and adams(2), every family is stable on the whole negative real
! axis, so that the stability limit's bound on h sigma never shortens a
! step: the member takes the equal steps of the tolerance one step at a
! time, and its rows repeat those of the equal steps to within one
! step. A family of a finite interval, Adams-Moulton of order three or
! more, makes the bound act. The local error reads neither goal: its
! rows give the same steps and solves for J and for J_late, and differ
! only in the error of each.
!
! The command line sets the count of instants of the image, the
! tolerance, the count of the reference and the goals (0, both, the
! default; 1, J alone; 2, the late goal alone).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_placement

  use iso_fortran_env       , only : output_unit
  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, exp, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*), instant_placement, equidistribution, fixed_steps, &
       &                             stability_limit, error_controller, error_measure, local_error, goal_error, &
       &                             design_error, REACH_STEP
  use operation_family      , only : dirk, bdf, adams, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, nu_0 = 1.0_dp, u_0 = 2.0_dp, u_t_0 = 0.0_dp
  ! the pulse, its height, its centre and its width, and where the late
  ! goal's step rises, over what width
  real(dp), parameter :: height = 20.0_dp, centre = 0.6_dp, width = 0.02_dp, late = 1.5_dp, rise = 0.05_dp
  character(len=16), parameter :: member_name(4)  = [character(len=16) :: 'equidistribution', 'fixed_steps', &
       & 'stability_limit', 'error_controller']
  character(len=8) , parameter :: measure_name(3) = [character(len=8) :: 'local', 'goal', 'design']

  type(continuous_manifold)   :: manifold
  type(discrete_manifold)     :: manifold_bar
  type(continuous_field)      :: t, nu, u, pulse, energy, J, J_late, lambda_omega, lambda_ic, lambda_s, rest, sigma
  type(continuous_field)      :: ramp
  type(continuous_field)      :: objective
  type(continuous_residual)   :: r_omega, r_ic, r_s
  type(continuous_lagrangian) :: L
  type(discrete_lagrangian)   :: L_bar
  type(discrete_field)        :: estimate, solution, value_bar
  type(discrete_minimizer)    :: M_bar
  type(stability_limit)       :: same_steps
  real(dp)                    :: tolerance, reference, references(2), halved(2), plain, h
  real(dp), allocatable       :: eta(:)
  integer                     :: num_instants, fine_count, goals, goal, member, measure, k

  num_instants = nint(argument(1, 21.0_dp))
  tolerance    = argument(2, 1.0e-4_dp)
  fine_count   = nint(argument(3, 8001.0_dp))
  goals        = nint(argument(4, 0.0_dp))

  ! The oscillator of (b) and its pulse, the energy over the horizon
  ! and weighed by the late step, and the decay rate of the fastest mode,
  ! nu (u^2 - 1), which the stability limit reads.
  manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', nu_0))
  t        = manifold % coordinate('t')
  nu       = manifold % coordinate('nu')
  u        = manifold % unknown('u', [t, nu])
  pulse    = height * exp((-1.0_dp / (2.0_dp * width**2)) * (t - centre)**2)
  r_omega  = continuous_residual(manifold, [u % derivative([t, t]) - nu*(1.0_dp - u*u)*u % derivative([t]) + u - pulse])
  r_ic     = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u_0, u % derivative([t]) - u_t_0])
  r_s      = continuous_residual(manifold % design(), [nu - nu_0])
  energy   = (u*u + u % derivative([t])**2)/2.0_dp
  J        = integral(energy, over=manifold % time())
  ramp     = exp((t - late) / rise)
  J_late   = integral(ramp / (1.0_dp + ramp) * energy, over=manifold % time())
  sigma    = nu*(u*u - 1.0_dp)
  lambda_omega = r_omega % multiplier('lambda_omega', [t, nu])
  lambda_ic    = r_ic % multiplier('lambda_ic', [nu])
  lambda_s     = r_s % multiplier('lambda_s')
  manifold_bar = manifold % discretize(time=points(num_instants), design=expansion(order=1))
  rest         = continuous_field(manifold, [u_0])
  estimate     = rest % discretize(manifold_bar)
  call set_verbosity(0)

  ! The references: the chain of order three at the fine count and at
  ! the count halved, both goals on one solution each
  L = J + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
  call reference_solved(fine_count, references)
  call reference_solved((fine_count + 1) / 2, halved)
  print '(a, i0, a)', 'references, order three at ', fine_count, ' instants:'
  print '(a, es24.16, a, es10.2)', '  J      = ', references(1), '   less the count halved ', references(1) - halved(1)
  print '(a, es24.16, a, es10.2)', '  J_late = ', references(2), '   less the count halved ', references(2) - halved(2)

  do goal = 1, 2
     if (goals /= 0 .and. goal /= goals) cycle
     if (goal == 1) then
        objective = J
        print '(/, a)', 'the goal J, the energy over [0, 2]'
     else
        objective = J_late
        print '(/, a)', 'the late goal J_late, the energy weighed by the step at t = 1.5'
     end if
     reference = references(goal)
     L     = objective + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
     L_bar = discrete_image(L)
     M_bar = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))

     ! the checks: the disagreement on the image's instants against
     ! the error, and the march stepped at the image's equal steps
     ! against the march at once
     call L_bar % minimize(estimate, solution, by=M_bar)
     value_bar = objective % at(solution)
     plain     = value_bar % value(1, 1)
     eta       = L_bar % disagreement(solution, by=M_bar)
     print '(a, i0, a, es12.4, a, es12.4)', '  at ', num_instants, ' equal instants: J - J_h = ', reference - plain, &
          & '   its estimate, the sum of eta = ', sum(eta)
     h = manifold_bar % instant(2) - manifold_bar % instant(1)
     same_steps % longest = h
     call placed_by(same_steps, solution, k)
     value_bar = objective % at(solution)
     print '(a, es10.2)', '  the march stepped at the same steps less the march at once: ', value_bar % value(1, 1) - plain
     if (abs(value_bar % value(1, 1) - plain) <= 1.0e-10_dp * max(1.0_dp, abs(plain))) then
        print '(a)', ' PASS : the march stepped one step at a time at the same steps is the march at once'
     else
        print '(a)', ' FAIL : the march stepped one step at a time at the same steps is not the march at once'
        error stop 1
     end if

     ! every member under every measure
     print '(a, es8.1)', '  member            measure     steps    solves   |J - J_ref|   tolerance ', tolerance
     do member = 1, 4
        do measure = 1, 3
           call compared(member, measure)
        end do
     end do
  end do

contains

  ! Return the discrete image of a Lagrangian on the image's points,
  ! the chain of (b): dirk(2) over three instants, bdf(2) over the next
  ! four and adams(2) to the end, one block per instant.
  function discrete_image(L) result(L_bar)
    type(continuous_lagrangian), intent(in) :: L
    type(discrete_lagrangian)               :: L_bar
    integer :: k
    L_bar = L % discretize(manifold_bar, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), &
         &                                           (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]))
  end function discrete_image

  ! Solve the reference at n equal instants by the chain of order three
  ! and return J and J_late on it.
  subroutine reference_solved(n, values)
    integer , intent(in)  :: n
    real(dp), intent(out) :: values(2)
    type(discrete_manifold)   :: fine
    type(discrete_lagrangian) :: L_fine
    type(discrete_minimizer)  :: M_fine
    type(discrete_field)      :: start, fine_solution, value_fine
    integer :: k
    fine   = manifold % discretize(time=points(n), design=expansion(order=1))
    start  = rest % discretize(fine)
    L_fine = L % discretize(fine, time=chain([(dirk(3), k = 1, 3), (bdf(3), k = 4, 7), (adams(3), k = 8, n)], &
         &                                    from=[(k, k = 1, n)]))
    M_fine = discrete_minimizer(L_fine, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
    call L_fine % minimize(start, fine_solution, by=M_fine)
    value_fine = J % at(fine_solution)
    values(1)  = value_fine % value(1, 1)
    values(2)  = 0.0_dp
    if (goals == 1) return
    value_fine = J_late % at(fine_solution)
    values(2)  = value_fine % value(1, 1)
  end subroutine reference_solved

  ! Place the instants by a member, called directly, and return its
  ! solution and its work.
  subroutine placed_by(placement, solution, work)
    class(instant_placement), intent(in)  :: placement
    type(discrete_field)    , intent(out) :: solution
    integer                 , intent(out) :: work
    call placement % placed(L_bar, estimate, solution, work=work, by=M_bar)
  end subroutine placed_by

  ! Run one member under one measure to the tolerance, and print its
  ! steps, its solves and the error of the goal.
  subroutine compared(member, measure)
    integer, intent(in) :: member, measure
    class(error_measure)    , allocatable :: reading
    class(instant_placement), allocatable :: placement
    type(discrete_field) :: placed_solution, placed_value
    integer :: work
    select case (measure)
    case (1)
       allocate(local_error :: reading)
    case (2)
       allocate(goal_error :: reading)
    case default
       allocate(design_error :: reading)
    end select
    ! the member, then its measure and its stiffness set on it: a
    ! constructor given an allocatable component is a temporary the
    ! compiler in use frees twice
    select case (member)
    case (1)
       allocate(equidistribution :: placement)
    case (2)
       allocate(fixed_steps :: placement)
    case (3)
       allocate(stability_limit :: placement)
    case default
       allocate(error_controller :: placement)
    end select
    placement % tolerance = tolerance
    call move_alloc(reading, placement % measure)
    select type (placement)
    type is (stability_limit)
       placement % stiffness = sigma
    end select
    call placed_by(placement, placed_solution, work)
    placed_value = objective % at(placed_solution)
    print '(2x, a16, 2x, a8, i8, i10, es14.3, a)', member_name(member), measure_name(measure), &
         & placed_solution % num_points() - 1, work, abs(placed_value % value(1, 1) - reference), &
         & merge('   one step', '   horizon ', placement % reach() == REACH_STEP)
    flush(output_unit)
  end subroutine compared

  ! Read the k-th command-line value, retaining its default if absent.
  real(dp) function argument(k, default)
    integer , intent(in) :: k
    real(dp), intent(in) :: default
    character(len=32) :: item
    argument = default
    if (command_argument_count() >= k) then
       call get_command_argument(k, item)
       read(item, *) argument
    end if
  end function argument

end program van_der_pol_placement
