!=====================================================================!
! The march whose blocks start from a network trained along it
! (operation_network).
!
! THE LAW OF THE TRAINED START. A block that starts from its history
! extended by the polynomial alone needs two Newton steps or three to
! an absolute tolerance; started by the network, trained by each block
! on the steps before it, the oscillator needs one, from the twelfth
! instant on: the first instant and the eleven the network reads before
! its weights are determined. The count of the Newton steps of a march
! of N instants is then
!
!      N + 12 at most, where the polynomial takes 2 N at least
!
! The network of an unknown reads that unknown alone. Two masses on a
! stiff spring each read the other through it, and their blocks take
! two steps at times after the twelfth instant; the network saves a
! step at half the blocks at least.
!
! and the solution is that of the march begun by the polynomial, to the
! tolerance of the solves: a start is where a block's minimizer begins,
! and no term of its rows.
!
! The problems are the oscillator of Van der Pol, nu = 1, u(0) = 2,
! u'(0) = 0, over 10 units of time at h = 0.05, through the fast parts
! of its cycle, and two masses m1 = 1 and m2 = 2 on a spring k = 100,
! each on a cubic spring to its place, over 2 units; under dirk(2),
! dirk(3), dirk(4) and bdf(2), dirk(2) on the first step.
!
! A linear solve of the block's minimizer is one Newton step: the
! library's tally (util_tally) counts them, bound to the minimizer
! stated. The network is trained by a minimizer of its own, whose solves
! it does not count.
!=====================================================================!
program network_start

  use util_precision         , only : dp
  use operation_manifold     , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field        , only : continuous_field, discrete_field, operator(+), operator(-), operator(*), operator(**)
  use operation_lagrangian   , only : continuous_residual, discrete_residual, restriction, operator(+)
  use operation_field        , only : restriction
  use operation_family       , only : dirk, bdf, chain
  use operation_newton       , only : newton
  use operation_minimizer    , only : absolute
  use operation_minimization , only : discrete_minimizer, history_start
  use operation_network      , only : network_extension
  use operation_dense_direct , only : dense_direct
  use util_tally             , only : tally, linear_solves

  implicit none

  real(dp), parameter :: h = 0.05_dp, tolerance = 1.0e-9_dp

  type(tally), target       :: account
  type(continuous_manifold) :: omega, pair
  type(continuous_field)    :: t, u, x1, x2
  integer                   :: order, num_failures

  num_failures = 0

  do order = 1, 4

     ! the oscillator of van der Pol, nu = 1, through the fast parts of
     ! its cycle
     omega = continuous_manifold(time=interval(0.0_dp, 10.0_dp))
     t     = omega % coordinate('t')
     u     = omega % unknown('u', [t])

     call compared('the oscillator', omega, &
          & continuous_residual(omega, [u % derivative([t, t]) - (1.0_dp - u*u)*u % derivative([t]) + u]) &
          & + continuous_residual(omega % boundary(t, 0.0_dp), [u - 2.0_dp, u % derivative([t]) - 0.0_dp]), &
          & [2.0_dp], 10.0_dp)

     ! two masses on a stiff spring, each on a hardening one
     pair = continuous_manifold(time=interval(0.0_dp, 2.0_dp))
     t    = pair % coordinate('t')
     x1   = pair % unknown('x1', [t])
     x2   = pair % unknown('x2', [t])

     call compared('two masses', pair, &
          & continuous_residual(pair, [x1 % derivative([t, t]) + x1 + x1**3 - 100.0_dp*(x2 - x1), &
          &                            2.0_dp*x2 % derivative([t, t]) + 2.0_dp*(x2 + x2**3) + 100.0_dp*(x2 - x1)]) &
          & + continuous_residual(pair % boundary(t, 0.0_dp), [x1 - 1.0_dp, x2 - 1.1_dp, &
          &                                                    x1 % derivative([t]), x2 % derivative([t])]), &
          & [1.0_dp, 1.1_dp], 2.0_dp)

  end do

  if (num_failures > 0) then
     print '(i0, a)', num_failures, ' propositions failed'
     error stop 'network_start: a proposition failed'
  end if
  print '(a)', 'network_start: the law of the trained start holds under dirk(2), dirk(3), dirk(4) and bdf(2)'

contains

  !===================================================================!
  ! Marches the laws begun by the polynomial and by the network, and
  ! compares their Newton steps and their solutions
  !===================================================================!

  subroutine compared(problem, on, laws, at_rest, final)

    character(len=*)         , intent(in)    :: problem
    type(continuous_manifold), intent(inout) :: on
    type(continuous_residual), intent(in)    :: laws
    real(dp)                 , intent(in)    :: at_rest(:), final

    type(discrete_manifold)  :: on_h
    type(discrete_residual)  :: R_h
    type(discrete_field)     :: estimate, extended, learned
    type(discrete_minimizer) :: M_h
    type(newton)             :: steps
    type(chain)              :: march
    character(len=8)         :: name
    type(tally), pointer     :: counted
    real(dp)                 :: gap
    integer                  :: n, by_polynomial, by_network

    ! the chain: bdf(2) where order is 1, dirk(order) otherwise
    n = nint(final / h) + 1

    if (order == 1) then
       march = chain([dirk(2), bdf(1), bdf(2)], from=[1, 2, 3])
       name  = 'bdf(2)'
    else
       march = chain([dirk(2), dirk(order), dirk(order)], from=[1, 2, 3])
       write(name, '(a, i0, a)') 'dirk(', order, ')'
    end if
    march    = march % extension(n)
    on_h     = on % discretize(time=points(n), scheme=march)
    R_h      = restriction(laws, onto=on_h)
    estimate = restriction(continuous_field(on, at_rest), onto=on_h)

    ! the Newton steps of the blocks, each a linear solve the tally
    ! counts
    counted => account

    steps             = newton(dense_direct(), tolerance=tolerance)
    steps % criterion = absolute

    call steps % bind_account(counted)

    ! begun by the polynomial
    M_h = discrete_minimizer(R_h, steps, start=history_start())

    call account % open(0, ['march'])
    call account % enter(1)
    call M_h % minimize(R_h, extended, from=estimate)
    call account % leave()

    by_polynomial = nint(account % amount(1, 0, linear_solves))

    call account % close()

    ! begun by the network
    M_h = discrete_minimizer(R_h, steps, start=history_start(of_time=network_extension()))

    call account % open(0, ['march'])
    call account % enter(1)
    call M_h % minimize(R_h, learned, from=estimate)
    call account % leave()

    by_network = nint(account % amount(1, 0, linear_solves))

    call account % close()

    gap = maxval(abs(learned % value - extended % value))

    print '(a, a, a, a, i0, a, i0, a, i0, a, es9.2)', problem, ', ', trim(name), ', ', n, ' instants: Newton steps by the &
         &polynomial ', by_polynomial, ', by the network ', by_network, '; the solutions differ by', gap

    call report(extended % outcome % converged .and. learned % outcome % converged, 'both marches converge')
    call report(by_polynomial >= 2 * (n - 1), 'the polynomial alone takes two steps a block at least')
    if (problem == 'the oscillator') then
       call report(by_network <= n + 12, 'the network takes one step a block once it has its steps')
    else
       call report(by_polynomial - by_network >= n / 2, 'the network saves a step at half the blocks at least')
    end if
    call report(gap < 1.0e-8_dp, 'the solution is the march''s, whatever its blocks start from')

  end subroutine compared

  !===================================================================!
  ! Reports a proposition, and counts it where it fails
  !===================================================================!

  subroutine report(passed, message)

    logical         , intent(in) :: passed
    character(len=*), intent(in) :: message

    if (passed) then
       print '(a, a)', ' PASS : ', message
    else
       print '(a, a)', ' FAIL : ', message
       num_failures = num_failures + 1
    end if

  end subroutine report

end program network_start
