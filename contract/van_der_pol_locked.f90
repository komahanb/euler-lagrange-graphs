!=====================================================================!
! THE VAN DER POL OSCILLATOR: MOTION, ENERGY AND ITS DESIGN, STATED
! IN THE LOCKED INTERFACES
!
! This program restates problems (a)-(d) of physics/van_der_pol/
! van_der_pol.f90 in the interfaces of contract/HANDOFF.md. Its
! questions, its statement and its chains are those of that program;
! only the calls that represent and solve the statement change.
!
! Consider changing the parameter nu of the Van der Pol oscillator.
! It changes the nonlinear damping and hence the motion. To choose nu,
! we compare motions over [0, T] through their quadratic energy:
!
!      J = integral over [0, T] of (u^2 + u_t^2) / 2.
!
! The domain of the motion is [0, T] x {nu}, represented by manifold,
! with coordinate functions t and nu. The unknown field u(t, nu) must
! satisfy
!
!      u_tt - nu (1 - u^2) u_t + u = 0,
!      u = u_0,  u_t = u_t_0  at t = 0.
!
! The motion equation gives r_omega on manifold, the initial data give
! r_ic on t = 0, and the pin r_s = nu - nu_0 holds the design on {nu}.
! Each residual is paired with a multiplier of the same index.
!
! Four questions are asked of one construction, and one call answers
! each. Nothing in the program asks for an adjoint, a tangent or an
! optimizer: what is stated on L and on the manifold decides what the
! one minimize returns.
!
!   (a) Forward. The pairings alone form L. Stationarity in the
!       multipliers recovers the oscillator; with no J the multipliers
!       have no source and return zero.
!   (b) Adjoint. Add J to L. Stationarity in u supplies the equation
!       of the multipliers, which return the sensitivities of J:
!       lambda_omega(t) to a source at t, lambda_ic = -(dJ/du_0,
!       dJ/du_t_0), lambda_s = -dJ/dnu.
!   (c) Tangent. The discrete manifold states the design as an
!       expansion at nu_0 of the requested order. The same solve of (b)
!       then carries the derivatives of every field along nu, so that
!       d^k J / dnu^k by the state is audited against the derivative of
!       order k - 1 of -lambda_s by the multipliers.
!   (d) Optimization. Remove the pin r_s. nu becomes a free unknown of
!       L, and the same call finds the nu where dJ/dnu = 0.
!
! The representation is stated on the manifold alone. Along t we use
! equally spaced instants and the chain of the program: dirk(2) over
! the first three instants, bdf(2) over the next four and adams(2) to
! the end; along nu an expansion at nu_0. These form manifold_bar, and
! the discrete Lagrangian is the restriction of L onto it, which
! inherits the chain. The initial estimate is u = u_0 everywhere, the
! restriction of the constant field.
!
! The minimizer is chosen from the facts of L, its tolerance from the
! estimate of the discretization error, and the solution carries its
! verdict: whether it converged, the stationarity residual of L, and
! the estimate it was held to, which is the disagreement of the
! program's (b).
!
! In (d) the continuous Lagrangian is also minimized in the function
! space of the manifold, preconditioned by its restriction onto
! manifold_bar, to show the two siblings side by side.
!
! The numbers the program must reproduce, at the defaults (eleven
! instants, u_0 = 2, u_t_0 = 0, order 1), are those recorded in
! van_der_pol.f90:
!
!   (a) max |lambda_omega| = 0, u(T) = 0.28956442931103255.
!   (b) J = 3.1359469045650852 (3.135946904565068 in its note on the
!       elimination, within the Newton tolerance), lambda_ic =
!       (-1.3713603200629496, -0.10396244132847343).
!   (c) At 21 instants and order three: du(T)/dnu = 1.2504570,
!       dJ/dnu = -0.6567586, d^2J/dnu^2 = 1.548994, d^3J/dnu^3 =
!       1.0204; the state less the multipliers 2.2e-16, 2.2e-16,
!       2.2e-15.
!   (d) nu = 1.5272289792 and J = 2.9652827, with |dJ/dnu| falling
!       7.09e-1, 3.89e-2, 1.86e-3, 5.13e-6, 3.92e-11. The continuous
!       minimize gives the converged design, nu = 1.48375238552171 at
!       degree 24 in the sketch, against 1.4837523856 from the
!       order-three chain at 2561 instants.
!
! Two command-line values of the program have no place here. The
! Newton tolerance (the sixth) is decided by the estimate. The
! elimination of the tying rows (the eighth) awaits open item 1 of
! the hand-off.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_locked

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, restriction, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             operator(+), operator(*), restriction
  use operation_family      , only : dirk, bdf, adams, chain
  use view_residual         , only : formula, tree

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, nu_0 = 1.0_dp
  real(dp) :: u_0, u_t_0
  integer  :: num_instants, order, k

  type(continuous_manifold)   :: manifold
  type(discrete_manifold)     :: manifold_bar
  type(continuous_field)      :: t, nu, u, J, lambda_omega, lambda_ic, lambda_s, rest, field, nu_found
  type(continuous_residual)   :: r_omega, r_ic, r_s
  type(continuous_lagrangian) :: L
  type(discrete_lagrangian)   :: L_bar
  type(discrete_field)        :: estimate, solution, u_bar, lambda_omega_bar, lambda_ic_bar, lambda_s_bar, &
       &                         J_bar, nu_bar

  num_instants = nint(argument(1, 11.0_dp))
  u_0          = argument(2, 2.0_dp)
  u_t_0        = argument(3, 0.0_dp)
  order        = nint(argument(4, 1.0_dp))

  ! We need the motion over time and its dependence on nu. Define
  ! that domain first, then its coordinates and the unknown u.
  manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', nu_0))
  t        = manifold % coordinate('t')
  nu       = manifold % coordinate('nu')
  u        = manifold % unknown('u', [t, nu])

  ! Require the motion equation and the prescribed initial data.
  ! The condition on nu holds the design fixed until we choose to
  ! release it.
  r_omega = continuous_residual(manifold, [u % derivative([t, t]) - nu*(1.0_dp - u*u)*u % derivative([t]) + u])
  r_ic    = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u_0, u % derivative([t]) - u_t_0])
  r_s     = continuous_residual(manifold % design(), [nu - nu_0])

  ! Integrate the energy over time to compare the motions through J.
  J = integral((u*u + u % derivative([t])**2)/2.0_dp, over=manifold % time())

  ! Pair each relation with a multiplier so that stationarity can
  ! recover the motion and, with J included, its energy sensitivities.
  lambda_omega = r_omega % multiplier('lambda_omega', [t, nu])
  lambda_ic    = r_ic % multiplier('lambda_ic', [nu])
  lambda_s     = r_s % multiplier('lambda_s')

  ! Represent time by instants marched by the program's chain, and the
  ! dependence on nu by an expansion: both belong to the discrete
  ! manifold, and every restriction onto it inherits them. Start every
  ! problem from the constant estimate u = u_0.
  manifold_bar = manifold % discretize(time=points(num_instants), design=expansion(order=order), &
       &                               scheme=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), &
       &                                             (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]))
  rest         = continuous_field(manifold, [u_0])
  estimate     = restriction(rest, onto=manifold_bar)

  ! Let image 1 report convergence so we can follow each solve.
  if (this_image() == 1) call set_verbosity(1)

  !===================================================================!
  ! (a) FORWARD. Determine the motion with data, nu and instants fixed.
  ! Without J, the multiplier equations have no source.
  !===================================================================!

  L     = lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
  L_bar = restriction(L, onto=manifold_bar)
  call L_bar % minimize(solution, from=estimate)

  u_bar            = solution % fields(['u'])
  lambda_omega_bar = solution % fields(['lambda_omega'])
  lambda_ic_bar    = solution % fields(['lambda_ic'])
  lambda_s_bar     = solution % fields(['lambda_s'])
  print '(a)', '(a) forward: L = lambda_omega . r_omega + lambda_ic . r_ic + lambda_s . r_s'
  print '(a, l24)'   , 'converged               = ', solution % verdict % converged
  print '(a, es24.16)', 'u(T)                    = ', u_bar % value(num_instants, 1)
  print '(a, es24.16)', 'max |lambda_omega|      = ', &
       & maxval([(abs(lambda_omega_bar % value(k, 1)), k = 1, num_instants)])
  print '(a, 3es24.16)', 'lambda_ic, lambda_s     = ', lambda_ic_bar % value(1, 1), lambda_ic_bar % value(1, 2), &
       & lambda_s_bar % value(1, 1)

  !===================================================================!
  ! (b) ADJOINT and (c) TANGENT. Add J to ask how energy responds to
  ! the motion equation, initial data and nu. The expansion stated on
  ! manifold_bar carries every field's derivatives along nu.
  !===================================================================!

  L     = J + L
  L_bar = restriction(L, onto=manifold_bar)

  ! Show the objective and its paired relations before solving them,
  ! first as formulas and then as a tree.
  print '(a)', 'the Lagrangian of (b) and (c):'
  print '(a)', formula(L)
  print '(a)', tree(L)

  call L_bar % minimize(solution, from=estimate)

  ! (b) Sample the motion and its multiplier across tenths of the
  ! interval. Report the initial-data multipliers as sensitivities.
  u_bar            = solution % fields(['u'])
  lambda_omega_bar = solution % fields(['lambda_omega'])
  lambda_ic_bar    = solution % fields(['lambda_ic'])
  print '(a)', '(b) adjoint: L = J + lambda_omega . r_omega + lambda_ic . r_ic + lambda_s . r_s'
  do k = 1, num_instants
     if (mod(k - 1, max(1, (num_instants - 1) / 10)) == 0) then
        print '(a, f8.4, a, es16.8, a, es16.8)', 't = ', manifold_bar % instant(k), '   u = ', u_bar % value(k, 1), &
             & '   lambda_omega = ', lambda_omega_bar % value(k, 1)
     end if
  end do
  J_bar = J % at(solution)
  print '(a, es24.16)', 'u(T)                    = ', u_bar % value(num_instants, 1)
  print '(a, es24.16)', 'J                       = ', J_bar % value(1, 1)
  print '(a, es24.16)', 'lambda_ic = -dJ / du_0   = ', lambda_ic_bar % value(1, 1)
  print '(a, es24.16)', 'lambda_ic = -dJ / du_t_0 = ', lambda_ic_bar % value(1, 2)

  ! (b) The estimate of J - J_bar the solve was held to.
  print '(a, es24.16)', 'estimate of J - J_bar    = ', solution % verdict % estimate

  ! (c) Read the energy sensitivity from the design pin. Compare each
  ! state-expansion derivative of J with the derivative of order
  ! k - 1 of -lambda_s to audit the same quantity by the multipliers.
  lambda_s_bar = solution % fields(['lambda_s'])
  print '(a)', '(c) tangent: the same solve'
  print '(a, es24.16)', 'lambda_s = -dJ / dnu     = ', lambda_s_bar % value(1, 1)
  if (order >= 1) print '(a)', 'k, d^k J / dnu^k by the expansion of the state, by that of the multiplier, their difference'
  do k = 1, order
     if (k > 1) lambda_s_bar = lambda_s_bar % derivative([nu])
     print '(i3, 2es24.16, es12.2)', k, J_bar % value(1, 1 + k), -lambda_s_bar % value(1, 1), &
          & J_bar % value(1, 1 + k) + lambda_s_bar % value(1, 1)
  end do

  ! (c) Differentiate u(T) to show how the final motion depends on nu.
  do k = 1, order
     u_bar = u_bar % derivative([nu])
     print '(a, i0, a, i0, a, es24.16)', 'd^', k, ' u(T) / dnu^', k, '        = ', u_bar % value(num_instants, 1)
  end do

  !===================================================================!
  ! (d) OPTIMIZATION. Remove r_s so the energy derivative determines nu
  ! through dJ/dnu = 0, with the data and instants still fixed.
  !===================================================================!

  L     = J + lambda_omega*r_omega + lambda_ic*r_ic
  L_bar = restriction(L, onto=manifold_bar)
  call L_bar % minimize(solution, from=estimate)

  nu_bar = solution % fields(['nu'])
  J_bar  = J % at(solution)
  print '(a)', '(d) optimization: L = J + lambda_omega . r_omega + lambda_ic . r_ic'
  print '(a, l24)'   , 'converged               = ', solution % verdict % converged
  print '(a, es24.16)', 'nu found                = ', nu_bar % value(1, 1)
  print '(a, es24.16)', 'J                       = ', J_bar % value(1, 1)
  if (order >= 1) print '(a, es24.16)', 'dJ / dnu                = ', J_bar % value(1, 2)
  print '(a, es24.16)', 'estimate of J - J_bar   = ', solution % verdict % estimate

  ! (d) The same L minimized in the function space of the manifold,
  ! preconditioned by its restriction onto manifold_bar.
  call L % minimize(field, on=manifold_bar)
  print '(a)', '(d) optimization, continuous: the same L'
  print '(a, l24)'   , 'converged               = ', field % verdict % converged
  nu_found = field % fields(['nu'])
  print '(a, es24.16)', 'nu found                = ', nu_found % value()
  print '(a, es24.16)', 'stationarity of L       = ', field % verdict % stationarity

contains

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

end program van_der_pol_locked
