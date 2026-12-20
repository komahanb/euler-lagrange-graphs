!=====================================================================!
! Van der Pol, problem (d), through the library alone: one statement
! of L = J + lambda_omega . r_omega + lambda_ic . r_ic, discretized by
! the library's discretize on a chain of families and minimized by its
! newton. Every scheme enters as a chain; the caller states nothing
! else about it. The design nu is reported against the continuous
! sibling's 1.48375238552171 (the basis of degree 24).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
program test_library_vdp

  use util_precision        , only : dp
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*)
  use operation_family      , only : family, dirk, bdf, adams, chain, START_BY_DIRK
  use operation_newton      , only : newton
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, nu_0 = 1.0_dp, u_0 = 2.0_dp, u_t_0 = 0.0_dp
  real(dp), parameter :: nu_star = 1.48375238552171_dp
  type(continuous_manifold)   :: manifold
  type(discrete_manifold)     :: manifold_bar
  type(continuous_field)      :: t, nu, u, J, lambda_omega, lambda_ic, rest
  type(continuous_residual)   :: r_omega, r_ic
  type(continuous_lagrangian), allocatable :: L
  type(discrete_lagrangian)  , allocatable :: L_bar
  type(discrete_field)        :: estimate, solution, nu_bar
  type(discrete_minimizer)   , allocatable :: M_bar
  type(chain)                 :: scheme
  character(len=24) :: names(6) = [character(len=24) :: 'bdf(1)', 'bdf(2)', 'bdf(3)', 'adams(2)', 'dirk(2)', &
       & 'dirk(2) > bdf(2) > adams(2)']
  integer  :: which, n, k
  real(dp) :: error, previous

  manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', nu_0))
  t        = manifold % coordinate('t')
  nu       = manifold % coordinate('nu')
  u        = manifold % unknown('u', [t, nu])
  r_omega  = continuous_residual(manifold, [u % derivative([t, t]) - nu*(1.0_dp - u*u)*u % derivative([t]) + u])
  r_ic     = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u_0, u % derivative([t]) - u_t_0])
  J        = integral((u*u + u % derivative([t])**2)/2.0_dp, over=manifold % time())
  lambda_omega = r_omega % multiplier('lambda_omega', [t, nu])
  lambda_ic    = r_ic % multiplier('lambda_ic', [nu])
  L = J + lambda_omega*r_omega + lambda_ic*r_ic

  print '(a)', 'Van der Pol (d) through the library: discretize on a chain, minimize on newton'
  print '(a)', '   scheme                         steps    nu                      |nu - nu*|    order'
  do which = 1, size(names)
     previous = 0.0_dp
     n = 50
     do while (n <= 400)
        select case (which)
        case (1); scheme = chain(of=bdf(1), start=START_BY_DIRK)
        case (2); scheme = chain(of=bdf(2), start=START_BY_DIRK)
        case (3); scheme = chain(of=bdf(3), start=START_BY_DIRK)
        case (4); scheme = chain(of=adams(2), start=START_BY_DIRK)
        case (5); scheme = chain(of=dirk(2), start=START_BY_DIRK)
        case (6); scheme = chain([dirk(2), bdf(2), adams(2)], from=[1, 3, 8])
        end select
        manifold_bar = manifold % discretize(time=points(n + 1), design=expansion(order=1))
        rest     = continuous_field(manifold, [u_0])
        estimate = rest % discretize(manifold_bar)
        L_bar    = L % discretize(manifold_bar, time=scheme)
        M_bar    = discrete_minimizer(L_bar, newton(dense_direct(), tolerance=1.0e-12_dp))
        call L_bar % minimize(estimate, solution, by=M_bar)
        nu_bar = solution % fields(['nu'])
        error  = abs(nu_bar % value(1, 1) - nu_star)
        if (previous > 0.0_dp) then
           print '(3x, a28, i7, f22.14, es14.2, f9.2)', names(which), n, nu_bar % value(1, 1), error, &
                & log(previous / error) / log(2.0_dp)
        else
           print '(3x, a28, i7, f22.14, es14.2)', names(which), n, nu_bar % value(1, 1), error
        end if
        previous = error
        n = 2 * n
     end do
  end do

end program test_library_vdp
