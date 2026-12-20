!=====================================================================!
! Two motions on one design whose instants follow it, minimized
! together. The oscillator
!
!      u'' - nu (1 - u^2) u' + u = 0,   u(0) = u_0,   u'(0) = 0
!
! is stated on two manifolds that share nu, from u_0 = 2 marched by
! dirk(2) and from u_0 = 1 by bdf(2), each part of the assembly by its
! own scheme, and again both by bdf(2) as a join, whose parts march
! together on one chain; the instants of each part
!
!      t_k = tau_k + (nu - 1) tau_k (2 - tau_k) / 5.
!
! The energy J_h of the two reads nu by the motions and by the instants
! both, and the stationarity of their assembly in nu is the sum
!
!      dJ_h/dnu = dL_h/dnu + pi^T dt/dnu,
!
! pi the multipliers of the instants. A design where the first term
! alone is zero is no minimum of J_h. Three laws are audited at the
! design the one minimize finds: the minimization converged; the
! central difference of J_h there, from solves at designs either side,
! each on one manifold, is zero to the difference's own error; and the
! same difference with the instants fixed where they are is not, so that
! the share of the instants is seen.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program assembly_instants

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion , only : expansion
  use operation_field     , only : continuous_field, discrete_field, integral, restriction, &
       &                           operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian, only : continuous_residual, continuous_lagrangian, discrete_lagrangian, restriction, &
       &                           joined_lagrangian, assembly, operator(+), operator(*)
  use operation_family    , only : dirk, bdf, chain, START_BY_DIRK

  implicit none

  integer , parameter :: num_instants = 9
  real(dp), parameter :: T_final = 2.0_dp, nu_0 = 1.0_dp, delta = 1.0e-4_dp
  real(dp), parameter :: u_0(2) = [2.0_dp, 1.0_dp]

  integer, parameter :: ASSEMBLED = 1, JOINED = 2

  call audited(ASSEMBLED)
  call audited(JOINED)
  print '(a)', 'the design of each is stationary with the share of the instants'

contains

  ! The design the one minimize finds, and the central differences there
  subroutine audited(form)

    integer, intent(in) :: form

    type(discrete_lagrangian) :: part(2), both
    type(assembly)            :: together
    type(discrete_manifold)   :: omega_h(2)
    type(discrete_field)      :: start(2), solution(2), nu_h
    real(dp) :: nu, moving, fixed
    integer  :: p

    do p = 1, 2
       call stated(form, p, nu_0, .true., nu_0, part(p), omega_h(p), start(p))
    end do
    if (form == ASSEMBLED) then
       print '(a)', 'an assembly, dirk(2) and bdf(2)'
       together = assembly(part)
       call together % minimize(solution, from=start)
    else
       print '(a)', 'a join, bdf(2)'
       both = joined_lagrangian(part)
       call both % minimize(solution, from=start)
    end if
    nu_h = solution(1) % fields(['nu'])
    nu   = nu_h % value(1, 1)
    print '(a, es24.16)', 'nu found                             = ', nu
    print '(a, l2)'     , 'converged                            = ', solution(1) % outcome % converged

    moving = (energy(form, nu + delta, nu + delta) - energy(form, nu - delta, nu - delta)) / (2.0_dp * delta)
    fixed   = (energy(form, nu + delta, nu) - energy(form, nu - delta, nu)) / (2.0_dp * delta)
    print '(a, es12.2)', 'dJ_h/dnu, the instants following nu  = ', moving
    print '(a, es12.2)', 'dJ_h/dnu, the instants fixed          = ', fixed

    if (.not. solution(1) % outcome % converged) error stop 'assembly_instants: the assembly did not converge'
    if (abs(moving) > 1.0e-7_dp) error stop 'assembly_instants: the design found is not stationary'
    if (abs(fixed) < 100.0_dp * abs(moving)) error stop 'assembly_instants: the instants have no share to audit'

  end subroutine audited

  ! The oscillator of part p at a design, free or fixed, its instants
  ! those of the design followed
  subroutine stated(form, p, at, free, followed, L_h, points_of, rest)

    integer                  , intent(in)  :: form, p
    real(dp)                 , intent(in)  :: at, followed
    logical                  , intent(in)  :: free
    type(discrete_lagrangian), intent(out) :: L_h
    type(discrete_manifold)  , intent(out) :: points_of
    type(discrete_field)     , intent(out) :: rest

    type(continuous_manifold)   :: omega
    type(continuous_field)      :: t, nu, u
    type(continuous_residual)   :: r, r_0, r_s
    type(continuous_lagrangian) :: L
    real(dp) :: tau(num_instants), rate(num_instants)
    integer  :: k

    omega = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', at))
    t     = omega % coordinate('t')
    nu    = omega % coordinate('nu')
    u     = omega % unknown('u', [t, nu])
    r     = continuous_residual(omega, [u % derivative([t, t]) - nu*(1.0_dp - u*u)*u % derivative([t]) + u])
    r_0   = continuous_residual(omega % boundary(t, 0.0_dp), [u - u_0(p), u % derivative([t]) - 0.0_dp])
    L     = integral((u*u + u % derivative([t])**2)/2.0_dp, over=omega % time()) &
         &  + r % multiplier('lambda', [t, nu])*r + r_0 % multiplier('lambda_0', [nu])*r_0
    if (.not. free) then
       r_s = continuous_residual(omega % design(), [nu - at])
       L   = L + r_s % multiplier('lambda_s')*r_s
    end if

    tau       = [(T_final * real(k - 1, dp) / real(num_instants - 1, dp), k = 1, num_instants)]
    rate      = tau * (T_final - tau) / 5.0_dp
    rate(1)   = 0.0_dp
    rate(num_instants) = 0.0_dp
    if (free) then
       points_of = omega % discretize(time=points(tau + (at - nu_0) * rate, design_rate=reshape(rate, [num_instants, 1]), &
            &                                     design_offset=tau - nu_0 * rate), design=expansion(order=1), &
            &                         scheme=scheme_of(form, p))
    else
       points_of = omega % discretize(time=points(tau + (followed - nu_0) * rate), design=expansion(order=1), &
            &                         scheme=scheme_of(form, p))
    end if
    L_h  = restriction(L, onto=points_of)
    rest = restriction(continuous_field(omega, [u_0(p)]), onto=points_of)

  end subroutine stated

  function scheme_of(form, p) result(scheme)
    integer, intent(in) :: form, p
    type(chain)         :: scheme
    if (p == 1 .and. form == ASSEMBLED) then
       scheme = chain(of=dirk(2), start=START_BY_DIRK)
    else
       scheme = chain(of=bdf(2), start=START_BY_DIRK)
    end if
  end function scheme_of

  ! J_h of the two motions at a design, the instants those of another
  real(dp) function energy(form, at, followed)

    integer , intent(in) :: form
    real(dp), intent(in) :: at, followed

    type(discrete_lagrangian) :: L_h
    type(discrete_manifold)   :: points_of
    type(discrete_field)      :: rest, found
    real(dp), allocatable     :: value(:)
    integer                   :: p

    energy = 0.0_dp
    allocate(value(2))
    do p = 1, 2
       call stated(form, p, at, .false., followed, L_h, points_of, rest)
       call L_h % minimize(found, from=rest)
       if (.not. found % outcome % converged) error stop 'assembly_instants: a motion did not converge'
       energy = energy + objective_of(L_h, found)
    end do

  end function energy

  real(dp) function objective_of(L_h, found)
    type(discrete_lagrangian), intent(in) :: L_h
    type(discrete_field)     , intent(in) :: found
    type(discrete_field) :: J_h
    J_h          = L_h % objective % at(found)
    objective_of = J_h % value(1, 1)
  end function objective_of

end program assembly_instants
