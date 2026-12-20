!=====================================================================!
! A mass on a circle of the radius l under the gravity g, from rest at
! the angle theta_0 from the lowest point, stated as two subsystems:
! the body, which reads the reaction per unit length m, and the closure,
! which determines it.
!
!      subsystem   unknowns   laws                        objective
!      body        x, y       x_tt + m x     = 0          the kinetic energy,
!                             y_tt + m y + g = 0          (x_t^2 + y_t^2)/2
!      closure     m          (x^2 + y^2 - l^2)/2 = 0     the tension squared,
!                                                         (l m)^2 / 2
!
! Each subsystem is a Lagrangian of its own, with its own initial data
! and its own objective, and the mechanism is their sum:
!
!      L = (J_b + lambda_b * r_b + mu_b * i_b)
!        + (J_c + lambda_c * r_c + mu_c * i_c) + kappa * pin
!
! The closure's law reads no m: no arrangement of the laws by what they
! read gives it the row of m, and its multiplier declares it (row_of).
!
! It verifies, against the same mechanism stated otherwise,
!
!      the order      L_b + L_c and L_c + L_b, and the unknowns
!                     declared x, y, m and m, x, y: one solution, one J
!                     and one dJ/ds, s = (g, l)
!      the pieces     J_b + J_c as two pieces and as one integral of the
!                     sum of their integrands: one J, dJ/ds and hessian
!      the windows    J_c over a window of time, J_b over the whole, and
!                     the height at the last instant over its face, which
!                     no one integral states: J, dJ/ds and the hessian
!                     the sums of those of each alone, and dJ/ds
!                     against central differences
!      the forms      the linear systems, and those of the adjoint, by
!                     entries and by products of the tangent alone: J,
!                     dJ/ds and the hessian
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program mass_on_circle

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, restriction, integral, &
       &                             operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, restriction, &
       &                             operator(+), operator(*)
  use operation_family      , only : dirk, chain
  use operation_newton      , only : newton, matrix_free_form
  use operation_elimination , only : elimination
  use operation_gmres       , only : gmres
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, theta_0 = 1.0_dp, window_from = 0.35_dp, window_to = 1.3_dp
  real(dp), parameter :: s(2) = [9.81_dp, 1.5_dp]
  integer , parameter :: instants = 41

  ! The objectives of the mechanism: each subsystem's own as a piece, the
  ! two fused into one integral, the pieces over their own windows and
  ! faces, and each of these alone
  integer, parameter :: PIECES = 1, FUSED = 2, WINDOWS = 3, BODY_ALONE = 4, WINDOW_ALONE = 5, FACE_ALONE = 6

  !-------------------------------------------------------------------!
  ! Type that models what is compared of a solution: the objective, its
  ! gradient by the state and by the pin's multiplier, its hessian by
  ! the multiplier's derivatives, and the unknowns and the multipliers
  ! of the laws, each a column under its name
  !-------------------------------------------------------------------!

  type :: motion
     real(dp)              :: J = 0.0_dp, by_state(2) = 0.0_dp, gradient(2) = 0.0_dp, hessian(2, 2) = 0.0_dp
     real(dp), allocatable :: state(:,:), reaction(:,:)
  end type motion

  type(motion)      :: stated, other, sum_of(3)
  real(dp)          :: at(2), differences(2), side(4), step
  character(len=16) :: refused
  integer           :: num_failures, k, i

  num_failures = 0
  refused = ''
  if (command_argument_count() > 0) then
     call get_command_argument(1, refused)
     call refusal(trim(refused))
     error stop 'mass_on_circle: an invalid row was accepted'
  end if
  call set_verbosity(0)

  ! the order of the sum and of the declarations
  stated = solved(s, PIECES)
  print '(a, es23.15, a, 2es23.15)', ' J = ', stated % J, '  dJ/d(g, l) = ', stated % gradient
  other  = solved(s, PIECES, closure_first=.true.)
  call compared('L_c + L_b against L_b + L_c', stated, other, 1.0e-12_dp)
  other  = solved(s, PIECES, declared_first=.true.)
  call compared('the unknowns declared m, x, y against x, y, m', stated, other, 1.0e-9_dp)
  other  = solved(s, PIECES, closure_first=.true., declared_first=.true.)
  call compared('both', stated, other, 1.0e-9_dp)

  ! the pieces against one integral
  other  = solved(s, FUSED)
  call compared('the two objectives as pieces against one integral', stated, other, 1.0e-11_dp)
  call compare('dJ/ds by the expansion of the state against the multiplier of the pin', &
       &       maxval(abs(stated % by_state - stated % gradient))/maxval(abs(stated % gradient)), 1.0e-9_dp)
  call compare('the hessian against its transpose', &
       &       abs(stated % hessian(1, 2) - stated % hessian(2, 1))/maxval(abs(stated % hessian)), 1.0e-9_dp)

  ! the pieces of several windows and faces, against each alone
  stated    = solved(s, WINDOWS)
  sum_of(1) = solved(s, BODY_ALONE)
  sum_of(2) = solved(s, WINDOW_ALONE)
  sum_of(3) = solved(s, FACE_ALONE)
  other = stated
  other % J        = sum(sum_of % J)
  other % by_state = [(sum(sum_of % by_state(i)), i = 1, 2)]
  other % gradient = [(sum(sum_of % gradient(i)), i = 1, 2)]
  do i = 1, 2
     other % hessian(:, i) = [(sum(sum_of % hessian(k, i)), k = 1, 2)]
  end do
  other % reaction = sum_of(1) % reaction + sum_of(2) % reaction + sum_of(3) % reaction
  call compared('three pieces over the whole, a window and a face against the sum of each alone', stated, other, 1.0e-11_dp)

  ! the systems by products of the tangent and of its transpose alone
  other = solved(s, WINDOWS, matrix_free=.true.)
  call compared('the systems by products against by entries', stated, other, 1.0e-9_dp)

  ! dJ/ds against central differences of the fourth order
  do k = 1, 2
     step = 1.0e-3_dp*s(k)
     do i = 1, 4
        at    = s
        at(k) = s(k) + step*real(merge(i - 3, i - 2, i < 3), dp)
        other = solved(at, WINDOWS)
        side(i) = other % J
     end do
     differences(k) = (side(1) - 8.0_dp*side(2) + 8.0_dp*side(3) - side(4))/(12.0_dp*step)
  end do
  call compare('dJ/ds of the three pieces against central differences', &
       &       maxval(abs(differences - stated % gradient))/maxval(abs(stated % gradient)), 1.0e-8_dp)

  if (num_failures > 0) error stop 'mass_on_circle: a law of the sum of subsystems fails'
  print '(a)', 'the mass on a circle: every law of the sum of subsystems is met'

contains

  !===================================================================!
  ! States the mechanism at the design given, with the objectives named:
  ! the manifold with its unknowns, declared x, y, m or m, x, y, and the
  ! Lagrangian, the sum of the body's, the closure's and the pin of the
  ! design, the body's first or the closure's
  !===================================================================!

  subroutine mechanism(at, objectives, omega, L, closure_first, declared_first)

    real(dp)                   , intent(in)  :: at(2)
    integer                    , intent(in)  :: objectives
    type(continuous_manifold)  , intent(out) :: omega
    type(continuous_lagrangian), intent(out) :: L
    logical                    , intent(in)  :: closure_first, declared_first

    type(continuous_field)      :: t, g, r, x, y, m, kinetic, tension
    type(continuous_residual)   :: r_b, r_c, i_b, i_c, pin
    type(continuous_lagrangian) :: L_b, L_c

    omega = continuous_manifold(time=interval(0.0_dp, T_final), design=[parameter('g', at(1)), parameter('l', at(2))])
    t = omega % coordinate('t')
    g = omega % coordinate('g')
    r = omega % coordinate('l')
    if (declared_first) m = omega % unknown('m', [t, g, r])
    x = omega % unknown('x', [t, g, r])
    y = omega % unknown('y', [t, g, r])
    if (.not. declared_first) m = omega % unknown('m', [t, g, r])

    ! the body, from rest at the angle theta_0
    r_b = continuous_residual(omega, [x % derivative([t, t]) + m*x, y % derivative([t, t]) + m*y + g])
    i_b = continuous_residual(omega % boundary(t, 0.0_dp), [x - r*sin(theta_0), y + r*cos(theta_0), &
         &                                                  x % derivative([t]), y % derivative([t])])

    ! the closure, whose reaction at rest balances the weight along the
    ! radius
    r_c = continuous_residual(omega, [(x*x + y*y - r*r)/2.0_dp])
    i_c = continuous_residual(omega % boundary(t, 0.0_dp), [m - g*cos(theta_0)/r])

    ! each subsystem a Lagrangian, its law in the rows of its unknowns;
    ! the later summed declares its multipliers first, so that no order
    ! of the program gives the rows
    if (closure_first) then
       L_b = r_b % multiplier('lambda_b', [t, g, r], row_of=[x, y])*r_b + i_b % multiplier('mu_b', [g, r])*i_b
       L_c = r_c % multiplier('lambda_c', [t, g, r], row_of=[m])*r_c + i_c % multiplier('mu_c', [g, r])*i_c
    else
       L_c = r_c % multiplier('lambda_c', [t, g, r], row_of=[m])*r_c + i_c % multiplier('mu_c', [g, r])*i_c
       L_b = r_b % multiplier('lambda_b', [t, g, r], row_of=[x, y])*r_b + i_b % multiplier('mu_b', [g, r])*i_b
    end if

    ! the objectives, each subsystem's own or the two in one integral
    kinetic = (x % derivative([t])*x % derivative([t]) + y % derivative([t])*y % derivative([t]))/2.0_dp
    tension = r*r*m*m/2.0_dp
    select case (objectives)
    case (PIECES)
       L_b = integral(kinetic, over=omega % time()) + L_b
       L_c = integral(tension, over=omega % time()) + L_c
    case (FUSED)
       L_b = integral(kinetic + tension, over=omega % time()) + L_b
    case (WINDOWS)
       L_b = integral(kinetic, over=omega % time()) + L_b
       L_b = integral(y, over=omega % boundary(t, T_final)) + L_b
       L_c = integral(tension, over=omega % time(), from=window_from, to=window_to) + L_c
    case (BODY_ALONE)
       L_b = integral(kinetic, over=omega % time()) + L_b
    case (WINDOW_ALONE)
       L_c = integral(tension, over=omega % time(), from=window_from, to=window_to) + L_c
    case (FACE_ALONE)
       L_b = integral(y, over=omega % boundary(t, T_final)) + L_b
    end select

    if (closure_first) then
       L = L_c + L_b
    else
       L = L_b + L_c
    end if
    pin = continuous_residual(omega % design(), [g - at(1), r - at(2)])
    L   = L + pin % multiplier('kappa')*pin

  end subroutine mechanism

  !===================================================================!
  ! Returns the motion at the design given, by the fourth-order DIRK
  ! family on equal steps, expanded along each design coordinate to the
  ! order one; the linear systems by entries, or by products alone
  !===================================================================!

  function solved(at, objectives, closure_first, declared_first, matrix_free) result(found)

    real(dp), intent(in)           :: at(2)
    integer , intent(in)           :: objectives
    logical , intent(in), optional :: closure_first, declared_first, matrix_free
    type(motion)                   :: found

    type(continuous_manifold)   :: omega
    type(continuous_lagrangian) :: L
    type(discrete_manifold)     :: omega_h
    type(discrete_lagrangian)   :: L_h
    type(discrete_minimizer)    :: M_h
    type(continuous_field)      :: rest, along(2)
    type(discrete_field)        :: estimate, solution, value, slope
    real(dp)                    :: begun(3), columns(3)
    logical                     :: closure, declared, by_products
    integer                     :: i, k

    closure = .false.
    if (present(closure_first)) closure = closure_first
    declared = .false.
    if (present(declared_first)) declared = declared_first
    by_products = .false.
    if (present(matrix_free)) by_products = matrix_free
    call mechanism(at, objectives, omega, L, closure, declared)
    omega_h = omega % discretize(time=points(instants), design=expansion(1, along=reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], &
         &                       [2, 2])), scheme=chain([(dirk(4), k = 1, instants)], from=[(k, k = 1, instants)]))
    L_h     = restriction(L, onto=omega_h)
    begun   = [at(2)*sin(theta_0), -at(2)*cos(theta_0), at(1)*cos(theta_0)/at(2)]
    if (declared) begun = cshift(begun, -1)
    rest     = continuous_field(omega, begun)
    estimate = restriction(rest, onto=omega_h)
    ! by products of the tangent alone, the program's own minimizer;
    ! by entries, the one the facts of L_h choose
    if (by_products) then
       M_h = discrete_minimizer(L_h, newton(elimination(gmres(tolerance=1.0e-14_dp)), tolerance=1.0e-13_dp, &
            &                       form=matrix_free_form()))
       call M_h % minimize(L_h, solution, from=estimate)
    else
       call L_h % minimize(solution, from=estimate)
    end if
    if (.not. solution % outcome % converged) error stop 'mass_on_circle: the motion did not converge'

    ! the objective, and its derivatives by the state
    value            = L % objective % at(solution)
    columns          = value % value(1, :)
    found % J        = columns(1)
    found % by_state = columns(2:3)

    ! the pin's multiplier, the gradient with its sign changed, and its
    ! derivatives, the hessian
    value            = solution % fields(['kappa'])
    found % gradient = -value % value(1, 1:2)
    along(1) = omega % coordinate('g')
    along(2) = omega % coordinate('l')
    do i = 1, 2
       slope = value % derivative([along(i)])
       found % hessian(:, i) = -slope % value(1, 1:2)
    end do

    ! the state and the multipliers by their names
    value            = solution % fields(['x', 'y', 'm'])
    found % state    = value % value
    value            = solution % fields(['lambda_b', 'lambda_c'])
    found % reaction = value % value

  end function solved

  !===================================================================!
  ! Compares two motions: the state, the multipliers, J, dJ/ds and the
  ! hessian, each relative to its largest magnitude
  !===================================================================!

  subroutine compared(what, a, b, tolerance)

    character(len=*), intent(in) :: what
    type(motion)    , intent(in) :: a, b
    real(dp)        , intent(in) :: tolerance

    call compare(what // ': the state', maxval(abs(a % state - b % state))/maxval(abs(a % state)), tolerance)
    call compare(what // ': the multipliers', maxval(abs(a % reaction - b % reaction))/maxval(abs(a % reaction)), tolerance)
    call compare(what // ': J', abs(a % J - b % J)/abs(a % J), tolerance)
    call compare(what // ': dJ/ds', maxval(abs(a % gradient - b % gradient))/maxval(abs(a % gradient)), tolerance)
    call compare(what // ': the hessian', maxval(abs(a % hessian - b % hessian))/maxval(abs(a % hessian)), tolerance)

  end subroutine compared

  !===================================================================!
  ! Reports a difference against its tolerance
  !===================================================================!

  subroutine compare(what, difference, tolerance)

    character(len=*), intent(in) :: what
    real(dp)        , intent(in) :: difference, tolerance

    if (difference <= tolerance) then
       print '(3a, es9.2)', ' PASS : ', what, ', ', difference
    else
       print '(3a, es9.2, a, es9.2)', ' FAIL : ', what, ', ', difference, ' above ', tolerance
       num_failures = num_failures + 1
    end if

  end subroutine compare

  !===================================================================!
  ! Declares a row that is refused: the row of x by two laws, the rows
  ! of two unknowns by a law of one equation, or the row of a derivative
  !===================================================================!

  subroutine refusal(case_name)

    character(len=*), intent(in) :: case_name

    type(continuous_manifold)   :: omega
    type(continuous_field)      :: t, x, y, lambda
    type(continuous_residual)   :: r_x, r_y
    type(continuous_lagrangian) :: L

    omega = continuous_manifold(time=interval(0.0_dp, T_final))
    t     = omega % coordinate('t')
    x     = omega % unknown('x', [t])
    y     = omega % unknown('y', [t])
    r_x   = continuous_residual(omega, [x % derivative([t]) + y])
    r_y   = continuous_residual(omega, [y % derivative([t]) - x])
    select case (case_name)
    case ('twice')
       L = r_x % multiplier('lambda_x', row_of=[x])*r_x + r_y % multiplier('lambda_y', row_of=[x])*r_y
       r_x = continuous_residual(L)
    case ('count')
       lambda = r_x % multiplier('lambda_x', row_of=[x, y])
    case ('derivative')
       lambda = r_x % multiplier('lambda_x', row_of=[x % derivative([t])])
    end select

  end subroutine refusal

end program mass_on_circle
