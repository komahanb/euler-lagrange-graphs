!=====================================================================!
! The stiffness of a beam found by the deflection that it has: the beam
! of Euler and Bernoulli, clamped at both ends, over the time from 0 to
! 1 and the length L:
!
!      w' = v,   m v' + (EI w_xx)_xx = f,
!      EI = EI_0 (1 + s1 x / L + s2 (x / L) ** 2).
!
! A prime is a derivative in time. The load f is the one that gives,
! with the stiffness s1 = 0.5 and s2 = -0.3, the deflection z:
!
!      z = sin(pi x / L) ** 2 cos(omega t).
!
! The objective is the misfit, the integral of (w - z) ** 2 / 2. Five
! questions are asked of the one statement:
!
!      the stiffness of least misfit;
!      the stiffness of least misfit of two motions together, the
!      second at twice the frequency omega;
!      that of the first with s1 at most 0.45, an inequality, whose
!      multiplier is the rate at which the misfit falls as the bound
!      is raised;
!      the same with s1 fixed at 0.45 by a law, whose multiplier has to
!      be the same number;
!      the least mean stiffness, the mean of EI / EI_0 along the beam,
!      with the misfit at 1e-4.
!
! The last one bounds an integral of the state, which an inequality on
! the design may not read. Its multiplier rho is therefore an unknown of
! the objective, which is the mean stiffness + rho (misfit - 1e-4), and
! the stationarity in rho is the condition. This is a law and not a
! bound, and it is the answer to the bound where rho is positive, as it
! is found here. The first solution has rho fixed at 100, and the
! second has it free.
!
! The velocity is an unknown of its own. With the second derivative in
! time in one law, the vibrations that the cells do not resolve grow by
! 3 + sqrt(8) from cell to cell, on the cubic basis; with two laws they
! do not grow. The laws of the clamps are differentiated in time, since
! the deflection at the first instant satisfies them.
!
! The reference of the bounded stiffness is a separate computation, by
! 16 polynomials along the beam and the exact motion of each vibration:
! s2 = -0.2301342 and the multiplier 2.60966e-5. The multiplier needs
! more cells than s2, since it reads the vibrations: with 2, 3, 4 and
! 6 cubic cells it is 1.876e-5, 1.763e-5, 2.066e-5 and 2.463e-5, and
! with 4 cells of the degree 6 it is 2.557e-5. On the 2 cells of this
! program it is 28 per cent below the reference, so the check is that
! the bound and the law give one number, not that it is the reference.
!
! The least mean stiffness by the same separate computation is 1.127414,
! with rho = 101.268, s1 = 0.0412 and s2 = 0.3205. On 2 cells of the
! degree 6 its error is 7e-4 and that of rho is 1.4 per cent. The design
! is known less well, to 0.07, since s1 and s2 can be exchanged there
! with little change of the mean and of the misfit. With 4 such cells
! its error is 0.007.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program euler_bernoulli_beam_optimization

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: pi                = acos(-1.0_dp)                                       ! the half of the turn
  real(dp)                 , parameter           :: length            = 2.0_dp                                              ! L, of the beam
  real(dp)                 , parameter           :: first_stiffness   = 2.0_dp                                              ! EI_0, at the left end
  real(dp)                 , parameter           :: mass              = 1.5_dp                                              ! m, of the unit of length
  real(dp)                 , parameter           :: frequency         = (pi / length) ** 2 * sqrt(first_stiffness / mass)   ! omega
  real(dp)                 , parameter           :: given_design(2)   = [0.5_dp, -0.3_dp]                                   ! s1 and s2 of the load
  real(dp)                 , parameter           :: largest_slope     = 0.45_dp                                             ! the bound on s1
  real(dp)                 , parameter           :: bounded_curvature = -0.2301342_dp                                       ! s2 with the bound, the reference
  real(dp)                 , parameter           :: given_misfit      = 1.0e-4_dp                                           ! of the least mean stiffness
  real(dp)                 , parameter           :: given_multiplier  = 100.0_dp                                            ! rho, in the first of its two solutions
  real(dp)                 , parameter           :: mean_reference(2) = [1.127414_dp, 101.268_dp]                           ! the least mean stiffness and rho
  type(continuous_manifold)                      :: time, space, design
  class(manifold)          , allocatable, target :: positive, duration, beyond, span, omega, first, left, right
  class(field)             , allocatable         :: instant, x, deflection, velocity, slope, curvature, target_deflection, moment, load, scale
  class(field)             , allocatable         :: mu, kappa, rho, former, objective, solution, amount, guess, second_guess, joined_guess
  class(lagrangian)        , allocatable         :: beam, second_beam, problem, beam_laws
  integer                                        :: level, harmonic
  character(len=1)                               :: number                                                                  ! the harmonic, in the names
  real(dp)                                       :: stationary_values(2), error(2, 2, 2), multiplier(2), values(1)

  ! The time, the beam, and their product with its first instant and its
  ! two ends
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  duration = positive % slice(positive % inequality(instant - 1.0_dp))
  x        = space % coordinate('x')
  beyond   = space % slice(space % inequality(-x))
  span     = beyond % slice(beyond % inequality(x - length))
  omega    = duration * span
  first    = omega % slice(instant)
  left     = omega % slice(x)
  right    = omega % slice(x - length)

  ! The design, and the multipliers of its bound and of its law
  slope     = design % unknown('s1')
  curvature = design % unknown('s2')
  mu        = design % unknown('mu')
  kappa     = design % unknown('kappa')
  rho       = design % unknown('rho')

  ! The second motion, and then the first, which is kept for the bound
  motions: do harmonic = 2, 1, -1

     write(number, '(i1)') harmonic

     ! The unknowns of this motion
     deflection = omega % unknown('w' // number)
     velocity   = omega % unknown('v' // number)

     ! The deflection to be found, and the load that gives it
     target_deflection = sine(pi / length * x) ** 2 * cosine(harmonic * frequency * instant)
     scale             = first_stiffness * (1.0_dp + given_design(1) * x / length + given_design(2) * (x / length) ** 2)
     moment            = scale * target_deflection % derivative(x, x)
     load              = mass * target_deflection % derivative(instant, instant) + moment % derivative(x, x)

     ! The misfit, and the laws of the beam
     scale     = first_stiffness * (1.0_dp + slope * x / length + curvature * (x / length) ** 2)
     moment    = scale * deflection % derivative(x, x)
     objective = integral((deflection - target_deflection) ** 2 / 2.0_dp, omega)

     beam_laws = omega % unknown('lambda_v' // number) * omega % residual(mass * velocity % derivative(instant) + moment % derivative(x, x) - load) &
          & + omega % unknown('lambda_w' // number) * omega % residual(deflection % derivative(instant) - velocity) &
          & + first % unknown('nu_w' // number) * first % residual(deflection - target_deflection) + first % unknown('nu_v' // number) * first % residual(velocity) &
          & + left % unknown('left_w' // number) * left % residual(deflection % derivative(instant)) + left % unknown('left_s' // number) * left % residual(deflection % derivative(instant, x)) &
          & + right % unknown('right_w' // number) * right % residual(deflection % derivative(instant)) + right % unknown('right_s' // number) * right % residual(deflection % derivative(instant, x))

     beam = objective + beam_laws

     ! The first guess is the deflection to be found, at a constant
     ! stiffness
     guess = omega % residual(deflection - target_deflection) + omega % residual(velocity - target_deflection % derivative(instant))

     second_motion: if (harmonic == 2) then

        second_beam  = beam
        second_guess = guess

     end if second_motion

  end do motions

  print '(a)', ' the stiffness of a beam, s1 and s2'

  levels: do level = 1, 2

     if (allocated(omega % basis)) deallocate(omega % basis)

     allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, level + 1, 3, 0))

     ! The first motion alone, and the two together
     motion_sums: do harmonic = 1, 2

        choice: if (harmonic == 1) then

           problem      = beam
           joined_guess = guess

        else

           problem      = beam + second_beam
           joined_guess = guess + second_guess

        end if choice

        solution = problem % unknowns()
        call problem % minimize(solution, guess = joined_guess)

        amount               = slope % value(solution)
        stationary_values(1) = sum(amount % values())
        amount               = curvature % value(solution)
        stationary_values(2) = sum(amount % values())
        error(:, level, harmonic) = abs(stationary_values - given_design)
        print '(a, i2, a, i2, a, 2f13.9, a, 2es10.2)', '  cells', level + 1, '  motions', harmonic, '    ', stationary_values, '  errors', error(:, level, harmonic)

     end do motion_sums
  end do levels

  if (any(error(:, 2, 1) > 2.0e-4_dp) .or. any(error(:, 2, :) > error(:, 1, :) / 4)) error stop ' FAIL : the stiffness of least misfit'

  ! The bound on s1, and the law that fixes it there, on two cells
  deallocate(omega % basis)
  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 3, 0))

  conditions: do level = 1, 2

     if (level == 1) problem = beam + mu * design % inequality(slope - largest_slope)
     if (level == 2) problem = beam + kappa * design % residual(slope - largest_slope)

     solution = problem % unknowns()
     call problem % minimize(solution, guess = guess)

     if (level == 1) amount = mu % value(solution)
     if (level == 2) amount = kappa % value(solution)

     values               = amount % values()
     multiplier(level)    = values(1)
     amount               = slope % value(solution)
     stationary_values(1) = sum(amount % values())
     amount               = curvature % value(solution)
     stationary_values(2) = sum(amount % values())
     print '(a, 2f13.9, a, es13.5)', merge('  with s1 at most 0.45        ', '  with s1 fixed at 0.45       ', level == 1), stationary_values, '  multiplier', multiplier(level)

     if (abs(stationary_values(1) - largest_slope) > 1.0e-12_dp .or. abs(stationary_values(2) - bounded_curvature) > 2.0e-3_dp) error stop ' FAIL : the bounded stiffness'

  end do conditions

  if (multiplier(1) <= 0.0_dp .or. abs(multiplier(1) - multiplier(2)) > 1.0e-2_dp * multiplier(1)) error stop ' FAIL : the multiplier of the bound'

  ! The least mean stiffness, with its multiplier fixed and then free
  deallocate(omega % basis, objective, joined_guess)
  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 6, 0))

  objective    = integral((1.0_dp + slope / 2.0_dp + curvature / 3.0_dp) / length + rho * ((deflection - target_deflection) ** 2 / 2.0_dp - given_misfit / length), omega)
  joined_guess = guess + design % residual(slope - given_design(1)) + design % residual(curvature - given_design(2)) + design % residual(rho - given_multiplier)
  problem      = objective + beam_laws + kappa * design % residual(rho - given_multiplier)
  former       = problem % unknowns()
  call problem % minimize(former, guess = joined_guess)

  deallocate(solution)
  problem  = objective + beam_laws
  solution = problem % unknowns()
  call problem % minimize(solution, guess = former)

  amount               = slope % value(solution)
  stationary_values(1) = sum(amount % values())
  amount               = curvature % value(solution)
  stationary_values(2) = sum(amount % values())
  amount               = rho % value(solution)
  multiplier(1)        = sum(amount % values())
  print '(a, 2f13.9, a, f12.7, a, f12.6)', '  with the misfit at 1e-4     ', stationary_values, '  mean', 1 + stationary_values(1) / 2 + stationary_values(2) / 3, '  multiplier', multiplier(1)

  if (abs(1 + stationary_values(1) / 2 + stationary_values(2) / 3 - mean_reference(1)) > 1.0e-3_dp) error stop ' FAIL : the least mean stiffness'
  if (abs(multiplier(1) / mean_reference(2) - 1) > 2.0e-2_dp) error stop ' FAIL : the multiplier of the misfit'

  print '(a)', ' PASS : the stiffness of a beam by the contract'

end program euler_bernoulli_beam_optimization
