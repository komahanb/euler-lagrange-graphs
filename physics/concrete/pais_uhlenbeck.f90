!=====================================================================!
! The oscillator of Pais and Uhlenbeck, of the fourth order in time:
!
!      u'''' + (a^2 + b^2) u'' + a^2 b^2 u = 0,
!      u(0) = 1,   u'(0) = u''(0) = u'''(0) = 0.
!
! The law is the partial in u of the density of the action:
!
!      (u''^2 - (a^2 + b^2) u'^2 + a^2 b^2 u^2) / 2.
!
! The line of time is from 0 to 2 pi, the frequencies are a = 1 and
! b = 3, and the objective is the integral of u ** 2 / 2. The
! multipliers of the laws of a and b are the derivatives of the
! objective in them, with their signs changed.
!
! The motion is (b^2 cos(a t) - a^2 cos(b t)) / (b^2 - a^2), so that the
! objective, and its derivatives, are known exactly.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program pais_uhlenbeck

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: final_time   = 2 * acos(-1.0_dp)   ! where the line of time ends
  real(dp)                 , parameter           :: frequency(2) = [1.0_dp, 3.0_dp]    ! a and b
  real(dp)                 , parameter           :: increment    = 1.0e-3_dp           ! of the difference in a and in b
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: positive, omega, first
  class(field)             , allocatable         :: instant, u, slow_frequency, fast_frequency, lambda, nu_value, nu_slope, nu_curvature, nu_third, kappa_slow, kappa_fast, density, objective, solution, amount
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: degree, level, item
  real(dp)                                       :: error(3), slope_error(2, 3), slope(2), perturbation(2), values(1)

  ! The line of time, and its first instant
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  omega    = positive % slice(positive % inequality(instant - final_time))
  first    = omega % slice(instant)

  ! The unknowns: the motion, the frequencies, and the multipliers
  u              = omega % unknown('u')
  slow_frequency = design % unknown('a')
  fast_frequency = design % unknown('b')
  lambda         = omega % unknown('lambda')
  nu_value       = first % unknown('nu_value')
  nu_slope       = first % unknown('nu_slope')
  nu_curvature   = first % unknown('nu_curvature')
  nu_third       = first % unknown('nu_third')
  kappa_slow     = design % unknown('kappa_slow')
  kappa_fast     = design % unknown('kappa_fast')

  density   = (u % derivative(instant, instant) ** 2 - (slow_frequency ** 2 + fast_frequency ** 2) * u % derivative(instant) ** 2 + slow_frequency ** 2 * fast_frequency ** 2 * u ** 2) / 2.0_dp
  objective = integral(u ** 2 / 2.0_dp, omega)

  problem = objective + lambda * omega % residual(density % partial(u)) &
       & + nu_value * first % residual(u - 1.0_dp) + nu_slope * first % residual(u % derivative(instant)) &
       & + nu_curvature * first % residual(u % derivative(instant, instant)) + nu_third * first % residual(u % derivative(instant, instant, instant)) &
       & + kappa_slow * design % residual(slow_frequency - frequency(1)) + kappa_fast * design % residual(fast_frequency - frequency(2))

  slopes: do item = 1, 2

     perturbation       = 0.0_dp
     perturbation(item) = increment
     slope(item)        = (8 * (exact(frequency + perturbation) - exact(frequency - perturbation)) - exact(frequency + 2 * perturbation) + exact(frequency - 2 * perturbation)) / (12 * increment)

  end do slopes

  print '(a)', ' Pais and Uhlenbeck, the errors of the objective and of its derivatives in the frequencies'

  degrees: do degree = 7, 8
     levels: do level = 1, 3

        if (allocated(omega % basis)) deallocate(omega % basis)

        allocate(omega % basis, source = polynomial(0.0_dp, final_time, 2 * 2 ** level, degree, 0))
        solution = problem % unknowns()
        call problem % minimize(solution)

        amount = objective % value(solution)
        values = amount % values()
        error(level)          = abs(values(1) - exact(frequency))
        amount                = kappa_slow % value(solution)
        values                = amount % values()
        slope_error(1, level) = abs(-values(1) - slope(1))
        amount                = kappa_fast % value(solution)
        values                = amount % values()
        slope_error(2, level) = abs(-values(1) - slope(2))

     end do levels

     print '(a, i2, 3es10.2, a, 3es10.2, a, 3es10.2)', '  degree', degree, error, '  |', slope_error(1, :), '  |', slope_error(2, :)

     ! The errors fall with the length of a cell to the power of twice
     ! the degree less 3, until they are at the rounding of the solve
     if (any(log([error(2), slope_error(:, 2)] / [error(3), slope_error(:, 3)]) / log(2.0_dp) < 2 * (degree - 3) - 0.4_dp &
          & .and. [error(3), slope_error(:, 3)] > 5.0e-9_dp)) error stop ' FAIL : the orders of Pais and Uhlenbeck'

  end do degrees

  print '(a)', ' PASS : the oscillator of Pais and Uhlenbeck by the contract'

contains

  !=====================================================================!
  ! The objective of the exact motion at two frequencies. The motion is
  ! a sum of two modes, cos(a t) and cos(b t), so the objective is made
  ! of the integrals of their squares and of their product.
  !=====================================================================!

  pure real(dp) function exact(frequencies)

    real(dp), intent(in) :: frequencies(2)
    real(dp)             :: mode_square(2), mode_product

    mode_square  = final_time / 2 + sin(2 * frequencies * final_time) / (4 * frequencies)
    mode_product = sin((frequencies(2) - frequencies(1)) * final_time) / (2 * (frequencies(2) - frequencies(1))) + sin((frequencies(2) + frequencies(1)) * final_time) / (2 * (frequencies(2) + frequencies(1)))
    exact        = (frequencies(2) ** 4 * mode_square(1) - 2 * product(frequencies ** 2) * mode_product + frequencies(1) ** 4 * mode_square(2)) / (2 * (frequencies(2) ** 2 - frequencies(1) ** 2) ** 2)

  end function exact

end program pais_uhlenbeck
