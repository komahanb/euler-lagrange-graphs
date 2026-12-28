!=====================================================================!
! A forced oscillator, whose law reads the time t:
!
!      u'' + u = sin(w t),   u(0) = 0,   u'(0) = 0.
!
! The line of time is from 0 to 6, and w = 2.5. Two objectives are
! integrated: u ** 2, and u sin(w t), which reads t itself. The
! multiplier of the law of w is the derivative of the objective in w,
! with its sign changed.
!
! The motion is (sin(w t) - w sin(t)) / (1 - w ** 2), so that both
! objectives, and their derivatives, are known exactly.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program forced_oscillator

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, field_sine => sin
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: final_time = 6.0_dp      ! where the line of time ends
  real(dp)                 , parameter           :: forcing    = 2.5_dp      ! the frequency w
  real(dp)                 , parameter           :: increment  = 1.0e-3_dp   ! of the difference in w
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: positive, omega, first
  class(field)             , allocatable         :: instant, u, frequency, lambda, nu, mu, kappa, objective, solution, amount
  class(lagrangian)        , allocatable         :: problem
  integer                                        :: choice, degree, level
  real(dp)                                       :: error(3), slope_error(3), slope, values(1)

  ! The line of time, and its first instant
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  omega    = positive % slice(positive % inequality(instant - final_time))
  first    = omega % slice(instant)

  ! The unknowns: the motion, the frequency, and the multipliers
  u         = omega % unknown('u')
  frequency = design % unknown('w')
  lambda    = omega % unknown('lambda')
  nu        = first % unknown('nu')
  mu        = first % unknown('mu')
  kappa     = design % unknown('kappa')

  print '(a)', ' forced oscillator, the errors of the objective and of its derivative in the frequency'

  objectives: do choice = 1, 2

     if (choice == 1) objective = integral(u ** 2, omega)
     if (choice == 2) objective = integral(u * field_sine(frequency * instant), omega)

     problem = objective + lambda * omega % residual(u % derivative(instant, instant) + u - field_sine(frequency * instant)) &
          & + nu * first % residual(u) + mu * first % residual(u % derivative(instant)) + kappa * design % residual(frequency - forcing)

     slope = (8 * (exact(choice, forcing + increment) - exact(choice, forcing - increment)) - exact(choice, forcing + 2 * increment) + exact(choice, forcing - 2 * increment)) / (12 * increment)

     degrees: do degree = 3, 5
        levels: do level = 1, 3

           if (allocated(omega % basis)) deallocate(omega % basis)

           allocate(omega % basis, source = polynomial(0.0_dp, final_time, 4 * 2 ** level, degree, 0))
           solution = problem % unknowns()
           call problem % minimize(solution)

           amount = objective % value(solution)
           values = amount % values()
           error(level)       = abs(values(1) - exact(choice, forcing))
           amount             = kappa % value(solution)
           values             = amount % values()
           slope_error(level) = abs(-values(1) - slope)

        end do levels

        print '(a, i2, a, i2, 2(3es10.2, a, f5.2, a))', '  objective', choice, ', degree', degree, error, ' order', &
             & log(error(2) / error(3)) / log(2.0_dp), '  |', slope_error, ' order', log(slope_error(2) / slope_error(3)) / log(2.0_dp), ''

        if (any(error(2:) >= error(:2)) .or. any(slope_error(2:) >= slope_error(:2))) error stop ' FAIL : an error that does not fall'

        ! The errors fall with the length of a cell to the power of
        ! twice the degree less one. The exact slope is itself a
        ! difference, known to about 1e-10
        if (log(error(2) / error(3)) / log(2.0_dp) < 2 * (degree - 1) - 0.2_dp) error stop ' FAIL : the order of the objective'

        if (log(slope_error(2) / slope_error(3)) / log(2.0_dp) < 2 * (degree - 1) - 0.2_dp .and. slope_error(3) > 1.0e-9_dp) &
             & error stop ' FAIL : the order of its derivative'

     end do degrees
  end do objectives

  print '(a)', ' PASS : the forced oscillator by the contract'

contains

  !=====================================================================!
  ! The objective of the exact motion at a frequency. The motion is a
  ! forced part, sin(w t), and a free part, sin(t), so the objective is
  ! made of the integrals of their squares and of their product.
  !=====================================================================!

  pure real(dp) function exact(choice, frequency_value)

    integer , intent(in) :: choice
    real(dp), intent(in) :: frequency_value
    real(dp)             :: forced_square, free_square, forced_free_product

    forced_square       = final_time / 2 - sin(2 * frequency_value * final_time) / (4 * frequency_value)
    free_square         = final_time / 2 - sin(2 * final_time) / 4
    forced_free_product = sin((frequency_value - 1) * final_time) / (2 * (frequency_value - 1)) - sin((frequency_value + 1) * final_time) / (2 * (frequency_value + 1))

    square: if (choice == 1) then
       exact = (forced_square - 2 * frequency_value * forced_free_product + frequency_value ** 2 * free_square) / (1 - frequency_value ** 2) ** 2
    else
       exact = (forced_square - frequency_value * forced_free_product) / (1 - frequency_value ** 2)
    end if square

  end function exact

end program forced_oscillator
