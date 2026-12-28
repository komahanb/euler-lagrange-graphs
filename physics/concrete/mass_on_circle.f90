!=====================================================================!
! A mass on a circle of the radius l under the gravity g, from rest at
! the angle 1 from the lowest point, stated as two subsystems. The body
! reads the reaction m of the circle, and the closure determines it:
!
!      body       x'' + m x = 0,   y'' + m y + g = 0,
!      closure    (x^2 + y^2 - l^2) / 2 = 0.
!
! The closure is imposed as its second derivative in time, since the
! mass starts on the circle and at rest. Imposed on the position itself,
! an error in the radius would grow by 3 + sqrt(8) from cell to cell, on
! the cubic basis.
!
! Each subsystem is a Lagrangian with an objective of its own: the
! kinetic energy (x'^2 + y'^2) / 2 of the body, and the square of the
! tension, (l m)^2 / 2, both integrated over the time from 0 to 2. The
! mechanism is the sum of the two. The multipliers of the laws of g and
! l are the derivatives of the objective in them, with their signs
! changed.
!
! The same motion in the angle alone, by the method of Runge and Kutta
! on 4000 steps, is what the numbers are compared with.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program mass_on_circle

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_field, continuous_manifold
  use operation_field_functions , only : integral
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: final_time      = 2.0_dp              ! where the line of time ends
  real(dp)                 , parameter           :: first_angle     = 1.0_dp              ! from the lowest point
  real(dp)                 , parameter           :: given_design(2) = [9.81_dp, 1.5_dp]   ! the gravity and the radius
  real(dp)                 , parameter           :: increment       = 1.0e-3_dp           ! of the difference in each
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: positive, omega, first
  class(field)             , allocatable         :: instant, horizontal, height, reaction, gravity, radius, objective, z, amount
  class(field)             , allocatable         :: lambda_horizontal, lambda_height, lambda_circle, nu_horizontal, nu_height, mu_horizontal, mu_height
  class(field)             , allocatable         :: kappa_gravity, kappa_radius, kinetic, tension, circle
  class(lagrangian)        , allocatable         :: body, closure, L
  integer                                        :: level, item, number_range(2), degree
  real(dp)                                       :: error(3), slope_error(2, 3), slope(2), perturbation(2), values(1)

  ! The line of time, and its first instant
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  omega    = positive % slice(positive % inequality(instant - final_time))
  first    = omega % slice(instant)

  ! The unknowns: the motion, the reaction, the design, the multipliers
  horizontal        = omega % unknown('x')
  height            = omega % unknown('y')
  reaction          = omega % unknown('m')
  gravity           = design % unknown('g')
  radius            = design % unknown('l')
  lambda_horizontal = omega % unknown('lambda_x')
  lambda_height     = omega % unknown('lambda_y')
  lambda_circle     = omega % unknown('lambda_m')
  nu_horizontal     = first % unknown('nu_x')
  nu_height         = first % unknown('nu_y')
  mu_horizontal     = first % unknown('mu_x')
  mu_height         = first % unknown('mu_y')
  kappa_gravity     = design % unknown('kappa_g')
  kappa_radius      = design % unknown('kappa_l')

  ! The body, from rest, and the closure
  kinetic = integral((horizontal % derivative(instant) ** 2 + height % derivative(instant) ** 2) / 2.0_dp, omega)
  tension = integral((radius * reaction) ** 2 / 2.0_dp, omega)

  body = kinetic + lambda_horizontal * omega % residual(horizontal % derivative(instant, instant) + reaction * horizontal) &
       & + lambda_height * omega % residual(height % derivative(instant, instant) + reaction * height + gravity) &
       & + nu_horizontal * first % residual(horizontal - radius * sin(first_angle)) + nu_height * first % residual(height + radius * cos(first_angle)) &
       & + mu_horizontal * first % residual(horizontal % derivative(instant)) + mu_height * first % residual(height % derivative(instant))

  circle  = (horizontal ** 2 + height ** 2 - radius ** 2) / 2.0_dp
  closure = tension + lambda_circle * omega % residual(circle % derivative(instant, instant))

  objective = kinetic + tension
  L         = body + closure + kappa_gravity * design % residual(gravity - given_design(1)) + kappa_radius * design % residual(radius - given_design(2))

  slopes: do item = 1, 2

     perturbation       = 0.0_dp
     perturbation(item) = increment
     slope(item)        = (8 * (reference(given_design + perturbation) - reference(given_design - perturbation)) - reference(given_design + 2 * perturbation) + reference(given_design - 2 * perturbation)) / (12 * increment)

  end do slopes

  print '(a, 3es22.14)', ' the mass on a circle, the reference of J and of dJ/d(g, l)', reference(given_design), slope

  degrees: do degree = 3, 5
     levels: do level = 1, 3

        if (allocated(omega % basis)) deallocate(omega % basis)

        allocate(omega % basis, source = polynomial(0.0_dp, final_time, 4 * 2 ** level, degree, 0))
        z = L % unknowns()

        ! The minimization starts from the mass at rest where it is
        select type (z)
        class is (continuous_field)

           number_range                                 = z % assembly % numbers('x(t)')
           z % numbers(number_range(1):number_range(2)) = given_design(2) * sin(first_angle)
           z % numbers(number_range(1) + 1:number_range(2):degree - 1) = 0.0_dp
           number_range                                 = z % assembly % numbers('y(t)')
           z % numbers(number_range(1):number_range(2)) = -given_design(2) * cos(first_angle)
           z % numbers(number_range(1) + 1:number_range(2):degree - 1) = 0.0_dp
           number_range                                 = z % assembly % numbers('m(t)')
           z % numbers(number_range(1):number_range(2)) = given_design(1) * cos(first_angle) / given_design(2)

        end select

        call L % minimize(z)

        amount = objective % value(z)
        values = amount % values()
        error(level)          = abs(values(1) - reference(given_design))
        amount                = kappa_gravity % value(z)
        values                = amount % values()
        slope_error(1, level) = abs(-values(1) - slope(1))
        amount                = kappa_radius % value(z)
        values                = amount % values()
        slope_error(2, level) = abs(-values(1) - slope(2))

     end do levels

     print '(a, i2, 3es10.2, a, 3es10.2, a, 3es10.2)', '  degree', degree, error, '  |', slope_error(1, :), '  |', slope_error(2, :)

     ! The errors fall with the length of a cell to the power of twice
     ! the degree less 1, until they are at the rounding of the solve
     if (any(log([error(2), slope_error(:, 2)] / [error(3), slope_error(:, 3)]) / log(2.0_dp) < 2 * (degree - 1) - 0.4_dp &
          & .and. [error(3), slope_error(:, 3)] > 5.0e-9_dp)) error stop ' FAIL : the orders of the mass on a circle'

  end do degrees

  print '(a)', ' PASS : the mass on a circle by the contract'

contains

  !=====================================================================!
  ! The objective by the angle of the mass, its rate and the integral,
  ! at a gravity and a radius.
  !=====================================================================!

  pure real(dp) function reference(design_values)

    real(dp), intent(in) :: design_values(2)
    integer , parameter  :: num_steps       = 4000                                   ! of equal length
    real(dp), parameter  :: stage_time(4)   = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp]       ! of a step, where a stage is
    real(dp), parameter  :: stage_weight(4) = [1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp] / 6   ! of a stage
    real(dp)             :: state(3), stage_state(3), stage_slope(3), step_slope(3)
    integer              :: step_number, stage

    state = [first_angle, 0.0_dp, 0.0_dp]

    steps: do step_number = 1, num_steps

       stage_slope = 0.0_dp
       step_slope  = 0.0_dp

       stages: do stage = 1, 4

          stage_state = state + stage_time(stage) * final_time / num_steps * stage_slope
          stage_slope = [stage_state(2), -design_values(1) / design_values(2) * sin(stage_state(1)), ((design_values(2) * stage_state(2)) ** 2 + (design_values(1) * cos(stage_state(1)) + design_values(2) * stage_state(2) ** 2) ** 2) / 2]
          step_slope  = step_slope + stage_weight(stage) * stage_slope

       end do stages

       state = state + final_time / num_steps * step_slope

    end do steps

    reference = state(3)

  end function reference

end program mass_on_circle
