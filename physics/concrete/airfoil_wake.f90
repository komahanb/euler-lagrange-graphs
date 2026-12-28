!=====================================================================!
! A thin section of an airfoil on a spring in a stream of air, and the
! wake that it sheds. The section is turned by a small angle, and its
! plunge, positive downward, obeys:
!
!      plunge'' + mobility (stiffness plunge + speed circulation) = 0.
!
! A prime is a derivative in time, and speed * circulation is the
! lift. The mobility is the inverse of the mass, so a section that does
! not plunge is the one whose mobility is zero.
!
! Each change of the circulation leaves the trailing edge as a vortex
! that travels with the air. The wake turns the air at the section:
!
!      circulation = pi chord (speed angle + plunge')
!          + the integral over the wake, in the distance a, of
!            (chord / 2) shed_a / (chord / 4 + a).
!
! Here shed is the circulation that the section had when the air now at
! the distance a left its edge. In the distance, shed has a kink where
! the wake ends. In the time, the circulation has a singular point a
! little before the start, at -chord / (4 speed), where the wake would
! end on the point a quarter of the chord before the edge. So the time
! is taken by its stage, and the place in the wake by the ratio that
! gives the stage at which its air left:
!
!      t = chord / 4 (exp(stage) - 1)
!      a = speed chord / 4 (exp(stage) - exp(stage (1 - ratio))).
!
! These are for a speed near 1, which fixes the stages alone. In the
! stage and the ratio, shed is smooth, and it travels by:
!
!      stage shed_stage + (1 - ratio) shed_ratio = 0.
!
! The section turns by sin(t) / 10 from rest. The objective is the
! integral of circulation ** 2 / 2 over the time from 0 to 4. The
! multiplier of the law that fixes the speed is, with its sign changed,
! the derivative of the objective in it.
!
! The reference is a separate computation, by polynomials of the degree
! 36 in time and with no field for the wake, whose integral is taken
! over the instants at which its air was shed.
!
! The basis has 4 cells of the degree 6 in each coordinate, and the
! relative errors are 3e-6 to 4e-5.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program airfoil_wake

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, exponential => exp, sine => sin
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn       = acos(-1.0_dp)          ! pi
  real(dp)                 , parameter           :: chord           = 1.0_dp                 ! of the section
  real(dp)                 , parameter           :: stiffness       = 2.0_dp                 ! of the spring
  real(dp)                 , parameter           :: amplitude       = 0.1_dp                 ! of the angle
  real(dp)                 , parameter           :: final_time      = 4.0_dp                 ! of the motion
  real(dp)                 , parameter           :: given_speed     = 1.0_dp                 ! which the law fixes
  real(dp)                 , parameter           :: mobility(2)     = [0.0_dp, 0.5_dp]       ! of the section that is locked, and of the free one
  character(len=*)         , parameter           :: section_name(2) = ['locked', 'free  ']   ! as printed
  type(continuous_manifold)                      :: time, stretch, design
  class(manifold)          , allocatable, target :: duration, wake, omega, first, edge, start
  class(field)             , allocatable         :: stage, ratio, instant, pace, distance, shed, circulation, plunge, velocity, speed, upwash, inflow
  class(field)             , allocatable         :: objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: section
  real(dp)                                       :: reference(2, 2), stationary_values(2)

  ! The objective of each section, and its derivative in the speed
  reference(:, 1) = [0.0381552321340_dp, 0.0925778860035_dp]
  reference(:, 2) = [0.0113236152133_dp, 0.0148320548213_dp]

  ! The time and the wake, their product, its first instant and its edge
  stage    = time % coordinate('stage')
  duration = time % slice(time % inequality(-stage) + time % inequality(stage - log(1.0_dp + 4 * final_time / chord)))
  ratio    = stretch % coordinate('ratio')
  wake     = stretch % slice(stretch % inequality(-ratio) + stretch % inequality(ratio - 1.0_dp))
  omega    = duration * wake
  first    = omega % slice(stage)
  edge     = omega % slice(ratio)
  start    = duration % slice(stage)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 6, 0))

  shed        = omega % unknown('shed')
  circulation = duration % unknown('circulation')
  plunge      = duration % unknown('plunge')
  velocity    = duration % unknown('velocity')
  speed       = design % unknown('speed')
  rest        = design % residual(speed - given_speed)

  ! The time and its derivative in the stage, and the place in the wake
  instant   = chord / 4 * (exponential(stage) - 1.0_dp)
  pace      = chord / 4 * exponential(stage)
  distance  = chord / 4 * speed * (exponential(stage) - exponential(stage * (1.0_dp - ratio)))
  objective = integral(pace * circulation ** 2 / 2.0_dp, omega)

  ! What turns the air at the section: its own motion, and the wake
  upwash = half_turn * chord * (speed * amplitude * sine(instant) + velocity)
  inflow = chord / 2 * shed % derivative(ratio) / (chord / 4 + distance)

  sections: do section = 1, 2

     if (allocated(laws)) deallocate(laws, problem, solution, multiplier)

     laws = design % unknown('kappa') * design % residual(speed - given_speed)

     ! The wake, which leaves the edge with the circulation of the
     ! section and has no length at the first instant
     call laws % add(omega % unknown('lambda_shed') * omega % residual(stage * shed % derivative(stage) + (1.0_dp - ratio) * shed % derivative(ratio)))
     call laws % add(edge % unknown('edge_shed') * edge % residual(shed - circulation))
     call laws % add(first % unknown('first_shed') * first % residual(shed % derivative(ratio)))

     ! The section
     call laws % add(duration % unknown('lambda_circulation') * omega % residual(circulation - upwash - inflow))
     call laws % add(duration % unknown('lambda_plunge') * duration % residual(plunge % derivative(stage) - pace * velocity))
     call laws % add(duration % unknown('lambda_velocity') * duration % residual(velocity % derivative(stage) + pace * mobility(section) * (stiffness * plunge + speed * circulation)))
     call laws % add(start % unknown('first_plunge') * start % residual(plunge))
     call laws % add(start % unknown('first_velocity') * start % residual(velocity))

     problem  = objective + laws
     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())
     multiplier           = design % unknown('kappa')
     amount               = multiplier % value(solution)
     stationary_values(2) = -sum(amount % values())

     print '(a, a, 2f16.11, a, 2es10.2)', ' airfoil and its wake, ', section_name(section), stationary_values, '   relative errors', abs(stationary_values / reference(:, section) - 1.0_dp)

     if (any(abs(stationary_values / reference(:, section) - 1.0_dp) > 1.0e-4_dp)) error stop ' FAIL : the airfoil and its wake'

  end do sections

  print '(a)', ' PASS : the airfoil and its wake by the contract'

end program airfoil_wake
