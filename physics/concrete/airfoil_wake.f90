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
! the wake ends. The wake has the length speed * t at the instant t, so
! the place is taken as the share of that length, a = speed t share. In
! the share, shed is smooth, and it travels by:
!
!      t shed_t + (1 - share) shed_share = 0.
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
! The basis has 4 cells of the degree 6 in each coordinate. The
! relative errors are 2e-4 to 5e-4, and with the degree 4 up to 2e-3.
! They come from the wake beside the edge, where the integrand changes
! within a quarter of the chord.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program airfoil_wake

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn       = acos(-1.0_dp)          ! pi
  real(dp)                 , parameter           :: chord           = 1.0_dp                 ! of the section
  real(dp)                 , parameter           :: stiffness       = 2.0_dp                 ! of the spring
  real(dp)                 , parameter           :: amplitude       = 0.1_dp                 ! of the angle
  real(dp)                 , parameter           :: given_speed     = 1.0_dp                 ! which the law fixes
  real(dp)                 , parameter           :: mobility(2)     = [0.0_dp, 0.5_dp]       ! of the section that is locked, and of the free one
  character(len=*)         , parameter           :: section_name(2) = ['locked', 'free  ']   ! as printed
  type(continuous_manifold)                      :: time, stretch, design
  class(manifold)          , allocatable, target :: positive, duration, beyond, wake, omega, first, edge, start
  class(field)             , allocatable         :: instant, share, shed, circulation, plunge, velocity, speed, upwash, inflow
  class(field)             , allocatable         :: objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: section
  real(dp)                                       :: reference(2, 2), stationary_values(2)

  ! The objective of each section, and its derivative in the speed
  reference(:, 1) = [0.0381552321340_dp, 0.0925778860035_dp]
  reference(:, 2) = [0.0113236152133_dp, 0.0148320548213_dp]

  ! The time and the wake, their product, its first instant and its edge
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  duration = positive % slice(positive % inequality(instant - 4.0_dp))
  share    = stretch % coordinate('share')
  beyond   = stretch % slice(stretch % inequality(-share))
  wake     = beyond % slice(beyond % inequality(share - 1.0_dp))
  omega    = duration * wake
  first    = omega % slice(instant)
  edge     = omega % slice(share)
  start    = duration % slice(instant)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 4, 6, 0))

  shed        = omega % unknown('shed')
  circulation = duration % unknown('circulation')
  plunge      = duration % unknown('plunge')
  velocity    = duration % unknown('velocity')
  speed       = design % unknown('speed')
  objective   = integral(circulation ** 2 / 2.0_dp, omega)
  rest        = design % residual(speed - given_speed)

  ! What turns the air at the section: its own motion, and the wake
  upwash = half_turn * chord * (speed * amplitude * sine(instant) + velocity)
  inflow = chord / 2 * shed % derivative(share) / (chord / 4 + speed * instant * share)

  sections: do section = 1, 2

     if (allocated(laws)) deallocate(laws, problem, solution, multiplier)

     laws = design % unknown('kappa') * design % residual(speed - given_speed)

     ! The wake, which leaves the edge with the circulation of the
     ! section and has no length at the first instant
     call laws % add(omega % unknown('lambda_shed') * omega % residual(instant * shed % derivative(instant) + (1.0_dp - share) * shed % derivative(share)))
     call laws % add(edge % unknown('edge_shed') * edge % residual(shed - circulation))
     call laws % add(first % unknown('first_shed') * first % residual(shed % derivative(share)))

     ! The section
     call laws % add(duration % unknown('lambda_circulation') * omega % residual(circulation - upwash - inflow))
     call laws % add(duration % unknown('lambda_plunge') * duration % residual(plunge % derivative(instant) - velocity))
     call laws % add(duration % unknown('lambda_velocity') * duration % residual(velocity % derivative(instant) + mobility(section) * (stiffness * plunge + speed * circulation)))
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

     if (any(abs(stationary_values / reference(:, section) - 1.0_dp) > 1.0e-3_dp)) error stop ' FAIL : the airfoil and its wake'

  end do sections

  print '(a)', ' PASS : the airfoil and its wake by the contract'

end program airfoil_wake
