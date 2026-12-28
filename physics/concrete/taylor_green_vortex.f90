!=====================================================================!
! The decay of vortices in a plane, by the viscosity. The flow repeats
! itself after the length 2 pi in x and in y. The lines x = 0, x = pi,
! y = 0 and y = pi are mirrors of the flow, which does not cross them,
! so the square between them has the whole flow.
!
! The flow is stated by its stream function, whose derivatives are the
! velocity, and by its vorticity:
!
!      u = stream_y,   v = -stream_x,
!      vorticity' + u vorticity_x + v vorticity_y
!                 = viscosity (vorticity_xx + vorticity_yy),
!      stream_xx + stream_yy + vorticity = 0.
!
! A prime is a derivative in time. The velocity conserves the volume
! with every stream function, and the pressure is not in the equations,
! since they are the curl of those of the momentum. On the mirrors the
! stream function and the vorticity are zero.
!
! The flow starts from two stream functions in turn:
!
!      sin x sin y                         the vortex of Taylor and
!                                          Green, which keeps its shape
!                                          and decays;
!      sin x sin y + sin(2 x) sin(y) / 2   whose vorticity is carried
!                                          by the velocity.
!
! The objective is the integral of vorticity ** 2 / 2 over the square
! and the time from 0 to 1. The multiplier of the law that fixes the
! viscosity is, with its sign changed, the derivative of the objective
! in it.
!
! The first reference is exact. The second is a separate computation,
! by 12 sines in x and in y, which 16 sines do not change to 12 digits.
!
! The basis is one cell of the degree 5, since the flow is smooth. The
! relative errors of the objective are 7e-5 and 8e-4, and 4e-6 and
! 2e-4 with the degree 6, which takes three times as long.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program taylor_green_vortex

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: side            = acos(-1.0_dp)              ! of the square between the mirrors
  real(dp)                 , parameter           :: given_viscosity = 0.05_dp                    ! which the law fixes
  real(dp)                 , parameter           :: decay           = 4.0_dp * given_viscosity   ! the rate of vorticity ** 2, of the first flow
  real(dp)                 , parameter           :: amplitude(2)    = [0.0_dp, 0.5_dp]           ! of the second sine of each start
  real(dp)                 , parameter           :: bound(2)        = [2.0e-3_dp, 1.0e-2_dp]     ! on the relative errors
  type(continuous_manifold)                      :: time, width, height, design
  class(manifold)          , allocatable, target :: positive, duration, beyond, breadth, above, rise, omega, first, left, right, bottom, top
  class(field)             , allocatable         :: instant, x, y, stream, vorticity, viscosity, start, spin, objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: vortex
  real(dp)                                       :: reference(2, 2), stationary_values(2)

  ! The objective of each flow, and its derivative in the viscosity
  reference(1, 1) = side ** 2 / 2 * (1.0_dp - exp(-decay)) / decay
  reference(2, 1) = 2 * side ** 2 * (exp(-decay) * (1.0_dp + decay) - 1.0_dp) / decay ** 2
  reference(:, 2) = [10.5359683728_dp, -36.4926702175_dp]

  ! The time, the square, their product, its first instant and mirrors
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  duration = positive % slice(positive % inequality(instant - 1.0_dp))
  x        = width % coordinate('x')
  beyond   = width % slice(width % inequality(-x))
  breadth  = beyond % slice(beyond % inequality(x - side))
  y        = height % coordinate('y')
  above    = height % slice(height % inequality(-y))
  rise     = above % slice(above % inequality(y - side))
  omega    = duration * breadth * rise
  first    = omega % slice(instant)
  left     = omega % slice(x)
  right    = omega % slice(x - side)
  bottom   = omega % slice(y)
  top      = omega % slice(y - side)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 1, 5, 0))

  stream    = omega % unknown('stream')
  vorticity = omega % unknown('vorticity')
  viscosity = design % unknown('viscosity')
  objective = integral(vorticity ** 2 / 2.0_dp, omega)

  vortices: do vortex = 1, 2

     if (allocated(laws)) deallocate(laws, problem, solution, rest, multiplier)

     start = sine(x) * sine(y) + amplitude(vortex) * sine(2.0_dp * x) * sine(y)
     spin  = -1.0_dp * (start % derivative(x, x) + start % derivative(y, y))

     ! The viscosity, the two equations and the first instant
     laws = design % unknown('kappa') * design % residual(viscosity - given_viscosity)
     call laws % add(omega % unknown('lambda_vorticity') * omega % residual(vorticity % derivative(instant) &
          & + stream % derivative(y) * vorticity % derivative(x) - stream % derivative(x) * vorticity % derivative(y) &
          & - viscosity * (vorticity % derivative(x, x) + vorticity % derivative(y, y))))
     call laws % add(omega % unknown('lambda_stream') * omega % residual(stream % derivative(x, x) + stream % derivative(y, y) + vorticity))
     call laws % add(first % unknown('nu') * first % residual(vorticity - spin))

     ! The mirrors. The corners are in the laws of the bottom and the
     ! top, so those of the left and the right are differentiated in y,
     ! and the first instant is in the law above, so those of the
     ! vorticity are differentiated in time
     call laws % add(bottom % unknown('bottom_stream') * bottom % residual(stream))
     call laws % add(top % unknown('top_stream') * top % residual(stream))
     call laws % add(left % unknown('left_stream') * left % residual(stream % derivative(y, y)))
     call laws % add(right % unknown('right_stream') * right % residual(stream % derivative(y, y)))
     call laws % add(bottom % unknown('bottom_vorticity') * bottom % residual(vorticity % derivative(instant)))
     call laws % add(top % unknown('top_vorticity') * top % residual(vorticity % derivative(instant)))
     call laws % add(left % unknown('left_vorticity') * left % residual(vorticity % derivative(instant, y, y)))
     call laws % add(right % unknown('right_vorticity') * right % residual(vorticity % derivative(instant, y, y)))

     ! The first guess is the start, at every instant
     rest = design % residual(viscosity - given_viscosity)
     call rest % add(omega % residual(stream - start))
     call rest % add(omega % residual(vorticity - spin))

     problem  = objective + laws
     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())
     multiplier           = design % unknown('kappa')
     amount               = multiplier % value(solution)
     stationary_values(2) = -sum(amount % values())

     print '(a, i2, a, 2f14.8, a, 2es10.2)', ' vortices, start', vortex, '    ', stationary_values, '   relative errors', abs(stationary_values / reference(:, vortex) - 1.0_dp)

     if (any(abs(stationary_values / reference(:, vortex) - 1.0_dp) > bound)) error stop ' FAIL : the vortices of Taylor and Green'

  end do vortices

  print '(a)', ' PASS : the vortices of Taylor and Green by the contract'

end program taylor_green_vortex
