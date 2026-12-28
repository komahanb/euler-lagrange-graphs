!=====================================================================!
! The thickness of a cantilever, a design at every place. The sheet is
! 2 long and 1 deep, fixed at its left end, in plane stress, and may be
! as thick as 1. Its load acts downwards or upwards alike, and most of
! it near the right end. Half of the greatest volume is to be used, so
! that the work of the load is the least.
!
! The work of the load at rest is the greatest value, over the
! displacements, of twice the work less the energy of the strain. So
! this difference is the objective, stationary in the displacements and
! in the thickness together, and equilibrium needs no law of its own.
!
! The thickness stays between 0 and 1. An inequality at every place is
! refused, so the thickness is a function of a free field:
!
!      thickness = 1 / (1 + exp(-free)).
!
! The logarithms of its distances from 0 and from 1 are taken off the
! objective, times a margin. The margin is lowered from 1 to 0.01,
! each time from the solution before. The margin leaves the sheet
! without holes: at 0.01 the least thickness is 0.04, and the work is
! about one per cent above that at the margin 0.001.
!
! The stiffness is proportional to the thickness, and the problem has
! one answer. The cube of a density in its place, which drives the
! density to 0 or to 1, is not here: as its margin was lowered, Newton
! ended with an error of the arithmetic.
!
! The region has the area 1, so the multiplier of the law of the volume
! is the rate at which the least work falls as the volume grows. The
! depth is symmetric about its middle, so the upper half is computed.
!
! The reference is a separate computation, on elements that are finer
! at the fixed end, with the thickness found at each point and not as a
! polynomial. The largest relative error is 7e-3 with the degree 4,
! 3e-3 with 5, which is used here, and 2e-3 with 6.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program cantilever_sheet

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, exponential => exp, logarithm => log
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: length          = 2.0_dp                      ! of the sheet
  real(dp)                 , parameter           :: half_depth      = 0.5_dp                      ! above the middle
  real(dp)                 , parameter           :: ratio           = 0.3_dp                      ! of Poisson, and the modulus of Young is 1
  real(dp)                 , parameter           :: least_stiffness = 1.0e-3_dp                   ! where the thickness is 0
  real(dp)                 , parameter           :: volume_fraction = 0.5_dp                      ! of the greatest volume
  real(dp)                 , parameter           :: load            = 0.1_dp                      ! on the upper half
  real(dp)                 , parameter           :: margin(3)       = [1.0_dp, 0.1_dp, 0.01_dp]   ! the weight of the logarithms
  type(continuous_manifold)                      :: across, upwards, design
  class(manifold)          , allocatable, target :: ahead, span, above, rise, plane, fixed_end, middle
  class(field)             , allocatable         :: x, y, u, v, free, thickness, strain_energy, load_work, distances
  class(field)             , allocatable         :: objective, solution, amount, former, volume_multiplier
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: level
  real(dp)                                       :: stationary_values(2), reference(2, 3)

  ! The work of the load and the multiplier, at each margin
  reference(:, 1) = [0.205265147_dp, 0.358672428_dp]
  reference(:, 2) = [0.172132495_dp, 0.240981996_dp]
  reference(:, 3) = [0.157890866_dp, 0.215722070_dp]

  ! The upper half of the sheet, its fixed end and its middle
  x         = across % coordinate('x')
  ahead     = across % slice(across % inequality(-x))
  span      = ahead % slice(ahead % inequality(x - length))
  y         = upwards % coordinate('y')
  above     = upwards % slice(upwards % inequality(-y))
  rise      = above % slice(above % inequality(y - half_depth))
  plane     = span * rise
  fixed_end = plane % slice(x)
  middle    = plane % slice(y)

  allocate(plane % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 5, 0))

  ! The displacements and the thickness
  u                 = plane % unknown('u')
  v                 = plane % unknown('v')
  free              = plane % unknown('free')
  volume_multiplier = design % unknown('volume_multiplier')
  thickness         = 1.0_dp / (1.0_dp + exponential(-1.0_dp * free))
  distances         = -1.0_dp * free - 2.0_dp * logarithm(1.0_dp + exponential(-1.0_dp * free))

  ! The energy of the strain, and the work of the load, which grows as
  ! the fourth power of x and is greatest at the middle
  strain_energy = (least_stiffness + (1.0_dp - least_stiffness) * thickness) / (1.0_dp - ratio ** 2) &
       & * (u % derivative(x) ** 2 + v % derivative(y) ** 2 + 2 * ratio * u % derivative(x) * v % derivative(y) &
       & + (1.0_dp - ratio) / 2 * (u % derivative(y) + v % derivative(x)) ** 2)
  load_work = 7.5_dp * load / length * (1.0_dp - (y / half_depth) ** 2) * (x / length) ** 4 * v

  ! The volume, the fixed end, and the middle, which does not stretch.
  ! The corner is in the law of the fixed end, so that of the middle is
  ! differentiated in x
  laws = volume_multiplier * plane % residual(thickness - volume_fraction)
  call laws % add(fixed_end % unknown('fixed_u') * fixed_end % residual(u))
  call laws % add(fixed_end % unknown('fixed_v') * fixed_end % residual(v))
  call laws % add(middle % unknown('middle_u') * middle % residual(u % derivative(x)))

  ! The first guess is a sheet of the thickness 1 / 2, at rest
  former = plane % residual(free)

  margins: do level = 1, 3

     if (allocated(objective)) deallocate(objective, problem, solution)

     objective = integral(2.0_dp * load_work - strain_energy - margin(level) * distances, plane)
     problem   = objective + laws
     solution  = problem % unknowns()
     call problem % minimize(solution, guess = former)

     deallocate(former, objective)
     allocate(former, source = solution)

     objective            = integral(load_work, plane)
     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())
     amount               = volume_multiplier % value(solution)
     stationary_values(2) = sum(amount % values())

     print '(a, f6.2, a, 2f14.9, a, 2es10.2)', ' cantilever, margin', margin(level), '   work and multiplier', stationary_values, '   relative errors', abs(stationary_values / reference(:, level) - 1.0_dp)

     if (any(abs(stationary_values / reference(:, level) - 1.0_dp) > 5.0e-3_dp)) error stop ' FAIL : the thickness of the cantilever'

  end do margins

  print '(a)', ' PASS : the thickness of the cantilever by the contract'

end program cantilever_sheet
