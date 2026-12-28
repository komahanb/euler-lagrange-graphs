!=====================================================================!
! Three rigid bars that swing: the first hangs on a ball joint, and
! each of the others on a hinge at the end of the one before it. They
! have the masses 1, 2 and 3 and the lengths 1, 2 and 3, and are 0.1
! wide and thick. At the start they lie in one line and turn about the
! vertical at the rate 1. Gravity then pulls them down.
!
! The five angles are the unknowns: three turns of the first bar, about
! the vertical, about its hinge axis and about itself, and one of each
! hinge. The place of every particle is written by them alone:
!
!      centre + X along + Y across + Z up.
!
! The three axes are those of the bar that has the particle. So the
! joints hold by the way the places are written, and no law states
! them. The density of the action is the kinetic energy less the
! potential energy, and the law of each angle is its partial in that
! angle, taken by the calculus of the fields and written nowhere.
!
! The objective is the integral of the square of the height of the
! centre of the third bar, over the time from 0 to 1. Two designs are
! fixed by laws: s1 scales the mass of the first bar as it moves with
! its centre, and s2 lifts the ball joint by
! 0.01 (s2 - 1) (1 - cos(2 t)). Their multipliers give the derivatives
! of the objective.
!
! From bars that only turn, the pull of gravity is too far for the
! method of Newton. So gravity is a design too, and it is raised to its
! value in two steps, each from the solution of the one before.
!
! The references are a separate computation, by a method of Runge and
! Kutta of order 8: J = 3.852928541600, and the derivatives
! -2.617621504e-2 and -8.759508736e-3. The first library recorded
! 3.852958801991, on 101 instants of a scheme of order 2.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program triple_pendulum

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: full_gravity  = 9.81_dp                                                       ! at the last step
  real(dp)                 , parameter           :: width         = 0.1_dp                                                        ! of every bar, and its thickness
  real(dp)                 , parameter           :: first_rate(5) = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]                      ! of each angle
  real(dp)                 , parameter           :: reference(3)  = [3.852928541600_dp, -2.617621504e-2_dp, -8.759508736e-3_dp]   ! J, and its two derivatives
  integer                  , parameter           :: num_loads     = 2                                                             ! the steps of gravity
  character(len=*)         , parameter           :: angle_name(5) = ['turn  ', 'fall  ', 'roll  ', 'hinge2', 'hinge3']            ! of the unknowns
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: positive, omega, first
  class(field)             , allocatable         :: instant, angle, gravity, mass_factor, lift_factor, density, objective
  class(field)             , allocatable         :: along, across, up, joint, centre, solution, previous, amount, rest, kappa
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: direction, bar, item, load
  real(dp)                                       :: stationary_values(3), error(3)

  ! The line of time, and its first instant
  instant  = time % coordinate('t')
  positive = time % slice(time % inequality(-instant))
  omega    = positive % slice(positive % inequality(instant - 1.0_dp))
  first    = omega % slice(instant)

  ! The designs
  gravity     = design % unknown('g')
  mass_factor = design % unknown('s1')
  lift_factor = design % unknown('s2')

  ! The action, one direction of space after another: the two level ones
  ! and the vertical
  density = 0.0_dp * instant

  directions: do direction = 1, 3

     ! The axes of the first bar, along this direction
     along  = merge(1.0_dp, 0.0_dp, direction == 1) + 0.0_dp * instant
     across = merge(1.0_dp, 0.0_dp, direction == 2) + 0.0_dp * instant
     up     = merge(1.0_dp, 0.0_dp, direction == 3) + 0.0_dp * instant
     call turn(along, across, omega % unknown(trim(angle_name(1))))
     call turn(up, along, omega % unknown(trim(angle_name(2))))
     call turn(across, up, omega % unknown(trim(angle_name(3))))

     joint = merge(0.01_dp, 0.0_dp, direction == 3) * (lift_factor - 1.0_dp) * (1.0_dp - cosine(2.0_dp * instant))

     bars: do bar = 1, 3

        if (bar > 1) call turn(up, along, omega % unknown(trim(angle_name(bar + 2))))

        ! The mass of each bar is its number, and so is its length
        centre = joint + bar / 2.0_dp * along
        call joint % add(real(bar, dp) * along)

        call density % add(bar / 2.0_dp * centre % derivative(instant) ** 2)
        call density % add(bar ** 3 / 24.0_dp * along % derivative(instant) ** 2)
        call density % add(bar * width ** 2 / 24 * (across % derivative(instant) ** 2 + up % derivative(instant) ** 2))

        if (bar == 1)       call density % add((mass_factor - 1.0_dp) * centre % derivative(instant) ** 2 / 2.0_dp)
        if (direction == 3) call density % add(-real(bar, dp) * gravity * centre)

     end do bars
  end do directions

  ! The height of the centre of the third bar is the last one made
  objective = integral(centre ** 2, omega)

  ! The law of each angle, with its two values at the first instant
  laws = design % unknown('kappa1') * design % residual(mass_factor - 1.0_dp) + design % unknown('kappa2') * design % residual(lift_factor - 1.0_dp)

  angles: do item = 1, 5

     angle = omega % unknown(trim(angle_name(item)))
     call laws % add(omega % unknown('lambda_' // trim(angle_name(item))) * omega % residual(density % partial(angle)) &
          & + first % unknown('nu_' // trim(angle_name(item))) * first % residual(angle) &
          & + first % unknown('mu_' // trim(angle_name(item))) * first % residual(angle % derivative(instant) - first_rate(item)))

  end do angles

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 8, 6, 0))

  ! The motion with no gravity is a steady turn, known in full
  rest = design % residual(mass_factor - 1.0_dp) + design % residual(lift_factor - 1.0_dp) + omega % residual(omega % unknown(trim(angle_name(1))) - instant)

  loads: do load = 0, num_loads

     problem  = objective + laws + design % unknown('kappa_g') * design % residual(gravity - load * full_gravity / num_loads)
     solution = problem % unknowns()

     if (load == 0) call problem % minimize(solution, guess = rest)
     if (load > 0)  call problem % minimize(solution, guess = previous)
     if (allocated(previous)) deallocate(previous)

     allocate(previous, source = solution)

  end do loads

  amount               = objective % value(solution)
  stationary_values(1) = sum(amount % values())

  designs: do item = 1, 2

     kappa  = design % unknown('kappa' // merge('1', '2', item == 1))
     amount = kappa % value(solution)
     stationary_values(item + 1) = -sum(amount % values())

  end do designs

  error = abs(stationary_values - reference)
  print '(a, 3es20.11)', ' three bars that swing, J and its two derivatives', stationary_values
  print '(a, 3es20.2)', '                                    their errors ', error

  if (any(error > 1.0e-3_dp * abs(reference))) error stop ' FAIL : three bars that swing'

  print '(a)', ' PASS : three bars that swing by the contract'

contains

  !=====================================================================!
  ! Turns two axes in their plane by an angle, from one to the other.
  !=====================================================================!

  impure subroutine turn(one, other, angle)

    class(field), allocatable, intent(inout) :: one, other
    class(field), intent(in)                 :: angle
    class(field), allocatable                :: turned_one, turned_other

    turned_one   = cosine(angle) * one + sine(angle) * other
    turned_other = cosine(angle) * other - sine(angle) * one
    call move_alloc(turned_one, one)
    call move_alloc(turned_other, other)

  end subroutine turn

end program triple_pendulum
