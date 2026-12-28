!=====================================================================!
! The turn of a satellite in space by three wheels. The satellite is on
! a circular orbit, long and stiff, with the moments of inertia 1, 2 and
! 2.5 about its three axes. A motor turns each wheel, and the satellite
! turns the other way.
!
! The attitude is given by four numbers, a scalar and a vector v of
! three, where the vector is the axis of the turn from the start times
! the sine of half its angle. With the rates r about the axes of the
! body, a prime for the derivative in time, and x for the cross product:
!
!      scalar' = -v . r / 2,       v' = (scalar r + v x r) / 2,
!      momentum' = -r x momentum + 3 d x (inertia d).
!
! Here momentum is that of the satellite with its wheels, and d the
! direction from the planet in the axes of the body. The last term is
! the moment of gravity, which pulls the near end of a long body more
! than the far end. The unit of time makes the period of the orbit 2 pi.
!
! The satellite starts at rest among the stars. In a quarter of a
! revolution it turns by a right angle about its first axis, and is at
! rest again. The objective is the integral of the square of the moments
! of the three motors by 2, which has its least value. The rates have no
! law: they are designs at every instant. The momentum of a wheel is
! momentum less inertia r, and its motor gives the derivative of it.
!
! The multipliers of the laws that fix the three moments of inertia
! are, with their sign changed, the derivatives of the least value.
!
! The time is short for a reason. In a full revolution the moment of
! gravity is stronger than the motors, and several turns are stationary,
! with the values 0.992, 1.724, 1.807 and 3.026 and perhaps others. In a
! quarter, the separate computation came to one turn from 18 starts.
!
! The basis has 4 cells of the degree 6, and the error is 4e-10. The
! reference is a separate computation, by the principle of Pontryagin,
! solved at 102 instants.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program satellite_attitude

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: half_turn        = acos(-1.0_dp)                    ! pi
  real(dp)                 , parameter           :: final_time       = half_turn / 2                    ! a quarter of the period of the orbit
  real(dp)                 , parameter           :: inclination      = 51.6_dp * half_turn / 180        ! of the orbit
  real(dp)                 , parameter           :: given_inertia(3) = [1.0_dp, 2.0_dp, 2.5_dp]         ! the moments about the three axes
  real(dp)                 , parameter           :: last_vector(3)   = [sqrt(0.5_dp), 0.0_dp, 0.0_dp]   ! of the attitude, after a right angle
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: omega, first, last
  class(field)             , allocatable         :: instant, scalar, angle, objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: item
  real(dp)                                       :: stationary_values(4), reference(4)

  ! The least value, and its derivatives in the three moments of inertia
  reference = [4.3980846390648_dp, 4.0463983684188_dp, 3.1939984308125_dp, -0.65529038076571_dp]

  ! The line of time, with its first and its last instant
  instant = time % coordinate('t')
  omega   = time % slice(time % inequality(-instant) + time % inequality(instant - final_time))
  first   = omega % slice(instant)
  last    = omega % slice(instant - final_time)

  allocate(omega % basis, source = polynomial(0.0_dp, final_time, 4, 6, 0))

  ! The scalar of the attitude. The guess is a smooth turn about the
  ! first axis alone
  scalar    = omega % unknown('scalar')
  angle     = half_turn / 4 * (instant / final_time) ** 2 * (3.0_dp - 2.0_dp * (instant / final_time))
  objective = integral(dot('motor', 'motor') / 2.0_dp, omega)
  laws = omega % unknown('lambda_scalar') * omega % residual(scalar % derivative(instant) + dot('vector', 'rate') / 2.0_dp) &
       & + first % unknown('first_scalar') * first % residual(scalar - 1.0_dp)
  rest = omega % residual(scalar - cosine(angle)) + omega % residual(component('vector', 1) - sine(angle))

  axes: do item = 1, 3

     ! The moment of inertia is given
     amount = component('inertia', item) - given_inertia(item)
     call laws % add(design % unknown(name('kappa', item)) * design % residual(amount))
     call rest % add(design % residual(amount))

     ! The attitude, and the momentum of the satellite with its wheels
     call add_state('vector', (scalar * component('rate', item) + cross('vector', 'rate', item)) / 2.0_dp)
     call add_state('momentum', 3.0_dp * cross('direction', 'pull', item) - cross('rate', 'momentum', item))

     ! The satellite starts and ends at rest, turned as it is asked to
     call laws % add(first % unknown(name('first_rate', item)) * first % residual(component('rate', item)))
     call laws % add(last % unknown(name('last_rate', item)) * last % residual(component('rate', item)))
     call laws % add(last % unknown(name('last_vector', item)) * last % residual(component('vector', item) - last_vector(item)))

  end do axes

  problem  = objective + laws
  solution = problem % unknowns()
  call problem % minimize(solution, guess = rest)

  amount               = objective % value(solution)
  stationary_values(1) = sum(amount % values())

  slopes: do item = 1, 3

     if (allocated(multiplier)) deallocate(multiplier)

     multiplier = design % unknown(name('kappa', item))
     amount     = multiplier % value(solution)
     stationary_values(item + 1) = -sum(amount % values())

  end do slopes

  print '(a, 4f16.10)', ' satellite, the least turn by three wheels', stationary_values
  print '(a, es10.2)', '   largest error', maxval(abs(stationary_values - reference))

  if (any(abs(stationary_values - reference) > 1.0e-6_dp)) error stop ' FAIL : the turn of the satellite'

  print '(a)', ' PASS : the attitude of a satellite by the contract'

contains

  !=====================================================================!
  ! Adds the law of one component of a state that starts from zero.
  !=====================================================================!

  impure subroutine add_state(vector_name, change)

    character(len=*), intent(in)  :: vector_name
    class(field)    , intent(in)  :: change
    class(field)    , allocatable :: state

    state = component(vector_name, item)

    call laws % add(omega % unknown(name('lambda_' // vector_name, item)) * omega % residual(state % derivative(instant) - change))
    call laws % add(first % unknown(name('first_' // vector_name, item)) * first % residual(state))

  end subroutine add_state

  !=====================================================================!
  ! The component of a vector along an axis of the body: the position of
  ! the satellite is known, its direction is read in the turned axes,
  ! the motor gives the wheel its momentum, and the others are unknowns.
  !=====================================================================!

  recursive impure function component(vector_name, item) result(amount)

    character(len=*), intent(in)  :: vector_name
    integer         , intent(in)  :: item
    class(field)    , allocatable :: amount, wheel

    vectors: select case (vector_name)
    case ('position')

       if (item == 1) amount = cosine(instant)
       if (item == 2) amount = cos(inclination) * sine(instant)
       if (item == 3) amount = sin(inclination) * sine(instant)

    case ('direction')
       amount = (1.0_dp - 2.0_dp * dot('vector', 'vector')) * component('position', item) &
            & + 2.0_dp * dot('vector', 'position') * component('vector', item) - 2.0_dp * scalar * cross('vector', 'position', item)
    case ('pull')
       amount = component('inertia', item) * component('direction', item)
    case ('motor')

       wheel  = component('momentum', item) - component('inertia', item) * component('rate', item)
       amount = wheel % derivative(instant)

    case ('inertia')
       amount = design % unknown(name(vector_name, item))
    case default
       amount = omega % unknown(name(vector_name, item))
    end select vectors

  end function component

  !=====================================================================!
  ! The product of two vectors, summed over the axes.
  !=====================================================================!

  recursive impure function dot(left, right) result(total)

    character(len=*), intent(in)  :: left, right
    class(field)    , allocatable :: total
    integer                       :: item

    total = component(left, 1) * component(right, 1)

    others: do item = 2, 3
       call total % add(component(left, item) * component(right, item))
    end do others

  end function dot

  !=====================================================================!
  ! The component of the cross product of two vectors along an axis.
  !=====================================================================!

  recursive impure function cross(left, right, item) result(amount)

    character(len=*), intent(in)  :: left, right
    integer         , intent(in)  :: item
    class(field)    , allocatable :: amount
    integer                       :: next, former

    next   = modulo(item, 3) + 1
    former = modulo(item + 1, 3) + 1
    amount = component(left, next) * component(right, former) - component(left, former) * component(right, next)

  end function cross

  !=====================================================================!
  ! The name of one component of a vector.
  !=====================================================================!

  pure function name(vector_name, item) result(component_name)

    character(len=*)                   , intent(in) :: vector_name
    integer                            , intent(in) :: item
    character(len=len(vector_name) + 2)             :: component_name

    write(component_name, '(a, a, i0)') vector_name, '_', item

  end function name

end program satellite_attitude
