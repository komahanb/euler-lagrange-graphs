!=====================================================================!
! A learner of the oscillator of Van der Pol. The teacher and the
! learner are two oscillators of one law, with the position u and the
! rate p = u':
!
!      p' - p + (the partial of the dissipation in p) + u = 0,
!      u(0) = 2,   p(0) = 0.
!
! They differ only in the dissipation, a function of u and p that takes
! energy out of the motion. That of the teacher is u ** 2 p ** 2 / 2.
! The learner has weights in its own, and does not know the teacher but
! by its motion. The objective is the misfit, the integral of
! (learner - teacher) ** 2 / 2 over the time from 0 to 6, and the
! weights are its design. Three learners are trained:
!
!      a polynomial, (w1 + w2 u ** 2) p ** 2 / 2 + w3 p ** 4 / 4,
!          which has the teacher among its members, w = (0, 1, 0);
!      a network of one unit, w1 cosh(w2 u) p ** 2 / 2, which does not;
!      the same network, with w1 ** 2 + w2 ** 2 at most 3, an
!          inequality, whose multiplier is the rate at which the misfit
!          falls as the bound is raised.
!
! The misfit reads the weights through the motion of the learner, and
! Newton looks for a stationary point, not for the least misfit. From a
! first guess of the weights it can end at one with a negative weight.
! So each learner is trained in three solutions, each from the one
! before:
!
!      the motions, with the weights fixed by laws;
!      the weights that fit the law to the motion of the teacher, where
!          the objective is half the square of the difference of the
!          partials of the two dissipations, integrated;
!      the weights of least misfit.
!
! The second finds the polynomial's weights to rounding, and the third
! takes at most 5 steps. The network with the bound starts from the one
! without.
!
! The first guess of the weights still has to be near enough. The
! polynomial is found from (0.5, 0.5, 0) and (0.1, 0.8, 0.05), and the
! second solution fails from (1, 0, 0). The network is found from
! (0.3, 1.6) and (0.3, 1). From (1, 0.5) it ends at the weights
! (1.27, 0), where the misfit is 1.2, and from (0.5, 1) the cosh grows
! beyond the numbers of the machine.
!
! The references of the network are a separate computation, by a method
! of Runge and Kutta for the motion and one of least squares for the
! weights.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_learner

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, exponential => exp
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: first_position  = 2.0_dp                                                      ! of the teacher and of the learner
  real(dp)                 , parameter           :: largest_length  = 3.0_dp                                                      ! the bound on w1 ** 2 + w2 ** 2
  character(len=*)         , parameter           :: learner_name(3) = ['polynomial     ', 'network        ', 'bounded network']   ! as printed
  type(continuous_manifold)                      :: time, design
  class(manifold)          , allocatable, target :: omega, first
  class(field)             , allocatable         :: instant, teacher, teacher_rate, learner, learner_rate, difference
  class(field)             , allocatable         :: objective, law_misfit, fitted, former, solution, amount, rest, bound_multiplier
  class(lagrangian)        , allocatable         :: oscillators, problem
  integer                                        :: kind, num_weights, item
  character(len=1)                               :: number                                                                        ! of the weight, in its name
  real(dp)                                       :: first_weight(3, 2), reference(4, 3), stationary_values(4)

  ! The weights at which each learner is moved first
  first_weight(:, 1) = [0.5_dp, 0.5_dp, 0.0_dp]
  first_weight(:, 2) = [0.3_dp, 1.6_dp, 0.0_dp]

  ! The misfit, the first two weights, and the third weight or, for the
  ! network, the multiplier of its bound
  reference(:, 1) = [0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
  reference(:, 2) = [0.00219266199_dp, 0.24123254_dp, 1.8705691_dp, 0.0_dp]
  reference(:, 3) = [0.01030716487_dp, 0.31507592_dp, 1.7031521_dp, 0.0327832947_dp]

  ! The time, and its first instant
  instant = time % coordinate('t')
  omega   = time % slice(time % inequality(-instant) + time % inequality(instant - 6.0_dp))
  first   = omega % slice(instant)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 12, 5, 0, is_locked = .true.))

  teacher      = omega % field('teacher')
  teacher_rate = omega % field('teacher_rate')
  learner      = omega % field('learner')
  learner_rate = omega % field('learner_rate')
  objective    = integral((learner - teacher) ** 2 / 2.0_dp, omega)

  learners: do kind = 1, 3

     training: if (kind == 3) then

        call oscillators % add(design % field('mu') * design % inequality(design % field('w1') ** 2 + design % field('w2') ** 2 - largest_length))
        deallocate(former)
        allocate(former, source = solution)

     else

        num_weights = merge(3, 2, kind == 1)

        if (allocated(oscillators)) deallocate(oscillators, former, fitted, rest, law_misfit)

        ! The two oscillators, which differ in their dissipation alone
        oscillators = omega % field('lambda_teacher') * omega % residual(teacher % derivative(instant) - teacher_rate)
        rest        = omega % residual(teacher - first_position) + omega % residual(learner - first_position)
        call oscillators % add(omega % field('lambda_learner') * omega % residual(learner % derivative(instant) - learner_rate))
        call add_motion('teacher', teacher, teacher_rate, teacher ** 2 * teacher_rate ** 2 / 2.0_dp)
        call add_motion('learner', learner, learner_rate, dissipation(learner, learner_rate))

        ! The motions, with the weights fixed
        problem = objective + oscillators

        pins: do item = 1, num_weights

           write(number, '(i1)') item
           call problem % add(design % field('kappa' // number) * design % residual(design % field('w' // number) - first_weight(item, kind)))
           call rest % add(design % residual(design % field('w' // number) - first_weight(item, kind)))

        end do pins

        fitted = problem % fields()
        call problem % minimize(fitted, guess = rest)

        ! The weights that fit the law to the motion of the teacher
        difference = dissipation(teacher, teacher_rate) - teacher ** 2 * teacher_rate ** 2 / 2.0_dp
        law_misfit = integral(difference % partial(teacher_rate) ** 2 / 2.0_dp, omega)
        problem    = law_misfit + oscillators
        former     = problem % fields()
        call problem % minimize(former, guess = fitted)

     end if training

     ! The weights of least misfit
     if (allocated(solution)) deallocate(solution)

     problem  = objective + oscillators
     solution = problem % fields()
     call problem % minimize(solution, guess = former)

     stationary_values    = 0.0_dp
     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())

     weights: do item = 1, num_weights
        stationary_values(item + 1) = weight_value(item)
     end do weights

     bound: if (kind == 3) then

        bound_multiplier     = design % field('mu')
        amount               = bound_multiplier % value(solution)
        stationary_values(4) = sum(amount % values())

     end if bound

     print '(a, a, 4f14.9, a, es10.2)', ' learner, ', learner_name(kind), stationary_values, '   largest error', maxval(abs(stationary_values - reference(:, kind)))

     if (any(abs(stationary_values - reference(:, kind)) > 1.0e-5_dp)) error stop ' FAIL : the learner of the oscillator'

  end do learners

  print '(a)', ' PASS : the learner of the oscillator by the contract'

contains

  !=====================================================================!
  ! The dissipation of the learner of this kind, along a motion.
  !=====================================================================!

  impure function dissipation(position, rate) result(loss)

    class(field), intent(in)  :: position, rate
    class(field), allocatable :: loss

    model: if (kind == 1) then
       loss = (design % field('w1') + design % field('w2') * position ** 2) * rate ** 2 / 2.0_dp + design % field('w3') * rate ** 4 / 4.0_dp
    else
       loss = design % field('w1') * rate ** 2 / 4.0_dp &
            & * (exponential(design % field('w2') * position) + exponential(-1.0_dp * design % field('w2') * position))
    end if model

  end function dissipation

  !=====================================================================!
  ! Adds the law of the motion of one oscillator with its dissipation,
  ! and its start.
  !=====================================================================!

  impure subroutine add_motion(name, position, rate, loss)

    character(len=*), intent(in) :: name
    class(field)    , intent(in) :: position, rate, loss

    call oscillators % add(omega % field('lambda_rate_' // name) * omega % residual(rate % derivative(instant) - rate + loss % partial(rate) + position))
    call oscillators % add(first % field('nu_' // name) * first % residual(position - first_position))
    call oscillators % add(first % field('nu_rate_' // name) * first % residual(rate))

  end subroutine add_motion

  !=====================================================================!
  ! The weight of a number in the solution.
  !=====================================================================!

  impure function weight_value(item) result(number_value)

    integer     , intent(in)  :: item
    real(dp)                  :: number_value
    class(field), allocatable :: weight, value

    write(number, '(i1)') item

    weight       = design % field('w' // number)
    value        = weight % value(solution)
    number_value = sum(value % values())

  end function weight_value

end program van_der_pol_learner
