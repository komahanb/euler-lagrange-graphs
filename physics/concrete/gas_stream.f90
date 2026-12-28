!=====================================================================!
! The stream of a perfect gas past an elliptic section, at a speed
! below that of sound. The gas has no viscosity and no rotation, so its
! velocity is the gradient of a potential.
!
! The integral of the pressure over the plane is stationary at the
! flow, by the rule of Bateman, in every change of the potential. The
! conservation of the mass follows from it, and so does the condition
! that no gas passes the wall. So the potential is one unknown field,
! and no law is stated for it. In units of the stream's speed and
! density, with q the speed and M the Mach number of the stream, the
! pressure less that of the stream is:
!
!      ((1 + 0.2 M ** 2 (1 - q ** 2)) ** 3.5 - 1) / (1.4 M ** 2).
!
! The plane about the section is that about a circle of the radius 1,
! where the point z goes to z + slenderness / z. The section has the
! half length 1 + slenderness along the stream, and the half height
! 1 - slenderness. The distance r from the middle is taken by its
! inverse, nearness = 1 / r, so the plane is a rectangle.
!
! The potential is that of a gas of constant density, plus nearness
! times the field change. The integral of the first part is known, and
! it is pi (1 - slenderness) ** 2 / 8 for a quarter of the plane. A
! quarter is enough, since the flow is the same behind the section as
! before it, and below it as above. The change is zero over the middle
! of the section.
!
! The Mach number and the slenderness are the designs. The derivative
! in the slenderness is the work of the pressure on the wall as it
! moves. In three flows the section is given. In the fourth it is
! elastic: a spring holds it round, and the energy of the spring is
! taken off the integral. Its slenderness is then one more number at
! which the same integral is stationary, and the pressure makes the
! section higher than it is long.
!
! The references are a separate computation, by the conservation of the
! mass at the points of Chebyshev in the nearness, with cosines in the
! angle. Its speed at the top of a circle grows by 7 / 6 of the square
! of the Mach number, as is known. That speed has 0.66 of the speed of
! sound in the first flow, and 0.83 in the third. It is a derivative at
! one point, so its errors are up to 7e-6, and those of the others 2e-8.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program gas_stream

  use iso_fortran_env           , only : dp => real64
  use operation_field           , only : field, manifold
  use operation_continuous_field, only : continuous_manifold
  use operation_field_functions , only : integral, sine => sin, cosine => cos, root => sqrt
  use operation_polynomial      , only : polynomial
  use operation_lagrangian      , only : lagrangian, assignment(=)

  implicit none

  real(dp)                 , parameter           :: quarter_turn         = acos(0.0_dp)                                                      ! pi / 2
  real(dp)                 , parameter           :: stiffness            = 10.0_dp                                                           ! of the spring in the last section
  real(dp)                 , parameter           :: given_mach(4)        = [0.3_dp, 0.5_dp, 0.7_dp, 0.3_dp]                                  ! of each stream
  real(dp)                 , parameter           :: given_slenderness(4) = [0.0_dp, 0.6_dp, 0.8_dp, 0.0_dp]                                  ! of each section, the last with no load
  real(dp)                 , parameter           :: tolerance(4)         = [1.0e-7_dp, 1.0e-7_dp, 1.0e-6_dp, 1.0e-4_dp]                      ! of each result
  character(len=*)         , parameter           :: number_name(3)       = ['kappa_mach       ', 'kappa_slenderness', 'slenderness      ']   ! of the second and of the third result
  type(continuous_manifold)                      :: ray, turn, design
  class(manifold)          , allocatable, target :: reach, quarter, omega, middle, crest
  class(field)             , allocatable         :: nearness, angle, change, mach, slenderness, radial, circular, stretch, excess, pressure, top_speed
  class(field)             , allocatable         :: objective, solution, amount, multiplier, rest
  class(lagrangian)        , allocatable         :: laws, problem
  integer                                        :: flow, item
  real(dp)                                       :: reference(4, 4), stationary_values(4)

  ! The integral of the pressure, its derivatives in the Mach number
  ! and in the slenderness, and the speed at the top. For the elastic
  ! section the third is the growth of its half height
  reference(:, 1) = [0.4159100974_dp, 0.1752684460_dp, -0.8412222947_dp, 2.1339481672_dp]
  reference(:, 2) = [0.0732233772_dp, 0.0538345369_dp, -0.3688926245_dp, 1.3046259480_dp]
  reference(:, 3) = [0.0223348925_dp, 0.0338887862_dp, -0.2260727953_dp, 1.1679450954_dp]
  reference(:, 4) = [0.4975360597_dp, 0.2212599469_dp, 0.0924692358_dp, 2.4012248524_dp]

  ! The nearness and the angle, their product, the line over the middle
  ! of the section, and the top of the section
  nearness = ray % coordinate('nearness')
  reach    = ray % slice(ray % inequality(-nearness) + ray % inequality(nearness - 1.0_dp))
  angle    = turn % coordinate('angle')
  quarter  = turn % slice(turn % inequality(-angle) + turn % inequality(angle - quarter_turn))
  omega    = reach * quarter
  middle   = omega % slice(angle - quarter_turn)
  crest    = middle % slice(nearness - 1.0_dp)

  allocate(omega % basis, source = polynomial(0.0_dp, 1.0_dp, 2, 8, 0))

  change      = omega % unknown('change')
  mach        = design % unknown('mach')
  slenderness = design % unknown('slenderness')

  ! The velocity along the ray and across it is that of the stream, plus
  ! nearness ** 2 times these two
  radial   = -1.0_dp * (cosine(angle) + change + nearness * change % derivative(nearness))
  circular = change % derivative(angle) - sine(angle)

  ! The plane about the section over that about the circle, and the
  ! square of the speed less 1, over nearness ** 2 and with that ratio
  stretch = 1.0_dp - 2.0_dp * slenderness * cosine(2.0_dp * angle) * nearness ** 2 + slenderness ** 2 * nearness ** 4
  excess  = 2.0_dp * (cosine(angle) * radial - sine(angle) * circular) + 2.0_dp * slenderness * cosine(2.0_dp * angle) &
       &  + nearness ** 2 * (radial ** 2 + circular ** 2 - slenderness ** 2)

  ! The pressure less that of the stream. The root to the power 7 is
  ! the power 3.5
  pressure = (root(1.0_dp - 0.2_dp * mach ** 2 * nearness ** 2 * excess / stretch) ** 7 - 1.0_dp) / (1.4_dp * mach ** 2)
  objective = integral(((stretch * pressure + nearness ** 2 * excess / 2.0_dp) / nearness ** 4 &
       &    - ((change + nearness * change % derivative(nearness)) ** 2 + change % derivative(angle) ** 2) / 2.0_dp) * nearness &
       &    + (1.0_dp - slenderness) ** 2 / 4.0_dp, omega)
  top_speed = integral((2.0_dp - change % derivative(angle)) / (1.0_dp + slenderness), crest)

  flows: do flow = 1, 4

     if (allocated(laws)) deallocate(laws, problem, solution, rest)

     laws = design % unknown('kappa_mach') * design % residual(mach - given_mach(flow)) + middle % unknown('nu') * middle % residual(change)
     rest = design % residual(mach - given_mach(flow)) + design % residual(slenderness - given_slenderness(flow))

     ! The section is given, or it is a spring
     section: if (flow < 4) then
        call laws % add(design % unknown('kappa_slenderness') * design % residual(slenderness - given_slenderness(flow)))
     else
        call laws % add(integral(slenderness ** 2 * (-stiffness / (2 * quarter_turn)), omega))
     end if section

     problem  = objective + laws
     solution = problem % unknowns()
     call problem % minimize(solution, guess = rest)

     amount               = objective % value(solution)
     stationary_values(1) = sum(amount % values())

     amount               = top_speed % value(solution)
     stationary_values(4) = sum(amount % values())

     numbers: do item = 2, 3

        if (allocated(multiplier)) deallocate(multiplier)

        multiplier              = design % unknown(trim(number_name(merge(3, item - 1, flow == 4 .and. item == 3))))
        amount                  = multiplier % value(solution)
        stationary_values(item) = -sum(amount % values())

     end do numbers

     print '(a, 2f5.1, a, 4f14.9, a, 4es9.1)', ' stream of a gas', given_mach(flow), given_slenderness(flow), '  ', stationary_values, '   errors', abs(stationary_values - reference(:, flow))

     if (any(abs(stationary_values - reference(:, flow)) > tolerance)) error stop ' FAIL : the stream of a gas past a section'

  end do flows

  print '(a)', ' PASS : the stream of a gas past a section by the contract'

end program gas_stream
