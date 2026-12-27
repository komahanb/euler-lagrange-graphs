!=====================================================================!
! LAWS ON A PARAMETRIZED MANIFOLD, solved on the mesh of a box
! whose coordinates are p:
!
!      omega = space % parametrization(x(p), y(p), z(p)).
!
! The place is exact at every mesh, a law is stated along x, y and z as
! on any manifold, and the design enters by the place alone.
!
! One quarter of a thick tube under a pressure on its inner wall, whose
! stress Lame's solution gives, with a and b its inner and outer radius
! and l its length:
!
!      r     = a + (b - a) x,   angle = pi y / 2
!      place = (r cos(angle), r sin(angle), l z).
!
! The law is that of elastic_solid of the library. The cuts at the
! angles 0 and pi / 2 move along themselves alone, and so do the two
! ends, so the strain is plane. The strain of elastic_solid is Green's,
! so its solution differs from Lame's by a part of the order of the
! pressure over the modulus, 1e-5 here. The inner radius is the design:
! the derivative of the energy by it, from one multiplier, against a
! central difference of two solutions.
!
! In two coordinates, a harmonic function on a quarter of a ring. In
! three, a displacement affine in x, y and z on a box with its corners
! moved, which the elements of degree 1 contain.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module parametrized_laws

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, points, region, mesh, nodes, parameter
  use operation_expansion     , only : expansion
  use operation_family        , only : chain, dirk
  use operation_finite_element, only : finite_element
  use operation_elasticity    , only : elastic_body, elastic_solid, first_piola
  use operation_field         , only : continuous_field, discrete_field, integral, restriction, sin, cos, log, operator(+), &
       &                               operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian, only : continuous_residual, continuous_lagrangian, discrete_lagrangian, discrete_residual, &
       &                               restriction, operator(+), operator(*)

  implicit none

  private
  public :: tube, ring_error, corners_error, reported, reported_rate

  real(dp), parameter :: pi = acos(-1.0_dp)   ! the ratio of a circle

  !===================================================================!
  ! Type that models the tube, and what its solution gives.
  !===================================================================!

  type :: tube

     real(dp) :: inner        = 1.0_dp      ! radius
     real(dp) :: outer        = 2.0_dp      ! radius
     real(dp) :: length       = 0.5_dp      ! along z
     real(dp) :: modulus      = 1.0_dp      ! of Young
     real(dp) :: poisson      = 0.3_dp      ! Poisson's ratio
     real(dp) :: pressure     = 1.0e-5_dp   ! on the inner wall
     real(dp) :: volume       = 0.0_dp      ! of the quarter
     real(dp) :: displacement = 0.0_dp      ! its error in L2 over its norm
     real(dp) :: stress       = 0.0_dp      ! the error of the square of von Mises' stress, over its norm
     real(dp) :: energy       = 0.0_dp      ! of the strain
     real(dp) :: slope        = 0.0_dp      ! of the energy by the inner radius, by the multiplier

   contains

     procedure :: solve        => tube_solve
     procedure :: compare      => tube_compare
     procedure :: exact_energy => tube_exact_energy

  end type tube

contains

  !===================================================================!
  ! Solves the tube with elements of a degree, as many along the radius
  ! as along the angle and one along the length.
  !===================================================================!

  impure subroutine tube_solve(this, degree, num_cells)

    class(tube)                , intent(inout) :: this
    integer                    , intent(in)    :: degree
    integer                    , intent(in)    :: num_cells
    type(continuous_manifold)                  :: box
    type(continuous_manifold)                  :: space
    type(continuous_manifold)                  :: omega
    type(continuous_manifold)                  :: face
    type(discrete_manifold)                    :: omega_h
    type(elastic_body)                         :: body
    type(continuous_field)                     :: p(3)             ! the coordinates of the box
    type(continuous_field)                     :: x(3)             ! those of the tube
    type(continuous_field)                     :: u(3)             ! the displacement
    type(continuous_field)                     :: gradient(3, 3)
    type(continuous_field)                     :: stress(3, 3)
    type(continuous_field)                     :: normal(3)
    type(continuous_field)                     :: traction(3)
    type(continuous_field)                     :: law(3)
    type(continuous_field)                     :: density
    type(continuous_field)                     :: radius
    type(continuous_field)                     :: angle
    type(continuous_field)                     :: lambda           ! the multiplier of the law
    type(continuous_field)                     :: reaction(2, 3)   ! those of the faces
    type(continuous_field)                     :: slope            ! that of the inner radius
    type(continuous_residual)                  :: residual
    type(continuous_residual)                  :: condition(2, 3)
    type(continuous_residual)                  :: design_law
    type(continuous_lagrangian)                :: lagrangian
    type(discrete_lagrangian)                  :: lagrangian_h
    type(discrete_field)                       :: solution
    type(discrete_field)                       :: slope_h
    integer                                    :: row
    integer                                    :: column
    integer                                    :: parameter_index
    integer                                    :: side

    box    = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region('box'), &
         &                       design = parameter('inner', this % inner))
    space  = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region('space'), &
         &                       design = parameter('inner', this % inner))
    p      = [box % coordinate('x'), box % coordinate('y'), box % coordinate('z')]
    radius = box % coordinate('inner') + (this % outer - box % coordinate('inner')) * p(1)
    angle  = (pi / 2.0_dp) * p(2)
    omega  = space % parametrization(radius * cos(angle), radius * sin(angle), this % length * p(3))

    x    = [omega % coordinate('x'), omega % coordinate('y'), omega % coordinate('z')]
    body = elastic_solid(omega, 'solid', x(1), x(2), x(3), 1.0_dp, this % modulus, this % poisson)
    u    = [body % u, body % v, body % w]

    rows: do row = 1, 3
       columns: do column = 1, 3
          gradient(row, column) = u(row) % derivative([x(column)])
       end do columns
    end do rows

    stress  = first_piola(gradient, this % modulus, this % poisson)
    density = 0.0_dp - body % energy

    laws: do row = 1, 3
       law(row) = density % stationarity(u(row), x)
    end do laws

    residual = continuous_residual(omega, law)
    lambda   = residual % multiplier('lambda')

    ! the walls carry the pressure, and each cut and each end moves
    ! along itself alone: v = 0, u = 0, w = 0 and w = 0
    faces: do parameter_index = 1, 3
       sides: do side = 1, 2

          face   = omega % boundary(p(parameter_index), real(side - 1, dp))
          normal = face % normal()

          forces: do row = 1, 3
             traction(row) = stress(row, 1) * normal(1) + stress(row, 2) * normal(2) + stress(row, 3) * normal(3)
          end do forces

          loaded: if (parameter_index == 1 .and. side == 1) then

             pressures: do row = 1, 3
                traction(row) = traction(row) + this % pressure * normal(row)
             end do pressures

          end if loaded

          if (parameter_index == 2) traction(3 - side) = u(3 - side)

          if (parameter_index == 3) traction(3) = u(3)

          condition(side, parameter_index) = continuous_residual(face, traction)
          reaction(side, parameter_index)  = condition(side, parameter_index) &
               &                             % multiplier('lambda_' // achar(iachar('0') + 2 * parameter_index + side - 1))

       end do sides
    end do faces

    design_law = continuous_residual(omega % design(), [box % coordinate('inner') - this % inner])
    slope      = design_law % multiplier('kappa')
    lagrangian = integral(body % energy, over = omega) + lambda * residual &
         &     + reaction(1, 1) * condition(1, 1) + reaction(2, 1) * condition(2, 1) &
         &     + reaction(1, 2) * condition(1, 2) + reaction(2, 2) * condition(2, 2) &
         &     + reaction(1, 3) * condition(1, 3) + reaction(2, 3) * condition(2, 3) &
         &     + slope * design_law

    omega_h      = omega % discretize(time = points(2), &
         &                            space = nodes(mesh([0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], &
         &                                               [num_cells, num_cells, 1]), degree), &
         &                            scheme = chain([dirk(2), dirk(2)], from = [1, 2]), &
         &                            design = expansion(order = 0), method = finite_element(degree = degree))
    lagrangian_h = restriction(lagrangian, onto = omega_h)

    call lagrangian_h % minimize(solution, from = restriction(continuous_field(omega, [0.0_dp, 0.0_dp, 0.0_dp]), onto = omega_h))

    unsolved: if (.not. solution % outcome % converged) then

       error stop 'tube_solve: the tube is not solved'

    end if unsolved

    slope_h      = solution % fields(['kappa'])
    this % slope = -slope_h % value(1, 1)

    call this % compare(omega, body, radius, angle, solution)

  end subroutine tube_solve

  !===================================================================!
  ! Compares the solution at the last instant with Lame's of plane
  ! strain: the volume, the errors and the energy.
  !===================================================================!

  impure subroutine tube_compare(this, omega, body, radius, angle, solution)

    class(tube)              , intent(inout) :: this
    type(continuous_manifold), intent(in)    :: omega
    type(elastic_body)       , intent(in)    :: body
    type(continuous_field)   , intent(in)    :: radius
    type(continuous_field)   , intent(in)    :: angle
    type(discrete_field)     , intent(in)    :: solution
    type(continuous_field)                   :: motion      ! along the radius
    type(continuous_field)                   :: radial      ! stress along the radius
    type(continuous_field)                   :: hoop        ! stress along the angle
    type(continuous_field)                   :: axial       ! stress along the length
    type(continuous_field)                   :: mises       ! the square of von Mises' stress over that of the pressure
    type(continuous_field)                   :: square(1)   ! the same of the solution
    type(continuous_field)                   :: density(6)
    type(continuous_field)                   :: total
    type(discrete_field)                     :: total_h
    real(dp)                                 :: factor
    real(dp)                                 :: number(1)
    real(dp)                                 :: numbers(6)
    integer                                  :: density_index

    factor = this % pressure * this % inner ** 2 / (this % outer ** 2 - this % inner ** 2)
    motion = ((1.0_dp + this % poisson) / this % modulus * factor) &
         & * ((1.0_dp - 2.0_dp * this % poisson) * radius + this % outer ** 2 / radius)
    radial = factor * (1.0_dp - this % outer ** 2 / radius ** 2)
    hoop   = factor * (1.0_dp + this % outer ** 2 / radius ** 2)
    axial  = this % poisson * (radial + hoop)
    mises  = ((radial - hoop) ** 2 + (hoop - axial) ** 2 + (axial - radial) ** 2) / (2.0_dp * this % pressure ** 2)
    square = body % stress(this % pressure)

    density(1) = 0.0_dp * radius + 1.0_dp
    density(2) = (body % u - motion * cos(angle)) ** 2 + (body % v - motion * sin(angle)) ** 2 + body % w ** 2
    density(3) = motion ** 2
    density(4) = (square(1) - mises) ** 2
    density(5) = mises ** 2
    density(6) = body % energy

    densities: do density_index = 1, 6

       total   = integral(density(density_index), over = omega % boundary(omega % coordinate('t'), 1.0_dp))
       total_h = total % at(solution)

       call total_h % values(number)

       numbers(density_index) = number(1)

    end do densities

    this % volume       = numbers(1)
    this % displacement = sqrt(numbers(2) / numbers(3))
    this % stress       = sqrt(numbers(4) / numbers(5))
    this % energy       = numbers(6)

  end subroutine tube_compare

  !===================================================================!
  ! The energy of Lame's solution, half the work of the pressure.
  !===================================================================!

  pure real(dp) function tube_exact_energy(this, inner) result(energy)

    class(tube), intent(in) :: this
    real(dp)   , intent(in) :: inner
    real(dp)                :: motion   ! of the inner wall

    motion = (1.0_dp + this % poisson) / this % modulus * this % pressure * inner ** 2 / (this % outer ** 2 - inner ** 2) &
         & * ((1.0_dp - 2.0_dp * this % poisson) * inner + this % outer ** 2 / inner)
    energy = 0.5_dp * this % pressure * motion * (pi / 2.0_dp) * inner * this % length

  end function tube_exact_energy

  !===================================================================!
  ! Returns the error in L2 of u = log(r) on a quarter of the ring
  ! 1 < r < 2, the image of a square: the law of the density |grad u|^2
  ! over 2, u on the two arcs, and no flux on the two cuts.
  !===================================================================!

  impure real(dp) function ring_error(degree, num_cells) result(error)

    integer                  , intent(in) :: degree
    integer                  , intent(in) :: num_cells
    type(continuous_manifold)             :: box
    type(continuous_manifold)             :: space
    type(continuous_manifold)             :: omega
    type(continuous_manifold)             :: face
    type(discrete_manifold)               :: omega_h
    type(continuous_field)                :: p(2)   ! the coordinates of the box
    type(continuous_field)                :: x(2)   ! those of the ring
    type(continuous_field)                :: normal(3)
    type(continuous_field)                :: radius
    type(continuous_field)                :: angle
    type(continuous_field)                :: u
    type(continuous_field)                :: density
    type(continuous_field)                :: square
    type(continuous_residual)             :: condition(2, 2)
    type(continuous_residual)             :: residual
    type(discrete_residual)               :: residual_h
    type(discrete_field)                  :: solution
    type(discrete_field)                  :: square_h
    real(dp)                              :: number(1)
    integer                               :: side

    box    = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region('square'))
    space  = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region('plane'))
    p      = [box % coordinate('x'), box % coordinate('y')]
    radius = 1.0_dp + p(1)
    angle  = (pi / 2.0_dp) * p(2)
    omega  = space % parametrization(radius * cos(angle), radius * sin(angle))

    x       = [omega % coordinate('x'), omega % coordinate('y')]
    u       = omega % unknown('u')
    density = (u % derivative([x(1)]) ** 2 + u % derivative([x(2)]) ** 2) / 2.0_dp

    sides: do side = 1, 2

       condition(side, 1) = continuous_residual(omega % boundary(p(1), real(side - 1, dp)), [u - log(real(side, dp))])

       face   = omega % boundary(p(2), real(side - 1, dp))
       normal = face % normal()

       condition(side, 2) = continuous_residual(face, [u % derivative([x(1)]) * normal(1) + u % derivative([x(2)]) * normal(2)])

    end do sides

    residual   = continuous_residual(omega, [density % stationarity(u, x)]) &
         &     + condition(1, 1) + condition(2, 1) + condition(1, 2) + condition(2, 2)
    omega_h    = omega % discretize(time = points(2), &
         &                          space = nodes(mesh([0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp], [num_cells, num_cells]), degree), &
         &                          scheme = chain([dirk(2), dirk(2)], from = [1, 2]), method = finite_element(degree = degree))
    residual_h = restriction(residual, onto = omega_h)

    call residual_h % minimize(solution, from = restriction(continuous_field(omega, [0.0_dp]), onto = omega_h))

    square   = integral((u - log(radius)) ** 2, over = omega % boundary(omega % coordinate('t'), 1.0_dp))
    square_h = square % at(solution)

    call square_h % values(number)

    error = sqrt(number(1))

  end function ring_error

  !===================================================================!
  ! Returns the error in L2 of a displacement affine in x, y and z, its
  ! values stated on every face, on a box with its corners moved: the
  ! places are linear along each parameter, so the elements of degree 1
  ! contain the displacement and the error is that of the arithmetic.
  !===================================================================!

  impure real(dp) function corners_error(num_cells) result(error)

    integer                  , intent(in) :: num_cells
    type(continuous_manifold)             :: box
    type(continuous_manifold)             :: space
    type(continuous_manifold)             :: omega
    type(discrete_manifold)               :: omega_h
    type(elastic_body)                    :: body
    type(continuous_field)                :: p(3)   ! the coordinates of the box
    type(continuous_field)                :: x(3)   ! those of the image
    type(continuous_field)                :: u(3)   ! the displacement
    type(continuous_field)                :: exact(3)
    type(continuous_field)                :: density
    type(continuous_field)                :: law(3)
    type(continuous_field)                :: square
    type(continuous_residual)             :: condition(2, 3)
    type(continuous_residual)             :: residual
    type(discrete_residual)               :: residual_h
    type(discrete_field)                  :: solution
    type(discrete_field)                  :: square_h
    real(dp)                              :: number(1)
    integer                               :: row
    integer                               :: parameter_index
    integer                               :: side

    box   = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region('box'))
    space = continuous_manifold(time = interval(0.0_dp, 1.0_dp), space = region('space'))
    p     = [box % coordinate('x'), box % coordinate('y'), box % coordinate('z')]
    omega = space % parametrization(p(1) + 0.2_dp * p(2) * p(3), p(2) - 0.15_dp * p(1) * p(3) + 0.1_dp * p(3), &
         &                          1.3_dp * p(3) + 0.25_dp * p(1) * p(2) * p(3))

    x       = [omega % coordinate('x'), omega % coordinate('y'), omega % coordinate('z')]
    body    = elastic_solid(omega, 'solid', x(1), x(2), x(3), 1.0_dp, 1.0_dp, 0.3_dp)
    u       = [body % u, body % v, body % w]
    density = 0.0_dp - body % energy

    exact(1) = 0.02_dp * x(1) - 0.01_dp * x(2) + 0.03_dp * x(3)
    exact(2) = 0.01_dp * x(1) + 0.02_dp * x(2) - 0.02_dp * x(3)
    exact(3) = 0.03_dp * x(2) - 0.01_dp * x(3) + 0.01_dp

    laws: do row = 1, 3
       law(row) = density % stationarity(u(row), x)
    end do laws

    faces: do parameter_index = 1, 3
       sides: do side = 1, 2
          condition(side, parameter_index) = continuous_residual(omega % boundary(p(parameter_index), real(side - 1, dp)), &
               &                                                 [u(1) - exact(1), u(2) - exact(2), u(3) - exact(3)])
       end do sides
    end do faces

    residual   = continuous_residual(omega, law) + condition(1, 1) + condition(2, 1) + condition(1, 2) + condition(2, 2) &
         &     + condition(1, 3) + condition(2, 3)
    omega_h    = omega % discretize(time = points(2), &
         &                          space = nodes(mesh([0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], &
         &                                             [num_cells, num_cells, num_cells]), 1), &
         &                          scheme = chain([dirk(2), dirk(2)], from = [1, 2]), method = finite_element(degree = 1))
    residual_h = restriction(residual, onto = omega_h)

    call residual_h % minimize(solution, from = restriction(continuous_field(omega, [0.0_dp, 0.0_dp, 0.0_dp]), onto = omega_h))

    square   = integral((u(1) - exact(1)) ** 2 + (u(2) - exact(2)) ** 2 + (u(3) - exact(3)) ** 2, &
         &              over = omega % boundary(omega % coordinate('t'), 1.0_dp))
    square_h = square % at(solution)

    call square_h % values(number)

    error = sqrt(number(1))

  end function corners_error

  !===================================================================!
  ! Reports a value against its bound.
  !===================================================================!

  impure subroutine reported(label, value, bound, nfail)

    character(len=*), intent(in)    :: label
    real(dp)        , intent(in)    :: value, bound
    integer         , intent(inout) :: nfail

    bounded: if (abs(value) < bound) then
       write(*,'(1x,a,a,a,es10.2,a,es8.1)') 'PASS : ', label, ', ', value, ', below ', bound
    else

       write(*,'(1x,a,a,a,es10.2,a,es8.1)') 'FAIL : ', label, ', ', value, ', expected below ', bound
       nfail = nfail + 1

    end if bounded

  end subroutine reported

  !===================================================================!
  ! Reports the rate of two errors, the cells halved between them,
  ! against the order expected, a proposition true within 0.3 of it.
  !===================================================================!

  impure subroutine reported_rate(label, error, order, nfail)

    character(len=*), intent(in)    :: label
    real(dp)        , intent(in)    :: error(2)
    integer         , intent(in)    :: order
    integer         , intent(inout) :: nfail
    real(dp)                        :: rate

    rate = log(error(1) / error(2)) / log(2.0_dp)

    bounded: if (abs(rate - real(order, dp)) < 0.3_dp) then
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'PASS : ', label, ', errors ', error, ', rate ', rate, ', expected ', order
    else

       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'FAIL : ', label, ', errors ', error, ', rate ', rate, ', expected ', order
       nfail = nfail + 1

    end if bounded

  end subroutine reported_rate

end module parametrized_laws

program parametrized_solid

  use util_precision   , only : dp
  use parametrized_laws, only : tube, ring_error, corners_error, reported, reported_rate

  implicit none

  real(dp)        , parameter :: pi   = acos(-1.0_dp)   ! the ratio of a circle
  real(dp)        , parameter :: step = 1.0e-3_dp       ! of the inner radius
  type(tube)                  :: body(2)
  type(tube)                  :: less
  type(tube)                  :: more
  real(dp)                    :: difference
  integer                     :: degree
  integer                     :: level
  integer                     :: nfail
  character(len=1)            :: digit

  nfail = 0

  tubes: do degree = 1, 2

     write(digit, '(i1)') degree

     levels: do level = 1, 2
        call body(level) % solve(degree, 2 ** (level + 2 - degree))
     end do levels

     call reported('tube, degree ' // digit // ': its volume over the exact, less 1', &
          &        body(2) % volume / (pi * 3.0_dp / 8.0_dp) - 1.0_dp, 1.0e-13_dp, nfail)
     call reported_rate('tube, degree ' // digit // ': displacement', body % displacement, degree + 1, nfail)
     call reported_rate('tube, degree ' // digit // ': square of the stress', body % stress, degree, nfail)

  end do tubes

  less % inner = 1.0_dp - step
  more % inner = 1.0_dp + step

  call body(1) % solve(1, 4)
  call less % solve(1, 4)
  call more % solve(1, 4)

  difference = (more % energy - less % energy) / (2.0_dp * step)

  call reported('tube: the derivative of the energy by the inner radius, the multiplier over the difference, less 1', &
       &        body(1) % slope / difference - 1.0_dp, 1.0e-5_dp, nfail)

  rings: do degree = 1, 2

     write(digit, '(i1)') degree

     call reported_rate('ring, degree ' // digit // ': u = log(r)', [ring_error(degree, 4), ring_error(degree, 8)], &
          &             degree + 1, nfail)

  end do rings

  call reported('box with its corners moved: an affine displacement', corners_error(3), 1.0e-12_dp, nfail)

  failure: if (nfail > 0) then

     error stop 'parametrized_solid: a law on a parametrized manifold fails'

  end if failure

end program parametrized_solid
