!=====================================================================!
! Module that states the potential of an activation, its form unknown.
!
! An activation is the stationarity of a potential: with psi convex,
! the output a of a unit whose input is z makes psi(z) - a z stationary,
!
!      a - psi'(z) = 0,
!
! the rectifier by psi = max(0, z)^2 / 2, the hyperbolic tangent by
! psi = log cosh z. Here psi is not chosen. Its curvature is the square
! of a polynomial P of unknown coefficients w,
!
!      psi''(z) = P(z)^2,   P(z) = sum over i of w_i P_i(z),
!
! P_i the polynomials of Legendre, the basis of the functions of the
! manifold (operation_basis), so that psi is convex for every w, with no
! inequality on them, and the w are coordinates of the design beside the
! weights of the units. The activation psi' is the integral of the
! square, nondecreasing and zero at zero. The square is of the curvature
! and not of the activation: an activation that is a square makes psi
! increasing, which leaves it convex on one side alone.
!
! Along a line z = q + b s the curvature is read as a function of s, and
! its integrals from s = 0,
!
!      slope    int over [0, p] of P(q + b s)^2 ds          ,  >= 0 for p >= 0
!      rise     int over [0, p] of (p - s) P(q + b s)^2 ds  ,  >= 0
!
! so that the rise is convex in p, zero and least at p = 0, whatever w
! and b, and its derivative in p is the slope. They are
!
!      slope = (psi'(q + b p) - psi'(q)) / b,
!
! the quotient taken out, a polynomial in q, b, p and w, b = 0 among its
! values. With q = 0 and b = 1 the slope is psi'(p) itself.
!
! Every one is a polynomial of the fields it reads. Where those are
! polynomials in time, so is it, and its integral over time closes by a
! rule of finitely many points.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_potential

  use util_precision    , only : dp
  use operation_manifold, only : continuous_manifold, parameter
  use operation_field   , only : continuous_field, operator(+), operator(*), operator(/), operator(**)

  implicit none

  private
  public :: convex_potential

  !-------------------------------------------------------------------!
  ! Type that models a convex potential of unknown form by the
  ! coefficients of P: their names and values at the start, and once
  ! connected to a manifold, the coordinate of each
  !-------------------------------------------------------------------!

  type :: convex_potential
     type(parameter)       , allocatable :: start(:)
     type(continuous_field), allocatable :: coefficient(:)
   contains
     procedure :: degree  => potential_degree
     procedure :: connect => potential_connect
     procedure :: slope   => potential_slope
     procedure :: rise    => potential_rise
     procedure, private :: curvature => potential_curvature
  end type convex_potential

  interface convex_potential
     module procedure create_convex_potential
  end interface convex_potential

contains

  !===================================================================!
  ! Creates the potential of the coefficients given, the one of P_i
  ! named by the label and i. Invalid input: no coefficient.
  !===================================================================!

  function create_convex_potential(coefficients, label) result(this)

    real(dp)        , intent(in) :: coefficients(0:)
    character(len=*), intent(in) :: label
    type(convex_potential)       :: this

    character(len=32) :: name
    integer           :: i

    if (size(coefficients) < 1) error stop 'operation_potential: the curvature has one coefficient at least'

    allocate(this % start(0:size(coefficients) - 1))

    do i = 0, size(coefficients) - 1
       write(name, '(a, i0)') trim(label), i
       this % start(i) = parameter(trim(name), coefficients(i))
    end do

  end function create_convex_potential

  !===================================================================!
  ! Returns the degree of P
  !===================================================================!

  pure integer function potential_degree(this)

    class(convex_potential), intent(in) :: this

    potential_degree = size(this % start) - 1

  end function potential_degree

  !===================================================================!
  ! Connects the potential to the manifold, whose design has its
  ! coefficients among its coordinates
  !===================================================================!

  subroutine potential_connect(this, on)

    class(convex_potential)   , intent(inout) :: this
    class(continuous_manifold), intent(inout) :: on

    integer :: i, first

    first = lbound(this % start, 1)

    if (allocated(this % coefficient)) deallocate(this % coefficient)
    allocate(this % coefficient(0:this % degree()))

    do i = 0, this % degree()
       this % coefficient(i) = on % coordinate(trim(this % start(first + i) % name))
    end do

  end subroutine potential_connect

  !===================================================================!
  ! Returns the slope at p of the potential's rise along s from zero,
  ! the integral of P(from + by s)^2 over [0, p]; without from, zero,
  ! and without by, one: the activation psi'(p)
  !===================================================================!

  function potential_slope(this, p, from, by) result(slope)

    class(convex_potential), intent(in)           :: this
    type(continuous_field) , intent(in)           :: p
    type(continuous_field) , intent(in), optional :: from, by
    type(continuous_field)                        :: slope

    type(continuous_field), allocatable :: e(:)
    integer                             :: m

    call this % curvature(e, from, by)

    ! the integral of sum_m e_m s^m over [0, p]
    slope = e(0) * p

    do m = 1, size(e) - 1
       slope = slope + e(m) * p**(m + 1) / real(m + 1, dp)
    end do

  end function potential_slope

  !===================================================================!
  ! Returns the potential's rise at p along s from zero, the integral of
  ! (p - s) P(from + by s)^2 over [0, p]
  !===================================================================!

  function potential_rise(this, p, from, by) result(rise)

    class(convex_potential), intent(in)           :: this
    type(continuous_field) , intent(in)           :: p
    type(continuous_field) , intent(in), optional :: from, by
    type(continuous_field)                        :: rise

    type(continuous_field), allocatable :: e(:)
    integer                             :: m

    call this % curvature(e, from, by)

    ! the integral of (p - s) sum_m e_m s^m over [0, p]
    rise = e(0) * p**2 / 2.0_dp

    do m = 1, size(e) - 1
       rise = rise + e(m) * p**(m + 2) / real((m + 1) * (m + 2), dp)
    end do

  end function potential_rise

  !===================================================================!
  ! Returns the coefficients e_m of s^m of the curvature along the line,
  !
  !      P(q + b s) = sum over j of c_j s^j,
  !      c_j = b^j sum over n >= j of binomial(n, j) p_n q^(n - j),
  !      e_m = sum over i + j = m of c_i c_j,
  !
  ! p_n the coefficient of z^n in P, from those of its Legendre
  ! polynomials
  !===================================================================!

  subroutine potential_curvature(this, e, from, by)

    class(convex_potential)            , intent(in)           :: this
    type(continuous_field), allocatable, intent(out)          :: e(:)
    type(continuous_field)             , intent(in), optional :: from, by

    type(continuous_field) :: power(0:this % degree()), c(0:this % degree())
    real(dp)               :: legendre(0:this % degree(), 0:this % degree())
    logical                :: stated(0:2*this % degree())
    integer                :: d, i, j, n

    if (.not. allocated(this % coefficient)) error stop 'operation_potential: a potential is read once connected'

    d        = this % degree()
    legendre = monomials_of_legendre(d)

    ! the coefficients of P in the powers of z, P_n the first with z^n
    do n = 0, d

       power(n) = legendre(n, n) * this % coefficient(n)

       do i = n + 2, d, 2
          power(n) = power(n) + legendre(n, i) * this % coefficient(i)
       end do
    end do

    ! along the line
    do j = 0, d

       c(j) = power(j)

       if (present(from)) then
          do n = j + 1, d
             c(j) = c(j) + (binomial(n, j) * power(n)) * from**(n - j)
          end do
       end if

       if (present(by) .and. j > 0) c(j) = c(j) * by**j

    end do

    ! the square, each product of two coefficients once
    allocate(e(0:2*d))
    stated = .false.

    do i = 0, d
       do j = i, d
          if (stated(i + j)) then
             e(i + j) = e(i + j) + merge(1.0_dp, 2.0_dp, i == j) * (c(i) * c(j))
          else
             e(i + j) = merge(1.0_dp, 2.0_dp, i == j) * (c(i) * c(j))
          end if
          stated(i + j) = .true.
       end do
    end do

  end subroutine potential_curvature

  !===================================================================!
  ! Returns the coefficient of z^n in the polynomial of Legendre of
  ! degree i, entry (n, i), by their recurrence
  !
  !      (i + 1) P_(i+1) = (2 i + 1) z P_i - i P_(i-1)
  !===================================================================!

  pure function monomials_of_legendre(degree) result(entry)

    integer, intent(in) :: degree
    real(dp)            :: entry(0:degree, 0:degree)

    integer :: i

    entry       = 0.0_dp
    entry(0, 0) = 1.0_dp

    if (degree > 0) entry(1, 1) = 1.0_dp

    do i = 1, degree - 1
       entry(1:, i + 1) = real(2*i + 1, dp) * entry(:degree - 1, i)
       entry(:, i + 1)  = (entry(:, i + 1) - real(i, dp) * entry(:, i - 1)) / real(i + 1, dp)
    end do

  end function monomials_of_legendre

  !===================================================================!
  ! Returns the binomial coefficient of n over j
  !===================================================================!

  pure real(dp) function binomial(n, j)

    integer, intent(in) :: n, j

    integer :: i

    binomial = 1.0_dp
    do i = 1, j
       binomial = binomial * real(n - j + i, dp) / real(i, dp)
    end do

  end function binomial

end module operation_potential
