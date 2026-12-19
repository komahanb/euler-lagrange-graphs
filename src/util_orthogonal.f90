!=====================================================================!
! Module that states the orthogonal factors of a small dense matrix by
! which its rank is read: the triangle of a QR factorisation with
! column pivoting, and the singular values with their right vectors by
! Jacobi's rotations of the columns. Both form small values to a few
! units of round-off of the largest, which the eigenvalues of A^T A
! lose below the square root of it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module util_orthogonal

  use util_precision, only : dp

  implicit none

  private
  public :: pivoted_triangle, right_singular

contains

  !===================================================================!
  ! Forms the triangle R of A Pi = Q R by Householder's reflections,
  ! each column the one of largest norm below the rows reduced, so that
  ! |R_11| >= |R_22| >= ...; pivot(i) is the column of A in place i
  !===================================================================!

  pure subroutine pivoted_triangle(a, r, pivot)

    real(dp)              , intent(in)  :: a(:,:)
    real(dp), allocatable, intent(out) :: r(:,:)
    integer , allocatable, intent(out) :: pivot(:)

    real(dp), allocatable :: w(:,:), v(:), column(:)
    real(dp)              :: length
    integer               :: m, n, j, k, largest

    m     = size(a, 1)
    n     = size(a, 2)
    w     = a
    pivot = [(j, j = 1, n)]
    do k = 1, min(m, n)
       ! the column of largest norm in the rows not reduced
       largest = k - 1 + maxloc([(norm2(w(k:m, j)), j = k, n)], 1)
       if (largest /= k) then
          column            = w(:, k)
          w(:, k)           = w(:, largest)
          w(:, largest)     = column
          pivot([k, largest]) = pivot([largest, k])
       end if
       length = norm2(w(k:m, k))
       if (.not. length > 0.0_dp) exit

       ! the reflection that leaves the column its first entry
       v    = w(k:m, k)
       v(1) = v(1) + sign(length, v(1))
       v    = v / norm2(v)
       do j = k, n
          w(k:m, j) = w(k:m, j) - 2.0_dp * dot_product(v, w(k:m, j)) * v
       end do
       w(k + 1:m, k) = 0.0_dp
    end do
    r = w(1:min(m, n), :)

  end subroutine pivoted_triangle

  !===================================================================!
  ! Forms the singular values sigma of A, the largest first, and their
  ! right vectors, the columns of V, as many as A has columns: each pair
  ! of columns of A V is rotated until every pair is orthogonal
  !===================================================================!

  pure subroutine right_singular(a, sigma, v)

    real(dp)              , intent(in)  :: a(:,:)
    real(dp), allocatable, intent(out) :: sigma(:), v(:,:)

    real(dp), allocatable :: b(:,:), p(:)
    integer , allocatable :: order(:)
    real(dp)              :: alpha, beta, gamma, zeta, t, c, s, largest
    logical               :: rotated
    integer               :: n, i, j, sweep

    n = size(a, 2)
    b = a
    allocate(v(n, n), source=0.0_dp)
    do i = 1, n
       v(i, i) = 1.0_dp
    end do
    largest = 0.0_dp
    if (size(a) > 0) largest = norm2(a)

    sweeps: do sweep = 1, 60
       rotated = .false.
       do i = 1, n - 1
          do j = i + 1, n
             alpha = norm2(b(:, i))
             beta  = norm2(b(:, j))
             gamma = dot_product(b(:, i), b(:, j))
             ! orthogonal to round-off, or a column that is round-off
             if (abs(gamma) <= 4.0_dp * epsilon(1.0_dp) * alpha * beta) cycle
             if (min(alpha, beta) <= tiny(1.0_dp)**0.5_dp * largest) cycle
             rotated = .true.
             zeta = (beta - alpha) * (beta + alpha) / (2.0_dp * gamma)
             t    = sign(1.0_dp, zeta) / (abs(zeta) + hypot(1.0_dp, zeta))
             c    = 1.0_dp / hypot(1.0_dp, t)
             s    = c * t
             p       = c * b(:, i) - s * b(:, j)
             b(:, j) = s * b(:, i) + c * b(:, j)
             b(:, i) = p
             p       = c * v(:, i) - s * v(:, j)
             v(:, j) = s * v(:, i) + c * v(:, j)
             v(:, i) = p
          end do
       end do
       if (.not. rotated) exit sweeps
    end do sweeps

    ! the largest first
    sigma = [(norm2(b(:, j)), j = 1, n)]
    allocate(order(0))
    do j = 1, n
       order = [order, maxloc(sigma, 1, mask=[(.not. any(order == i), i = 1, n)])]
    end do
    sigma = sigma(order)
    v     = v(:, order)

  end subroutine right_singular

end module util_orthogonal
