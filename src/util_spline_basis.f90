!=====================================================================!
! The arithmetic of a basis of splines on its knots: the span that
! contains a value, and the p + 1 functions not zero there with their
! derivatives. A knot vector of degree p and knots u_0 .. u_m has
! m - p functions N_0 .. N_(m-p-1); on the span u_i <= u < u_(i+1)
! the functions N_(i-p) .. N_i alone are not zero.
!
!      knots  u_0 .. u_m        span i      N_(i-p) .. N_i
!
! knot_vector (operation_spline) states these as its bindings, and a
! field in a basis (operation_design_reading) reads its functions at a
! position by them, below the expressions that read the field.
!=====================================================================!

module util_spline_basis

  use util_precision, only : dp

  implicit none

  private

  public :: span_containing, basis_derivatives

contains

  !===================================================================!
  ! Returns the knot index i of the span holding u, u_i <= u < u_(i+1),
  ! the last span holding the end of the domain; past either end of the
  ! domain, the span at that end
  !===================================================================!

  pure integer function span_containing(degree, knot, u) result(i)
    integer , intent(in) :: degree
    real(dp), intent(in) :: knot(0:), u
    integer              :: low, high, mid, n
    n = ubound(knot, 1) - degree
    if (u >= knot(n)) then
       i = n - 1
       do while (knot(i) == knot(i + 1))
          i = i - 1
       end do
       return
    end if
    if (u < knot(degree)) then
       i = degree
       do while (knot(i) == knot(i + 1))
          i = i + 1
       end do
       return
    end if
    low  = degree
    high = n
    mid  = (low + high) / 2
    do while (u < knot(mid) .or. u >= knot(mid + 1))
       if (u < knot(mid)) then
          high = mid
       else
          low = mid
       end if
       mid = (low + high) / 2
    end do
    i = mid
  end function span_containing

  !===================================================================!
  ! Returns the p + 1 functions N_(i-p) .. N_i not zero on the span of
  ! knot index i, and their derivatives to the order n at u:
  ! ders(k, j) the k-th derivative of N_(i-p+j), by the triangular table
  ! of Cox and de Boor's recurrence (Piegl and Tiller, A2.3)
  !===================================================================!

  pure function basis_derivatives(degree, knot, i, u, n) result(ders)

    integer , intent(in) :: degree, i, n
    real(dp), intent(in) :: knot(0:), u
    real(dp)             :: ders(0:n, 0:degree)

    real(dp) :: ndu(0:degree, 0:degree), a(0:1, 0:degree)
    real(dp) :: left(0:degree), right(0:degree), saved, temp, d
    integer  :: p, j, r, k, s1, s2, rk, pk, j1, j2, t

    p = degree
    ndu(0, 0) = 1.0_dp
    do j = 1, p
       left(j)  = u - knot(i + 1 - j)
       right(j) = knot(i + j) - u
       saved = 0.0_dp
       do r = 0, j - 1
          ndu(j, r) = right(r + 1) + left(j - r)
          temp      = ndu(r, j - 1) / ndu(j, r)
          ndu(r, j) = saved + right(r + 1) * temp
          saved     = left(j - r) * temp
       end do
       ndu(j, j) = saved
    end do
    ders = 0.0_dp
    do j = 0, p
       ders(0, j) = ndu(j, p)
    end do
    do r = 0, p
       s1 = 0
       s2 = 1
       a  = 0.0_dp
       a(0, 0) = 1.0_dp
       do k = 1, min(n, p)
          d  = 0.0_dp
          rk = r - k
          pk = p - k
          if (r >= k) then
             a(s2, 0) = a(s1, 0) / ndu(pk + 1, rk)
             d = a(s2, 0) * ndu(rk, pk)
          end if
          j1 = merge(1, -rk, rk >= -1)
          j2 = merge(k - 1, p - r, r - 1 <= pk)
          do j = j1, j2
             a(s2, j) = (a(s1, j) - a(s1, j - 1)) / ndu(pk + 1, rk + j)
             d = d + a(s2, j) * ndu(rk + j, pk)
          end do
          if (r <= pk) then
             a(s2, k) = -a(s1, k - 1) / ndu(pk + 1, r)
             d = d + a(s2, k) * ndu(r, pk)
          end if
          ders(k, r) = d
          t  = s1
          s1 = s2
          s2 = t
       end do
    end do
    r = p
    do k = 1, min(n, p)
       ders(k, :) = ders(k, :) * real(r, dp)
       r = r * (p - k)
    end do

  end function basis_derivatives

end module util_spline_basis
