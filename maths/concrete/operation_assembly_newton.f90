!=====================================================================!
! Module for Newton's method on a Lagrangian. The states, the
! multipliers and the design are one list of numbers, the solution, and
! each step solves the second partials against the partial:
!
!      (d2L/dz2) increment = - dL/dz.
!
! There is no tolerance. The partial is a sum of terms that cancel, so
! it cannot fall below their rounding, epsilon |d2L/dz2| |solution|.
! The method goes on while the partial falls, and it has converged when
! the partial is at that rounding. A step that does not make the
! partial fall is halved. A number that no term reads keeps its value.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_assembly_newton

  use iso_fortran_env              , only : dp => real64, int64
  use operation_lagrangian_assembly, only : lagrangian_assembly
  use operation_sparse             , only : sparse

  implicit none

  private
  public :: newton

  !=====================================================================!
  ! Type that models Newton's method, and what it reports.
  !=====================================================================!

  type :: newton

     logical  :: converged    = .false.        ! the partial is at its rounding
     integer  :: num_steps    = 0              ! the steps taken
     real(dp) :: stationarity = huge(1.0_dp)   ! the norm of the partial
     real(dp) :: rounding     = 0.0_dp         ! of the terms that the partial adds

   contains

     procedure :: minimize

  end type newton

contains

  !=====================================================================!
  ! Finds the stationary point of the Lagrangian from the solution.
  !=====================================================================!

  impure subroutine minimize(this, lagrangian, solution)

    class(newton)            , intent(inout)             :: this
    type(lagrangian_assembly), intent(in)                :: lagrangian
    real(dp)                 , intent(inout)             :: solution(:)
    type(sparse)                                         :: matrix
    real(dp)                 , dimension(size(solution)) :: partial, trial, step
    real(dp)                                             :: value, length, before
    integer                                              :: item
    logical                                              :: singular

    this % converged = .false.
    this % num_steps = 0

    steps: do

       call lagrangian % evaluate(solution, value, partial, matrix)
       call matrix % complete()
       this % stationarity = norm2(partial)
       this % rounding     = epsilon(1.0_dp) * norm2(matrix % magnitude(solution))
       this % converged    = this % stationarity <= this % rounding

       if (this % converged) exit steps

       ! The row of a number that no term reads says that it does not
       ! change
       unread_numbers: do item = 1, size(solution)
          if (all(matrix % rows(:matrix % num_entries) /= item)) call matrix % add(int(item, int64), int(item, int64), 1.0_dp)
       end do unread_numbers

       call matrix % complete()
       call matrix % factor(singular)

       if (singular) exit steps

       step   = matrix % solve(-partial)
       before = this % stationarity
       length = 1.0_dp

       halvings: do

          trial = solution + length * step
          call lagrangian % evaluate(trial, value, partial)

          if (norm2(partial) < before) exit halvings

          length = 0.5_dp * length

          ! No step along this direction makes the partial fall: it is
          ! at the rounding, or the method fails
          floor: if (length < sqrt(epsilon(1.0_dp))) then

             this % converged = before <= sqrt(real(size(solution), dp)) * this % rounding
             return

          end if floor

       end do halvings

       solution         = trial
       this % num_steps = this % num_steps + 1

    end do steps

  end subroutine minimize

end module operation_assembly_newton
