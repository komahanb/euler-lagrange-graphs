!=====================================================================!
! Module that states where a block of a march starts: the extension of
! an unknown's history to the block's instants.
!
! A march solves its blocks one after the other, and each starts from a
! guess of its unknowns. The block reads it from one object, a starting
! guess (operation_minimization), and does not read which kind it was
! given:
!
!      given_estimate     the estimate of the whole march
!      history_start      the history before the block, extended; one
!                         extension of the unknowns of time alone and one
!                         of the fields of space
!      predicted_start    the solution of the block on a cheaper problem,
!                         that problem's own block begun by its history
!
! This module states the extensions, each a map from the instants of the
! history to one after them,
!
!      x(at) = E(x(t_1), ..., x(t_m); t, at)
!
! x the value of an unknown and its rates at every cell:
!
!      polynomial_extension   each component the polynomial through its
!                             values at the last three instants at most
!                             x(at) = sum_j x(t_j) prod_{i /= j} (at - t_i) / (t_j - t_i)
!      taylor_extension       of the second degree at least, the value and
!                             each rate below the top the Taylor polynomial
!                             of the derivatives above it, the top not read
!                             q^(j)(t + h) = q^(j) + h q^(j+1) + h^2/2 q^(j+2) + ...
!      taylor_top_extension   the same, the top derivative read
!      last_instant           the last instant of the history, unchanged
!
! The stages of a block start from its extension to the block's last
! instant, or, where the extension reads them (reads_stages), each from
! the same stage of the steps before, extended as the instants are.
!
! A further extension is a type that extends history_extension: the
! march and its blocks are not changed for it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_start

  use util_precision, only : dp

  implicit none

  private
  public :: history_extension, polynomial_extension, taylor_extension, taylor_top_extension, last_instant
  public :: extended_alike

  !-------------------------------------------------------------------!
  ! Type that every extension of a history extends
  !-------------------------------------------------------------------!

  type, abstract :: history_extension
   contains
     procedure(instants_of_history) , deferred :: instants_read
     procedure(extension_of_history), deferred :: extended
     procedure                                 :: reads_stages => extension_reads_stages
  end type history_extension

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the count of instants the extension reads, the
     ! last ones before the block, where the rows of the block read
     ! depth
     !----------------------------------------------------------------!

     pure integer function instants_of_history(this, depth)

       import :: history_extension

       class(history_extension), intent(in) :: this
       integer                 , intent(in) :: depth

     end function instants_of_history

     !----------------------------------------------------------------!
     ! Interface for the extension of one unknown: history(a, c, j) its
     ! derivative of order a - 1 at cell c and instant times(j), the
     ! instants of the history in their order; x the same at the last
     ! of them, replaced by those at the instant at
     !----------------------------------------------------------------!

     subroutine extension_of_history(this, history, times, at, x)

       import :: history_extension, dp

       class(history_extension), intent(in)    :: this
       real(dp)                , intent(in)    :: history(:,:,:)
       real(dp)                , intent(in)    :: times(:)
       real(dp)                , intent(in)    :: at
       real(dp)                , intent(inout) :: x(:,:)

     end subroutine extension_of_history

  end interface

  !-------------------------------------------------------------------!
  ! Type that extends each component by the polynomial through its
  ! values at the last three instants at most
  !-------------------------------------------------------------------!

  type, extends(history_extension) :: polynomial_extension
   contains
     procedure :: instants_read => polynomial_instants
     procedure :: extended      => polynomial_extended
  end type polynomial_extension

  !-------------------------------------------------------------------!
  ! Type that extends the value and each rate below the top by the
  ! Taylor polynomial of the derivatives above it, the top not read
  !-------------------------------------------------------------------!

  type, extends(history_extension) :: taylor_extension
   contains
     procedure :: instants_read => taylor_instants
     procedure :: extended      => taylor_extended
  end type taylor_extension

  !-------------------------------------------------------------------!
  ! Type that extends as taylor_extension does, the top derivative read
  !-------------------------------------------------------------------!

  type, extends(history_extension) :: taylor_top_extension
   contains
     procedure :: instants_read => taylor_top_instants
     procedure :: extended      => taylor_top_extended
  end type taylor_top_extension

  !-------------------------------------------------------------------!
  ! Type that leaves the last instant of the history unchanged
  !-------------------------------------------------------------------!

  type, extends(history_extension) :: last_instant
   contains
     procedure :: instants_read => last_instants
     procedure :: extended      => last_instant_extended
  end type last_instant

contains

  !===================================================================!
  ! Returns whether each stage of a block starts from the same stage of
  ! the steps before; unless an extension states it, from the block's
  ! last instant
  !===================================================================!

  pure logical function extension_reads_stages(this) result(reads)

    class(history_extension), intent(in) :: this

    associate (unread => this); end associate

    reads = .false.

  end function extension_reads_stages

  !===================================================================!
  ! Returns the instants the polynomial reads: three at most, and those
  ! the block's rows read
  !===================================================================!

  pure integer function polynomial_instants(this, depth) result(count)

    class(polynomial_extension), intent(in) :: this
    integer                    , intent(in) :: depth

    associate (unread => this); end associate

    count = min(3, depth)

  end function polynomial_instants

  !===================================================================!
  ! Extends by the polynomial through the instants given: no component
  ! is read from another, and the scheme's relations between the rates
  ! begin at the history's own consistency
  !
  !      x(at) = sum_j x(t_j) prod_{i /= j} (at - t_i) / (t_j - t_i)
  !===================================================================!

  subroutine polynomial_extended(this, history, times, at, x)

    class(polynomial_extension), intent(in)    :: this
    real(dp)                   , intent(in)    :: history(:,:,:)
    real(dp)                   , intent(in)    :: times(:)
    real(dp)                   , intent(in)    :: at
    real(dp)                   , intent(inout) :: x(:,:)

    real(dp) :: w(size(times))
    integer  :: a, i, j

    associate (unread => this); end associate

    ! the weight of each instant at the instant at
    do j = 1, size(times)
       w(j) = 1.0_dp
       do i = 1, size(times)
          if (i /= j) w(j) = w(j) * (at - times(i)) / (times(j) - times(i))
       end do
    end do

    ! each component, the weighted sum of its values
    do a = 1, size(x, 1)
       x(a, :) = matmul(history(a, :, :), w)
    end do

  end subroutine polynomial_extended

  !===================================================================!
  ! Returns the instants Taylor reads: the last alone
  !===================================================================!

  pure integer function taylor_instants(this, depth) result(count)

    class(taylor_extension), intent(in) :: this
    integer                , intent(in) :: depth

    associate (unread => this, unread_depth => depth); end associate

    count = 1

  end function taylor_instants

  !===================================================================!
  ! Extends the value and each rate below the top by Taylor; an unknown
  ! of the first degree is left as it is
  !===================================================================!

  subroutine taylor_extended(this, history, times, at, x)

    class(taylor_extension), intent(in)    :: this
    real(dp)               , intent(in)    :: history(:,:,:)
    real(dp)               , intent(in)    :: times(:)
    real(dp)               , intent(in)    :: at
    real(dp)               , intent(inout) :: x(:,:)

    associate (unread => this, unread_history => history); end associate

    if (size(x, 1) < 3) return

    call advanced(x(:size(x, 1) - 1, :), at - times(size(times)))

  end subroutine taylor_extended

  !===================================================================!
  ! Returns the instants Taylor at the top reads: the last alone
  !===================================================================!

  pure integer function taylor_top_instants(this, depth) result(count)

    class(taylor_top_extension), intent(in) :: this
    integer                    , intent(in) :: depth

    associate (unread => this, unread_depth => depth); end associate

    count = 1

  end function taylor_top_instants

  !===================================================================!
  ! Extends every component by Taylor, the top derivative read; an
  ! unknown of the first degree is left as it is
  !===================================================================!

  subroutine taylor_top_extended(this, history, times, at, x)

    class(taylor_top_extension), intent(in)    :: this
    real(dp)                   , intent(in)    :: history(:,:,:)
    real(dp)                   , intent(in)    :: times(:)
    real(dp)                   , intent(in)    :: at
    real(dp)                   , intent(inout) :: x(:,:)

    associate (unread => this, unread_history => history); end associate

    if (size(x, 1) < 3) return

    call advanced(x, at - times(size(times)))

  end subroutine taylor_top_extended

  !===================================================================!
  ! Returns the instants the last instant reads: itself
  !===================================================================!

  pure integer function last_instants(this, depth) result(count)

    class(last_instant), intent(in) :: this
    integer            , intent(in) :: depth

    associate (unread => this, unread_depth => depth); end associate

    count = 1

  end function last_instants

  !===================================================================!
  ! Leaves x, the last instant of the history, as it is
  !===================================================================!

  subroutine last_instant_extended(this, history, times, at, x)

    class(last_instant), intent(in)    :: this
    real(dp)           , intent(in)    :: history(:,:,:)
    real(dp)           , intent(in)    :: times(:)
    real(dp)           , intent(in)    :: at
    real(dp)           , intent(inout) :: x(:,:)

    associate (unread => this, unread_history => history, unread_times => times, unread_at => at, unchanged => x)
    end associate

  end subroutine last_instant_extended

  !===================================================================!
  ! Advances the components by h, from the value up, each the sum of
  ! those above it times h^i / i!
  !
  !      q^(j) <- q^(j) + h q^(j+1) + h^2/2! q^(j+2) + ...
  !===================================================================!

  subroutine advanced(x, h)

    real(dp), intent(inout) :: x(:,:)
    real(dp), intent(in)    :: h

    real(dp) :: term(size(x, 2)), factor
    integer  :: j, i

    do j = 1, size(x, 1) - 1

       term   = x(j, :)
       factor = 1.0_dp

       do i = j + 1, size(x, 1)
          factor = factor * h / real(i - j, dp)
          term   = term + factor * x(i, :)
       end do

       x(j, :) = term

    end do

  end subroutine advanced

  !===================================================================!
  ! Returns whether two starts extend a history alike: neither does, or
  ! both by one kind
  !===================================================================!

  logical function extended_alike(one, other) result(alike)

    class(history_extension), allocatable, intent(in) :: one, other

    alike = allocated(one) .eqv. allocated(other)

    if (alike .and. allocated(one)) alike = same_type_as(one, other)

  end function extended_alike

end module operation_start
