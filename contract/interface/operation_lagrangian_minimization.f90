!=====================================================================!
! The minimization of a Lagrangian, written once for both sides.
!
! The partitioner is P when present and the minimum cut otherwise. The
! minimizer is M when present and otherwise Newton with least_time,
! which chooses the solver of least time on the share. On each basis,
! the structure of the second partials of L, without values, is
! partitioned onto the machine, z is split by the share, and the
! minimizer is used if the memory model admits its demand. The manifold
! then does one enrichment of its basis by the residual of L against
! the estimate as the goal error: z is restricted onto the new
! unisolvent points and prolonged onto the enriched basis, so the next
! minimization starts from it. This is the only loop over
! enrichments, and its only stopping test is the estimate: it stops
! when the estimate no longer falls, or when the basis enriches
! nothing.
!
! Nothing here fills the second partials: a solver fills the blocks it
! stores, each in its form.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_lagrangian) operation_lagrangian_minimization

  use operation_hardware     , only : machine
  use operation_linear_solver, only : least_time
  use operation_newton       , only : newton
  use operation_partitioner  , only : minimum_cut

  implicit none

contains

  !=====================================================================!
  ! The minimization of L from z, with M and P when present, and the
  ! only loop over enrichments: a minimization, then one enrichment,
  ! for as long as the estimate falls.
  !=====================================================================!

  module impure subroutine minimize(this, z, M, P)

    class(lagrangian) , intent(in)            :: this
    class(field)      , intent(inout), target :: z
    class(minimizer)  , intent(in), optional  :: M
    class(partitioner), intent(in), optional  :: P
    type(machine)                             :: hardware
    class(partitioner), allocatable           :: partitioning
    class(minimizer)  , allocatable           :: figure
    type(least_time)                          :: chooser
    type(newton)                              :: default
    real(dp)                                  :: previous

    ! The partitioner: P, or the minimum cut
    choose_partitioner: if (present(P)) then
       allocate(partitioning, source = P)
    else
       allocate(minimum_cut :: partitioning)
    end if choose_partitioner

    ! The minimizer: M, or Newton with least_time
    choose_minimizer: if (present(M)) then
       allocate(figure, source = M)
    else

       allocate(default % solver, source = chooser)
       allocate(figure, source = default)

    end if choose_minimizer

    previous = huge(1.0_dp)

    enrichments: do

       ! The structure on this basis, partitioned onto the machine; z is
       ! split by the share, and every field that L makes from z takes
       ! z's share
       allocate(z % share, source = partitioning % partition(this % structure(), hardware))

       ! The minimizer, if the memory model admits it
       if (.not. hardware % admits(figure % demand(this, z), z)) &
            & error stop 'minimize: the memory model does not admit the minimizer'

       call figure % minimize(this, z)
       deallocate(z % share)

       ! Stop when the estimate no longer falls; otherwise one
       ! enrichment of the basis by the residual of L, the estimate the
       ! goal error, in which z is restricted onto the new unisolvent
       ! points and prolonged onto the enriched basis, and stop when the
       ! basis enriches nothing
       if (z % outcome % estimate >= previous) exit

       previous = z % outcome % estimate

       if (.not. this % manifold % enrich(z, this % stationarity(z), z % outcome % estimate)) exit

    end do enrichments

  end subroutine minimize

end submodule operation_lagrangian_minimization
