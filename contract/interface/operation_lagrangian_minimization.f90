!=====================================================================!
! The minimization of a Lagrangian, written once for both sides.
!
! The structure of the Lagrangian's second partials, without values,
! is partitioned onto the machine, by P when present, by the minimum
! cut when absent: the coupling comes from the Lagrangian's blocks,
! the design's included. The
! minimizer is M when present, otherwise Newton by least_time, which
! chooses the solver of least time on that share. Either is used only
! if its cost fits. Nothing here fills the second partials: a solver
! whose cost stores them fills them itself. z is split by the share
! while the minimization runs, and its halo priced by its own cost.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_lagrangian) operation_lagrangian_minimization

  use operation_hardware     , only : images
  use operation_linear_solver, only : least_time
  use operation_newton       , only : newton
  use operation_partitioner  , only : minimum_cut

  implicit none

contains

  module subroutine minimize(this, z, M, P)

    class(lagrangian)    , intent(in)            :: this
    class(abstract_field), intent(inout), target :: z
    class(minimizer)     , intent(in), optional  :: M
    class(partitioner)   , intent(in), optional  :: P

    type(images)          , target      :: machine
    class(partitioner)    , allocatable :: partitioning
    class(minimizer)      , allocatable :: figure
    type(least_time)                    :: chooser
    type(newton)                        :: default

    ! The partitioner, given or the minimum cut
    if (present(P)) then
       allocate(partitioning, source = P)
    else
       allocate(minimum_cut :: partitioning)
    end if

    ! The structure of the second partials, partitioned onto the
    ! machine: z split by the share for this minimization; every field
    ! L makes from z takes z's share
    allocate(z % share, source = partitioning % partition(this % structure(), machine))

    ! The minimizer, given or Newton by least time
    if (present(M)) then
       allocate(figure, source = M)
    else
       chooser % machine => machine
       chooser % z       => z
       allocate(default % solver, source = chooser)
       allocate(figure, source = default)
    end if

    if (machine % elapsed(figure % cost(this), z) >= huge(1.0_dp)) &
         & error stop 'minimize: the minimizer does not fit in memory'
    call figure % minimize(this, z)

    ! The share ends with the minimization
    deallocate(z % share)

  end subroutine minimize

end submodule operation_lagrangian_minimization
