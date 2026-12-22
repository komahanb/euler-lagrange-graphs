!=====================================================================!
! The minimization of a Lagrangian, written once for both sides.
!
! The partitioner is P when present, the minimum cut when absent; the
! minimizer is M when present, otherwise Newton by least_time, which
! chooses the solver of least time on the share. On each basis the
! structure of L's second partials, without values, is partitioned
! onto the machine, z split by the share, and the minimizer used if
! the memory model admits its demand. Then the manifold enriches its
! basis by the residual of L against the goal error, while an
! enrichment lowers the goal error.
!
! Nothing here fills the second partials: a solver fills the blocks
! it stores, each in its form.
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

    type(images)                    :: machine
    class(partitioner), allocatable :: partitioning
    class(minimizer)  , allocatable :: figure
    type(least_time)                :: chooser
    type(newton)                    :: default
    real(dp)                        :: previous

    ! The partitioner, given or the minimum cut
    if (present(P)) then
       allocate(partitioning, source = P)
    else
       allocate(minimum_cut :: partitioning)
    end if

    ! The minimizer, given or Newton by least time
    if (present(M)) then
       allocate(figure, source = M)
    else
       allocate(default % solver, source = chooser)
       allocate(figure, source = default)
    end if

    previous = huge(1.0_dp)

    do

       ! The structure on this basis, partitioned onto the machine: z
       ! split by the share; every field L makes from z takes z's share
       allocate(z % share, source = partitioning % partition(this % structure(), machine))

       ! The minimizer, if the memory model admits it
       if (.not. machine % admits(figure % demand(this, z), z)) &
            & error stop 'minimize: the memory model does not admit the minimizer'
       call figure % minimize(this, z)
       deallocate(z % share)

       ! The basis enriched by the residual of L against the goal error,
       ! while an enrichment lowers the goal error
       if (z % outcome % estimate >= previous) exit
       previous = z % outcome % estimate
       if (.not. this % manifold % enrich(z, this % stationarity(z), z % outcome % estimate)) exit

    end do

  end subroutine minimize

end submodule operation_lagrangian_minimization
