!=====================================================================!
! The minimization of a Lagrangian, written once for both sides.
!
! The partitioner is P when present and the minimum cut otherwise. The
! minimizer is M when present and otherwise Newton with least_time,
! which chooses the solver of least time on the share. On each basis,
! the structure of the second partials of L, without values, is
! partitioned onto the machine, z is split by the share, and the
! minimizer is used if the memory model admits its demand.
!
! The minimizer follows the structure as a field follows its manifold:
! it is made again on every basis and lives for that basis alone, so
! its forms and least_time's choice are made once on each basis, from
! the structure read from the manifold, and nothing on the solver side
! outlives the basis it was made on. There is no reset and no flag.
!
! The manifold then does one enrichment of its basis by the residual of
! L against the estimate as the goal error: z is restricted onto the
! new unisolvent points and prolonged onto the enriched basis, so the
! next minimization starts from it. This is the only loop over
! enrichments, and its only stopping test is the estimate: it stops
! when the estimate no longer falls, or when the basis enriches
! nothing.
!
! Nothing here fills the second partials: a solver fills the blocks it
! holds, each in its form.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_lagrangian) operation_lagrangian_minimization

  use operation_machine    , only : machine
  use operation_least_time , only : least_time
  use operation_newton     , only : newton
  use operation_minimum_cut, only : minimum_cut

  implicit none

contains

  !=====================================================================!
  ! Minimizes L from z, or from the values that guess gives to z: one
  ! minimization on each basis, for as long as the estimate falls.
  !=====================================================================!

  recursive module impure subroutine minimize(this, z, M, P, guess)

    class(lagrangian) , intent(in)            :: this
    class(field)      , intent(inout), target :: z
    class(minimizer)  , intent(in), optional  :: M
    class(partitioner), intent(in), optional  :: P
    class(field)      , intent(in), optional  :: guess
    type(machine)                             :: hardware
    class(partitioner), allocatable           :: partitioning
    class(minimizer)  , allocatable           :: method
    real(dp)                                  :: previous_estimate

    if (present(P))       allocate(partitioning, source = P)
    if (.not. present(P)) allocate(minimum_cut :: partitioning)

    if (present(guess)) call guess % provide_values(z)

    previous_estimate = huge(1.0_dp)

    enrichments: do

       ! Each field that L makes from z takes the share of z
       allocate(z % share, source = partitioning % partition(this % structure(), hardware))

       ! The method is made again on each basis, since what it chooses
       ! follows from the structure on that basis
       if (present(M))       allocate(method, source = M)
       if (.not. present(M)) allocate(method, source = newton(least_time()))

       if (.not. hardware % admits(method % demand(this, z), z)) error stop 'minimize: the memory model does not admit the minimizer'

       call method % minimize(this, z)
       deallocate(method, z % share)

       if (z % outcome % estimate >= previous_estimate) exit enrichments

       previous_estimate = z % outcome % estimate

       if (.not. this % manifold % enrich(z, this % partial(z), z % outcome % estimate)) exit enrichments

    end do enrichments

  end subroutine minimize

end submodule operation_lagrangian_minimization
