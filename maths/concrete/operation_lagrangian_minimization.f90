!=====================================================================!
! The minimization of a Lagrangian, written once for both sides.
!
! The partitioner is the minimum cut unless one is given. The minimizer
! is Newton with least_time unless one is given; least_time chooses the
! solver of least time on the share. On each basis, the structure of
! the second partials of the Lagrangian, without values, is partitioned
! onto the machine, the solution is split by the share, and the
! minimizer is used if the memory model admits its demand.
!
! The minimizer follows the structure as a field follows its manifold:
! it is made again on every basis and lives for that basis alone, so
! its forms and least_time's choice are made once on each basis, from
! the structure read from the manifold, and nothing on the solver side
! outlives the basis it was made on. There is no reset and no flag.
!
! The manifold then does one enrichment of its basis by the residual of
! the Lagrangian against the estimate as the goal error: the solution
! is restricted onto the new unisolvent points and prolonged onto the
! enriched basis, so the next minimization starts from it. This is the
! only loop over enrichments, and its only stopping test is the
! estimate: it stops when the estimate no longer falls, or when the
! basis enriches nothing.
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
  ! Minimizes the Lagrangian from the solution, or from the values that
  ! guess gives to the solution: one minimization on each basis, for as
  ! long as the estimate falls.
  !=====================================================================!

  recursive module impure subroutine minimize(this, solution, given_minimizer, given_partitioner, guess, given_network)

    class(lagrangian) , intent(in)              :: this
    class(field)      , intent(inout), target   :: solution
    class(minimizer)  , intent(in), optional    :: given_minimizer
    class(partitioner), intent(in), optional    :: given_partitioner
    class(field)      , intent(in), optional    :: guess
    class(network)    , intent(inout), optional :: given_network
    type(machine)                               :: hardware
    type(minimum_cut)                           :: default_partitioner
    class(minimizer)  , allocatable             :: basis_minimizer
    type(memory)                                :: demand
    real(dp)                                    :: previous_estimate

    ! A network beside the problem is added to it, and the sum is
    ! minimized here
    learner: if (present(given_network)) then

       call given_network % minimize(this, solution, given_minimizer, given_partitioner, guess)
       return

    end if learner

    if (present(guess)) call guess % provide_values(solution)

    previous_estimate = huge(1.0_dp)

    enrichments: do

       ! Each part of the machine takes its share of the solution
       if (present(given_partitioner))       allocate(solution % share, source = given_partitioner % partition(this % structure(), hardware))
       if (.not. present(given_partitioner)) allocate(solution % share, source = default_partitioner % partition(this % structure(), hardware))

       ! The minimizer is made again on each basis: what it chooses
       ! follows from the structure on that basis
       if (present(given_minimizer))       allocate(basis_minimizer, source = given_minimizer)
       if (.not. present(given_minimizer)) allocate(basis_minimizer, source = newton(least_time()))

       ! The memory that the minimizer needs, against that of the
       ! machine
       demand = basis_minimizer % demand(this, solution)

       if (.not. hardware % admits(demand, solution)) error stop 'minimize: the machine has too little memory for the minimizer'

       call basis_minimizer % minimize(this, solution)
       deallocate(basis_minimizer, solution % share)

       if (solution % outcome % estimate >= previous_estimate) exit enrichments

       previous_estimate = solution % outcome % estimate

       if (.not. this % manifold % enrich(solution, this % partial(solution), solution % outcome % estimate)) exit enrichments

    end do enrichments

  end subroutine minimize

end submodule operation_lagrangian_minimization
