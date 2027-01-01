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
! The manifold then does one enrichment of its basis against the
! projection error of the Lagrangian as the goal error. The Lagrangian
! states its fields on the enriched basis, and they take the values of
! the solution, so the next minimization starts from it. The new
! unisolvent points are checked: they give R P = I to round-off, and an
! adjoint error above round-off is reported in the outcome. So the
! minimization is of the form and of the factors: the basis is the
! form, and the coefficients on it are the factors. On a locked basis
! the form is given, and the coefficients that the minimizer found are
! the solution.
!
! This is the only loop over enrichments, and its only stopping test is
! the projection error: it stops when the projection error no longer
! falls, or when the basis enriches nothing. Where the minimizer could
! not advance, the projection error is not known, so the basis enriches
! once more, from where the solution stands, for as long as the machine
! has the memory. An enrichment after which the projection error did
! not fall is undone, so the basis that is left is the last one that
! made it fall, and a minimization from a solution that leaves nothing
! out leaves the basis as it was.
!
! Nothing here fills the second partials: a solver fills the blocks it
! holds, each in its form.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_lagrangian) operation_lagrangian_minimization

  use operation_field      , only : basis
  use graph_incidence      , only : incidence_graph, GRAPH_SIDE_A
  use operation_machine    , only : machine
  use operation_least_time , only : least_time
  use operation_newton     , only : newton
  use operation_minimum_cut, only : minimum_cut

  implicit none

contains

  !=====================================================================!
  ! Minimizes the Lagrangian from the solution, or from the values that
  ! guess gives to the solution: one minimization on each basis, for as
  ! long as the projection error falls.
  !=====================================================================!

  recursive module impure subroutine minimize(this, solution, given_minimizer, given_partitioner, guess, given_network)

    class(lagrangian)     , intent(in)              :: this
    class(field)          , intent(inout), target   :: solution
    class(minimizer)      , intent(in), optional    :: given_minimizer
    class(partitioner)    , intent(in), optional    :: given_partitioner
    class(field)          , intent(in), optional    :: guess
    class(network)        , intent(inout), optional :: given_network
    type(machine)                                   :: hardware
    type(minimum_cut)                               :: default_partitioner
    class(minimizer)      , allocatable             :: basis_minimizer
    type(memory)                                    :: demand
    class(manifold)       , allocatable, target     :: unisolvent_points
    class(field)          , allocatable             :: enriched_solution, nodal_solution, previous_solution
    class(basis)          , allocatable             :: previous_basis
    class(incidence_graph), allocatable             :: members
    real(dp)                                        :: previous_error, gap
    logical                                         :: is_undone   ! the last enrichment

    ! A network beside the problem is added to it, and the sum is
    ! minimized here
    learner: if (present(given_network)) then

       call given_network % minimize(this, solution, given_minimizer, given_partitioner, guess)
       return

    end if learner

    if (present(guess)) call guess % provide_values(solution)

    previous_error = huge(1.0_dp)
    is_undone      = .false.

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

       memory_ends: if (.not. hardware % admits(demand, solution)) then

          if (.not. allocated(previous_solution)) error stop 'minimize: the machine has too little memory for the minimizer'

          deallocate(basis_minimizer, solution % share)

          is_undone = .true.
          exit enrichments

       end if memory_ends

       ! The projection error is that of this minimization: one that
       ! the minimizer does not read is zero, and enriches nothing
       solution % outcome % projection_error = 0.0_dp
       solution % outcome % rounding         = 0.0_dp
       solution % outcome % share            = [real(dp) ::]

       call basis_minimizer % minimize(this, solution)
       deallocate(basis_minimizer, solution % share)

       is_undone = solution % outcome % is_stationary .and. solution % outcome % projection_error >= previous_error

       if (is_undone) exit enrichments

       ! The last basis on which the solution is stationary, or the last
       ! one where it was on none
       former: if (solution % outcome % is_stationary .or. previous_error >= huge(1.0_dp)) then

          previous_error = solution % outcome % projection_error

          if (allocated(previous_basis)) deallocate(previous_basis, previous_solution)

          allocate(previous_basis, source = this % manifold % basis)
          allocate(previous_solution, source = solution)

       end if former

       ! Nothing to enrich where the basis leaves nothing out: the
       ! projection error is at the rounding of the objective
       if (solution % outcome % projection_error <= solution % outcome % rounding) exit enrichments

       if (.not. this % manifold % basis % enrich(solution % outcome % share)) exit enrichments

       ! The fields of the Lagrangian on the enriched basis take the
       ! values of the solution, and the solution takes their basis
       allocate(enriched_solution, source = this % fields())
       allocate(members, source = this % structure())

       ! An enrichment that does not reach the fields is undone. The
       ! fields of an objective alone are on the basis of its solution,
       ! so they have as many numbers as before. The fields of a
       ! Lagrangian on several manifolds are not all on the basis that
       ! was enriched, and the enrichment of the others is not written
       ! yet
       is_undone = members % count(GRAPH_SIDE_A) /= size(enriched_solution % numbers) .or. size(enriched_solution % numbers) == size(solution % numbers)

       if (is_undone) exit enrichments

       deallocate(members)

       call solution % provide_values(enriched_solution)
       call solution % multiply(0.0_dp)
       call solution % add(enriched_solution)

       ! The new unisolvent points give the left inverse, R P = I, to
       ! round-off. Adjointness, R^T M_h = M P: where its error is above
       ! round-off, it is reported in the outcome of the solution
       allocate(unisolvent_points, source = this % manifold % basis % unisolvent_points(this % manifold))
       allocate(nodal_solution, source = solution % restriction(unisolvent_points))

       if (this % manifold % inverse_error(nodal_solution) > epsilon(1.0_dp) * sqrt(unisolvent_points % inner_product(nodal_solution, nodal_solution))) &
            & error stop 'minimize: the unisolvent points do not hold R P = I'

       gap = this % manifold % adjoint_error(solution, nodal_solution)

       solution % outcome % adjoint_error = merge(gap, 0.0_dp, gap > epsilon(1.0_dp) * sqrt(this % manifold % inner_product(solution, solution)))

       deallocate(enriched_solution, nodal_solution, unisolvent_points)

    end do enrichments

    ! The basis before the enrichment that is undone, and the solution
    ! on it, are left
    undone: if (is_undone) then

       deallocate(this % manifold % basis)
       allocate(this % manifold % basis, source = previous_basis)

       call solution % multiply(0.0_dp)
       call solution % add(previous_solution)

       solution % outcome = previous_solution % outcome

    end if undone

  end subroutine minimize

end submodule operation_lagrangian_minimization
