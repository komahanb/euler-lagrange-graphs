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

  use operation_machine         , only : machine
  use operation_least_time      , only : least_time
  use operation_newton          , only : newton
  use operation_minimum_cut     , only : minimum_cut
  use operation_field_functions , only : integral
  use operation_continuous_field, only : continuous_field
  use operation_discrete_field  , only : discrete_field
  use operation_sparse_matrix   , only : sparse_matrix

  implicit none

contains

  !=====================================================================!
  ! The minimization of L from z, or from guess when present, with M
  ! and P when present, and the only loop over enrichments: a
  ! minimization, then one enrichment, for as long as the estimate
  ! falls.
  !=====================================================================!

  module impure subroutine minimize(this, z, M, P, guess)

    class(lagrangian)  , intent(in)            :: this
    class(field)       , intent(inout), target :: z
    class(minimizer)   , intent(in), optional  :: M
    class(partitioner) , intent(in), optional  :: P
    class(field)       , intent(in), optional  :: guess
    type(machine)                              :: hardware
    class(partitioner) , allocatable           :: partitioning
    class(field)       , allocatable           :: distance, start, solution
    type(sparse_matrix)                        :: matrix
    real(dp)           , allocatable           :: partial(:)
    real(dp)                                   :: previous, value
    integer                                    :: item, place, own_range(2), guess_range(2)
    logical                                    :: singular

    ! The partitioner: P, or the minimum cut
    choose_partitioner: if (present(P)) then
       allocate(partitioning, source = P)
    else
       allocate(minimum_cut :: partitioning)
    end if choose_partitioner

    ! The values that guess gives, on either side: add takes a field of
    ! the other side onto the manifold of z. As laws, the values are
    ! those where the integral of half the squares of the equations is
    ! least. That is quadratic in z, so one step of Newton gives them
    first_values: if (present(guess)) then

       ! A field of numbers on the manifold of z, which add takes to z
       allocate(start, source = z)

       select type (z)
       class is (discrete_field)

          deallocate(start)
          allocate(start, source = z % prolongation(z % origin % manifold))

       end select

       select type (guess)
       class is (residual)

          select type (start)
          class is (continuous_field)

             allocate(distance, source = start)

             select type (distance)
             class is (continuous_field)

                deallocate(distance % numbers, distance % assembly % term)

                laws: do item = 1, size(guess % laws)

                   if (guess % laws(item) % inequality) error stop 'minimize: a guess is made of equations'

                   call distance % add(integral(guess % laws(item) % equation ** 2 / 2.0_dp, guess % laws(item) % slice))

                end do laws

                allocate(partial(size(start % numbers)))
                call distance % assembly % evaluate(start % numbers, value, partial, matrix)

             end select

             unit_diagonal: do item = 1, size(partial)
                if (all(matrix % row(:matrix % num_entries) /= item)) call matrix % add([item], [item], reshape([1.0_dp], [1, 1]))
             end do unit_diagonal

             call matrix % complete()
             call matrix % factor(singular)

             if (singular) error stop 'minimize: the guess does not determine every unknown that it reads'

             start % numbers = start % numbers - matrix % solve(partial)

          end select

       class default

          allocate(solution, source = guess)

          select type (guess)
          class is (discrete_field)

             deallocate(solution)
             allocate(solution, source = guess % prolongation(guess % origin % manifold))

          end select

          select type (solution)
          class is (continuous_field)

             select type (start)
             class is (continuous_field)

                ! Each unknown of z that the solution has takes its
                ! numbers, on the same basis
                unknowns: do item = 1, size(start % assembly % unknown)

                   place = findloc(solution % assembly % unknown % name == start % assembly % unknown(item) % name, .true., dim = 1)

                   if (place == 0) cycle unknowns

                   associate (own => start % assembly % unknown(item), reference => solution % assembly % unknown(place))

                     if (any(own % argument .neqv. reference % argument) .or. any(own % argument .and. (own % basis % num_cells /= reference % basis % num_cells &
                          & .or. own % basis % degree /= reference % basis % degree .or. own % basis % continuity /= reference % basis % continuity))) &
                          & error stop 'minimize: a guess on another basis is not written yet'

                     own_range   = start % assembly % numbers(own % name)
                     guess_range = solution % assembly % numbers(reference % name)

                   end associate

                   start % numbers(own_range(1):own_range(2)) = solution % numbers(guess_range(1):guess_range(2))

                end do unknowns

             end select

          end select

       end select

       call z % multiply(0.0_dp)
       call z % add(start)

    end if first_values

    previous = huge(1.0_dp)

    enrichments: do

       ! The structure on this basis, partitioned onto the machine; z is
       ! split by the share, and every field that L makes from z takes
       ! z's share
       allocate(z % share, source = partitioning % partition(this % structure(), hardware))

       ! The minimizer on this basis, M or Newton with least_time, made
       ! again on every basis and gone at the end of it, so its forms
       ! and least_time's choice are made once, from the structure on
       ! this basis, and none outlives it. M is intent(in) and never
       ! written: each basis copies M as it was passed in, so the copy
       ! starts with no pick or forms that a basis before made
       block

         class(minimizer), allocatable :: figure
         type(least_time)              :: chooser
         type(newton)                  :: default

         choose_minimizer: if (present(M)) then
            allocate(figure, source = M)
         else

            allocate(default % solver, source = chooser)
            allocate(figure, source = default)

         end if choose_minimizer

         ! The minimizer, if the memory model admits it
         if (.not. hardware % admits(figure % demand(this, z), z)) &
              & error stop 'minimize: the memory model does not admit the minimizer'

         call figure % minimize(this, z)

       end block

       deallocate(z % share)

       ! Stop when the estimate no longer falls; otherwise one
       ! enrichment of the basis by the residual of L, the estimate the
       ! goal error, in which z is restricted onto the new unisolvent
       ! points and prolonged onto the enriched basis, and stop when the
       ! basis enriches nothing
       if (z % outcome % estimate >= previous) exit

       previous = z % outcome % estimate

       if (.not. this % manifold % enrich(z, this % partial(z), z % outcome % estimate)) exit

    end do enrichments

  end subroutine minimize

end submodule operation_lagrangian_minimization
