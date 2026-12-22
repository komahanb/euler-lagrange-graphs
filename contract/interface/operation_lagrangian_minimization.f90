!=====================================================================!
! The minimization of a Lagrangian, written once for both sides.
!
! The problem graph is the structure of the second partials, every
! block in the whole numbering, filled once it is known to fit; it is
! partitioned onto the machine by P when present, by the minimum cut
! when absent. The partition then prices each solver: a part's share
! of the work at its processor's rate, its halo over its links, its
! share of the bytes within its processor's memory, the slowest part
! the time. M, when present, is used if it fits; when
! absent, Newton by the linear solver of least time that fits.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_lagrangian) operation_lagrangian_minimization

  use operation_manifold     , only : continuous_manifold
  use operation_storage      , only : sparse, UNKNOWNS
  use operation_hardware     , only : images, PROCESSORS, LINKS
  use operation_linear_solver, only : linear_solver, dense_direct, gauss_seidel, multigrid, &
       & gmres, inner_solve, leading_part, elimination
  use operation_newton       , only : newton
  use operation_partitioner  , only : minimum_cut

  implicit none

contains

  module subroutine minimize(this, z, M, P)

    class(lagrangian)    , intent(in)           :: this
    class(abstract_field), intent(inout)        :: z
    class(minimizer)     , intent(in), optional :: M
    class(partitioner)   , intent(in), optional :: P

    type(images)                        :: machine
    type(minimum_cut)                   :: cut
    type(sparse)                        :: problem
    class(incidence_graph), allocatable :: share
    class(minimizer)      , allocatable :: given
    class(linear_solver)  , allocatable :: chosen
    type(newton)                        :: figure
    type(dense_direct)                  :: direct
    type(gauss_seidel)                  :: sweep
    type(multigrid)                     :: hierarchy
    type(leading_part)                  :: leading
    type(gmres)                         :: krylov, coarse, fine
    type(inner_solve)                   :: inner
    type(elimination)                   :: eliminated
    real(dp)                            :: least, bytes, memory
    integer(int64)                      :: processor
    integer                             :: a, b

    ! The structure fits in the machine's memory: a value and two
    ! indices an entry
    bytes = 0.0_dp
    do a = MULTIPLIERS, DESIGN
       do b = MULTIPLIERS, DESIGN
          bytes = bytes + 24.0_dp * real(this % nonzeros(a, b), dp)
       end do
    end do
    memory = 0.0_dp
    do processor = 1, machine % count(PROCESSORS)
       memory = memory + machine % memory(processor)
    end do
    if (bytes > memory) error stop 'minimize: the second partials do not fit in memory'

    ! The problem graph, every block in the whole numbering
    do a = MULTIPLIERS, DESIGN
       do b = MULTIPLIERS, DESIGN
          call this % block_entries(z, a, b, problem)
       end do
    end do
    call problem % complete()

    ! The partition onto the machine
    if (present(P)) then
       share = P % partition(problem % graph, machine)
    else
       share = cut % partition(problem % graph, machine)
    end if

    ! A minimizer given is used, if it fits
    if (present(M)) then
       if (seconds(M % cost(this)) >= huge(1.0_dp)) error stop 'minimize: the minimizer given does not fit in memory'
       allocate(given, source = M)
       call given % minimize(this, z)
       return
    end if

    ! Otherwise Newton, by the linear solver of least time that fits
    least = huge(1.0_dp)
    call consider(direct)
    call consider(sweep)
    call consider(hierarchy)

    allocate(krylov % inner, source = leading)
    call consider(krylov)

    allocate(eliminated % inner, source = krylov)
    call consider(eliminated)

    select type (omega => z % manifold)
    class is (continuous_manifold)
       allocate(coarse % inner, source = leading)
       allocate(inner % inner, source = coarse)
       inner % manifold => omega % points
       allocate(fine % inner, source = inner)
       call consider(fine)
    end select

    if (.not. allocated(chosen)) error stop 'minimize: no solver fits in memory'
    allocate(figure % solver, source = chosen)
    call figure % minimize(this, z)

  contains

    ! The solver, chosen when it fits and is faster than any before it
    subroutine consider(candidate)

      class(linear_solver), intent(in) :: candidate

      real(dp) :: t

      t = seconds(candidate % cost(this))
      if (t >= least) return

      least = t
      if (allocated(chosen)) deallocate(chosen)
      allocate(chosen, source = candidate)

    end subroutine consider

    ! The time of a cost on the partitioned machine: each part's share
    ! of the work on its processor, and its halo, one value a member,
    ! over the slowest of its processor's links, once; the slowest part.
    ! Huge when a share does not fit in its processor's memory
    function seconds(c) result(t)

      type(cost), intent(in) :: c
      real(dp)               :: t

      type(cost)                  :: work, exchange
      real(dp)                    :: fraction, part_time
      integer(int64), allocatable :: connections(:)
      integer(int64)              :: part, link

      t = 0.0_dp
      do part = 1, share % num_parts()

         fraction = real(size(share % owned(UNKNOWNS, part)), dp) / real(share % count(UNKNOWNS), dp)
         work     = cost(operations = fraction * c % operations, bytes = fraction * c % bytes)
         if (work % bytes > machine % memory(part)) then
            t = huge(1.0_dp)
            return
         end if
         part_time = machine % time(PROCESSORS, part, work)

         exchange = cost(operations = 0.0_dp, bytes = 8.0_dp * real(size(share % halo(UNKNOWNS, part)), dp))
         connections = machine % incident(PROCESSORS, part)
         do link = 1, size(connections, kind = int64)
            part_time = max(part_time, machine % time(PROCESSORS, part, work) &
                 & + machine % time(LINKS, connections(link), exchange))
         end do

         t = max(t, part_time)

      end do

    end function seconds

  end subroutine minimize

end submodule operation_lagrangian_minimization
