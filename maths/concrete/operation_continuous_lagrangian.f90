!=====================================================================!
! Module for the continuous Lagrangian: its fields are coefficients in
! the family of the basis of Omega.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_lagrangian

  use iso_fortran_env           , only : dp => real64, int64
  use operation_field           , only : manifold, field, GREATER, ROOT, LOGARITHM, SINE, ADDITION => SUM
  use operation_matrix          , only : matrix
  use operation_lagrangian      , only : lagrangian, MULTIPLIERS, FREE
  use graph_incidence           , only : incidence_graph, GRAPH_SIDE_A
  use graph_structure           , only : structure
  use operation_expression      , only : CONSTANT
  use operation_polynomial      , only : polynomial
  use operation_sparse          , only : sparse
  use operation_continuous_field, only : continuous_field, continuous_residual

  implicit none

  private
  public :: continuous_lagrangian

  type, extends(lagrangian) :: continuous_lagrangian
   contains
     procedure :: fields                 => continuous_lagrangian_fields
     procedure :: value                  => continuous_value
     procedure :: partial                => continuous_partial
     procedure :: second_partial         => continuous_second_partial
     procedure :: block_entries          => continuous_block_entries
     procedure :: preconditioner_entries => continuous_preconditioner_entries
     procedure :: projection_error       => continuous_projection_error
     procedure :: structure              => continuous_structure
  end type continuous_lagrangian

  interface

     !----------------------------------------------------------------!
     ! Interface for the fields of the continuous Lagrangian; its
     ! body is in operation_lagrangian_fields.
     !----------------------------------------------------------------!

     module impure function continuous_lagrangian_fields(this) result(fields)
       class(continuous_lagrangian), intent(in)  :: this
       class(field)                , allocatable :: fields
     end function continuous_lagrangian_fields

  end interface

contains

  !=====================================================================!
  ! The value of the continuous Lagrangian at the solution: that of its
  ! integral, the one whose partial is dL/dz.
  !=====================================================================!

  recursive impure function continuous_value(this, solution) result(value)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution
    class(field)                , allocatable :: value, total

    allocate(total, source = this % manifold % integral(this))
    allocate(value, source = total % value(solution))

  end function continuous_value

  !=====================================================================!
  ! The partial of the continuous Lagrangian at the solution, dL/dz.
  !=====================================================================!

  impure function continuous_partial(this, solution) result(gradient)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution
    class(field)                , allocatable :: gradient, total

    allocate(total, source = this % manifold % integral(this))
    allocate(gradient, source = total % partial(solution))

  end function continuous_partial

  !=====================================================================!
  ! The action of the second partials of the continuous Lagrangian on v.
  !=====================================================================!

  impure function continuous_second_partial(this, solution, direction) result(action)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution, direction
    class(field)                , allocatable :: action
    type(continuous_field)      , allocatable :: product
    type(continuous_field)                    :: whole
    type(sparse)                              :: matrix
    real(dp)                    , allocatable :: partial(:)
    real(dp)                                  :: value

    select type (solution)
    class is (continuous_field)

       ! The second partials are made with the first
       call whole % add(this % manifold % integral(this))
       allocate(product, source = solution)
       allocate(partial(size(solution % numbers)))
       call whole % evaluate(solution, value, partial, matrix)
       product % numbers    = matrix % product(direction % values())
       product % integrated = .true.

    end select

    call move_alloc(product, action)

  end function continuous_second_partial

  !=====================================================================!
  ! The entries of block (row_block, column_block) at the solution,
  ! added into block, each at its row and its column within the block.
  !=====================================================================!

  impure subroutine continuous_block_entries(this, solution, row_block, column_block, block)

    class(continuous_lagrangian), intent(in)    :: this
    class(field)                , intent(in)    :: solution
    integer                     , intent(in)    :: row_block, column_block
    class(matrix)               , intent(inout) :: block
    type(continuous_field)                      :: whole
    type(sparse)                                :: second_partials
    class(incidence_graph)      , allocatable   :: graph
    real(dp)                    , allocatable   :: partial(:)
    real(dp)                                    :: value
    integer                                     :: item, range(2), first(MULTIPLIERS:FREE + 1)

    select type (solution)
    class is (continuous_field)

       call whole % add(this % manifold % integral(this))
       allocate(partial(size(solution % numbers)))
       call whole % evaluate(solution, value, partial, second_partials)
       call second_partials % complete()

       ! The numbers before each block, and before the end. The block of
       ! a field is told by the laws that fix it
       select type (laws => this % constraints)
       class is (continuous_residual)
          allocate(graph, source = laws % structure(solution % names()))
       end select

       first = size(solution % numbers)

       fields: do item = size(solution % integrand), 1, -1

          range                                                      = solution % number_range(item)
          first(:graph % owner_part(GRAPH_SIDE_A, int(item, int64))) = range(1) - 1

       end do fields

    end select

    entries: do item = 1, int(second_partials % num_entries)

       associate (row => second_partials % rows(item) - first(row_block), column => second_partials % columns(item) - first(column_block))

         if (row    < 1 .or. row    > first(row_block + 1) - first(row_block)) cycle entries
         if (column < 1 .or. column > first(column_block + 1) - first(column_block)) cycle entries

         call block % add(row, column, second_partials % values(item))

       end associate

    end do entries

  end subroutine continuous_block_entries

  !=====================================================================!
  ! The entries of the leading part of block (row_block, column_block)
  ! at the solution, added into matrix.
  !=====================================================================!

  impure subroutine continuous_preconditioner_entries(this, solution, row_block, column_block, block)

    class(continuous_lagrangian), intent(in)    :: this
    class(field)                , intent(in)    :: solution
    integer                     , intent(in)    :: row_block, column_block
    class(matrix)               , intent(inout) :: block

    error stop 'continuous_preconditioner_entries: its body is not written yet; the interface states only its contract'

  end subroutine continuous_preconditioner_entries

  !=====================================================================!
  ! The projection error of the continuous Lagrangian: its
  ! discretization error in the objective.
  !
  ! On its own basis, the residual weighted by the multipliers is zero
  ! once the laws hold there, so it tells nothing. Here the solution is
  ! taken onto the basis of one degree more. One step of Newton there
  ! changes the Lagrangian by -<gradient, H gradient>/2, with H the
  ! inverse of the second partials; the same step on the basis of the
  ! solution changes it by what the iteration has still left. The
  ! difference of the two is what the basis leaves out.
  !
  ! It is never below the rounding of the terms that the Lagrangian
  ! adds, since the objective is known no better than that.
  !=====================================================================!

  impure function continuous_projection_error(this, solution, rounding, share) result(projection_error)

    class(continuous_lagrangian), intent(in)                         :: this
    class(field)                , intent(in)                         :: solution
    real(dp)                    , intent(out), optional              :: rounding
    real(dp)                    , intent(out), allocatable, optional :: share(:)
    real(dp)                                                         :: projection_error
    type(continuous_field)                                           :: whole
    type(continuous_field)      , allocatable                        :: finer
    type(sparse)                                                     :: matrix
    real(dp)                    , allocatable                        :: partial(:), step(:)
    real(dp)                                                         :: value, change(0:1), term_rounding(0:1)
    integer                                                          :: raised, item, range(2)
    logical                                                          :: singular

    change        = 0.0_dp
    term_rounding = 0.0_dp

    select type (solution)
    class is (continuous_field)

       call whole % add(this % manifold % integral(this))

       bases: do raised = 0, 1

          if (allocated(finer)) deallocate(finer)

          allocate(finer, source = solution)
          finer % num_points = solution % num_points + raised
          ! The lines of every field, of the degree of the solution and
          ! of one more, and the numbers that have the same values
          fields: do item = 1, size(solution % portion)
             finer % portion(item) % line % degree = solution % portion(item) % line % degree + raised
          end do fields

          range = finer % number_range(size(finer % portion))

          deallocate(finer % numbers)
          allocate(finer % numbers(range(2)), source = 0.0_dp)

          call solution % provide_values(finer)

          if (allocated(partial)) deallocate(partial)

          allocate(partial(size(finer % numbers)))
          call whole % evaluate(finer, value, partial, matrix)
          call matrix % complete()
          term_rounding(raised) = 0.5_dp * epsilon(1.0_dp) * dot_product(abs(finer % numbers), matrix % magnitude(finer % numbers))
          call matrix % factor(singular)

          if (singular) error stop 'continuous_projection_error: the second partials of L are singular'

          step           = matrix % solve(partial)
          change(raised) = -0.5_dp * dot_product(partial, step)

       end do bases

    end select

    projection_error = change(1) - change(0)

    if (abs(projection_error) < maxval(term_rounding)) projection_error = maxval(term_rounding)

    if (present(rounding)) rounding = maxval(term_rounding)
    if (present(share))    call divide(share)

  contains

    !===================================================================!
    ! Divides the change that the step makes on the basis of one degree
    ! more among the cells of the basis, along each coordinate that has
    ! its cells. Each number has its part of the change, in the cell of
    ! its function; a function of two cells has half in each.
    !===================================================================!

    impure subroutine divide(share)

      real(dp), intent(out), allocatable :: share(:)
      integer                            :: item, direction, number, stride, place, cell, range(2)

      select type (basis => this % manifold % basis)
      class is (polynomial)

         allocate(share(basis % num_cells), source = 0.0_dp)

         fields: do item = 1, size(finer % portion)

            range  = finer % number_range(item)
            stride = 1

            axes: do direction = 1, size(finer % portion(item) % line)

               associate (line => finer % portion(item) % line(direction))

                 own_cells: if (line % has_cells_of(basis)) then

                    numbers: do number = range(1), range(2)

                       place = mod((number - range(1)) / stride, int(line % number_of_basis_functions()))
                       cell  = min(place / (line % degree - line % continuity) + 1, line % num_cells)

                       ! The function before the first of the cell's own
                       ! ones is that of the cell before it too
                       two_cells: if (cell > 1 .and. mod(place, line % degree - line % continuity) <= line % continuity) then
                          share(cell - 1:cell) = share(cell - 1:cell) + 0.5_dp * partial(number) * step(number)
                       else
                          share(cell) = share(cell) + partial(number) * step(number)
                       end if two_cells

                    end do numbers

                 end if own_cells

                 stride = stride * int(line % number_of_basis_functions())

               end associate

            end do axes
         end do fields

         share = abs(share)

      class default
         allocate(share(0))
      end select

    end subroutine divide

  end function continuous_projection_error

  !=====================================================================!
  ! The structure of the second partials of the continuous Lagrangian,
  ! without values. The fields are side A, in their blocks, and the
  ! entries side B, row after row. An entry joins its row, with the role
  ! +1, and its column, with the role -1; one on the diagonal joins its
  ! row alone. The places are read at numbers without a relation among
  ! them, where no entry vanishes but those that vanish everywhere.
  !=====================================================================!

  impure function continuous_structure(this) result(graph)

    class(continuous_lagrangian), intent(in)  :: this
    class(incidence_graph)      , allocatable :: graph
    type(structure)             , allocatable :: places
    class(field)                , allocatable :: solution
    class(incidence_graph)      , allocatable :: blocks
    type(continuous_field)                    :: whole
    type(sparse)                              :: second_partials
    real(dp)                    , allocatable :: partial(:)
    integer(int64)              , allocatable :: part(:), row(:), column(:), entry(:)
    logical                     , allocatable :: coupling(:)
    real(dp)                                  :: value
    integer                                   :: item, place, range(2)

    allocate(solution, source = this % fields())

    select type (solution)
    class is (continuous_field)

       ! The larger of two operands reads one of them at a number, and
       ! their sum has the places of both. The constants too are without
       ! a relation, so that no two parts of a term cancel
       call whole % add(this % manifold % integral(this))

       portions: do item = 1, size(whole % integrand)

          associate (integrand => whole % integrand(item))

            where (integrand % node(1, :integrand % num_nodes) == GREATER) integrand % node(1, :integrand % num_nodes) = ADDITION

            ! A root and a logarithm are read as a sine, which every
            ! number has and whose partials have the same places
            where (integrand % node(1, :integrand % num_nodes) == ROOT .or. integrand % node(1, :integrand % num_nodes) == LOGARITHM) &
                 & integrand % node(1, :integrand % num_nodes) = SINE

            where (integrand % node(1, :integrand % num_nodes) == CONSTANT)
               integrand % number(:integrand % num_nodes) = integrand % number(:integrand % num_nodes) * (1.0_dp + 0.01_dp * sin([(real(place, dp), place = 1, integrand % num_nodes)]))
            end where

          end associate

       end do portions

       solution % numbers = [(2.0_dp + sin(real(item, dp)), item = 1, size(solution % numbers))]
       allocate(partial(size(solution % numbers)))
       call whole % evaluate(solution, value, partial, second_partials)
       call second_partials % complete()

       ! The block of a field is told by the laws that fix it, and each
       ! of its numbers is in that block
       select type (laws => this % constraints)
       class is (continuous_residual)
          allocate(blocks, source = laws % structure(solution % names()))
       end select

       allocate(part(size(solution % numbers)))

       fields: do item = 1, size(solution % integrand)

          range                   = solution % number_range(item)
          part(range(1):range(2)) = blocks % owner_part(GRAPH_SIDE_A, int(item, int64))

       end do fields

    end select

    ! complete puts the entries column after column. The matrix is
    ! symmetric, so its columns are read as its rows
    row      = second_partials % columns
    column   = second_partials % rows
    entry    = [(int(item, int64), item = 1, size(row))]
    coupling = row /= column
    allocate(places)

    call places % construct([row, pack(column, coupling)], [entry, pack(entry, coupling)], &
         & [spread(1, 1, size(row)), spread(-1, 1, count(coupling))], part, part(row), int(FREE, int64))

    call move_alloc(places, graph)

  end function continuous_structure

end module operation_continuous_lagrangian
