!=====================================================================!
! Module for the continuous Lagrangian: its fields are coefficients in
! the family of the basis of Omega.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_lagrangian

  use iso_fortran_env           , only : dp => real64, int64
  use operation_field           , only : manifold, field
  use operation_matrix          , only : matrix
  use operation_lagrangian      , only : lagrangian, MULTIPLIERS, DESIGN
  use graph_incidence           , only : incidence_graph
  use graph_structure           , only : structure
  use operation_expression      , only : expression, UNKNOWN, PRODUCT, CONSTANT, GREATER, ROOT, LOGARITHM, SINE, ADDITION => SUM
  use operation_polynomial      , only : polynomial, quadrature
  use operation_sparse          , only : sparse
  use operation_continuous_field, only : continuous_field, NUM_AXES

  implicit none

  private
  public :: continuous_lagrangian

  type, extends(lagrangian) :: continuous_lagrangian
   contains
     procedure          :: unknowns               => continuous_unknowns
     procedure          :: partial                => continuous_partial
     procedure          :: second_partial         => continuous_second_partial
     procedure          :: block_entries          => continuous_block_entries
     procedure          :: preconditioner_entries => continuous_preconditioner_entries
     procedure          :: estimate               => continuous_estimate
     procedure          :: structure              => continuous_structure
     procedure, private :: integral               => continuous_integral   ! the objective, and each law with its multiplier
  end type continuous_lagrangian

contains

  !=====================================================================!
  ! The unknowns of the continuous Lagrangian, a solution whose every
  ! number is zero. The field deduces them from the statement; an
  ! objective that has the bases of its unknowns is on them already.
  !=====================================================================!

  impure function continuous_unknowns(this) result(unknowns)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , allocatable :: unknowns
    type(continuous_field)      , allocatable :: solution

    if (.not. (allocated(this % objective) .and. allocated(this % constraints))) error stop 'unknowns: only an objective with laws is written yet'

    select type (objective => this % objective)
    class is (continuous_field)

       given_bases: if (allocated(objective % unknown_name)) then

          allocate(solution, source = objective)
          deallocate(solution % integrand, solution % portion)
          allocate(solution % numbers(solution % last_number(size(solution % last_number))), source = 0.0_dp)

       else

          allocate(solution)
          solution % manifold => this % manifold
          call solution % add_unknowns(objective, this % constraints, this % lambda)

       end if given_bases

    end select

    call move_alloc(solution, unknowns)

  end function continuous_unknowns

  !=====================================================================!
  ! The Lagrangian as one integral: that of the objective, and those of
  ! each law times its multiplier, over the slice of the law.
  !
  ! The term of an inequality g <= 0 is half of max(0, mu + g) ** 2 -
  ! mu ** 2. It is stationary in mu where the larger of 0 and mu + g is
  ! mu: mu is at least zero, g at most zero, and one of the two is zero.
  ! In the design its partial is that of mu g.
  !=====================================================================!

  impure function continuous_integral(this) result(total)

    class(continuous_lagrangian), intent(in)  :: this
    type(continuous_field)                    :: total, term
    type(expression)                          :: multiplier, squared
    integer                     , allocatable :: variable(:)
    integer                                   :: item

    call total % add(this % objective)

    if (.not. allocated(this % lambda)) return

    select type (lambda => this % lambda)
    class is (continuous_field)
       multiplier = lambda % formula
    end select

    variable = multiplier % variables()

    laws: do item = 1, size(this % constraints % laws)

       associate (law => this % constraints % laws(item))

         term % formula = expression()
         call term % formula % append_leaf(UNKNOWN, multiplier % unknown_name(variable(item)))
         squared = term % formula

         select type (equation => law % equation)
         class is (continuous_field)

            law_term: if (law % inequality) then

               call term % formula % combine(ADDITION, equation % formula)
               call term % formula % transform(GREATER, number = 0.0_dp)
               call term % formula % raise(2.0_dp)
               call squared % raise(2.0_dp)
               call squared % transform(PRODUCT, number = -1.0_dp)
               call term % formula % combine(ADDITION, squared)
               call term % formula % transform(PRODUCT, number = 0.5_dp)

            else
               call term % formula % combine(PRODUCT, equation % formula)
            end if law_term

         end select

         call total % add(law % slice % portion_integral(term))

       end associate

    end do laws

  end function continuous_integral

  !=====================================================================!
  ! The partial of the continuous Lagrangian at the solution, dL/dz.
  !=====================================================================!

  impure function continuous_partial(this, solution) result(gradient)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution
    class(field)                , allocatable :: gradient
    type(continuous_field)      , allocatable :: slope
    type(continuous_field)                    :: whole
    real(dp)                                  :: value

    select type (solution)
    class is (continuous_field)

       allocate(slope, source = solution)
       whole = this % integral()
       call whole % evaluate(solution, value, slope % numbers)
       slope % integrated = .true.

    end select

    call move_alloc(slope, gradient)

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
       whole = this % integral()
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
    real(dp)                    , allocatable   :: partial(:)
    real(dp)                                    :: value
    integer                                     :: item, first(MULTIPLIERS:DESIGN + 1)

    select type (solution)
    class is (continuous_field)

       whole = this % integral()
       allocate(partial(size(solution % numbers)))
       call whole % evaluate(solution, value, partial, second_partials)
       call second_partials % complete()

       ! The numbers before each block, and before the end
       first = size(solution % numbers)

       unknowns: do item = size(solution % block), 1, -1
          first(:solution % block(item)) = solution % last_number(item)
       end do unknowns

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
  ! The estimate of the discretization error of the continuous
  ! Lagrangian in the objective.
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

  impure function continuous_estimate(this, solution) result(estimate)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: solution
    real(dp)                                  :: estimate
    type(continuous_field)                    :: whole, finer
    type(polynomial)                          :: coarse, fine
    type(sparse)                              :: matrix, values
    real(dp)                    , allocatable :: partial(:), place(:), weight(:), transfer(:,:)
    real(dp)                    , allocatable :: unknown_numbers(:), given_numbers(:,:,:), finer_numbers(:,:,:)
    real(dp)                                  :: value, change(0:1), rounding(0:1)
    integer                                   :: raised, item, direction, point, cell, stride, range(2)
    logical                                   :: singular

    change   = 0.0_dp
    rounding = 0.0_dp

    select type (solution)
    class is (continuous_field)

       whole              = this % integral()
       finer % box % axis = solution % box % axis
       finer % box % line = solution % box % line

       bases: do raised = 0, 1

          if (allocated(finer % unknown_name)) deallocate(finer % unknown_name, finer % degree, finer % continuity, finer % last_number)

          finer % num_points = solution % num_points + raised
          finer % numbers    = [real(dp) ::]

          unknowns: do item = 1, size(solution % unknown_name)

             call finer % add_unknown(solution % unknown_name(item), solution % degree(:, item) + raised, solution % continuity(:, item))

             ! Along each coordinate in turn, the numbers of the
             ! finer basis that have the same values. All cells are
             ! equal, so those of the first cell tell the others
             range           = solution % number_range(solution % unknown_name(item))
             unknown_numbers = solution % numbers(range(1):range(2))
             stride          = 1

             axes: do direction = 1, NUM_AXES

                if (solution % degree(direction, item) < 0) cycle axes

                coarse = solution % unknown_line(item, direction)
                fine   = finer % unknown_line(item, direction)
                place  = [(0.0_dp, point = 0, fine % degree)]
                weight = place
                call quadrature(place, weight)
                place    = fine % first + 0.5_dp * (place + 1.0_dp) * (fine % last - fine % first) / fine % num_cells
                transfer = fine % derivative(1, place, 0)
                call values % reserve(size(place, kind = int64), size(place, kind = int64), size(transfer, kind = int64))

                value_columns: do cell = 1, size(transfer, 2)
                   value_rows: do point = 1, size(transfer, 1)
                      call values % add(int(point, int64), int(cell, int64), transfer(point, cell))
                   end do value_rows
                end do value_columns

                call values % complete()
                call values % factor(singular)
                transfer = coarse % derivative(1, place, 0)

                functions: do point = 1, size(transfer, 2)
                   transfer(:, point) = values % solve(transfer(:, point))
                end do functions

                given_numbers = reshape(unknown_numbers, [stride, int(coarse % number_of_basis_functions()), &
                     &                                 size(unknown_numbers) / stride / int(coarse % number_of_basis_functions())])

                if (allocated(finer_numbers)) deallocate(finer_numbers)

                allocate(finer_numbers(stride, fine % number_of_basis_functions(), size(given_numbers, 3)))

                cells: do cell = 1, fine % num_cells
                   other_axes: do point = 1, size(given_numbers, 3)
                      finer_numbers(:, fine % first_function(cell):fine % first_function(cell) + fine % degree, point) = &
                           & matmul(given_numbers(:, coarse % first_function(cell):coarse % first_function(cell) + coarse % degree, point), &
                           &        transpose(transfer))
                   end do other_axes
                end do cells

                unknown_numbers = reshape(finer_numbers, [size(finer_numbers)])
                stride          = stride * int(fine % number_of_basis_functions())

             end do axes

             finer % numbers = [finer % numbers, unknown_numbers]

          end do unknowns

          if (allocated(partial)) deallocate(partial)

          allocate(partial(size(finer % numbers)))
          call whole % evaluate(finer, value, partial, matrix)
          call matrix % complete()
          rounding(raised) = 0.5_dp * epsilon(1.0_dp) * dot_product(abs(finer % numbers), matrix % magnitude(finer % numbers))
          call matrix % factor(singular)

          if (singular) error stop 'estimate: the second partials of L are singular'

          change(raised) = -0.5_dp * dot_product(partial, matrix % solve(partial))

       end do bases

    end select

    estimate = change(1) - change(0)

    if (abs(estimate) < maxval(rounding)) estimate = maxval(rounding)

  end function continuous_estimate

  !=====================================================================!
  ! The structure of the second partials of the continuous Lagrangian,
  ! without values. The unknowns are side A, in their blocks, and the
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
    type(continuous_field)                    :: whole
    type(sparse)                              :: second_partials
    real(dp)                    , allocatable :: partial(:)
    integer(int64)              , allocatable :: part(:), row(:), column(:), entry(:)
    logical                     , allocatable :: coupling(:)
    real(dp)                                  :: value
    integer                                   :: item, place

    allocate(solution, source = this % unknowns())

    select type (solution)
    class is (continuous_field)

       ! The larger of two operands reads one of them at a number, and
       ! their sum has the places of both. The constants too are without
       ! a relation, so that no two parts of a term cancel
       whole = this % integral()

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

       part = [(spread(int(solution % block(item), int64), 1, solution % last_number(item + 1) - solution % last_number(item)), item = 1, size(solution % block))]

    end select

    ! complete puts the entries column after column. The matrix is
    ! symmetric, so its columns are read as its rows
    row      = second_partials % columns
    column   = second_partials % rows
    entry    = [(int(item, int64), item = 1, size(row))]
    coupling = row /= column
    allocate(places)

    call places % construct([row, pack(column, coupling)], [entry, pack(entry, coupling)], &
         & [spread(1, 1, size(row)), spread(-1, 1, count(coupling))], part, part(row), int(DESIGN, int64))

    call move_alloc(places, graph)

  end function continuous_structure

end module operation_continuous_lagrangian
