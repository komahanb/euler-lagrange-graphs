!=====================================================================!
! Module for the continuous Lagrangian: its fields are coefficients in
! the family of the basis of Omega.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_continuous_lagrangian

  use iso_fortran_env              , only : dp => real64, int64
  use operation_field              , only : manifold, field
  use operation_matrix             , only : matrix
  use operation_lagrangian         , only : lagrangian, MULTIPLIERS, STATES, DESIGN
  use graph_incidence              , only : incidence_graph
  use graph_structure              , only : structure
  use operation_expression         , only : expression, NAME_LENGTH, UNKNOWN, COORDINATE, PRODUCT
  use operation_polynomial         , only : polynomial
  use operation_sparse_matrix      , only : sparse_matrix
  use operation_lagrangian_assembly, only : lagrangian_assembly
  use operation_continuous_field   , only : continuous_manifold, continuous_field

  implicit none

  private
  public :: continuous_lagrangian

  type, extends(lagrangian) :: continuous_lagrangian
   contains
     procedure :: restriction            => continuous_restriction
     procedure :: prolongation           => continuous_prolongation
     procedure :: unknowns               => continuous_unknowns
     procedure :: partial                => continuous_partial
     procedure :: second_partial         => continuous_second_partial
     procedure :: block_entries          => continuous_block_entries
     procedure :: preconditioner_entries => continuous_preconditioner_entries
     procedure :: estimate               => continuous_estimate
     procedure :: structure              => continuous_structure
  end type continuous_lagrangian

contains

  !=====================================================================!
  ! Restricts the continuous Lagrangian onto omega.
  !=====================================================================!

  impure function continuous_restriction(this, omega) result(mapped)

    class(continuous_lagrangian), intent(in)         :: this
    class(manifold)             , intent(in), target :: omega
    class(field)                , allocatable        :: mapped

    error stop 'continuous_restriction: its body is not written yet; the interface states only its contract'

  end function continuous_restriction

  !=====================================================================!
  ! Prolongs the continuous Lagrangian onto omega.
  !=====================================================================!

  impure function continuous_prolongation(this, omega) result(mapped)

    class(continuous_lagrangian), intent(in)         :: this
    class(manifold)             , intent(in), target :: omega
    class(field)                , allocatable        :: mapped

    error stop 'continuous_prolongation: its body is not written yet; the interface states only its contract'

  end function continuous_prolongation

  !=====================================================================!
  ! The unknowns of the continuous Lagrangian, deduced from its
  ! statement: the multipliers, one a law in the order of the laws, then
  ! every other unknown in the order it is read. z has the bases of its
  ! unknowns and the terms of L, and every number is zero.
  !
  ! The multiplier of a law that differentiates its state along a
  ! coordinate takes the basis of that derivative: its degree is lower
  ! by the order, and it is not continuous. So a law has as many numbers
  ! as the state it fixes, less those that its boundary fixes. With the
  ! basis of the state itself it would have more, and no solution.
  !=====================================================================!

  impure function continuous_unknowns(this) result(z)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , allocatable :: z
    type(expression)            , allocatable :: formula(:)
    type(expression)                          :: multiplier, multiplied
    type(lagrangian_assembly)                 :: region
    character(len=NAME_LENGTH)                :: name
    character(len=NAME_LENGTH)  , allocatable :: fixed(:)
    integer                     , allocatable :: variable(:)
    logical                     , allocatable :: point(:)
    integer                                   :: item, place, direction, part, order, highest, extent, widest, num_laws, num_terms

    if (.not. (allocated(this % J) .and. allocated(this % r))) error stop 'unknowns: only an objective with laws is written yet'

    allocate(continuous_field :: z)
    z % manifold => this % manifold

    select type (z)
    class is (continuous_field)

       select type (J => this % J)
       class is (continuous_field)

          if (J % formula % root /= 0 .or. .not. allocated(J % assembly % term)) &
               & error stop 'unknowns: an objective that is not an integral is not written yet'

          select type (family => this % manifold % basis)
          class is (polynomial)

             num_laws  = size(this % r % laws)
             num_terms = size(J % assembly % term)
             allocate(formula(num_laws + num_terms), fixed(num_laws))

             ! The coordinates of the integrals and of the slices, and
             ! what each term reads: the laws, then the integrands
             regions: do item = 1, num_laws + 1

                region = J % assembly

                law_region: if (item <= num_laws) then

                   if (this % r % laws(item) % inequality) error stop 'unknowns: an inequality is not written yet'

                   select type (slice => this % r % laws(item) % slice)
                   class is (continuous_manifold)
                      region = slice % assembly
                   end select

                   select type (equation => this % r % laws(item) % equation)
                   class is (continuous_field)
                      formula(item) = equation % formula
                   end select

                end if law_region

                if (.not. allocated(region % coordinate)) cycle regions

                axes: do direction = 1, size(region % coordinate)

                   associate (line => region % line(direction))

                     if (line % first == line % last) cycle axes

                     known: if (allocated(z % assembly % coordinate)) then
                        if (any(z % assembly % coordinate == region % coordinate(direction))) cycle axes
                     end if known

                     call z % assembly % add_coordinate(region % coordinate(direction), line % first, line % last, family % num_cells)

                   end associate

                end do axes
             end do regions

             integrands: do item = 1, num_terms
                formula(num_laws + item) = J % assembly % term(item) % integrand
             end do integrands

             ! The multipliers
             select type (lambda => this % lambda)
             class is (continuous_field)
                multiplier = lambda % formula
             end select

             if (size(multiplier % variables()) /= num_laws) error stop 'unknowns: each law has a multiplier of its own'

             pairs: do item = 1, num_laws

                variable = formula(item) % variables()
                order    = 0
                extent   = -1

                ! The law fixes the unknown that it differentiates most,
                ! or the one of most coordinates among equals
                derivatives: do place = 1, size(variable)

                   if (formula(item) % node(1, variable(place)) == COORDINATE) cycle derivatives

                   name    = formula(item) % unknown_name(variable(place))
                   highest = sum(formula(item) % orders(variable(place), z % assembly % coordinate))
                   widest  = count([(index(name(index(name, '('):), trim(z % assembly % coordinate(direction))) > 0, &
                        &            direction = 1, size(z % assembly % coordinate))])

                   if (highest < order .or. (highest == order .and. widest <= extent)) cycle derivatives

                   order       = highest
                   extent      = widest
                   fixed(item) = name

                end do derivatives

                if (order > family % degree) error stop 'unknowns: the degree of the basis is below the order of a law'

                variable = multiplier % variables()
                call z % assembly % add_unknown(multiplier % unknown_name(variable(item)), family % degree - order, order == 0)

             end do pairs

             allocate(z % block(num_laws), source = MULTIPLIERS)

             ! The states, which the laws fix, and then the design
             blocks: do part = STATES, DESIGN
                readers: do item = 1, size(formula)

                   variable = formula(item) % variables()

                   reads: do place = 1, size(variable)

                      if (formula(item) % node(1, variable(place)) == COORDINATE) cycle reads

                      name = formula(item) % unknown_name(variable(place))

                      if (any(z % assembly % unknown % name == name)) cycle reads
                      if (any(fixed == name) .neqv. part == STATES)   cycle reads

                      call z % assembly % add_unknown(name, family % degree, .true.)
                      z % block = [z % block, part]

                   end do reads
                end do readers
             end do blocks

             ! The terms: the integrals, and each law with its
             ! multiplier on its slice, a coordinate at a point fixed
             integrals: do item = 1, num_terms

                associate (term => J % assembly % term(item), num_axes => size(J % assembly % coordinate))
                  call z % assembly % add_term(term % integrand, pack(J % assembly % coordinate, term % fixed(:num_axes)), &
                       & pack(term % at(:num_axes), term % fixed(:num_axes)))
                end associate

             end do integrals

             variable = multiplier % variables()

             laws: do item = 1, num_laws

                multiplied = expression()
                call multiplied % append_leaf(UNKNOWN, multiplier % unknown_name(variable(item)))
                call multiplied % combine(PRODUCT, formula(item))
                region = lagrangian_assembly()

                select type (slice => this % r % laws(item) % slice)
                class is (continuous_manifold)
                   region = slice % assembly
                end select

                ! A coordinate that the slice does not have is fixed at
                ! its first point, since nothing in the term reads it
                if (.not. allocated(region % coordinate)) allocate(region % coordinate(0))

                point = [(all(region % coordinate /= z % assembly % coordinate(direction)), direction = 1, size(z % assembly % coordinate))]
                call z % assembly % add_term(multiplied, &
                     & [character(len=NAME_LENGTH) :: pack(z % assembly % coordinate, point), &
                     &  pack(region % coordinate, region % line(:size(region % coordinate)) % first == region % line(:size(region % coordinate)) % last)], &
                     & [pack(z % assembly % line(:size(point)) % first, point), &
                     &  pack(region % line(:size(region % coordinate)) % first, region % line(:size(region % coordinate)) % first == region % line(:size(region % coordinate)) % last)])

             end do laws

             z % assembly % num_points = family % degree + 1
             allocate(z % numbers(z % assembly % num_numbers), source = 0.0_dp)

          class default

             error stop 'unknowns: only the polynomial basis is written yet'

          end select

       end select

    end select

  end function continuous_unknowns

  !=====================================================================!
  ! The partial of the continuous Lagrangian at z, dL/dz.
  !=====================================================================!

  impure function continuous_partial(this, z) result(g)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: z
    class(field)                , allocatable :: g
    real(dp)                                  :: value

    allocate(g, source = z)

    select type (g)
    class is (continuous_field)

       select type (z)
       class is (continuous_field)
          call z % assembly % evaluate(z % numbers, value, g % numbers)
       end select

       g % integrated = .true.

    end select

  end function continuous_partial

  !=====================================================================!
  ! The action of the second partials of the continuous Lagrangian on v.
  !=====================================================================!

  impure function continuous_second_partial(this, z, v) result(Hv)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: z, v
    class(field)                , allocatable :: Hv
    type(sparse_matrix)                       :: matrix
    real(dp)                    , allocatable :: partial(:)
    real(dp)                                  :: value

    allocate(Hv, source = v)

    select type (Hv)
    class is (continuous_field)

       select type (z)
       class is (continuous_field)

          ! The kernel makes the second partials with the first
          allocate(partial(size(z % numbers)))
          call z % assembly % evaluate(z % numbers, value, partial, matrix)

       end select

       Hv % numbers    = matrix % product(v % values())
       Hv % integrated = .true.

    end select

  end function continuous_second_partial

  !=====================================================================!
  ! The entries of block (a, b) at z, added into block, each at its row
  ! and its column within the block.
  !=====================================================================!

  pure subroutine continuous_block_entries(this, z, a, b, block)

    class(continuous_lagrangian), intent(in)    :: this
    class(field)                , intent(in)    :: z
    integer                     , intent(in)    :: a, b
    class(matrix)               , intent(inout) :: block
    type(sparse_matrix)                         :: whole
    real(dp)                    , allocatable   :: partial(:)
    real(dp)                                    :: value
    integer                                     :: item, first(MULTIPLIERS:DESIGN + 1)

    select type (z)
    class is (continuous_field)

       allocate(partial(z % assembly % num_numbers))
       call z % assembly % evaluate(z % numbers, value, partial, whole)
       call whole % complete()

       ! The numbers before each block, and before the end
       first = z % assembly % num_numbers

       unknowns: do item = size(z % block), 1, -1
          first(:z % block(item)) = z % assembly % unknown(item) % first
       end do unknowns

    end select

    entries: do item = 1, whole % num_entries

       associate (row => whole % row(item) - first(a), column => whole % column(item) - first(b))

         if (row    < 1 .or. row    > first(a + 1) - first(a)) cycle entries
         if (column < 1 .or. column > first(b + 1) - first(b)) cycle entries

         call block % add(int(row, int64), int(column, int64), whole % weight(item))

       end associate

    end do entries

  end subroutine continuous_block_entries

  !=====================================================================!
  ! The entries of the leading part of block (a, b) at z, added into
  ! matrix.
  !=====================================================================!

  pure subroutine continuous_preconditioner_entries(this, z, a, b, block)

    class(continuous_lagrangian), intent(in)    :: this
    class(field)                , intent(in)    :: z
    integer                     , intent(in)    :: a, b
    class(matrix)               , intent(inout) :: block

    error stop 'continuous_preconditioner_entries: its body is not written yet; the interface states only its contract'

  end subroutine continuous_preconditioner_entries

  !=====================================================================!
  ! The estimate of the discretization error of the continuous
  ! Lagrangian in the objective.
  !
  ! On its own basis, the residual weighted by the multipliers is zero
  ! once the laws hold there, so it tells nothing. Here z is taken onto
  ! the basis of one degree more. One step of Newton there changes L by
  ! -<g, H g>/2, with H the inverse of the second partials; the same
  ! step on the basis of z changes it by what the iteration has still
  ! left. The difference of the two is what the basis leaves out.
  !
  ! It is never below the rounding of the terms that L adds, since no
  ! objective is known better than that.
  !=====================================================================!

  pure function continuous_estimate(this, z) result(estimate)

    class(continuous_lagrangian), intent(in)  :: this
    class(field)                , intent(in)  :: z
    real(dp)                                  :: estimate
    type(lagrangian_assembly)                 :: assembly
    type(sparse_matrix)                       :: matrix
    real(dp)                    , allocatable :: numbers(:), partial(:), node(:)
    real(dp)                                  :: value, change(0:1), rounding(0:1)
    integer                                   :: raised, item, direction, point, cell, start
    logical                                   :: singular

    change   = 0.0_dp
    rounding = 0.0_dp

    select type (z)
    class is (continuous_field)

       bases: do raised = 0, 1

          assembly               = z % assembly
          assembly % num_points  = assembly % num_points + raised
          assembly % num_numbers = 0
          numbers                = [real(dp) ::]

          unknowns: do item = 1, size(assembly % unknown)

             associate (finer => assembly % unknown(item), given => z % assembly % unknown(item))

               finer % first          = assembly % num_numbers
               finer % basis % degree = given % basis % degree + raised
               assembly % num_numbers = assembly % num_numbers + finer % num_functions()

               number_alone: if (.not. any(given % argument)) then

                  numbers = [numbers, z % numbers(given % first + 1)]
                  cycle unknowns

               end if number_alone

               if (count(given % argument) > 1) error stop 'estimate: that of an unknown of several coordinates is not written yet'

               direction = findloc(given % argument, .true., dim = 1)
               node      = finer % basis(direction) % nodes()

               ! The value of the unknown at each finer node
               points: do point = 1, size(node)

                  cell  = given % basis(direction) % cell(node(point))
                  start = given % first + given % basis(direction) % first_function(cell)
                  numbers = [numbers, matmul(given % basis(direction) % derivative(cell, node(point:point), 0), &
                       &                     z % numbers(start:start + given % basis(direction) % degree))]

               end do points

             end associate

          end do unknowns

          if (allocated(partial)) deallocate(partial)

          allocate(partial(assembly % num_numbers))
          call assembly % evaluate(numbers, value, partial, matrix)
          call matrix % complete()
          rounding(raised) = 0.5_dp * epsilon(1.0_dp) * dot_product(abs(numbers), matrix % magnitude(numbers))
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
    class(field)                , allocatable :: z
    type(sparse_matrix)                       :: whole
    real(dp)                    , allocatable :: partial(:)
    integer(int64)              , allocatable :: part(:), row(:), column(:), entry(:)
    logical                     , allocatable :: coupling(:)
    real(dp)                                  :: value
    integer                                   :: item

    allocate(z, source = this % unknowns())

    select type (z)
    class is (continuous_field)

       z % numbers = [(2.0_dp + sin(real(item, dp)), item = 1, size(z % numbers))]
       allocate(partial(size(z % numbers)))
       call z % assembly % evaluate(z % numbers, value, partial, whole)
       call whole % complete()

       part = [(spread(int(z % block(item), int64), 1, z % assembly % unknown(item) % num_functions()), item = 1, size(z % block))]

    end select

    ! complete puts the entries column after column. The matrix is
    ! symmetric, so its columns are read as its rows
    row      = whole % column
    column   = whole % row
    entry    = [(int(item, int64), item = 1, size(row))]
    coupling = row /= column
    allocate(structure :: graph)

    select type (graph)
    class is (structure)
       call graph % construct([row, pack(column, coupling)], [entry, pack(entry, coupling)], &
            & [spread(1, 1, size(row)), spread(-1, 1, count(coupling))], part, part(row), int(DESIGN, int64))
    end select

  end function continuous_structure

end module operation_continuous_lagrangian
