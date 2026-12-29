!=====================================================================!
! The inputs and the units of a network. The inputs are the coordinates
! of the problem, and the numbers that its laws give, such as a speed or
! a damping. Every unit reads every input: it is the hyperbolic tangent
! of a sum of the inputs, each times a slope, so it is a step across the
! manifold, and its place moves with the numbers.
!
! The slopes and the places of the units are spread evenly, and are not
! learned, so the output is linear in what is learned, the weights. A
! learned slope would make the law of the network nonlinear, and a
! problem that is linear would take several steps of Newton with it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_lagrangian) operation_network_units

  use graph_incidence           , only : GRAPH_SIDE_A
  use operation_field_functions , only : tanh
  use operation_expression      , only : NAME_LENGTH, FIELD_NODE => FIELD
  use operation_continuous_field, only : continuous_field, continuous_manifold, continuous_residual

  implicit none

contains

  !=====================================================================!
  ! Reads the problem. The states are the fields that its laws fix and
  ! that have all of its coordinates. A number is given by a law that
  ! reads nothing else.
  !=====================================================================!

  module impure subroutine connect(this, problem, solution)

    class(network)            , intent(inout) :: this
    class(lagrangian)         , intent(in)    :: problem
    class(field)              , intent(inout) :: solution
    class(residual)           , allocatable   :: given
    class(residual)           , pointer       :: law
    class(incidence_graph)    , allocatable   :: graph
    class(field)              , allocatable   :: whole
    type(continuous_field)                    :: state
    character(len=NAME_LENGTH), allocatable   :: names(:), input_name(:)
    character(len=NAME_LENGTH)                :: arguments
    integer                   , allocatable   :: variable(:)
    integer                                   :: item, range(2)

    if (allocated(this % states))          deallocate(this % states)
    if (allocated(this % weight_manifold)) deallocate(this % weight_manifold)

    allocate(input_name(0))
    allocate(this % weight_manifold, mold = problem % manifold)

    ! The numbers that the laws give
    laws: do item = 1, problem % constraints % num_laws()

       law => problem % constraints % law(item)

       if (law % inequality) cycle laws

       select type (equation => law % equation)
       class is (continuous_field)

          variable = equation % formula % variables()

          if (size(variable) /= 1) cycle laws
          if (equation % formula % node(1, variable(1)) /= FIELD_NODE) cycle laws
          if (index(equation % formula % leaf_name(variable(1)), '()') == 0) cycle laws

          input_name = [input_name, equation % formula % leaf_name(variable(1))]

       end select

       if (allocated(given))       call given % add(law % slice % residual(law % equation))
       if (.not. allocated(given)) allocate(given, source = law % slice % residual(law % equation))

    end do laws

    if (allocated(given)) call given % provide_values(solution)

    select type (solution)
    class is (continuous_field)

       names = solution % names()

       this % input_number = [real(dp) ::]

       numbers: do item = 1, size(input_name)

          range               = solution % number_range(findloc(names == input_name(item), .true., dim = 1))
          this % input_number = [this % input_number, solution % numbers(range(1))]

       end do numbers

       later_problem: if (allocated(this % input_scale)) then
          if (size(this % input_scale) /= size(this % input_number)) error stop 'network: the laws of the problems of a family give the same numbers'
       end if later_problem

       if (.not. allocated(this % input_scale)) this % input_scale = merge(this % input_number, 1.0_dp, abs(this % input_number) > 0.0_dp)

       ! The states, in the block of the fields that the laws fix
       select type (constraints => problem % constraints)
       class is (continuous_residual)
          allocate(graph, source = constraints % structure(names))
       end select

       allocate(whole, source = problem % manifold % field('w'))

       select type (whole)
       class is (continuous_field)
          arguments = whole % formula % leaf_name(whole % formula % root)
       end select

       states: do item = 1, size(names)

          if (graph % owner_part(GRAPH_SIDE_A, int(item, int64)) /= FIXED) cycle states
          if (index(names(item), trim(arguments(2:))) == 0) cycle states

          state % manifold => problem % manifold
          call state % formula % append_leaf(FIELD_NODE, names(item))

          if (allocated(this % states))       call this % states % add(problem % manifold % residual(state))
          if (.not. allocated(this % states)) allocate(this % states, source = problem % manifold % residual(state))

       end do states

    class default

       error stop 'network: that of a problem on points is not written yet'

    end select

    if (.not. allocated(this % states)) error stop 'network: the laws fix no field with all coordinates of the problem'

  end subroutine connect

  !=====================================================================!
  ! A unit of the network: a step across the manifold. Its slope along
  ! each coordinate, from end to end, is between -6 and 6, and its
  ! middle is on the manifold. A given number shifts it by up to 3 / 4
  ! times the inverse hyperbolic sine of its ratio to that of the first
  ! problem, which is the ratio when small and its logarithm when large.
  !=====================================================================!

  module impure function unit(this, item) result(response)

    class(network), intent(in)  :: this
    integer       , intent(in)  :: item
    class(field)  , allocatable :: response, argument
    real(dp)                    :: slope, shift
    integer                     :: direction, num_directions, place

    select type (omega => this % states % slice)
    class is (continuous_manifold)

       num_directions = 2 * size(omega % axis) + size(this % input_number)
       shift          = 0.0_dp

       numbers: do place = 1, size(this % input_number)
          shift = shift + (1.5_dp * this % position(item, 2 * size(omega % axis) + place, num_directions) - 0.75_dp) * asinh(this % input_number(place) / this % input_scale(place))
       end do numbers

       coordinates: do direction = 1, size(omega % axis)

          associate (line => omega % line(direction))

            if (line % first == line % last) cycle coordinates

            slope = 12 * this % position(item, direction, num_directions) - 6
            shift = shift - slope * this % position(item, size(omega % axis) + direction, num_directions)
            slope = slope / (line % last - line % first)
            shift = shift - slope * line % first

            if (allocated(argument))       call argument % add(slope * omega % coordinate(trim(omega % axis(direction))))
            if (.not. allocated(argument)) allocate(argument, source = slope * omega % coordinate(trim(omega % axis(direction))))

          end associate

       end do coordinates

       allocate(response, source = tanh(argument + shift))

    end select

  end function unit

  !=====================================================================!
  ! The position of a unit along one of the directions that the units
  ! fill evenly, from 0 to 1. Each direction has a step of its own, a
  ! power of the root of x ** (n + 1) = x + 1, for n directions. The
  ! golden ratio is that of one direction.
  !=====================================================================!

  module pure function position(this, item, direction, num_directions)

    class(network), intent(in) :: this
    integer       , intent(in) :: item, direction, num_directions
    real(dp)                   :: position
    real(dp)                   :: root
    integer                    :: step

    root = 1.0_dp

    steps: do step = 1, 60
       root = (1.0_dp + root) ** (1.0_dp / (num_directions + 1))
    end do steps

    position = modulo(item / root ** direction, 1.0_dp)

  end function position

end submodule operation_network_units
