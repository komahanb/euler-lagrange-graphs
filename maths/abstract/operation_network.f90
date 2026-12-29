!=====================================================================!
! What a network does, whatever its units: it gives the first guess of a
! problem, adds its laws to it, and learns the solution.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_lagrangian) operation_network

  implicit none

contains

  !=====================================================================!
  ! Minimizes the problem with the network beside it, from the guess for
  ! the first problem, and from that of the network for every other.
  !=====================================================================!

  recursive module impure subroutine network_minimize(this, problem, solution, given_minimizer, given_partitioner, guess)

    class(network)    , intent(inout)        :: this
    class(lagrangian) , intent(in)           :: problem
    class(field)      , intent(inout)        :: solution
    class(minimizer)  , intent(in), optional :: given_minimizer
    class(partitioner), intent(in), optional :: given_partitioner
    class(field)      , intent(in), optional :: guess
    class(lagrangian) , allocatable          :: joined
    class(residual)   , allocatable          :: former_outputs
    class(field)      , allocatable          :: joined_solution
    logical                                  :: has_learned, predicts_change

    ! How a state changes with n inputs is told by n + 1 solutions
    has_learned     = this % num_solutions > 0
    predicts_change = .false.

    if (has_learned) predicts_change = size(this % input_number) > 0 .and. this % num_solutions > size(this % input_number)

    ! The solution before, and the outputs at its inputs
    if (has_learned)                            call this % solution % provide_values(solution)
    if (present(guess) .and. .not. has_learned) call guess % provide_values(solution)
    if (predicts_change)                        allocate(former_outputs, source = this % outputs())

    ! The inputs of this problem, and the change that they make
    call this % connect(problem, solution)

    if (predicts_change) call this % add_change(solution, former_outputs)

    ! The problem and the network, in one Lagrangian
    call this % add_products(solution)
    allocate(joined, source = problem)
    call this % add_laws(joined)

    joined_solution = joined % fields()
    call solution % provide_values(joined_solution)
    call joined % minimize(joined_solution, given_minimizer, given_partitioner)

    ! What it learns, and the part of the solution that is the problem's
    call this % learn(joined_solution)
    call joined_solution % provide_values(solution)
    solution % outcome = joined_solution % outcome

    if (has_learned) deallocate(this % solution)

    allocate(this % solution, source = solution)
    this % num_solutions = this % num_solutions + 1

  end subroutine network_minimize

  !=====================================================================!
  ! The field of this name of one unit for one state: its weight, or the
  ! multiplier of the weight.
  !=====================================================================!

  module impure function weight_field(this, name, item, state) result(quantity)

    class(network)   , intent(in), target :: this
    character(len=*) , intent(in)         :: name
    integer          , intent(in)         :: item, state
    class(field)     , allocatable        :: quantity
    character(len=24)                     :: digits

    write(digits, '(i0, a, i0)') state, '_', item
    quantity = this % weight_manifold % field(name // trim(digits))

  end function weight_field

  !=====================================================================!
  ! The output for one state: the units, each times its field of this
  ! name, or times its weight as learned where there is no name.
  !=====================================================================!

  module impure function output(this, state, name) result(response)

    class(network)  , intent(in), target   :: this
    integer         , intent(in)           :: state
    character(len=*), intent(in), optional :: name
    class(field)    , allocatable          :: response
    integer                                :: item

    response = 0.0_dp * this % unit(1)

    units: do item = 1, this % num_units

       if (present(name))       call response % add(this % weight_field(name, item, state) * this % unit(item))
       if (.not. present(name)) call response % add(this % weights(item, state) * this % unit(item))

    end do units

  end function output

  !=====================================================================!
  ! Adds the products of the units at the inputs of this problem to
  ! those of the problems before.
  !=====================================================================!

  module impure subroutine add_products(this, solution)

    class(network), intent(inout), target :: this
    class(field)  , intent(in)            :: solution
    class(field)  , allocatable           :: response, product, amount
    integer                               :: item, other

    first_problem: if (.not. allocated(this % unit_products)) then

       allocate(this % unit_products(this % num_units, this % num_units), this % state_products(this % num_units, this % states % num_laws()), source = 0.0_dp)

       ! A small part of each weight, so that two units that are nearly
       ! alike do not make the law of the weights singular
       units: do item = 1, this % num_units
          this % unit_products(item, item) = 1.0e-6_dp
       end do units

    end if first_problem

    if (size(this % state_products, 2) /= this % states % num_laws()) error stop 'network: the problems of a family have the same states'

    rows: do item = 1, this % num_units

       response = this % unit(item)

       columns: do other = 1, item

          ! By the quadrature of the solution, as the laws are
          product = this % states % slice % integral(response * this % unit(other))
          amount  = product % value(solution)

          this % unit_products(item, other) = this % unit_products(item, other) + sum(amount % values())
          this % unit_products(other, item) = this % unit_products(item, other)

       end do columns
    end do rows

  end subroutine add_products

  !=====================================================================!
  ! Adds the laws of the network to the problem: for each state, that
  ! the output equals it, against each unit, over this problem and those
  ! before.
  !=====================================================================!

  module impure subroutine add_laws(this, problem)

    class(network)   , intent(in), target :: this
    class(lagrangian), intent(inout)      :: problem
    class(residual)  , pointer            :: law
    class(field)     , allocatable        :: integrand, weight_law
    integer                               :: state, item, other

    states: do state = 1, this % states % num_laws()

       law => this % states % law(state)
       integrand = this % output(state, 'response_') * law % equation
       call integrand % multiply(-1.0_dp)
       call problem % add(law % slice % integral(integrand))

       units: do item = 1, this % num_units

          weight_law = this % unit_products(item, 1) * this % weight_field('weight_', 1, state)

          others: do other = 2, this % num_units
             call weight_law % add(this % unit_products(item, other) * this % weight_field('weight_', other, state))
          end do others

          call weight_law % add_constant(-this % state_products(item, state))
          call problem % add(this % weight_field('response_', item, state) * this % weight_manifold % residual(weight_law))

       end do units
    end do states

  end subroutine add_laws

  !=====================================================================!
  ! The outputs of the network, one a state, each on the manifold of its
  ! state.
  !=====================================================================!

  module impure function outputs(this) result(laws)

    class(network) , intent(in), target :: this
    class(residual), allocatable        :: laws
    class(residual), pointer            :: law
    integer                             :: state

    states: do state = 1, this % states % num_laws()

       law => this % states % law(state)

       if (allocated(laws))       call laws % add(law % slice % residual(this % output(state)))
       if (.not. allocated(laws)) allocate(laws, source = law % slice % residual(this % output(state)))

    end do states

  end function outputs

  !=====================================================================!
  ! Adds to the states of the solution the change of the outputs from
  ! the former ones, which are those at its inputs before.
  !=====================================================================!

  module impure subroutine add_change(this, solution, former_outputs)

    class(network) , intent(in), target :: this
    class(field)   , intent(inout)      :: solution
    class(residual), intent(in), target :: former_outputs
    class(residual), pointer            :: law, former
    class(residual), allocatable        :: laws
    class(field)   , allocatable        :: change, difference
    integer                             :: state

    states: do state = 1, this % states % num_laws()

       law    => this % states % law(state)
       former => former_outputs % law(state)

       difference = law % equation - this % output(state)
       call difference % add(former % equation)

       if (allocated(laws))       call laws % add(law % slice % residual(difference))
       if (.not. allocated(laws)) allocate(laws, source = law % slice % residual(difference))

    end do states

    allocate(change, source = solution)
    call change % multiply(0.0_dp)
    call laws % provide_values(change)
    call solution % add(change)

  end subroutine add_change

  !=====================================================================!
  ! Learns a solution: reads the weights, which tell the products of the
  ! units and the states, by the law of the weights.
  !=====================================================================!

  module impure subroutine learn(this, solution)

    class(network), intent(inout), target :: this
    class(field)  , intent(in)            :: solution
    class(field)  , allocatable           :: weight, amount
    integer                               :: state, item

    if (.not. allocated(this % weights)) allocate(this % weights(this % num_units, this % states % num_laws()))

    states: do state = 1, this % states % num_laws()
       units: do item = 1, this % num_units

          weight                      = this % weight_field('weight_', item, state)
          amount                      = weight % value(solution)
          this % weights(item, state) = sum(amount % values())

       end do units
    end do states

    this % state_products = matmul(this % unit_products, this % weights)

  end subroutine learn

end submodule operation_network
