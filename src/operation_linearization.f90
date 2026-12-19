!=====================================================================!
! Module that states the linearization: the jacobian of a statement S
! in one of its arguments, at a frozen input tuple, behind the
! operation interface, so that a minimizer reads an ordinary linear
! operation. The primal S is written once; its tangent is this derived
! operation, evaluated by one of two modes chosen from S's max_degree:
!
!      exact       D_a S(x) [v]                          max_degree >= 1,
!                  one partial action, one variation (a, v)
!      difference  |v| ( S(x + eps v e_a/|v|) - S(x) ) / eps otherwise,
!                  two residuals, about eight digits
!
!   difference:   x ---------- eps along v / |v| ----------> x + eps v / |v|
!                 S(x)                                       S(x + eps v / |v|)
!                 J v  ~  |v| (S(x + eps v / |v|) - S(x)) / eps
!
! The transpose of the tangent is the same tangent read the other way
! (reverse): applied to a covector w on S's domain it is S's
! adjoint_action, with no matrix formed, and the transpose of the
! transpose is the tangent.
!
!      J    v |-> D_a S(x) v           reverse       J^T  w |-> D_a S(x)^T w
!
! The argument a is any argument S owns; it defaults to S's first. The
! frozen point is the whole input tuple [x_1, ..., x_m], moved by
! freeze. A base residual passed to freeze is used by the difference
! mode and ignored by the exact mode.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_linearization

  use util_precision  , only : dp, half_digits
  use util_norm       , only : euclidean_norm
  use operation_action, only : operation, argument, variation, contract
  use operation_action, only : binding, bound_value
  use operation_action, only : emit
  use view_directed   , only : directed_graph
  use field_calculus  , only : field, FIELD_REAL
  use graph_fractal   , only : graph
  use field_stored    , only : stored_field, typed_field_domain

  implicit none

  private

  public :: linearization
  public :: jacobian_of

  !-------------------------------------------------------------------!
  ! Type that models the tangent of a statement: the statement, the
  ! argument differentiated, the frozen tuple, the base residual and
  ! the step of the difference mode
  !-------------------------------------------------------------------!

  type, extends(operation) :: linearization

     class(operation), allocatable :: of

     type(argument) :: wrt

     type(stored_field), allocatable :: at(:)
     real(dp)          , allocatable :: base(:)
     real(dp)                        :: step = half_digits

     ! Whether the transpose is applied in place of the tangent
     logical, private :: reversed = .false.

   contains

     procedure :: name   => linearization_name
     procedure :: domain => linearization_domain
     procedure :: apply  => linearization_apply
     procedure :: exact  => linearization_exact
     procedure :: reverse
     procedure :: partial_action => linearization_partial_action
     procedure :: adjoint_action => linearization_adjoint_action

     procedure, private :: freeze_inputs
     generic            :: freeze => freeze_inputs

     procedure, private, non_overridable :: frozen_tuple
     procedure, private, non_overridable :: tangent_product
     procedure, private, non_overridable :: transpose_product
  end type linearization

contains

  !===================================================================!
  ! Creates the tangent of a statement in one argument, the first
  ! unless named; the frozen point and the base arrive through freeze.
  ! An argument the statement does not own stops the program.
  !===================================================================!

  function jacobian_of(of, wrt) result(this)

    class(operation), intent(in)           :: of
    type(argument)  , intent(in), optional :: wrt
    type(linearization)                    :: this

    character(len=250) :: message

    allocate(this % of, source=of)

    if (present(wrt)) then
       if (.not. of % owns(wrt)) then
          write(message,'(a)') "linearization: wrt is not an argument of '" // &
               & trim(of % name()) // "'"
          error stop trim(message)
       end if
       this % wrt = wrt
    else
       this % wrt = of % argument(1)
    end if

    ! The jacobian reads one direction, shaped as the argument
    ! differentiated
    call this % declare_arguments(1, [this % wrt % contract()])

  end function jacobian_of

  !===================================================================!
  ! Returns whether the exact mode is available: when the statement
  ! computes at least a first partial action
  !===================================================================!

  pure function linearization_exact(this) result(exact)

    class(linearization), intent(in) :: this
    logical                          :: exact

    exact = this % of % max_degree() >= 1

  end function linearization_exact

  !===================================================================!
  ! Takes the transpose in place, at constant cost: the product is the
  ! transpose's after, and the tangent's after a second reversal
  !===================================================================!

  subroutine reverse(this)

    class(linearization), intent(inout) :: this

    this % reversed = .not. this % reversed
    call this % versioned(this % version(), .not. this % transpose_version())

  end subroutine reverse

  !===================================================================!
  ! Moves the frozen point to the whole input tuple. An empty tuple
  ! stops the program. The base residual is stored when passed, and
  ! cleared otherwise so that the difference mode recomputes it.
  !===================================================================!

  subroutine freeze_inputs(this, at_inputs, base)

    class(linearization), intent(inout)        :: this
    type(stored_field)  , intent(in)           :: at_inputs(:)
    real(dp)            , intent(in), optional :: base(:)

    if (size(at_inputs) < 1) then
       error stop 'linearization: freeze_inputs was called with an empty tuple (at_inputs has 0 entries)'
    end if

    this % at = at_inputs

    if (present(base)) then
       this % base = base
    else
       if (allocated(this % base)) deallocate(this % base)
    end if

  end subroutine freeze_inputs

  !===================================================================!
  ! Returns the name of the tangent: the exact derivative, or the
  ! derivative, of the statement
  !===================================================================!

  pure function linearization_name(this) result(name)

    class(linearization), intent(in)  :: this
    character(len=:)    , allocatable :: name

    if (this % exact()) then
       name = 'exact derivative of ' // this % of % name()
    else
       name = 'derivative of ' // this % of % name()
    end if
    if (this % reversed) name = 'transpose of the ' // name

  end function linearization_name

  !===================================================================!
  ! Returns the domain of the tangent, which is the statement's; of the
  ! transpose, that of the argument differentiated
  !===================================================================!

  subroutine linearization_domain(this, input_graph, domain, num_entries)

    class(linearization) , intent(in)  :: this
    class(directed_graph), intent(in)  :: input_graph
    type(graph)          , intent(out) :: domain
    integer              , intent(out) :: num_entries

    type(stored_field), allocatable :: tuple(:)
    integer                         :: p

    if (this % reversed) then
       call this % frozen_tuple(tuple, p)
       domain      = tuple(p) % domain()
       num_entries = tuple(p) % num_entries()
       return
    end if
    call this % of % domain(input_graph, domain, num_entries)

  end subroutine linearization_domain

  !===================================================================!
  ! Returns the frozen tuple and the position of the differentiated
  ! argument in it. Checks, each stopping the program: a point must
  ! have been frozen; the tuple must include the differentiated
  ! argument.
  !===================================================================!

  subroutine frozen_tuple(this, tuple, position)

    class(linearization)           , intent(in)  :: this
    type(stored_field), allocatable, intent(out) :: tuple(:)
    integer                        , intent(out) :: position

    integer            :: k
    character(len=250) :: message

    if (.not. allocated(this % at)) then
       error stop 'linearization: the jacobian was requested before freeze_inputs was called'
    end if
    tuple = this % at

    position = 0
    do k = 1, this % of % num_arguments()
       if (this % wrt % matches(this % of % argument(k))) position = k
    end do
    if (position < 1 .or. position > size(tuple)) then
       write(message,'(a,i0,a,i0)') 'linearization: the differentiated argument was not found in &
            &the frozen tuple; position = ', position, ', size(tuple) = ', size(tuple)
       error stop trim(message)
    end if

  end subroutine frozen_tuple

  !===================================================================!
  ! Applies the tangent, or its transpose where reversed, to the
  ! direction bound
  !===================================================================!

  subroutine linearization_apply(this, input_graph, inputs, output)

    class(linearization)     , intent(in)           :: this
    class(directed_graph)    , intent(in)           :: input_graph
    type(binding)            , intent(in), optional :: inputs(:)
    class(field), allocatable, intent(inout)        :: output

    class(field), allocatable :: given

    if (present(inputs)) call bound_value(inputs, this % argument(1), given)
    if (this % reversed) then
       call this % transpose_product(input_graph, given, output)
    else
       call this % tangent_product(input_graph, given, output)
    end if

  end subroutine linearization_apply

  !===================================================================!
  ! Applies the partial action: the tangent is linear in its one
  ! argument and is its own partial
  !===================================================================!

  subroutine linearization_partial_action(this, input_graph, inputs, variations, output)

    class(linearization)     , intent(in)    :: this
    class(directed_graph)    , intent(in)    :: input_graph
    type(binding)            , intent(in)    :: inputs(:)
    type(variation)          , intent(in)    :: variations(:)
    class(field), allocatable, intent(inout) :: output

    class(field), allocatable :: given

    associate (u1 => inputs); end associate
    call this % require_owned(variations)
    if (size(variations) /= 1) error stop 'linearization: a tangent is linear, and has one partial action, of order one'
    allocate(given, source=variations(1) % field())
    if (this % reversed) then
       call this % transpose_product(input_graph, given, output)
    else
       call this % tangent_product(input_graph, given, output)
    end if

  end subroutine linearization_partial_action

  !===================================================================!
  ! Applies the transpose of the partial action: the tangent's
  ! transpose, or the tangent where the transpose is applied
  !===================================================================!

  subroutine linearization_adjoint_action(this, input_graph, inputs, wrt, covector, output)

    class(linearization)     , intent(in)    :: this
    class(directed_graph)    , intent(in)    :: input_graph
    type(binding)            , intent(in)    :: inputs(:)
    type(argument)           , intent(in)    :: wrt
    class(stored_field)      , intent(in)    :: covector
    class(field), allocatable, intent(inout) :: output

    class(field), allocatable :: given

    associate (u1 => inputs); end associate
    if (.not. wrt % matches(this % argument(1))) then
       error stop 'linearization: adjoint_action is taken in the direction, the tangent''s one argument'
    end if
    allocate(given, source=covector)
    if (this % reversed) then
       call this % tangent_product(input_graph, given, output)
    else
       call this % transpose_product(input_graph, given, output)
    end if

  end subroutine linearization_adjoint_action

  !===================================================================!
  ! Returns D_a S(x)^T w at the frozen tuple x, on the domain of the
  ! argument differentiated, by the statement's adjoint_action. Checks,
  ! each stopping the program: the covector must be defined on the
  ! statement's domain. Without a covector the product is zero.
  !===================================================================!

  subroutine transpose_product(this, input_graph, given, output)

    class(linearization)     , intent(in)    :: this
    class(directed_graph)    , intent(in)    :: input_graph
    class(field), allocatable, intent(in)    :: given
    class(field), allocatable, intent(inout) :: output

    type(stored_field), allocatable :: tuple(:)
    type(stored_field)              :: covector, out
    type(typed_field_domain)        :: rows, image
    class(field)      , allocatable :: product
    type(graph)                     :: on
    real(dp)          , allocatable :: w(:), z(:)
    integer                         :: p, n_on

    call this % of % domain(input_graph, on, n_on)
    call this % frozen_tuple(tuple, p)
    if (allocated(given)) then
       if (.not. given % defined_on(on)) then
          error stop 'linearization: the bound covector is not defined on the statement''s domain'
       end if
       call given % real_vector(w)
       rows     = typed_field_domain(on, n_on, given % num_components())
       covector = rows % costate(w)
       call this % of % adjoint_action(input_graph, this % of % bind(tuple), this % wrt, covector, product)
       call product % real_vector(z)
    else
       allocate(z(tuple(p) % num_entries() * tuple(p) % num_components()), source=0.0_dp)
    end if
    image = typed_field_domain(tuple(p) % domain(), tuple(p) % num_entries(), tuple(p) % num_components())
    out   = image % real_field('J^T w', z)
    call emit(out, output)

  end subroutine transpose_product

  !===================================================================!
  ! Returns D_a S(x)[v] at the frozen tuple x, on the statement's own
  ! domain. Checks, each stopping the program: the domain must be
  ! nonempty; a point must have been frozen; the direction must be
  ! defined on the differentiated argument's domain and match its
  ! width; every result of the statement must be defined on the
  ! statement's domain, because a field of equal length from another
  ! domain would pass otherwise. Without input data the direction is
  ! zero.
  !===================================================================!

  subroutine tangent_product(this, input_graph, bound_direction, output)

    class(linearization)     , intent(in)    :: this
    class(directed_graph)    , intent(in)    :: input_graph
    class(field), allocatable, intent(in)    :: bound_direction
    class(field), allocatable, intent(inout) :: output

    type(stored_field), allocatable :: tuple(:)
    type(stored_field)              :: direction, out
    type(typed_field_domain)        :: tangent_domain, image_domain
    class(field), allocatable       :: tangent_value
    type(graph)                     :: on, along
    real(dp), allocatable           :: v(:), y(:), base(:), x(:)
    real(dp)                        :: magnitude
    integer                         :: n_on, p, width
    character(len=250)              :: message

    call this % of % domain(input_graph, on, n_on)

    if (n_on <= 0) then
       write(message,'(a,i0)') 'linearization: the operation''s domain must be nonempty; n_on = ', n_on
       error stop trim(message)
    end if

    call this % frozen_tuple(tuple, p)

    along = tuple(p) % domain()
    call tuple(p) % real_vector(x)
    width = size(x)

    ! The direction, bound or zero
    if (allocated(bound_direction)) then
       if (.not. bound_direction % defined_on(along)) then
          error stop 'linearization: the bound direction is not defined on the differentiated &
               &argument''s domain'
       end if
       call bound_direction % real_vector(v)
       if (size(v) /= width) then
          write(message,'(a,i0,a,i0)') 'linearization: the direction must match the frozen &
               &state''s width; size(v) = ', size(v), ', width = ', width
          error stop trim(message)
       end if
    else
       allocate(v(width))
       v = 0.0_dp
    end if

    tangent_domain = typed_field_domain(along, tuple(p) % num_entries(), &
         & tuple(p) % num_components())
    direction      = tangent_domain % direction(v)

    if (this % exact()) then

       ! One partial action along the direction
       call this % of % partial_action(input_graph, this % of % bind(tuple), &
            & [variation(this % wrt, direction)], tangent_value)
       call require_domain(tangent_value, on, n_on)
       call tangent_value % real_vector(y)

    else

       ! The base residual: from freeze when passed, computed here once
       ! otherwise; a zero direction reads the statement's result once
       ! for its entries and component count, and returns zero
       magnitude = euclidean_norm(v)
       if (allocated(this % base) .and. magnitude > 0.0_dp) then
          base = this % base
       else
          call this % of % apply(input_graph, this % of % bind(tuple), tangent_value)
          call require_domain(tangent_value, on, n_on)
          call tangent_value % real_vector(base)
       end if

       ! The perturbation has the stated step length independently of
       ! the direction's magnitude. A small correction must not vanish
       ! when added to the frozen state before its derivative is read.
       if (magnitude == 0.0_dp) then
          y = spread(0.0_dp, 1, size(base))
       else
          call tuple(p) % set_real_vector(x + this % step * (v / magnitude))
          call this % of % apply(input_graph, this % of % bind(tuple), tangent_value)
          call require_domain(tangent_value, on, n_on)
          call tangent_value % real_vector(y)
          y = ((y - base) / this % step) * magnitude
       end if

    end if

    ! The image has the entries and the component count the statement's
    ! result states, never a count divided out of a length
    image_domain = typed_field_domain(on, tangent_value % num_entries(), tangent_value % num_components())
    out          = image_domain % real_field('J v', y)
    call emit(out, output)

  end subroutine tangent_product

  !===================================================================!
  ! Requires a result to come from the statement's domain, with one
  ! entry per element of it. A tangent on one domain subtracts or
  ! contracts results, and equal length is not that claim.
  !===================================================================!

  subroutine require_domain(result, expected, num_entries)

    class(field), intent(in) :: result
    type(graph) , intent(in) :: expected
    integer     , intent(in) :: num_entries

    character(len=250) :: message

    if (.not. result % defined_on(expected)) then
       error stop 'linearization: the operation result is not defined on its stated domain'
    end if
    if (result % num_entries() /= num_entries) then
       write(message,'(a,i0,a,i0)') 'linearization: the operation result must have one entry per &
            &element of its stated domain; result % num_entries() = ', result % num_entries(), &
            & ', num_entries = ', num_entries
       error stop trim(message)
    end if

  end subroutine require_domain

end module operation_linearization
