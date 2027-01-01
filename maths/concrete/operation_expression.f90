!=====================================================================!
! Module for the expression of a scalar in coordinates and fields.
!
! An expression is a list of nodes in plain arrays. A node has an
! operation and its operands, which stand before it in the list, so one
! pass forward evaluates it and one pass backward differentiates it.
! Equal nodes appear once. Nothing is nested, so the copy of an
! expression is the copy of three arrays and compiles to few
! instructions, whatever the expression states.
!
!      u * u + 3        1  FIELD     u
!                       2  PRODUCT   1  1
!                       3  CONSTANT  3.0
!                       4  SUM       2  3        the root.
!
! A field is known by its name and its arguments, 'u(t,x)', so its
! derivative along a coordinate that is not an argument is zero. The
! derivative of a field is a node too, with its coordinates in the
! order of the alphabet, so u_xy and u_yx are one node.
!
! The variables of an expression are its coordinates, its fields and
! the derivatives of its fields. evaluate returns the value, the
! gradient and the hessian in them, at many points together. A
! coordinate is given at the points, so its entries in the last two are
! zero; differentiate gives the derivative along it. Every derivative of
! a Lagrangian is made from these three.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_expression

  use iso_fortran_env, only : dp => real64
  use operation_field, only : SUM, PRODUCT, QUOTIENT, GREATER, POWER, SINE, COSINE, EXPONENTIAL, LOGARITHM, TANGENT, ROOT, &
       & HEAVISIDE, NORMALIZED_COSH

  implicit none

  private
  public :: expression, NAME_LENGTH
  public :: CONSTANT, COORDINATE, FIELD, DERIVATIVE

  integer, parameter :: NAME_LENGTH = 64   ! of a coordinate or a field

  ! The operations of a node that are its own: the variables and the
  ! constants. The operations of a field follow them, from SUM on
  ! (operation_field)
  integer, parameter :: CONSTANT   = 1   ! its number
  integer, parameter :: COORDINATE = 2   ! left is its name
  integer, parameter :: FIELD      = 3   ! left is its name
  integer, parameter :: DERIVATIVE = 4   ! left is a node, right a name

  !=====================================================================!
  ! Type that models an expression: its nodes, and the root, the node
  ! whose value is the value of the expression.
  !=====================================================================!

  type :: expression

     integer                                 :: num_nodes = 0   ! in use, of those allocated
     integer                                 :: root      = 0   ! the node whose value is that of the expression
     integer                   , allocatable :: node(:,:)       ! operation, left, right
     real(dp)                  , allocatable :: number(:)       ! of a constant or a power
     character(len=NAME_LENGTH), allocatable :: name(:)         ! of the coordinates and the fields

   contains

     ! Statement
     procedure :: append          ! a node, unless an equal one is there
     procedure :: append_name     ! a name, unless it is there
     procedure :: append_leaf     ! a coordinate or a field, by its name
     procedure :: append_number   ! a constant
     procedure :: combine         ! this and other, by an operator
     procedure :: transform       ! this, by any operation
     procedure :: raise           ! this, to a number
     procedure :: replace         ! a coordinate, by an expression

     ! Calculus
     procedure          :: differentiate      ! along a coordinate, or in a variable
     procedure          :: variables          ! the nodes of its variables
     procedure          :: reads_coordinate   ! whether one of them is the coordinate named
     procedure, private :: reads              ! whether the root reads each node
     procedure          :: leaf_name          ! of the field of a variable, or of a coordinate
     procedure          :: orders             ! the orders of a variable, along coordinates
     procedure          :: evaluate           ! value, gradient and hessian at points
     procedure, private :: append_nodes       ! those of another expression
     procedure, private :: append_slope
     procedure, private :: append_operator

  end type expression

contains

  !=====================================================================!
  ! Appends a node, and returns its place. An equal node is not added
  ! again.
  !=====================================================================!

  pure subroutine append(this, operation, left, right, number, place)

    class(expression), intent(inout) :: this
    integer          , value         :: operation, left, right
    real(dp)         , intent(in)    :: number
    integer          , intent(inout) :: place
    integer          , allocatable   :: node(:,:)
    real(dp)         , allocatable   :: numbers(:)

    if (.not. allocated(this % node)) allocate(this % node(3, 8), this % number(8))

    search: do place = 1, this % num_nodes
       if (all(this % node(:, place) == [operation, left, right]) .and. this % number(place) == number) return
    end do search

    growth: if (this % num_nodes == size(this % number)) then

       allocate(node(3, 2 * this % num_nodes), numbers(2 * this % num_nodes))
       node(:, 1:this % num_nodes) = this % node
       numbers(1:this % num_nodes) = this % number
       call move_alloc(node, this % node)
       call move_alloc(numbers, this % number)

    end if growth

    this % num_nodes      = this % num_nodes + 1
    place                 = this % num_nodes
    this % node(:, place) = [operation, left, right]
    this % number(place)  = number

  end subroutine append

  !=====================================================================!
  ! Appends a name, and returns its place. A longer one is refused, for
  ! two names that differ only past the length would be one.
  !=====================================================================!

  pure subroutine append_name(this, name, place)

    class(expression)         , intent(inout) :: this
    character(len=*)          , intent(in)    :: name
    integer                   , intent(inout) :: place
    character(len=NAME_LENGTH), allocatable   :: names(:)

    if (len_trim(name) > NAME_LENGTH) error stop 'append_name: a name of more than 64 letters, with its coordinates'

    if (.not. allocated(this % name)) allocate(this % name(0))

    search: do place = 1, size(this % name)
       if (this % name(place) == name) return
    end do search

    allocate(names(place))
    names(1:place - 1) = this % name
    names(place) = name
    call move_alloc(names, this % name)

  end subroutine append_name

  !=====================================================================!
  ! Appends a coordinate or a field by its name, and makes it the
  ! root.
  !=====================================================================!

  pure subroutine append_leaf(this, operation, name)

    class(expression), intent(inout) :: this
    integer          , intent(in)    :: operation
    character(len=*) , intent(in)    :: name
    integer                          :: place

    call this % append_name(name, place)
    call this % append(operation, place, 0, 0.0_dp, this % root)

  end subroutine append_leaf

  !=====================================================================!
  ! Appends a constant, and makes it the root.
  !=====================================================================!

  pure subroutine append_number(this, number)

    class(expression), intent(inout) :: this
    real(dp)         , intent(in)    :: number

    call this % append(CONSTANT, 0, 0, number, this % root)

  end subroutine append_number

  !=====================================================================!
  ! Appends an operator on two nodes, and returns its place. Sums with
  ! zero, and products with zero and one, are not added; two constants
  ! give a constant.
  !=====================================================================!

  pure subroutine append_operator(this, operation, left, right, place)

    class(expression), intent(inout) :: this
    integer          , value         :: operation, left, right
    integer          , intent(inout) :: place
    logical                          :: constants(2)
    real(dp)                         :: numbers(2)

    constants = this % node(1, [left, right]) == CONSTANT
    numbers   = this % number([left, right])

    identities: if (operation == SUM .and. constants(1) .and. numbers(1) == 0.0_dp) then
       place = right
    else if (operation == SUM .and. constants(2) .and. numbers(2) == 0.0_dp) then
       place = left
    else if (operation == PRODUCT .and. constants(1) .and. numbers(1) == 1.0_dp) then
       place = right
    else if (any(operation == [PRODUCT, QUOTIENT]) .and. constants(2) .and. numbers(2) == 1.0_dp) then
       place = left
    else if (operation == PRODUCT .and. any(constants .and. numbers == 0.0_dp)) then
       call this % append(CONSTANT, 0, 0, 0.0_dp, place)
    else if (operation == SUM .and. all(constants)) then
       call this % append(CONSTANT, 0, 0, numbers(1) + numbers(2), place)
    else if (operation == PRODUCT .and. all(constants)) then
       call this % append(CONSTANT, 0, 0, numbers(1) * numbers(2), place)
    else if (operation == QUOTIENT .and. all(constants) .and. numbers(2) /= 0.0_dp) then
       call this % append(CONSTANT, 0, 0, numbers(1) / numbers(2), place)
    else
       call this % append(operation, left, right, 0.0_dp, place)
    end if identities

  end subroutine append_operator

  !=====================================================================!
  ! Combines this expression with another by an operator: this is the
  ! left operand, and other the right one. An empty expression adds
  ! nothing to a sum.
  !=====================================================================!

  pure subroutine combine(this, operation, other)

    class(expression), intent(inout) :: this
    integer          , intent(in)    :: operation
    class(expression), intent(in)    :: other
    integer                          :: place(other % num_nodes)
    integer                          :: first

    if (operation == SUM .and. other % root == 0) return

    first = this % root
    call this % append_nodes(other, place)

    operands: if (operation == SUM .and. first == 0) then
       this % root = place(other % root)
    else
       call this % append_operator(operation, first, place(other % root), this % root)
    end if operands

  end subroutine combine

  !=====================================================================!
  ! Replaces a coordinate by another expression, wherever this one reads
  ! it. A field that has the coordinate as an argument is refused, since
  ! its values there are not known by a formula.
  !=====================================================================!

  pure subroutine replace(this, name, other)

    class(expression), intent(inout) :: this
    character(len=*) , intent(in)    :: name
    class(expression), intent(in)    :: other
    type(expression)                 :: replaced
    integer                          :: place(this % num_nodes)
    integer                          :: item

    variables: do item = 1, this % num_nodes

       if (this % node(1, item) /= FIELD) cycle variables
       if (has_argument(this % name(this % node(2, item)), name)) error stop 'replace: that of an argument of a field is not written yet'

    end do variables

    allocate(replaced % node, source = other % node)
    allocate(replaced % number, source = other % number)

    if (allocated(other % name)) replaced % name = other % name

    replaced % num_nodes = other % num_nodes
    replaced % root      = other % root
    call replaced % append_nodes(this, place, name)
    this % num_nodes = replaced % num_nodes
    this % root      = place(this % root)
    call move_alloc(replaced % node, this % node)
    call move_alloc(replaced % number, this % number)
    call move_alloc(replaced % name, this % name)

  end subroutine replace

  !=====================================================================!
  ! Appends the nodes of another expression, and returns the place of
  ! each. When name is given, the coordinate of that name is the root of
  ! this expression.
  !=====================================================================!

  pure subroutine append_nodes(this, other, place, name)

    class(expression), intent(inout)        :: this
    class(expression), intent(in)           :: other
    integer          , intent(inout)        :: place(:)
    character(len=*) , intent(in), optional :: name
    integer                                 :: item, left, right

    nodes: do item = 1, other % num_nodes

       left  = other % node(2, item)
       right = other % node(3, item)

       given_coordinate: if (present(name) .and. other % node(1, item) == COORDINATE) then

          place(item) = this % root

          if (other % name(left) == name) cycle nodes

       end if given_coordinate

       names: if (any(other % node(1, item) == [COORDINATE, FIELD])) then
          call this % append_name(other % name(other % node(2, item)), left)
       else if (other % node(1, item) >= DERIVATIVE) then
          left = place(left)
       end if names

       right_operand: if (other % node(1, item) == DERIVATIVE) then
          call this % append_name(other % name(other % node(3, item)), right)
       else if (other % node(1, item) > DERIVATIVE .and. other % node(1, item) < POWER) then
          right = place(right)
       end if right_operand

       call this % append(other % node(1, item), left, right, other % number(item), place(item))

    end do nodes

  end subroutine append_nodes

  !=====================================================================!
  ! Transforms this expression by an operation: a function of it, or an
  ! operator on it and a number, or on it and another expression.
  !=====================================================================!

  pure subroutine transform(this, operation, number, other)

    class(expression), intent(inout)        :: this
    integer          , intent(in)           :: operation
    real(dp)         , intent(in), optional :: number
    class(expression), intent(in), optional :: other
    type(expression)                        :: constant

    operands: if (present(other)) then
       call this % combine(operation, other)
    else if (operation == POWER .and. present(number)) then
       call this % raise(number)
    else if (present(number)) then

       call constant % append_number(number)
       call this % combine(operation, constant)

    else
       call this % append(operation, this % root, 0, 0.0_dp, this % root)
    end if operands

  end subroutine transform

  !=====================================================================!
  ! Raises this expression to a number.
  !=====================================================================!

  pure subroutine raise(this, exponent)

    class(expression), intent(inout) :: this
    real(dp)         , intent(in)    :: exponent
    logical                          :: is_constant

    is_constant = this % node(1, this % root) == CONSTANT

    ! The power 0 is 1 at every number, also at 0, where the slope of a
    ! power is not defined
    powers: if (exponent == 0.0_dp) then
       call this % append(CONSTANT, 0, 0, 1.0_dp, this % root)
    else if (is_constant .and. (this % number(this % root) > 0.0_dp .or. exponent == 2.0_dp)) then
       call this % append(CONSTANT, 0, 0, this % number(this % root) ** exponent, this % root)
    else if (exponent /= 1.0_dp) then
       call this % append(POWER, this % root, 0, exponent, this % root)
    end if powers

  end subroutine raise

  !=====================================================================!
  ! Differentiates this expression by the chain rule: along a
  ! coordinate, by its name, or in one of its variables, by the node of
  ! that variable, with the other variables kept. The slope of a node is
  ! a node after it; a slope of zero is not added.
  !=====================================================================!

  impure subroutine differentiate(this, name, variable)

    class(expression), intent(inout)        :: this
    character(len=*) , intent(in), optional :: name
    integer          , intent(in), optional :: variable
    integer                                 :: slope(this % num_nodes)
    integer                                 :: item, along, one

    if (present(name) .eqv. present(variable)) error stop 'differentiate: along a coordinate, or in a variable'

    along = 0

    if (present(name)) call this % append_name(name, along)

    call this % append(CONSTANT, 0, 0, 1.0_dp, one)
    slope = 0

    nodes: do item = 1, size(slope)

       ! In a variable, the other variables are constants
       one_variable: if (present(variable) .and. this % node(1, item) <= DERIVATIVE) then

          if (item == variable) slope(item) = one

          cycle nodes

       end if one_variable

       select case (this % node(1, item))
       case (CONSTANT)
          cycle nodes
       case (COORDINATE)
          if (this % node(2, item) == along) slope(item) = one
       case (FIELD, DERIVATIVE)
          call this % append_slope(item, along, slope(item))
       case default
          call chain_rule(item)
       end select

    end do nodes

    this % root = slope(this % root)

    if (this % root == 0) call this % append_number(0.0_dp)

  contains

    !===================================================================!
    ! The slope of an operator or a function, by those of its operands.
    !===================================================================!

    impure subroutine chain_rule(item)

      integer, intent(in) :: item
      integer             :: left, right, first, second, change, step

      left  = this % node(2, item)
      right = this % node(3, item)

      operands: if (this % node(1, item) < POWER) then

         if (slope(left) == 0 .and. slope(right) == 0) return

         first  = slope(left)
         second = slope(right)

         if (first == 0)  call this % append(CONSTANT, 0, 0, 0.0_dp, first)
         if (second == 0) call this % append(CONSTANT, 0, 0, 0.0_dp, second)

      else

         if (slope(left) == 0) return

         first = slope(left)

      end if operands

      select case (this % node(1, item))
      case (SUM)
         call this % append_operator(SUM, first, second, slope(item))
      case (PRODUCT)

         call this % append_operator(PRODUCT, first, right, first)
         call this % append_operator(PRODUCT, left, second, second)
         call this % append_operator(SUM, first, second, slope(item))

      case (QUOTIENT)

         call this % append_operator(PRODUCT, item, second, second)
         call negated(second)
         call this % append_operator(SUM, first, second, first)
         call this % append_operator(QUOTIENT, first, right, slope(item))

      case (GREATER)

         ! That of the left one, and where the right one is greater its
         ! difference besides
         step = left
         call negated(step)
         call this % append_operator(SUM, right, step, step)
         call this % append(HEAVISIDE, step, 0, 0.0_dp, step)
         change = first
         call negated(change)
         call this % append_operator(SUM, second, change, change)
         call this % append_operator(PRODUCT, step, change, change)
         call this % append_operator(SUM, first, change, slope(item))

      case default

         call function_slope(item, left, second)
         call this % append_operator(PRODUCT, second, first, slope(item))

      end select

    end subroutine chain_rule

    !===================================================================!
    ! The slope of a function in its operand.
    !===================================================================!

    impure subroutine function_slope(item, operand, place)

      integer , value         :: item, operand
      integer , intent(inout) :: place
      integer                 :: other
      real(dp)                :: exponent

      select case (this % node(1, item))
      case (POWER)

         exponent = this % number(item)
         call this % append(CONSTANT, 0, 0, exponent, other)
         place = operand

         if (exponent /= 2.0_dp) call this % append(POWER, operand, 0, exponent - 1.0_dp, place)

         call this % append_operator(PRODUCT, other, place, place)

      case (SINE)
         call this % append(COSINE, operand, 0, 0.0_dp, place)
      case (COSINE)

         call this % append(SINE, operand, 0, 0.0_dp, place)
         call negated(place)

      case (EXPONENTIAL)
         place = item
      case (LOGARITHM)
         call this % append(POWER, operand, 0, -1.0_dp, place)
      case (TANGENT)

         call this % append(POWER, item, 0, 2.0_dp, place)
         call negated(place)
         call this % append_operator(SUM, one, place, place)

      case (ROOT)

         call this % append(CONSTANT, 0, 0, 0.5_dp, other)
         call this % append_operator(QUOTIENT, other, item, place)

      case (HEAVISIDE)
         call this % append(CONSTANT, 0, 0, 0.0_dp, place)
      case (NORMALIZED_COSH)
         call this % append(NORMALIZED_COSH, operand, 0, this % number(item) + 1.0_dp, place)
      end select

    end subroutine function_slope

    !===================================================================!
    ! The negative of a node.
    !===================================================================!

    impure subroutine negated(place)

      integer, intent(inout) :: place
      integer                :: unity

      call this % append(CONSTANT, 0, 0, -1.0_dp, unity)
      call this % append_operator(PRODUCT, unity, place, place)

    end subroutine negated

  end subroutine differentiate

  !=====================================================================!
  ! Appends the derivative of a field, or of a derivative of one,
  ! with the coordinates in the order of the alphabet. The place is zero
  ! when the field does not have the coordinate as an argument.
  !=====================================================================!

  recursive pure subroutine append_slope(this, variable, along, place)

    class(expression), intent(inout) :: this
    integer          , value         :: variable, along
    integer          , intent(inout) :: place
    integer                          :: inner, last

    place = 0

    if (.not. has_argument(this % leaf_name(variable), this % name(along))) return

    order: if (this % node(1, variable) == DERIVATIVE) then

       inner = this % node(2, variable)
       last  = this % node(3, variable)

       derivative_order: if (lgt(this % name(last), this % name(along))) then

          call this % append_slope(inner, along, inner)
          call this % append(DERIVATIVE, inner, last, 0.0_dp, place)
          return

       end if derivative_order

    end if order

    call this % append(DERIVATIVE, variable, along, 0.0_dp, place)

  end subroutine append_slope

  !=====================================================================!
  ! Whether a field, named with its arguments, has a coordinate as
  ! one of them.
  !=====================================================================!

  pure logical function has_argument(name, coordinate)

    character(len=*)        , intent(in) :: name, coordinate
    character(len=len(name))             :: arguments

    arguments      = name(index(name, '('):)
    arguments(1:1) = ','
    arguments(index(arguments, ')'):index(arguments, ')')) = ','
    has_argument = index(arguments, ',' // trim(coordinate) // ',') > 0

  end function has_argument

  !=====================================================================!
  ! The nodes of the variables that the root reads: the coordinates, the
  ! fields and the derivatives of the fields, each once.
  !=====================================================================!

  pure function variables(this) result(places)

    class(expression), intent(in)  :: this
    integer          , allocatable :: places(:)
    integer                        :: item

    associate (operation => this % node(1, 1:this % num_nodes))
      places = pack([(item, item = 1, this % num_nodes)], this % reads() .and. operation > CONSTANT .and. operation <= DERIVATIVE)
    end associate

  end function variables

  !=====================================================================!
  ! Whether this expression reads a coordinate, by its name.
  !=====================================================================!

  pure function reads_coordinate(this, name) result(reads)

    class(expression), intent(in) :: this
    character(len=*) , intent(in) :: name
    logical                       :: reads
    integer                       :: item

    associate (variable => this % variables())
      reads = any([(this % node(1, variable(item)) == COORDINATE .and. this % leaf_name(variable(item)) == name, item = 1, size(variable))])
    end associate

  end function reads_coordinate

  !=====================================================================!
  ! Whether the root reads each node. A derivative that was simplified
  ! leaves nodes that it does not read.
  !=====================================================================!

  pure function reads(this)

    class(expression), intent(in) :: this
    logical                       :: reads(this % num_nodes)
    integer                       :: item

    reads              = .false.
    reads(this % root) = .true.

    nodes: do item = this % num_nodes, 1, -1

       if (.not. reads(item) .or. this % node(1, item) <= DERIVATIVE) cycle nodes

       reads(this % node(2, item)) = .true.

       if (this % node(1, item) < POWER) reads(this % node(3, item)) = .true.

    end do nodes

  end function reads

  !=====================================================================!
  ! The name of the field of a variable, or of a coordinate.
  !=====================================================================!

  pure function leaf_name(this, variable) result(name)

    class(expression)         , intent(in) :: this
    integer                   , intent(in) :: variable
    character(len=NAME_LENGTH)             :: name
    integer                                :: item

    item = variable

    descent: do while (this % node(1, item) == DERIVATIVE)
       item = this % node(2, item)
    end do descent

    name = this % name(this % node(2, item))

  end function leaf_name

  !=====================================================================!
  ! The order of a variable along each coordinate named.
  !=====================================================================!

  pure function orders(this, variable, coordinates)

    class(expression), intent(in) :: this
    integer          , intent(in) :: variable
    character(len=*) , intent(in) :: coordinates(:)
    integer                       :: orders(size(coordinates))
    integer                       :: item

    orders = 0
    item   = variable

    descent: do while (this % node(1, item) == DERIVATIVE)

       where (coordinates == this % name(this % node(3, item))) orders = orders + 1
       item = this % node(2, item)

    end do descent

  end function orders

  !=====================================================================!
  ! Evaluates the expression at many points: its value, its gradient and
  ! its hessian in its variables. x has a row for each point and a
  ! column for each variable, in the order of variables(). The gradient
  ! is one pass backward; the hessian is one pass forward and one
  ! backward for each field. The passes leave out the nodes that read
  ! no field, since their derivatives are zero.
  !=====================================================================!

  pure subroutine evaluate(this, variable_values, value, gradient, hessian)

    class(expression), intent(in)                                            :: this
    real(dp)         , intent(in)                                            :: variable_values(:,:)
    real(dp)         , intent(out)                                           :: value(:)
    real(dp)         , intent(out), optional                                 :: gradient(:,:), hessian(:,:,:)
    integer                                                                  :: place(size(variable_values, 2))
    real(dp)         , dimension(size(variable_values, 1), this % num_nodes) :: forward, adjoint, increment, curvature, slope, bend
    logical          , dimension(this % num_nodes)                           :: read, is_free, is_moving, is_curved
    integer                                                                  :: num_operands(this % num_nodes)
    logical                                                                  :: is_arriving(2)   ! the curvature, at each operand
    integer                                                                  :: column, item, left, right, side

    place = this % variables()
    read  = this % reads()

    ! A sum, a product, a quotient and the greater have two operands, a
    ! power and the functions after it one
    num_operands = merge(1, 0, this % node(1, :this % num_nodes) >= POWER)

    where (any(spread(this % node(1, :this % num_nodes), 2, 4) == spread([SUM, PRODUCT, QUOTIENT, GREATER], 1, this % num_nodes), 2)) num_operands = 2

    seeds: do column = 1, size(place)
       forward(:, place(column)) = variable_values(:, column)
    end do seeds

    values: do item = 1, this % root

       if (.not. read(item)) cycle values

       left  = this % node(2, item)
       right = this % node(3, item)

       select case (this % node(1, item))
       case (CONSTANT)
          forward(:, item) = this % number(item)
       case (SUM)
          forward(:, item) = forward(:, left) + forward(:, right)
       case (PRODUCT)
          forward(:, item) = forward(:, left) * forward(:, right)
       case (QUOTIENT)
          forward(:, item) = forward(:, left) / forward(:, right)
       case (GREATER)
          forward(:, item) = max(forward(:, left), forward(:, right))
       case (POWER:)
          call unary(item, forward(:, left), forward(:, item), slope(:, item), bend(:, item))
       end select

    end do values

    value = forward(:, this % root)

    if (.not. present(gradient)) return

    ! The nodes that read a field, the only ones with a derivative
    fields: do item = 1, this % root
       is_free(item) = read(item) .and. (any(this % node(1, item) == [FIELD, DERIVATIVE]) .or. any(is_free(this % node(2:1 + num_operands(item), item))))
    end do fields

    adjoint                 = 0.0_dp
    adjoint(:, this % root) = 1.0_dp

    adjoints: do item = this % root, 1, -1

       if (.not. is_free(item)) cycle adjoints

       left  = this % node(2, item)
       right = this % node(3, item)

       select case (this % node(1, item))
       case (SUM)

          adjoint(:, left)  = adjoint(:, left)  + adjoint(:, item)
          adjoint(:, right) = adjoint(:, right) + adjoint(:, item)

       case (PRODUCT)

          adjoint(:, left)  = adjoint(:, left)  + adjoint(:, item) * forward(:, right)
          adjoint(:, right) = adjoint(:, right) + adjoint(:, item) * forward(:, left)

       case (QUOTIENT)

          adjoint(:, left)  = adjoint(:, left)  + adjoint(:, item) / forward(:, right)
          adjoint(:, right) = adjoint(:, right) - adjoint(:, item) * forward(:, item) / forward(:, right)

       case (GREATER)

          adjoint(:, left)  = adjoint(:, left)  + merge(adjoint(:, item), 0.0_dp, forward(:, left) >= forward(:, right))
          adjoint(:, right) = adjoint(:, right) + merge(adjoint(:, item), 0.0_dp, forward(:, left) < forward(:, right))

       case (POWER:)
          adjoint(:, left) = adjoint(:, left) + adjoint(:, item) * slope(:, item)
       end select

    end do adjoints

    gradient_columns: do column = 1, size(place)
       gradient(:, column) = merge(adjoint(:, place(column)), 0.0_dp, is_free(place(column)))
    end do gradient_columns

    if (.not. present(hessian)) return

    hessian   = 0.0_dp
    increment = 0.0_dp
    curvature = 0.0_dp

    columns: do column = 1, size(place)

       if (.not. is_free(place(column))) cycle columns

       increment(:, place(column)) = 1.0_dp

       ! The nodes that depend on this variable, the only ones that move
       is_moving                = .false.
       is_moving(place(column)) = .true.

       tangents: do item = 1, this % root

          if (.not. is_free(item)) cycle tangents

          left  = this % node(2, item)
          right = this % node(3, item)

          is_moving(item) = is_moving(item) .or. any(is_moving(this % node(2:1 + num_operands(item), item)))

          if (.not. is_moving(item)) cycle tangents

          select case (this % node(1, item))
          case (SUM)
             increment(:, item) = increment(:, left) + increment(:, right)
          case (PRODUCT)
             increment(:, item) = increment(:, left) * forward(:, right) + forward(:, left) * increment(:, right)
          case (QUOTIENT)
             increment(:, item) = (increment(:, left) - forward(:, item) * increment(:, right)) / forward(:, right)
          case (GREATER)
             increment(:, item) = merge(increment(:, left), increment(:, right), forward(:, left) >= forward(:, right))
          case (POWER:)
             increment(:, item) = slope(:, item) * increment(:, left)
          end select

       end do tangents

       is_curved = .false.

       curvatures: do item = this % root, 1, -1

          ! Where nothing moves and no curvature arrives, none goes on
          if (.not. (is_moving(item) .or. is_curved(item))) cycle curvatures

          left  = this % node(2, item)
          right = this % node(3, item)

          ! What arrives goes on to the operands that read a field.
          ! A sum and the greater add none of their own, and a product
          ! adds to one operand where the other moves
          sides: do side = 1, num_operands(item)

             is_arriving(side) = is_curved(item)

             if (this % node(1, item) == PRODUCT)  is_arriving(side) = is_arriving(side) .or. is_moving(this % node(4 - side, item))
             if (this % node(1, item) == QUOTIENT) is_arriving(side) = is_arriving(side) .or. is_moving(item)
             if (this % node(1, item) >= POWER)    is_arriving(side) = is_arriving(side) .or. is_moving(item)

             associate (operand => this % node(1 + side, item))
               is_arriving(side)  = is_arriving(side) .and. is_free(operand)
               is_curved(operand) = is_curved(operand) .or. is_arriving(side)
             end associate

          end do sides

          select case (this % node(1, item))
          case (SUM)

             if (is_arriving(1)) curvature(:, left)  = curvature(:, left)  + curvature(:, item)
             if (is_arriving(2)) curvature(:, right) = curvature(:, right) + curvature(:, item)

          case (PRODUCT)

             if (is_arriving(1)) curvature(:, left)  = curvature(:, left)  + curvature(:, item) * forward(:, right) + adjoint(:, item) * increment(:, right)
             if (is_arriving(2)) curvature(:, right) = curvature(:, right) + curvature(:, item) * forward(:, left)  + adjoint(:, item) * increment(:, left)

          case (QUOTIENT)

             slope(:, item) = 1.0_dp / forward(:, right)

             if (is_arriving(1)) curvature(:, left)  = curvature(:, left)  + (curvature(:, item) - adjoint(:, item) * increment(:, right) * slope(:, item)) * slope(:, item)
             if (is_arriving(2)) curvature(:, right) = curvature(:, right) - (curvature(:, item) * forward(:, item) + adjoint(:, item) * increment(:, item) - adjoint(:, item) * forward(:, item) * increment(:, right) * slope(:, item)) * slope(:, item)

          case (GREATER)

             if (is_arriving(1)) curvature(:, left)  = curvature(:, left)  + merge(curvature(:, item), 0.0_dp, forward(:, left) >= forward(:, right))
             if (is_arriving(2)) curvature(:, right) = curvature(:, right) + merge(curvature(:, item), 0.0_dp, forward(:, left) < forward(:, right))

          case (POWER:)
             if (is_arriving(1)) curvature(:, left) = curvature(:, left) + curvature(:, item) * slope(:, item) + adjoint(:, item) * bend(:, item) * increment(:, left)
          end select

       end do curvatures

       rows: do item = 1, size(place)
          if (is_free(place(item))) hessian(:, item, column) = curvature(:, place(item))
       end do rows

       ! Only the places that were used are cleared for the next one
       resets: do item = 1, this % root

          if (is_moving(item)) increment(:, item) = 0.0_dp
          if (is_curved(item)) curvature(:, item) = 0.0_dp

       end do resets
    end do columns

  contains

    !===================================================================!
    ! A function of one operand, its slope and its curvature.
    !===================================================================!

    pure subroutine unary(item, operand, image, slope, bend)

      integer , intent(in)  :: item
      real(dp), intent(in)  :: operand(:)
      real(dp), intent(out) :: image(:), slope(:), bend(:)
      real(dp)              :: exponent, factor, change, series(0:2)
      integer               :: point, order, term

      select case (this % node(1, item))
      case (POWER)

         exponent = this % number(item)

         integer_exponent: if (exponent == anint(exponent) .and. abs(exponent) < 100.0_dp) then

            image = operand ** nint(exponent)
            slope = exponent * operand ** (nint(exponent) - 1)
            bend  = 0.0_dp

            if (exponent /= 1.0_dp) bend = exponent * (exponent - 1.0_dp) * operand ** (nint(exponent) - 2)

         else

            image = operand ** exponent
            slope = exponent * operand ** (exponent - 1.0_dp)
            bend  = exponent * (exponent - 1.0_dp) * operand ** (exponent - 2.0_dp)

         end if integer_exponent

      case (SINE)

         image = sin(operand)
         slope = cos(operand)
         bend  = -image

      case (COSINE)

         image = cos(operand)
         slope = -sin(operand)
         bend  = -image

      case (EXPONENTIAL)

         image = exp(operand)
         slope = image
         bend  = image

      case (LOGARITHM)

         image = log(operand)
         slope = 1.0_dp / operand
         bend  = -slope ** 2

      case (TANGENT)

         image = tanh(operand)
         slope = 1.0_dp - image ** 2
         bend  = -2.0_dp * image * slope

      case (ROOT)

         image = sqrt(operand)
         slope = 0.5_dp / image
         bend  = -0.5_dp * slope / operand

      case (HEAVISIDE)

         image = merge(1.0_dp, 0.0_dp, operand > 0.0_dp)
         slope = 0.0_dp
         bend  = 0.0_dp

      case (NORMALIZED_COSH)

         ! The derivative of order m is the sum over i, of the parity of
         ! m, of 2 x ** i / (i! (m + i + 1) (m + i + 2)). All terms have
         ! one sign, so nothing cancels, near zero or away from it
         each_point: do point = 1, size(operand)

            series = 0.0_dp

            derivatives: do order = 0, 2

               associate (level => nint(this % number(item)) + order, argument => operand(point))

                 term   = mod(level, 2)
                 factor = merge(argument, 1.0_dp, term == 1)

                 terms: do

                    change        = 2.0_dp * factor / (real(level + term + 1, dp) * real(level + term + 2, dp))
                    series(order) = series(order) + change

                    if (term > abs(argument) .and. abs(change) <= epsilon(1.0_dp) * abs(series(order))) exit terms

                    factor = factor * (argument / (term + 1)) * (argument / (term + 2))
                    term   = term + 2

                 end do terms

               end associate

            end do derivatives

            image(point) = series(0)
            slope(point) = series(1)
            bend(point)  = series(2)

         end do each_point

      end select

    end subroutine unary

  end subroutine evaluate

end module operation_expression
