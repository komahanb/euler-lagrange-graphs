!=====================================================================!
! The operations on a field that are made of its transform, written
! once for every kind of field.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_field) operation_field_transform

  use operation_expression, only : SUM, PRODUCT, QUOTIENT, POWER

  implicit none

contains

  !=====================================================================!
  ! Adds a constant to this field at each point.
  !=====================================================================!

  module pure subroutine field_add_constant(this, value)

    class(field), intent(inout) :: this
    real(dp)    , intent(in)    :: value

    call this % transform(SUM, number = value)

  end subroutine field_add_constant

  !=====================================================================!
  ! Multiplies this field by other at each point.
  !=====================================================================!

  module impure subroutine field_multiply_field(this, other)

    class(field), intent(inout) :: this
    class(field), intent(in)    :: other

    call this % transform(PRODUCT, other = other)

  end subroutine field_multiply_field

  !=====================================================================!
  ! Divides this field by other at each point.
  !=====================================================================!

  module impure subroutine field_divide_field(this, other)

    class(field), intent(inout) :: this
    class(field), intent(in)    :: other

    call this % transform(QUOTIENT, other = other)

  end subroutine field_divide_field

  !=====================================================================!
  ! Raises this field to exponent at each point.
  !=====================================================================!

  module pure subroutine field_raise(this, exponent)

    class(field), intent(inout) :: this
    real(dp)    , intent(in)    :: exponent

    call this % transform(POWER, number = exponent)

  end subroutine field_raise

end submodule operation_field_transform
