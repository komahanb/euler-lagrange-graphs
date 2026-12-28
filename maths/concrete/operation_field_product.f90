!=====================================================================!
! The product of two fields, written once for every kind of field.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_field:operation_field_arithmetic) operation_field_product

  use operation_continuous_field     , only : continuous_residual
  use operation_continuous_lagrangian, only : continuous_lagrangian
  use operation_discrete_lagrangian  , only : discrete_lagrangian

  implicit none

contains

  !=====================================================================!
  ! left * right: a field times a law, in either order, is the term of
  ! the law with the field as its multiplier, a Lagrangian of the kind
  ! of the law. Any other product is a copy of left, multiplied by
  ! right; a Lagrangian is the one that is copied.
  !=====================================================================!

  module impure function field_product(left, right) result(product)

    class(field), intent(in)  :: left, right
    class(field), allocatable :: product, law, multiplier

    kinds: if (is_law(left) .neqv. is_law(right)) then

       if (is_lagrangian(left) .or. is_lagrangian(right)) &
            & error stop 'field_product: a law joins a Lagrangian with its multiplier, as problem + lambda * law'

       order: if (is_law(right)) then

          allocate(law, source = right)
          allocate(multiplier, source = left)

       else

          allocate(law, source = left)
          allocate(multiplier, source = right)

       end if order

       select type (law)
       class is (continuous_residual)
          allocate(continuous_lagrangian :: product)
       class default
          allocate(discrete_lagrangian :: product)
       end select

       select type (product)
       class is (lagrangian)

          select type (law)
          class is (residual)
             call product % construct(law, multiplier)
          end select

       end select

    else if (is_lagrangian(right) .and. .not. is_lagrangian(left)) then

       allocate(product, source = right)
       call product % multiply_field(left)

    else

       allocate(product, source = left)
       call product % multiply_field(right)

    end if kinds

  end function field_product

end submodule operation_field_product
