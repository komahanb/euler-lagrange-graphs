!=====================================================================!
! The operators of a field whose bodies ask the kind of an operand,
! written once for every kind of field.
!
! Each operator is a binding on a copy of an operand: + is add, * is
! multiply_field, / is divide_field, and - is add of the negative. So
! an operator means what its binding means for the kind: values are
! added, laws are joined, and Lagrangians are assembled. A field times
! a law is the term <field, law>, the Lagrangian that construct makes,
! so problem = objective + lambda * constraints is written as it is
! read.
!
! The Lagrangian extends field and is declared after it, so the bodies
! that name it are in this submodule. That of the product makes a
! Lagrangian of the kind of the law, so it is with the concretions, in
! operation_field_product.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_field) operation_field_arithmetic

  use operation_lagrangian, only : lagrangian

  implicit none

contains

  !=====================================================================!
  ! left + right: right is added to a copy of left. When right is a
  ! Lagrangian, both are added to an empty Lagrangian, in the order
  ! they are written.
  !=====================================================================!

  module impure function field_sum(left, right) result(sum)

    class(field), intent(in)  :: left, right
    class(field), allocatable :: sum

    if (is_law(left) .neqv. is_law(right)) &
         & error stop 'field_sum: a law joins a law, or a Lagrangian with its multiplier, as lambda * law'

    assembly: if (is_lagrangian(right)) then

       allocate(sum, mold = right)
       call sum % add(left)

    else
       allocate(sum, source = left)
    end if assembly

    call sum % add(right)

  end function field_sum

  !=====================================================================!
  ! left - right: the negative of right is added to left. The
  ! difference of two residuals is the laws of the first without those
  ! of the second.
  !=====================================================================!

  module impure function field_difference(left, right) result(difference)

    class(field)   , intent(in)  :: left, right
    class(field)   , allocatable :: difference, negative
    class(residual), allocatable :: remaining

    if (is_law(left) .neqv. is_law(right)) error stop 'field_difference: only a law is taken from a law'

    kinds: if (.not. is_law(right)) then

       allocate(negative, source = right)
       call negative % multiply(-1.0_dp)
       allocate(difference, source = left % field_sum(negative))
       return

    end if kinds

    remaining = left

    select type (right)
    class is (residual)

       if (remaining % num_laws() < right % num_laws()) error stop 'field_difference: a law that is not there is not taken away'
       if (right % num_laws() > 0) call remove_laws(right)

    end select

    ! Without a law left, the difference is an empty residual
    if (.not. allocated(remaining)) allocate(difference, mold = left)
    if (allocated(remaining))       call move_alloc(remaining, difference)

    difference % manifold => left % manifold

  contains

    !===================================================================!
    ! Takes each law of right away once.
    !===================================================================!

    recursive impure subroutine remove_laws(removed)

      class(residual), intent(in) :: removed

      call remove_law(remaining, removed)

      if (allocated(removed % joined)) call remove_laws(removed % joined)

    end subroutine remove_laws

    !===================================================================!
    ! Takes the first law that equals removed out of laws, and joins the
    ! one before it to the one after it.
    !===================================================================!

    recursive impure subroutine remove_law(laws, removed)

      class(residual), allocatable, intent(inout) :: laws
      class(residual), intent(in)                 :: removed
      class(residual), allocatable                :: next
      logical                                     :: is_same

      if (.not. allocated(laws)) error stop 'field_difference: a law that is not there is not taken away'

      is_same = laws % inequality .eqv. removed % inequality

      if (is_same) is_same = laws % equation % equals(removed % equation)

      removal: if (is_same) then

         call move_alloc(laws % joined, next)
         call move_alloc(next, laws)

      else
         call remove_law(laws % joined, removed)
      end if removal

    end subroutine remove_law

  end function field_difference

  !=====================================================================!
  ! f * A, for a slice A: the term of the law that A satisfies, with f
  ! as its multiplier. The law keeps the points of A where its equation
  ! is zero, so its multiplier is what a functional gains when they
  ! move. A manifold that no equation defines has no law, and a region
  ! ends at a slice, whose law it is. A slice by two equations has two
  ! laws, and each is stated by itself: left * A % residual(right).
  !=====================================================================!

  module impure function field_manifold_product(left, right) result(product)

    class(field)   , intent(in)         :: left
    class(manifold), intent(in), target :: right
    class(field)   , allocatable        :: product
    class(residual), pointer            :: law, equality
    integer                             :: item, num_laws, num_equations

    num_laws      = 0
    num_equations = 0

    if (allocated(right % laws)) num_laws = right % laws % num_laws()

    equalities: do item = 1, num_laws

       law => right % laws % law(item)

       if (law % inequality) cycle equalities

       equality => law
       num_equations = num_equations + 1

    end do equalities

    if (num_equations /= 1) error stop 'field_manifold_product: only a slice by one equation has a law, and its multiplier'

    allocate(product, source = left * right % residual(equality % equation))

  end function field_manifold_product

  !=====================================================================!
  ! left / right: a copy of left, divided by right. A field divided by
  ! a Lagrangian is an objective divided by an objective, under the
  ! laws of right.
  !=====================================================================!

  module impure function field_quotient(left, right) result(quotient)

    class(field), intent(in)  :: left, right
    class(field), allocatable :: quotient

    if (is_law(right) .and. .not. is_law(left)) &
         & error stop 'field_quotient: a law is divided by a field, never a field by a law'

    numerator: if (is_lagrangian(right)) then

       allocate(quotient, mold = right)
       call quotient % add(left)

    else
       allocate(quotient, source = left)
    end if numerator

    call quotient % divide_field(right)

  end function field_quotient

  !=====================================================================!
  ! f / a: a field is divided by the constant field a at each point, so
  ! the digits are those of the quotient. The laws and a Lagrangian are
  ! scaled by 1 / a.
  !=====================================================================!

  module impure function field_real_quotient(left, right) result(quotient)

    class(field), intent(in)  :: left
    real(dp)    , intent(in)  :: right
    class(field), allocatable :: quotient

    allocate(quotient, source = left)

    divisor: if (is_law(left) .or. is_lagrangian(left)) then
       call quotient % multiply(1.0_dp / right)
    else
       call quotient % divide_field(constant_field(left, right))
    end if divisor

  end function field_real_quotient

  !=====================================================================!
  ! a / f: the constant field a, divided by f. Divided by a Lagrangian,
  ! a is an objective, of the kind of the objective of f.
  !=====================================================================!

  module impure function real_field_quotient(left, right) result(quotient)

    real(dp)    , intent(in)  :: left
    class(field), intent(in)  :: right
    class(field), allocatable :: quotient

    select type (right)
    class is (residual)

       error stop 'real_field_quotient: a law is divided by a number, never a number by a law'

    class is (lagrangian)

       allocate(quotient, mold = right)

       if (allocated(right % objective)) call quotient % add(constant_field(right % objective, left))

    class default
       allocate(quotient, source = constant_field(right, left))
    end select

    call quotient % divide_field(right)

  end function real_field_quotient

  !=====================================================================!
  ! Whether a field is a residual.
  !=====================================================================!

  pure function is_law(operand)

    class(field), intent(in) :: operand
    logical                  :: is_law

    select type (operand)
    class is (residual)
       is_law = .true.
    class default
       is_law = .false.
    end select

  end function is_law

  !=====================================================================!
  ! Whether a field is a Lagrangian.
  !=====================================================================!

  pure function is_lagrangian(operand)

    class(field), intent(in) :: operand
    logical                  :: is_lagrangian

    select type (operand)
    class is (lagrangian)
       is_lagrangian = .true.
    class default
       is_lagrangian = .false.
    end select

  end function is_lagrangian

  !=====================================================================!
  ! The constant field value, of the kind of sample and on its manifold.
  !=====================================================================!

  impure function constant_field(sample, value) result(constant)

    class(field), intent(in)  :: sample
    real(dp)    , intent(in)  :: value
    class(field), allocatable :: constant

    allocate(constant, mold = sample)
    constant % manifold => sample % manifold
    call constant % add_constant(value)

  end function constant_field

end submodule operation_field_arithmetic
