!=====================================================================!
! The integral over the continuous manifold: of a field, or of a
! Lagrangian, which is a field whose terms have slices of their own.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_field) operation_continuous_integral

  use operation_lagrangian, only : lagrangian
  use operation_field     , only : GREATER, ROOT

  implicit none

contains

  !=====================================================================!
  ! The integral of integrand over the continuous manifold: the
  ! integrand and the lines that it is integrated on, for each portion
  ! of a sum with the sign of its orientation. That of a Lagrangian is
  ! its objective, and the integral of each law times its multiplier
  ! over the slice of the law. On a parametrization the integrand reads
  ! the places, and is multiplied by their element.
  !=====================================================================!

  recursive module impure function continuous_integral(this, integrand) result(total)

    class(continuous_manifold), intent(in), target :: this
    class(field)              , intent(in)         :: integrand
    class(field)              , allocatable        :: total
    type(continuous_field)    , allocatable        :: functional

    allocate(functional)
    functional % manifold => this

    select type (integrand)
    class is (continuous_field)

       if (integrand % formula % root == 0) error stop 'integral: only that of a formula is written yet'

       allocate(functional % integrand(1), functional % portion(1))
       functional % integrand(1) = integrand % formula

       ! A manifold without a coordinate is one point
       coordinates: if (allocated(this % axis)) then

          functional % portion(1) % axis = this % axis
          functional % portion(1) % line = this % line

       else
          allocate(functional % portion(1) % axis(0), functional % portion(1) % line(0))
       end if coordinates

       given_places: if (allocated(this % placed)) then
          if (size(this % placed) > 0) call place_integrand(functional % integrand(1))
       end if given_places

       if (this % orientation /= 1) call functional % multiply(real(this % orientation, dp))
       if (allocated(this % joined)) call functional % add(this % joined % integral(integrand))

    class is (lagrangian)

       call functional % add(integrand % objective)

       if (allocated(integrand % lambda)) call add_terms(integrand)

    class default

       error stop 'integral: over a continuous manifold, only that of a continuous field is written yet'

    end select

    call move_alloc(functional, total)

  contains

    !===================================================================!
    ! Puts the places of a parametrization into an integrand, and
    ! multiplies it by their element: what a unit of the coordinates
    ! that are not fixed measures there. The element is the root of the
    ! determinant of the products of the directions. A direction is the
    ! slope of the places along one parameter, or a coordinate that no
    ! place reads, which is a direction of its own.
    !===================================================================!

    impure subroutine place_integrand(formula)

      type(expression), intent(inout) :: formula
      type(expression)                :: slope(3, size(this % placed)), products(3, 3), term, zero, element
      integer                         :: direction, other, place, num_free
      logical                         :: is_parameter

      num_free = 0
      call zero % append_number(0.0_dp)

      axes: do direction = 1, size(this % axis)

         if (this % line(direction) % first == this % line(direction) % last) cycle axes

         is_parameter = .false.

         slopes: do place = 1, size(this % placed)

            term = this % place(place)
            call term % differentiate(name = trim(this % axis(direction)))

            if (term % root == 0) term = zero
            if (this % place(place) % reads_coordinate(this % axis(direction))) is_parameter = .true.
            if (num_free < 3) slope(num_free + 1, place) = term

         end do slopes

         if (.not. is_parameter) cycle axes
         if (num_free == 3) error stop 'integral: a parametrization of more than three parameters is not written yet'

         num_free = num_free + 1

      end do axes

      coordinates: do place = 1, size(this % placed)
         call formula % replace(trim(this % placed(place)), this % place(place))
      end do coordinates

      if (num_free == 0) return

      rows: do direction = 1, num_free
         columns: do other = 1, num_free

            products(direction, other) = zero

            sums: do place = 1, size(this % placed)

               term = slope(direction, place)
               call term % combine(MULTIPLICATION, slope(other, place))
               call products(direction, other) % combine(ADDITION, term)

            end do sums
         end do columns
      end do rows

      element = products(1, 1)

      determinant: if (num_free == 2) then
         element = minor(products, 1, 2, 1, 2)
      else if (num_free == 3) then

         call element % combine(MULTIPLICATION, minor(products, 2, 3, 2, 3))
         term = products(1, 2)
         call term % combine(MULTIPLICATION, minor(products, 2, 3, 3, 1))
         call element % combine(ADDITION, term)
         term = products(1, 3)
         call term % combine(MULTIPLICATION, minor(products, 2, 3, 1, 2))
         call element % combine(ADDITION, term)

      end if determinant

      call element % transform(ROOT)
      call formula % combine(MULTIPLICATION, element)

    end subroutine place_integrand

    !===================================================================!
    ! The determinant of two rows and two columns of the products.
    !===================================================================!

    pure function minor(products, row, next_row, column, next_column) result(determinant)

      type(expression), intent(in) :: products(3, 3)
      integer         , intent(in) :: row, next_row, column, next_column
      type(expression)             :: determinant, other_term

      determinant = products(row, column)
      call determinant % combine(MULTIPLICATION, products(next_row, next_column))
      other_term = products(row, next_column)
      call other_term % combine(MULTIPLICATION, products(next_row, column))
      call other_term % transform(MULTIPLICATION, number = -1.0_dp)
      call determinant % combine(ADDITION, other_term)

    end function minor

    !===================================================================!
    ! Adds the term of each law of a Lagrangian.
    !
    ! The term of an inequality g <= 0 is half of max(0, mu + g) ** 2 -
    ! mu ** 2. It is stationary in mu where the larger of 0 and mu + g
    ! is mu: mu is at least zero, g at most zero, and one of the two is
    ! zero. In a free field its partial is that of mu g.
    !===================================================================!

    impure subroutine add_terms(problem)

      class(lagrangian)     , intent(in), target :: problem
      class(residual)       , pointer            :: law
      type(continuous_field)                     :: term
      type(expression)                           :: multiplier, squared
      integer               , allocatable        :: variable(:)
      integer                                    :: item

      select type (lambda => problem % lambda)
      class is (continuous_field)
         multiplier = lambda % formula
      end select

      variable = multiplier % variables()

      laws: do item = 1, problem % constraints % num_laws()

         law => problem % constraints % law(item)

         term % formula = expression()
         call term % formula % append_leaf(FIELD_NODE, multiplier % leaf_name(variable(item)))
         squared = term % formula

         select type (equation => law % equation)
         class is (continuous_field)

            law_term: if (law % inequality) then

               call term % formula % combine(ADDITION, equation % formula)
               call term % formula % transform(GREATER, number = 0.0_dp)
               call term % formula % raise(2.0_dp)
               call squared % raise(2.0_dp)
               call squared % transform(MULTIPLICATION, number = -1.0_dp)
               call term % formula % combine(ADDITION, squared)
               call term % formula % transform(MULTIPLICATION, number = 0.5_dp)

            else
               call term % formula % combine(MULTIPLICATION, equation % formula)
            end if law_term

         end select

         call functional % add(law % slice % integral(term))

      end do laws

    end subroutine add_terms

  end function continuous_integral

end submodule operation_continuous_integral
