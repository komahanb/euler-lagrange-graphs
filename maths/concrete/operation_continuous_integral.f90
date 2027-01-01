!=====================================================================!
! The integral over the continuous manifold: of a field, or of a
! Lagrangian, which is a field whose terms have slices of their own.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

submodule (operation_continuous_field) operation_continuous_integral

  use operation_lagrangian, only : lagrangian
  use operation_field     , only : GREATER

  implicit none

contains

  !=====================================================================!
  ! The integral of integrand over the continuous manifold: the
  ! integrand and the lines that it is integrated on, for each portion
  ! of a sum with the sign of its orientation. That of a Lagrangian is
  ! its objective, and the integral of each law times its multiplier
  ! over the slice of the law.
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
