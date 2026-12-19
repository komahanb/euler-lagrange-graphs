!=====================================================================!
! Module that states the sum of functionals: the objective of a
! Lagrangian, each piece an integral or a smooth maximum over its own
! factor, with its own window of time and its own constant term.
!
!      J = J_1 + J_2 + ... + J_P
!
!             piece    integrated over     window of time
!             J_1      omega               the whole
!             J_2      omega               t from a to b
!             J_3      the face at t = T
!
! The sum is a list, so that the Lagrangian of a subsystem adds its
! own objective to the sum of Lagrangians, as it adds its own laws,
! and no integrand of one subsystem is written into another's. Its
! value, its gradient in the state and its partial in the design are
! the sums of the pieces'.
!
! Pieces that share one declaration are the pieces of a union
! (operation_field, united): of integrals their sum, as any other
! pieces; of smooth maxima the smooth maximum over the union, whose
! differential is the sum of the pieces', each times its share
! (union_shares). A join, whose parts have the pieces of one union
! among them, gives each part the shares of its pieces.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_functional

  use util_precision , only : dp
  use operation_field, only : continuous_field, discrete_field, union_shares

  implicit none

  private
  public :: functional_sum, shared_differential

  !-------------------------------------------------------------------!
  ! Type that models the sum of functionals, each a piece
  !-------------------------------------------------------------------!

  type :: functional_sum

     type(continuous_field), allocatable :: piece(:)

   contains

     procedure :: num_pieces
     procedure :: unites_maxima
     procedure :: at           => sum_at
     procedure :: values       => sum_values
     procedure :: differential => sum_differential
     procedure :: jet_form     => sum_jet_form
     procedure :: mark_reads   => sum_mark_reads

     procedure, private :: union_of
     procedure, private :: shares

  end type functional_sum

contains

  !===================================================================!
  ! Returns the number of pieces, none before one is given
  !===================================================================!

  pure integer function num_pieces(this)

    class(functional_sum), intent(in) :: this

    num_pieces = 0
    if (allocated(this % piece)) num_pieces = size(this % piece)

  end function num_pieces

  !===================================================================!
  ! Returns the union each piece belongs to, by the first piece of its
  ! declaration: a piece of no union is its own
  !===================================================================!

  pure function union_of(this) result(first)

    class(functional_sum), intent(in) :: this
    integer                           :: first(size(this % piece))

    integer :: p, q

    do p = 1, size(first)
       first(p) = p
       if (.not. this % piece(p) % declaration % declared()) cycle
       do q = 1, p - 1
          if (.not. this % piece(q) % declaration % matches(this % piece(p) % declaration)) cycle
          first(p) = q
          exit
       end do
    end do

  end function union_of

  !===================================================================!
  ! Returns whether two pieces or more are of one union of smooth
  ! maxima, whose differential weighs each by its share
  !===================================================================!

  pure logical function unites_maxima(this)

    class(functional_sum), intent(in) :: this

    integer :: p

    associate (first => this % union_of())
      unites_maxima = any([(first(p) /= p .and. this % piece(p) % weight > 0.0_dp, p = 1, size(first))])
    end associate

  end function unites_maxima

  !===================================================================!
  ! Returns the value of each piece on a solution, values(c, p) of the
  ! piece p in the column c of the solution's expansion
  !===================================================================!

  function sum_values(this, solution) result(values)

    class(functional_sum), intent(in) :: this
    type(discrete_field) , intent(in) :: solution
    real(dp)             , allocatable :: values(:,:)

    type(discrete_field) :: one
    integer              :: p

    do p = 1, size(this % piece)
       one = this % piece(p) % at(solution)
       if (p == 1) allocate(values(size(one % value, 2), size(this % piece)))
       values(:, p) = one % value(1, :)
    end do

  end function sum_values

  !===================================================================!
  ! Returns the value of the sum on a solution, a field of the design
  ! factor of one point and one component per column of the expansion,
  ! as a functional's is (operation_field, field_at): of the pieces of
  ! one union their union's value, once
  !===================================================================!

  function sum_at(this, solution) result(functional)

    class(functional_sum), intent(in) :: this
    type(discrete_field) , intent(in) :: solution
    type(discrete_field)              :: functional

    real(dp), allocatable :: values(:,:), union(:), share(:,:), total(:)
    integer , allocatable :: first(:), members(:)
    integer               :: p, k

    functional = this % piece(1) % at(solution)
    if (size(this % piece) == 1) return
    values = this % values(solution)
    first  = this % union_of()
    allocate(total(size(values, 1)), source=0.0_dp)
    do p = 1, size(first)
       if (first(p) /= p) cycle
       members = pack([(k, k = 1, size(first))], first == p)
       call union_shares(this % piece(p) % weight, transpose(values(:, members)), union, share)
       total = total + union
    end do
    functional % value(1, :) = total

  end function sum_at

  !===================================================================!
  ! Returns the share of each piece in the differential of the sum on a
  ! solution, share(c, p) in the column c: one, and zero along every
  ! expansion, but for the pieces of a union of smooth maxima
  ! (union_shares)
  !===================================================================!

  function shares(this, solution) result(share)

    class(functional_sum), intent(in) :: this
    type(discrete_field) , intent(in) :: solution
    real(dp)             , allocatable :: share(:,:)

    real(dp), allocatable :: values(:,:), union(:), of_union(:,:)
    integer , allocatable :: first(:), members(:)
    integer               :: p, k

    first  = this % union_of()
    values = this % values(solution)
    allocate(share(size(values, 1), size(first)), source=0.0_dp)
    do p = 1, size(first)
       if (first(p) /= p) cycle
       members = pack([(k, k = 1, size(first))], first == p)
       call union_shares(this % piece(p) % weight, transpose(values(:, members)), union, of_union)
       share(:, members) = transpose(of_union)
    end do

  end function shares

  !===================================================================!
  ! Returns the differential of the sum on a solution: its gradient in
  ! the jet at every node and its partial in each design coordinate, in
  ! every column of the expansion, the sums of the pieces' differentials
  ! each times its share,
  !
  !      dJ = pi_1 dJ_1 + ... + pi_P dJ_P,
  !
  ! the shares given, share(c, p) of the piece p in the column c, or
  ! those of the unions among the pieces
  !===================================================================!

  subroutine sum_differential(this, solution, gradient, partial, share)

    class(functional_sum) , intent(in)           :: this
    type(discrete_field)  , intent(in)           :: solution
    real(dp), allocatable , intent(out)          :: gradient(:,:,:), partial(:,:)
    real(dp)              , intent(in), optional :: share(0:,:)

    real(dp), allocatable :: g(:,:,:), s(:,:), weighed(:,:)
    integer               :: p
    logical               :: shared

    ! the shares enter where a union is among the pieces
    shared = present(share)
    if (shared) then
       weighed = share
    else
       shared = this % unites_maxima()
       if (shared) weighed = this % shares(solution)
    end if
    call this % piece(1) % differential(solution, gradient, partial)
    if (shared) call shared_differential(weighed(:, 1), gradient, partial)
    do p = 2, size(this % piece)
       call this % piece(p) % differential(solution, g, s)
       if (shared) call shared_differential(weighed(:, p), g, s)
       gradient = gradient + g
       partial  = partial  + s
    end do

  end subroutine sum_differential

  !===================================================================!
  ! Returns the differential of a piece times its share, along each
  ! expansion to the first order: (pi dJ)' = pi (dJ)' + pi' dJ
  !===================================================================!

  pure subroutine shared_differential(share, gradient, partial)

    real(dp), intent(in)    :: share(0:)
    real(dp), intent(inout) :: gradient(:,:,0:), partial(:,0:)

    integer :: c

    do c = 1, ubound(gradient, 3)
       gradient(:, :, c) = share(0) * gradient(:, :, c) + share(c) * gradient(:, :, 0)
       partial(:, c)     = share(0) * partial(:, c) + share(c) * partial(:, 0)
    end do
    gradient(:, :, 0) = share(0) * gradient(:, :, 0)
    partial(:, 0)     = share(0) * partial(:, 0)

  end subroutine shared_differential

  !===================================================================!
  ! Returns the sum with every piece in its jet form
  !===================================================================!

  function sum_jet_form(this) result(image)

    class(functional_sum), intent(in) :: this
    type(functional_sum)              :: image

    integer :: p

    image % piece = this % piece
    do p = 1, size(this % piece)
       image % piece(p) = this % piece(p) % jet_form()
    end do

  end function sum_jet_form

  !===================================================================!
  ! Marks the unknowns the pieces read, and the highest read
  !===================================================================!

  subroutine sum_mark_reads(this, reads, highest)

    class(functional_sum), intent(in)    :: this
    logical              , intent(inout) :: reads(:)
    integer              , intent(inout) :: highest

    integer :: p

    do p = 1, size(this % piece)
       call this % piece(p) % mark_reads(reads, highest)
    end do

  end subroutine sum_mark_reads

end module operation_functional
