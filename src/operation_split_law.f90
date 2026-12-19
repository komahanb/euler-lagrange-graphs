!=====================================================================!
! Module that states the split law of the units of one physical slot.
!
! A slot of a Lagrangian, its dissipation or its stored energy, may be
! stated as a sum of units of one form, each with weights of its own.
! The motion reads their sum alone, so that the weights among the units
! are free along every direction that leaves the sum unchanged, and the
! stationarity of an objective of the motion states nothing there. With
! G the rates of the slot's force in its weights w, every time step a
! row,
!
!      removal     G on the amplitudes, one column a unit, by QR with
!                  column pivoting: a unit with |R_ii| below round-off
!                  of |R_11| is a sum of the others', its amplitude
!                  taken by them and its weights put at wbar, once, at
!                  the weights the iteration starts from
!      law         Z^T (w - wbar) = 0,   Z the null space of G,
!
! the law with a multiplier eta of its own, so that of the weights that
! give one motion the solution is the nearest to wbar, unique whatever
! the weights the iteration starts from. It is neither a penalty nor a
! bound. Z is formed again at each iterate, for G depends on w.
!
! Which of G's singular values are zero is the rank's rule:
!
!      SPLIT_RANK_BY_PRECISION   those below round-off of the largest
!      SPLIT_RANK_BY_CHANGE      those below the change |G_k - G_k-1|
!                                of G over the last step too
!
! By Weyl's inequality a singular value moves by at most the change of
! G, so that one below it is not told from zero at the solution, which
! the next step may be. The change falls to zero with the steps, and the
! second rule to the first. A step of such a law that does not lower
! the objective is withdrawn and the bound divided by ten (eased), to
! the first rule at the least. The first rule is the default: it reads
! no direction that the motion reads. The second may, far from the
! solution, and draws the weights there towards wbar, where J may be
! stationary and not least, as it is at zero for units even in their
! weights. It is stated by a program that has tried it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_split_law

  use util_precision , only : dp
  use util_orthogonal, only : pivoted_triangle, right_singular

  implicit none

  private
  public :: split_law, split_rows
  public :: SPLIT_RANK_BY_PRECISION, SPLIT_RANK_BY_CHANGE

  integer, parameter :: SPLIT_RANK_BY_PRECISION = 1
  integer, parameter :: SPLIT_RANK_BY_CHANGE    = 2

  !-------------------------------------------------------------------!
  ! Type that models the split law of one slot: the design coordinates
  ! of its units' weights, the unit of each, the coordinate of each
  ! unit's amplitude, in which the unit's force is linear, and wbar
  !-------------------------------------------------------------------!

  type :: split_law
     integer , allocatable :: coordinates(:)
     integer , allocatable :: unit(:)
     integer , allocatable :: amplitudes(:)
     real(dp), allocatable :: reference(:)
     integer               :: rank = SPLIT_RANK_BY_PRECISION
   contains
     procedure :: num_units  => split_num_units
     procedure :: redundant  => split_redundant
  end type split_law

  interface split_law
     module procedure create_split_law
  end interface split_law

  !-------------------------------------------------------------------!
  ! Type that models the space of one law at an iterate: the units not
  ! removed, the singular values of G on their weights with the right
  ! vectors, their round-off, and the bound below which one reads zero
  !-------------------------------------------------------------------!

  type :: split_space
     logical , allocatable :: present(:)
     integer , allocatable :: free(:)
     real(dp), allocatable :: sigma(:), v(:,:)
     real(dp)              :: rounding = 0.0_dp
     real(dp)              :: bound    = 0.0_dp
   contains
     procedure :: nullity => space_nullity
  end type split_space

  !-------------------------------------------------------------------!
  ! Type that models the rows of every split law of a design, one for
  ! each coordinate they read, with one multiplier each. The column
  ! basis(:, i) is a direction of Z, or the unit vector of a weight of a
  ! unit removed, where active(i), and zero elsewhere,
  !
  !      active      basis_i . (w - wbar) = 0
  !      elsewhere   eta_i = 0
  !
  ! and basis eta enters the stationarity in the design.
  !-------------------------------------------------------------------!

  type :: split_rows
     type(split_law)  , allocatable :: laws(:)
     type(split_space), allocatable :: spaces(:)
     integer                        :: num_designs = 0
     integer                        :: num_rows    = 0
     real(dp)         , allocatable :: rates(:,:)
     real(dp)         , allocatable :: basis(:,:)
     real(dp)         , allocatable :: reference(:)
     logical          , allocatable :: active(:)
   contains
     procedure :: reduced     => rows_reduced
     procedure :: spanned     => rows_spanned
     procedure :: relaxed     => rows_relaxed
     procedure :: eased       => rows_eased
     procedure :: excess      => rows_excess
     procedure :: violation   => rows_violation
     procedure :: reads       => rows_reads
     procedure :: num_null    => rows_num_null
     procedure :: num_removed => rows_num_removed
     procedure, private :: formed => rows_formed
  end type split_rows

  interface split_rows
     module procedure create_split_rows
  end interface split_rows

contains

  !===================================================================!
  ! Creates the split law of a slot from its units, the coordinates of
  ! unit k in units(:, k), zero where it has fewer than the others, and
  ! the coordinate of each unit's amplitude. wbar is zero, the law's
  ! weights then the smallest, unless reference states it in the shape
  ! of units; an amplitude's is zero, for a unit removed leaves its
  ! force to the others whole. Invalid input: a coordinate of two units
  ! or stated twice; an amplitude that is not its unit's, or whose
  ! reference is not zero; a rank that is not one of the rules.
  !===================================================================!

  function create_split_law(units, amplitudes, reference, rank) result(this)

    integer , intent(in)           :: units(:,:), amplitudes(:)
    real(dp), intent(in), optional :: reference(:,:)
    integer , intent(in), optional :: rank
    type(split_law)                :: this

    integer :: k, i

    if (size(amplitudes) /= size(units, 2)) error stop 'operation_split_law: each unit of a slot has one amplitude'
    if (present(reference)) then
       if (any(shape(reference) /= shape(units))) error stop 'operation_split_law: the reference of the weights has the &
            &shape of the units'
    end if
    allocate(this % coordinates(0), this % unit(0), this % reference(0))
    do k = 1, size(units, 2)
       if (.not. any(units(:, k) == amplitudes(k))) error stop 'operation_split_law: the amplitude of a unit is one of &
            &its weights'
       do i = 1, size(units, 1)
          if (units(i, k) == 0) cycle
          if (units(i, k) < 0 .or. any(this % coordinates == units(i, k))) error stop 'operation_split_law: a weight is &
               &a coordinate of the design and of one unit'
          this % coordinates = [this % coordinates, units(i, k)]
          this % unit        = [this % unit, k]
          if (present(reference)) then
             if (units(i, k) == amplitudes(k) .and. reference(i, k) /= 0.0_dp) error stop 'operation_split_law: the &
                  &reference of an amplitude is zero'
             this % reference = [this % reference, reference(i, k)]
          else
             this % reference = [this % reference, 0.0_dp]
          end if
       end do
    end do
    this % amplitudes = amplitudes
    if (present(rank)) then
       if (rank /= SPLIT_RANK_BY_PRECISION .and. rank /= SPLIT_RANK_BY_CHANGE) error stop 'operation_split_law: the &
            &rank of a split law is by SPLIT_RANK_BY_PRECISION or SPLIT_RANK_BY_CHANGE'
       this % rank = rank
    end if

  end function create_split_law

  !===================================================================!
  ! Returns the number of units of the slot
  !===================================================================!

  pure integer function split_num_units(this) result(count)

    class(split_law), intent(in) :: this

    count = size(this % amplitudes)

  end function split_num_units

  !===================================================================!
  ! Returns the units among those present whose force is a sum of the
  ! others', to round-off, and the share of each survivor in each:
  !
  !      g_removed(j) = sum over i of share(i, j) g_survivors(i),
  !
  ! g_k the rate of the slot's force in the amplitude of unit k, a
  ! column of rates. QR with column pivoting orders the units, and those
  ! with |R_ii| below round-off of |R_11| are removed.
  !===================================================================!

  pure subroutine split_redundant(this, rates, present, removed, survivors, share)

    class(split_law)      , intent(in)  :: this
    real(dp)              , intent(in)  :: rates(:,:)
    logical               , intent(in)  :: present(:)
    integer , allocatable, intent(out) :: removed(:), survivors(:)
    real(dp), allocatable, intent(out) :: share(:,:)

    real(dp), allocatable :: r(:,:)
    integer , allocatable :: pivot(:), units(:)
    real(dp)              :: least
    integer               :: k, rank, i, j

    units = pack([(k, k = 1, size(present))], present)
    call pivoted_triangle(rates(:, this % amplitudes(units)), r, pivot)
    allocate(removed(0), survivors(0), share(0, 0))
    if (size(units) < 2 .or. size(r, 1) < 1) return
    least = max(size(rates, 1), size(units)) * epsilon(1.0_dp) * abs(r(1, 1))
    if (.not. least > 0.0_dp) return
    rank = count([(abs(r(i, i)) > least, i = 1, size(r, 1))])
    if (rank == size(units)) return
    survivors = units(pivot(1:rank))
    removed   = units(pivot(rank + 1:))
    deallocate(share)
    allocate(share(rank, size(removed)))
    do j = 1, size(removed)
       do i = rank, 1, -1
          share(i, j) = (r(i, rank + j) - dot_product(r(i, i + 1:rank), share(i + 1:rank, j))) / r(i, i)
       end do
    end do

  end subroutine split_redundant

  !===================================================================!
  ! Returns how many singular values of a law read zero below a bound,
  ! round-off at the least
  !===================================================================!

  pure integer function space_nullity(this, bound) result(null)

    class(split_space), intent(in) :: this
    real(dp)          , intent(in) :: bound

    null = count(this % sigma <= max(bound, this % rounding))

  end function space_nullity

  !===================================================================!
  ! Creates the rows of the split laws of a design, none active before
  ! an iterate gives the rates. Invalid input: a coordinate that is not
  ! the design's, or is of two laws.
  !===================================================================!

  function create_split_rows(laws, num_designs) result(this)

    type(split_law), intent(in) :: laws(:)
    integer        , intent(in) :: num_designs
    type(split_rows)            :: this

    logical :: taken(num_designs)
    integer :: l, i

    this % laws        = laws
    this % num_designs = num_designs
    allocate(this % spaces(size(laws)))
    taken = .false.
    do l = 1, size(laws)
       do i = 1, size(laws(l) % coordinates)
          if (laws(l) % coordinates(i) > num_designs) error stop 'operation_split_law: a split law reads the &
               &coordinates of the design'
          if (taken(laws(l) % coordinates(i))) error stop 'operation_split_law: a weight is of one slot'
          taken(laws(l) % coordinates(i)) = .true.
       end do
       allocate(this % spaces(l) % present(laws(l) % num_units()), source=.true.)
       this % num_rows = this % num_rows + size(laws(l) % coordinates)
    end do
    allocate(this % basis(num_designs, this % num_rows), this % reference(num_designs), source=0.0_dp)
    allocate(this % active(this % num_rows), source=.false.)
    do l = 1, size(laws)
       this % reference(laws(l) % coordinates) = laws(l) % reference
    end do

  end function create_split_rows

  !===================================================================!
  ! Removes the units whose force the others' give at the rates of an
  ! iterate s: their amplitudes are taken by the survivors, each by its
  ! share, and their weights are at wbar, the slot's force unchanged.
  ! moved is true where s is so changed. A removal that would violate a
  ! law on the design c(s) <= 0, or c(s) = 0 where equal, by more than s
  ! does, its gradients the rows of a, is not made.
  !===================================================================!

  subroutine rows_reduced(this, rates, c, a, equal, s, moved)

    class(split_rows), intent(inout) :: this
    real(dp)         , intent(in)    :: rates(:,:), c(:), a(:,:)
    logical          , intent(in)    :: equal(:)
    real(dp)         , intent(inout) :: s(:)
    logical          , intent(out)   :: moved

    real(dp), allocatable :: share(:,:), to(:), along(:)
    integer , allocatable :: removed(:), survivors(:)
    real(dp)              :: slack
    integer               :: l, j, i

    moved = .false.
    do l = 1, size(this % laws)
       associate (law => this % laws(l), space => this % spaces(l))
         call law % redundant(rates, space % present, removed, survivors, share)
         if (size(removed) == 0) cycle
         to = s
         do j = 1, size(removed)
            do i = 1, size(survivors)
               to(law % amplitudes(survivors(i))) = to(law % amplitudes(survivors(i))) &
                    & + share(i, j) * s(law % amplitudes(removed(j)))
            end do
         end do
         do i = 1, size(law % coordinates)
            if (any(removed == law % unit(i))) to(law % coordinates(i)) = law % reference(i)
         end do
         along = matmul(a, to - s)
         slack = 1.0e-12_dp * max(1.0_dp, maxval(abs(s)))
         if (any(merge(abs(c + along) > abs(c) + slack, max(c + along, 0.0_dp) > max(c, 0.0_dp) + slack, equal))) cycle
         s = to
         space % present(removed) = .false.
         moved = .true.
       end associate
    end do

  end subroutine rows_reduced

  !===================================================================!
  ! Forms the rows at the rates of an iterate accepted, the bound of
  ! each law's zero by its rule, and returns in eta the multipliers of
  ! the new rows nearest to those of the rows before, in the design
  !===================================================================!

  subroutine rows_spanned(this, rates, eta)

    class(split_rows), intent(inout) :: this
    real(dp)         , intent(in)    :: rates(:,:)
    real(dp)         , intent(inout) :: eta(:)

    real(dp), allocatable :: before(:), r(:,:), v(:,:), sigma(:)
    integer , allocatable :: pivot(:), read(:)
    integer               :: l, i

    before = matmul(this % basis, eta)
    do l = 1, size(this % laws)
       associate (law => this % laws(l), space => this % spaces(l))
         space % free = pack([(i, i = 1, size(law % unit))], space % present(law % unit))
         read = law % coordinates(space % free)
         call pivoted_triangle(rates(:, read), r, pivot)
         call right_singular(r, space % sigma, v)
         if (allocated(space % v)) deallocate(space % v)
         allocate(space % v(size(read), size(read)))
         space % v(pivot, :) = v
         space % rounding = max(size(rates, 1), size(read)) * epsilon(1.0_dp) * space % sigma(1)
         space % bound    = 0.0_dp
         if (law % rank == SPLIT_RANK_BY_CHANGE .and. allocated(this % rates)) then
            call pivoted_triangle(rates(:, read) - this % rates(:, read), r, pivot)
            call right_singular(r, sigma, v)
            space % bound = sigma(1)
         end if
       end associate
    end do
    this % rates = rates
    call this % formed()
    eta = merge(matmul(before, this % basis), 0.0_dp, this % active)

  end subroutine rows_spanned

  !===================================================================!
  ! Forms the basis from the spaces: the directions whose singular
  ! values read zero below each law's bound, then the weights of the
  ! units removed
  !===================================================================!

  subroutine rows_formed(this)

    class(split_rows), intent(inout) :: this

    integer :: l, i, row, at

    this % basis  = 0.0_dp
    this % active = .false.
    row = 0
    do l = 1, size(this % laws)
       associate (law => this % laws(l), space => this % spaces(l))
         at = row
         do i = size(space % sigma) - space % nullity(space % bound) + 1, size(space % sigma)
            at = at + 1
            this % basis(law % coordinates(space % free), at) = space % v(:, i)
            this % active(at) = .true.
         end do
         do i = 1, size(law % coordinates)
            if (space % present(law % unit(i))) cycle
            at = at + 1
            this % basis(law % coordinates(i), at) = 1.0_dp
            this % active(at) = .true.
         end do
         row = row + size(law % coordinates)
       end associate
    end do

  end subroutine rows_formed

  !===================================================================!
  ! Returns whether a law reads as zero a singular value above round-off
  !===================================================================!

  pure logical function rows_relaxed(this) result(relaxed)

    class(split_rows), intent(in) :: this

    integer :: l

    relaxed = any([(this % spaces(l) % nullity(this % spaces(l) % bound) > this % spaces(l) % nullity(0.0_dp), &
         & l = 1, size(this % spaces))])

  end function rows_relaxed

  !===================================================================!
  ! Divides the bounds by ten until a law reads one zero fewer, and
  ! returns true, the multipliers those of the new rows nearest to the
  ! old; false where no law reads a zero above round-off
  !===================================================================!

  logical function rows_eased(this, eta) result(eased)

    class(split_rows), intent(inout) :: this
    real(dp)         , intent(inout) :: eta(:)

    real(dp), allocatable :: before(:)
    integer               :: l, first

    eased = this % relaxed()
    if (.not. eased) return
    before = matmul(this % basis, eta)
    first  = this % num_null()
    do while (this % relaxed() .and. this % num_null() == first)
       do l = 1, size(this % spaces)
          this % spaces(l) % bound = this % spaces(l) % bound / 10.0_dp
       end do
    end do
    call this % formed()
    eta = merge(matmul(before, this % basis), 0.0_dp, this % active)

  end function rows_eased

  !===================================================================!
  ! Returns what the rows add to the stationarity at the design s and
  ! the multipliers eta: basis eta in the design, then each row
  !===================================================================!

  pure function rows_excess(this, s, eta) result(excess)

    class(split_rows), intent(in) :: this
    real(dp)         , intent(in) :: s(:), eta(:)
    real(dp), allocatable         :: excess(:)

    excess = [matmul(this % basis, eta), merge(matmul(s - this % reference, this % basis), eta, this % active)]

  end function rows_excess

  !===================================================================!
  ! Returns the sum of |basis_i . (w - wbar)| over the laws active
  !===================================================================!

  pure real(dp) function rows_violation(this, s) result(violation)

    class(split_rows), intent(in) :: this
    real(dp)         , intent(in) :: s(:)

    violation = sum(abs(matmul(s - this % reference, this % basis)), mask=this % active)

  end function rows_violation

  !===================================================================!
  ! Returns which of the laws read a design coordinate
  !===================================================================!

  pure function rows_reads(this, coordinate) result(reads)

    class(split_rows), intent(in) :: this
    integer          , intent(in) :: coordinate
    logical                       :: reads(size(this % laws))

    integer :: l

    reads = [(any(this % laws(l) % coordinates == coordinate), l = 1, size(this % laws))]

  end function rows_reads

  !===================================================================!
  ! Return the zeros the laws read among the singular values, and the
  ! units removed
  !===================================================================!

  pure integer function rows_num_null(this) result(total)

    class(split_rows), intent(in) :: this

    integer :: l

    total = sum([(this % spaces(l) % nullity(this % spaces(l) % bound), l = 1, size(this % spaces))])

  end function rows_num_null

  pure integer function rows_num_removed(this) result(total)

    class(split_rows), intent(in) :: this

    integer :: l

    total = sum([(count(.not. this % spaces(l) % present), l = 1, size(this % spaces))])

  end function rows_num_removed

end module operation_split_law
