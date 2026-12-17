!=====================================================================!
! FAMILIES OF CANDIDATE FUNCTIONS OF THE STATE
!
! A family is a generator: it hands out candidate functions of the
! state (q, p), p the rate of q, each formed on the state fields it is
! given. Every candidate is therefore an expression of the library, and
! every derivative that the law, the adjoint and the hessian read of it
! is the library's own. A family knows neither the part it serves, a
! Lagrangian or a dissipation function, nor the oscillator whose part
! that is, the physics or the network.
!
! The tables are the library's forms (field_forms), which already
! state the families of functions of position: polynomial_form, the
! monomials by total degree, and harmonic_form, one wave of a
! wavenumber. A form evaluates its table on numbers; a family forms the
! same entries on fields, and that is all it adds:
!
!      polynomial_family   q^a p^b, the entries of polynomial_form of
!                          two coordinates; its level the degree a + b.
!                          Of even powers, q^(2i) p^(2j), the same
!                          entries formed on q^2 and p^2: even in q and
!                          in p, its level the degree 2(i + j) in the
!                          state, so that its levels are 2, 4, 6, ...
!      harmonic_family     sin(j k_q q), cos(j k_q q), sin(j k_p p),
!                          cos(j k_p p), the waves of harmonic_form of
!                          the wavenumbers j k; its level the frequency j
!
! The constant, level zero, is no candidate: neither a stationarity nor
! a derivative in the rate reads a constant.
!
! THE FRONTIER. A family hands out its members one at a time. Its
! frontier is the lowest level with a member not yet handed out, so
! that no member of a level is handed out before every member of the
! level below it, as in the admissible index sets of adaptive
! polynomial chaos. A member keeps its number as the table grows,
! since each table is ordered by level. Among the members of the
! frontier, those nearest the member that earned them are handed out
! first: the nearest in powers, |a - a'| + |b - b'|, or in direction and
! frequency. How many members a family hands out, of which level, and
! for which of its members, is decided by the enrichment
! (basis_enrichment), never by the family.
!
! A piecewise family, a partition of the state space with local shapes
! on its cells (the knot vectors of operation_spline, refined by
! insertion and by elevation), extends the same type. It is not yet
! stated. One local family is:
!
!      patch_family        exp(-(q - c)^2 / (2 w^2)) s(p / v), a catch
!                          at the centre c that drags only at speed,
!                          s(x) = cosh(x) - 1 - x^2/2; a member is
!                          handed out at the centre the support of a
!                          density gives (adjoint_enrichment), never by
!                          level
!=====================================================================!

module state_families

  use util_precision , only : dp
  use field_forms    , only : polynomial_form, harmonic_form
  use operation_field, only : continuous_field, operator(*), operator(**), operator(+), operator(-), operator(/), &
       &                     sin, cos, exp

  implicit none

  private
  public :: state_family, pooled_family, polynomial_family, harmonic_family, patch_family

  !-------------------------------------------------------------------!
  ! Type that models a family: a generator of candidate functions of
  ! the state, numbered 1, 2, ... in the order of its table
  !-------------------------------------------------------------------!

  type, abstract :: state_family
     ! whether each member of the table is handed out
     logical, allocatable :: offered(:)
   contains
     ! how many members the table has, handed out or not
     procedure(family_count)    , deferred :: num_members
     ! the member k, formed on the displacement q and the rate p
     procedure(family_member)   , deferred :: member
     ! the name of the member k, readable, as in q2p2 for q^2 p^2
     procedure(family_name)     , deferred :: member_name
     ! the level of the member k: its degree, or its frequency
     procedure(family_level)    , deferred :: level
     ! how many members a level has
     procedure(family_size)     , deferred :: level_size
     ! how far apart two members are, in powers or in waves
     procedure(family_distance) , deferred :: distance
     ! the table, to the level given
     procedure(family_extension), deferred :: extend
     ! the lowest level with a member not handed out
     procedure :: frontier => family_frontier
     ! hands out members of a level, those nearest a member first
     procedure :: grow     => family_grow
  end type state_family

  abstract interface

     pure integer function family_count(this)
       import :: state_family
       class(state_family), intent(in) :: this
     end function family_count

     function family_member(this, k, q, p) result(phi)
       import :: state_family, continuous_field
       class(state_family)   , intent(in) :: this
       integer               , intent(in) :: k
       type(continuous_field), intent(in) :: q, p
       type(continuous_field)             :: phi
     end function family_member

     pure function family_name(this, k) result(name)
       import :: state_family
       class(state_family), intent(in) :: this
       integer            , intent(in) :: k
       character(len=:), allocatable   :: name
     end function family_name

     pure integer function family_level(this, k)
       import :: state_family
       class(state_family), intent(in) :: this
       integer            , intent(in) :: k
     end function family_level

     pure integer function family_size(this, level)
       import :: state_family
       class(state_family), intent(in) :: this
       integer            , intent(in) :: level
     end function family_size

     pure integer function family_distance(this, k, m)
       import :: state_family
       class(state_family), intent(in) :: this
       integer            , intent(in) :: k, m
     end function family_distance

     subroutine family_extension(this, level)
       import :: state_family
       class(state_family), intent(inout) :: this
       integer            , intent(in)    :: level
     end subroutine family_extension

  end interface

  !-------------------------------------------------------------------!
  ! Type that models one family of the pool, of any kind: the pool of
  ! candidates is the union of its families
  !-------------------------------------------------------------------!

  type :: pooled_family
     class(state_family), allocatable :: family
  end type pooled_family

  !-------------------------------------------------------------------!
  ! Type that models the monomials q^a p^b, a + b from one up: the
  ! table of polynomial_form of two coordinates, its constant left out,
  ! so that member k is the entry k + 1. Of even powers, the entry
  ! (i, j) is q^(2i) p^(2j): every power, level and distance is the
  ! table's times the stride two
  !-------------------------------------------------------------------!

  type, extends(state_family) :: polynomial_family
     type(polynomial_form) :: form
     ! the powers of the state are the table's times the stride, one,
     ! or two for the monomials of even powers
     integer               :: stride = 1
   contains
     procedure :: num_members => polynomial_num_members
     procedure :: member      => polynomial_member
     procedure :: member_name => polynomial_member_name
     procedure :: level       => polynomial_level
     procedure :: level_size  => polynomial_level_size
     procedure :: distance    => polynomial_distance
     procedure :: extend      => polynomial_extend
     ! the member of the powers given, (a, b) for q^a p^b
     procedure :: member_of   => polynomial_member_of
     ! the powers (a, b) of the member k, q^a p^b
     procedure :: powers      => polynomial_powers
  end type polynomial_family

  interface polynomial_family
     module procedure create_polynomial_family
  end interface polynomial_family

  !-------------------------------------------------------------------!
  ! Type that models the waves of the state: for each frequency j, the
  ! harmonic forms of the wavenumbers j (k_q, 0) and j (0, k_p), each
  ! giving its sine and its cosine, its constant left out
  !-------------------------------------------------------------------!

  type, extends(state_family) :: harmonic_family
     ! the wavenumbers of frequency one, along q and along p
     real(dp)                         :: base(2) = 1.0_dp
     ! the waves, two to a frequency: along q, then along p
     type(harmonic_form), allocatable :: wave(:)
   contains
     procedure :: num_members => harmonic_num_members
     procedure :: member      => harmonic_member
     procedure :: member_name => harmonic_member_name
     procedure :: level       => harmonic_level
     procedure :: level_size  => harmonic_level_size
     procedure :: distance    => harmonic_distance
     procedure :: extend      => harmonic_extend
  end type harmonic_family

  interface harmonic_family
     module procedure create_harmonic_family
  end interface harmonic_family

  !-------------------------------------------------------------------!
  ! Type that models the patches of the state: each member a catch at
  ! its own centre c_k in the displacement, a bump of the width w about
  ! it times a function of the rate flat at rest and growing at the
  ! speed v,
  !
  !      phi_k(q, p) = exp(-(q - c_k)^2 / (2 w_k^2)) s(p / v),
  !      s(x)        = cosh(x) - 1 - x^2/2,
  !
  ! s even and convex, zero at rest with its first three derivatives,
  ! so that each member is convex in p and zero and least at rest. A
  ! patch is handed out at a centre, never by level: the family has no
  ! level to grow, and its frontier is level zero, which has no member.
  ! Each patch has its own width, its support in q, which may be grown
  ! or shrunk after it is handed out.
  !-------------------------------------------------------------------!

  type, extends(state_family) :: patch_family
     ! the width a patch is handed out with where none is given, and the
     ! speed of the function of p
     real(dp)              :: width = 1.0_dp, speed = 1.0_dp
     ! the centre and the width of each member
     real(dp), allocatable :: centre(:), widths(:)
   contains
     procedure :: num_members => patch_num_members
     procedure :: member      => patch_member
     procedure :: member_name => patch_member_name
     procedure :: level       => patch_level
     procedure :: level_size  => patch_level_size
     procedure :: distance    => patch_distance
     procedure :: extend      => patch_extend
     procedure :: frontier    => patch_frontier
     ! hands out a patch at the centre given, of the width given or the
     ! family's; member is its number
     procedure :: hand_out    => patch_hand_out
     ! sets the width of a patch, its support grown or shrunk
     procedure :: resize      => patch_resize
  end type patch_family

  interface patch_family
     module procedure create_patch_family
  end interface patch_family

contains

  !===================================================================!
  ! Returns the frontier: the lowest level with a member not handed
  ! out, or the level above the table where every member is
  !===================================================================!

  pure integer function family_frontier(this) result(level)

    class(state_family), intent(in) :: this

    integer :: k

    ! above the table, the lowest level that has members
    level = this % level(this % num_members()) + 1
    do while (this % level_size(level) == 0)
       level = level + 1
    end do
    do k = 1, this % num_members()
       if (.not. this % offered(k)) level = min(level, this % level(k))
    end do

  end function family_frontier

  !===================================================================!
  ! Hands out up to the count given of the members of the level given
  ! not yet handed out, each time the nearest the member given; added
  ! is how many were handed out, fewer where the level runs out
  !===================================================================!

  subroutine family_grow(this, near, by, level, added)

    class(state_family), intent(inout) :: this
    integer            , intent(in)    :: near, by, level
    integer            , intent(out)   :: added

    integer :: k, nearest

    added = 0
    call this % extend(level)
    do while (added < by)
       nearest = 0
       do k = 1, this % num_members()
          if (this % offered(k) .or. this % level(k) /= level) cycle
          if (nearest == 0) then
             nearest = k
          else if (this % distance(k, near) < this % distance(nearest, near)) then
             nearest = k
          end if
       end do
       if (nearest == 0) exit
       this % offered(nearest) = .true.
       added = added + 1
    end do

  end subroutine family_grow

  !===================================================================!
  ! Creates the monomials of two coordinates up to the degree given,
  ! every one handed out; with even, those of even powers alone, up to
  ! the even degree at most the one given. Invalid input: a degree
  ! below one, or below two for even powers.
  !===================================================================!

  function create_polynomial_family(degree, even) result(this)

    integer, intent(in)           :: degree
    logical, intent(in), optional :: even
    type(polynomial_family)       :: this

    if (present(even)) then
       if (even) this % stride = 2
    end if
    if (degree < this % stride) then
       if (this % stride == 1) error stop 'state_families: the monomials start at degree one'
       error stop 'state_families: the monomials of even powers start at degree two'
    end if
    this % form = polynomial_form(degree=degree / this % stride, dimension=2)
    allocate(this % offered(this % num_members()), source=.true.)

  end function create_polynomial_family

  pure integer function polynomial_num_members(this) result(n)

    class(polynomial_family), intent(in) :: this

    n = this % form % num_members() - 1

  end function polynomial_num_members

  !===================================================================!
  ! Returns q^a p^b on the fields given, (a, b) the powers of the entry
  ! k + 1 of the form's table
  !===================================================================!

  function polynomial_member(this, k, q, p) result(phi)

    class(polynomial_family), intent(in) :: this
    integer                 , intent(in) :: k
    type(continuous_field)  , intent(in) :: q, p
    type(continuous_field)               :: phi

    integer, allocatable :: power(:,:)

    power = this % stride * this % form % powers()
    associate (a => power(1, k + 1), b => power(2, k + 1))
      if (a > 0 .and. b > 0) then
         phi = raised(q, a) * raised(p, b)
      else if (a > 0) then
         phi = raised(q, a)
      else
         phi = raised(p, b)
      end if
    end associate

  contains

    function raised(f, n) result(g)
      type(continuous_field), intent(in) :: f
      integer               , intent(in) :: n
      type(continuous_field)             :: g
      if (n == 1) then
         g = f
      else
         g = f**n
      end if
    end function raised

  end function polynomial_member

  pure function polynomial_member_name(this, k) result(name)

    class(polynomial_family), intent(in) :: this
    integer                 , intent(in) :: k
    character(len=:), allocatable        :: name

    integer, allocatable :: power(:,:)

    power = this % stride * this % form % powers()
    name  = power_name('q', power(1, k + 1)) // power_name('p', power(2, k + 1))

  contains

    pure function power_name(symbol, n) result(s)
      character(len=*), intent(in)  :: symbol
      integer         , intent(in)  :: n
      character(len=:), allocatable :: s
      character(len=12)             :: digits
      if (n == 0) then
         s = ''
      else if (n == 1) then
         s = symbol
      else
         write(digits, '(i0)') n
         s = symbol // trim(digits)
      end if
    end function power_name

  end function polynomial_member_name

  pure integer function polynomial_level(this, k) result(level)

    class(polynomial_family), intent(in) :: this
    integer                 , intent(in) :: k

    integer, allocatable :: power(:,:)

    power = this % form % powers()
    level = this % stride * sum(power(:, k + 1))

  end function polynomial_level

  !===================================================================!
  ! Returns how many monomials of two coordinates have the degree given,
  ! none of an odd degree where the powers are even
  !===================================================================!

  pure integer function polynomial_level_size(this, level) result(n)

    class(polynomial_family), intent(in) :: this
    integer                 , intent(in) :: level

    if (mod(level, this % stride) /= 0) then
       n = 0
    else
       n = level / this % stride + 1
    end if

  end function polynomial_level_size

  !===================================================================!
  ! Returns how far apart two monomials are in their powers,
  ! |a - a'| + |b - b'|
  !===================================================================!

  pure integer function polynomial_distance(this, k, m) result(d)

    class(polynomial_family), intent(in) :: this
    integer                 , intent(in) :: k, m

    integer, allocatable :: power(:,:)

    power = this % stride * this % form % powers()
    d = sum(abs(power(:, k + 1) - power(:, m + 1)))

  end function polynomial_distance

  !===================================================================!
  ! Extends the table to the degree given: the table of that degree,
  ! whose first entries are the table of this one, its new members not
  ! yet handed out
  !===================================================================!

  subroutine polynomial_extend(this, level)

    class(polynomial_family), intent(inout) :: this
    integer                 , intent(in)    :: level

    integer :: before, k

    if (this % level(this % num_members()) >= level) return
    before      = this % num_members()
    this % form = polynomial_form(degree=level / this % stride, dimension=2)
    this % offered = [this % offered, (.false., k = before + 1, this % num_members())]

  end subroutine polynomial_extend

  !===================================================================!
  ! Returns the member of the powers given, (a, b) for q^a p^b, or zero
  ! where the table has no such entry
  !===================================================================!

  pure integer function polynomial_member_of(this, powers) result(k)

    class(polynomial_family), intent(in) :: this
    integer                 , intent(in) :: powers(2)

    integer, allocatable :: power(:,:)
    integer              :: j

    power = this % stride * this % form % powers()
    k = 0
    do j = 2, size(power, 2)
       if (all(power(:, j) == powers)) then
          k = j - 1
          return
       end if
    end do

  end function polynomial_member_of

  !===================================================================!
  ! Returns the powers (a, b) of the member k, q^a p^b
  !===================================================================!

  pure function polynomial_powers(this, k) result(powers)

    class(polynomial_family), intent(in) :: this
    integer                 , intent(in) :: k
    integer                              :: powers(2)

    integer, allocatable :: power(:,:)

    power  = this % stride * this % form % powers()
    powers = power(:, k + 1)

  end function polynomial_powers

  !===================================================================!
  ! Creates the waves of the state up to the frequency given, of the
  ! wavenumbers of frequency one given along q and along p, every one
  ! handed out
  !===================================================================!

  function create_harmonic_family(base, frequency) result(this)

    real(dp), intent(in)  :: base(2)
    integer , intent(in)  :: frequency
    type(harmonic_family) :: this

    if (frequency < 1) error stop 'state_families: the waves start at frequency one'
    this % base = base
    allocate(this % wave(0), this % offered(0))
    call this % extend(frequency)
    this % offered = .true.

  end function create_harmonic_family

  pure integer function harmonic_num_members(this) result(n)

    class(harmonic_family), intent(in) :: this

    n = 2 * size(this % wave)

  end function harmonic_num_members

  !===================================================================!
  ! Returns the sine or the cosine of the wave of member k, the sine
  ! first, of k . (q, p)
  !===================================================================!

  function harmonic_member(this, k, q, p) result(phi)

    class(harmonic_family), intent(in) :: this
    integer               , intent(in) :: k
    type(continuous_field), intent(in) :: q, p
    type(continuous_field)             :: phi

    type(continuous_field) :: phase

    associate (number => this % wave((k + 1) / 2) % wavenumber)
      if (number(1) /= 0.0_dp) then
         phase = number(1) * q
      else
         phase = number(2) * p
      end if
    end associate
    if (mod(k, 2) == 1) then
       phi = sin(phase)
    else
       phi = cos(phase)
    end if

  end function harmonic_member

  pure function harmonic_member_name(this, k) result(name)

    class(harmonic_family), intent(in) :: this
    integer               , intent(in) :: k
    character(len=:), allocatable      :: name

    character(len=12) :: digits

    write(digits, '(i0)') this % level(k)
    name = merge('sin', 'cos', mod(k, 2) == 1) // trim(digits) // merge('q', 'p', mod((k + 1) / 2, 2) == 1)

  end function harmonic_member_name

  pure integer function harmonic_level(this, k) result(level)

    class(harmonic_family), intent(in) :: this
    integer               , intent(in) :: k

    level = ((k + 1) / 2 + 1) / 2

  end function harmonic_level

  !===================================================================!
  ! Returns how many waves a frequency has: a sine and a cosine along q
  ! and along p
  !===================================================================!

  pure integer function harmonic_level_size(this, level) result(n)

    class(harmonic_family), intent(in) :: this
    integer               , intent(in) :: level

    n = 4

  end function harmonic_level_size

  !===================================================================!
  ! Returns how far apart two waves are: their frequencies apart, and
  ! one more where one is along q and the other along p
  !===================================================================!

  pure integer function harmonic_distance(this, k, m) result(d)

    class(harmonic_family), intent(in) :: this
    integer               , intent(in) :: k, m

    d = abs(this % level(k) - this % level(m))
    if (mod((k + 1) / 2, 2) /= mod((m + 1) / 2, 2)) d = d + 1

  end function harmonic_distance

  !===================================================================!
  ! Extends the waves to the frequency given, the new ones not yet
  ! handed out
  !===================================================================!

  subroutine harmonic_extend(this, level)

    class(harmonic_family), intent(inout) :: this
    integer               , intent(in)    :: level

    real(dp) :: j

    do while (size(this % wave) / 2 < level)
       j = real(size(this % wave) / 2 + 1, dp)
       this % wave    = [this % wave, harmonic_form([j * this % base(1), 0.0_dp]), &
            &                         harmonic_form([0.0_dp, j * this % base(2)])]
       this % offered = [this % offered, .false., .false., .false., .false.]
    end do

  end subroutine harmonic_extend

  !===================================================================!
  ! Creates the patches of the width and the speed given, none handed
  ! out. Invalid input: a width or a speed not positive.
  !===================================================================!

  function create_patch_family(width, speed) result(this)

    real(dp), intent(in) :: width, speed
    type(patch_family)   :: this

    if (width <= 0.0_dp .or. speed <= 0.0_dp) error stop 'state_families: a patch has a positive width and speed'
    this % width = width
    this % speed = speed
    allocate(this % centre(0), this % widths(0), this % offered(0))

  end function create_patch_family

  pure integer function patch_num_members(this) result(n)

    class(patch_family), intent(in) :: this

    n = size(this % centre)

  end function patch_num_members

  !===================================================================!
  ! Returns the patch k on the fields given: the bump about its centre
  ! times s(p / v), the cosh of s formed of two exponentials
  !===================================================================!

  function patch_member(this, k, q, p) result(phi)

    class(patch_family)   , intent(in) :: this
    integer               , intent(in) :: k
    type(continuous_field), intent(in) :: q, p
    type(continuous_field)             :: phi

    type(continuous_field) :: offset, x, bump, rate

    offset = q - this % centre(k)
    x      = p / this % speed
    bump   = exp((-0.5_dp / this % widths(k)**2) * (offset * offset))
    rate   = (exp(x) + exp((-1.0_dp) * x)) / 2.0_dp - 1.0_dp - (x * x) / 2.0_dp
    phi    = bump * rate

  end function patch_member

  pure function patch_member_name(this, k) result(name)

    class(patch_family), intent(in) :: this
    integer            , intent(in) :: k
    character(len=:), allocatable   :: name

    character(len=12) :: digits

    write(digits, '(i0)') k
    name = 'patch' // trim(digits)

  end function patch_member_name

  !===================================================================!
  ! Returns level zero for every patch, and no member for any level:
  ! a patch is handed out at a centre, never by level
  !===================================================================!

  pure integer function patch_level(this, k) result(level)

    class(patch_family), intent(in) :: this
    integer            , intent(in) :: k

    level = 0

  end function patch_level

  pure integer function patch_level_size(this, level) result(n)

    class(patch_family), intent(in) :: this
    integer            , intent(in) :: level

    n = 0

  end function patch_level_size

  pure integer function patch_distance(this, k, m) result(d)

    class(patch_family), intent(in) :: this
    integer            , intent(in) :: k, m

    d = 0

  end function patch_distance

  subroutine patch_extend(this, level)

    class(patch_family), intent(inout) :: this
    integer            , intent(in)    :: level

  end subroutine patch_extend

  pure integer function patch_frontier(this) result(level)

    class(patch_family), intent(in) :: this

    level = 0

  end function patch_frontier

  !===================================================================!
  ! Hands out a patch at the centre given, the last member, of the width
  ! given or else the family's; member is its number. Invalid input: a
  ! width not positive.
  !===================================================================!

  subroutine patch_hand_out(this, at, member, width)

    class(patch_family), intent(inout)        :: this
    real(dp)           , intent(in)           :: at
    integer            , intent(out)          :: member
    real(dp)           , intent(in), optional :: width

    real(dp) :: given

    given = this % width
    if (present(width)) given = width
    if (given <= 0.0_dp) error stop 'state_families: a patch has a positive width'
    this % centre  = [this % centre, at]
    this % widths  = [this % widths, given]
    this % offered = [this % offered, .true.]
    member         = size(this % centre)

  end subroutine patch_hand_out

  !===================================================================!
  ! Sets the width of the patch k, its support grown or shrunk. Invalid
  ! input: a patch not handed out, or a width not positive.
  !===================================================================!

  subroutine patch_resize(this, k, to)

    class(patch_family), intent(inout) :: this
    integer            , intent(in)    :: k
    real(dp)           , intent(in)    :: to

    if (k < 1 .or. k > size(this % widths)) error stop 'state_families: no patch of that number to resize'
    if (to <= 0.0_dp) error stop 'state_families: a patch has a positive width'
    this % widths(k) = to

  end subroutine patch_resize

end module state_families
