!=====================================================================!
! THE TRANSPOSE LAW, of every form of the rows: the product of their
! tangent J with v, paired with w, is the product of J^T with w, paired
! with v,
!
!      w . (J v)  =  (J^T w) . v
!
! the left side by the partial action, the right by adjoint_action,
! which shares no triple with it. The rows are of the march
!
!      q' + c q^3 + nu q = 0,      q'_p = (q_p - q_(p-1)) / h
!
! at n instants, the first fixed:
!
!      primitive      one march
!      joined         two marches, the second begun from the end of the
!                     first, its rows weighted by two
!      partitioned    the rows of each, cut over the images of this run
!                     by their points, each image forming the rows it
!                     owns: the pairings are sums over the images. On
!                     one image the part is the whole
!      linearized     the rows linearized by their products, and by the
!                     products of their transpose
!      eliminated     the complement S = J_KK - J_KE J_EE^-1 J_EK of the
!                     tying rows, an action: of J and of J^T, against
!                     the complement assembled from the entries; with the
!                     rows read as tying, and as coupled
!
! Run on N images by a library built with COARRAY=lib (Makefile.in).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program transpose_law

  use util_precision             , only : dp
  use field_calculus             , only : field
  use field_stored               , only : stored_field, typed_field_domain
  use operation_action           , only : variation
  use operation_dense_direct     , only : dense_direct
  use operation_elimination      , only : elimination
  use operation_exchange         , only : exchange
  use operation_expression       , only : component, constant, design, unknown, operator(+), operator(*), operator(**)
  use operation_gmres            , only : gmres
  use operation_linearization    , only : linearization, jacobian_of
  use operation_residual_operator, only : residual_operator, joined_rows, part_map
  use operation_stencil          , only : stencil

  implicit none

  integer , parameter     :: n = 12
  real(dp), parameter     :: h = 0.1_dp, c = 0.5_dp, rounding = 1.0e-13_dp
  type(residual_operator) :: march, join
  type(part_map)          :: maps(2)
  integer                 :: i, num_failures

  num_failures = 0
  march = marched(n)

  ! the second march's first instant is the first march's last: its two
  ! fixed rows are the join's of the first march, and are not added
  allocate(maps(1) % joined, source=[(i, i = 1, 2 * n)])
  allocate(maps(2) % joined, source=[(i, i = 2 * n - 1, 4 * n - 2)])
  allocate(maps(1) % added(2 * n), maps(2) % added(2 * n), source=.true.)
  maps(2) % added(1:2) = .false.
  allocate(maps(1) % weight(2 * n), source=1.0_dp)
  allocate(maps(2) % weight(2 * n), source=2.0_dp)
  join = joined_rows([march, marched(n)], maps, 4 * n - 2)

  call paired('primitive', march)
  call paired('joined', join)
  call cut_over_images('partitioned', march)
  ! a join is cut where each image forms one of its parts at least
  if (num_images() <= size(maps)) call cut_over_images('joined, partitioned', join)
  if (num_images() == 1) then
     call complements('eliminated', coupled=.false.)
     call complements('eliminated, their own block inverted', coupled=.true.)
  end if

  if (num_failures > 0) error stop 'transpose_law: a product of a transpose is not the transpose of the product'
  if (this_image() == 1) print '(a, i0, a)', ' the transpose law is met on ', num_images(), ' images'

contains

  !===================================================================!
  ! Returns the rows of the march at n instants
  !===================================================================!

  function marched(n) result(rows)

    integer, intent(in)     :: n
    type(residual_operator) :: rows

    integer , allocatable :: at(:), from(:)
    real(dp), allocatable :: weights(:)
    integer               :: p

    at      = [(2 * p, 2 * p, 2 * p, p = 2, n)]
    from    = [(2 * p, 2 * p - 1, 2 * p - 3, p = 2, n)]
    weights = [(1.0_dp, -1.0_dp / h, 1.0_dp / h, p = 2, n)]
    rows = residual_operator(stencil(at, from, weights, spread(0.0_dp, 1, 2 * n), 'tying rows'), &
         & component(unknown(), 1) + constant(c) * component(unknown(), 0)**3 + design() * component(unknown(), 0), &
         & [(2 * (p - 1), p = 1, n)], 2 * n, 2, [0], [1, 2], [1.0_dp, -c - 0.3_dp])

  end function marched

  !===================================================================!
  ! Returns the vectors of the pairing, and the state and the design
  ! they are taken at: values of no pattern the rows have
  !===================================================================!

  pure function scattered(count, seed) result(values)

    integer , intent(in) :: count
    real(dp), intent(in) :: seed
    real(dp)             :: values(count)

    integer :: i

    values = [(sin(seed * real(i, dp) + seed * seed), i = 1, count)]

  end function scattered

  !===================================================================!
  ! Returns the count of the rows' design values
  !===================================================================!

  integer function num_designs(rows)

    type(residual_operator), intent(in) :: rows

    type(typed_field_domain) :: designs

    designs     = rows % design_fields()
    num_designs = designs % num_entries() * designs % num_components()

  end function num_designs

  !===================================================================!
  ! Returns J v at the inputs, by the partial action, and J^T w
  !===================================================================!

  function along(rows, inputs, v) result(y)

    type(residual_operator), intent(in) :: rows
    type(stored_field)     , intent(in) :: inputs(2)
    real(dp)               , intent(in) :: v(:)
    real(dp), allocatable               :: y(:)

    type(typed_field_domain)  :: states
    class(field), allocatable :: image

    states = rows % state_fields()
    call rows % partial_action(rows % unknown_graph(), rows % bind(inputs), &
         & [variation(rows % argument(1), states % direction(v))], image)
    call image % real_vector(y)

  end function along

  function against(rows, inputs, w) result(z)

    type(residual_operator), intent(in) :: rows
    type(stored_field)     , intent(in) :: inputs(2)
    real(dp)               , intent(in) :: w(:)
    real(dp), allocatable               :: z(:)

    type(typed_field_domain)  :: residuals
    class(field), allocatable :: image

    residuals = rows % residual_fields()
    call rows % adjoint_action(rows % unknown_graph(), rows % bind(inputs), rows % argument(1), residuals % costate(w), image)
    call image % real_vector(z)

  end function against

  !===================================================================!
  ! Compares the pairings on rows formed whole, and on the rows
  ! linearized by their products, J and J^T, each other's transpose
  !===================================================================!

  subroutine paired(what, rows)

    character(len=*)       , intent(in) :: what
    type(residual_operator), intent(in) :: rows

    type(residual_operator) :: lin, lin_t
    type(stored_field)      :: inputs(2)
    real(dp), allocatable   :: v(:), w(:), nu(:), rhs(:), y(:), z(:)
    integer                 :: m

    m      = rows % num_unknowns()
    nu     = 0.3_dp + 0.2_dp * scattered(num_designs(rows), 0.41_dp)
    inputs = rows % frozen_tuple(scattered(m, 0.77_dp), nu)
    v      = scattered(m, 1.31_dp)
    w      = scattered(m, 2.03_dp)
    rhs    = scattered(m, 0.19_dp)
    y      = along(rows, inputs, v)
    z      = against(rows, inputs, w)
    call compare(what, dot_product(w, y), dot_product(z, v), sum(abs(w * y)))

    lin    = rows % linearize(rows % unknown_graph(), rows % bind(inputs), rhs, .false., 1, by_products=.true.)
    lin_t  = rows % linearize(rows % unknown_graph(), rows % bind(inputs), rhs, .true. , 2, by_products=.true.)
    ! the rows linearized are on the domains of the rows, and are linear:
    ! the tuple they are taken at does not enter
    call compare(what // ', linearized by products: J v', norm2(along(lin, inputs, v) - y), 0.0_dp, norm2(y))
    call compare(what // ', linearized by products: J^T w', norm2(along(lin_t, inputs, w) - z), 0.0_dp, norm2(z))
    call compare(what // ', linearized by products: the transpose of J^T', norm2(against(lin_t, inputs, v) - y), 0.0_dp, &
         & norm2(y))

  end subroutine paired

  !===================================================================!
  ! Compares the pairings on the parts of the rows the images of this
  ! run form: J v on the part's owned rows, v with its halo; J^T w the
  ! part's sums with the halo's returned to their owners; each product
  ! against the whole's, and the pairings as sums over the images
  !===================================================================!

  subroutine cut_over_images(what, rows)

    character(len=*)       , intent(in) :: what
    type(residual_operator), intent(in) :: rows

    type(residual_operator)  :: own
    type(exchange)           :: part
    type(stored_field)       :: inputs(2), local(2)
    type(typed_field_domain) :: states
    real(dp), allocatable    :: v(:), w(:), x(:), nu(:), y(:), z(:), v_p(:), w_p(:), y_p(:), z_p(:)
    integer , allocatable    :: owners(:)
    integer                  :: m, owned, i

    m      = rows % num_unknowns()
    x      = scattered(m, 0.77_dp)
    nu     = 0.3_dp + 0.2_dp * scattered(num_designs(rows), 0.41_dp)
    inputs = rows % frozen_tuple(x, nu)
    v      = scattered(m, 1.31_dp)
    w      = scattered(m, 2.03_dp)
    y      = along(rows, inputs, v)
    z      = against(rows, inputs, w)

    ! the points divided in their order, or a join's owners
    if (rows % is_join()) then
       owners = rows % part_owners()
    else
       owners = [(((i - 1) / 2) * num_images() / (m / 2) + 1, i = 1, m)]
    end if
    part     = rows % cut(owners)
    own      = rows % part_of(part)
    states   = own % state_fields()
    local(1) = states % state(part % restriction(x))
    local(2) = own % part_design(part, inputs(2))
    v_p      = part % restriction(v)
    w_p      = part % restriction(w)
    y_p      = along(own, local, v_p)
    z_p      = against(own, local, w_p)
    owned    = part % num_owned(size(v_p))
    call compare(what // ': J v of the parts against the whole', norm2(part % assembled(y_p) - y), 0.0_dp, norm2(y))
    call compare(what // ': J^T w of the parts against the whole', norm2(part % assembled(z_p) - z), 0.0_dp, norm2(z))
    call compare(what // ': the pairings, summed over the images', part % total(sum(w_p(:owned) * y_p(:owned))), &
         & part % total(sum(z_p(:owned) * v_p(:owned))), part % total(sum(abs(w_p(:owned) * y_p(:owned)))))

  end subroutine cut_over_images

  !===================================================================!
  ! Compares the complement of the march's tying rows, applied by
  ! products of J, to the one assembled from the entries; its pairing
  ! to that of the complement of J^T; and the solutions of J x = b and
  ! J^T x = b by it to the direct ones
  !===================================================================!

  subroutine complements(what, coupled)

    character(len=*), intent(in) :: what
    logical         , intent(in) :: coupled

    type(linearization)   :: tangent
    type(elimination)     :: by_action(2), by_entries(2)
    type(dense_direct)    :: whole
    type(stencil)         :: jacobian
    type(stored_field)    :: inputs(2)
    integer , allocatable :: r(:), k(:)
    real(dp), allocatable :: a(:), v(:), w(:), b(:), x(:), x_direct(:), s(:), s_entries(:), pairing(:,:)
    real(dp)              :: achieved
    logical               :: defined, tying(2 * n)
    integer               :: form, i

    inputs = march % frozen_tuple(scattered(2 * n, 0.77_dp), 0.3_dp + 0.2_dp * scattered(n, 0.41_dp))
    tying  = [(mod(i, 2) == 0 .and. i > 2, i = 1, 2 * n)]
    v      = scattered(count(.not. tying), 1.31_dp)
    w      = scattered(count(.not. tying), 2.03_dp)
    b      = scattered(2 * n, 0.19_dp)
    call march % explicit_jacobian(march % unknown_graph(), march % bind(inputs), 1, r, k, a, defined)
    allocate(pairing(2, 2))
    do form = 1, 2
       jacobian = stencil(r, k, a, spread(0.0_dp, 1, 2 * n), 'explicit jacobian')
       tangent  = jacobian_of(march)
       call tangent % freeze(inputs)
       if (form == 2) then
          call jacobian % reverse()
          call tangent % reverse()
       end if
       by_action(form)  = elimination(gmres(tolerance=1.0e-14_dp))
       by_entries(form) = elimination(dense_direct())
       by_action(form)  % eliminated = tying
       by_entries(form) % eliminated = tying
       by_action(form)  % coupled    = coupled
       call by_action(form) % state(tangent, march % unknown_graph(), march % unknown_domain(), 2 * n, &
            & coupling=march % coupling(by_rules=.true.))
       call by_entries(form) % state(jacobian, jacobian % pattern, march % unknown_domain(), 2 * n, coupling=jacobian % pattern)

       if (form == 1) then
          call by_action(form)  % inner % matvec(v, s)
          call by_entries(form) % inner % matvec(v, s_entries)
          pairing(:, form) = [dot_product(w, s), sum(abs(w * s))]
       else
          call by_action(form)  % inner % matvec(w, s)
          call by_entries(form) % inner % matvec(w, s_entries)
          pairing(:, form) = [dot_product(v, s), sum(abs(v * s))]
       end if
       call compare(what // merge(': S v against the complement assembled  ', ': S^T w against the complement assembled', form == 1), &
            & norm2(s - s_entries), 0.0_dp, norm2(s_entries))

       x = spread(0.0_dp, 1, 2 * n)
       call by_action(form) % solve(b, x, achieved)
       call whole % state(jacobian, jacobian % pattern, march % unknown_domain(), 2 * n)
       x_direct = spread(0.0_dp, 1, 2 * n)
       call whole % solve(b, x_direct, achieved)
       call compare(what // merge(': the solution of J x = b  ', ': the solution of J^T x = b', form == 1), &
            & norm2(x - x_direct), 0.0_dp, 10.0_dp * norm2(x_direct))
    end do
    call compare(what, pairing(1, 1), pairing(1, 2), pairing(2, 1))

  end subroutine complements

  !===================================================================!
  ! Reports two numbers against the rounding of the terms they sum, on
  ! the first image
  !===================================================================!

  subroutine compare(what, left, right, terms)

    character(len=*), intent(in) :: what
    real(dp)        , intent(in) :: left, right, terms

    real(dp) :: difference

    difference = abs(left - right) / terms
    if (difference <= rounding) then
       if (this_image() == 1) print '(3a, es9.2)', ' PASS : ', trim(what), ', ', difference
    else
       print '(3a, es9.2, a, i0)', ' FAIL : ', trim(what), ', ', difference, ', image ', this_image()
       num_failures = num_failures + 1
    end if

  end subroutine compare

end program transpose_law
