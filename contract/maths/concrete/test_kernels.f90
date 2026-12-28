program test_kernels
  use iso_fortran_env, only : dp => real64
  use operation_polynomial, only : polynomial, quadrature
  use operation_sparse_matrix, only : sparse_matrix
  implicit none
  type(polynomial) :: basis
  type(sparse_matrix) :: matrix
  real(dp) :: points(5), weights(5), x(3), u(3), du(3), ddu(3), t0, t1
  real(dp), allocatable :: node(:), b(:), solution(:), exact(:)
  integer :: k, m, c, i, j, ij
  logical :: singular
  call quadrature(points, weights)
  print '(a,es9.1)', ' gauss x**8     ', abs(sum(weights * points**8) - 2.0_dp / 9)
  call quadrature(points, weights, lobatto = .true.)
  print '(a,es9.1)', ' lobatto x**6   ', abs(sum(weights * points**6) - 2.0_dp / 7)
  basis = polynomial(1.0_dp, 3.0_dp, 4, 5, .true.)
  node = basis % nodes()
  x = [1.6_dp, 1.75_dp, 1.9_dp]
  c = basis % cell(x(2)); k = basis % first_function(c)
  u = matmul(basis % table(c, x, 0), node(k:k + 5)**5)
  du = matmul(basis % table(c, x, 1), node(k:k + 5)**5)
  ddu = matmul(basis % table(c, x, 2), node(k:k + 5)**5)
  print '(a,3es9.1)', ' x**5, x**5'', x**5''''', maxval(abs(u - x**5)), maxval(abs(du - 5 * x**4)), maxval(abs(ddu - 20 * x**3))
  ! an indefinite matrix of a grid with a zero block
  do m = 40, 160, 40
     matrix = sparse_matrix()
     matrix % num_rows = m * m + m
     do j = 1, m
        do i = 1, m
           ij = (j - 1) * m + i
           call matrix % add([ij], [ij], reshape([4.0_dp], [1, 1]))
           if (i < m) call matrix % add([ij, ij + 1], [ij, ij + 1], reshape([0.0_dp, -1.0_dp, -1.0_dp, 0.0_dp], [2, 2]))
           if (j < m) call matrix % add([ij, ij + m], [ij, ij + m], reshape([0.0_dp, -1.0_dp, -1.0_dp, 0.0_dp], [2, 2]))
        end do
        call matrix % add([(j - 1) * m + 1, m * m + j], [(j - 1) * m + 1, m * m + j], reshape([0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp], [2, 2]))
     end do
     call matrix % complete()
     exact = [(sin(0.1_dp * k), k = 1, matrix % num_rows)]
     b = matrix % product(exact)
     call cpu_time(t0)
     call matrix % factor(singular)
     solution = matrix % solve(b)
     call cpu_time(t1)
     print '(a,i7,a,l2,a,es9.1,a,i9,a,f7.2,a)', ' rows', matrix % num_rows, ' singular', singular, ' error', &
          & maxval(abs(solution - exact)), ' factor entries', matrix % lower_first(matrix % num_rows + 1) + matrix % upper_first(matrix % num_rows + 1), ' time', t1 - t0, ' s'
  end do
end program test_kernels
