! step2_blocktri.f90 -- Chapter 8, step 2: block tridiagonal solver (block Thomas method) with LU and partial pivoting
!   A_i x_{i-1} + B_i x_i + C_i x_{i+1} = r_i,  i = 0..N-1,  blocks m x m  (m = 2L)
! test: random blocks; the first L rows of every diagonal block have the structure of the vertical momentum
!       equations (1/2, 1/2 for w and -1, +1 for q, no diagonal dominance); the solution is compared with a known x.
! compile: gfortran -O2 step2_blocktri.f90 -o step2      run: step2
module nhf
  implicit none
  integer, parameter :: dp = kind(1d0)
contains
  subroutine gauss_lu(n, a, ip)            ! LU with partial pivoting, in place
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n,n)
    integer, intent(out) :: ip(n)
    integer :: i, j, k, m
    real(dp) :: t
    do k = 1, n
      m = k
      do i = k+1, n
        if (abs(a(i,k)) > abs(a(m,k))) m = i
      end do
      ip(k) = m
      if (m /= k) then
        do j = 1, n
          t = a(k,j); a(k,j) = a(m,j); a(m,j) = t
        end do
      end if
      do i = k+1, n
        a(i,k) = a(i,k)/a(k,k)
        do j = k+1, n
          a(i,j) = a(i,j) - a(i,k)*a(k,j)
        end do
      end do
    end do
  end subroutine gauss_lu
  subroutine lu_solve(n, a, ip, b)         ! solve with factors from gauss_lu
    integer, intent(in) :: n, ip(n)
    real(dp), intent(in) :: a(n,n)
    real(dp), intent(inout) :: b(n)
    integer :: i, j
    real(dp) :: t
    do i = 1, n
      if (ip(i) /= i) then
        t = b(i); b(i) = b(ip(i)); b(ip(i)) = t
      end if
    end do
    do i = 2, n
      do j = 1, i-1
        b(i) = b(i) - a(i,j)*b(j)
      end do
    end do
    do i = n, 1, -1
      do j = i+1, n
        b(i) = b(i) - a(i,j)*b(j)
      end do
      b(i) = b(i)/a(i,i)
    end do
  end subroutine lu_solve
  subroutine block_tridiag(nb, m, Al, Ad, Au, r)   ! Al x_{i-1} + Ad x_i + Au x_{i+1} = r_i
    integer, intent(in) :: nb, m
    real(dp), intent(inout) :: Al(m,m,0:nb-1), Ad(m,m,0:nb-1), Au(m,m,0:nb-1), r(m,0:nb-1)
    integer :: ip(m,0:nb-1), i, j
    real(dp) :: y(m)
    do i = 0, nb-1
      if (i > 0) then
        ! Ad_i <- Ad_i - Al_i * (D_{i-1}^{-1} Au_{i-1}),  r_i <- r_i - Al_i * D_{i-1}^{-1} r_{i-1}
        do j = 1, m
          y = Au(:,j,i-1); call lu_solve(m, Ad(:,:,i-1), ip(:,i-1), y)
          Au(:,j,i-1) = y                               ! store D^{-1} Au for back substitution
          Ad(:,j,i) = Ad(:,j,i) - matmul(Al(:,:,i), y)
        end do
        y = r(:,i-1); call lu_solve(m, Ad(:,:,i-1), ip(:,i-1), y)
        r(:,i) = r(:,i) - matmul(Al(:,:,i), y)
      end if
      call gauss_lu(m, Ad(:,:,i), ip(:,i))
    end do
    call lu_solve(m, Ad(:,:,nb-1), ip(:,nb-1), r(:,nb-1))
    do i = nb-2, 0, -1
      y = r(:,i); call lu_solve(m, Ad(:,:,i), ip(:,i), y)
      r(:,i) = y - matmul(Au(:,:,i), r(:,i+1))
    end do
  end subroutine block_tridiag
end module nhf

program step2
  use nhf
  implicit none
  integer, parameter :: nb = 200
  integer :: m, L, i, k, iL
  real(dp), allocatable :: Al(:,:,:), Ad(:,:,:), Au(:,:,:), r(:,:), xs(:,:)
  real(dp) :: err
  call random_seed(put=(/(12345, i=1,64)/))
  do iL = 1, 4
    L = iL; m = 2*L
    allocate(Al(m,m,0:nb-1), Ad(m,m,0:nb-1), Au(m,m,0:nb-1), r(m,0:nb-1), xs(m,0:nb-1))
    call random_number(Al); call random_number(Au); call random_number(Ad); call random_number(xs)
    Al = 0.1d0*(Al-0.5d0); Au = 0.1d0*(Au-0.5d0); Ad = Ad - 0.5d0
    do i = 0, nb-1                                  ! vertical momentum rows: (w_{k-1} + w_k)/2 - (q_k - q_{k-1})
      do k = 1, L
        Ad(k,:,i) = 0d0; Ad(k,k,i) = 0.5d0; if (k < L) Ad(k,k+1,i) = 0.5d0
        Ad(k,L+k,i) = -1d0; if (k > 1) Ad(k,L+k-1,i) = 1d0
        Al(k,:,i) = 0d0; Au(k,:,i) = 0d0
      end do
    end do
    Al(:,:,0) = 0d0; Au(:,:,nb-1) = 0d0
    do i = 0, nb-1                                  ! right-hand side from the known solution xs
      r(:,i) = matmul(Ad(:,:,i), xs(:,i))
      if (i > 0) r(:,i) = r(:,i) + matmul(Al(:,:,i), xs(:,i-1))
      if (i < nb-1) r(:,i) = r(:,i) + matmul(Au(:,:,i), xs(:,i+1))
    end do
    call block_tridiag(nb, m, Al, Ad, Au, r)
    err = maxval(abs(r - xs))
    print '(a,i2,a,i3,a,i4,a,es10.2)', ' L =', L, '  block', m, '  blocks', nb, '   max |x - x_exact| =', err
    deallocate(Al, Ad, Au, r, xs)
  end do
end program step2
