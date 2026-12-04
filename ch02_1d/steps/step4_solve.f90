! step4_solve.f90  步驟 4：邊界條件 (2-102)(2-103) 與求解
! 檢查：(a) u(0)=0、u(1)=1 時解析解為 u = x，線性元素應得到到捨入誤差的解
!       (b) u(0)=u(1)=0：節點誤差隨元素數的變化（應為 O(h^2)）
program step4_solve
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer :: n, k
  real(dp) :: err, errold
  print '(a,es10.2)', ' u(1)=1, n=4 : max |u - x| =', solve(4, 1.0_dp)
  print '(a)', '     n   max nodal error   ratio'
  errold = 0
  do k = 2, 7
    n = 2**k
    err = solve(n, 0.0_dp)
    if (errold > 0) then
      print '(i6,es16.4,f9.2)', n, err, errold/err
    else
      print '(i6,es16.4)', n, err
    end if
    errold = err
  end do
contains
  real(dp) function solve(n, u1) result(err)
    integer, intent(in) :: n
    real(dp), intent(in) :: u1
    integer :: nn, i, j, e, node(2)
    real(dp), allocatable :: x(:), K(:,:), F(:), u(:)
    real(dp) :: ke(2,2), fe(2), h, ue
    nn = n + 1
    allocate(x(nn), K(nn,nn), F(nn), u(nn))
    h = 1.0_dp / n
    do i = 1, nn
      x(i) = (i-1)*h
    end do
    K = 0; F = 0
    do e = 1, n
      node = [e, e+1]
      call elem(x(node(1)), x(node(2)), ke, fe)
      do i = 1, 2
        F(node(i)) = F(node(i)) + fe(i)
        do j = 1, 2
          K(node(i),node(j)) = K(node(i),node(j)) + ke(i,j)
        end do
      end do
    end do
    call essential(K, F, 1, 0.0_dp)
    call essential(K, F, nn, u1)
    call gauss(nn, K, F, u)
    err = 0
    do i = 1, nn
      ue = x(i) - sinh(x(i))/sinh(1.0_dp) + u1*sinh(x(i))/sinh(1.0_dp)
      err = max(err, abs(u(i) - ue))
    end do
  end function

  subroutine essential(K, F, ib, val)
    real(dp), intent(inout) :: K(:,:), F(:)
    integer, intent(in) :: ib
    real(dp), intent(in) :: val
    F = F - K(:,ib)*val
    K(ib,:) = 0; K(:,ib) = 0
    K(ib,ib) = 1; F(ib) = val
  end subroutine

  subroutine gauss(m, A, b, xs)
    integer, intent(in) :: m
    real(dp), intent(in) :: A(m,m), b(m)
    real(dp), intent(out) :: xs(m)
    real(dp) :: a2(m,m), b2(m), r
    integer :: i, k
    a2 = A; b2 = b
    do k = 1, m-1
      do i = k+1, m
        if (a2(i,k) == 0) cycle
        r = a2(i,k)/a2(k,k)
        a2(i,k:m) = a2(i,k:m) - r*a2(k,k:m)
        b2(i) = b2(i) - r*b2(k)
      end do
    end do
    do i = m, 1, -1
      xs(i) = (b2(i) - sum(a2(i,i+1:m)*xs(i+1:m))) / a2(i,i)
    end do
  end subroutine

  subroutine elem(x1, x2, ke, fe)
    real(dp), intent(in) :: x1, x2
    real(dp), intent(out) :: ke(2,2), fe(2)
    real(dp) :: h
    h = x2 - x1
    ke(1,:) = [ 1/h + h/3, -1/h + h/6]
    ke(2,:) = [-1/h + h/6,  1/h + h/3]
    fe = h/6 * [2*x1 + x2, x1 + 2*x2]
  end subroutine
end program
