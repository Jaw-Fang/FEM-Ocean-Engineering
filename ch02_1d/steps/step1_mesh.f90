! step1_mesh.f90  步驟 1：節點座標與元素的節點號碼
! 檢查：元素長度的總和 = 計算領域長度 1
program step1_mesh
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, parameter :: n = 4, nn = n + 1
  integer :: i, e, conn(n,2)
  real(dp) :: x(nn), h, total
  h = 1.0_dp / n
  do i = 1, nn
    x(i) = (i-1)*h
  end do
  do e = 1, n
    conn(e,:) = [e, e+1]
  end do
  print '(a)', ' element  node1  node2     x1        x2'
  total = 0
  do e = 1, n
    print '(i6,2i7,2f10.4)', e, conn(e,:), x(conn(e,1)), x(conn(e,2))
    total = total + x(conn(e,2)) - x(conn(e,1))
  end do
  print '(a,f12.8)', ' sum of element lengths =', total
end program
