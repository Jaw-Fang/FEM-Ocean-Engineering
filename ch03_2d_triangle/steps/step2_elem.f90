! step2_elem.f90  步驟 2：一個元素的勁度矩陣 (3-16)
! 檢查：(a) [k] 對稱；(b) [k]{1,1,1} = 0（u 為常數沒有通量）；
!       (c) [k]{x1,x2,x3} = {b1,b2,b3}/2（u = x 時 du/dx = 1）
! 以例 3.1 的元素 1（節點 1、4、5）為例
program step2_elem
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp) :: x(3), y(3), b(3), c(3), area, ke(3,3)
  integer :: i, j
  x = [0.0_dp, 0.0_dp, 1.5_dp]; y = [2.0_dp, 1.0_dp, 1.0_dp]
  b = [y(2)-y(3), y(3)-y(1), y(1)-y(2)]
  c = [x(3)-x(2), x(1)-x(3), x(2)-x(1)]
  area = (b(1)*c(2) - b(2)*c(1)) / 2
  do i = 1, 3
    do j = 1, 3
      ke(i,j) = (b(i)*b(j) + c(i)*c(j)) / (4*area)
    end do
  end do
  print '(a,f8.4)', ' area =', area
  do i = 1, 3
    print '(a,i1,a,3f10.5)', ' [k] row ', i, ':', ke(i,:)
  end do
  print '(a,es10.2)', ' max |k - k^T|  =', maxval(abs(ke - transpose(ke)))
  print '(a,3es11.2)', ' [k]{1,1,1}     =', matmul(ke, [1.0_dp, 1.0_dp, 1.0_dp])
  print '(a,3f10.5)', ' [k]{x}         =', matmul(ke, x)
  print '(a,3f10.5)', ' {b}/2          =', b/2
end program
