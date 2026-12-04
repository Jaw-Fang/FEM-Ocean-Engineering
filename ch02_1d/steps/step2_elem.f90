! step2_elem.f90  步驟 2：元素勁度矩陣 (2-29) 與外力向量 (2-32)
! 檢查：(a) [k]{1,1} = {h/2, h/2}（u 為常數時微分項為零，只剩 u 項）
!       (b) f1 + f2 = h (x1+x2)/2 = 元素上 x 的積分
program step2_elem
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp) :: x1, x2, h, ke(2,2), fe(2)
  x1 = 0.25_dp; x2 = 0.5_dp
  call elem(x1, x2, ke, fe)
  h = x2 - x1
  print '(a,2f12.6)', ' [k] row 1          :', ke(1,:)
  print '(a,2f12.6)', ' [k] row 2          :', ke(2,:)
  print '(a,2f12.6)', ' {f}                :', fe
  print '(a,2f12.6)', ' [k]{1,1}           :', matmul(ke, [1.0_dp, 1.0_dp])
  print '(a,2f12.6)', ' h/2                :', h/2, h/2
  print '(a,2f12.6)', ' f1+f2, h(x1+x2)/2  :', sum(fe), h*(x1+x2)/2
contains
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
