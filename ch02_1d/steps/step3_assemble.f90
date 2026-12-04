! step3_assemble.f90  步驟 3：元素矩陣累加成整個問題的 [K]、{F}（尚未加邊界條件）
! 檢查：(a) [K] 對稱、三對角
!       (b) 所有元素和 = 1（微分項的列和為零，u 項的和 = 領域長度）
!       (c) 代入 u = x（滿足 -u''+u = x）：[K]{x} - {F} = {-1, 0, ..., 0, 1}，
!           只剩兩端的通量項 -u'(0)、u'(1)，即 (2-13) 式等號右邊
program step3_assemble
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, parameter :: n = 4, nn = n + 1
  integer :: i, j, e, conn(n,2), node(2)
  real(dp) :: x(nn), K(nn,nn), F(nn), ke(2,2), fe(2), h
  h = 1.0_dp / n
  do i = 1, nn
    x(i) = (i-1)*h
  end do
  do e = 1, n
    conn(e,:) = [e, e+1]
  end do
  K = 0; F = 0
  do e = 1, n
    node = conn(e,:)
    call elem(x(node(1)), x(node(2)), ke, fe)
    do i = 1, 2
      F(node(i)) = F(node(i)) + fe(i)
      do j = 1, 2
        K(node(i),node(j)) = K(node(i),node(j)) + ke(i,j)
      end do
    end do
  end do
  print '(a)', ' [K]:'
  do i = 1, nn
    print '(5f10.4)', K(i,:)
  end do
  print '(a,5f10.6)', ' {F}      :', F
  print '(a,es10.2)', ' max |K - K^T|  =', maxval(abs(K - transpose(K)))
  print '(a,f12.8)',  ' sum of K(i,j)  =', sum(K)
  print '(a,f12.8)',  ' sum of F(i)    =', sum(F)
  print '(a,5f10.6)', ' [K]{x} - {F}   :', matmul(K, x) - F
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
