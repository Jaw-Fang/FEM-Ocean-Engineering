! step2_elem.f90  步驟 2：樑元素勁度矩陣 (5-29)(5-32)
! 由 EI int phi_i'' phi_j'' dx 以兩點高斯積分計算，與 (5-32) 式比較
! 檢查：(a) 與 (5-32) 式相同；(b) 剛體平移 {1,0,1,0} 與轉動 {0,-1,h,-1} 的 [k]{u} = 0
program step2_elem
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp) :: h, EI, ke(4,4), kx(4,4), gp(2), dd(4), s, r
  integer :: k, i
  h = 0.4_dp; EI = 2.0_dp
  gp = [-1, 1]/sqrt(3.0_dp); ke = 0
  do k = 1, 2
    s = h/2*(1 + gp(k)); r = s/h
    dd = [(-6 + 12*r)/h**2, -(-4 + 6*r)/h, (6 - 12*r)/h**2, -(-2 + 6*r)/h]   ! phi''
    ke = ke + h/2*EI*spread(dd,2,4)*spread(dd,1,4)
  end do
  kx(1,:) = [ 6.0_dp, -3*h, -6.0_dp, -3*h]
  kx(2,:) = [-3*h, 2*h*h, 3*h, h*h]
  kx(3,:) = [-6.0_dp, 3*h, 6.0_dp, 3*h]
  kx(4,:) = [-3*h, h*h, 3*h, 2*h*h]
  kx = 2*EI/h**3*kx
  do i = 1, 4
    print '(4f12.4)', ke(i,:)
  end do
  print '(a,es10.2)', ' max |k - (5-32)| =', maxval(abs(ke - kx))
  print '(a,4es10.2)', ' [k]{1,0,1,0}    =', matmul(ke, [1.0_dp, 0.0_dp, 1.0_dp, 0.0_dp])
  print '(a,4es10.2)', ' [k]{0,-1,h,-1}  =', matmul(ke, [0.0_dp, -1.0_dp, h, -1.0_dp])
end program
