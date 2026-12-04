! step1_hermite.f90  步驟 1：Hermite 三次形狀函數 (5-21)，節點變數 {w1, -w1', w2, -w2'}
! 檢查：(a) 端點的值與微分 (5-26)；(b) phi1 + phi3 = 1（剛體平移）；
!       (c) 代入 {x1, -1, x2, -1} 得到 w = x（剛體轉動）；(d) 積分 = (5-33) 式的 h/12 {6, -h, 6, h}
program step1_hermite
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp) :: h, xe, p(4), d(4), x, err, s, gp(2), q(4)
  integer :: k
  h = 0.4_dp; xe = 0.3_dp
  call herm(0.0_dp, p, d)
  print '(a,4f8.3,a,4f8.3)', ' at x1: phi =', p, '   dphi/dx =', d
  call herm(h, p, d)
  print '(a,4f8.3,a,4f8.3)', ' at x2: phi =', p, '   dphi/dx =', d
  err = 0
  do k = 0, 10
    x = k*h/10
    call herm(x, p, d)
    err = max(err, abs(p(1) + p(3) - 1), abs(sum(p*[xe, -1.0_dp, xe + h, -1.0_dp]) - (xe + x)))
  end do
  print '(a,es10.2)', ' (b)(c) max error =', err
  gp = [-1, 1]/sqrt(3.0_dp); q = 0           ! 兩點高斯積分（三次式為精確）
  do k = 1, 2
    s = h/2*(1 + gp(k)); call herm(s, p, d); q = q + h/2*p
  end do
  print '(a,4f10.6)', ' int phi dx      =', q
  print '(a,4f10.6)', ' h/12 {6,-h,6,h} =', h/12*[6.0_dp, -h, 6.0_dp, h]
contains
  subroutine herm(s, p, d)                  ! s = x - xe
    real(dp), intent(in) :: s
    real(dp), intent(out) :: p(4), d(4)
    real(dp) :: r
    r = s/h
    p = [1 - 3*r**2 + 2*r**3, -s*(1 - r)**2, 3*r**2 - 2*r**3, -s*(r**2 - r)]
    d = [(-6*r + 6*r**2)/h, -(1 - r)**2 + 2*r*(1 - r), (6*r - 6*r**2)/h, -(3*r**2 - 2*r)]
  end subroutine
end program
