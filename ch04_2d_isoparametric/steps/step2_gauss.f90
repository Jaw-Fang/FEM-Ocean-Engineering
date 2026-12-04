! step2_gauss.f90  步驟 2：高斯積分 (4-76)
! 檢查：ng 點高斯積分對 xi^p 在 p <= 2 ng - 1 時為精確
program step2_gauss
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp) :: gp(3), gw(3), exact, q
  integer :: ng, p
  print '(a)', '  p     exact       ng=1        ng=2        ng=3'
  do p = 0, 6
    exact = merge(2.0_dp/(p+1), 0.0_dp, mod(p,2) == 0)
    write(*, '(i3,f12.6)', advance='no') p, exact
    do ng = 1, 3
      call gauss_points(ng, gp, gw)
      q = sum(gw(1:ng)*gp(1:ng)**p)
      write(*, '(f12.6)', advance='no') q
    end do
    print *
  end do
contains
  subroutine gauss_points(ng, gp, gw)      ! 一維高斯積分點與加權因子（圖 4-14）
    integer, intent(in) :: ng
    real(dp), intent(out) :: gp(3), gw(3)
    gp = 0; gw = 0
    select case (ng)
    case (1); gp(1) = 0; gw(1) = 2
    case (2); gp(1:2) = [-1, 1]/sqrt(3.0_dp); gw(1:2) = 1
    case (3); gp = [-sqrt(0.6_dp), 0.0_dp, sqrt(0.6_dp)]; gw = [5, 8, 5]/9.0_dp
    end select
  end subroutine

end program
