! step1_shape.f90  步驟 1：四邊形 4、8 節點的形狀函數 (4-55)(4-57)(4-58)
! 檢查：(a) psi_i(節點 j) = delta_ij；(b) 任一點 sum psi_i = 1、sum dpsi_i = 0；
!       (c) sum psi_i xi_i = xi（等參數元素可表示線性函數）
program step1_shape
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), parameter :: xs(8) = [-1, 1, 1, -1, 0, 1, 0, -1], ys(8) = [-1, -1, 1, 1, -1, 0, 1, 0]
  real(dp) :: psi(8), dxi(8), deta(8), err1, err2, err3, xi, eta
  integer :: npe, i, j, k
  do npe = 4, 8, 4
    err1 = 0
    do j = 1, npe
      call shape(npe, xs(j), ys(j), psi, dxi, deta)
      do i = 1, npe
        err1 = max(err1, abs(psi(i) - merge(1.0_dp, 0.0_dp, i == j)))
      end do
    end do
    err2 = 0; err3 = 0
    do k = 1, 20
      xi = cos(1.7_dp*k); eta = sin(2.3_dp*k)
      call shape(npe, xi, eta, psi, dxi, deta)
      err2 = max(err2, abs(sum(psi(1:npe)) - 1), abs(sum(dxi(1:npe))), abs(sum(deta(1:npe))))
      err3 = max(err3, abs(sum(psi(1:npe)*xs(1:npe)) - xi), abs(sum(dxi(1:npe)*xs(1:npe)) - 1))
    end do
    print '(a,i2,a,3es11.2)', ' npe =', npe, '  max errors (a)(b)(c):', err1, err2, err3
  end do
contains
  subroutine shape(npe, xi, eta, psi, dxi, deta)   ! 形狀函數與其對 xi、eta 的微分
    integer, intent(in) :: npe
    real(dp), intent(in) :: xi, eta
    real(dp), intent(out) :: psi(8), dxi(8), deta(8)
    real(dp), parameter :: xs(8) = [-1, 1, 1, -1, 0, 1, 0, -1]   ! 節點的 xi
    real(dp), parameter :: ys(8) = [-1, -1, 1, 1, -1, 0, 1, 0]   ! 節點的 eta
    integer :: i
    psi = 0; dxi = 0; deta = 0
    if (npe == 4) then                      ! (4-55)
      do i = 1, 4
        psi(i)  = (1 + xs(i)*xi)*(1 + ys(i)*eta)/4
        dxi(i)  = xs(i)*(1 + ys(i)*eta)/4
        deta(i) = ys(i)*(1 + xs(i)*xi)/4
      end do
    else                                    ! 8 節點：角點 (4-57)、中間點 (4-58)
      do i = 1, 4
        psi(i)  = (1 + xs(i)*xi)*(1 + ys(i)*eta)*(xs(i)*xi + ys(i)*eta - 1)/4
        dxi(i)  = xs(i)*(1 + ys(i)*eta)*(2*xs(i)*xi + ys(i)*eta)/4
        deta(i) = ys(i)*(1 + xs(i)*xi)*(xs(i)*xi + 2*ys(i)*eta)/4
      end do
      do i = 5, 7, 2                        ! 節點 5、7：xi = 0
        psi(i)  = (1 - xi**2)*(1 + ys(i)*eta)/2
        dxi(i)  = -xi*(1 + ys(i)*eta)
        deta(i) = ys(i)*(1 - xi**2)/2
      end do
      do i = 6, 8, 2                        ! 節點 6、8：eta = 0
        psi(i)  = (1 + xs(i)*xi)*(1 - eta**2)/2
        dxi(i)  = xs(i)*(1 - eta**2)/2
        deta(i) = -eta*(1 + xs(i)*xi)
      end do
    end if
  end subroutine

end program
