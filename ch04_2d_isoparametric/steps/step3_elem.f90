! step3_elem.f90  步驟 3：Jacobian 與元素勁度矩陣 (4-60)(4-80)
! 檢查：(a) 正方形 4 節點元素（節點 (0,0)(2,0)(2,2)(0,2)，圖 4-15）的 [k] 與解析值 (1/6)[4 -1 -2 -1; ...] 相同；
!       (b) sum w|J| = 面積；(c) 列和為零；(d) 特徵值：2x2 積分只有一個零（常數），1 點積分有兩個零
program step3_elem
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp) :: x(4), y(4), ke(4,4), ex(4,4), area, ev(4)
  integer :: ng, i
  x = [0, 2, 2, 0]; y = [0, 0, 2, 2]
  ex = reshape([4,-1,-2,-1, -1,4,-1,-2, -2,-1,4,-1, -1,-2,-1,4], [4,4]) / 6.0_dp
  do ng = 1, 2
    call elem4(x, y, ng, ke, area)
    print '(a,i2,a,f10.6)', ' ng =', ng, '   sum w|J| =', area
    do i = 1, 4
      print '(4f10.5)', ke(i,:)
    end do
    print '(a,es10.2,a,es10.2)', ' max |k - exact| =', maxval(abs(ke - ex)), '   max |row sum| =', maxval(abs(sum(ke,2)))
    call jacobi_eig(ke, ev)
    print '(a,4f10.5)', ' eigenvalues     =', ev
  end do
  x = [0.0_dp, 2.0_dp, 2.5_dp, 0.3_dp]; y = [0.0_dp, 0.2_dp, 1.8_dp, 1.5_dp]
  call elem4(x, y, 2, ke, area)
  print '(a,2f12.6)', ' distorted element: sum w|J|, area by shoelace =', area, &
        0.5_dp*abs(sum(x*cshift(y,1) - cshift(x,1)*y))
contains
  subroutine elem4(x, y, ng, ke, area)
    real(dp), intent(in) :: x(4), y(4)
    integer, intent(in) :: ng
    real(dp), intent(out) :: ke(4,4), area
    real(dp) :: gp(3), gw(3), psi(8), dxi(8), deta(8), jac(2,2), detj, dx(4), dy(4), w
    integer :: i1, i2
    call gauss_points(ng, gp, gw)
    ke = 0; area = 0
    do i1 = 1, ng
      do i2 = 1, ng
        call shape(4, gp(i1), gp(i2), psi, dxi, deta)
        jac(1,1) = sum(dxi(1:4)*x);  jac(1,2) = sum(dxi(1:4)*y)
        jac(2,1) = sum(deta(1:4)*x); jac(2,2) = sum(deta(1:4)*y)
        detj = jac(1,1)*jac(2,2) - jac(1,2)*jac(2,1)
        dx = ( jac(2,2)*dxi(1:4) - jac(1,2)*deta(1:4)) / detj
        dy = (-jac(2,1)*dxi(1:4) + jac(1,1)*deta(1:4)) / detj
        w = gw(i1)*gw(i2)*detj
        ke = ke + w*(spread(dx,2,4)*spread(dx,1,4) + spread(dy,2,4)*spread(dy,1,4))
        area = area + w
      end do
    end do
  end subroutine
  subroutine jacobi_eig(a0, ev)            ! 對稱矩陣的特徵值（Jacobi 旋轉法）
    real(dp), intent(in) :: a0(4,4)
    real(dp), intent(out) :: ev(4)
    real(dp) :: a(4,4), t, c, s, th
    integer :: p, q, it, k
    a = a0
    do it = 1, 100
      do p = 1, 3
        do q = p+1, 4
          if (abs(a(p,q)) < 1e-15_dp) cycle
          th = (a(q,q) - a(p,p))/(2*a(p,q))
          t = sign(1.0_dp, th)/(abs(th) + sqrt(th**2 + 1))
          c = 1/sqrt(t**2 + 1); s = t*c
          do k = 1, 4
            call rot(a(k,p), a(k,q), c, s)
          end do
          do k = 1, 4
            call rot(a(p,k), a(q,k), c, s)
          end do
        end do
      end do
    end do
    ev = [(a(k,k), k = 1, 4)]
    call sort(ev)
  end subroutine
  subroutine rot(u, v, c, s)
    real(dp), intent(inout) :: u, v
    real(dp), intent(in) :: c, s
    real(dp) :: t
    t = c*u - s*v; v = s*u + c*v; u = t
  end subroutine
  subroutine sort(v)
    real(dp), intent(inout) :: v(:)
    integer :: i, j
    real(dp) :: t
    do i = 1, size(v)-1
      do j = i+1, size(v)
        if (v(j) < v(i)) then; t = v(i); v(i) = v(j); v(j) = t; end if
      end do
    end do
  end subroutine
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
