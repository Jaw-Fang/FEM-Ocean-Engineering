! fem2dq.f90  第四章  -d/dx(k du/dx) - d/dy(k du/dy) + b u = f   四邊形元素（4 或 8 節點）
! 等參數元素：形狀函數 (4-55)(4-57)(4-58)，Jacobian (4-44)～(4-49)，高斯積分 (4-76)(4-77)
! 輸入檔（關鍵字分段）：
!   NODES n           之後 n 行：節點號碼 x y
!   ELEMENTS n npe    之後 n 行：元素號碼與 npe 個節點
!                     （npe = 4 或 8，逆時針，先角點後中間點）
!   COEF              之後 1 行：k b f（預設 1 0 0）
!   GAUSS             之後 1 行：每個方向的積分點數 ng（1～3，預設 4 節點 2、8 節點 3）
!   ESSENTIAL n       之後 n 行：節點 給定值
! 執行：fem2dq 輸入檔 [輸出名]    輸出 <名>_nodes.txt
program fem2dq
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer :: nn = 0, ne = 0, npe = 4, nbc = 0, ng = 0
  real(dp), allocatable :: xy(:,:), K(:,:), F(:), u(:), vbc(:)
  integer, allocatable :: conn(:,:), ibc(:)
  real(dp), allocatable :: ke(:,:), fe(:)
  real(dp) :: ck = 1, cb = 0, cf = 0, area
  integer :: e, i, m, io
  character(len=200) :: fin, fout, key

  call get_command_argument(1, fin)
  fout = 'fem2dq'
  if (command_argument_count() >= 2) call get_command_argument(2, fout)
  open(10, file=fin, status='old')
  do
    read(10, *, iostat=io) key
    if (io /= 0) exit
    select case (trim(key))
    case ('NODES')
      backspace(10); read(10, *) key, nn; allocate(xy(2,nn))
      do m = 1, nn; read(10, *) i, xy(:,i); end do
    case ('ELEMENTS')
      backspace(10); read(10, *) key, ne, npe; allocate(conn(npe,ne))
      do m = 1, ne; read(10, *) e, conn(:,e); end do
    case ('COEF')
      read(10, *) ck, cb, cf
    case ('GAUSS')
      read(10, *) ng
    case ('ESSENTIAL')
      backspace(10); read(10, *) key, nbc; allocate(ibc(nbc), vbc(nbc))
      do m = 1, nbc; read(10, *) ibc(m), vbc(m); end do
    end select
  end do
  close(10)
  if (ng == 0) ng = merge(2, 3, npe == 4)
  print '(a,i6,a,i6,a,i2,a,i2)', ' nodes', nn, '  elements', ne, '  npe', npe, '  Gauss', ng

  allocate(K(nn,nn), F(nn), u(nn), ke(npe,npe), fe(npe))
  K = 0; F = 0; area = 0
  do e = 1, ne
    call elem(e, ke, fe)
    K(conn(:,e),conn(:,e)) = K(conn(:,e),conn(:,e)) + ke
    F(conn(:,e)) = F(conn(:,e)) + fe
  end do
  print '(a,f14.8)', ' total area (sum of w|J|) =', area

  do m = 1, nbc
    F = F - K(:,ibc(m))*vbc(m)
    K(ibc(m),:) = 0; K(:,ibc(m)) = 0; K(ibc(m),ibc(m)) = 1
  end do
  do m = 1, nbc
    F(ibc(m)) = vbc(m)
  end do
  call gauss_solve(nn, K, F, u)

  open(11, file=trim(fout)//'_nodes.txt')
  write(11, '(a)') '#  node        x             y             u'
  do i = 1, nn
    write(11, '(i7,2es15.7,es22.14)') i, xy(:,i), u(i)
  end do
  close(11)
  print '(a,2es16.8)', ' u min, max =', minval(u), maxval(u)

contains

  subroutine elem(e, ke, fe)              ! (4-60)(4-61) 以 ng x ng 點高斯積分 (4-80)
    integer, intent(in) :: e
    real(dp), intent(out) :: ke(:,:), fe(:)
    real(dp) :: gp(3), gw(3), psi(8), dxi(8), deta(8), dx(8), dy(8), jac(2,2), detj, w
    integer :: i1, i2, n
    n = npe
    call gauss_points(ng, gp, gw)
    ke = 0; fe = 0
    do i1 = 1, ng
      do i2 = 1, ng
        call shape(npe, gp(i1), gp(i2), psi, dxi, deta)
        jac(1,1) = sum(dxi(1:n)*xy(1,conn(:,e)));  jac(1,2) = sum(dxi(1:n)*xy(2,conn(:,e)))
        jac(2,1) = sum(deta(1:n)*xy(1,conn(:,e))); jac(2,2) = sum(deta(1:n)*xy(2,conn(:,e)))
        detj = jac(1,1)*jac(2,2) - jac(1,2)*jac(2,1)
        if (detj <= 0) then
          print '(a,i6,a,es12.4)', ' element', e, ' det J =', detj; stop
        end if
        dx(1:n) = ( jac(2,2)*dxi(1:n) - jac(1,2)*deta(1:n)) / detj   ! (4-68)
        dy(1:n) = (-jac(2,1)*dxi(1:n) + jac(1,1)*deta(1:n)) / detj   ! (4-71)
        w = gw(i1)*gw(i2)*detj
        ke = ke + w*(ck*(spread(dx(1:n),2,n)*spread(dx(1:n),1,n) &
                       + spread(dy(1:n),2,n)*spread(dy(1:n),1,n)) &
                   + cb*spread(psi(1:n),2,n)*spread(psi(1:n),1,n))
        fe = fe + w*cf*psi(1:n)
        area = area + w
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

  subroutine gauss_solve(m, A, b, xs)       ! 高斯消去法（同第二章）
    integer, intent(in) :: m
    real(dp), intent(in) :: A(m,m), b(m)
    real(dp), intent(out) :: xs(m)
    real(dp), allocatable :: a2(:,:), b2(:)
    real(dp) :: r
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
end program
