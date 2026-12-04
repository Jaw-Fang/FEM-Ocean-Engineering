! fem2d.f90  第三章  -d/dx(a11 du/dx) - d/dy(a22 du/dy) = f   三角形線性元素
! 輸入檔以關鍵字分段（順序不限，MATERIAL 以後各段可省略）：
!   NODES n        之後 n 行：節點號碼 x y
!   ELEMENTS n     之後 n 行：元素號碼 節點1 節點2 節點3（逆時針）
!   MATERIAL       之後 1 行：a11 a22（預設 1 1）
!   ESSENTIAL n    之後 n 行：節點 給定值                       必要邊界條件
!   FLUX n         之後 n 行：節點1 節點2 q（q = a du/dn，n 向外）自然邊界條件
!   POINT n        之後 n 行：x y Q                            點源 Q delta(x-xp)
!   LINE n         之後 n 行：x1 y1 x2 y2 q                     線源（每單位長度 q）
! 執行：fem2d 輸入檔 [輸出檔名]   輸出 <名>_nodes.txt、<名>_elems.txt
program fem2d
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer :: nn = 0, ne = 0, nbc = 0, nfx = 0, npt = 0, nln = 0
  real(dp), allocatable :: xy(:,:), K(:,:), F(:), u(:), K0(:,:), F0(:)
  integer, allocatable :: conn(:,:), ibc(:), ifx(:,:)
  real(dp), allocatable :: vbc(:), qfx(:), pt(:,:), ln(:,:)
  real(dp) :: a11 = 1, a22 = 1, ke(3,3), b(3), c(3), area, len, r, vx, vy, s
  integer :: e, i, j, m, node(3), io, nseg
  character(len=200) :: fin, fout, key

  call get_command_argument(1, fin)
  fout = 'fem2d'
  if (command_argument_count() >= 2) call get_command_argument(2, fout)

  ! ---------- (1)(2)(3) 讀入節點、元素與條件 ----------
  open(10, file=fin, status='old')
  do
    read(10, *, iostat=io) key
    if (io /= 0) exit
    select case (trim(key))
    case ('NODES')
      backspace(10); read(10, *) key, nn; allocate(xy(2,nn))
      do m = 1, nn; read(10, *) i, xy(:,i); end do
    case ('ELEMENTS')
      backspace(10); read(10, *) key, ne; allocate(conn(3,ne))
      do m = 1, ne; read(10, *) e, conn(:,e); end do
    case ('MATERIAL')
      read(10, *) a11, a22
    case ('ESSENTIAL')
      backspace(10); read(10, *) key, nbc; allocate(ibc(nbc), vbc(nbc))
      do m = 1, nbc; read(10, *) ibc(m), vbc(m); end do
    case ('FLUX')
      backspace(10); read(10, *) key, nfx; allocate(ifx(2,nfx), qfx(nfx))
      do m = 1, nfx; read(10, *) ifx(:,m), qfx(m); end do
    case ('POINT')
      backspace(10); read(10, *) key, npt; allocate(pt(3,npt))
      do m = 1, npt; read(10, *) pt(:,m); end do
    case ('LINE')
      backspace(10); read(10, *) key, nln; allocate(ln(5,nln))
      do m = 1, nln; read(10, *) ln(:,m); end do
    end select
  end do
  close(10)
  if (.not. allocated(ibc)) allocate(ibc(0), vbc(0))
  if (.not. allocated(ifx)) allocate(ifx(2,0), qfx(0))
  if (.not. allocated(pt))  allocate(pt(3,0))
  if (.not. allocated(ln))  allocate(ln(5,0))
  print '(a,i6,a,i6)', ' nodes', nn, '   elements', ne

  ! ---------- (4) 元素矩陣 (3-16) 累加到整個問題的矩陣 ----------
  allocate(K(nn,nn), F(nn), u(nn))
  K = 0; F = 0
  do e = 1, ne
    node = conn(:,e)
    call geom(node, b, c, area)
    if (area <= 0) then
      print '(a,i6,a,es12.4)', ' element', e, ' has area', area; stop
    end if
    do i = 1, 3
      do j = 1, 3
        ke(i,j) = (a11*b(i)*b(j) + a22*c(i)*c(j)) / (4*area)
      end do
    end do
    K(node,node) = K(node,node) + ke
  end do

  ! ---------- (5) 外力：自然邊界、點源、線源 ----------
  do m = 1, nfx                          ! 邊上 q 為常數：兩端各 q L / 2
    len = hypot(xy(1,ifx(2,m)) - xy(1,ifx(1,m)), xy(2,ifx(2,m)) - xy(2,ifx(1,m)))
    F(ifx(:,m)) = F(ifx(:,m)) + qfx(m)*len/2
  end do
  do m = 1, npt
    call point_load(pt(1,m), pt(2,m), pt(3,m))
  end do
  do m = 1, nln                          ! 線源：分段，每段兩點高斯積分
    len = hypot(ln(3,m) - ln(1,m), ln(4,m) - ln(2,m))
    nseg = 400
    do i = 1, nseg
      do j = -1, 1, 2
        s = (i - 0.5_dp + j*0.5_dp/sqrt(3.0_dp)) / nseg
        call point_load(ln(1,m) + s*(ln(3,m)-ln(1,m)), ln(2,m) + s*(ln(4,m)-ln(2,m)), &
                        ln(5,m)*len/nseg/2)
      end do
    end do
  end do
  print '(a,es14.6)', ' total source (sum of F)  =', sum(F)

  ! ---------- (6) 必要邊界條件，(7) 求解 ----------
  allocate(K0(nn,nn), F0(nn)); K0 = K; F0 = F
  do m = 1, nbc
    F = F - K(:,ibc(m))*vbc(m)
    K(ibc(m),:) = 0; K(:,ibc(m)) = 0
    K(ibc(m),ibc(m)) = 1
  end do
  do m = 1, nbc
    F(ibc(m)) = vbc(m)
  end do
  call gauss(nn, K, F, u)

  ! ---------- (8) 結果：節點值、元素流速 v = -a grad u、邊界的通量 ----------
  open(11, file=trim(fout)//'_nodes.txt')
  write(11, '(a)') '#  node        x            y            u          outflow'
  r = 0
  do i = 1, nn
    s = 0
    if (any(ibc == i)) then
      s = F0(i) - sum(K0(i,:)*u)          ! 由該節點流出計算領域的量（v·n 的積分）
      r = r + s
    end if
    write(11, '(i7,4es14.6)') i, xy(:,i), u(i), s
  end do
  close(11)
  print '(a,es14.6)', ' outflow through essential boundaries =', r
  open(12, file=trim(fout)//'_elems.txt')
  write(12, '(a)') '#  elem      xc           yc           vx           vy'
  do e = 1, ne
    node = conn(:,e)
    call geom(node, b, c, area)
    vx = -a11*sum(b*u(node))/(2*area)
    vy = -a22*sum(c*u(node))/(2*area)
    write(12, '(i7,4es14.6)') e, sum(xy(1,node))/3, sum(xy(2,node))/3, vx, vy
  end do
  close(12)
  print '(a,2es14.6)', ' u min, max =', minval(u), maxval(u)

contains

  subroutine geom(nd, b, c, area)        ! (3-9)(3-10)：b_i、c_i 與面積
    integer, intent(in) :: nd(3)
    real(dp), intent(out) :: b(3), c(3), area
    real(dp) :: x(3), y(3)
    x = xy(1,nd); y = xy(2,nd)
    b = [y(2)-y(3), y(3)-y(1), y(1)-y(2)]
    c = [x(3)-x(2), x(1)-x(3), x(2)-x(1)]
    area = (b(1)*c(2) - b(2)*c(1)) / 2
  end subroutine

  subroutine point_load(xp, yp, q)       ! 點源依所在元素的形狀函數分配到三個節點
    real(dp), intent(in) :: xp, yp, q
    integer :: e, nd(3)
    real(dp) :: b(3), c(3), area, psi(3), x(3), y(3)
    do e = 1, ne
      nd = conn(:,e); call geom(nd, b, c, area)
      x = xy(1,nd); y = xy(2,nd)
      psi(1) = (x(2)*y(3) - x(3)*y(2) + b(1)*xp + c(1)*yp) / (2*area)
      psi(2) = (x(3)*y(1) - x(1)*y(3) + b(2)*xp + c(2)*yp) / (2*area)
      psi(3) = 1 - psi(1) - psi(2)
      if (minval(psi) >= -1e-12_dp) then
        F(nd) = F(nd) + q*psi
        return
      end if
    end do
    print '(a,2f12.3)', ' point outside the mesh:', xp, yp
  end subroutine

  subroutine gauss(m, A, b, xs)          ! 高斯消去法（同第二章）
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
