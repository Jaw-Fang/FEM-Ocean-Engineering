! fem1d.f90  第二章  -u'' + u = x, 0<x<1, u(0)=u(1)=0   (2-1)(2-2)
! 線性元素；練習 2-1（fhat=0）、練習 2-2（x=xd 加 Delta 函數 fhat）
! 執行：fem1d n [fhat] [xd] [u1]   例：fem1d 4 ； fem1d 20 0.08 0.5
!       u1 為 x=1 的給定值（預設 0）；u1=1 時解析解為 u=x，用來檢查邊界條件的處理
program fem1d
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer :: n, nn, e, i, j, nd, node(2)
  real(dp), allocatable :: x(:), K(:,:), F(:), u(:)
  real(dp) :: h, ke(2,2), fe(2), fhat, xd, u1, ue, err, F1, Fn
  real(dp), allocatable :: K1(:), Kn(:)
  integer, allocatable :: conn(:,:)

  ! (1) 元素與節點個數
  n    = nint(rarg(1, 4.0_dp))
  fhat = rarg(2, 0.0_dp)
  xd   = rarg(3, 0.5_dp)
  u1   = rarg(4, 0.0_dp)
  nn = n + 1
  allocate(x(nn), conn(n,2), K(nn,nn), F(nn), u(nn))

  ! (2) 節點座標   (3) 元素的節點號碼
  h = 1.0_dp / n
  do i = 1, nn
    x(i) = (i-1)*h
  end do
  do e = 1, n
    conn(e,:) = [e, e+1]
  end do

  ! (4) 元素矩陣 (2-29)(2-32) 並累加到整個問題的矩陣
  K = 0; F = 0
  do e = 1, n
    node = conn(e,:)
    h = x(node(2)) - x(node(1))
    ke(1,:) = [ 1/h + h/3, -1/h + h/6]
    ke(2,:) = [-1/h + h/6,  1/h + h/3]
    fe = h/6 * [2*x(node(1)) + x(node(2)), x(node(1)) + 2*x(node(2))]
    do i = 1, 2
      F(node(i)) = F(node(i)) + fe(i)
      do j = 1, 2
        K(node(i),node(j)) = K(node(i),node(j)) + ke(i,j)
      end do
    end do
  end do

  ! (5) Delta 函數：加到最接近 xd 的節點
  if (fhat /= 0) then
    nd = nint(xd/h) + 1
    F(nd) = F(nd) + fhat
  end if

  ! 保留第 1、nn 列與外力，求解後由 (2-105)(2-106) 式計算兩端的通量
  allocate(K1(nn), Kn(nn)); K1 = K(1,:); Kn = K(nn,:); F1 = F(1); Fn = F(nn)

  ! (6) 邊界條件 u(1)=0、u(nn)=u1：(2-102)(2-103) 的作法，矩陣大小不變
  call essential(1, 0.0_dp)
  call essential(nn, u1)

  ! (7) 求解
  call gauss(nn, K, F, u)

  ! (8) 結果與解析解 (2-3)
  err = 0
  print '(a)', '    i       x            u(FEM)         u(exact)        error'
  do i = 1, nn
    ue = exact(x(i))
    err = max(err, abs(u(i)-ue))
    print '(i5,f10.4,3es16.6)', i, x(i), u(i), ue, u(i)-ue
  end do
  print '(a,i4,a,es10.3)', ' n =', n, '   max nodal error =', err
  ! 第二次變數：兩端的通量 u'
  print '(a,2f10.5)', " u'(0), u'(1)  element slope :", (u(2)-u(1))/h, (u(nn)-u(nn-1))/h
  print '(a,2f10.5)', " u'(0), u'(1)  (2-105)(2-106):", F1 - sum(K1*u), sum(Kn*u) - Fn
  print '(a,2f10.5)', " u'(0), u'(1)  exact         :", dexact(0.0_dp), dexact(1.0_dp)

contains

  real(dp) function rarg(k, def)     ! 第 k 個命令列參數，沒有時用 def
    integer, intent(in) :: k
    real(dp), intent(in) :: def
    character(len=32) :: s
    rarg = def
    if (command_argument_count() >= k) then
      call get_command_argument(k, s); read(s, *) rarg
    end if
  end function

  subroutine essential(ib, val)      ! 第 ib 個節點給定 u = val
    integer, intent(in) :: ib
    real(dp), intent(in) :: val
    F = F - K(:,ib)*val              ! 已知值移到等號右邊
    K(ib,:) = 0; K(:,ib) = 0
    K(ib,ib) = 1; F(ib) = val
  end subroutine

  subroutine gauss(m, A, b, xs)      ! 高斯消去法（不改變 A、b）
    integer, intent(in) :: m
    real(dp), intent(in) :: A(m,m), b(m)
    real(dp), intent(out) :: xs(m)
    real(dp) :: a2(m,m), b2(m), r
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

  real(dp) function exact(s)
    real(dp), intent(in) :: s
    real(dp) :: lo, hi
    exact = s - sinh(s)/sinh(1.0_dp) + u1*sinh(s)/sinh(1.0_dp)
    if (fhat /= 0) then
      lo = min(s, xd); hi = max(s, xd)
      exact = exact + fhat*sinh(lo)*sinh(1-hi)/sinh(1.0_dp)
    end if
  end function

  real(dp) function dexact(s)
    real(dp), intent(in) :: s
    dexact = 1 - cosh(s)/sinh(1.0_dp) + u1*cosh(s)/sinh(1.0_dp)
    if (fhat /= 0) then
      if (s < xd) then
        dexact = dexact + fhat*cosh(s)*sinh(1-xd)/sinh(1.0_dp)
      else
        dexact = dexact - fhat*sinh(xd)*cosh(1-s)/sinh(1.0_dp)
      end if
    end if
  end function
end program
