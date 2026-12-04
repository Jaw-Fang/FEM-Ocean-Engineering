! heat1d.f90  第六章  c du/dt - k d2u/dx2 = 0, 0<x<1, u(0,t)=u(1,t)=0, u(x,0)=sin(pi x)
! 空間：線性元素 (6-8)(6-9)；時間：theta 法
!   (C/dt + theta K) u(n+1) = (C/dt - (1-theta) K) u(n)
!   theta = 0 顯式法 (6-16)，theta = 1 隱式法 (6-20)，theta = 0.5 Crank-Nicolson
! 解析解 u = exp(-pi^2 k t / c) sin(pi x)
! 執行：heat1d [n] [dt] [tend] [theta] [lump]   預設 10 0.001 0.1 1 0
!   lump = 1 時 [C] 用集中質量（對角）
program heat1d
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), parameter :: pi = acos(-1.0_dp), c = 1, k = 1
  integer :: n, nn, e, i, nstep, it, lump
  real(dp) :: dt, tend, theta, h, t, err, umax
  real(dp), allocatable :: x(:), CM(:,:), KM(:,:), A(:,:), B(:,:), u(:), r(:)

  n = nint(rarg(1, 10.0_dp)); dt = rarg(2, 0.001_dp); tend = rarg(3, 0.1_dp)
  theta = rarg(4, 1.0_dp); lump = nint(rarg(5, 0.0_dp))
  nn = n + 1; h = 1.0_dp/n
  allocate(x(nn), CM(nn,nn), KM(nn,nn), A(nn,nn), B(nn,nn), u(nn), r(nn))
  x = [((i-1)*h, i = 1, nn)]

  ! 元素矩陣累加：[c]^e = c h/6 [2 1; 1 2]（集中質量 c h/2 [1 0; 0 1]）
  !               [k]^e = k/h [1 -1; -1 1]
  CM = 0; KM = 0
  do e = 1, n
    if (lump == 1) then
      CM(e,e) = CM(e,e) + c*h/2;  CM(e+1,e+1) = CM(e+1,e+1) + c*h/2
    else
      CM(e:e+1,e:e+1) = CM(e:e+1,e:e+1) + c*h/6*reshape([2, 1, 1, 2], [2,2])
    end if
    KM(e:e+1,e:e+1) = KM(e:e+1,e:e+1) + k/h*reshape([1, -1, -1, 1], [2,2])
  end do

  A = CM/dt + theta*KM                    ! 每一步不變，只要建立一次
  B = CM/dt - (1 - theta)*KM
  do i = 1, nn, n                         ! 邊界 u = 0：第 1、nn 列與行
    A(i,:) = 0; A(:,i) = 0; A(i,i) = 1
  end do

  u = sin(pi*x)                           ! 起始條件
  nstep = nint(tend/dt); umax = 1
  do it = 1, nstep
    r = matmul(B, u)
    r(1) = 0; r(nn) = 0
    call gauss(nn, A, r, u)
    umax = max(umax, maxval(abs(u)))
    if (umax > 10) exit
  end do
  t = min(it, nstep)*dt
  err = maxval(abs(u - exp(-pi**2*k*t/c)*sin(pi*x)))
  print '(a,i4,a,es10.3,a,f4.2,a,i2,a,f8.5)', ' n=', n, ' dt=', dt, ' theta=', theta, &
        ' lump=', lump, ' t=', t
  if (umax > 10) then
    print '(a,i7)', ' unstable: |u| > 10 at step', it
  else
    print '(a,f12.8,a,f12.8,a,es10.3)', ' u(0.5)=', u(n/2+1), &
          '  exact=', exp(-pi**2*k*t/c), &
          '  max error=', err
  end if

contains

  real(dp) function rarg(kk, def)
    integer, intent(in) :: kk
    real(dp), intent(in) :: def
    character(len=32) :: s
    rarg = def
    if (command_argument_count() >= kk) then
      call get_command_argument(kk, s); read(s, *) rarg
    end if
  end function

  subroutine gauss(m, A, b, xs)            ! 高斯消去法（同第二章）
    integer, intent(in) :: m
    real(dp), intent(in) :: A(m,m), b(m)
    real(dp), intent(out) :: xs(m)
    real(dp) :: a2(m,m), b2(m), q
    integer :: i, kk
    a2 = A; b2 = b
    do kk = 1, m-1
      do i = kk+1, m
        if (a2(i,kk) == 0) cycle
        q = a2(i,kk)/a2(kk,kk)
        a2(i,kk:m) = a2(i,kk:m) - q*a2(kk,kk:m)
        b2(i) = b2(i) - q*b2(kk)
      end do
    end do
    do i = m, 1, -1
      xs(i) = (b2(i) - sum(a2(i,i+1:m)*xs(i+1:m))) / a2(i,i)
    end do
  end subroutine
end program
