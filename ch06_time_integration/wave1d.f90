! wave1d.f90  第六章  一維長波（波動方程式）d2eta/dt2 - c^2 d2eta/dx2 = 0，c = sqrt(g h)
! 封閉水池 0 <= x <= L，兩端為牆（u = 0，即 d eta/dx = 0，自然邊界條件）
! 起始條件 eta = a cos(pi x / L)、u = 0
! 解析解 eta = a cos(pi x / L) cos(omega t)，omega = pi c / L
! 空間：線性元素 (6-26)；時間：Newmark 法 (6-27)，beta = 0 為中央差分（顯式法）
! 執行：wave1d [n] [Cr] [nper] [mass] [beta]   預設 20 0.5 10 1 0
!   Cr = c dt / dx（Courant 數）；mass = 0 一致質量、1 集中質量、2 兩者平均
program wave1d
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), parameter :: pi = acos(-1.0_dp), g = 9.81_dp
  real(dp), parameter :: L = 1000, h = 10, a = 0.1_dp
  integer :: n, nn, e, i, mass, nper, nstep, it, ncross
  real(dp) :: cr, beta, c, dx, dt, omega, tcross(200), t, vol0, vol, emax
  real(dp), allocatable :: x(:), MM(:,:), KM(:,:), AM(:,:), eta0(:), eta1(:), eta2(:), r(:)
  real(dp) :: Me(2,2), Ke(2,2), told, eold, tper, tth, kdx

  n = nint(rarg(1, 20.0_dp)); cr = rarg(2, 0.5_dp); nper = nint(rarg(3, 10.0_dp))
  mass = nint(rarg(4, 1.0_dp)); beta = rarg(5, 0.0_dp)
  c = sqrt(g*h); dx = L/n; dt = cr*dx/c; omega = pi*c/L
  nn = n + 1
  allocate(x(nn), MM(nn,nn), KM(nn,nn), AM(nn,nn), eta0(nn), eta1(nn), eta2(nn), r(nn))
  x = [((i-1)*dx, i = 1, nn)]

  ! 元素矩陣 (6-26)
  select case (mass)
  case (0); Me = dx/6*reshape([2, 1, 1, 2], [2,2])           ! 一致質量
  case (1); Me = dx/2*reshape([1, 0, 0, 1], [2,2])           ! 集中質量
  case default; Me = dx/12*reshape([5, 1, 1, 5], [2,2])      ! 平均
  end select
  Ke = c**2/dx*reshape([1, -1, -1, 1], [2,2])
  MM = 0; KM = 0
  do e = 1, n
    MM(e:e+1,e:e+1) = MM(e:e+1,e:e+1) + Me
    KM(e:e+1,e:e+1) = KM(e:e+1,e:e+1) + Ke
  end do
  AM = MM + beta*dt**2*KM                 ! (6-27) 左邊，每一步不變

  ! 起始：eta0 = eta(0)，eta1 = eta(dt)（u = 0，以泰勒展開）
  eta0 = a*cos(pi*x/L)
  call solve(nn, MM + 0.5_dp*beta*dt**2*KM, &
             matmul(MM - 0.5_dp*(1 - beta)*dt**2*KM, eta0), eta1)
  vol0 = sum(matmul(MM, eta0))

  nstep = nint(nper*2*pi/omega/dt) + 1
  ncross = 0; told = 0; eold = eta0(1); emax = 0
  do it = 1, nstep
    t = it*dt
    ! (6-27)：[M + beta dt^2 K] eta(n+1) = M (2 eta(n) - eta(n-1))
    !                                      - dt^2 K ((1-2 beta) eta(n) + beta eta(n-1))
    r = matmul(MM, 2*eta1 - eta0) - dt**2*matmul(KM, (1 - 2*beta)*eta1 + beta*eta0)
    call solve(nn, AM, r, eta2)
    eta0 = eta1; eta1 = eta2
    emax = max(emax, maxval(abs(eta1)))
    if (emax > 10*a) then
      print '(a,i3,a,f6.3,a,i1,a,f5.2,a,i6)', ' n=', n, ' Cr=', cr, ' mass=', mass, &
            ' beta=', beta, '   unstable at step', it
      stop
    end if
    if (eold*eta1(1) < 0 .and. ncross < 200) then   ! x = 0 的零交越（線性內插）
      ncross = ncross + 1
      tcross(ncross) = t - dt*eta1(1)/(eta1(1) - eold)
    end if
    eold = eta1(1); told = t
  end do
  vol = sum(matmul(MM, eta1))
  tper = 2*(tcross(ncross) - tcross(1))/(ncross - 1)     ! 相鄰零交越相隔半週期
  ! 理論週期 (6-28)(6-29)：第一模態 k dx = pi dx / L
  kdx = pi*dx/L
  tth = 2*pi/omega_h()
  print '(a,i3,a,f6.3,a,i1,a,f5.2)', ' n=', n, ' Cr=', cr, ' mass=', mass, ' beta=', beta
  print '(a,f10.4,a,f10.4,a,f10.4,a,es10.2)', '  T computed=', tper, '  T theory=', tth, &
        '  T exact=', 2*pi/omega, '  rel. error=', tper/(2*pi/omega) - 1
  print '(a,es10.2,a,es10.2)', '  max |eta| / a =', emax/a, &
        '   volume change =', (vol - vol0)/(a*L)

contains

  real(dp) function omega_h()              ! (6-28)(6-29)：數值的角頻率
    real(dp) :: w2, s
    select case (mass)
    case (0); w2 = 6*c**2/dx**2*(1 - cos(kdx))/(2 + cos(kdx))
    case (1); w2 = 2*c**2/dx**2*(1 - cos(kdx))
    case default; w2 = 12*c**2/dx**2*(1 - cos(kdx))/(5 + cos(kdx))
    end select
    ! (6-29)：cos(Omega dt) = 1 - (w2 dt^2 / 2) / (1 + beta w2 dt^2)
    s = 1 - 0.5_dp*w2*dt**2/(1 + beta*w2*dt**2)
    omega_h = acos(s)/dt
  end function

  real(dp) function rarg(k, def)
    integer, intent(in) :: k
    real(dp), intent(in) :: def
    character(len=32) :: s
    rarg = def
    if (command_argument_count() >= k) then
      call get_command_argument(k, s); read(s, *) rarg
    end if
  end function

  subroutine solve(m, A, b, xs)            ! 高斯消去法（同第二章）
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
