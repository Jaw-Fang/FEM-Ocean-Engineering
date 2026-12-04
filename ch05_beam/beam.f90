! beam.f90  第五章  EI d4w/dx4 = f0（均勻斷面、均佈載重），懸臂樑（圖 5-5）
! Hermite 三次元素 (5-21)，節點變數 w 與 -dw/dx（圖 5-3），元素矩陣 (5-32)(5-33)
! x = 0 固定（w = 0，dw/dx = 0）；x = L 受集中力 F0（向上為正）與彎矩 M0
! （M0 以使 dw/dx 增加的方向為正，即 Q4 = -M0，圖 5-7）
! 執行：beam [n] [L] [EI] [f0] [F0] [M0]   預設 2 1 1 1 1 1
program beam
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer :: n, nd, e, i, m, dof(4)
  real(dp) :: L, EI, f0, P0, M0, h, ke(4,4), fe(4), errw, errt, x, mm, vv
  real(dp), allocatable :: K(:,:), F(:), U(:), K0(:,:), F0v(:)

  n  = nint(rarg(1, 2.0_dp))
  L  = rarg(2, 1.0_dp); EI = rarg(3, 1.0_dp); f0 = rarg(4, 1.0_dp)
  P0 = rarg(5, 1.0_dp); M0 = rarg(6, 1.0_dp)
  nd = 2*(n + 1)                          ! 每個節點兩個自由度
  allocate(K(nd,nd), F(nd), U(nd))
  h = L/n

  ! 元素矩陣 (5-32)(5-33)：自由度 {w1, -w1', w2, -w2'}
  ke(1,:) = [ 6.0_dp, -3*h,     -6.0_dp, -3*h    ]
  ke(2,:) = [-3*h,     2*h*h,    3*h,     h*h    ]
  ke(3,:) = [-6.0_dp,  3*h,      6.0_dp,  3*h    ]
  ke(4,:) = [-3*h,     h*h,      3*h,     2*h*h  ]
  ke = 2*EI/h**3 * ke
  fe = f0*h/12 * [6.0_dp, -h, 6.0_dp, h]

  K = 0; F = 0
  do e = 1, n                             ! 元素 e 的自由度為 2e-1 ～ 2e+2
    dof = [(2*e-2+i, i = 1, 4)]
    K(dof,dof) = K(dof,dof) + ke
    F(dof) = F(dof) + fe
  end do
  F(nd-1) = F(nd-1) + P0                  ! x = L：Q3 = F0
  F(nd)   = F(nd)   - M0                  !        Q4 = -M0
  K0 = K; F0v = F                         ! 保存，求固定端的反力 (5-46)

  do m = 1, 2                             ! x = 0：U1 = U2 = 0
    K(m,:) = 0; K(:,m) = 0; K(m,m) = 1; F(m) = 0
  end do
  call gauss(nd, K, F, U)

  errw = 0; errt = 0
  print '(a)', '      x          w(FEM)       w(exact)     dw/dx(FEM)   dw/dx(exact)'
  do i = 1, n + 1
    x = (i-1)*h
    print '(f8.4,4es14.6)', x, U(2*i-1), wex(x), -U(2*i), dwex(x)
    errw = max(errw, abs(U(2*i-1) - wex(x))); errt = max(errt, abs(-U(2*i) - dwex(x)))
  end do
  print '(a,2es11.3)', ' max nodal error of w, dw/dx:', errw, errt
  ! 固定端：Q1 = d/dx(EI w'')、Q2 = EI w''（(5-46) 式）
  print '(a,2f12.6)', ' Q1, Q2 at x=0 (FEM)  :', &
        sum(K0(1,:)*U) - F0v(1), sum(K0(2,:)*U) - F0v(2)
  print '(a,2f12.6)', ' Q1, Q2 at x=0 (exact):', -(f0*L + P0), f0*L*L/2 + P0*L + M0
  ! 元素內的彎矩 EI w'' 與剪力 d/dx(EI w'')：取元素中點
  print '(a)', "   x(mid)    EI w''(FEM)  EI w''(exact)    V(FEM)      V(exact)"
  do e = 1, n
    dof = [(2*e-2+i, i = 1, 4)]
    call deriv23(U(dof), h, mm, vv)
    x = (e - 0.5_dp)*h
    print '(f8.4,4f13.6)', x, EI*mm, EI*d2ex(x), EI*vv, EI*d3ex(x)
  end do

contains

  subroutine deriv23(ue, h, w2, w3)        ! 元素中點的 w''、w'''（由 (5-24)(5-25) 式）
    real(dp), intent(in) :: ue(4), h
    real(dp), intent(out) :: w2, w3
    real(dp) :: s
    s = 0.5_dp                            ! s = (x - xe)/h
    w2 = (ue(1)*(-6 + 12*s) - ue(2)*h*(-4 + 6*s) &
        + ue(3)*(6 - 12*s) - ue(4)*h*(-2 + 6*s)) / h**2
    w3 = (12*ue(1) - 6*h*ue(2) - 12*ue(3) - 6*h*ue(4)) / h**3
  end subroutine

  real(dp) function wex(x)                ! 解析解
    real(dp), intent(in) :: x
    wex = f0*x**2*(6*L*L - 4*L*x + x*x)/(24*EI) + P0*x**2*(3*L - x)/(6*EI) + M0*x**2/(2*EI)
  end function
  real(dp) function dwex(x)
    real(dp), intent(in) :: x
    dwex = f0*x*(3*L*L - 3*L*x + x*x)/(6*EI) + P0*x*(2*L - x)/(2*EI) + M0*x/EI
  end function
  real(dp) function d2ex(x)
    real(dp), intent(in) :: x
    d2ex = f0*(L - x)**2/(2*EI) + P0*(L - x)/EI + M0/EI
  end function
  real(dp) function d3ex(x)
    real(dp), intent(in) :: x
    d3ex = -(f0*(L - x) + P0)/EI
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

  subroutine gauss(m, A, b, xs)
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
end program
