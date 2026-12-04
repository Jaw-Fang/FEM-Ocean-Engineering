! step3_nhlin.f90 -- Chapter 8, step 3: linear multi-layer non-hydrostatic flume
!   mixed elements: u_k at the nodes (P1), eta, w, q in the elements (P0); (8-22), (8-23)
!   time step: predictor (8-24), implicit non-hydrostatic pressure (block tridiagonal system of 8.4.4),
!              velocity correction, free surface;  piston wavemaker (8-25); sponge layer
! test: example 8-1, L = 3, kh = 1: wavenumber and wave amplitude from a harmonic analysis of the gauges,
!       compared with the numerical dispersion relation (8-17), (8-32) and with Table 8-2
! compile: gfortran -O2 step3_nhlin.f90 -o step3      run: step3 [L] [nonhydro: 1/0]
module nhf
  implicit none
  integer, parameter :: dp = kind(1d0)
  integer :: L, N
  real(dp) :: h, g, dx, dt, xlen, sponge
  logical :: nonhydro = .true.
  real(dp), allocatable :: sig(:), cs(:), eta(:), u(:,:), w(:,:), q(:,:), sigc(:), sigf(:)
contains
  subroutine gauss_lu(n, a, ip)            ! LU with partial pivoting, in place
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n,n)
    integer, intent(out) :: ip(n)
    integer :: i, j, k, m
    real(dp) :: t
    do k = 1, n
      m = k
      do i = k+1, n
        if (abs(a(i,k)) > abs(a(m,k))) m = i
      end do
      ip(k) = m
      if (m /= k) then
        do j = 1, n
          t = a(k,j); a(k,j) = a(m,j); a(m,j) = t
        end do
      end if
      do i = k+1, n
        a(i,k) = a(i,k)/a(k,k)
        do j = k+1, n
          a(i,j) = a(i,j) - a(i,k)*a(k,j)
        end do
      end do
    end do
  end subroutine gauss_lu
  subroutine lu_solve(n, a, ip, b)         ! solve with factors from gauss_lu
    integer, intent(in) :: n, ip(n)
    real(dp), intent(in) :: a(n,n)
    real(dp), intent(inout) :: b(n)
    integer :: i, j
    real(dp) :: t
    do i = 1, n
      if (ip(i) /= i) then
        t = b(i); b(i) = b(ip(i)); b(ip(i)) = t
      end if
    end do
    do i = 2, n
      do j = 1, i-1
        b(i) = b(i) - a(i,j)*b(j)
      end do
    end do
    do i = n, 1, -1
      do j = i+1, n
        b(i) = b(i) - a(i,j)*b(j)
      end do
      b(i) = b(i)/a(i,i)
    end do
  end subroutine lu_solve
  subroutine block_tridiag(nb, m, Al, Ad, Au, r)   ! Al x_{i-1} + Ad x_i + Au x_{i+1} = r_i
    integer, intent(in) :: nb, m
    real(dp), intent(inout) :: Al(m,m,0:nb-1), Ad(m,m,0:nb-1), Au(m,m,0:nb-1), r(m,0:nb-1)
    integer :: ip(m,0:nb-1), i, j
    real(dp) :: y(m)
    do i = 0, nb-1
      if (i > 0) then
        ! Ad_i <- Ad_i - Al_i * (D_{i-1}^{-1} Au_{i-1}),  r_i <- r_i - Al_i * D_{i-1}^{-1} r_{i-1}
        do j = 1, m
          y = Au(:,j,i-1); call lu_solve(m, Ad(:,:,i-1), ip(:,i-1), y)
          Au(:,j,i-1) = y                               ! store D^{-1} Au for back substitution
          Ad(:,j,i) = Ad(:,j,i) - matmul(Al(:,:,i), y)
        end do
        y = r(:,i-1); call lu_solve(m, Ad(:,:,i-1), ip(:,i-1), y)
        r(:,i) = r(:,i) - matmul(Al(:,:,i), y)
      end if
      call gauss_lu(m, Ad(:,:,i), ip(:,i))
    end do
    call lu_solve(m, Ad(:,:,nb-1), ip(:,nb-1), r(:,nb-1))
    do i = nb-2, 0, -1
      y = r(:,i); call lu_solve(m, Ad(:,:,i), ip(:,i), y)
      r(:,i) = y - matmul(Au(:,:,i), r(:,i+1))
    end do
  end subroutine block_tridiag
  subroutine step_lin(upad)                       ! one linear time step
    real(dp), intent(in) :: upad(L)
    real(dp) :: D(L,0:N-1), Df(L,0:N), uh(L,0:N), wbar(L,0:N-1), Qm(L,0:N-1), nh(L,0:N), Fn(0:N)
    real(dp), allocatable :: Al(:,:,:), Ad(:,:,:), Au(:,:,:), r(:,:)
    integer :: i, k, kk, m, f, row
    real(dp) :: coef
    m = 2*L
    do i = 0, N-1
      D(:,i) = sig*h                               ! layer thickness (fixed in the linear model)
    end do
    do f = 0, N
      Df(:,f) = sig*h
    end do
    ! ---- (1) predictor (8-24): gravity, explicit
    uh = u
    do f = 1, N-1
      uh(:,f) = uh(:,f) - dt*g*(eta(f)-eta(f-1))/dx
    end do
    uh(:,0) = upad                                 ! wavemaker (8-25)
    uh(:,N) = 0d0                                  ! end wall
    if (nonhydro) then
      ! ---- (2) non-hydrostatic pressure: unknowns per element w_0..w_{L-1} (1..L), q_1..q_L (L+1..2L)
      allocate(Al(m,m,0:N-1), Ad(m,m,0:N-1), Au(m,m,0:N-1), r(m,0:N-1))
      Al = 0d0; Ad = 0d0; Au = 0d0; r = 0d0
      do i = 0, N-1
        wbar(:,i) = 0.5d0*(w(0:L-1,i)+w(1:L,i))
      end do
      do i = 0, N-1
        do k = 1, L                                ! (a) vertical momentum (box scheme), rows 1..L
          row = k
          Ad(row,k,i) = 0.5d0
          if (k < L) Ad(row,k+1,i) = 0.5d0
          if (k > 1) Ad(row,L+k-1,i) = dt/D(k,i)
          Ad(row,L+k,i) = -dt/D(k,i)
          r(row,i) = wbar(k,i)
        end do
        do k = 1, L                                ! (b) local continuity (8-23), rows L+1..2L
          row = L+k
          Ad(row,k,i) = 1d0
          if (k < L) Ad(row,k+1,i) = -1d0
          do f = i, i+1                            ! u = uh - dt (D Q)_x / Df at the faces f = i, i+1
            if (f < 1 .or. f > N-1) cycle
            if (f == i+1) then
              coef = -dt/dx
            else
              coef = dt/dx
            end if
            do kk = k-1, k                         ! Q_k = (q_{k-1} + q_k)/2
              if (kk == 0) cycle
              call addq(i, f,   row, L+kk,  coef*0.5d0*D(k,f)/dx)
              call addq(i, f-1, row, L+kk, -coef*0.5d0*D(k,f-1)/dx)
            end do
          end do
          r(row,i) = -(Df(k,i+1)*uh(k,i+1)-Df(k,i)*uh(k,i))/dx
        end do
      end do
      call block_tridiag(N, m, Al, Ad, Au, r)
      do i = 0, N-1
        w(0:L-1,i) = r(1:L,i); q(1:L,i) = r(L+1:2*L,i)
      end do
      deallocate(Al, Ad, Au, r)
    end if
    ! ---- (3) velocity correction and (4) free surface
    nh = 0d0
    if (nonhydro) then
      do i = 0, N-1
        Qm(:,i) = 0.5d0*(q(0:L-1,i)+q(1:L,i))
      end do
      do f = 1, N-1
        nh(:,f) = (D(:,f)*Qm(:,f)-D(:,f-1)*Qm(:,f-1))/dx
      end do
    end if
    u = uh
    u(:,1:N-1) = u(:,1:N-1) - dt*nh(:,1:N-1)/Df(:,1:N-1)
    Fn = sum(Df*u, dim=1)
    do i = 0, N-1
      eta(i) = eta(i) - dt*(Fn(i+1)-Fn(i))/dx
    end do
    eta = eta*exp(-sigc*dt)                        ! sponge layer
    do f = 0, N
      u(:,f) = u(:,f)*exp(-sigf(f)*dt)
    end do
  contains
    subroutine addq(irow, jcell, rr, cc, v)
      integer, intent(in) :: irow, jcell, rr, cc
      real(dp), intent(in) :: v
      if (jcell == irow) then
        Ad(rr,cc,irow) = Ad(rr,cc,irow) + v
      else if (jcell == irow+1) then
        Au(rr,cc,irow) = Au(rr,cc,irow) + v
      else if (jcell == irow-1) then
        Al(rr,cc,irow) = Al(rr,cc,irow) + v
      end if
    end subroutine addq
  end subroutine step_lin
  real(dp) function kmodel(w, layers)              ! wavenumber of the multi-layer model (8-17); layers = 0: hydrostatic
    real(dp), intent(in) :: w
    integer, intent(in) :: layers
    real(dp) :: k, f, fp, dk
    integer :: it, j
    k = w/sqrt(g*h)
    if (layers == 0) then
      kmodel = k; return
    end if
    do it = 1, 60
      f = 0d0
      do j = 1, layers
        f = f + 2d0*atanh(k*sig(j)*h/2d0)
      end do
      f = w*w/(g*k) - tanh(f)
      dk = 1d-7*k
      fp = 0d0
      do j = 1, layers
        fp = fp + 2d0*atanh((k+dk)*sig(j)*h/2d0)
      end do
      fp = (w*w/(g*(k+dk)) - tanh(fp) - f)/dk
      k = k - f/fp
      if (abs(f) < 1d-14) exit
    end do
    kmodel = k
  end function kmodel
  real(dp) function kexact(w)                      ! linear dispersion w^2 = g k tanh kh, Newton's method
    real(dp), intent(in) :: w
    real(dp) :: k, f
    integer :: it
    k = w/sqrt(g*h)
    do it = 1, 50
      f = g*k*tanh(k*h) - w*w
      k = k - f/(g*tanh(k*h) + g*k*h/cosh(k*h)**2)
      if (abs(f) < 1d-14*w*w) exit
    end do
    kexact = k
  end function kexact
end module nhf

program step3
  use nhf
  implicit none
  integer, parameter :: ng = 81
  real(dp) :: period, x0, tramp, t, w0, ramp, dramp, up, xc, pi, ca(ng), sa(ng), xg(ng), amp(ng), ph(ng)
  real(dp) :: sx, sy, sxx, sxy, kfit, wt, ktil, kpred, c, s
  integer :: i, k, it, nst, ig(ng), na, j
  character(len=8) :: arg
  pi = acos(-1d0)
  L = 3
  if (command_argument_count() >= 1) then
    call get_command_argument(1, arg); read(arg,*) L
  end if
  if (command_argument_count() >= 2) then
    call get_command_argument(2, arg); read(arg,*) i; nonhydro = (i == 1)
  end if
  h = 1d0; g = 9.81d0; xlen = 51.2159d0; dx = 0.105066d0; dt = 0.016773d0; sponge = 25.2159d0
  period = 2.298707d0; x0 = 0.001d0; tramp = 3d0                     ! example 8-1: kh = 1
  N = nint(xlen/dx)
  allocate(sig(L), cs(0:L), eta(0:N-1), u(L,0:N), w(0:L,0:N-1), q(0:L,0:N-1), sigc(0:N-1), sigf(0:N))
  sig = 1d0/L; cs(0) = 0d0
  do k = 1, L
    cs(k) = cs(k-1) + sig(k)
  end do
  eta = 0d0; u = 0d0; w = 0d0; q = 0d0
  do i = 0, N-1
    xc = (i+0.5d0)*dx; sigc(i) = 0d0
    if (xc > xlen-sponge) sigc(i) = ((xc-(xlen-sponge))/sponge)**2*3d0*sqrt(g/h)
  end do
  do i = 0, N
    xc = i*dx; sigf(i) = 0d0
    if (xc > xlen-sponge) sigf(i) = ((xc-(xlen-sponge))/sponge)**2*3d0*sqrt(g/h)
  end do
  do j = 1, ng                                     ! gauges 4 m .. 24 m
    xg(j) = 4d0 + 0.25d0*(j-1); ig(j) = int(xg(j)/dx); xg(j) = (ig(j)+0.5d0)*dx
  end do
  w0 = 2d0*pi/period; nst = nint(30*period/dt); ca = 0; sa = 0; na = 0
  do it = 1, nst
    t = it*dt
    if (t < tramp*period) then
      ramp = 0.5d0*(1d0-cos(pi*t/(tramp*period))); dramp = 0.5d0*pi/(tramp*period)*sin(pi*t/(tramp*period))
    else
      ramp = 1d0; dramp = 0d0
    end if
    up = x0*(w0*cos(w0*t)*ramp + sin(w0*t)*dramp)
    call step_lin((/(up, k=1,L)/))
    if (t > 20*period) then                        ! harmonic analysis over the last 10 periods
      ca = ca + eta(ig)*cos(w0*t); sa = sa + eta(ig)*sin(w0*t); na = na + 1
    end if
  end do
  amp = 2d0*hypot(ca, sa)/na; ph = atan2(sa, ca)
  do j = 2, ng                                     ! unwrap the phase
    ph(j) = ph(j) - 2d0*pi*nint((ph(j)-ph(j-1))/(2d0*pi))
  end do
  sx = sum(xg); sy = sum(ph); sxx = sum(xg*xg); sxy = sum(xg*ph)
  kfit = (ng*sxy - sx*sy)/(ng*sxx - sx*sx)         ! least-squares slope of the phase
  wt = 2d0/dt*sin(w0*dt/2d0)                       ! (8-32)
  if (nonhydro) then
    ktil = kmodel(wt, L)
  else
    ktil = kmodel(wt, 0)
  end if
  kpred = 2d0/dx*asin(ktil*dx/2d0)
  c = sum(amp)/ng; s = maxval(abs(amp-c))
  print '(a,i2,a,l2,a,i5,a,es10.3,a,es10.3)', ' L =', L, '  non-hydrostatic', nonhydro, '  elements', N, '  dx =', dx, '  dt =', dt
  print '(a,f8.4,a,f8.4,a,f8.4)', ' k h: computed', kfit*h, '   (8-32)', kpred*h, '   exact', kexact(w0)*h
  print '(a,f8.4,a,es9.2)', ' a / X0 (mean over 4-24 m)', c/x0, '   max deviation', s/x0
end program step3
