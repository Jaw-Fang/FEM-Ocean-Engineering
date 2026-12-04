! nhflume.f90 -- one-dimensional multi-layer non-hydrostatic numerical flume
!
! Mixed finite elements in x : u_k linear (P1, nodes = element ends),
!                              eta, q, w constant on each element (P0), lumped mass.
! Vertical  : L sigma layers, layer-mean u_k, w and q at layer interfaces,
!             vertical momentum by the box (Keller) scheme = Galerkin with e = -1/2.
! Time      : forward-backward for gravity, second-order Adams-Bashforth for advection,
!             implicit non-hydrostatic pressure (projection), block-tridiagonal solve.
! Wavemaker : piston (kind=1) or flap hinged at the bottom (kind=2) at x = 0,
!             second-order Taylor condition u(0) = Xdot - X du/dx (+ w dX/dz for the flap).
! Absorption: sponge layer at the far end.  Optional 4th-order Shapiro filter.
!
! Input  : namelist &run in the file given on the command line (default nhflume.nml)
! Output : <out>_gauges.txt  (t, paddle displacement, eta at the gauges)
!
! Compile: gfortran -O2 nhflume.f90 -o nhflume
module nhf
  implicit none
  integer, parameter :: dp = kind(1d0)
  integer :: L, N, nfilt, kind_wm, taylor_ux = 0
  logical :: flap_stretch = .true.
  real(dp) :: h, g, dx, dt, xlen, sponge
  logical :: nonlinear, taylor
  real(dp), allocatable :: sig(:), cs(:), eta(:), u(:,:), w(:,:), q(:,:), sigc(:), sigf(:)
  real(dp), allocatable :: advu_old(:,:), advw_old(:,:)
  logical :: first_adv = .true.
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
  subroutine step(upad, xpad, xz)
    real(dp), intent(in) :: upad(L), xpad(L), xz
    real(dp) :: Hc(0:N-1), Hf(0:N), z(0:L,0:N-1), D(L,0:N-1), Df(L,0:N), Fl(L,0:N), Dk(L,0:N-1), Ds(0:N-1)
    real(dp) :: om(0:L,0:N-1), uh(L,0:N), advu(L,0:N), omf(0:L), ux, top, bot
    real(dp) :: ubar(L,0:N-1), wbar(L,0:N-1), aw(L,0:N-1), wb(0:N-1), wxm, wxp, wx, omb, wz
    real(dp) :: zfx(0:L,1:N-1), zc(0:L,0:N-1), ub(L,0:N-1), ut, ubt, coef, Qm(L,0:N-1), nh(L,0:N), qf(0:L), Fn(0:N)
    real(dp), allocatable :: Al(:,:,:), Ad(:,:,:), Au(:,:,:), r(:,:)
    integer :: i, k, kk, m, f, row, col
    real(dp) :: sz
    m = 2*L
    allocate(Al(m,m,0:N-1), Ad(m,m,0:N-1), Au(m,m,0:N-1), r(m,0:N-1))
    ! geometry
    if (nonlinear) then
      Hc = h + eta
    else
      Hc = h
    end if
    Hf(1:N-1) = 0.5d0*(Hc(1:N-1)+Hc(0:N-2)); Hf(0) = Hc(0); Hf(N) = Hc(N-1)
    do i = 0, N-1
      do k = 0, L
        if (nonlinear) then
          z(k,i) = eta(i) - cs(k)*Hc(i)
        else
          z(k,i) = -cs(k)*Hc(i)
        end if
      end do
      D(:,i) = sig*Hc(i)
    end do
    do f = 0, N
      Df(:,f) = sig*Hf(f)
    end do
    ! relative interface flux omega (old velocities)
    Fl = Df*u
    do i = 0, N-1
      Dk(:,i) = (Fl(:,i+1)-Fl(:,i))/dx
    end do
    Ds = sum(Dk, dim=1)
    om = 0d0
    if (nonlinear) then
      do k = L, 1, -1
        om(k-1,:) = om(k,:) - Dk(k,:) + sig(k)*Ds
      end do
    end if
    ! explicit part of horizontal momentum (interior nodes 1..N-1)
    uh = u; advu = 0d0
    do f = 1, N-1
      uh(:,f) = uh(:,f) - dt*g*(eta(f)-eta(f-1))/dx
    end do
    if (nonlinear) then
      do f = 1, N-1
        omf = 0.5d0*(om(:,f)+om(:,f-1))
        do k = 1, L
          ux = (u(k,f+1)-u(k,f-1))/(2d0*dx)
          if (k > 1) then
            top = omf(k-1)*(u(k-1,f)-u(k,f))/2d0
          else
            top = 0d0
          end if
          if (k < L) then
            bot = omf(k)*(u(k+1,f)-u(k,f))/2d0
          else
            bot = 0d0
          end if
          advu(k,f) = u(k,f)*ux + (top-bot)/Df(k,f)
        end do
      end do
      if (first_adv) then
        uh = uh - dt*advu
      else
        uh = uh - dt*(1.5d0*advu-0.5d0*advu_old)
      end if
      advu_old = advu
    end if
    ! wavemaker node and end wall
    uh(:,0) = upad
    if (nonlinear .and. kind_wm == 2 .and. flap_stretch) uh(:,0) = upad*Hc(0)/h   ! flap: sigma layers stretch with h+eta, Eq. (8-31)
    if (taylor .and. nonlinear) then
      if (taylor_ux == 1) then                          ! du/dx from the continuity of the first element
        do k = 1, L
          uh(k,0) = uh(k,0) - xpad(k)*(-(w(k-1,0)-w(k,0))/D(k,0))
        end do
      else                                              ! extrapolated from interior nodes
        uh(:,0) = uh(:,0) - xpad*(2d0*(u(:,2)-u(:,1))-(u(:,3)-u(:,2)))/dx
      end if
      if (xz /= 0d0) uh(:,0) = uh(:,0) + 0.5d0*(w(0:L-1,0)+w(1:L,0))*xz
    end if
    uh(:,N) = 0d0
    ! ---- non-hydrostatic projection: unknowns per element i: w_0..w_{L-1} (1..L), q_1..q_L (L+1..2L)
    Al = 0d0; Ad = 0d0; Au = 0d0; r = 0d0
    do i = 0, N-1
      ubar(:,i) = 0.5d0*(u(:,i)+u(:,i+1))
      wbar(:,i) = 0.5d0*(w(0:L-1,i)+w(1:L,i))
    end do
    if (nonlinear) then
      do k = 1, L
        wb = wbar(k,:)
        do i = 0, N-1
          if (i >= 2) then
            wxm = (3d0*wb(i)-4d0*wb(i-1)+wb(i-2))/(2d0*dx)
          else if (i == 1) then
            wxm = (wb(2)-wb(0))/(2d0*dx)
          else
            wxm = (wb(1)-wb(0))/dx
          end if
          if (i <= N-3) then
            wxp = (-3d0*wb(i)+4d0*wb(i+1)-wb(i+2))/(2d0*dx)
          else if (i == N-2) then
            wxp = (wb(N-1)-wb(N-3))/(2d0*dx)
          else
            wxp = (wb(N-1)-wb(N-2))/dx
          end if
          if (ubar(k,i) > 0d0) then
            wx = wxm
          else
            wx = wxp
          end if
          omb = 0.5d0*(om(k-1,i)+om(k,i)); wz = (w(k-1,i)-w(k,i))/D(k,i)
          aw(k,i) = ubar(k,i)*wx + omb*wz
        end do
      end do
    end if
    do i = 0, N-1
      do k = 1, L                                     ! box vertical momentum, rows 1..L
        row = k
        Ad(row,k,i) = 0.5d0                           ! w_{k-1}
        if (k < L) Ad(row,k+1,i) = 0.5d0              ! w_k
        if (k > 1) Ad(row,L+k-1,i) = dt/D(k,i)        ! q_{k-1}
        Ad(row,L+k,i) = -dt/D(k,i)                    ! q_k
        r(row,i) = wbar(k,i)
        if (nonlinear) then
          if (first_adv) then
            r(row,i) = r(row,i) - dt*aw(k,i)
          else
            r(row,i) = r(row,i) - dt*(1.5d0*aw(k,i)-0.5d0*advw_old(k,i))
          end if
        end if
      end do
    end do
    if (nonlinear) then
      advw_old = aw; first_adv = .false.
    end if
    do f = 1, N-1
      zfx(:,f) = (z(:,f)-z(:,f-1))/dx
    end do
    do i = 0, N-1
      if (i == 0) then
        zc(:,i) = (z(:,1)-z(:,0))/dx
      else if (i == N-1) then
        zc(:,i) = (z(:,N-1)-z(:,N-2))/dx
      else
        zc(:,i) = (z(:,i+1)-z(:,i-1))/(2d0*dx)
      end if
      ub(:,i) = 0.5d0*(uh(:,i)+uh(:,i+1))
    end do
    do i = 0, N-1
      do k = 1, L                                     ! local continuity, rows L+1..2L
        row = L+k
        Ad(row,k,i) = 1d0                             ! w_{k-1}
        if (k < L) Ad(row,k+1,i) = -1d0               ! w_k
        ! u^{n+1} = uh - dt*NH/Df at the right face (i+1, sign +) and the left face (i, sign -)
        do f = i, i+1
          if (f < 1 .or. f > N-1) cycle
          if (f == i+1) then
            coef = -dt/dx
          else
            coef = dt/dx
          end if
          do kk = k-1, k                              ! (D_k Q_k)_x, Q_k=(q_{k-1}+q_k)/2
            if (kk == 0) cycle
            call addq(i, f,   row, L+kk,  coef*0.5d0*D(k,f)/dx)
            call addq(i, f-1, row, L+kk, -coef*0.5d0*D(k,f-1)/dx)
          end do
          if (nonlinear) then                         ! -q_{k-1} z_{k-1,x} + q_k z_{k,x}
            do kk = k-1, k
              if (kk == 0) cycle
              if (kk == k-1) then
                sz = -1d0
              else
                sz = 1d0
              end if
              call addq(i, f,   row, L+kk, coef*sz*0.5d0*zfx(kk,f))
              call addq(i, f-1, row, L+kk, coef*sz*0.5d0*zfx(kk,f))
            end do
          end if
        end do
        r(row,i) = -(Df(k,i+1)*uh(k,i+1)-Df(k,i)*uh(k,i))/dx
        if (nonlinear) then
          if (k > 1) then
            ut = 0.5d0*(ub(k-1,i)+ub(k,i))
          else
            ut = ub(1,i)
          end if
          if (k < L) then
            ubt = 0.5d0*(ub(k,i)+ub(k+1,i))
          else
            ubt = ub(L,i)
          end if
          r(row,i) = r(row,i) - (-ut*zc(k-1,i)+ubt*zc(k,i))
        end if
      end do
    end do
    call block_tridiag(N, m, Al, Ad, Au, r)
    do i = 0, N-1
      w(0:L-1,i) = r(1:L,i); q(1:L,i) = r(L+1:2*L,i)
    end do
    ! velocity correction and free surface
    do i = 0, N-1
      Qm(:,i) = 0.5d0*(q(0:L-1,i)+q(1:L,i))
    end do
    nh = 0d0
    do f = 1, N-1
      nh(:,f) = (D(:,f)*Qm(:,f)-D(:,f-1)*Qm(:,f-1))/dx
      if (nonlinear) then
        qf = 0.5d0*(q(:,f)+q(:,f-1))
        nh(:,f) = nh(:,f) - qf(0:L-1)*zfx(0:L-1,f) + qf(1:L)*zfx(1:L,f)
      end if
    end do
    u = uh
    u(:,1:N-1) = u(:,1:N-1) - dt*nh(:,1:N-1)/Df(:,1:N-1)
    Fn = sum(Df*u, dim=1)
    do i = 0, N-1
      eta(i) = eta(i) - dt*(Fn(i+1)-Fn(i))/dx
    end do
    eta = eta*exp(-sigc*dt)
    do f = 0, N
      u(:,f) = u(:,f)*exp(-sigf(f)*dt)
    end do
    deallocate(Al, Ad, Au, r)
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
  end subroutine step
  subroutine shapiro(n, a)
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(0:n-1)
    real(dp) :: b(0:n-1)
    integer :: i
    b = a
    do i = 2, n-3
      b(i) = (-a(i-2)+4d0*a(i-1)+10d0*a(i)+4d0*a(i+1)-a(i+2))/16d0
    end do
    b(1) = 0.25d0*(a(0)+2d0*a(1)+a(2))                 ! second-order filter next to the ends
    b(n-2) = 0.25d0*(a(n-3)+2d0*a(n-2)+a(n-1))
    a = b
  end subroutine shapiro
end module nhf

program nhflume
  use nhf
  implicit none
  integer, parameter :: mxl = 20, mxg = 400
  integer :: nlayer, kindwm, ngauge, nsave, i, k, it, nst, ig(mxg), iu, tux
  real(dp) :: depth, grav, period, x0, ppw_dx, timestep, tend, tramp, spl, xg(mxg), sigma(mxl)
  real(dp) :: t, w0, ramp, dramp, xp, up, prof(mxl), xc, dmin
  real(dp), allocatable :: uf(:)
  character(len=200) :: out, nmlfile
  logical :: nl, tay, flapstretch
  namelist /run/ nlayer, sigma, depth, grav, xlen, ppw_dx, timestep, tend, period, x0, kindwm, tramp, &
                 spl, nl, tay, nfilt, ngauge, xg, nsave, out, tux, flapstretch
  nlayer = 3; sigma = 0d0; depth = 1d0; grav = 9.81d0; xlen = 50d0; ppw_dx = 0.1d0; timestep = 0.02d0
  tend = 60d0; period = 2d0; x0 = 0.01d0; kindwm = 1; tramp = 3d0; spl = 20d0; nl = .true.; tay = .true.
  nfilt = 10; ngauge = 0; xg = 0d0; nsave = 1; out = 'nhf'; tux = 0; flapstretch = .true.
  nmlfile = 'nhflume.nml'
  if (command_argument_count() >= 1) call get_command_argument(1, nmlfile)
  open(newunit=iu, file=trim(nmlfile), status='old'); read(iu, nml=run); close(iu)
  L = nlayer; h = depth; g = grav; dx = ppw_dx; dt = timestep; sponge = spl
  nonlinear = nl; taylor = tay; kind_wm = kindwm; taylor_ux = tux; flap_stretch = flapstretch
  N = nint(xlen/dx)
  allocate(sig(L), cs(0:L), eta(0:N-1), u(L,0:N), w(0:L,0:N-1), q(0:L,0:N-1), sigc(0:N-1), sigf(0:N))
  allocate(advu_old(L,0:N), advw_old(L,0:N-1))
  if (sum(sigma(1:L)) <= 0d0) then
    sig = 1d0/L
  else
    sig = sigma(1:L)/sum(sigma(1:L))
  end if
  cs(0) = 0d0
  do k = 1, L
    cs(k) = cs(k-1) + sig(k)
  end do
  eta = 0d0; u = 0d0; w = 0d0; q = 0d0; advu_old = 0d0; advw_old = 0d0
  do i = 0, N-1                                     ! sponge coefficients
    xc = (i+0.5d0)*dx
    sigc(i) = 0d0
    if (sponge > 0d0 .and. xc > xlen-sponge) sigc(i) = ((xc-(xlen-sponge))/sponge)**2*3d0*sqrt(g/h)
  end do
  do i = 0, N
    xc = i*dx
    sigf(i) = 0d0
    if (sponge > 0d0 .and. xc > xlen-sponge) sigf(i) = ((xc-(xlen-sponge))/sponge)**2*3d0*sqrt(g/h)
  end do
  do k = 1, L                                       ! layer mean of the paddle shape
    if (kind_wm == 1) then
      prof(k) = 1d0
    else
      prof(k) = 1d0 - 0.5d0*(cs(k-1)+cs(k))
    end if
  end do
  do k = 1, ngauge                                  ! nearest element centre
    dmin = 1d30
    do i = 0, N-1
      if (abs((i+0.5d0)*dx-xg(k)) < dmin) then
        dmin = abs((i+0.5d0)*dx-xg(k)); ig(k) = i
      end if
    end do
  end do
  open(newunit=iu, file=trim(out)//'_gauges.txt')
  write(iu,'(a,i3,a,i6,a,es12.5,a,es12.5)') '# L=', L, ' N=', N, ' dx=', dx, ' dt=', dt
  write(iu,'(a,400f10.4)') '# t, X, eta at x =', ((ig(k)+0.5d0)*dx, k=1,ngauge)
  w0 = 2d0*acos(-1d0)/period
  nst = nint(tend/dt)
  do it = 1, nst
    t = it*dt
    if (t < tramp*period) then
      ramp = 0.5d0*(1d0-cos(acos(-1d0)*t/(tramp*period)))
      dramp = 0.5d0*acos(-1d0)/(tramp*period)*sin(acos(-1d0)*t/(tramp*period))
    else
      ramp = 1d0; dramp = 0d0
    end if
    xp = x0*sin(w0*t)*ramp
    up = x0*(w0*cos(w0*t)*ramp + sin(w0*t)*dramp)
    if (kind_wm == 1) then
      call step(up*prof(1:L), xp*prof(1:L), 0d0)
    else
      call step(up*prof(1:L), xp*prof(1:L), xp/h)
    end if
    if (nonlinear .and. nfilt > 0) then
      if (mod(it, nfilt) == 0) then
        call shapiro(N, eta)
        allocate(uf(0:N))
        do k = 1, L
          uf = u(k,:); call shapiro(N+1, uf); u(k,1:N-1) = uf(1:N-1)
        end do
        deallocate(uf)
      end if
    end if
    if (mod(it, nsave) == 0) write(iu,'(f12.5,400es14.6)') t, xp, (eta(ig(k)), k=1,ngauge)
    if (.not. all(abs(eta) < 1d3)) then
      print *, 'diverged at step', it; exit
    end if
  end do
  close(iu)
  print '(a,i8,a)', ' finished ', nst, ' steps'
end program nhflume
