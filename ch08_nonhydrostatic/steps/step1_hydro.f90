! step1_hydro.f90 -- Chapter 8, step 1: linear hydrostatic flume with the mixed elements (8-22), (8-23)
!   u at the nodes (P1, lumped mass), eta in the elements (P0); forward-backward time stepping:
!   u^{n+1} = u^n - dt g (eta_i - eta_{i-1})/dx,   eta^{n+1} = eta^n - dt h (u_{i+1} - u_i)/dx
!   piston wavemaker u(0) = dX/dt (8-25), wall at x = xlen, sponge layer
! tests: (1) volume: sum(eta) dx = h * sum(u_pad dt), the volume pushed in by the paddle (before the sponge)
!        (2) wavenumber and amplitude: shallow-water piston a = X0 k h with k from (8-32), k_model = w/sqrt(gh)
! compile: gfortran -O2 step1_hydro.f90 -o step1      run: step1
module nhf
  implicit none
  integer, parameter :: dp = kind(1d0)
  integer :: N
  real(dp) :: h, g, dx, dt, xlen, sponge
  real(dp), allocatable :: eta(:), u(:), sigc(:), sigf(:)
contains
  subroutine step_hydro(upad)
    real(dp), intent(in) :: upad
    integer :: i, f
    do f = 1, N-1                                  ! momentum (8-22) without q
      u(f) = u(f) - dt*g*(eta(f)-eta(f-1))/dx
    end do
    u(0) = upad; u(N) = 0d0                        ! wavemaker, end wall
    do i = 0, N-1                                  ! continuity (8-23) with the new velocities
      eta(i) = eta(i) - dt*h*(u(i+1)-u(i))/dx
    end do
    eta = eta*exp(-sigc*dt); u = u*exp(-sigf*dt)   ! sponge layer
  end subroutine step_hydro
end module nhf

program step1
  use nhf
  implicit none
  integer, parameter :: ng = 81
  real(dp) :: period, x0, tramp, t, w0, ramp, dramp, up, xp, xc, pi, ca(ng), sa(ng), xg(ng), amp(ng), ph(ng)
  real(dp) :: sx, sy, sxx, sxy, kfit, wt, kpred, vmax, vpad, vx
  integer :: i, j, it, nst, ig(ng), na
  pi = acos(-1d0)
  h = 1d0; g = 9.81d0; xlen = 51.2159d0; dx = 0.105066d0; dt = 0.016773d0; sponge = 25.2159d0
  period = 2.298707d0; x0 = 0.001d0; tramp = 3d0
  N = nint(xlen/dx)
  allocate(eta(0:N-1), u(0:N), sigc(0:N-1), sigf(0:N))
  eta = 0d0; u = 0d0
  do i = 0, N-1
    xc = (i+0.5d0)*dx; sigc(i) = 0d0
    if (xc > xlen-sponge) sigc(i) = ((xc-(xlen-sponge))/sponge)**2*3d0*sqrt(g/h)
  end do
  do i = 0, N
    xc = i*dx; sigf(i) = 0d0
    if (xc > xlen-sponge) sigf(i) = ((xc-(xlen-sponge))/sponge)**2*3d0*sqrt(g/h)
  end do
  do j = 1, ng
    xg(j) = 4d0 + 0.25d0*(j-1); ig(j) = int(xg(j)/dx); xg(j) = (ig(j)+0.5d0)*dx
  end do
  w0 = 2d0*pi/period; nst = nint(30*period/dt); ca = 0; sa = 0; na = 0; vmax = 0; vpad = 0; vx = 0
  do it = 1, nst
    t = it*dt
    if (t < tramp*period) then
      ramp = 0.5d0*(1d0-cos(pi*t/(tramp*period))); dramp = 0.5d0*pi/(tramp*period)*sin(pi*t/(tramp*period))
    else
      ramp = 1d0; dramp = 0d0
    end if
    up = x0*(w0*cos(w0*t)*ramp + sin(w0*t)*dramp); xp = x0*sin(w0*t)*ramp
    call step_hydro(up); vpad = vpad + h*up*dt
    if (t < 6d0) then                              ! before the waves reach the sponge
      vmax = max(vmax, abs(sum(eta)*dx - vpad)/(h*x0)); vx = max(vx, abs(sum(eta)*dx - h*xp)/(h*x0))
    end if
    if (t > 20*period) then
      ca = ca + eta(ig)*cos(w0*t); sa = sa + eta(ig)*sin(w0*t); na = na + 1
    end if
  end do
  print '(a,es10.2)', ' t < 6 s: max |sum(eta) dx - h sum(u_pad dt)| / (h X0):', vmax
  print '(a,es10.2)', '          max |sum(eta) dx - h X(t)|        / (h X0):', vx
  amp = 2d0*hypot(ca, sa)/na; ph = atan2(sa, ca)
  do j = 2, ng
    ph(j) = ph(j) - 2d0*pi*nint((ph(j)-ph(j-1))/(2d0*pi))
  end do
  sx = sum(xg); sy = sum(ph); sxx = sum(xg*xg); sxy = sum(xg*ph)
  kfit = (ng*sxy - sx*sy)/(ng*sxx - sx*sx)
  wt = 2d0/dt*sin(w0*dt/2d0); kpred = 2d0/dx*asin(wt/sqrt(g*h)*dx/2d0)        ! (8-32), k_model = w/sqrt(gh)
  print '(a,f8.4,a,f8.4)', ' k h: computed', kfit*h, '   (8-32)', kpred*h
  print '(a,f8.4,a,f8.4)', ' a / X0 (mean over 4-24 m)', sum(amp)/ng/x0, '   shallow-water piston k h =', kpred*h
end program step1
