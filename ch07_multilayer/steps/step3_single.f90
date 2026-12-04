!=======================================================================
!  step3_single.f90 -- Chapter 7, step 3: single-layer linear model, two-step explicit scheme (7-25)-(7-27)
!     M du/dt = -g Nx eta,   M dv/dt = -g Ny eta,   M deta/dt = -Nx(hu) - Ny(hv)
!  test 1: example 7-1 (open channel, eta = a sin wt at the mouth) against the analytic solution (7-24)
!  test 2: closed basin of example 7-2: the volume sum(ml*eta) is conserved to round-off
!  test 3: time step near the stability limit (7-31)
!  compile: gfortran -O2 step3_single.f90 -o step3      run: step3
!=======================================================================
module fem
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer :: nn, ne, nl
  real(dp), allocatable :: xn(:), yn(:), ar(:), bb(:,:), cc(:,:), ml(:)
  integer,  allocatable :: el(:,:), code(:)
  real(dp) :: h, f, avis, lam, chezy, rho, g, e
  real(dp), allocatable :: hk(:)
contains
  !---------------------------------------------------- read the mesh file
  subroutine read_mesh(meshfile)
    character(len=*), intent(in) :: meshfile
    integer :: i
    open(11, file=meshfile, status='old')
    read(11,*) nn; allocate(xn(nn), yn(nn), code(nn))
    do i = 1, nn; read(11,*) xn(i), yn(i), code(i); end do
    read(11,*) ne; allocate(el(3,ne))
    do i = 1, ne; read(11,*) el(:,i); end do
    close(11)
  end subroutine
  !---------------------------------------------------- element data
  subroutine geometry()
    integer :: ie, i, l, m, n
    real(dp) :: x(3), y(3), d
    allocate(ar(ne), bb(3,ne), cc(3,ne), ml(nn)); ml = 0
    do ie = 1, ne
      x = xn(el(:,ie)); y = yn(el(:,ie))
      d = (x(2)-x(1))*(y(3)-y(1)) - (x(3)-x(1))*(y(2)-y(1))
      if (d <= 0) stop 'element not counter-clockwise'
      ar(ie) = d/2
      do l = 1, 3
        m = mod(l,3)+1; n = mod(l+1,3)+1
        bb(l,ie) = (y(m)-y(n))/d          ! dPhi/dx, eq. (7-24)
        cc(l,ie) = (x(n)-x(m))/d          ! dPhi/dy
      end do
      do i = 1, 3
        ml(el(i,ie)) = ml(el(i,ie)) + ar(ie)/3
      end do
    end do
  end subroutine
  !---------------------------------------------------- r = M q (consistent mass)
  subroutine mass(q, r)
    real(dp), intent(in) :: q(nn); real(dp), intent(out) :: r(nn)
    integer :: ie, i; real(dp) :: s
    r = 0
    do ie = 1, ne
      s = sum(q(el(:,ie)))
      do i = 1, 3
        r(el(i,ie)) = r(el(i,ie)) + ar(ie)/12*(q(el(i,ie)) + s)
      end do
    end do
  end subroutine
  !---------------------------------------------------- r = Mtilde q = e*Mbar q + (1-e)*M q
  subroutine mtil(q, r)
    real(dp), intent(in) :: q(nn); real(dp), intent(out) :: r(nn)
    call mass(q, r); r = e*ml*q + (1-e)*r
  end subroutine
  !---------------------------------------------------- r = Nx qx + Ny qy
  subroutine nmat(qx, qy, r)
    real(dp), intent(in) :: qx(nn), qy(nn); real(dp), intent(out) :: r(nn)
    integer :: ie, i; real(dp) :: dx, dy
    r = 0
    do ie = 1, ne
      dx = sum(bb(:,ie)*qx(el(:,ie))); dy = sum(cc(:,ie)*qy(el(:,ie)))
      do i = 1, 3
        r(el(i,ie)) = r(el(i,ie)) + ar(ie)/3*(dx+dy)
      end do
    end do
  end subroutine
  !---------------------------------------------------- linear right-hand sides, single layer
  subroutine rhs1(u, v, eta, fu, fv, fe)
    real(dp), intent(in) :: u(nn), v(nn), eta(nn)
    real(dp), intent(out) :: fu(nn), fv(nn), fe(nn)
    real(dp) :: r(nn), z(nn)
    z = 0
    call nmat(eta, z, r); fu = -g*r
    call nmat(z, eta, r); fv = -g*r
    call nmat(h*u, h*v, r); fe = -r
  end subroutine
  !---------------------------------------------------- one time step (7-25), (7-26); returns the new u, v, eta
  subroutine step2(u, v, eta, t, dt, amp, period)
    real(dp), intent(inout) :: u(nn), v(nn), eta(nn)
    real(dp), intent(in) :: t, dt, amp, period
    real(dp) :: uh(nn), vh(nn), eh(nn), fu(nn), fv(nn), fe(nn), r(nn)
    call rhs1(u, v, eta, fu, fv, fe)                        ! first step: to t + dt/2
    call mtil(u, r); uh = (r + 0.5_dp*dt*fu)/ml
    call mtil(v, r); vh = (r + 0.5_dp*dt*fv)/ml
    call mtil(eta, r); eh = (r + 0.5_dp*dt*fe)/ml
    call bc(uh, vh, eh, t+0.5_dp*dt, amp, period)
    call rhs1(uh, vh, eh, fu, fv, fe)                       ! second step: from t to t + dt
    call mtil(u, r); u = (r + dt*fu)/ml
    call mtil(v, r); v = (r + dt*fv)/ml
    call mtil(eta, r); eta = (r + dt*fe)/ml
    call bc(u, v, eta, t+dt, amp, period)
  end subroutine
  subroutine bc(uu, vv, ee, tt, amp, period)            ! code = 1*(u=0) + 2*(v=0) + 4*(eta given)
    real(dp), intent(inout) :: uu(nn), vv(nn), ee(nn)
    real(dp), intent(in) :: tt, amp, period
    integer :: j
    do j = 1, nn
      if (iand(code(j),1) /= 0) uu(j) = 0
      if (iand(code(j),2) /= 0) vv(j) = 0
      if (iand(code(j),4) /= 0) ee(j) = amp*sin(8*atan(1.d0)*tt/period)
    end do
  end subroutine
end module fem

program step3
  use fem
  implicit none
  real(dp), parameter :: pi = 3.14159265358979324_dp
  real(dp), allocatable :: u(:), v(:), eta(:)
  real(dp) :: dt, t, amp, period, k, l, ca, sa, cu, su, aeta, au, vol0, vmax, dts(4)
  integer :: n, nsteps, iend, imouth, it, id
  g = 9.81_dp; e = 0.9_dp
  ! ---------------- test 1: example 7-1
  call read_mesh('mesh_ex1_channel.txt'); call geometry()
  allocate(u(nn), v(nn), eta(nn))
  h = 4; amp = 0.1_dp; period = 200; dt = 2.5_dp; l = 200
  iend = minloc((xn-200)**2+(yn-50)**2, 1); imouth = minloc(xn**2+(yn-50)**2, 1)
  u = 0; v = 0; eta = 0; t = 0; nsteps = nint(8000/dt)
  ca = 0; sa = 0; cu = 0; su = 0
  do n = 1, nsteps
    call step2(u, v, eta, t, dt, amp, period); t = t + dt
    if (t > 8000 - 10*period + 1d-9) then                 ! harmonic analysis over the last 10 periods
      ca = ca + eta(iend)*cos(2*pi*t/period); sa = sa + eta(iend)*sin(2*pi*t/period)
      cu = cu + u(imouth)*cos(2*pi*t/period); su = su + u(imouth)*sin(2*pi*t/period)
    end if
  end do
  it = nint(10*period/dt); aeta = 2*hypot(ca, sa)/it; au = 2*hypot(cu, su)/it
  k = 2*pi/period/sqrt(g*h)
  print '(a,f7.4,a,f7.4,a)', ' ex 7-1: end eta amplitude', aeta, ' m  (exact', amp/cos(k*l), ')'
  print '(a,f7.4,a,f7.4,a)', '         mouth U amplitude', au, ' m/s (exact', amp*sqrt(g/h)*tan(k*l), ')'
  ! ---------------- test 3: stability limit dt <= dx/sqrt(2gh) = 5.65 s
  dts = (/5.0_dp, 5.6_dp, 5.8_dp, 6.5_dp/)
  do id = 1, 4
    dt = dts(id); u = 0; v = 0; eta = 0; t = 0; vmax = 0
    do n = 1, nint(40*period/dt)
      call step2(u, v, eta, t, dt, amp, period); t = t + dt
      vmax = max(vmax, maxval(abs(eta)))
      if (vmax > 10 .or. vmax /= vmax) exit
    end do
    print '(a,f5.2,a,es10.3,a,f8.1,a)', ' dt =', dt, ' s: max |eta| =', vmax, ' m  (t =', t, ' s)'
  end do
  ! ---------------- test 2: volume in the closed basin of example 7-2 (single layer)
  deallocate(u, v, eta, xn, yn, code, el, ar, bb, cc, ml)
  call read_mesh('mesh_ex2_seiche.txt'); call geometry()
  allocate(u(nn), v(nn), eta(nn))
  h = 7; dt = 13; u = 0; v = 0; eta = 0.6_dp*cos(pi*xn/3400) + 0.1_dp; t = 0
  vol0 = sum(ml*eta)
  do n = 1, 1000
    call step2(u, v, eta, t, dt, 0d0, 1d0); t = t + dt
  end do
  print '(a,es16.8,a,es10.2)', ' ex 7-2 basin: volume', vol0, '   relative change after 1000 steps', sum(ml*eta)/vol0 - 1
end program step3
