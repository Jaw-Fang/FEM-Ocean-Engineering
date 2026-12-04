!=======================================================================
!  MLFEM : finite element multi-layer depth-integrated flow model
!          (Chapter 7; reconstruction of Lee and Kuo, 1989)
!
!  linear triangles, Galerkin method, hydrostatic pressure,
!  L layers of constant thickness (L = 1: depth-averaged model),
!  two-step explicit time integration with selective lumping
!
!  usage :  mlfem  case.nml
!  input :  namelist &run (below) and the mesh file
!           mesh file:  NN                      number of nodes
!                       x  y  code   (NN lines) code = 1*(u=0) + 2*(v=0) + 4*(eta given)
!                       NE                      number of elements
!                       n1 n2 n3     (NE lines, counter-clockwise, 1-based)
!  output:  <out>_gauges.txt : t, then eta, u(1..L), v(1..L) at each gauge
!  compile: gfortran -O2 mlfem.f90 -o mlfem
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
  !---------------------------------------------------- right-hand sides, eqs. (7-35)-(7-37)
  subroutine rhs(u, v, eta, t, nonlin, tsx, tsy, fu, fv, fe)
    real(dp), intent(in) :: u(nn,nl), v(nn,nl), eta(nn), t, tsx, tsy
    logical, intent(in) :: nonlin
    real(dp), intent(out) :: fu(nn,nl), fv(nn,nl), fe(nn)
    real(dp) :: tx(nn,0:nl), ty(nn,0:nl), w(nn,nl), dv(nn,nl), below(nn), r(nn), r2(nn), tmp(nn)
    real(dp) :: ux, uy, vx, vy, mu(3), mv(3), dz, s(nn), uz(nn), vz(nn), fac
    integer :: k, ie, i, j, kp, kd
    ! --- shear stresses at the interfaces 0..L
    tx = 0; ty = 0
    tx(:,0) = tsx; ty(:,0) = tsy                                   ! wind, eq. (7-31)
    if (lam > 0 .and. nl > 1) then
      do k = 1, nl-1                                               ! eq. (7-29)
        dz = 0.5_dp*(hk(k)+hk(k+1))
        uz = (u(:,k)-u(:,k+1))/dz; vz = (v(:,k)-v(:,k+1))/dz; s = sqrt(uz**2+vz**2)
        tx(:,k) = rho*lam*uz*s; ty(:,k) = rho*lam*vz*s
      end do
    end if
    if (chezy > 0) then                                            ! eq. (7-30)
      s = sqrt(u(:,nl)**2+v(:,nl)**2)
      tx(:,nl) = rho*g/chezy**2*u(:,nl)*s; ty(:,nl) = rho*g/chezy**2*v(:,nl)*s
    end if
    ! --- layer divergences and layer-mean vertical velocity, eq. (7-33)
    do k = 1, nl
      call nmat(hk(k)*u(:,k), hk(k)*v(:,k), dv(:,k))
    end do
    below = 0
    do k = nl, 1, -1
      w(:,k) = -(below + 0.5_dp*dv(:,k))/ml; below = below + dv(:,k)
    end do
    fe = -sum(dv, dim=2)                                           ! eq. (7-37)
    do k = 1, nl
      call nmat(eta, 0*eta, r); fu(:,k) = -g*r
      call nmat(0*eta, eta, r); fv(:,k) = -g*r
      call mtil(v(:,k), r); fu(:,k) = fu(:,k) + f*r
      call mtil(u(:,k), r); fv(:,k) = fv(:,k) - f*r
      if (nonlin) then
        do ie = 1, ne                                              ! horizontal advection
          ux = sum(bb(:,ie)*u(el(:,ie),k)); uy = sum(cc(:,ie)*u(el(:,ie),k))
          vx = sum(bb(:,ie)*v(el(:,ie),k)); vy = sum(cc(:,ie)*v(el(:,ie),k))
          do i = 1, 3
            mu(i) = ar(ie)/12*(u(el(i,ie),k) + sum(u(el(:,ie),k)))
            mv(i) = ar(ie)/12*(v(el(i,ie),k) + sum(v(el(:,ie),k)))
          end do
          do i = 1, 3
            j = el(i,ie)
            fu(j,k) = fu(j,k) - (mu(i)*ux + mv(i)*uy)
            fv(j,k) = fv(j,k) - (mu(i)*vx + mv(i)*vy)
          end do
        end do
        if (nl > 1) then                                           ! vertical advection
          kp = max(k-1,1); kd = min(k+1,nl)
          fac = merge(2*hk(k), hk(k), k > 1 .and. k < nl)
          fu(:,k) = fu(:,k) - ml*w(:,k)*(u(:,kp)-u(:,kd))/fac
          fv(:,k) = fv(:,k) - ml*w(:,k)*(v(:,kp)-v(:,kd))/fac
        end if
      end if
      if (avis > 0) then                                           ! horizontal shear stresses
        do ie = 1, ne
          ux = sum(bb(:,ie)*u(el(:,ie),k)); uy = sum(cc(:,ie)*u(el(:,ie),k))
          vx = sum(bb(:,ie)*v(el(:,ie),k)); vy = sum(cc(:,ie)*v(el(:,ie),k))
          do i = 1, 3
            j = el(i,ie)
            fu(j,k) = fu(j,k) - avis/rho*ar(ie)*(2*bb(i,ie)*ux + cc(i,ie)*uy + cc(i,ie)*vx)
            fv(j,k) = fv(j,k) - avis/rho*ar(ie)*(bb(i,ie)*uy + bb(i,ie)*vx + 2*cc(i,ie)*vy)
          end do
        end do
      end if
      tmp = tx(:,k-1)-tx(:,k); call mtil(tmp, r);  fu(:,k) = fu(:,k) + r/(rho*hk(k))
      tmp = ty(:,k-1)-ty(:,k); call mtil(tmp, r2); fv(:,k) = fv(:,k) + r2/(rho*hk(k))
    end do
  end subroutine
end module fem

program mlfem
  use fem
  implicit none
  character(len=200) :: nmlfile, meshfile, out
  integer :: nlayer, nsteps, nout, ngauge, i, k, step, u1
  real(dp) :: dt, tend, amp, period, tide_type, eta0, lx0, taus, tramp, gx(50), gy(50), t
  logical :: nonlinear
  real(dp), allocatable :: u(:,:), v(:,:), eta(:), uh(:,:), vh(:,:), eh(:), fu(:,:), fv(:,:), fe(:), r(:)
  integer :: ig(50)
  namelist /run/ meshfile, out, nlayer, h, f, avis, lam, chezy, rho, g, e, dt, tend, nout, nonlinear, &
                 amp, period, tide_type, eta0, lx0, taus, tramp, ngauge, gx, gy
  ! defaults
  meshfile = 'mesh.txt'; out = 'run'; nlayer = 1; h = 1; f = 0; avis = 0; lam = 0; chezy = 0
  rho = 1000; g = 9.81_dp; e = 0.9_dp; dt = 1; tend = 10; nout = 1; nonlinear = .true.
  amp = 0; period = 1; tide_type = 0; eta0 = 0; lx0 = 1; taus = 0; tramp = 0; ngauge = 0
  call get_command_argument(1, nmlfile)
  open(10, file=nmlfile, status='old'); read(10, nml=run); close(10)
  nl = nlayer; allocate(hk(nl)); hk = h/nl
  ! mesh
  open(11, file=meshfile, status='old')
  read(11,*) nn; allocate(xn(nn), yn(nn), code(nn))
  do i = 1, nn; read(11,*) xn(i), yn(i), code(i); end do
  read(11,*) ne; allocate(el(3,ne))
  do i = 1, ne; read(11,*) el(:,i); end do
  close(11)
  call geometry()
  allocate(u(nn,nl), v(nn,nl), eta(nn), uh(nn,nl), vh(nn,nl), eh(nn), fu(nn,nl), fv(nn,nl), fe(nn), r(nn))
  u = 0; v = 0; eta = eta0*cos(4*atan(1.d0)*xn/lx0)         ! initial condition (eta0 = 0: rest)
  do k = 1, ngauge
    ig(k) = minloc((xn-gx(k))**2+(yn-gy(k))**2, dim=1)
  end do
  open(20, file=trim(out)//'_gauges.txt')
  nsteps = nint(tend/dt); t = 0
  do step = 1, nsteps
    ! ---- first step, eq. (7-38)
    call rhs(u, v, eta, t, nonlinear, wind(t), 0*t, fu, fv, fe)
    do k = 1, nl
      call mtil(u(:,k), r); uh(:,k) = (r + 0.5_dp*dt*fu(:,k))/ml
      call mtil(v(:,k), r); vh(:,k) = (r + 0.5_dp*dt*fv(:,k))/ml
    end do
    call mtil(eta, r); eh = (r + 0.5_dp*dt*fe)/ml
    call bc(uh, vh, eh, t+0.5_dp*dt)
    ! ---- second step, eq. (7-39)
    call rhs(uh, vh, eh, t+0.5_dp*dt, nonlinear, wind(t+0.5_dp*dt), 0*t, fu, fv, fe)
    do k = 1, nl
      call mtil(u(:,k), r); u(:,k) = (r + dt*fu(:,k))/ml
      call mtil(v(:,k), r); v(:,k) = (r + dt*fv(:,k))/ml
    end do
    call mtil(eta, r); eta = (r + dt*fe)/ml
    t = t + dt
    call bc(u, v, eta, t)
    if (mod(step, nout) == 0) write(20,'(f12.3,500es14.6)') t, (eta(ig(i)), u(ig(i),:), v(ig(i),:), i=1,ngauge)
  end do
  close(20)
  u1 = 21; open(u1, file=trim(out)//'_final.txt')
  do i = 1, nn; write(u1,'(2f14.3,500es14.6)') xn(i), yn(i), eta(i), u(i,:), v(i,:); end do
  close(u1)
contains
  real(dp) function wind(tt)                     ! surface stress, linear ramp over tramp
    real(dp), intent(in) :: tt
    wind = taus; if (tramp > 0) wind = taus*min(1.d0, tt/tramp)
  end function
  subroutine bc(uu, vv, ee, tt)
    real(dp), intent(inout) :: uu(nn,nl), vv(nn,nl), ee(nn); real(dp), intent(in) :: tt
    real(dp) :: pi
    integer :: j
    pi = 4*atan(1.d0)
    do j = 1, nn
      if (iand(code(j),1) /= 0) uu(j,:) = 0
      if (iand(code(j),2) /= 0) vv(j,:) = 0
      if (iand(code(j),4) /= 0) then
        if (tide_type < 0.5_dp) then
          ee(j) = amp*sin(2*pi*tt/period)                  ! eta = a sin(wt)
        else
          ee(j) = amp*(1 - cos(2*pi*tt/period))            ! eta = a (1 - cos wt)
        end if
      end if
    end do
  end subroutine
end program
