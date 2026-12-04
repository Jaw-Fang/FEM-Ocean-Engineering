!=======================================================================
!  step4_layers.f90 -- Chapter 7, step 4: L layers (7-32)-(7-42), linear
!     adds: layer divergences, vertical velocity accumulated from the bottom (7-42), interface shear (7-39),
!           bottom friction (7-11) on layer L, wind stress on layer 1
!  test 1: example 7-2 without friction: w is proportional to the height of the layer centre above the bed (7-43)
!  test 2: example 7-3 (wind over a closed basin, 10 layers): steady velocity profile, zero net flow, surface slope
!  compile: gfortran -O2 step4_layers.f90 -o step4      run: step4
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
  !---------------------------------------------------- linear right-hand sides of the L layers, (7-40)-(7-42)
  subroutine rhsL(u, v, eta, tsx, fu, fv, fe, w)
    real(dp), intent(in) :: u(nn,nl), v(nn,nl), eta(nn), tsx
    real(dp), intent(out) :: fu(nn,nl), fv(nn,nl), fe(nn), w(nn,nl)
    real(dp) :: tx(nn,0:nl), ty(nn,0:nl), dv(nn,nl), below(nn), r(nn), z(nn), uz(nn), vz(nn), s(nn), dz
    integer :: k
    z = 0
    tx = 0; ty = 0; tx(:,0) = tsx                                   ! wind on the surface
    if (lam > 0 .and. nl > 1) then                                  ! interface shear (7-39)
      do k = 1, nl-1
        dz = 0.5_dp*(hk(k)+hk(k+1))
        uz = (u(:,k)-u(:,k+1))/dz; vz = (v(:,k)-v(:,k+1))/dz; s = sqrt(uz**2+vz**2)
        tx(:,k) = rho*lam*uz*s; ty(:,k) = rho*lam*vz*s
      end do
    end if
    if (chezy > 0) then                                             ! bottom friction (7-11)
      s = sqrt(u(:,nl)**2+v(:,nl)**2)
      tx(:,nl) = rho*g/chezy**2*u(:,nl)*s; ty(:,nl) = rho*g/chezy**2*v(:,nl)*s
    end if
    do k = 1, nl                                                    ! (1) layer divergences
      call nmat(hk(k)*u(:,k), hk(k)*v(:,k), dv(:,k))
    end do
    below = 0
    do k = nl, 1, -1                                                ! (2) w from the bottom up (7-42)
      w(:,k) = -(below + 0.5_dp*dv(:,k))/ml; below = below + dv(:,k)
    end do
    fe = -below                                                     ! (5) surface (7-41)
    do k = 1, nl                                                    ! (4) momentum of every layer (7-40)
      call nmat(eta, z, r); fu(:,k) = -g*r
      call nmat(z, eta, r); fv(:,k) = -g*r
      call mtil(tx(:,k-1)-tx(:,k), r); fu(:,k) = fu(:,k) + r/(rho*hk(k))
      call mtil(ty(:,k-1)-ty(:,k), r); fv(:,k) = fv(:,k) + r/(rho*hk(k))
    end do
  end subroutine
  subroutine bc(uu, vv)                                             ! walls only in these tests
    real(dp), intent(inout) :: uu(nn,nl), vv(nn,nl)
    integer :: j
    do j = 1, nn
      if (iand(code(j),1) /= 0) uu(j,:) = 0
      if (iand(code(j),2) /= 0) vv(j,:) = 0
    end do
  end subroutine
  subroutine stepL(u, v, eta, tsx0, tsx1, dt, w)                    ! two-step scheme (7-25), (7-26)
    real(dp), intent(inout) :: u(nn,nl), v(nn,nl), eta(nn)
    real(dp), intent(in) :: tsx0, tsx1, dt
    real(dp), intent(out) :: w(nn,nl)
    real(dp) :: uh(nn,nl), vh(nn,nl), eh(nn), fu(nn,nl), fv(nn,nl), fe(nn), r(nn)
    integer :: k
    call rhsL(u, v, eta, tsx0, fu, fv, fe, w)
    do k = 1, nl
      call mtil(u(:,k), r); uh(:,k) = (r + 0.5_dp*dt*fu(:,k))/ml
      call mtil(v(:,k), r); vh(:,k) = (r + 0.5_dp*dt*fv(:,k))/ml
    end do
    call mtil(eta, r); eh = (r + 0.5_dp*dt*fe)/ml
    call bc(uh, vh)
    call rhsL(uh, vh, eh, tsx1, fu, fv, fe, w)
    do k = 1, nl
      call mtil(u(:,k), r); u(:,k) = (r + dt*fu(:,k))/ml
      call mtil(v(:,k), r); v(:,k) = (r + dt*fv(:,k))/ml
    end do
    call mtil(eta, r); eta = (r + dt*fe)/ml
    call bc(u, v)
  end subroutine
end module fem

program step4
  use fem
  implicit none
  real(dp), parameter :: pi = 3.14159265358979324_dp
  real(dp), allocatable :: u(:,:), v(:,:), eta(:), w(:,:)
  real(dp) :: dt, t, tau, slope
  integer :: n, k, ig, i1, i2
  g = 9.81_dp; rho = 1000; e = 0.9_dp; f = 0; avis = 0
  ! ---------------- test 1: example 7-2, 7 layers, no friction, no interface shear
  call read_mesh('mesh_ex2_seiche.txt'); call geometry()
  nl = 7; h = 7; allocate(hk(nl)); hk = h/nl; lam = 0; chezy = 0
  allocate(u(nn,nl), v(nn,nl), eta(nn), w(nn,nl))
  u = 0; v = 0; eta = 0.6_dp*cos(pi*xn/3400); dt = 13; t = 0
  ig = minloc((xn-927.27_dp)**2+yn**2, 1)
  do n = 1, 16                                                      ! about a quarter period
    call stepL(u, v, eta, 0d0, 0d0, dt, w); t = t + dt
  end do
  print '(a,f7.1,a)', ' ex 7-2, t =', t, ' s, x = 927 m:  layer, u, w, w/w(1), (L-k+1/2)/(L-1/2)'
  do k = 1, nl
    print '(i4,2es13.4,2f9.5)', k, u(ig,k), w(ig,k), w(ig,k)/w(ig,1), (nl-k+0.5_dp)/(nl-0.5_dp)
  end do
  deallocate(u, v, eta, w, hk, xn, yn, code, el, ar, bb, cc, ml)
  ! ---------------- test 2: example 7-3, wind over a closed basin, 10 layers
  call read_mesh('mesh_ex3_wind.txt'); call geometry()
  nl = 10; h = 10; allocate(hk(nl)); hk = h/nl; lam = 0.25_dp; chezy = 50
  allocate(u(nn,nl), v(nn,nl), eta(nn), w(nn,nl))
  u = 0; v = 0; eta = 0; dt = 5; t = 0
  do n = 1, 12000
    tau = 0.1_dp*min(1d0, t/3000); call stepL(u, v, eta, tau, 0.1_dp*min(1d0, (t+dt/2)/3000), dt, w); t = t + dt
  end do
  ig = minloc((xn-2500)**2+yn**2, 1); i1 = minloc((xn-2250)**2+yn**2, 1); i2 = minloc((xn-2750)**2+yn**2, 1)
  slope = (eta(i2)-eta(i1))/(xn(i2)-xn(i1))
  print '(a,f8.0,a,es11.3,a,es11.3)', ' ex 7-3, t =', t, ' s:  surface slope', slope, '   sum(h_k u_k) at x = 2500 m', &
        sum(hk*u(ig,:))
  print '(a,10f7.2)', '   u (cm/s), layers 1-10:', 100*u(ig,:)
end program step4
