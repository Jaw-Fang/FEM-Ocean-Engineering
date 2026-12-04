! harbor_fem.f90 (= step 5) -- harbour oscillation with variable depth: mild-slope equation, finite elements
!
!   div( C grad f ) + k^2 C f = 0,   C = c c_g,   f = eta/A_i
! Linear triangles (Galerkin).  Outside the semicircle r = R0 the depth is constant (h0) and the
! solution is the incident + reflected wave plus a Hankel series (hybrid element, Chen and Mei 1974).
! Walls: C df/dn = i alpha k C f  (alpha = 0: full reflection).
! The mesh (from mesh9.py) has the semicircle nodes first; the complex symmetric system is stored
! in envelope (skyline) form and solved by LDL^T without pivoting.
! Amplification factor R = |f| / 2.
! Step 5 adds to step 4: depth at every node (dispersion relation by Newton's method), the absorbing walls (9-14),
! the loop over periods, namelist input and output files.
!
! Input : namelist &fem in the file given on the command line (default harbor_fem.nml)
! Output: <out>_R.txt (period T or K*lref, R at the gauges);  <out>_field.txt (x, y, |f|, arg f) if ifield > 0
! Compile: gfortran -O2 harbor_fem.f90 -o harbor_fem
module hf
  implicit none
  integer, parameter :: dp = kind(1d0)
  real(dp), parameter :: pi = 3.14159265358979324d0, g = 9.81d0
  complex(dp), parameter :: ci = (0d0,1d0)
  integer :: n, nel, narc, nwall
  real(dp), allocatable :: x(:), y(:), h(:), alw(:)
  integer, allocatable :: tri(:,:), iarc(:,:), iwall(:,:), first(:), ptr(:)
  complex(dp), allocatable :: env(:)
contains
  subroutine read_mesh(fname)
    character(len=*), intent(in) :: fname
    integer :: iu, i, e
    open(newunit=iu, file=fname, status='old')
    read(iu,*) n; allocate(x(n), y(n), h(n))
    do i = 1, n
      read(iu,*) x(i), y(i), h(i)
    end do
    read(iu,*) nel; allocate(tri(3,nel))
    do e = 1, nel
      read(iu,*) tri(:,e)
    end do
    read(iu,*) narc; allocate(iarc(2,narc))
    do e = 1, narc
      read(iu,*) iarc(:,e)
    end do
    read(iu,*) nwall; allocate(iwall(2,nwall), alw(nwall))
    do e = 1, nwall
      read(iu,*) iwall(:,e), alw(e)
    end do
    close(iu)
  end subroutine read_mesh
  subroutine elem(e, Ce, k2C, ke, area)     ! element matrix (9-13), linear triangle
    integer, intent(in) :: e
    real(dp), intent(in) :: Ce, k2C             ! element averages of C and k^2 C
    real(dp), intent(out) :: ke(3,3), area
    real(dp) :: xe(3), ye(3), A2, bb(3), cc(3)
    integer :: i, j
    xe = x(tri(:,e)); ye = y(tri(:,e))
    A2 = (xe(2)-xe(1))*(ye(3)-ye(1)) - (xe(3)-xe(1))*(ye(2)-ye(1)); area = A2/2d0
    bb = (/ye(2)-ye(3), ye(3)-ye(1), ye(1)-ye(2)/)/A2   ! d(phi_i)/dx
    cc = (/xe(3)-xe(2), xe(1)-xe(3), xe(2)-xe(1)/)/A2   ! d(phi_i)/dy
    do i = 1, 3
      do j = 1, 3
        ke(i,j) = Ce*area*(bb(i)*bb(j)+cc(i)*cc(j)) - k2C*area/12d0*merge(2d0,1d0,i==j)
      end do
    end do
  end subroutine elem
  subroutine envelope                     ! first(i): smallest column coupled to row i; ptr(i): start of row i
    integer :: i, j, e, m
    if (allocated(first)) deallocate(first, ptr, env)
    allocate(first(n), ptr(n+1))
    do i = 1, n
      first(i) = i
    end do
    do e = 1, nel
      m = minval(tri(:,e))
      do j = 1, 3
        first(tri(j,e)) = min(first(tri(j,e)), m)
      end do
    end do
    if (allocated(iarc)) then                  ! semicircle nodes (1..narc+1) are all coupled by [T]
      do e = 1, narc
        do j = 1, 2
          first(iarc(j,e)) = 1
        end do
      end do
    end if
    ptr(1) = 1
    do i = 1, n
      ptr(i+1) = ptr(i) + i - first(i) + 1
    end do
    allocate(env(ptr(n+1)-1)); env = 0d0
  end subroutine envelope
  subroutine addm(i, j, v)                     ! add v to entry (i,j) of the lower triangle
    integer, intent(in) :: i, j
    complex(dp), intent(in) :: v
    if (j <= i) then
      env(ptr(i)+j-first(i)) = env(ptr(i)+j-first(i)) + v
    else
      env(ptr(j)+i-first(j)) = env(ptr(j)+i-first(j)) + v
    end if
  end subroutine addm
  subroutine ldlt                              ! envelope LDL^T (complex symmetric), in place, (9-22)
    integer :: i, j, k, k0
    complex(dp) :: s, t
    do i = 1, n
      do j = first(i), i-1
        k0 = max(first(i), first(j)); s = env(ptr(i)+j-first(i))
        do k = k0, j-1
          s = s - env(ptr(i)+k-first(i))*env(ptr(j)+k-first(j))
        end do
        env(ptr(i)+j-first(i)) = s                  ! g_ij = L_ij D_j
      end do
      s = env(ptr(i)+i-first(i))
      do j = first(i), i-1
        t = env(ptr(i)+j-first(i)); env(ptr(i)+j-first(i)) = t/env(ptr(j)+j-first(j))
        s = s - t*env(ptr(i)+j-first(i))
      end do
      env(ptr(i)+i-first(i)) = s                     ! D_i
    end do
  end subroutine ldlt
  subroutine ldlt_solve(b)                     ! forward substitution, divide by D, back substitution
    complex(dp), intent(inout) :: b(n)
    integer :: i, j
    do i = 1, n
      do j = first(i), i-1
        b(i) = b(i) - env(ptr(i)+j-first(i))*b(j)
      end do
    end do
    do i = 1, n
      b(i) = b(i)/env(ptr(i)+i-first(i))
    end do
    do i = n, 1, -1
      do j = first(i), i-1
        b(j) = b(j) - env(ptr(i)+j-first(i))*b(i)
      end do
    end do
  end subroutine ldlt_solve
  real(dp) function kdisp(w, d)                ! dispersion relation w^2 = g k tanh kd, Newton's method
    real(dp), intent(in) :: w, d
    real(dp) :: k, f, fp
    integer :: it
    k = w*w/g; if (k*d < 1d0) k = k/sqrt(tanh(k*d))
    do it = 1, 50
      f = g*k*tanh(k*d) - w*w; fp = g*tanh(k*d) + g*k*d/cosh(k*d)**2
      k = k - f/fp
      if (abs(f) < 1d-14*w*w) exit
    end do
    kdisp = k
  end function kdisp
  real(dp) function ccg(k, d)                  ! C = c c_g, (9-4)
    real(dp), intent(in) :: k, d
    ccg = g/k*tanh(k*d)*0.5d0*(1d0+2d0*k*d/sinh(2d0*k*d))
  end function ccg
  subroutine walls(kn, cn)                     ! partially absorbing walls (9-14)
    real(dp), intent(in) :: kn(n), cn(n)
    integer :: e, a, c
    real(dp) :: Lseg
    complex(dp) :: v
    do e = 1, nwall
      if (alw(e) == 0d0) cycle
      a = iwall(1,e); c = iwall(2,e); Lseg = hypot(x(c)-x(a), y(c)-y(a))
      v = -ci*(kn(a)+kn(c))/2d0*alw(e)*(cn(a)+cn(c))/2d0*Lseg/6d0
      call addm(a, a, 2d0*v); call addm(c, c, 2d0*v); call addm(c, a, v)
    end do
  end subroutine walls
  subroutine semicircle(k0, C0, R0, theta, mm, rhs)   ! -[T] into env, {F} into rhs, (9-17)-(9-21)
    real(dp), intent(in) :: k0, C0, R0, theta
    integer, intent(in) :: mm
    complex(dp), intent(out) :: rhs(n)
    real(dp) :: gx(6), gw(6), Smat(narc+1,0:mm), ta, tc, tt, s
    complex(dp) :: Hm(0:mm), Dm(0:mm), bm(0:mm), v
    integer :: m, e, a, c, q, i, j
    gx = (/-0.9324695142d0,-0.6612093865d0,-0.2386191861d0,0.2386191861d0,0.6612093865d0,0.9324695142d0/)
    gw = (/0.1713244924d0,0.3607615730d0,0.4679139346d0,0.4679139346d0,0.3607615730d0,0.1713244924d0/)
    do m = 0, mm
      Hm(m) = cmplx(bessel_jn(m, k0*R0), bessel_yn(m, k0*R0), dp)       ! H_m^(1)(k R0)
    end do
    do m = 0, mm
      if (m == 0) then
        v = -cmplx(bessel_j1(k0*R0), bessel_y1(k0*R0), dp)                ! H_0' = -H_1
      else
        v = Hm(m-1) - m/(k0*R0)*Hm(m)                                     ! H_m'
      end if
      Dm(m) = C0*R0*k0*v/Hm(m)/merge(pi, pi/2d0, m==0)                    ! k H_m'/(N_m H_m), times C0 R0
      bm(m) = C0*R0*merge(2d0,4d0,m==0)*(ci**m)*cos(m*theta*pi/180d0)*k0*(-2d0*ci/(pi*k0*R0))/Hm(m)
    end do
    Smat = 0d0
    do e = 1, narc                                   ! S_im = int phi_i cos(m theta) d theta, 6-point Gauss
      a = iarc(1,e); c = iarc(2,e)
      ta = atan2(y(a), x(a)); tc = atan2(y(c), x(c))
      do q = 1, 6
        s = (gx(q)+1d0)/2d0; tt = ta + s*(tc-ta)
        do m = 0, mm
          Smat(a,m) = Smat(a,m) + (1d0-s)*cos(m*tt)*gw(q)/2d0*abs(tc-ta)
          Smat(c,m) = Smat(c,m) + s*cos(m*tt)*gw(q)/2d0*abs(tc-ta)
        end do
      end do
    end do
    do i = 1, narc+1
      do j = 1, i
        call addm(i, j, -sum(Dm*Smat(i,:)*Smat(j,:)))
      end do
    end do
    rhs = 0d0
    do i = 1, narc+1
      rhs(i) = sum(Smat(i,:)*bm)
    end do
  end subroutine semicircle
end module hf

program harbor_fem
  use hf
  implicit none
  integer, parameter :: mxg = 50
  integer :: iu, p, i, j, e, mm, nf, jf, ngauge, ifield, ig(mxg)
  real(dp) :: h0, R0, theta, tmin, tmax, klmin, klmax, lref, xg(mxg), yg(mxg)
  real(dp) :: w, k0, C0, T, kl, ke(3,3), area
  real(dp), allocatable :: kn(:), cn(:)
  complex(dp), allocatable :: rhs(:)
  character(len=200) :: mshfile, out, nmlfile
  namelist /fem/ mshfile, h0, R0, theta, tmin, tmax, klmin, klmax, lref, nf, ngauge, xg, yg, ifield, out
  mshfile = 'ex9_1.msh'; h0 = 0.2573d0; R0 = 0.2d0; theta = 90d0; tmin = 0d0; tmax = 0d0
  klmin = 0.2d0; klmax = 5d0; lref = 0.3212d0; nf = 241; ngauge = 1; xg = 0d0; yg = 0d0; yg(1) = -0.3212d0
  ifield = 0; out = 'fem'
  nmlfile = 'harbor_fem.nml'
  if (command_argument_count() >= 1) call get_command_argument(1, nmlfile)
  open(newunit=iu, file=trim(nmlfile), status='old'); read(iu, nml=fem); close(iu)
  call read_mesh(trim(mshfile))                    ! step 1
  allocate(kn(n), cn(n), rhs(n))
  call envelope                                    ! step 3
  print '(a,i7,a,i8,a,i10)', ' nodes', n, '  elements', nel, '  envelope', ptr(n+1)-1
  do j = 1, ngauge                                 ! nearest node to each gauge
    ig(j) = minloc((x-xg(j))**2+(y-yg(j))**2, 1)
  end do
  open(newunit=iu, file=trim(out)//'_R.txt')
  if (tmin > 0d0) then
    write(iu,'(a)') '# T (s), R at the gauges'
  else
    write(iu,'(a)') '# K*lref, R at the gauges'
  end if
  do jf = 1, nf
    if (tmin > 0d0) then
      T = tmin + (tmax-tmin)*(jf-1)/max(1,nf-1); w = 2d0*pi/T; k0 = kdisp(w, h0)
    else
      kl = klmin + (klmax-klmin)*(jf-1)/max(1,nf-1); k0 = kl/lref; w = sqrt(g*k0*tanh(k0*h0))
    end if
    C0 = ccg(k0, h0)
    do i = 1, n                                    ! k and C at every node
      kn(i) = kdisp(w, h(i)); cn(i) = ccg(kn(i), h(i))
    end do
    env = 0d0
    do e = 1, nel                                  ! step 2: element matrices, element averages of C and k^2 C
      call elem(e, sum(cn(tri(:,e)))/3d0, sum(kn(tri(:,e))**2*cn(tri(:,e)))/3d0, ke, area)
      do i = 1, 3
        do j = 1, i
          call addm(tri(i,e), tri(j,e), cmplx(ke(i,j),0d0,dp))
        end do
      end do
    end do
    call walls(kn, cn)                             ! (9-14)
    mm = int(k0*R0) + 15
    call semicircle(k0, C0, R0, theta, mm, rhs)    ! step 4
    call ldlt
    call ldlt_solve(rhs)
    if (tmin > 0d0) then
      write(iu,'(f10.3,50f11.5)') T, (abs(rhs(ig(j)))/2d0, j=1,ngauge)
    else
      write(iu,'(f10.5,50f11.5)') kl, (abs(rhs(ig(j)))/2d0, j=1,ngauge)
    end if
    if (jf == ifield) then
      open(newunit=p, file=trim(out)//'_field.txt')
      write(p,'(a)') '# x, y, |f|, arg(f)'
      do i = 1, n
        write(p,'(2f14.4,2f12.6)') x(i), y(i), abs(rhs(i)), atan2(aimag(rhs(i)), real(rhs(i)))
      end do
      close(p)
    end if
  end do
  close(iu)
  print '(a,i5,a)', ' finished ', nf, ' frequencies'
end program harbor_fem
