! step4_hybrid.f90 -- Step 4: the semicircle (Hankel series, hybrid element), constant depth: example 9-1
!   mesh file: n / x y h (n lines) / nel / i j k (nel lines, counter-clockwise)
!              narc / i j (semicircle segments) / nwall / i j alpha (wall segments)
! Adds to step 3: S_im (9-19), the matrix [T] and the load {F} (9-20), (9-21); first(i) = 1 for the semicircle nodes.
! Test: example 9-1 (h = h0 everywhere), R at the end of the harbour compared with the BEM (e1bem_R.txt).
! Compile: gfortran -O2 step4_hybrid.f90 -o step4      Run: step4 ex9_1a.msh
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
  real(dp) function ccg(k, d)                  ! C = c c_g, (9-4)
    real(dp), intent(in) :: k, d
    ccg = g/k*tanh(k*d)*0.5d0*(1d0+2d0*k*d/sinh(2d0*k*d))
  end function ccg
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

program step4
  use hf
  implicit none
  real(dp), parameter :: h0 = 0.2573d0, lref = 0.3212d0, theta = 90d0
  character(len=200) :: fname
  integer :: e, i, j, jk, ig, mm, im, nb, iu
  real(dp) :: ke(3,3), area, kl, k0, C0, R0, Rf, Rb, bem(2,600)
  complex(dp), allocatable :: rhs(:)
  real(dp), parameter :: klist(5) = (/1.0d0, 1.40d0, 2.0d0, 3.0d0, 4.0d0/)
  fname = 'ex9_1a.msh'
  if (command_argument_count() >= 1) call get_command_argument(1, fname)
  call read_mesh(trim(fname))
  allocate(rhs(n))
  R0 = hypot(x(iarc(1,1)), y(iarc(1,1)))
  ig = minloc(x**2 + (y+lref)**2, 1)                     ! node nearest to the end of the harbour
  open(newunit=iu, file='e1bem_R.txt', status='old'); read(iu,*); read(iu,*); nb = 0
  do
    read(iu,*,end=9) bem(:,nb+1); nb = nb + 1
  end do
9 close(iu)
  do jk = 1, size(klist) + 4
    do im = 1, 1
      if (jk <= size(klist)) then
        kl = klist(jk); k0 = kl/lref; mm = int(k0*R0) + 5       ! number of Hankel terms
      else
        kl = 4d0; k0 = kl/lref; mm = 2**(jk-size(klist)-1) - 1  ! M = 0, 1, 3, 7: convergence of the series
      end if
      C0 = ccg(k0, h0)
      call envelope
      do e = 1, nel
        call elem(e, C0, k0*k0*C0, ke, area)
        do i = 1, 3
          do j = 1, i
            call addm(tri(i,e), tri(j,e), cmplx(ke(i,j),0d0,dp))
          end do
        end do
      end do
      call semicircle(k0, C0, R0, theta, mm, rhs)
      call ldlt
      call ldlt_solve(rhs)
      Rf = abs(rhs(ig))/2d0
      Rb = bem(2, minloc(abs(bem(1,1:nb)-kl),1))
      print '(a,f6.3,a,i3,a,f10.5,a,f10.5,a,f7.3,a)', ' kl', kl, '  M', mm, '  R (FEM)', Rf, '  R (BEM)', Rb, &
            '  diff', 100d0*(Rf-Rb)/Rb, ' %'
    end do
  end do
end program step4
