! step3_closed.f90 -- Step 3: envelope storage, assembly and the LDL^T solver, tested on a closed channel
!   mesh file: n / x y h (n lines) / nel / i j k (nel lines, counter-clockwise)
!              narc / i j (semicircle segments) / nwall / i j alpha (wall segments)
! Test: channel 0 < x < L, 0 < y < B, constant depth, walls everywhere; df/dx = -1 is prescribed at x = 0.
!   exact solution f = -cos k(L-x) / (k sin kL)
! Second test: the end x = L absorbs, C df/dn = i alpha k C f with alpha = 1 (9-14): f = (i/k) exp(ikx), |f| = 1/k
! The structured mesh is made here; nodes are numbered across the channel (y first) or along it (x first).
! Compile: gfortran -O2 step3_closed.f90 -o step3      Run: step3
module hf
  implicit none
  integer, parameter :: dp = kind(1d0)
  real(dp), parameter :: pi = 3.14159265358979324d0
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
  subroutine channel(L, B, nx, ny, yfirst)     ! structured mesh of the channel, two triangles per cell
    real(dp), intent(in) :: L, B
    integer, intent(in) :: nx, ny
    logical, intent(in) :: yfirst
    integer :: i, j, e, id(0:nx,0:ny)
    if (allocated(x)) deallocate(x, y, h, tri)
    n = (nx+1)*(ny+1); nel = 2*nx*ny; allocate(x(n), y(n), h(n), tri(3,nel))
    do i = 0, nx
      do j = 0, ny
        if (yfirst) then
          id(i,j) = i*(ny+1) + j + 1
        else
          id(i,j) = j*(nx+1) + i + 1
        end if
        x(id(i,j)) = L*i/nx; y(id(i,j)) = B*j/ny; h(id(i,j)) = 1d0
      end do
    end do
    e = 0
    do i = 0, nx-1
      do j = 0, ny-1
        e = e + 1; tri(:,e) = (/id(i,j), id(i+1,j), id(i+1,j+1)/)
        e = e + 1; tri(:,e) = (/id(i,j), id(i+1,j+1), id(i,j+1)/)
      end do
    end do
  end subroutine channel
end module hf

program step3
  use hf
  implicit none
  real(dp), parameter :: L = 10d0, B = 2d0, k = 0.2d0           ! kL = 2
  integer :: e, i, j, nx, ny, iy, ir
  real(dp) :: ke(3,3), area, err, ds
  complex(dp), allocatable :: rhs(:)
  logical :: yf
  do iy = 1, 2
    yf = (iy == 1)
    do ir = 1, 3
      nx = 20*2**(ir-1); ny = nx/5
      call channel(L, B, nx, ny, yf)
      call envelope
      do e = 1, nel                                   ! assembly: lower triangle only
        call elem(e, 1d0, k*k, ke, area)
        do i = 1, 3
          do j = 1, i
            call addm(tri(i,e), tri(j,e), cmplx(ke(i,j),0d0,dp))
          end do
        end do
      end do
      allocate(rhs(n)); rhs = 0d0; ds = B/ny           ! boundary term: C df/dn = 1 on x = 0
      do i = 1, n
        if (x(i) == 0d0) rhs(i) = merge(ds/2d0, ds, y(i) == 0d0 .or. y(i) == B)
      end do
      call ldlt
      call ldlt_solve(rhs)
      err = maxval(abs(rhs + cos(k*(L-x))/(k*sin(k*L))))
      print '(a,l2,a,i4,a,i3,a,i6,a,i8,a,es10.3,a,f9.5)', ' y first', yf, '  nx', nx, '  ny', ny, '  nodes', n, &
            '  envelope', ptr(n+1)-1, '  max error', err, '  f(0) =', real(rhs(minloc(x+y,1)))
      deallocate(rhs)
    end do
  end do
  print '(a,f9.5)', ' exact f(0) =', -cos(k*L)/(k*sin(k*L))
  ! ---- second test: absorbing end (alpha = 1) at x = L
  do ir = 1, 3
    nx = 20*2**(ir-1); ny = nx/5
    call channel(L, B, nx, ny, .true.)
    call envelope
    do e = 1, nel
      call elem(e, 1d0, k*k, ke, area)
      do i = 1, 3
        do j = 1, i
          call addm(tri(i,e), tri(j,e), cmplx(ke(i,j),0d0,dp))
        end do
      end do
    end do
    ds = B/ny
    do i = 1, n                                       ! (9-14) on the segments of x = L, alpha = 1, C = 1
      do j = 1, n
        if (x(i) == L .and. x(j) == L .and. abs(y(j)-y(i)-ds) < 1d-9) then
          call addm(i, i, -2d0*ci*k*ds/6d0); call addm(j, j, -2d0*ci*k*ds/6d0); call addm(j, i, -ci*k*ds/6d0)
        end if
      end do
    end do
    allocate(rhs(n)); rhs = 0d0
    do i = 1, n
      if (x(i) == 0d0) rhs(i) = merge(ds/2d0, ds, y(i) == 0d0 .or. y(i) == B)
    end do
    call ldlt
    call ldlt_solve(rhs)
    err = maxval(abs(rhs - ci/k*exp(ci*k*x)))
    print '(a,i4,a,f9.5,a,f9.5,a,es10.3)', ' absorbing end: nx', nx, '  min |f|', minval(abs(rhs)), '  max |f|', &
          maxval(abs(rhs)), '  max error', err
    deallocate(rhs)
  end do
  print '(a,f9.5)', ' exact |f| = 1/k =', 1d0/k
end program step3
