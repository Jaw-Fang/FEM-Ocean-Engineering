! step2_elem.f90 -- Step 2: element matrices (9-13) and their checks
!   mesh file: n / x y h (n lines) / nel / i j k (nel lines, counter-clockwise)
!              narc / i j (semicircle segments) / nwall / i j alpha (wall segments)
! Checks: rows of the stiffness part sum to 0; f = x gives int|grad f|^2 dA = area; mass part sums to the area.
! Compile: gfortran -O2 step2_elem.f90 -o step2      Run: step2 ex9_1a.msh
module hf
  implicit none
  integer, parameter :: dp = kind(1d0)
  real(dp), parameter :: pi = 3.14159265358979324d0
  integer :: n, nel, narc, nwall
  real(dp), allocatable :: x(:), y(:), h(:), alw(:)
  integer, allocatable :: tri(:,:), iarc(:,:), iwall(:,:)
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
end module hf

program step2
  use hf
  implicit none
  character(len=200) :: fname
  integer :: e
  real(dp) :: ks(3,3), km(3,3), area, atot, rowmax, fx(3), fy(3), qK, qM, qMx
  fname = 'ex9_1a.msh'
  if (command_argument_count() >= 1) call get_command_argument(1, fname)
  call read_mesh(trim(fname))
  atot = 0d0; rowmax = 0d0; qK = 0d0; qM = 0d0; qMx = 0d0
  do e = 1, nel
    call elem(e, 1d0, 0d0, ks, area)     ! stiffness part only (C = 1, k = 0)
    call elem(e, 0d0, -1d0, km, area)    ! mass part only: (A/12)(1+delta_ij)
    atot = atot + area
    rowmax = max(rowmax, maxval(abs(sum(ks, dim=2))))     ! f = 1 has no gradient: rows sum to 0
    fx = x(tri(:,e)); fy = y(tri(:,e))
    qK = qK + dot_product(fx, matmul(ks, fx))             ! f = x: int grad f . grad f dA = area
    qM = qM + sum(km)                                      ! f = w = 1: int 1 dA = area
    qMx = qMx + dot_product(fy, sum(km, dim=2))            ! f = y, w = 1: int y dA
  end do
  print '(a,es10.2)', ' max |row sum| of the stiffness matrix (should be 0):', rowmax
  print '(a,3es16.8)', ' area, f=x in [K], 1 in [M]:', atot, qK, qM
  print '(a,es16.8)', ' int y dA =', qMx
end program step2
