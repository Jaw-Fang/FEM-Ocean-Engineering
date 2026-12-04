! step1_mesh.f90 -- Step 1: read the mesh file and check it
!   mesh file: n / x y h (n lines) / nel / i j k (nel lines, counter-clockwise)
!              narc / i j (semicircle segments) / nwall / i j alpha (wall segments)
! Checks: element orientation (all areas > 0), total area, length of the semicircle and of the walls.
! Compile: gfortran -O2 step1_mesh.f90 -o step1      Run: step1 ex9_1a.msh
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
end module hf

program step1
  use hf
  implicit none
  character(len=200) :: fname
  integer :: e, nneg
  real(dp) :: A2, area, amin, amax, larc, lwall, R0
  fname = 'ex9_1a.msh'
  if (command_argument_count() >= 1) call get_command_argument(1, fname)
  call read_mesh(trim(fname))
  print '(a,i7,a,i7,a,i5,a,i5)', ' nodes', n, '  elements', nel, '  semicircle segments', narc, '  wall segments', nwall
  area = 0d0; amin = huge(1d0); amax = 0d0; nneg = 0
  do e = 1, nel
    A2 = (x(tri(2,e))-x(tri(1,e)))*(y(tri(3,e))-y(tri(1,e))) - (x(tri(3,e))-x(tri(1,e)))*(y(tri(2,e))-y(tri(1,e)))
    if (A2 <= 0d0) nneg = nneg + 1
    area = area + A2/2d0; amin = min(amin, A2/2d0); amax = max(amax, A2/2d0)
  end do
  print '(a,i6)', ' elements with area <= 0 (clockwise):', nneg
  print '(a,es14.6,a,2es11.3)', ' total area', area, '   min/max element area', amin, amax
  R0 = hypot(x(iarc(1,1)), y(iarc(1,1)))
  larc = sum(hypot(x(iarc(2,:))-x(iarc(1,:)), y(iarc(2,:))-y(iarc(1,:))))
  lwall = sum(hypot(x(iwall(2,:))-x(iwall(1,:)), y(iwall(2,:))-y(iwall(1,:))))
  print '(a,f10.6,a,f10.6,a,f10.6)', ' R0 =', R0, '   semicircle length', larc, '   pi*R0 =', pi*R0
  print '(a,f10.6)', ' wall length', lwall
  print '(a,i6,a,i6)', ' semicircle nodes: max node number', maxval(iarc), '   (should be narc+1 =', narc+1
end program step1
