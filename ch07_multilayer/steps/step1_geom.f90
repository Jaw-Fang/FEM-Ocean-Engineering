!=======================================================================
!  step1_geom.f90 -- Chapter 7, step 1: read the mesh and compute the element data
!  checks: element orientation, sum of lumped masses = area, b and c of (7-20)
!          (sum b = sum c = 0; sum b*x = sum c*y = 1; sum b*y = sum c*x = 0 in every element)
!  compile: gfortran -O2 step1_geom.f90 -o step1      run: step1 mesh_ex1_channel.txt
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
end module fem

program step1
  use fem
  implicit none
  character(len=200) :: meshfile
  integer :: ie, nb(0:7), i
  real(dp) :: e1, e2, e3
  meshfile = 'mesh_ex1_channel.txt'
  if (command_argument_count() >= 1) call get_command_argument(1, meshfile)
  call read_mesh(trim(meshfile))
  call geometry()                                 ! stops if an element is clockwise
  print '(a,i6,a,i6)', ' nodes', nn, '   elements', ne
  print '(a,es16.8,a,es16.8)', ' sum of element areas', sum(ar), '   sum of lumped masses', sum(ml)
  e1 = 0; e2 = 0; e3 = 0
  do ie = 1, ne
    e1 = max(e1, abs(sum(bb(:,ie))), abs(sum(cc(:,ie))))
    e2 = max(e2, abs(sum(bb(:,ie)*xn(el(:,ie)))-1), abs(sum(cc(:,ie)*yn(el(:,ie)))-1))
    e3 = max(e3, abs(sum(bb(:,ie)*yn(el(:,ie)))), abs(sum(cc(:,ie)*xn(el(:,ie)))))
  end do
  print '(a,3es10.2)', ' max |sum b|,|sum c| ; |sum b x - 1|,|sum c y - 1| ; |sum b y|,|sum c x| :', e1, e2, e3
  nb = 0
  do i = 1, nn; nb(code(i)) = nb(code(i)) + 1; end do
  print '(a,8i5)', ' nodes with code 0..7:', nb
end program step1
