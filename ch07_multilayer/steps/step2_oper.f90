!=======================================================================
!  step2_oper.f90 -- Chapter 7, step 2: element-by-element products with M, Mtilde and N (7-21), (7-27)
!  No global matrix is formed: r = M q is accumulated element by element.
!  checks (exact for linear fields):  M 1 = lumped mass;  sum(M x) = int x dA;  Mtilde 1 = lumped mass;
!          N(x, y) = 2 * lumped mass  (int Phi div(x,y) dA);  N(1, 1) = 0
!  compile: gfortran -O2 step2_oper.f90 -o step2      run: step2 mesh_ex4_harbour.txt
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
end module fem

program step2
  use fem
  implicit none
  character(len=200) :: meshfile
  real(dp), allocatable :: one(:), r(:)
  real(dp) :: ixa
  integer :: ie
  meshfile = 'mesh_ex1_channel.txt'
  if (command_argument_count() >= 1) call get_command_argument(1, meshfile)
  call read_mesh(trim(meshfile)); call geometry()
  allocate(one(nn), r(nn)); one = 1; e = 0.9_dp
  call mass(one, r);  print '(a,es10.2)', ' max |M 1 - lumped|          :', maxval(abs(r-ml))
  call mtil(one, r);  print '(a,es10.2)', ' max |Mtilde 1 - lumped|     :', maxval(abs(r-ml))
  call mass(xn, r)
  ixa = 0
  do ie = 1, ne; ixa = ixa + ar(ie)*sum(xn(el(:,ie)))/3; end do
  print '(a,2es18.10)', ' sum(M x), int x dA          :', sum(r), ixa
  call nmat(xn, yn, r); print '(a,es10.2)', ' max |N(x,y) - 2 lumped|     :', maxval(abs(r-2*ml))
  call nmat(one, one, r); print '(a,es10.2)', ' max |N(1,1)|                :', maxval(abs(r))
end program step2
