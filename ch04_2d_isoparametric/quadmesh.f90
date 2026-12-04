! quadmesh.f90  正方形或矩形領域的四邊形網格（4 或 8 節點），四周 u = 0
! 執行：quadmesh nx ny Lx Ly npe k b f 輸出檔
!   節點先排角點格（(nx+1)(ny+1) 個，由下而上、由左而右），8 節點時再加邊中點
program quadmesh
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer :: nx, ny, npe, i, j, e, nc, nh, nv, n, c(4), mid(4)
  real(dp) :: lx, ly, ck, cb, cf, hx, hy
  character(len=100) :: s, fout
  logical, allocatable :: bnd(:)
  call get_command_argument(1, s); read(s,*) nx
  call get_command_argument(2, s); read(s,*) ny
  call get_command_argument(3, s); read(s,*) lx
  call get_command_argument(4, s); read(s,*) ly
  call get_command_argument(5, s); read(s,*) npe
  call get_command_argument(6, s); read(s,*) ck
  call get_command_argument(7, s); read(s,*) cb
  call get_command_argument(8, s); read(s,*) cf
  call get_command_argument(9, fout)
  hx = lx/nx; hy = ly/ny
  nc = (nx+1)*(ny+1)                  ! 角點格
  nh = nx*(ny+1)                      ! 水平邊的中點
  nv = (nx+1)*ny                      ! 垂直邊的中點
  n = nc; if (npe == 8) n = nc + nh + nv
  allocate(bnd(n)); bnd = .false.
  open(10, file=fout)
  write(10, '(a,i8)') 'NODES', n
  do j = 0, ny
    do i = 0, nx
      write(10, '(i8,2es16.8)') j*(nx+1)+i+1, i*hx, j*hy
      bnd(j*(nx+1)+i+1) = (i == 0 .or. i == nx .or. j == 0 .or. j == ny)
    end do
  end do
  if (npe == 8) then
    do j = 0, ny
      do i = 0, nx-1
        write(10, '(i8,2es16.8)') nc + j*nx+i+1, (i+0.5_dp)*hx, j*hy
        bnd(nc + j*nx+i+1) = (j == 0 .or. j == ny)
      end do
    end do
    do j = 0, ny-1
      do i = 0, nx
        write(10, '(i8,2es16.8)') nc + nh + j*(nx+1)+i+1, i*hx, (j+0.5_dp)*hy
        bnd(nc + nh + j*(nx+1)+i+1) = (i == 0 .or. i == nx)
      end do
    end do
  end if
  write(10, '(a,2i8)') 'ELEMENTS', nx*ny, npe
  e = 0
  do j = 0, ny-1
    do i = 0, nx-1
      e = e + 1
      c = [j*(nx+1)+i+1, j*(nx+1)+i+2, (j+1)*(nx+1)+i+2, (j+1)*(nx+1)+i+1]
      if (npe == 4) then
        write(10, '(5i8)') e, c
      else
        mid = [nc + j*nx+i+1, nc + nh + j*(nx+1)+i+2, &
               nc + (j+1)*nx+i+1, nc + nh + j*(nx+1)+i+1]
        write(10, '(9i8)') e, c, mid
      end if
    end do
  end do
  write(10, '(a)') 'COEF'
  write(10, '(3es16.8)') ck, cb, cf
  write(10, '(a,i8)') 'ESSENTIAL', count(bnd)
  do i = 1, n
    if (bnd(i)) write(10, '(i8,a)') i, '  0.0'
  end do
  close(10)
end program
