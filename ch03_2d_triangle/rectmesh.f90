! rectmesh.f90  矩形領域的三角形網格（節點由上而下、由左而右編號，如圖 E3-1(b)）
! 執行：rectmesh nx ny Lx Ly uleft uright 輸出檔
!   左右兩側為必要邊界（給定 uleft、uright），上下兩側為不透水（q = 0，不必輸入）
program rectmesh
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer :: nx, ny, r, cc, n, e, a, b, c, d
  real(dp) :: lx, ly, ul, ur
  character(len=100) :: s, fout
  call get_command_argument(1, s); read(s,*) nx
  call get_command_argument(2, s); read(s,*) ny
  call get_command_argument(3, s); read(s,*) lx
  call get_command_argument(4, s); read(s,*) ly
  call get_command_argument(5, s); read(s,*) ul
  call get_command_argument(6, s); read(s,*) ur
  call get_command_argument(7, fout)
  open(10, file=fout)
  write(10, '(a,i8)') 'NODES', (nx+1)*(ny+1)
  do r = 0, ny
    do cc = 0, nx
      n = r*(nx+1) + cc + 1
      write(10, '(i8,2es16.8)') n, cc*lx/nx, ly - r*ly/ny
    end do
  end do
  write(10, '(a,i8)') 'ELEMENTS', 2*nx*ny
  e = 0
  do r = 0, ny-1
    do cc = 0, nx-1
      a = r*(nx+1) + cc + 1; b = a + 1          ! a 左上、b 右上
      c = a + nx + 1;        d = c + 1          ! c 左下、d 右下
      e = e + 1; write(10, '(4i8)') e, a, c, d  ! 對角線 a-d
      e = e + 1; write(10, '(4i8)') e, a, d, b
    end do
  end do
  write(10, '(a,i8)') 'ESSENTIAL', 2*(ny+1)
  do r = 0, ny
    write(10, '(i8,es16.8)') r*(nx+1) + 1, ul
    write(10, '(i8,es16.8)') r*(nx+1) + nx + 1, ur
  end do
  close(10)
end program
