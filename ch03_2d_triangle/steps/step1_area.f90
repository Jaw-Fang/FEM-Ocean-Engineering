! step1_area.f90  步驟 1：讀入節點與元素，計算 b_i、c_i (3-10) 與元素面積
! 檢查：(a) 面積全為正（節點逆時針排列）；(b) 面積和 = 計算領域面積
! 執行：step1_area ../ex3_1.msh
program step1_area
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), allocatable :: xy(:,:)
  integer, allocatable :: conn(:,:)
  real(dp) :: b(3), c(3), area, total
  integer :: nn, ne, e, i, m, io
  character(len=200) :: fin, key
  call get_command_argument(1, fin)
  open(10, file=fin, status='old')
  do
    read(10, *, iostat=io) key
    if (io /= 0) exit
    if (key == 'NODES') then
      backspace(10); read(10,*) key, nn; allocate(xy(2,nn))
      do m = 1, nn; read(10,*) i, xy(:,i); end do
    else if (key == 'ELEMENTS') then
      backspace(10); read(10,*) key, ne; allocate(conn(3,ne))
      do m = 1, ne; read(10,*) e, conn(:,e); end do
    end if
  end do
  close(10)
  total = 0
  print '(a)', ' elem  nodes            b1     b2     b3     c1     c2     c3    area'
  do e = 1, ne
    call geom(conn(:,e), b, c, area)
    print '(i5,3i4,2x,6f7.2,f9.4)', e, conn(:,e), b, c, area
    total = total + area
  end do
  print '(a,f12.6)', ' total area =', total
contains
  subroutine geom(nd, b, c, area)
    integer, intent(in) :: nd(3)
    real(dp), intent(out) :: b(3), c(3), area
    real(dp) :: x(3), y(3)
    x = xy(1,nd); y = xy(2,nd)
    b = [y(2)-y(3), y(3)-y(1), y(1)-y(2)]
    c = [x(3)-x(2), x(1)-x(3), x(2)-x(1)]
    area = (b(1)*c(2) - b(2)*c(1)) / 2
  end subroutine
end program
