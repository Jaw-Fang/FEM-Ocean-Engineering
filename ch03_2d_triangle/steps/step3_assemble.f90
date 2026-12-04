! step3_assemble.f90  步驟 3：累加成整個問題的勁度矩陣（例 3.1，與 (3-43) 式比較）
! 檢查：(a) 與 (3-43) 式相同；(b) 每列的和為零；(c) 對稱
! 執行：step3_assemble ../ex3_1.msh
program step3_assemble
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), allocatable :: xy(:,:), K(:,:)
  integer, allocatable :: conn(:,:)
  real(dp) :: b(3), c(3), area, ke(3,3)
  integer :: nn, ne, e, i, j, m, io, nd(3)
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
  allocate(K(nn,nn)); K = 0
  do e = 1, ne
    nd = conn(:,e)
    b = [xy(2,nd(2))-xy(2,nd(3)), xy(2,nd(3))-xy(2,nd(1)), xy(2,nd(1))-xy(2,nd(2))]
    c = [xy(1,nd(3))-xy(1,nd(2)), xy(1,nd(1))-xy(1,nd(3)), xy(1,nd(2))-xy(1,nd(1))]
    area = (b(1)*c(2) - b(2)*c(1)) / 2
    do i = 1, 3
      do j = 1, 3
        ke(i,j) = (b(i)*b(j) + c(i)*c(j)) / (4*area)
      end do
    end do
    K(nd,nd) = K(nd,nd) + ke          ! 依節點號碼累加
  end do
  do i = 1, nn
    print '(9f7.3)', K(i,:)
  end do
  print '(a,es10.2)', ' max |row sum|  =', maxval(abs(sum(K, dim=2)))
  print '(a,es10.2)', ' max |K - K^T|  =', maxval(abs(K - transpose(K)))
end program
