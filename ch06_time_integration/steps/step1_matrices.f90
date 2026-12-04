! step1_matrices.f90  步驟 1：[C]、[K] 與顯式法的穩定限制
! 檢查：(a) [C] 所有元素和 = c L；(b) [K] 每列的和 = 0；
!       (c) [C]^-1 [K] 的最大特徵值（冪次法）與理論值比較，dt_max = 2 / lambda_max
!   理論值（內部節點 j = 1..n-1）：集中質量 (4k/(c h^2)) sin^2(j pi h/2)
!                                   一致質量 (6k/(c h^2)) (1 - cos j pi h)/(2 + cos j pi h)
program step1_matrices
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), parameter :: pi = acos(-1.0_dp), c = 1, k = 1
  integer, parameter :: n = 10, m = n - 1          ! 內部節點數
  real(dp) :: h, CM(n+1,n+1), KM(n+1,n+1), v(m), w(m), lam, th
  integer :: e, lump, it
  h = 1.0_dp/n
  do lump = 0, 1
    CM = 0; KM = 0
    do e = 1, n
      if (lump == 1) then
        CM(e,e) = CM(e,e) + c*h/2; CM(e+1,e+1) = CM(e+1,e+1) + c*h/2
      else
        CM(e:e+1,e:e+1) = CM(e:e+1,e:e+1) + c*h/6*reshape([2, 1, 1, 2], [2,2])
      end if
      KM(e:e+1,e:e+1) = KM(e:e+1,e:e+1) + k/h*reshape([1, -1, -1, 1], [2,2])
    end do
    print '(a,i2,a,f10.6,a,es10.2)', ' lump=', lump, '  sum C =', sum(CM), &
          '  max |row sum K| =', maxval(abs(sum(KM, 2)))
    v = [(merge(1.0_dp, -1.0_dp, mod(e,2) == 0) + 0.01_dp*e, e = 1, m)]
    do it = 1, 2000                                 ! 冪次法：w = C^-1 K v
      call gauss(m, CM(2:n,2:n), matmul(KM(2:n,2:n), v), w)
      lam = sqrt(sum(w**2)/sum(v**2)); v = w/sqrt(sum(w**2))
    end do
    th = (n-1)*pi*h
    if (lump == 1) then
      print '(a,f10.3,a,f10.3,a,f9.6)', '   lambda_max =', lam, &
            '   theory =', 4*k/(c*h*h)*sin(th/2)**2, '   dt_max =', 2/lam
    else
      print '(a,f10.3,a,f10.3,a,f9.6)', '   lambda_max =', lam, '   theory =', &
            6*k/(c*h*h)*(1 - cos(th))/(2 + cos(th)), '   dt_max =', 2/lam
    end if
  end do
contains
  subroutine gauss(m, A, b, xs)
    integer, intent(in) :: m
    real(dp), intent(in) :: A(m,m), b(m)
    real(dp), intent(out) :: xs(m)
    real(dp) :: a2(m,m), b2(m), q
    integer :: i, kk
    a2 = A; b2 = b
    do kk = 1, m-1
      do i = kk+1, m
        q = a2(i,kk)/a2(kk,kk)
        a2(i,kk:m) = a2(i,kk:m) - q*a2(kk,kk:m)
        b2(i) = b2(i) - q*b2(kk)
      end do
    end do
    do i = m, 1, -1
      xs(i) = (b2(i) - sum(a2(i,i+1:m)*xs(i+1:m))) / a2(i,i)
    end do
  end subroutine
end program
