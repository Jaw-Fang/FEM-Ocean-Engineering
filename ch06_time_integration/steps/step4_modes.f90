! step4_modes.f90  步驟 4（波動方程式）：模態與數值頻率 (6-28)
! 封閉水池的模態 v_i = cos(j pi x_i / L) 正好是 [K] v = omega_h^2 [M] v 的解，
! 檢查：(a) 以 (6-30) 式的 omega_h 代入，max |K v - omega_h^2 M v| 應為捨入誤差；
!       (b) 最高模態 j = n 的 omega_h 得到中央差分法的 Courant 數上限
!           Cr_max = 2 c / (omega_max dx)，(6-30) 式
program step4_modes
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), parameter :: pi = acos(-1.0_dp), L = 1000, c = sqrt(9.81_dp*10)
  integer, parameter :: n = 20
  real(dp) :: dx, MM(n+1,n+1), KM(n+1,n+1), Me(2,2), Ke(2,2), v(n+1), w2, res, kdx
  integer :: mass, e, j, i
  character(len=10) :: name(0:2) = ['consistent', 'lumped    ', 'average   ']
  dx = L/n
  Ke = c**2/dx*reshape([1, -1, -1, 1], [2,2])
  do mass = 0, 2
    select case (mass)
    case (0); Me = dx/6*reshape([2, 1, 1, 2], [2,2])
    case (1); Me = dx/2*reshape([1, 0, 0, 1], [2,2])
    case default; Me = dx/12*reshape([5, 1, 1, 5], [2,2])
    end select
    MM = 0; KM = 0
    do e = 1, n
      MM(e:e+1,e:e+1) = MM(e:e+1,e:e+1) + Me
      KM(e:e+1,e:e+1) = KM(e:e+1,e:e+1) + Ke
    end do
    res = 0
    do j = 1, n
      kdx = j*pi*dx/L
      v = [(cos(j*pi*(i-1)*dx/L), i = 1, n+1)]
      w2 = wh2(mass, kdx)
      res = max(res, maxval(abs(matmul(KM, v) - w2*matmul(MM, v))) &
                     / maxval(abs(matmul(KM, v))))
    end do
    w2 = wh2(mass, pi)
    print '(1x,a,a,es10.2,a,f8.4,a,f8.5)', name(mass), '  max residual =', res, &
          '   T1/T1exact =', (pi*c/L)/sqrt(wh2(mass, pi*dx/L)), &
          '   Cr_max =', 2*c/(sqrt(w2)*dx)
  end do
contains
  real(dp) function wh2(mass, kdx)          ! (6-28)
    integer, intent(in) :: mass
    real(dp), intent(in) :: kdx
    select case (mass)
    case (0); wh2 = 6*c**2/dx**2*(1 - cos(kdx))/(2 + cos(kdx))
    case (1); wh2 = 2*c**2/dx**2*(1 - cos(kdx))
    case default; wh2 = 12*c**2/dx**2*(1 - cos(kdx))/(5 + cos(kdx))
    end select
  end function
end program
