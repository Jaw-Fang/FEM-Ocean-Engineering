! harbor_bem.f90 -- harbour oscillation in constant depth by the boundary element method
!
! Straight coast y = 0, open sea y > 0, harbour below the coast.  Unknown f(x,y) = eta/A_i.
! Harbour (region II): Helmholtz equation, Weber fundamental solution G = (i/4) H0(Kr),
!   constant elements, collocation at the element centres:
!   (1/2) f_j + sum_e f_e int dG/dn ds = sum_e (df/dn)_e int G ds
! Sea (region I): f = f_i + f_r + f_s, the scattered wave from the half-plane Green function
!   f_s(x_j) = -(i/2) int_mouth H0(K|x - x_j|) (df/dn) ds        (n = +y on the mouth)
! Matching at the mouth: f = f_i + f_r + f_s;  walls: df/dn = 0 (or i alpha K f, partial absorption)
! Amplification factor  R = |f| / 2  (relative to the standing wave on the straight coast).
!
! Input : namelist &bem in the file given on the command line (default harbor_bem.nml)
! Output: <out>_R.txt   (K*lref, R at each gauge)
! Compile: gfortran -O2 harbor_bem.f90 -o harbor_bem
module hb
  implicit none
  integer, parameter :: dp = kind(1d0)
  complex(dp), parameter :: ci = (0d0,1d0)
  real(dp), parameter :: pi = 3.14159265358979324d0
contains
  complex(dp) function h0(x)
    real(dp), intent(in) :: x
    h0 = cmplx(bessel_j0(x), bessel_y0(x), dp)
  end function h0
  complex(dp) function h1(x)
    real(dp), intent(in) :: x
    h1 = cmplx(bessel_j1(x), bessel_y1(x), dp)
  end function h1
  subroutine gauss(n, t, w)                       ! Gauss-Legendre points on (-1,1)
    integer, intent(in) :: n
    real(dp), intent(out) :: t(n), w(n)
    integer :: i, j, it
    real(dp) :: z, p1, p2, p3, pp
    do i = 1, n
      z = cos(pi*(i-0.25d0)/(n+0.5d0))
      do it = 1, 100
        p1 = 1d0; p2 = 0d0
        do j = 1, n
          p3 = p2; p2 = p1; p1 = ((2*j-1)*z*p2-(j-1)*p3)/j
        end do
        pp = n*(z*p1-p2)/(z*z-1d0)
        z = z - p1/pp
        if (abs(p1/pp) < 1d-15) exit
      end do
      t(i) = -z; w(i) = 2d0/((1d0-z*z)*pp*pp)
    end do
  end subroutine gauss
  subroutine cgesolve(n, a, b)                    ! complex Gauss elimination with partial pivoting
    integer, intent(in) :: n
    complex(dp), intent(inout) :: a(n,n), b(n)
    integer :: i, k, p
    complex(dp) :: t, row(n)
    do k = 1, n
      p = k - 1 + maxloc(abs(a(k:n,k)), 1)
      if (p /= k) then
        row = a(k,:); a(k,:) = a(p,:); a(p,:) = row
        t = b(k); b(k) = b(p); b(p) = t
      end if
      do i = k+1, n
        t = a(i,k)/a(k,k)
        a(i,k+1:n) = a(i,k+1:n) - t*a(k,k+1:n)
        b(i) = b(i) - t*b(k)
      end do
    end do
    do i = n, 1, -1
      b(i) = (b(i) - sum(a(i,i+1:n)*b(i+1:n)))/a(i,i)
    end do
  end subroutine cgesolve
end module hb

program harbor_bem
  use hb
  implicit none
  integer, parameter :: mxv = 200, mxg = 50, ng = 12
  integer :: nvert, ngauge, nk, i, j, e, ne, nm, n, iv, ns, m, ik, iu, ig
  real(dp) :: xv(mxv), yv(mxv), ds, klmin, klmax, lref, theta, xg(mxg), yg(mxg), alpha(mxv)
  real(dp) :: tg(ng), wg(ng), K, kl, s, xs, ys, r, dx, dy, L, nx, ny, wq
  real(dp), allocatable :: x0(:), y0(:), x1(:), y1(:), xc(:), yc(:), el(:), al(:)
  integer, allocatable :: imouth(:)
  complex(dp), allocatable :: Gm(:,:), Hm(:,:), A(:,:), rhs(:)
  complex(dp) :: fg(mxg), sg, sh
  character(len=200) :: out, nmlfile
  namelist /bem/ nvert, xv, yv, alpha, ds, klmin, klmax, nk, lref, theta, ngauge, xg, yg, out
  ! defaults: rectangular harbour of Ippen and Goda (1963)
  nvert = 4; xv = 0d0; yv = 0d0; alpha = 0d0
  xv(1:4) = (/-0.03025d0, -0.03025d0, 0.03025d0, 0.03025d0/)
  yv(1:4) = (/0d0, -0.3212d0, -0.3212d0, 0d0/)
  ds = 0.005d0; klmin = 0.2d0; klmax = 5d0; nk = 241; lref = 0.3212d0; theta = 90d0
  ngauge = 1; xg = 0d0; yg = 0d0; yg(1) = -0.3212d0; out = 'bem'
  nmlfile = 'harbor_bem.nml'
  if (command_argument_count() >= 1) call get_command_argument(1, nmlfile)
  open(newunit=iu, file=trim(nmlfile), status='old'); read(iu, nml=bem); close(iu)
  call gauss(ng, tg, wg)
  ! ---- elements: harbour boundary xv(1)..xv(nvert) (left mouth corner -> right mouth corner),
  !      then the mouth from the right corner back to the left corner (counter-clockwise, interior on the left)
  ne = 0
  do iv = 1, nvert
    j = iv + 1; if (iv == nvert) j = 1
    ne = ne + max(1, ceiling(hypot(xv(j)-xv(iv), yv(j)-yv(iv))/ds))
  end do
  allocate(x0(ne), y0(ne), x1(ne), y1(ne), xc(ne), yc(ne), el(ne), al(ne), imouth(ne))
  e = 0; nm = 0
  do iv = 1, nvert
    j = iv + 1; if (iv == nvert) j = 1
    ns = max(1, ceiling(hypot(xv(j)-xv(iv), yv(j)-yv(iv))/ds))
    do i = 1, ns
      e = e + 1
      x0(e) = xv(iv) + (xv(j)-xv(iv))*(i-1)/ns; y0(e) = yv(iv) + (yv(j)-yv(iv))*(i-1)/ns
      x1(e) = xv(iv) + (xv(j)-xv(iv))*i/ns;     y1(e) = yv(iv) + (yv(j)-yv(iv))*i/ns
      imouth(e) = 0; al(e) = alpha(iv)
      if (iv == nvert) then
        nm = nm + 1; imouth(e) = nm; al(e) = 0d0
      end if
    end do
  end do
  xc = (x0+x1)/2; yc = (y0+y1)/2; el = hypot(x1-x0, y1-y0)
  n = ne + nm
  allocate(Gm(ne,ne), Hm(ne,ne), A(n,n), rhs(n))
  open(newunit=iu, file=trim(out)//'_R.txt')
  write(iu,'(a,i5,a,i4)') '# elements', ne, '  mouth elements', nm
  write(iu,'(a)') '# K*lref, R at the gauges'
  do ik = 1, nk
    kl = klmin + (klmax-klmin)*(ik-1)/max(1,nk-1); K = kl/lref
    ! ---- element integrals
    do j = 1, ne
      do e = 1, ne
        dx = x1(e)-x0(e); dy = y1(e)-y0(e); L = el(e); nx = dy/L; ny = -dx/L
        if (e == j) then                          ! log singularity: s = (L/2) t^2 on each half
          sg = 0d0
          do i = 1, ng
            s = (tg(i)+1d0)/2d0
            sg = sg + 2d0*(ci/4d0)*h0(K*s*s*L/2d0)*2d0*s*(L/2d0)*wg(i)/2d0
          end do
          Gm(j,e) = sg; Hm(j,e) = 0.5d0
        else
          sg = 0d0; sh = 0d0
          do i = 1, ng
            xs = x0(e) + (tg(i)+1d0)/2d0*dx; ys = y0(e) + (tg(i)+1d0)/2d0*dy
            r = hypot(xs-xc(j), ys-yc(j))
            sg = sg + (ci/4d0)*h0(K*r)*wg(i)*L/2d0
            sh = sh - (ci/4d0)*K*h1(K*r)*((xs-xc(j))*nx+(ys-yc(j))*ny)/r*wg(i)*L/2d0
          end do
          Gm(j,e) = sg; Hm(j,e) = sh
        end if
      end do
    end do
    ! ---- system: unknowns f_e (e = 1..ne), q_m = df/dn on the mouth (m = 1..nm)
    A = 0d0; rhs = 0d0
    do j = 1, ne
      do e = 1, ne
        A(j,e) = Hm(j,e) - Gm(j,e)*ci*al(e)*K      ! walls: df/dn = i alpha K f
        if (imouth(e) > 0) then
          A(j,e) = Hm(j,e); A(j,ne+imouth(e)) = -Gm(j,e)
        end if
      end do
    end do
    do j = 1, ne
      if (imouth(j) == 0) cycle
      i = ne + imouth(j)
      A(i,j) = 1d0
      do e = 1, ne
        if (imouth(e) == 0) cycle
        if (e == j) then
          sg = 0d0
          do m = 1, ng
            s = (tg(m)+1d0)/2d0
            sg = sg + 2d0*h0(K*s*s*el(e)/2d0)*2d0*s*(el(e)/2d0)*wg(m)/2d0
          end do
        else
          sg = 0d0
          do m = 1, ng
            xs = x0(e) + (tg(m)+1d0)/2d0*(x1(e)-x0(e))
            sg = sg + h0(K*abs(xs-xc(j)))*wg(m)*el(e)/2d0
          end do
        end if
        A(i,ne+imouth(e)) = ci/2d0*sg
      end do
      rhs(i) = 2d0*exp(ci*K*xc(j)*cos(theta*pi/180d0))   ! f_i + f_r on the coast line
    end do
    call cgesolve(n, A, rhs)
    ! ---- gauges: value of the nearest element if on the boundary, otherwise the interior formula
    do ig = 1, ngauge
      i = minloc(hypot(xc-xg(ig), yc-yg(ig)), 1)
      if (hypot(xc(i)-xg(ig), yc(i)-yg(ig)) <= el(i)) then
        fg(ig) = rhs(i)
      else
        sg = 0d0
        do e = 1, ne
          dx = x1(e)-x0(e); dy = y1(e)-y0(e); L = el(e); nx = dy/L; ny = -dx/L
          do m = 1, ng
            xs = x0(e) + (tg(m)+1d0)/2d0*dx; ys = y0(e) + (tg(m)+1d0)/2d0*dy
            r = hypot(xs-xg(ig), ys-yg(ig)); wq = wg(m)*L/2d0
            if (imouth(e) > 0) then
              sh = rhs(ne+imouth(e))
            else
              sh = ci*al(e)*K*rhs(e)
            end if
            sg = sg + (ci/4d0)*h0(K*r)*sh*wq + (ci/4d0)*K*h1(K*r)*((xs-xg(ig))*nx+(ys-yg(ig))*ny)/r*rhs(e)*wq
          end do
        end do
        fg(ig) = sg
      end if
    end do
    write(iu,'(f10.5,50f11.5)') kl, (abs(fg(ig))/2d0, ig=1,ngauge)
  end do
  close(iu)
  print '(a,i5,a)', ' finished ', nk, ' wave numbers'
end program harbor_bem
