!===============================================================================
! bs_gfit.f90 — weighted least-squares fit of a bucket's F_h(s1) with Gaussian
! basis functions (version 2.1).
!
!   F(s) = c_0 + sum_{k=1..nb} c_k phi_k(s)
!   phi_k(s) = exp(-(s - mu_k)^2 / (2 w^2))                 (line, or partial torsion)
!   phi_k(s) = exp(kappa (cos(s - mu_k) - 1)), kappa = 1/w^2 (full circle: von Mises)
!
!   Line: K spacings h = (hi - lo)/K over the window, nb = K + 1 centres lo..hi.
!   Full circle: nb = K centres lo + (k-1)*2*pi/K, h = 2*pi/K.
!   Width w = r*h.
!
! The fit minimises sum_i ((y_i - F(s_i))/sigma_i)^2 + lambda sum_{k>=1} c_k^2, with
! lambda = 1e-10 * (mean diagonal of the weighted normal matrix): a tiny ridge that
! only fixes the near-null directions of the overlapping Gaussians (and of c_0 vs.
! a full set of von Mises functions).  Solved by Householder QR of the weighted
! design matrix with the ridge rows appended (no normal equations).
!===============================================================================
module bs_gfit
   implicit none
   private
   public :: gbasis_t, gbasis_make, gbasis_eval, gfit_wls

   integer,  parameter :: dp = selected_real_kind(15, 300)
   real(dp), parameter :: TWOPI = 8.0_dp * atan(1.0_dp)
   real(dp), parameter :: RIDGE = 1.0e-10_dp

   type :: gbasis_t
      integer  :: nb = 0                    ! number of basis functions (c_1..c_nb)
      logical  :: circ = .false.            ! von Mises on a full circle
      real(dp) :: h = 1.0_dp, w = 1.0_dp, kappa = 1.0_dp
      real(dp), allocatable :: mu(:)
   end type gbasis_t

contains

   subroutine gbasis_make(lo, hi, K, r, circ, b)
      real(dp), intent(in)  :: lo, hi, r
      integer,  intent(in)  :: K
      logical,  intent(in)  :: circ
      type(gbasis_t), intent(out) :: b
      integer :: j
      b%circ = circ
      if (circ) then
         b%nb = K
         b%h  = TWOPI / K
      else
         b%nb = K + 1
         b%h  = (hi - lo) / K
      end if
      b%w = r * b%h
      b%kappa = 1.0_dp / b%w**2
      allocate(b%mu(b%nb))
      do j = 1, b%nb
         b%mu(j) = lo + real(j - 1, dp) * b%h
      end do
   end subroutine gbasis_make

   ! phi(0:nb) at s (phi(0) = 1 for c_0) and optionally dphi/ds
   pure subroutine basis_row(b, s, phi, dphi)
      type(gbasis_t), intent(in)  :: b
      real(dp),       intent(in)  :: s
      real(dp),       intent(out) :: phi(0:b%nb)
      real(dp), optional, intent(out) :: dphi(0:b%nb)
      integer  :: k
      real(dp) :: d
      phi(0) = 1.0_dp
      if (present(dphi)) dphi(0) = 0.0_dp
      do k = 1, b%nb
         d = s - b%mu(k)
         if (b%circ) then
            phi(k) = exp(b%kappa * (cos(d) - 1.0_dp))
            if (present(dphi)) dphi(k) = -b%kappa * sin(d) * phi(k)
         else
            phi(k) = exp(-0.5_dp * (d / b%w)**2)
            if (present(dphi)) dphi(k) = -(d / b%w**2) * phi(k)
         end if
      end do
   end subroutine basis_row

   ! F(s) and dF/ds for coefficients c(0:nb)
   pure subroutine gbasis_eval(b, c, s, f, df)
      type(gbasis_t), intent(in)  :: b
      real(dp),       intent(in)  :: c(0:), s
      real(dp),       intent(out) :: f, df
      real(dp) :: phi(0:b%nb), dphi(0:b%nb)
      call basis_row(b, s, phi, dphi)
      f  = dot_product(c(0:b%nb), phi)
      df = dot_product(c(0:b%nb), dphi)
   end subroutine gbasis_eval

   !----------------------------------------------------------------------------
   ! gfit_wls: c(0:nb) from points (x_i, y_i, sigma_i), i = 1..n.
   ! chi2 = sum ((y - F)/sigma)^2 at the solution; ok = .false. if n <= nb + 1.
   !----------------------------------------------------------------------------
   subroutine gfit_wls(b, n, x, y, sig, c, chi2, ok)
      type(gbasis_t), intent(in)  :: b
      integer,        intent(in)  :: n
      real(dp),       intent(in)  :: x(n), y(n), sig(n)
      real(dp),       intent(out) :: c(0:b%nb), chi2
      logical,        intent(out) :: ok
      real(dp), allocatable :: a(:, :), rhs(:)
      real(dp) :: phi(0:b%nb), lam, f, df
      integer  :: m, p, i, k
      p = b%nb + 1
      c = 0.0_dp;  chi2 = 0.0_dp
      ok = (n > p)
      if (.not. ok) return
      m = n + b%nb
      allocate(a(m, p), rhs(m))
      do i = 1, n
         call basis_row(b, x(i), phi)
         a(i, :) = phi / sig(i)
         rhs(i)  = y(i) / sig(i)
      end do
      lam = 0.0_dp
      do k = 1, p
         lam = lam + sum(a(1:n, k)**2)
      end do
      lam = RIDGE * lam / p
      a(n+1:m, :) = 0.0_dp
      rhs(n+1:m)  = 0.0_dp
      do k = 1, b%nb
         a(n + k, k + 1) = sqrt(lam)
      end do
      call qr_solve(m, p, a, rhs, c)
      do i = 1, n
         call gbasis_eval(b, c, x(i), f, df)
         chi2 = chi2 + ((y(i) - f) / sig(i))**2
      end do
   end subroutine gfit_wls

   ! least squares min |A x - r| by Householder QR (A is overwritten)
   subroutine qr_solve(m, p, a, r, x)
      integer,  intent(in)    :: m, p
      real(dp), intent(inout) :: a(m, p), r(m)
      real(dp), intent(out)   :: x(p)
      real(dp) :: v(m), alpha, nrm, beta, t
      integer  :: j, k
      do j = 1, p
         nrm = sqrt(sum(a(j:m, j)**2))
         if (nrm == 0.0_dp) cycle
         alpha = -sign(nrm, a(j, j))
         v(j:m) = a(j:m, j)
         v(j) = v(j) - alpha
         beta = sum(v(j:m)**2)
         if (beta == 0.0_dp) cycle
         do k = j, p
            t = 2.0_dp * sum(v(j:m) * a(j:m, k)) / beta
            a(j:m, k) = a(j:m, k) - t * v(j:m)
         end do
         t = 2.0_dp * sum(v(j:m) * r(j:m)) / beta
         r(j:m) = r(j:m) - t * v(j:m)
      end do
      do j = p, 1, -1                     ! back substitution with R
         if (a(j, j) == 0.0_dp) then
            x(j) = 0.0_dp
         else
            x(j) = (r(j) - sum(a(j, j+1:p) * x(j+1:p))) / a(j, j)
         end if
      end do
   end subroutine qr_solve

end module bs_gfit
