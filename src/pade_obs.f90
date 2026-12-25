!==============================================================================
! src/pade_obs.f90  --  module PadeObs   (QUICHOTTE)
!
! Pade extrapolation of the current to the full interaction U. Two ways:
!   pade_search = T   finds how far in U the SCF converges and extrapolates the
!                     total current from there (common/pade_fit.f90, shared with
!                     SANCHO)
!   pade = T          polynomial fit in a fixed window, then Pade
!                     approximants from its coefficients
! Off by default: then nothing in this module is called.
!
! Why scaling U is the old xi scheme: Sigma^(1) ~ U_i and Sigma^(2) ~ U_i U_j,
! so the self-energy at U -> xi*U is xi*Sigma^(1) + xi^2*Sigma^(2), the same as
! putting xi^k in front of Sigma^(k). Every U_site is scaled, so a hubbard_file
! (site-dependent U) is scaled too.
!
!   pade_samples   for xi_i = pade_xi_max*i/pade_n_xi, i = 0..pade_n_xi:
!                  U_site = xi_i*U_site0, sweep the voltages (fresh SCF start
!                  at the first voltage, as a separate run would), store J;
!                  U_site is restored at the end
!                  (pade_search = T: xi_i = xi_c*i/pade_n_xi, with xi_c from
!                  find_xi_c in common/pade_fit.f90)
!   pade_store_direct   store J of the normal full-U sweep (for comparison)
!   all_converge   pade_search = T: does every voltage converge at this xi?
!   pade_write     pade_search = T: pade_best (common/pade_fit.f90) on J_up + J_down.
!                  pade = T: per voltage and spin: fit J(xi) = sum_k a_k xi^k to the
!                  converged samples (Taylor_expnasion), Pade [k/k] for
!                  k = 1..pade_ntaylor/2 (pade_extrapolation), all at xi = 1
!
! Input keys (read in input_output.f90):
!   pade_search   F      switch: search for xi_c, then extrapolate
!   pade_order    7      pade_search = T: highest Pade order [k/k] to try
!   pade          F      switch: polynomial fit in a fixed window
!   pade_ntaylor  6      pade = T: degree of the polynomial fit
!   pade_xi_max   0.5    highest xi used, window [0, pade_xi_max]  (1 if pade_search = T)
!   pade_n_xi     20     number of intervals (pade_n_xi + 1 samples)
!
! Output files:
!   pade_samples.dat   xi, V, J_up, J_down, conv
!   pade_best.dat      (pade_search = T) V, J_Pade(1), order, flag, J at the last converged
!                      xi, J of the full-U run, conv; J is the total J_up + J_down
!  and with pade = T instead of pade_best.dat:
!   pade.dat           V, n_used, J_up_direct, conv_direct, J_up_Taylor(1),
!                      J_up_Pade[1/1](1) ..., J_down_direct, J_down_Taylor(1),
!                      J_down_Pade[1/1](1) ...   (up to here: same layout as pade_post.x)
!                      then J_total_direct, J_total_Taylor(1), J_total_Pade[1/1](1) ...
!                      (the total J_up + J_down fitted as its own observable), and
!                      J_up+down_Pade[1/1](1) ... (the sum of the two spin Pades; it is
!                      a different approximation, so its distance from J_total_Pade
!                      is a check on the Pade values)
!   taylor_coeffs.dat  V, spin (1 = up, 2 = down, 3 = total), a_0 ... a_ntaylor
!==============================================================================
module PadeObs
   use Constants, only: dp
   use Parameters, only: V, delv, n_volt_steps
   use GreenFunctions, only: U_site
   use SCF, only: solve_scf, continuation
   use Observables, only: Current
   use PadeFit, only: find_xi_c, pade_best
   implicit none
   private
   public :: pade, pade_search, pade_order, pade_xi_max, pade_n_xi, pade_ntaylor
   public :: pade_samples, pade_store_direct, pade_write

   logical :: pade = .false.
   logical :: pade_search = .false.
   real(dp) :: pade_xi_max = 0.5d0
   integer :: pade_n_xi = 20
   integer :: pade_ntaylor = 6
   integer :: pade_order = 7

   !...samples: Jup(i, j) = J_up at xi(i) and voltage Vs(j); conv likewise (1 = converged)
   real(dp), allocatable :: xi(:), Vs(:), Jup(:, :), Jdn(:, :), Jupd(:), Jdnd(:)
   integer, allocatable :: conv(:, :), convd(:)
   real(dp), allocatable :: U_site0(:)     !...the full U
   logical :: extrapolate = .true.         !...pade_search: F if there is nothing to extrapolate

contains

   !--------------------------------------------------------------------------
   subroutine pade_samples()
      real(dp) :: V1, J_up, J_down, xi_top
      integer :: i, k, nv, u, n_bad
      logical :: fresh, converged

      nv = n_volt_steps + 1
      allocate (xi(0:pade_n_xi), Vs(nv), Jup(0:pade_n_xi, nv), Jdn(0:pade_n_xi, nv), conv(0:pade_n_xi, nv))
      allocate (Jupd(nv), Jdnd(nv), convd(nv))
      Jupd = huge(1.d0); Jdnd = huge(1.d0); convd = 0

      U_site0 = U_site
      xi_top = pade_xi_max
      if (pade_search) then
         call find_xi_c(all_converge, pade_xi_max, pade_n_xi, xi_top)
         U_site = U_site0
         extrapolate = (xi_top .gt. 0.d0 .and. xi_top .lt. 1.d0)
         if (.not. extrapolate) return
      end if

      open (newunit=u, file='pade_samples.dat', status='replace')
      write (u, '(a)') '#  xi   V   J_up   J_down   conv (1 = converged)'

      n_bad = 0
      do i = 0, pade_n_xi
         xi(i) = xi_top*dble(i)/dble(pade_n_xi)
         U_site = xi(i)*U_site0
         write (*, '(a,i0,a,i0,a,f8.4)') ' ===== Pade sample ', i, ' of ', pade_n_xi, ':  xi =', xi(i)

         fresh = .true.
         do k = 0, n_volt_steps
            V1 = V + k*delv
            call solve_scf(V1, fresh, converged)
            fresh = (.not. continuation) .or. (.not. converged)
            call Current(V1, J_up, J_down)
            Vs(k + 1) = V1
            Jup(i, k + 1) = J_up; Jdn(i, k + 1) = J_down
            conv(i, k + 1) = merge(1, 0, converged)
            if (.not. converged) n_bad = n_bad + 1
            write (u, *) xi(i), V1, J_up, J_down, conv(i, k + 1)
            flush (u)
         end do
      end do
      close (u)

      U_site = U_site0
      if (n_bad .gt. 0) write (*, *) 'Pade: ', n_bad, ' sample(s) did not converge; left out of the fits'
   end subroutine pade_samples

   !--------------------------------------------------------------------------
   ! .true. if the SCF converges at every voltage for U_site = xi_try*U_site0;
   ! stops at the first voltage that fails
   !--------------------------------------------------------------------------
   logical function all_converge(xi_try)
      real(dp), intent(in) :: xi_try
      integer :: k
      logical :: fresh, converged

      write (*, '(a,f8.4)') ' ===== Pade search: trying xi =', xi_try
      U_site = xi_try*U_site0
      fresh = .true.
      all_converge = .true.
      do k = 0, n_volt_steps
         call solve_scf(V + k*delv, fresh, converged)
         fresh = .not. continuation
         if (.not. converged) then
            all_converge = .false.
            return
         end if
      end do
   end function all_converge

   !--------------------------------------------------------------------------
   subroutine pade_store_direct(k, J_up, J_down, converged)
      integer, intent(in) :: k
      real(dp), intent(in) :: J_up, J_down
      logical, intent(in) :: converged
      Jupd(k + 1) = J_up; Jdnd(k + 1) = J_down
      convd(k + 1) = merge(1, 0, converged)
   end subroutine pade_store_direct

   !--------------------------------------------------------------------------
   subroutine pade_write()
      real(dp), allocatable :: pade_up(:), pade_dn(:), pade_tot(:), coef_up(:), coef_dn(:), coef_tot(:)
      real(dp), allocatable :: pade_sum(:)
      real(dp) :: tay_up, tay_dn, tay_tot
      integer :: j, k, kmax, nup, ndn, ntot, u1, u2

      if (pade_search) then
         if (extrapolate) call pade_best(xi, Vs, Jup + Jdn, conv, pade_order, Jupd + Jdnd, convd)
         return
      end if

      kmax = pade_ntaylor/2
      allocate (pade_up(kmax), pade_dn(kmax), pade_tot(kmax), pade_sum(kmax))
      allocate (coef_up(0:pade_ntaylor), coef_dn(0:pade_ntaylor), coef_tot(0:pade_ntaylor))

      open (newunit=u1, file='pade.dat', status='replace')
      write (u1, '(a)', advance='no') '#  V  n_used  J_up_direct  conv_direct  J_up_Taylor(1)'
      do k = 1, kmax
         write (u1, '(a,i0,a,i0,a)', advance='no') '  J_up_Pade[', k, '/', k, '](1)'
      end do
      write (u1, '(a)', advance='no') '  J_down_direct  J_down_Taylor(1)'
      do k = 1, kmax
         write (u1, '(a,i0,a,i0,a)', advance='no') '  J_down_Pade[', k, '/', k, '](1)'
      end do
      !...total current: its own fit and Pade, then the sum of the two spin Pades
      write (u1, '(a)', advance='no') '  J_total_direct  J_total_Taylor(1)'
      do k = 1, kmax
         write (u1, '(a,i0,a,i0,a)', advance='no') '  J_total_Pade[', k, '/', k, '](1)'
      end do
      do k = 1, kmax
         write (u1, '(a,i0,a,i0,a)', advance='no') '  J_up+down_Pade[', k, '/', k, '](1)'
      end do
      write (u1, *)
      open (newunit=u2, file='taylor_coeffs.dat', status='replace')
      write (u2, '(a)') '#  V  spin(1=up,2=down,3=total)  a_0 ... a_ntaylor   (J(xi) = sum_k a_k xi^k)'

      do j = 1, size(Vs)
         call fit_one(Jup(:, j), conv(:, j), nup, coef_up, tay_up, pade_up)
         call fit_one(Jdn(:, j), conv(:, j), ndn, coef_dn, tay_dn, pade_dn)
         !...J_total(xi_i) = J_up(xi_i) + J_down(xi_i): no new SCF, just a third fit
         call fit_one(Jup(:, j) + Jdn(:, j), conv(:, j), ntot, coef_tot, tay_tot, pade_tot)
         !...sum of the spin Pades; keep the 'too few samples' placeholder (huge)
         do k = 1, kmax
            if (pade_up(k) .gt. 1.d300 .or. pade_dn(k) .gt. 1.d300) then
               pade_sum(k) = huge(1.d0)
            else
               pade_sum(k) = pade_up(k) + pade_dn(k)
            end if
         end do
         write (u1, '(es16.8,i5,es18.9,i3,99es18.9)', advance='no') Vs(j), nup, Jupd(j), convd(j), tay_up, pade_up
         write (u1, '(99es18.9)', advance='no') Jdnd(j), tay_dn, pade_dn
         write (u1, '(99es18.9)') Jupd(j) + Jdnd(j), tay_tot, pade_tot, pade_sum
         write (u2, '(es16.8,i3,99es18.9)') Vs(j), 1, coef_up
         write (u2, '(es16.8,i3,99es18.9)') Vs(j), 2, coef_dn
         write (u2, '(es16.8,i3,99es18.9)') Vs(j), 3, coef_tot
      end do
      close (u1); close (u2)
      write (*, *) 'Pade: wrote pade.dat, taylor_coeffs.dat, pade_samples.dat'
      deallocate (pade_up, pade_dn, pade_tot, pade_sum, coef_up, coef_dn, coef_tot)
   end subroutine pade_write

   !--------------------------------------------------------------------------
   ! one voltage, one spin: converged samples -> Taylor fit -> Pade, at xi = 1
   ! (same steps as fit_one in pade_post.f90)
   !--------------------------------------------------------------------------
   subroutine fit_one(J, cv, nused, Coeff, taylor1, pade1)
      real(dp), intent(in) :: J(0:pade_n_xi)
      integer, intent(in) :: cv(0:pade_n_xi)
      integer, intent(out) :: nused
      real(dp), intent(out) :: Coeff(0:pade_ntaylor), taylor1, pade1(pade_ntaylor/2)
      real(dp), allocatable :: Crr(:), Lrr(:), c_n(:), d_n(:)
      real(dp), external :: interpolate
      integer :: orders(2), i, k

      nused = count(cv .eq. 1)
      if (nused .lt. pade_ntaylor + 1) then
         Coeff = huge(1.d0); taylor1 = huge(1.d0); pade1 = huge(1.d0)
         return
      end if
      allocate (Crr(nused), Lrr(nused))
      k = 0
      do i = 0, pade_n_xi
         if (cv(i) .eq. 1) then
            k = k + 1
            Lrr(k) = xi(i); Crr(k) = J(i)
         end if
      end do

      call Taylor_expnasion(Crr, Lrr, pade_ntaylor, nused, Coeff)   !...Crr is overwritten
      taylor1 = interpolate(Coeff, pade_ntaylor, 1.d0)

      do k = 1, pade_ntaylor/2
         orders(1) = k; orders(2) = k
         allocate (c_n(0:k), d_n(0:k))
         call pade_extrapolation(Coeff, orders, c_n, d_n)
         pade1(k) = interpolate(c_n, k, 1.d0)/interpolate(d_n, k, 1.d0)
         deallocate (c_n, d_n)
      end do
      deallocate (Crr, Lrr)
   end subroutine fit_one

end module PadeObs
