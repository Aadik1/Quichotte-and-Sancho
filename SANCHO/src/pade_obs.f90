!==============================================================================
! src/pade_obs.f90  --  module PadeObs   (SANCHO)
!
! Pade extrapolation of the current to the full interaction U.
! Off by default (pade_search = F): then nothing in this module is called.
!
! The search for the highest convergent U, the fit and the choice of the order
! are in common/pade_fit.f90 (shared with QUICHOTTE). This file only runs the
! voltage sweeps at U -> xi*U:
!
!   pade_samples        xi_c from find_xi_c, then J at xi_i = xi_c*i/pade_n_xi,
!                       i = 0..pade_n_xi, for every voltage; U_site is restored
!                       at the end
!   all_converge        does every voltage converge at this xi?
!   pade_store_direct   store J of the normal full-U sweep (for comparison)
!   pade_write          pade_best (common/pade_fit.f90) on the stored currents
!
! Why scaling U is enough: a self-energy diagram of order k contains U k times,
! so at U -> xi*U it is multiplied by xi^k, at every order of the code (0 to 3).
! Every U_site is scaled, so a hubbard_file (site-dependent U) is scaled too.
!
! Input keys (read in input_output.f90):
!   pade_search   F      switch
!   pade_order    7      highest Pade order [k/k] to try
!   pade_xi_max   1      highest xi to try. Below 1 the code extrapolates from there
!                        even if the SCF converges at the full U
!   pade_n_xi     20     number of intervals (pade_n_xi + 1 samples)
!
! Output files:
!   pade_samples.dat   xi, V, J, conv
!   pade_best.dat      V, J_Pade(1), order, flag, J at the last converged xi,
!                      J of the full-U run, conv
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
   public :: pade_search, pade_order, pade_xi_max, pade_n_xi
   public :: pade_samples, pade_store_direct, pade_write

   logical :: pade_search = .false.
   integer :: pade_order = 7
   real(dp) :: pade_xi_max = 1.d0
   integer :: pade_n_xi = 20

   !...samples: Js(i, j) = J at xi(i) and voltage Vs(j); conv likewise (1 = converged)
   real(dp), allocatable :: xi(:), Vs(:), Js(:, :), Jd(:)
   integer, allocatable :: conv(:, :), convd(:)
   real(dp), allocatable :: U_site0(:)     !...the full U
   logical :: extrapolate = .true.         !...F if there is nothing to extrapolate

contains

   !--------------------------------------------------------------------------
   subroutine pade_samples()
      real(dp) :: V1, xi_c
      integer :: i, k, nv, u, n_bad
      logical :: fresh, converged

      nv = n_volt_steps + 1
      allocate (xi(0:pade_n_xi), Vs(nv), Js(0:pade_n_xi, nv), conv(0:pade_n_xi, nv))
      allocate (Jd(nv), convd(nv))
      Jd = huge(1.d0); convd = 0

      U_site0 = U_site
      call find_xi_c(all_converge, pade_xi_max, pade_n_xi, xi_c)
      U_site = U_site0
      extrapolate = (xi_c .gt. 0.d0 .and. xi_c .lt. 1.d0)
      if (.not. extrapolate) return

      open (newunit=u, file='pade_samples.dat', status='replace')
      write (u, '(a)') '#  xi   V   J   conv (1 = converged)'

      n_bad = 0
      do i = 0, pade_n_xi
         xi(i) = xi_c*dble(i)/dble(pade_n_xi)
         U_site = xi(i)*U_site0
         write (*, '(a,i0,a,i0,a,f8.4)') ' ===== Pade sample ', i, ' of ', pade_n_xi, ':  xi =', xi(i)

         fresh = .true.
         do k = 0, n_volt_steps
            V1 = V + k*delv
            call solve_scf(V1, fresh, converged)
            fresh = (.not. continuation) .or. (.not. converged)
            Vs(k + 1) = V1
            Js(i, k + 1) = Current(V1)
            conv(i, k + 1) = merge(1, 0, converged)
            if (.not. converged) n_bad = n_bad + 1
            write (u, *) xi(i), V1, Js(i, k + 1), conv(i, k + 1)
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
   subroutine pade_store_direct(k, J, converged)
      integer, intent(in) :: k
      real(dp), intent(in) :: J
      logical, intent(in) :: converged
      Jd(k + 1) = J
      convd(k + 1) = merge(1, 0, converged)
   end subroutine pade_store_direct

   !--------------------------------------------------------------------------
   subroutine pade_write()
      if (extrapolate) call pade_best(xi, Vs, Js, conv, pade_order, Jd, convd)
   end subroutine pade_write

end module PadeObs
