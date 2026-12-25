!==============================================================================
! common/pade_fit.f90  --  module PadeFit
!
! Estimate the current at the full interaction U when the SCF does not converge
! there, from converged currents at smaller U (input key pade_search = T).
!
! xi is the fraction of U that is switched on: xi = 0 is non-interacting,
! xi = 1 is the full U.
!
!   1. find_xi_c   highest xi at which every voltage converges, by halving the
!                  interval. The calling code then makes samples from 0 to xi_c.
!   2. fit_pade    at each voltage, least-squares fit of the Pade approximant
!                  [k/k] to the current of all converged samples
!   3. has_pole    reject [k/k] if its denominator is zero somewhere at 0 < xi <= 1:
!                  the current has to be finite there
!   4. pade_best   use the highest order that is left, evaluated at xi = 1
!                  (if every order has a pole: the highest order, with flag = 1),
!                  and write pade_best.dat
!
! The fit uses the currents themselves, not a Taylor series of the current.
!
! This module knows nothing about Green's functions. The voltage sweeps are done
! by src/pade_obs.f90 of each code, which passes the currents in.
!
! The files in common/ are IDENTICAL in QUICHOTTE and SANCHO
! (check with `make check-common`): change both together.
!==============================================================================
module PadeFit
   use Constants, only: dp
   implicit none
   private
   public :: find_xi_c, fit_pade, has_pole, pade_best

   !...supplied by src/pade_obs.f90: .true. if every voltage converges at U -> xi*U
   abstract interface
      logical function convergence_test(xi)
         import :: dp
         real(dp), intent(in) :: xi
      end function convergence_test
   end interface

contains

   !--------------------------------------------------------------------------
   ! highest xi <= xi_max at which every voltage converges.
   ! lo always converges (xi = 0 has no interaction), hi does not; halve the gap
   ! until it is no wider than xi_max/n_xi
   !--------------------------------------------------------------------------
   subroutine find_xi_c(all_converge, xi_max, n_xi, xi_c)
      procedure(convergence_test) :: all_converge
      real(dp), intent(in) :: xi_max
      integer, intent(in) :: n_xi
      real(dp), intent(out) :: xi_c
      real(dp) :: lo, hi, mid

      if (all_converge(xi_max)) then
         xi_c = xi_max
      else
         lo = 0.d0; hi = xi_max
         do while (hi - lo .gt. xi_max/dble(n_xi))
            mid = 0.5d0*(lo + hi)
            if (all_converge(mid)) then
               lo = mid
            else
               hi = mid
            end if
         end do
         xi_c = lo
      end if

      write (*, '(a,f8.4)') ' ===== Pade search: xi_c =', xi_c
      if (xi_c .ge. 1.d0) write (*, *) 'Pade: the SCF converges at the full U; Pade is not needed'
      if (xi_c .le. 0.d0) write (*, *) 'Pade: no xi > 0 found where every voltage converges'
   end subroutine find_xi_c

   !--------------------------------------------------------------------------
   ! highest order without a pole at every voltage -> pade_best.dat
   !   J(i, j), conv(i, j)       current and convergence flag at xi(i), Vs(j)
   !   k_max                     highest order to try
   !   J_full(j), conv_full(j)   the normal run at the full U, for comparison only
   !--------------------------------------------------------------------------
   subroutine pade_best(xi, Vs, J, conv, k_max, J_full, conv_full)
      real(dp), intent(in) :: xi(:), Vs(:), J(:, :), J_full(:)
      integer, intent(in) :: conv(:, :), k_max, conv_full(:)
      real(dp), allocatable :: x(:), Jx(:), c(:), d(:)
      real(dp) :: P1
      integer :: iv, k, m, order_used, flag, u
      logical :: pole

      open (newunit=u, file='pade_best.dat', status='replace')
      write (u, '(a)') '#  V   J_Pade(xi=1)   order k of [k/k]   flag (1 = every order has a pole)'// &
         '   J at the last converged xi   J of the run at full U   conv (1 = converged)'

      do iv = 1, size(Vs)
         !...converged samples at this voltage
         x = pack(xi, conv(:, iv) .eq. 1)
         Jx = pack(J(:, iv), conv(:, iv) .eq. 1)
         m = size(x)

         !...[k/k] has 2k+1 unknowns, so it needs at least 2k+1 samples.
         !...Go down from the highest order and stop at the first one without a pole
         order_used = 0; flag = 1; P1 = huge(1.d0)
         do k = min(k_max, (m - 1)/2), 1, -1
            allocate (c(0:k), d(0:k))
            call fit_pade(x, Jx, m, k, c, d)
            pole = has_pole(d, k)
            if (order_used .eq. 0 .or. .not. pole) then
               order_used = k
               P1 = sum(c)/sum(d)              !...both polynomials at xi = 1
            end if
            deallocate (c, d)
            if (.not. pole) then
               flag = 0
               exit
            end if
         end do

         write (u, '(es16.8,es18.9,2i4,2es18.9,i4)') Vs(iv), P1, order_used, flag, Jx(m), J_full(iv), conv_full(iv)
      end do
      close (u)
      write (*, *) 'Pade: wrote pade_best.dat, pade_samples.dat'
   end subroutine pade_best

   !--------------------------------------------------------------------------
   ! least-squares fit of Pade [k/k] to m samples of the current:
   !     J = (c_0 + ... + c_k x^k)/(1 + d_1 x + ... + d_k x^k)
   ! multiplied out, one equation per sample, 2k+1 unknowns c_0..c_k, d_1..d_k:
   !     c_0 + c_1 x_i + ... + c_k x_i^k - d_1 x_i J_i - ... - d_k x_i^k J_i = J_i
   !--------------------------------------------------------------------------
   subroutine fit_pade(x, J, m, k, c, d)
      integer, intent(in) :: m, k
      real(dp), intent(in) :: x(m), J(m)
      real(dp), intent(out) :: c(0:k), d(0:k)
      real(dp) :: A(m, 2*k + 1), rhs(m), S(2*k + 1), wquery(1)
      real(dp), allocatable :: work(:)
      integer, allocatable :: iwork(:)
      integer :: n, i, rank, info, iquery(1)

      do i = 0, k
         A(:, i + 1) = x**i                    !...c_i
      end do
      do i = 1, k
         A(:, k + 1 + i) = -x**i*J             !...d_i
      end do
      rhs = J
      n = 2*k + 1

      !...LAPACK DGELSD (SVD). First call: size of the work arrays; second call: solve
      call dgelsd(m, n, 1, A, m, rhs, m, S, -1.d0, rank, wquery, -1, iquery, info)
      allocate (work(int(wquery(1))), iwork(iquery(1)))
      call dgelsd(m, n, 1, A, m, rhs, m, S, -1.d0, rank, work, size(work), iwork, info)
      if (info .ne. 0) then
         write (*, *) 'Pade: DGELSD failed, INFO =', info
         stop 1
      end if

      c = rhs(1:k + 1)
      d(0) = 1.d0
      d(1:k) = rhs(k + 2:n)
   end subroutine fit_pade

   !--------------------------------------------------------------------------
   ! is the denominator 1 + d_1 x + ... + d_k x^k zero somewhere at 0 < x <= 1?
   ! It is 1 at x = 0, so look for the first point where it is no longer positive
   !--------------------------------------------------------------------------
   logical function has_pole(d, k)
      integer, intent(in) :: k
      real(dp), intent(in) :: d(0:k)
      integer, parameter :: n_check = 20000
      real(dp) :: x, value
      integer :: i, l

      has_pole = .false.
      do i = 1, n_check
         x = dble(i)/dble(n_check)
         value = d(k)                          !...Horner's scheme
         do l = k - 1, 0, -1
            value = value*x + d(l)
         end do
         if (value .le. 0.d0) then
            has_pole = .true.
            return
         end if
      end do
   end function has_pole

end module PadeFit
