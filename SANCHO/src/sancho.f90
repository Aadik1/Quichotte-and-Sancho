!==============================================================================
! src/sancho.f90  --  main program of SANCHO
!   Spinless Analogue to Nonequilibrium Correlated Hopping
!
! I-V curve of a tight-binding chain between two leads with a Hubbard
! interaction treated to 0th, 1st, 2nd or 3rd order in U, from
! self-consistent non-equilibrium Green's functions.
!
! Flow:
!   1. read input.dat, build H (model chosen by the key 'hamiltonian':
!      chain or custom -- see src/hamiltonian.f90) and the lead couplings
!   2. diagonalise H to choose the energy grid [Ev_min - dw, Ev_max + up]
!   3. for every voltage V = V, V+delv, ..., Vf:
!        solve_scf          -> converged G^r, G^<   (scf.f90)
!        Current            -> J                    (observables.f90)
!        write_populations  -> n_i                  (observables.f90)
!
! Output files (in the run directory):
!   Volt_Current_<order>.dat   V, J, converged (1/0)
!   populations.dat            V, site, n_per_spin, n_total
!   spectral_function.dat      V, omega, A_ii(omega) for every site
!   scf_V_<V>.dat              SCF convergence history at each voltage
!   info_Hamiltonian.dat       H, eigenvalues, eigenvectors
!   runtime_datasheet.dat      code version, voltages, wall time
!   pade_samples.dat, pade_best.dat   only with pade_search = T (src/pade_obs.f90)
!
! Exit codes: 0 = all voltages converged, 1 = bad input,
!             3 = finished, but some voltages did not converge.
!==============================================================================
program SANCHO
   use Constants, only: dp
   use LinearAlgebra, only: hermitian_eigensystem
   use Parameters
   use Hamiltonian
   use GreenFunctions
   use SelfEnergies
   use SCF
   use Observables
   use InputOutput
   use PadeObs, only: pade_search, pade_samples, pade_store_direct, pade_write
   implicit none
   include 'version.inc'      !...code_version, written by the Makefile from `git describe`
   real(dp) :: V1, total_time, curr
   integer :: k, i, start_tick, end_tick, rate, max_count, n_unconv
   character(len=30) :: vfn
   logical :: fresh, converged

   !...wall-clock timer
   open (u_runtime, file='runtime_datasheet.dat', status='replace')
   call system_clock(count_rate=rate, count_max=max_count)
   if (rate .eq. 0) then
      write (*, *) "Error: SYSTEM_CLOCK not supported or rate is 0."
      stop 1
   end if
   call system_clock(count=start_tick)
   write (u_runtime, *) '>>>>>>>>>>>>>>>>>>>>>>>>>>>>', 'Runtime Data Sheet', '>>>>>>>>>>>>>>>>>>>>>>>>>>>>'
   write (u_runtime, *) 'SANCHO version: ', code_version
   write (*, *) 'SANCHO version: ', code_version

   !=====================================================================
   ! 1. Input, Hamiltonian and lead couplings
   !=====================================================================
   call read_input()

   allocate (H(Nsites, Nsites))
   allocate (GammaL(Nsites, Nsites), GammaR(Nsites, Nsites))
   allocate (coords(3, Nsites), elements(Nsites))

   call build_hamiltonian()          !...model chosen by the input key 'hamiltonian'
   !call xyz_input('STM_junction.xyz')                              !...EXPERIMENTAL
   !call build_hamiltonian_from_xyz(H, Nsites, coords, elements, t_hop)

   !...left lead couples to the first site, right lead to the last site
   GammaL = (0.d0, 0.d0); GammaL(1, 1) = GammaL_coupling
   GammaR = (0.d0, 0.d0); GammaR(Nsites, Nsites) = GammaR_coupling

   call setup_hubbard()

   !=====================================================================
   ! 2. Energy grid from the spectrum of H
   !=====================================================================
   allocate (Eigenvec(Nsites, Nsites), Ev(Nsites))
   Eigenvec = H
   call hermitian_eigensystem(Eigenvec, Nsites, Ev)

   w_init = Ev(1) - dw
   w_fin = Ev(Nsites) + up
   if (order .ge. 1) then
      w_init = w_init + min(0.d0, minval(U_site))     ! only moves down if some U < 0
      w_fin  = w_fin  + max(0.d0, maxval(U_site))     ! only moves up   if some U > 0
   end if
   n_omega = int((w_fin - w_init)/delta)
   write (*, *) 'n_omega:', n_omega, 'w_fin:', w_fin, 'w_init:', w_init
   allocate (omega(n_omega))
   do i = 1, n_omega
      omega(i) = w_init + i*delta
   end do

   call write_hamiltonian_info()
   deallocate (Eigenvec, Ev)

   !=====================================================================
   ! Storage: GFs on the whole grid (G_in = SCF input, G_out = SCF output)
   !=====================================================================
   allocate (G_in%r(Nsites, Nsites, n_omega), G_in%a(Nsites, Nsites, n_omega))
   allocate (G_in%L(Nsites, Nsites, n_omega), G_in%G(Nsites, Nsites, n_omega))
   allocate (G_out%R(Nsites, Nsites, n_omega), G_out%A(Nsites, Nsites, n_omega))
   allocate (G_out%L(Nsites, Nsites, n_omega), G_out%G(Nsites, Nsites, n_omega))
   allocate (G_less_t0(Nsites))

   !...length of the packed Broyden vector (layout: see pack_gf in common/linear_algebra.f90)
   n_full = Nsites*Nsites
   n_strict_upper = (n_full - Nsites)/2
   n_upper = n_strict_upper + Nsites
   n_vec = (n_full + n_full + n_strict_upper + n_upper)*n_omega
   write (*, *) 'n_vec', n_vec

   allocate (work1(Nsites, Nsites), work2(Nsites, Nsites), work3(Nsites, Nsites))

   !=====================================================================
   ! 3. Voltage sweep
   !=====================================================================
   write (vfn, '(i0)') order
   open (u_iv, file='Volt_Current_'//trim(vfn)//'.dat', status='replace')
   open (u_pop, file='populations.dat', status='replace')
   open (u_spec, file='spectral_function.dat', status='replace')
   !...no header lines: the HPC sweep scripts count data lines in these files

   !...Pade (pade_search = T): find how far in U the SCF converges and store the
   !...currents up to there (src/pade_obs.f90); the sweep below is then the full-U run
   if (pade_search) call pade_samples()

   !...the first voltage starts from the non-interacting GFs; later ones from the
   !...previous voltage if continuation = T and that voltage converged
   fresh = .true.
   n_unconv = 0
   do k = 0, n_volt_steps
      V1 = V + k*delv

      call solve_scf(V1, fresh, converged)
      if (.not. converged) n_unconv = n_unconv + 1
      fresh = (.not. continuation) .or. (.not. converged)

      curr = Current(V1)
      write (u_iv, *) V1, curr, merge(1, 0, converged)
      flush (u_iv)
      if (pade_search) call pade_store_direct(k, curr, converged)

      call write_populations(V1, u_pop)
      call write_spectral(V1, u_spec)

      print *, 'Progress:', 100.d0*k/max(n_volt_steps, 1), '%', curr
   end do

   close (u_iv); close (u_pop); close (u_spec)
   if (pade_search) call pade_write()

   !...wall time
   call system_clock(count=end_tick)
   total_time = real(end_tick - start_tick)/real(rate)/60.d0
   write (u_runtime, *) '<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
   write (u_runtime, *) 'Total Runtime:', total_time, 'mins'
   write (u_runtime, *) '<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
   write (*, *) 'Total Runtime:', total_time, 'mins'
   close (u_runtime)

   deallocate (G_out%L, G_out%G, G_out%R, G_out%A)
   deallocate (G_in%r, G_in%a, G_in%L, G_in%G)
   deallocate (work1, work2, work3)
   deallocate (H, U_site, omega)
   deallocate (coords, elements)
   deallocate (GammaL, GammaR, G_less_t0)

   !...non-zero exit code so job scripts can tell a run with unconverged voltages
   if (n_unconv .gt. 0) then
      write (*, *) 'WARNING:', n_unconv, 'voltage(s) did not converge (column 3 = 0 in Volt_Current)'
      error stop 3
   end if
end program SANCHO
