!==============================================================================
! tests/pade_unit.f90  --  unit test of the Pade routines (src/pade_routines.f90)
!
!   1. pade_extrapolation on exp(x), a = 1, 1, 1/2:
!        [1/1] = (1 + x/2)/(1 - x/2)           -> c = (1, 1/2), d = (1, -1/2)
!   2. pade_extrapolation on ln(1+x), a = 0, 1, -1/2, 1/3, -1/4:
!        [2/2]: c = (0, 1, 1/2), d = (1, 1, 1/6);  value at x = 1 is (3/2)/(13/6) = 9/13
!   3. Taylor_expnasion on exact samples of a known cubic recovers its coefficients
!
! Build and run:  make test-pade   (prints PASS/FAIL, exit code 1 on failure)
!==============================================================================
program pade_unit
   implicit none
   integer, parameter :: dp = kind(1.d0)
   real(dp), parameter :: tol = 1.d-12
   real(dp) :: a(0:4), c1(0:1), d1(0:1), c2(0:2), d2(0:2), x(11), f(11), cf(0:3), p1
   real(dp), external :: interpolate
   integer :: i, nfail

   nfail = 0

   !...1. exp(x), [1/1]
   a = 0.d0; a(0:2) = [1.d0, 1.d0, 0.5d0]
   call pade_extrapolation(a, [1, 1], c1, d1)
   call check('exp [1/1] numerator', c1, [1.d0, 0.5d0])
   call check('exp [1/1] denominator', d1, [1.d0, -0.5d0])

   !...2. ln(1+x), [2/2]
   a = [0.d0, 1.d0, -0.5d0, 1.d0/3.d0, -0.25d0]
   call pade_extrapolation(a, [2, 2], c2, d2)
   call check('ln(1+x) [2/2] numerator', c2, [0.d0, 1.d0, 0.5d0])
   call check('ln(1+x) [2/2] denominator', d2, [1.d0, 1.d0, 1.d0/6.d0])
   p1 = interpolate(c2, 2, 1.d0)/interpolate(d2, 2, 1.d0)
   call check('ln(1+x) [2/2] at x = 1', [p1], [9.d0/13.d0])

   !...3. Taylor fit of 2 - 3x + 0.5x^2 + 4x^3 on 11 points in [0, 0.5]
   do i = 1, 11
      x(i) = 0.05d0*(i - 1)
      f(i) = 2.d0 - 3.d0*x(i) + 0.5d0*x(i)**2 + 4.d0*x(i)**3
   end do
   call Taylor_expnasion(f, x, 3, 11, cf)
   call check('Taylor fit of a cubic', cf, [2.d0, -3.d0, 0.5d0, 4.d0])

   if (nfail .gt. 0) then
      write (*, '(i0,a)') nfail, ' Pade unit check(s) FAILED'
      stop 1
   end if
   write (*, '(a)') 'all Pade unit checks passed'

contains

   subroutine check(name, got, want)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: got(:), want(:)
      real(dp) :: err
      err = maxval(abs(got - want))
      if (err .lt. tol) then
         write (*, '(a,a,a,es9.2,a)') 'PASS  ', name, '   (max |diff| =', err, ')'
      else
         write (*, '(a,a,a,es9.2,a)') 'FAIL  ', name, '   (max |diff| =', err, ')'
         write (*, *) '   got: ', got
         write (*, *) '  want: ', want
         nfail = nfail + 1
      end if
   end subroutine check

end program pade_unit
