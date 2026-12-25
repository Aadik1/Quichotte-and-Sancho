!==============================================================================
! pade_routines.f90 -- polynomial fit and Pade coefficients (used by pade = T):
!   lapack_overcomplete   least-squares solution of A*X = B
!   Taylor_expnasion      coefficients of the polynomial fit
!   pade_extrapolation    Pade coefficients from the polynomial coefficients
!   interpolate           value of a polynomial
!==============================================================================
subroutine lapack_overcomplete(A,m,n,B)
!..................................................................  
! solving an overcomplete system of linear equation A*X = B
! A(m,n) - given matrix, m > = n
! B(m) - given vector
! X(n) - result (overwrites B)
!..................................................................  
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  integer :: m,n
  real(dp) :: A(m,n),B(m,1)
  real(dp),dimension(:),allocatable :: S
  real(dp) :: rcond
  integer :: rank, info, lwork, liwork
!________ working memory
  real(dp), allocatable :: work(:)
  integer, allocatable :: iwork(:)
  integer :: nrhs = 1
!  
!---------------------------
! Workspace query
!---------------------------
  rcond = -1.0_dp   ! use machine precision
  lwork = -1 ; liwork = -1
  allocate(work(1), iwork(1),S(min(m,n)))

  call DGELSD(m, n, nrhs, A, m, B, m, S, rcond, rank, &
              work, lwork, iwork, info)

  lwork  = int(work(1))
  liwork = iwork(1)

  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork))

!---------------------------
! Solve least squares
!---------------------------

  call DGELSD(m, n, nrhs, A, m, B, m, S, rcond, rank, &
              work, lwork, iwork, info)

  if (info /= 0) then
     print *, "DGELSD failed, INFO =", info
     stop
  end if

! ---------------------------
! Solution is in B(1:n,1)
! ---------------------------
  print *, "Effective rank =", rank," > Least-squares solution x:"
  print *, B(1:n,1)

  deallocate(work,iwork,S)
  
end subroutine lapack_overcomplete

subroutine Taylor_expnasion(F,X,n,m,C)
!..................................................................  
! IN: X(i), i=1,...,m <-- values of x
!     F(i), i=1,...,m <-- values of the function F(x)
! 
! OUT: C(0:n), n=n1-1 <---  Taylor expansion coefficients of the
!                           function:
!  
! F(x) = C(0) + C(1)*x + C(2)*x^2 + ... + C(n)*x^n
!..................................................................  
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp),dimension(:,:),allocatable :: A

!....... problem related
  integer :: i,j,m,n1,n
  real(dp) :: F(m),X(m),C(0:n)

  n1=n+1
  allocate(A(m,n1))
  
!......... work out powers of x
  do j=1,m
     do i=1,n1
        A(j,i)=x(j)**(i-1)
     end do
  end do

  call lapack_overcomplete(A,m,n1,F)
  
  do i=0,n
     C(i)=F(i+1)
  end do

  deallocate(A)
  
end subroutine Taylor_expnasion

subroutine pade_extrapolation(a_n, orders, c_n, d_n)
!..................................................................  
! Find the coefficients c_n, d_n in the approximation of the 
! Taylor series sum(a_n * z^n) by the ratio of polynomials:
! 
! a_0 + a_1*z + ... + a_n*z^n = 
!     (c_0 + c_1*z + ... + c_l*z^l)/(1 + d_1*z + ... + d_m*z^m)
! 
! such that l+m=n, and orders=[l,m]
!
! IN: a_n(0:n)      <-- Taylor series coefficients
!     orders(1:2)   <-- [l,m] where l=order of numerator, 
!                       m=order of denominator
! 
! OUT: c_n(0:l)     <-- numerator coefficients
!      d_n(0:m)     <-- denominator coefficients (d_n(0)=1)
!..................................................................  
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp), dimension(:,:), allocatable :: A
  real(dp), dimension(:), allocatable :: b, x
  integer, allocatable :: ipiv(:)
!....... problem related
  integer :: i, j, n, k, info
  integer :: l_max, m_max, n_max
  integer :: orders(2)
  real(dp), intent(in) :: a_n(0:*)  ! assumed-size with explicit lower bound
  real(dp), intent(out) :: c_n(0:*), d_n(0:*)  ! assumed-shape, already allocated by caller
  
  l_max = orders(1)
  m_max = orders(2)
  n_max = l_max + m_max
  
  allocate(A(0:n_max, 0:n_max))
  allocate(b(0:n_max))
  allocate(x(0:n_max))
  allocate(ipiv(0:n_max))
  
!......... Initialize matrix A and vector b
  A = 0.0_dp
  b = 0.0_dp
  
!......... Fill the matrix 
! Row i corresponds to equation for a_i
! Columns 0:l_max are for c_0, c_1, ..., c_l
! Columns l_max+1:n_max are for d_1, d_2, ..., d_m
  
  do i = 0, n_max
     ! Coefficient of c_j in row i
     if (i .le. l_max) then
        A(i, i) = 1.0_dp
     end if

     ! Coefficient of d_k in row i
     do k = 1, m_max
        j = l_max + k
        if (i - k .ge. 0) then
           A(i, j) = -a_n(i - k)
        end if
     end do
     
     ! Right hand side
     b(i) = a_n(i)
  end do
  
!......... Solve the linear system A*x = b using LAPACK
  x = b
  
  call dgesv(n_max + 1, 1, A, n_max + 1, ipiv, x, n_max + 1, info)
  
  if (info .ne. 0) then
     print *, 'Error: Linear system solver failed with info = ', info
     stop
  end if
  
!......... Extract coefficients
  d_n(0) = 1.0d0
  
  do n = 0, l_max
     c_n(n) = x(n)
  end do
  
  do k = 1, m_max
     d_n(k) = x(l_max + k)
  end do

  deallocate(A, b, x, ipiv)
  
end subroutine pade_extrapolation

real*8 function interpolate(Coeff,ntaylor,x)
  implicit none
  real*8 :: x,Coeff(0:ntaylor),s
  integer :: j,ntaylor

  s=0.0d0
  do j=0,ntaylor
     s=s+Coeff(j) * x**j
  end do
  interpolate=s
  
end function interpolate
