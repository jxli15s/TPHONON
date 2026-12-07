!######################################################################
! Module : green
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content: Some constant
!######################################################################
module green
use vector
implicit none
contains

!
!     %--------------------------%
!             Green1985
!     %--------------------------%
!
subroutine Green1985(n,h00,h01,z,tol,surfGreen,bulkGreen,info)
integer, intent(in) :: n
complex*16, intent(in) :: h00(n,n), h01(n,n)
complex*16, intent(in) :: z
real*8, intent(in) :: tol
complex*16, intent(out) :: surfGreen(n,n), bulkGreen(n,n)
integer, intent(out) :: info

! Green function
complex*16 :: a1(n,n), b1(n,n)
complex*16 :: a2(n,n), b2(n,n)

complex*16 :: e1(n,n), e1s(n,n)
complex*16 :: e2(n,n), e2s(n,n)

complex*16 :: ws(n,n), ws2(n,n)
complex*16 :: aw(n,n), bw(n,n), awb(n,n)  ! a1*ws, b1*ws, a1*ws*b1

! Iteration
integer, parameter :: niter = 100
integer iter

real*8 :: r1, r2, r3, r4

info = -1

! Initialize
a1  = h01
b1  = hermite( n, a1 )
e1  = z * eye(n) - h00
e1s = e1

r1 = maxval( abs(a1) )
r2 = maxval( abs(b1) )

! Green Loop
do iter = 1, niter
call invMatrix(n, e1, ws)

aw = MM(n,a1,ws)
bw = MM(n,b1,ws)
a2 = MM(n,aw,a1)
b2 = MM(n,bw,b1)

awb = MM(n,aw,b1)
e2 = e1-awb-MM(n,bw,a1)
e2s = e1s-awb

r3 = maxval( abs(a2) )
r4 = maxval( abs(b2) )

! Check convergency
if (iter >= 3) then

if ( abs(r3) < abs(tol) .and. abs(r4) < abs(tol)) then
!  write(*,*) "iter = ", iter
info = 0
exit
end if

if ( abs(r3/r1) < abs(tol) .and. abs(r4/r2) < abs(tol) ) then
!  write(*,*) "iter = ", iter
info = 0
exit
end if
end if

! Update data
a1 = a2
b1 = b2
e1 = e2
e1s = e2s
enddo

if (info /= 0) then
write(*,*) "Error: Green1985 doesn't converge"
end if

call invMatrix(n, e1, bulkGreen)
call invMatrix(n, e1s, surfGreen)
return
end subroutine



!
!     %--------------------------%
!             Green1993
!     %--------------------------%
!
subroutine Green1993(n,h00,h01,z,tol,surfGreen,bulkGreen,info)
!ACNUGREEN.  A SUBROUTINE PACKAGE FOR COMPUTING GREEN'S FUNCTIONS OF
!RELAXED SURFACES BY THE RENORMALIZATION METHOD.
!AUTHOR: J. HENK and W. SCHATTKE.
!REF. IN COMP. PHYS. COMMUN. 77 (1993) 69
integer, intent(in) :: n
complex*16, intent(in) :: h00(n,n), h01(n,n)
complex*16, intent(in) :: z
real*8, intent(in) :: tol
complex*16, intent(out) :: surfGreen(n,n), bulkGreen(n,n)
integer, intent(out) :: info

! Green function
complex*16 :: a1(n,n), a2(n,n), a1s(n,n), a2s(n,n)
complex*16 :: b1(n,n), b2(n,n), b1s(n,n), b2s(n,n)

complex*16 :: e1(n,n), e1s(n,n)
complex*16 :: e2(n,n), e2s(n,n)

complex*16 :: ws(n,n)

! Iteration
integer, parameter :: niter = 100
integer iter

real*8 :: r(4), rmax1, rmax2

info = -1

! Initialization
a1 = h01
b1 = hermite(n, a1)
e1 = z * eye(n) - h00
a1s = a1
b1s = b1
! e1t = e1
e1s = e1

r(1) = maxval(abs(a1))
r(2) = maxval(abs(b1))
r(3) = maxval(abs(a1s))
r(4) = maxval(abs(b1s))

rmax1 = maxval(r)

do iter = 1, niter
call invMatrix(n, e1, ws)

! Eqs. (44-50)
a2  = MMM( n, a1, ws, a1 )
b2  = MMM( n, b1, ws, b1 )
e2  = e1 - MMM(n, b1, ws, a1) - MMM(n, a1, ws, b1)
a2s = MMM( n, a1s, ws, a1 )
b2s = MMM( n, b1, ws, b1s )
e2s = e1s - MMM( n, a1s, ws, b1s )
!      e2t = e1t - MMM( n, a1, ws, b1 )

a1 = a2
b1 = b2
e1 = e2
a1s = a2s
b1s = b2s
e1s = e2s
!      e1t = e2t

r(1) = maxval(abs(a1))
r(2) = maxval(abs(b1))
r(3) = maxval(abs(a1s))
r(4) = maxval(abs(b1s))

rmax2 = maxval(r)

if ( rmax2/rmax1 < tol ) then
info = 0
exit
else if ( rmax2 < tol ) then
info = 0
exit
end if
enddo

if (info /= 0) then
write(*,*) "Error: Green1993 doesn't converge"
end if

call invMatrix(n, e1, bulkGreen)
call invMatrix(n, e1s, surfGreen)
return
end subroutine

end module 

