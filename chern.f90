!######################################################################
! Module : chern
! Version: v0.0
! Author : Q. Xie & J. X. Li
! Date   : 2017-08-21
! Content: Some constant
!######################################################################
module chern
use const, only : iz, pi
use vector
use poscar
use dynmat, only : DynamicalMatrix_at_Q
implicit none


integer :: nfold, iband


real*8, allocatable :: Cm(:,:), invCm(:,:)

! Case 7
complex*16, allocatable :: Cmk(:,:), invCmk(:,:)

complex*16, allocatable :: Cmb(:,:), Cmb2(:,:)

real*8 ChernNum, theta

real*8 :: center(2), symK(3), q0(3), q1(3), q2(3)

complex*16, allocatable :: h1(:,:), h2(:,:), h3(:,:), h4(:,:)

complex*16, allocatable :: zwork(:)  ! complex eigenvalues

complex*16, allocatable :: wave(:,:), wave1(:,:), wave2(:,:)


contains

!
!      %---------------------------%
!              rotate Q
!      %---------------------------%
!       center is the x y of rotation axis
!       q1 q2 all in unit of pb
subroutine rotate_momentum(pa,pb,nfold,center,ifold,q1,q2)
real*8 :: pa(3,3), pb(3,3), center(2), q1(3), q2(3)
integer :: nfold, ifold
real*8 :: pa_t(3,3), v1(3), v2(3), v3(3), v4(3)
pa_t = transpose(pa)
! After rotation  cart
v1 = q1
v1(1:2) = q1(1:2) - center
v2 = v1(1)*pb(:,1)+v1(2)*pb(:,2)+v1(3)*pb(:,3)
v3(1) = v2(1)*cos(ifold*2.0*pi/nfold) - v2(2)*sin(ifold*2.0*pi/nfold)
v3(2) = v2(1)*sin(ifold*2.0*pi/nfold) + v2(2)*cos(ifold*2.0*pi/nfold)
v3(3) = v2(3)
v4 = v3(1)*pa_t(:,1)+v3(2)*pa_t(:,2)+v3(3)*pa_t(:,3)
v4 = v4 / reciprocal_scale
q2(1:2) = v4(1:2) + center
q2(3) = v4(3)
end subroutine


!
!      %---------------------------%
!         get_rotation_operator
!      %---------------------------%
!
subroutine get_rotation_operator(n,nfold,np,Cm,invCm)
integer, intent(in) :: n, nfold, np
real*8, allocatable, intent(out) :: Cm(:,:), invCm(:,:)
real*8 :: C(3,3), theta
integer i, n_

n_ = n - (n/nfold)*nfold
theta = n_*2.0*pi/nfold
C(1,1:3) = (/cos(theta),-sin(theta), 0.d0/)
C(2,1:3) = (/sin(theta), cos(theta), 0.d0/)
C(3,1:3) = (/0.d0,0.d0,1.d0/)

allocate(Cm(3*np,3*np))
Cm(:,:) = 0.0
do i = 1, np
Cm((i-1)*3+1:(i-1)*3+3,(i-1)*3+1:(i-1)*3+3) = C
enddo
call invMatrix(3*np, Cm, invCm)
end subroutine


!
!     %-----------------------------%
!                Chern
!     %-----------------------------%
!
subroutine get_chern(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS, kmesh, kz)

! POSCAR
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
! MASS
real*8, intent(in) :: Mass(ntype)
! FORCE CONSTANT
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

integer, intent(in) :: kmesh(2)
real*8, intent(in) :: kz

complex*16, allocatable :: Wave(:,:,:,:)
complex*16, allocatable :: U1(:,:,:)
complex*16, allocatable :: U2(:,:,:)
complex*16, allocatable :: F12(:,:,:)

real*8, allocatable :: rchen(:)
integer, allocatable :: ichen(:)

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)

complex*16 :: z1, z2
real*8 :: q(3)
integer :: i, j, k, N1, N2, nband

nband = 3*np
allocate(h(nband,nband),e(nband))

N1 = kmesh(1)
N2 = kmesh(2)

allocate(rchen(nband), ichen(nband))

allocate(Wave(nband,nband,N1,N2))
do i = 1, N1
do j = 1, N2
q(1) = dble(i-1)/(N1-1)
q(2) = dble(j-1)/(N2-1)
q(3) = kz

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)

call zheev_solver(nband,h,e)
Wave(:,:,i,j) = h(:,:)
enddo
enddo

allocate(U1(N1,N2,nband))
allocate(U2(N1,N2,nband))
allocate(F12(N1-1,N2-1,nband))

do k = 1,nband
do j = 1,N2
do i = 1,N1-1
U1(i,j,k)=inner(Wave(:,k,i,j),Wave(:,k,i+1,j))
enddo
enddo

do j = 1,N2-1
do i = 1,N1
U2(i,j,k)=inner(Wave(:,k,i,j),Wave(:,k,i,j+1))
enddo
enddo

do j = 1,N2-1
do i = 1,N1-1
z1=(U1(i,j,k) * U2(i+1,j,k))
z2=(U1(i,j+1,k) * U2(i,j,k))
if(abs(z2).lt.1e-8) then
write(*,*) "Warning: Zero denominator."
endif
F12(i,j,k)= cdlog(z1/z2)
enddo
enddo
rchen(k)=sum(dimag(F12(:,:,k)))/(2.d0*pi)

if (abs(rchen(k)-nint(rchen(k))) < 1e-6) then
ichen(k) = nint(rchen(k))
else
write(*,"(a,i2)") "Warning: non-integer chern number for band ", k
end if
enddo
deallocate(U1,U2,F12,Wave)
do k = 1, nband
write(*,"(f4.2)") rchen(k)
enddo
end subroutine


!
!      %---------------------------%
!            get_Berry_flux
!      %---------------------------%
!
real*8 function get_Berry_flux(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS, start_band,&
&    k0, k1, k2) result (ans)

! POSCAR
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
! MASS
real*8, intent(in) :: Mass(ntype)
! FORCE CONSTANT
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

integer, intent(in) :: start_band

real*8, intent(in) :: k0(3), k1(3), k2(3)


complex*16, allocatable :: Wave(:,:,:,:)
complex*16, allocatable :: U1(:,:)
complex*16, allocatable :: U2(:,:)
complex*16, allocatable :: F12(:,:)

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)

complex*16 :: z1, z2
real*8 :: q(3)
integer :: i, j, k, N1, N2, nband

nband = 3*np
allocate(h(nband,nband),e(nband))
N1 = 20
N2 = 20

allocate(Wave(nband,nband,N1,N2))
do i = 1, N1
do j = 1, N2
q = k0+(i-1)*k1/(N1-1)+(j-1)*k2/(N2-1)

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)

call zheev_solver(nband,h,e)
Wave(:,:,i,j) = h(:,:)
enddo
enddo

allocate(U1(N1,N2))
allocate(U2(N1,N2))
allocate(F12(N1-1,N2-1))

k = start_band
do j = 1,N2
do i = 1,N1-1
U1(i,j)=inner(Wave(:,k,i,j),Wave(:,k,i+1,j))
enddo
enddo

do j = 1,N2-1
do i = 1,N1
U2(i,j)=inner(Wave(:,k,i,j),Wave(:,k,i,j+1))
enddo
enddo

do j = 1,N2-1
do i = 1,N1-1
z1=(U1(i,j) * U2(i+1,j))
z2=(U1(i,j+1) * U2(i,j))
if(abs(z2).lt.1e-8) then
write(*,*) "Warning: Zero denominator."
endif
F12(i,j)= cdlog(z1/z2)
enddo
enddo
ans=sum(dimag(F12(:,:)))/(2.d0*pi)
deallocate(U1,U2,F12,Wave)
end function

end module
