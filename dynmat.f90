!######################################################################
! Module : dynmat
! Version: v0.0
! Author : Q. Xie & J. X. Li
! Date   : 2017-08-21
! Content: dynamical matrix
!######################################################################
module dynmat
use const
use vector, only : check_hermite, symmetrize
use poscar
implicit none

contains


!
!     %--------------------------------%
!            DynamicalMatrix_at_Q
!     %--------------------------------%
!
subroutine DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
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
! K point
real*8, intent(in) :: q(3)

integer, intent(in) :: nband
complex*16, intent(out) :: h(nband,nband)

complex*16 :: phase, hlocal(3,3)
real*8 :: mass_factor, v(3)
integer :: ip, is, jp, js, k, m
integer :: lidx, ridx

h(:,:) = 0.0
do is = 1, ns
do jp = 1, np

ip = s2p(is)
js = p2s(jp)

m = degenercy(is,jp)
mass_factor = sqrt(Mass(s2a(is))*Mass(p2a(jp)))

! Note: v in unit of a
!       q in unit of b
phase = 0.0
do k = 1, m
!      v(1:3) = SRV(is,jp)%v(1:3,k)
v(1:3) = SIV(is,jp)%v(1:3,k)
phase=phase+exp(iz*dot(v,q)*2.0*pi/reciprocal_scale)
enddo
hlocal = FORCE_CONSTANTS(:,:,js,is)*phase/mass_factor/m

lidx=(ip-1)*3
ridx=(jp-1)*3

h(lidx+1:lidx+3,ridx+1:ridx+3)=h(lidx+1:lidx+3,ridx+1:ridx+3)+hlocal
enddo
enddo

call check_hermite(nband,h,1d-2)
call symmetrize(nband,h)
end subroutine

!
!     %---------------------------%
!        Surf Dynamical Matrix
!     %---------------------------%
!
subroutine Surface_DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
&    Mass,FORCE_CONSTANTS,LorR,q,nband,h00,h01)
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: newSRV(ns,np)
type (IV), intent(in) :: newSIV(ns,np)

real*8, intent(in) :: Mass(ntype)

real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)
integer, intent(in) :: LorR
real*8, intent(in) :: q(2)

integer, intent(in) :: nband
complex*16, intent(out) :: h00(nband,nband), h01(nband,nband)

complex*16 :: phase, hlocal(3,3)
real*8 :: mass_factor, w(3), kdotr
integer :: ip, is, jp, js, k, m
integer :: lidx, ridx

h00(:,:) = 0.0
do is = 1, ns
do jp = 1, np

ip = s2p(is)
js = p2s(jp)

mass_factor = sqrt(Mass(s2a(is))*Mass(p2a(jp)))

m = degenercy(is,jp)

! Note: v in unit of surfa
!       q in unit of surfb
phase = 0.0
do k = 1, m
if (newSIV(is,jp)%v(3,k) /= 0) cycle
!      w = newSRV(is,jp)%v(:,k)
w = newSIV(is,jp)%v(:,k)
kdotr = q(1)*w(1)+q(2)*w(2)
phase=phase+exp(iz*kdotr*2.0*pi/reciprocal_scale)
enddo
hlocal = FORCE_CONSTANTS(:,:,js,is)*phase/mass_factor/m

lidx=(ip-1)*3
ridx=(jp-1)*3

h00(lidx+1:lidx+3,ridx+1:ridx+3)=h00(lidx+1:lidx+3,ridx+1:ridx+3)+hlocal
enddo
enddo
call check_hermite(nband,h00,1d-2)
call symmetrize(nband,h00)

h01(:,:) = 0.0
do is = 1, ns
do jp = 1, np

! s2p map
ip = s2p(is)
js = p2s(jp)

mass_factor = sqrt(Mass(s2a(is))*Mass(p2a(jp)))

m = degenercy(is,jp)

phase = 0.0
do k = 1, m
if (newSIV(is,jp)%v(3,k) /= LorR) cycle  ! -1 1 mean different surfaces
!      w = newSRV(is,jp)%v(:,k)
w = newSIV(is,jp)%v(:,k)
kdotr = q(1)*w(1)+q(2)*w(2)
phase=phase+exp(iz*kdotr*2.0*pi/reciprocal_scale)
enddo
hlocal = FORCE_CONSTANTS(:,:,js,is)*phase/mass_factor/m

lidx = (ip-1)*3
ridx = (jp-1)*3

h01(lidx+1:lidx+3,ridx+1:ridx+3)=h01(lidx+1:lidx+3,ridx+1:ridx+3)+hlocal
enddo
enddo
return
end subroutine

end module

