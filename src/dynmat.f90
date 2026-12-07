!######################################################################
! Module : dynmat
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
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
!        Surface layer range
!     %---------------------------%
!     Largest |z'| among the image vectors in the surface basis: the number of unit
!     layers a principal layer needs so that only neighbouring principal layers couple.
integer function surface_layer_range(ns,np,degenercy,newSIV) result(nrange)
integer, intent(in) :: ns, np
integer, intent(in) :: degenercy(ns,np)
type (IV), intent(in) :: newSIV(ns,np)
integer :: is, jp, k
nrange = 1
do is = 1, ns
do jp = 1, np
do k = 1, degenercy(is,jp)
nrange = max(nrange, abs(newSIV(is,jp)%v(3,k)))
enddo
enddo
enddo
end function

!
!     %---------------------------%
!        Surf Dynamical Matrix
!     %---------------------------%
!     hm(:,:,l) couples a unit layer to the unit layer l steps into the bulk
!     (image vectors with z' = LorR*l), l = 0..nrange; couplings in the opposite
!     direction are their Hermitian conjugates.
subroutine Surface_DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
&    Mass,FORCE_CONSTANTS,LorR,q,nband,nrange,hm)
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: newSRV(ns,np)
type (IV), intent(in) :: newSIV(ns,np)

real*8, intent(in) :: Mass(ntype)

real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)
integer, intent(in) :: LorR
real*8, intent(in) :: q(2)

integer, intent(in) :: nband, nrange
complex*16, intent(out) :: hm(nband,nband,0:nrange)

complex*16 :: phase(0:nrange), hlocal(3,3)
real*8 :: mass_factor, w(3), kdotr
integer :: ip, is, jp, js, k, l, m
integer :: lidx, ridx

hm(:,:,:) = 0.0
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
l = LorR*newSIV(is,jp)%v(3,k)  ! LorR = -1, 1 mean different surfaces
if (l < 0 .or. l > nrange) cycle
w = newSIV(is,jp)%v(:,k)
kdotr = q(1)*w(1)+q(2)*w(2)
phase(l)=phase(l)+exp(iz*kdotr*2.0*pi/reciprocal_scale)
enddo

lidx=(ip-1)*3
ridx=(jp-1)*3

do l = 0, nrange
hlocal = FORCE_CONSTANTS(:,:,js,is)*phase(l)/mass_factor/m
hm(lidx+1:lidx+3,ridx+1:ridx+3,l)=hm(lidx+1:lidx+3,ridx+1:ridx+3,l)+hlocal
enddo
enddo
enddo
call check_hermite(nband,hm(:,:,0),1d-2)
call symmetrize(nband,hm(:,:,0))
end subroutine

!
!     %---------------------------%
!        Principal layer
!     %---------------------------%
!     A principal layer of nrange unit layers: h00 couples the unit layers inside it,
!     h01 couples it to the next principal layer into the bulk.
subroutine principal_layer(nband,nrange,hm,h00,h01)
integer, intent(in) :: nband, nrange
complex*16, intent(in) :: hm(nband,nband,0:nrange)
complex*16, intent(out) :: h00(nband*nrange,nband*nrange), h01(nband*nrange,nband*nrange)
integer :: a, b, d, ra, rb

h00 = 0.0
h01 = 0.0
do b = 0, nrange-1
do a = 0, nrange-1
ra = a*nband
rb = b*nband
d = b - a
if (d >= 0) then
h00(ra+1:ra+nband,rb+1:rb+nband) = hm(:,:,d)
else
h00(ra+1:ra+nband,rb+1:rb+nband) = transpose(conjg(hm(:,:,-d)))
end if
d = nrange + b - a
if (d <= nrange) h01(ra+1:ra+nband,rb+1:rb+nband) = hm(:,:,d)
enddo
enddo
end subroutine

end module

