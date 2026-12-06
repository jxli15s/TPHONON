!######################################################################
! Module : Berry Curvature
! Version: v0.0
! Author : Q. Xie & J. X. Li
! Date   : 2017-08-21
! Content:
!
! NEED TO BE REWRITTEN ...
!
!######################################################################
module berry
use const, only : iz, pi, eps
use algebra, only : sort
use kpt, only : cart2dirt, dirt2cart
use poscar
use vector
use dynmat, only : DynamicalMatrix_at_Q
implicit none


! Berry curvature
real*8, allocatable :: BerryCurvature(:,:,:,:) ! xyz band, i, j
real*8 maxBC(3)


contains


!
!     %--------------------------------%
!           calculate berry curvature
!     %--------------------------------%
!
subroutine get_Berry(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,qmesh,n,KplaneD,BerryCurvature,MaxBC)
! POSCAR
integer, intent(in) :: ntype, np, ns, n
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

real*8, intent(in) :: deltaXYZ(4,3)
integer, intent(in) :: qmesh(2)
real*8, intent(in) :: KplaneD(n,3)
real*8, allocatable :: BerryCurvature(:,:,:,:)
real*8, allocatable :: berry_(:,:)
real*8, intent(out) :: maxBC(3)

real*8 :: q(3)
integer :: i, j, k, l, N1, N2, nband

N1 = qmesh(1)
N2 = qmesh(2)

nband = 3*np
allocate(BerryCurvature(3,nband,N1,N2))
do j = 1, N2
do i = 1, N1
! q in unit of 2pi
! q start at k0 and sample k1 k2 plane
q = KplaneD(:,1) &
& + KplaneD(:,2)*(i-1)/dble(N1-1) &
& + KplaneD(:,3)*(j-1)/dble(N2-1) ! Notice N1 and N2-1

call get_Berry_at_Q(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,berry_)

do k = 1, nband
do l = 1, 3
!BerryCurvature(l,k,i,j) = log(abs(berry_(l,k)))*(berry_(l,k)/abs(berry_(l,k)))
BerryCurvature(l,k,i,j) = berry_(l,k)
enddo
enddo
deallocate(berry_)

enddo
enddo

!maxBC(1) = maxval(BerryCurvature(1,:,:,:)) * max(N1,N2)
!maxBC(2) = maxval(BerryCurvature(2,:,:,:)) * max(N1,N2)
!maxBC(3) = maxval(BerryCurvature(3,:,:,:)) * max(N1,N2)

call data_optimize(qmesh,nband,BerryCurvature,maxBC)

return
end subroutine


!
!     %-----------------------%
!           data optimize
!     %-----------------------%
!
subroutine data_optimize(qmesh,nband,BerryCurvature,maxBC)
integer, intent(in) :: qmesh(2), nband
real*8, intent(inout) :: BerryCurvature(3,nband,qmesh(1),qmesh(2))
real*8, intent(out) :: maxBC(3)

real*8 :: work(qmesh(1)*qmesh(2)*nband), s
integer i, j, k, l, icount, m, n

real*8, parameter :: keep_ratio = 0.9

n = qmesh(1)*qmesh(2)*nband
m = int(keep_ratio*n)

do l = 1, 3

icount = 0
do j = 1, qmesh(2)
do i = 1, qmesh(1)
do k = 1, nband
icount = icount + 1
work(icount) = abs(BerryCurvature(l,k,i,j))
enddo
enddo
enddo

call sort(n,work)
maxBC(l) = work(m)

do j = 1, qmesh(2)
do i = 1, qmesh(1)
do k = 1, nband
if ( abs(BerryCurvature(l,k,i,j)) > maxBC(l)) then
s = BerryCurvature(l,k,i,j) / abs(BerryCurvature(l,k,i,j))
BerryCurvature(l,k,i,j) = maxBC(l) * s
end if
enddo
enddo
enddo

maxBC(l) = maxBC(l)*max(qmesh(1),qmesh(2))*5 ! for plot purpose

enddo
end subroutine








!
!       %------------------%
!           get berry2
!       %------------------%
!
subroutine get_berry2(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,qmesh,q,iband,radius)
! POSCAR
real*8, intent(in) :: pa(3,3), pb(3,3)
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
! MASS
real*8, intent(in) :: Mass(ntype)
! FORCE CONSTANTS
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

real*8, intent(in) :: deltaXYZ(4,3)
integer, intent(in) :: qmesh(2)
real*8, intent(in) :: q(3), radius
integer, intent(in) :: iband
! BANDS
!real*8, intent(in) :: Yscale ! VaspToCm or VaspToTHz
!real*8, allocatable, intent(out) :: GAP(:,:)

external :: zheev_solver

real*8 :: xC(3), yC(3), zC(3), xD(3), yD(3), zD(3), vC(3), qC(3), v(3), gap
complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:), berry_(:,:)
real*8, allocatable :: bands(:)
integer :: i, j, k, l, N1, N2, nband

nband = 3*np
allocate(bands(nband))
allocate(h(nband,nband),e(nband))

N1 = qmesh(1)
N2 = qmesh(2)

xC = radius * (/1.0, 0.0, 0.0/)
yC = radius * (/0.0, 1.0, 0.0/)
zC = radius * (/0.0, 0.0, 1.0/)
call cart2dirt(3,pa,pb,xC,xD)
call cart2dirt(3,pa,pb,yC,yD)
call cart2dirt(3,pa,pb,zC,zD)

call dirt2cart(3,pa,pb,q,qC)

allocate(BerryCurvature(3,2,N1,N2))
do j = 1, N2
do i = 1, N1
v = q + (dble(i-1)/(N1-1)-0.5)*xD + (dble(j-1)/(N2-1)-0.5)*yD

call get_Berry_at_Q(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,v,berry_)

vC = qC + (dble(i-1)/(N1-1)-0.5)*xC + (dble(j-1)/(N2-1)-0.5)*yC

BerryCurvature(:,1,i,j) = berry_(:,iband)
BerryCurvature(:,2,i,j) = berry_(:,iband+1)

!write(12,"(2f12.6,3e15.6)") vC(1:2), berry_(:,iband)
!write(13,"(2f12.6,3e15.6)") vC(1:2), berry_(:,iband+1)
deallocate(berry_)
enddo
!write(12,"(a)")
!write(13,"(a)")
enddo
!close(12)
!close(13)


call data_optimize(qmesh,2,BerryCurvature,maxBC)

open(unit=12,file="berryxy.dat",status="unknown")
do j = 1, N2
do i = 1, N1
v = q + (dble(i-1)/(N1-1)-0.5)*xD + (dble(j-1)/(N2-1)-0.5)*yD
!vC = qC + (dble(i-1)/(N1-1)-0.5)*xC + (dble(j-1)/(N2-1)-0.5)*yC

vC = (dble(i-1)/(N1-1)-0.5)*xC + (dble(j-1)/(N2-1)-0.5)*yC
write(12,"(2f12.6,3e15.6,4x,3e15.6)") vC(1:2), BerryCurvature(:,1,i,j)/maxBC, &
& BerryCurvature(:,2,i,j)/maxBC
enddo
write(12,"(a)")
enddo
close(12)


do j = 1, N2
do i = 1, N1
v = q + (dble(i-1)/(N1-1)-0.5)*yD + (dble(j-1)/(N2-1)-0.5)*zD

call get_Berry_at_Q(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,v,berry_)

vC = qC + (dble(i-1)/(N1-1)-0.5)*yC + (dble(j-1)/(N2-1)-0.5)*zC

BerryCurvature(:,1,i,j) = berry_(:,iband)
BerryCurvature(:,2,i,j) = berry_(:,iband+1)

deallocate(berry_)
enddo
enddo


call data_optimize(qmesh,2,BerryCurvature,maxBC)


open(unit=12,file="berryyz.dat",status="unknown")
do j = 1, N2
do i = 1, N1
v = q + (dble(i-1)/(N1-1)-0.5)*yD + (dble(j-1)/(N2-1)-0.5)*zD
!vC = qC + (dble(i-1)/(N1-1)-0.5)*yC + (dble(j-1)/(N2-1)-0.5)*zC

vC = (dble(i-1)/(N1-1)-0.5)*yC + (dble(j-1)/(N2-1)-0.5)*zC
write(12,"(2f12.6,3e15.6,4x,3e15.6)") vC(2:3), BerryCurvature(:,1,i,j)/maxBC, &
& BerryCurvature(:,2,i,j)/maxBC
enddo
write(12,"(a)")
enddo
close(12)


do j = 1, N2
do i = 1, N1
v = q + (dble(i-1)/(N1-1)-0.5)*zD + (dble(j-1)/(N2-1)-0.5)*xD

call get_Berry_at_Q(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,v,berry_)

vC = qC + (dble(i-1)/(N1-1)-0.5)*zC + (dble(j-1)/(N2-1)-0.5)*xC
BerryCurvature(:,1,i,j) = berry_(:,iband)
BerryCurvature(:,2,i,j) = berry_(:,iband+1)

deallocate(berry_)
enddo
enddo


call data_optimize(qmesh,2,BerryCurvature,maxBC)

open(unit=12,file="berryzx.dat",status="unknown")
do j = 1, N2
do i = 1, N1
v = q + (dble(i-1)/(N1-1)-0.5)*zD + (dble(j-1)/(N2-1)-0.5)*xD
!vC = qC + (dble(i-1)/(N1-1)-0.5)*zC + (dble(j-1)/(N2-1)-0.5)*xC

vC = (dble(i-1)/(N1-1)-0.5)*zC + (dble(j-1)/(N2-1)-0.5)*xC
write(12,"(2f12.6,3e15.6,4x,3e15.6)") vC(3), vC(1), BerryCurvature(:,1,i,j)/maxBC, &
& BerryCurvature(:,2,i,j)/maxBC
enddo
write(12,"(a)")
enddo
close(12)

deallocate(h,e)
end subroutine





!
!     %----------------------------%
!           Berry Curvature at Q
!     %----------------------------%
!
subroutine get_Berry_at_Q(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,berry_)
! POSCAR
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

real*8, intent(in) :: deltaXYZ(4,3), q(3)
real*8, allocatable :: berry_(:,:)

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)
real*8 :: r

! three velocity operator
complex*16, allocatable :: v1(:,:), v2(:,:), v3(:,:)
integer :: nband, m, n, i
complex*16 v1mn, v2nm, v1nm, v2mn, v3mn, v3nm, berr(3)

nband = 3*np
call get_velocity(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,nband,v1,v2,v3)

allocate(h(nband,nband),e(nband))
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
call zheev_solver(nband,h,e)

allocate(berry_(3,nband))
do n = 1, nband
berr = 0.0
do m = 1, nband
if (m == n) cycle
v1nm = vmv(h(:,n),v1,h(:,m))
v1mn = vmv(h(:,m),v1,h(:,n))

v2nm = vmv(h(:,n),v2,h(:,m))
v2mn = vmv(h(:,m),v2,h(:,n))

v3nm = vmv(h(:,n),v3,h(:,m))
v3mn = vmv(h(:,m),v3,h(:,n))

berr(1) =  berr(1) + (v2nm * v3mn - v2mn * v3nm) / ((e(n)-e(m))**2 + 1e-8)
berr(2) =  berr(2) + (v3nm * v1mn - v3mn * v1nm) / ((e(n)-e(m))**2 + 1e-8)
berr(3) =  berr(3) + (v1nm * v2mn - v1mn * v2nm) / ((e(n)-e(m))**2 + 1e-8)
enddo


do i = 1, 3
if ( real(berr(i)) > 1e-4 ) then
  write(*,"(a,2f12.6)") " Error: Wrong berry curvature ", berr(i)
  stop
end if
berry_(i,n) = real( berr(i) / iz )
enddo

!r = norm(berry_(:,n))
!berry_(:,n) = berry_(:,n) / r
enddo
deallocate(h,e)
deallocate(v1,v2,v3)
return
end subroutine



!
!     %----------------------------%
!           get velocity
!     %----------------------------%
!
subroutine get_velocity(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,nband,v1,v2,v3)
! POSCAR
integer, intent(in) :: ntype, np, ns, nband
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

! step is the delta X Y Z in pb basis
! lstep is the length
real*8, intent(in) :: deltaXYZ(4,3)
real*8, intent(in) :: q(3)
complex*16, allocatable :: v1(:,:), v2(:,:), v3(:,:)

! choose velocity1 or 2
call get_velocity1(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,nband,v1,v2,v3)

end subroutine


!
!     %--------------------------------%
!       set derivation steo in K space
!     %--------------------------------%
!        the 4th is the length
subroutine set_derivation_step(pa,pb,deltaXYZ)
real*8, intent(in) :: pa(3,3), pb(3,3)
real*8, intent(out) :: deltaXYZ(4,3)
real*8 :: pa_t(3,3), v(3)
integer i

do i = 1, 3
deltaXYZ(4,i) = 0.005 * norm(pb(:,i))
enddo

pa_t = transpose(pa)
v = deltaXYZ(4,1) * (/1.0, 0.0, 0.0/) ! x step in cart
v = v / reciprocal_scale
deltaXYZ(1:3,1) = v(1) * pa_t(:,1) + v(2) * pa_t(:,2) + v(3) * pa_t(:,3)

v = deltaXYZ(4,2) * (/0.0, 1.0, 0.0/) ! y step in cart
v = v / reciprocal_scale
deltaXYZ(1:3,2) = v(1) * pa_t(:,1) + v(2) * pa_t(:,2) + v(3) * pa_t(:,3)

v = deltaXYZ(4,3) * (/0.0, 0.0, 1.0/) ! z step in cart
v = v / reciprocal_scale
deltaXYZ(1:3,3) = v(1) * pa_t(:,1) + v(2) * pa_t(:,2) + v(3) * pa_t(:,3)
end subroutine

!
!     %----------------------------%
!           get velocity1
!     %----------------------------%
!
subroutine get_velocity1(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,nband,v1,v2,v3)
! POSCAR
integer, intent(in) :: ntype, np, ns, nband
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

! step is the delta X Y Z in pb basis
! lstep is the length
real*8, intent(in) :: deltaXYZ(4,3)
real*8, intent(in) :: q(3)
complex*16, allocatable :: v1(:,:), v2(:,:), v3(:,:)

complex*16, allocatable :: h1(:,:), h2(:,:)
real*8 :: q1(3), q2(3)

allocate(v1(nband,nband), v2(nband,nband), v3(nband,nband))

allocate(h1(nband,nband),h2(nband,nband))
! calculate v1
q1 = q - deltaXYZ(1:3,1)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q1,nband,h1)
q2 = q + deltaXYZ(1:3,1)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q2,nband,h2)
v1 = (h2 - h1) / (2.0*deltaXYZ(4,1))
call check_hermite(nband,v1,1d-6)

! calculate v2
q1 = q - deltaXYZ(1:3,2)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q1,nband,h1)
q2 = q + deltaXYZ(1:3,2)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q2,nband,h2)
v2 = (h2 - h1) / (2.0*deltaXYZ(4,2))
call check_hermite(nband,v2,1d-6)

! calculate v3
q1 = q - deltaXYZ(1:3,3)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q1,nband,h1)
q2 = q + deltaXYZ(1:3,3)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q2,nband,h2)
v3 = (h2 - h1) / (2.0*deltaXYZ(4,3))
call check_hermite(nband,v3,1d-6)

deallocate(h1,h2)
end subroutine

!
!     %----------------------------%
!           get velocity2
!     %----------------------------%
!      in b1 b2 b3 direction
!      not x y z
subroutine get_velocity2(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,nband,v1,v2,v3)
! POSCAR
integer, intent(in) :: ntype, np, ns, nband
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

real*8, intent(in) :: deltaXYZ(4,3), q(3)
complex*16, allocatable :: v1(:,:), v2(:,:), v3(:,:)

complex*16, allocatable :: h1(:,:), h2(:,:)
real*8 :: q1(3), q2(3), delta_q(3), coef

allocate(v1(nband,nband), v2(nband,nband), v3(nband,nband))
allocate(h1(nband,nband),h2(nband,nband))

! calculate v1
coef = 0.001
delta_q = coef * (/1.0, 0.0, 0.0/)
q1 = q - delta_q
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q1,nband,h1)
q2 = q + delta_q
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q2,nband,h2)
v1 = (h2 - h1) / (2.0*coef)
call check_hermite(nband,v1,1d-6)

! calculate v2
delta_q = coef * (/0.0, 1.0, 0.0/)
q1 = q - delta_q
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q1,nband,h1)
q2 = q + delta_q
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q2,nband,h2)
v2 = (h2 - h1) / (2.0*coef)
call check_hermite(nband,v2,1d-6)

! calculate v3
delta_q = coef * (/0.0, 0.0, 1.0/)
q1 = q - delta_q
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q1,nband,h1)
q2 = q + delta_q
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q2,nband,h2)
v3 = (h2 - h1) / (2.0*coef)
call check_hermite(nband,v3,1d-6)
deallocate(h1,h2)
end subroutine


!
!     %-----------------------------------------%
!              write berry
!     %-----------------------------------------%
!
subroutine write_berry(fn,qmesh,n,KplaneC,nband,BerryCurvature)
character(*), intent(in) :: fn
integer, intent(in) :: n
real*8, intent(in) :: KplaneC(n,3)
integer, intent(in) :: qmesh(2), nband
real*8, intent(in) :: BerryCurvature(3,nband,qmesh(1),qmesh(2))

real*8 x(3), y(3), v(3), qx, qy
integer :: i, j, k, N1, N2
character ch4*4

! define a new plane spanned by k1 and k2
v = KplaneC(:,2)
x = v / norm(v)  ! in cart

v = KplaneC(:,3)
v = v - dot(v,x) * x
y = v / norm(v)

N1 = qmesh(1)
N2 = qmesh(2)
write(*,"(a)") " Write wannier center to berry#.dat"
do k = 1, nband
write(ch4,"(i4)") k
open(unit=11,file=fn//trim(adjustl(ch4))//".dat",status="replace")
do j = 1, N2
do i = 1, N1
v = KplaneC(:,1) &
& + KplaneC(:,2)*(i-1)/dble(N1-1) &
& + KplaneC(:,3)*(j-1)/dble(N2-1) ! Notice N1 and N2-1
qx = dot(v,x)
qy = dot(v,y)
write(11,"(2f12.6,3e15.6)") qx, qy, BerryCurvature(1:3,k,i,j)
enddo
write(11,*)
!write(11,*)
enddo
close(11)
enddo
end subroutine



!
!     %-----------------------------------------%
!              write berry
!     %-----------------------------------------%
!
subroutine write_berry2(fn,qmesh,n,KplaneC,nband,BerryCurvature)
character(*), intent(in) :: fn
integer, intent(in) :: n
real*8, intent(in) :: KplaneC(n,3)
integer, intent(in) :: qmesh(2), nband
real*8, intent(in) :: BerryCurvature(3,nband,qmesh(1),qmesh(2))

real*8 :: q(3)
integer :: i, j, k, N1, N2
character ch4*4

N1 = qmesh(1)
N2 = qmesh(2)
write(*,"(a)") " Write wannier center to berry#.dat"
do k = 1, nband
write(ch4,"(i4)") k
open(unit=11,file=fn//trim(adjustl(ch4))//".dat",status="replace")
do j = 1, qmesh(2)
do i = 1, qmesh(1)

!q = KplaneC(:,1) &
!& + KplaneC(:,2)*(i-1)/dble(N1-1) &
!& + KplaneC(:,3)*(j-1)/dble(N2-1) ! Notice N1 and N2-1

q = KplaneC(:,2)*(i-1)/dble(N1-1) &
& + KplaneC(:,3)*(j-1)/dble(N2-1) ! Notice N1 and N2-1

write(11,"(3f12.6,3e15.6)") q, BerryCurvature(1:3,k,i,j)
enddo
write(11,*)
!write(11,*)
enddo
close(11)
enddo
end subroutine

!
!     %--------------------------%
!             plot berry
!     %--------------------------%
!
subroutine plot_berry(fn,maxBC)
character(*), intent(in) :: fn
real*8 :: maxBC(3)


! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script -> "//fn//".gnu"
open(unit=25, file=fn//".gnu", status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,"(a)") "set style line 1   lc rgb '#ffffff' lt 1 lw 1 # white"
write(25,"(a)") "set style line 2   lc rgb '#000000' lt 1 lw 1 # black"
write(25,"(a)") "set style line 3   lc rgb '#dd181f' lt 1 lw 1 # red"
write(25,"(a)") "set style line 4   lc rgb '#0060ad' lt 1 lw 1 # blue"
write(25,"(a)") "set style line 5   lc rgb '#006400' lt 1 lw 1 # dark-green"
write(25,"(a)") "set style line 6   lc rgb '#b8860b' lt 1 lw 1 # dark-goldenrod"
write(25,"(a)") "set style line 7   lc rgb '#c000ff' lt 1 lw 1 # dark-magenta"
write(25,"(a)") "set style line 8   lc rgb '#00eeee' lt 1 lw 1 # dark-cyan"
write(25,"(a)") "set style line 9   lc rgb '#c04000' lt 1 lw 1 # dark-orange"
write(25,"(a)") "set style line 53  lc rgb '#e5e5e5' lt 1 lw 1 # grey90"
write(25,"(a)")
write(25,'(a)') "unset border"
write(25,'(a)') "unset key"
write(25,'(a)') "#set size ratio -1"
write(25,'(a)')
write(25,"(a)") "set pm3d map"
write(25,"(a)") "#set pm3d depth lignting"
write(25,"(a)") "set ticslevel 0"
write(25,"(a)") "#set cbrange [ 0 : 1 ]"
write(25,"(a)") "#set palette defined (0 'white', 1 'black')"
write(25,"(a)") "set palette defined (-1 'blue', 0 'white', 1 'red')"
write(25,"(a)") "#set palette defined (-1  '#a0b6cd', 0 'white', 1 '#a08020')"
write(25,"(a)") "#set palette defined (-1 'black',  0 'red', 1 'yellow')"
write(25,"(a)") "#load 'viridis.pal'"
write(25,"(a)") "#load 'plasma.pal'"
write(25,"(a)") "#load 'magma.pal'"
write(25,"(a)") "#load 'inferno.pal'"
write(25,"(a)") "#load 'parula.pal'"
write(25,"(a)") "set pm3d interpolate 0, 0"
write(25,'(a)')
write(25,'(a)') 'file = "berry1.dat"'
write(25,'(a)')
write(25,'(a)') "unset xlabel"
write(25,'(a)') "unset ylabel"
write(25,'(a)') "unset xtics"
write(25,'(a)') "unset ytics"
write(25,'(a)') "unset colorbox"
write(25,'(a)')

write(25,'(a)') "set multiplot layout 1, 3"
write(25,'(a)')
write(25,'(a)') "splot \"
write(25,'(a)') 'file using 1:2:3 with pm3d'

write(25,'(a)') "splot \"
write(25,'(a)') 'file using 1:2:4 with pm3d'

write(25,'(a)') "splot \"
write(25,'(a)') 'file using 1:2:5 with pm3d'

write(25,'(a)')
write(25,'(a)') "unset multiplot"
write(25,'(a)')
close(25)


! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script -> "//fn//"xy.gnu"
open(unit=25, file=fn//"xy.gnu", status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,"(a)") "set style line 1   lc rgb '#ffffff' lt 1 lw 1 # white"
write(25,"(a)") "set style line 2   lc rgb '#000000' lt 1 lw 1 # black"
write(25,"(a)") "set style line 3   lc rgb '#dd181f' lt 1 lw 1 # red"
write(25,"(a)") "set style line 4   lc rgb '#0060ad' lt 1 lw 1 # blue"
write(25,"(a)") "set style line 5   lc rgb '#006400' lt 1 lw 1 # dark-green"
write(25,"(a)") "set style line 6   lc rgb '#b8860b' lt 1 lw 1 # dark-goldenrod"
write(25,"(a)") "set style line 7   lc rgb '#c000ff' lt 1 lw 1 # dark-magenta"
write(25,"(a)") "set style line 8   lc rgb '#00eeee' lt 1 lw 1 # dark-cyan"
write(25,"(a)") "set style line 9   lc rgb '#c04000' lt 1 lw 1 # dark-orange"
write(25,"(a)") "set style line 53  lc rgb '#e5e5e5' lt 1 lw 1 # grey90"
write(25,"(a)")
write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "#set size ratio -1"
write(25,'(a)')
write(25,'(a)') "set style arrow  3   head filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  4   head filled size screen 0.02,15,30 ls  4 lw 1" 
write(25,'(a)') "set style arrow  5   head filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)') "set style arrow  6 nohead filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  7 nohead filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  8 nohead filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)')
write(25,'(a,e15.6)') "a = 0.5"
write(25,'(a,e15.6)') "scalexy = a * ", max(maxBC(1),maxBC(2))
write(25,'(a,e15.6)') "scaleyz = a * ", max(maxBC(2),maxBC(3))
write(25,'(a,e15.6)') "scalezx = a * ", max(maxBC(3),maxBC(1))
write(25,'(a)')
write(25,'(a)') 'file = "berry1.dat"'
write(25,'(a)')
write(25,'(a)') 'set xlabel "{/Symbol W}_x"'
write(25,'(a)') 'set ylabel "{/Symbol W}_y"'
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $3/scalexy):( $4/scalexy) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$3/scalexy):(-$4/scalexy) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a)')
close(25)



! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script -> "//fn//"yz.gnu"
open(unit=25, file=fn//"yz.gnu", status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,"(a)") "set style line 1   lc rgb '#ffffff' lt 1 lw 1 # white"
write(25,"(a)") "set style line 2   lc rgb '#000000' lt 1 lw 1 # black"
write(25,"(a)") "set style line 3   lc rgb '#dd181f' lt 1 lw 1 # red"
write(25,"(a)") "set style line 4   lc rgb '#0060ad' lt 1 lw 1 # blue"
write(25,"(a)") "set style line 5   lc rgb '#006400' lt 1 lw 1 # dark-green"
write(25,"(a)") "set style line 6   lc rgb '#b8860b' lt 1 lw 1 # dark-goldenrod"
write(25,"(a)") "set style line 7   lc rgb '#c000ff' lt 1 lw 1 # dark-magenta"
write(25,"(a)") "set style line 8   lc rgb '#00eeee' lt 1 lw 1 # dark-cyan"
write(25,"(a)") "set style line 9   lc rgb '#c04000' lt 1 lw 1 # dark-orange"
write(25,"(a)") "set style line 53  lc rgb '#e5e5e5' lt 1 lw 1 # grey90"
write(25,"(a)")
write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "#set size ratio -1"
write(25,'(a)')
write(25,'(a)') "set style arrow  3   head filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  4   head filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  5   head filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)') "set style arrow  6 nohead filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  7 nohead filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  8 nohead filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)')
write(25,'(a,e15.6)') "a = 0.5"
write(25,'(a,e15.6)') "scalexy = a*", max(maxBC(1),maxBC(2))
write(25,'(a,e15.6)') "scaleyz = a*", max(maxBC(2),maxBC(3))
write(25,'(a,e15.6)') "scalezx = a*", max(maxBC(3),maxBC(1))
write(25,'(a)')
write(25,'(a)') 'file = "berry1.dat"'
write(25,'(a)')
write(25,'(a)') 'set xlabel "{/Symbol W}_y"'
write(25,'(a)') 'set ylabel "{/Symbol W}_z"'
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $4/scaleyz):( $5/scaleyz) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$4/scaleyz):(-$5/scaleyz) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a)')
close(25)



! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script -> "//fn//"xz.gnu"
open(unit=25, file=fn//"xz.gnu", status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,"(a)") "set style line 1   lc rgb '#ffffff' lt 1 lw 1 # white"
write(25,"(a)") "set style line 2   lc rgb '#000000' lt 1 lw 1 # black"
write(25,"(a)") "set style line 3   lc rgb '#dd181f' lt 1 lw 1 # red"
write(25,"(a)") "set style line 4   lc rgb '#0060ad' lt 1 lw 1 # blue"
write(25,"(a)") "set style line 5   lc rgb '#006400' lt 1 lw 1 # dark-green"
write(25,"(a)") "set style line 6   lc rgb '#b8860b' lt 1 lw 1 # dark-goldenrod"
write(25,"(a)") "set style line 7   lc rgb '#c000ff' lt 1 lw 1 # dark-magenta"
write(25,"(a)") "set style line 8   lc rgb '#00eeee' lt 1 lw 1 # dark-cyan"
write(25,"(a)") "set style line 9   lc rgb '#c04000' lt 1 lw 1 # dark-orange"
write(25,"(a)") "set style line 53  lc rgb '#e5e5e5' lt 1 lw 1 # grey90"
write(25,"(a)")
write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "#set size ratio -1"
write(25,'(a)')
write(25,'(a)') "set style arrow  3   head filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  4   head filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  5   head filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)') "set style arrow  6 nohead filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  7 nohead filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  8 nohead filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)')
write(25,'(a,e15.6)') "a = 0.5"
write(25,'(a,e15.6)') "scalexy = a*", max(maxBC(1),maxBC(2))
write(25,'(a,e15.6)') "scaleyz = a*", max(maxBC(2),maxBC(3))
write(25,'(a,e15.6)') "scalezx = a*", max(maxBC(3),maxBC(1))
write(25,'(a)')
write(25,'(a)') 'file = "berry1.dat"'
write(25,'(a)')
write(25,'(a)') 'set xlabel "{/Symbol W}_x"'
write(25,'(a)') 'set ylabel "{/Symbol W}_z"'
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $3/scalezx):( $5/scalezx) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$3/scalezx):(-$5/scalezx) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a)')
close(25)

end subroutine


!
!     %--------------------------%
!             plot berry
!     %--------------------------%
!
subroutine plot_berry2(fn)
character(*), intent(in) :: fn
integer i

! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script -> "//fn//".gnu"
open(unit=25, file=fn//".gnu", status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,"(a)") "set style line 1   lc rgb '#ffffff' lt 1 lw 1 # white"
write(25,"(a)") "set style line 2   lc rgb '#000000' lt 1 lw 1 # black"
write(25,"(a)") "set style line 3   lc rgb '#dd181f' lt 1 lw 1 # red"
write(25,"(a)") "set style line 4   lc rgb '#0060ad' lt 1 lw 1 # blue"
write(25,"(a)") "set style line 5   lc rgb '#006400' lt 1 lw 1 # dark-green"
write(25,"(a)") "set style line 6   lc rgb '#b8860b' lt 1 lw 1 # dark-goldenrod"
write(25,"(a)") "set style line 7   lc rgb '#c000ff' lt 1 lw 1 # dark-magenta"
write(25,"(a)") "set style line 8   lc rgb '#00eeee' lt 1 lw 1 # dark-cyan"
write(25,"(a)") "set style line 9   lc rgb '#c04000' lt 1 lw 1 # dark-orange"
write(25,"(a)") "set style line 53  lc rgb '#e5e5e5' lt 1 lw 1 # grey90"
write(25,"(a)")
write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "#set size ratio -1"
write(25,'(a)')
write(25,'(a)') "set style arrow  3   head filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  4   head filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  5   head filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)') "set style arrow  6 nohead filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  7 nohead filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  8 nohead filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)')
write(25,'(a,e15.6)') "a = 0.5"
write(25,'(a,e15.6)') "scale = a*500"
write(25,'(a)') 'file = "berryxy.dat"'
write(25,'(a)')
write(25,'(a)') "set multiplot layout 2, 3"
write(25,'(a)')
write(25,'(a)') "set xlabel 'k_x'"
write(25,'(a)') "set ylabel 'k_y'"
write(25,'(a)')
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $3/scale):( $4/scale) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$3/scale):(-$4/scale) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $6/scale):( $7/scale) with vectors arrowstyle  4,\'
write(25,'(a)') 'file using 1:2:(-$6/scale):(-$7/scale) with vectors arrowstyle  7'
write(25,'(a)')
write(25,'(a)')
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $3/scale):( $4/scale) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$3/scale):(-$4/scale) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $6/scale):( $7/scale) with vectors arrowstyle  4,\'
write(25,'(a)') 'file using 1:2:(-$6/scale):(-$7/scale) with vectors arrowstyle  7'
write(25,'(a)')
write(25,'(a)')
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $3/scale):( $4/scale) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$3/scale):(-$4/scale) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $6/scale):( $7/scale) with vectors arrowstyle  4,\'
write(25,'(a)') 'file using 1:2:(-$6/scale):(-$7/scale) with vectors arrowstyle  7'
write(25,'(a)')
write(25,'(a)') "unset multiplot"
write(25,'(a)')
close(25)
end subroutine

end module
