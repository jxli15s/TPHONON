!######################################################################
! Module : Berry Curvature
! Version: v0.0
! Author : Q. Xie & J. X. Li
! Date   : 2017-08-21
! Content:
!######################################################################
module chirality
use const, only : iz, pi, eps
use algebra, only : sort
use poscar
use vector
use dynmat, only : DynamicalMatrix_at_Q
implicit none


integer :: iband1, iband2
complex*16 :: chiral

real*8 v_s(3), area

contains




!!
!!     %----------------------------%
!!           Berry Curvature at Q
!!     %----------------------------%
!!       get chirality of 6 surface
!subroutine get_chirality(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
!&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
!&     surfXYZ,surfL,q,chiral)
!! POSCAR
!integer, intent(in) :: ntype, np, ns
!integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
!real*8, intent(in) :: ppos(3,np)
!integer, intent(in) :: degenercy(ns,np)
!type (RV), intent(in) :: SRV(ns,np)
!type (IV), intent(in) :: SIV(ns,np)
!real*8, intent(in) :: Mass(ntype)
!real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)
!
!real*8, intent(in) :: step(3,3), lstep(3)
!real*8, intent(in) :: q(3)
!real*8, allocatable :: berry_(:,:)
!
!complex*16, allocatable :: h(:,:)
!real*8, allocatable :: e(:)
!real*8 ::
!
!
!nband = 3*np
!
!! the 1st surface
!k0 =
!
!subroutine get_chirality_of_1surface(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
!&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
!&     k0,k1,k2,surfv,area,iband1,iband2,chiral)
!
!
!
!deallocate(h,e)
!return
!end subroutine



!
!     %----------------------------------%
!           get chiral for one plane
!     %----------------------------------%
!
subroutine get_chirality_of_1surface(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     qmesh,deltaXYZ,n,KplaneD,v_s,area,iband1,iband2,chiral)
! POSCAR
integer, intent(in) :: ntype, np, ns, n
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

integer, intent(in) :: qmesh(2)
real*8, intent(in) :: deltaXYZ(4,3)

real*8, intent(in) :: KplaneD(n,3)
real*8, intent(in) :: v_s(3) ! vector for surface
real*8, intent(in) :: area ! area for surface

real*8, intent(out) :: chiral

integer, intent(in) :: iband1, iband2

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)

complex*16, allocatable :: jxy(:,:), jyx(:,:)
complex*16, allocatable :: jyz(:,:), jzy(:,:)
complex*16, allocatable :: jzx(:,:), jxz(:,:)

complex*16 :: work(3), z
real*8 :: q(3)
integer :: N1, N2
integer :: i, j, k, nband

nband = 3*np
allocate(h(nband,nband),e(nband))
N1 = qmesh(1)
N2 = qmesh(2)

z = 0.0
do j = 1, N2
do i = 1, N1

q = KplaneD(:,1)+KplaneD(:,2)*(i-1)/dble(N1-1)+KplaneD(:,3)*(j-1)/dble(N2-1)

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
call zheev_solver(nband,h,e)

call get_current2(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,nband,jxy,jyx,jyz,jzy,jzx,jxz)

do k = iband1, iband2
work(3) = vmv(h(:,k),jxy,h(:,k)) - vmv(h(:,k),jyx,h(:,k))
work(1) = vmv(h(:,k),jyz,h(:,k)) - vmv(h(:,k),jzy,h(:,k))
work(2) = vmv(h(:,k),jzx,h(:,k)) - vmv(h(:,k),jxz,h(:,k))
enddo
z = z + dot(work,v_s)

enddo
enddo
z = area * z

write(*,*) "z = ", z

chiral = dble(z / iz)

deallocate(h,e)
return
end subroutine


!
!     %----------------------------%
!           get current2
!     %----------------------------%
!      calculate partial k_x H * partial k_y H   and yz  xz
!
subroutine get_current2(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,nband,jxy,jyx,jyz,jzy,jzx,jxz)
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

complex*16, allocatable :: jxy(:,:), jyx(:,:)
complex*16, allocatable :: jyz(:,:), jzy(:,:)
complex*16, allocatable :: jzx(:,:), jxz(:,:)

complex*16, allocatable :: vx(:,:), vy(:,:), vz(:,:)

complex*16, allocatable :: h1(:,:), h2(:,:)
real*8 :: q1(3), q2(3)

allocate(jxy(nband,nband), jyx(nband,nband))
allocate(jyz(nband,nband), jzy(nband,nband))
allocate(jzx(nband,nband), jxz(nband,nband))

allocate(vx(nband,nband), vy(nband,nband), vz(nband,nband))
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
vx = (h2 - h1) / (2.0*deltaXYZ(4,1))
call check_hermite(nband,vx)

! calculate v2
q1 = q - deltaXYZ(1:3,2)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q1,nband,h1)
q2 = q + deltaXYZ(1:3,2)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q2,nband,h2)
vy = (h2 - h1) / (2.0*deltaXYZ(4,2))
call check_hermite(nband,vy)

! calculate v3
q1 = q - deltaXYZ(1:3,3)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q1,nband,h1)
q2 = q + deltaXYZ(1:3,3)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q2,nband,h2)
vz = (h2 - h1) / (2.0*deltaXYZ(4,3))
call check_hermite(nband,vz)

jxy = MM(nband, vx, vy)
jyx = MM(nband, vy, vx)
jyz = MM(nband, vy, vz)
jzy = MM(nband, vz, vy)
jzx = MM(nband, vz, vx)
jxz = MM(nband, vx, vz)

call check_hermite(nband,jxy)
call check_hermite(nband,jyx)
call check_hermite(nband,jyz)
call check_hermite(nband,jzy)
call check_hermite(nband,jzx)
call check_hermite(nband,jxz)
deallocate(h1,h2)
deallocate(vx,vy,vz)
end subroutine

end module
