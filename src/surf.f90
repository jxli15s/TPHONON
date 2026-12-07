!######################################################################
! Module : surf
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content: Some constant
!######################################################################
module surf
use poscar
use vector, only : invMatrix
implicit none


! use wannier_tools scheme
! surface
! the first two vectors define the surface
! the third define out of plane
integer :: U(3,3)
real*8 :: invU(3,3) ! rotation matrix from old to new coordinates
real*8 :: xyz_(3,3)
real*8 :: surfa(2,2), surfb(2,2)  ! surface a and b

type (RV), allocatable :: newSRV(:,:)
type (IV), allocatable :: newSIV(:,:) ! should also be integer

contains

!
!      %-----------------%
!        read surface U
!      %-----------------%
!       the first two vector define the surface
subroutine read_surface_U(fn,U)
character(*), intent(in) :: fn
integer, intent(out) :: U(3,3)
integer :: i, j
call is_file_exist(fn)
open(unit=10,file=fn,status="old")
do i = 1, 3
read(10,*) (U(j,i),j=1,3)
enddo
close(10)
end subroutine

!
!      %---------------------%
!        get surface a and b
!      %---------------------%
!
subroutine get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
real*8, intent(in) :: pa(3,3)
integer, intent(inout) :: U(3,3)
real*8, intent(out) :: invU(3,3), xyz_(3,3)
real*8, intent(out) :: surfa(2,2), surfb(2,2) ! in the xyz_ basis
real*8 :: v(3), vol
real*8 :: a(3,3)
integer :: i, j

! U is the surface vector in a1 a2 a3 basis
do i = 1, 3
a(1:3,i) = U(1,i)*pa(:,1)+U(2,i)*pa(:,2)+U(3,i)*pa(:,3)
enddo
vol = get_volume(a)
!if ( abs(abs(vol) - get_volume(pa)) > 1e-6) then
!write(*,"(a)") "Sorry only (100) (010) (001) surfaces are implemented."
!stop
!end if
if ( vol < 0.0 ) then
U(:,3) = - U(:,3)
a(:,3) = -a(:,3)
end if

! invU is the inverse of surfdim
!   used to
call invMatrix(3, dble(U), invU)

! xyz_ is the new coordinate system x'y'z' in old xyz
! a1 is x‘
! a1 cross a2 is z’
! z‘ cross x’ is y‘
xyz_(1:3,1) = a(1:3,1)/norm(a(1:3,1))
v(1:3) = cross(a(1:3,1),a(1:3,2))
xyz_(1:3,3) = v/norm(v)
v(1:3) = cross(xyz_(1:3,3),xyz_(1:3,1))
xyz_(1:3,2) = v/norm(v)

! surf a b in vectors in x'y'z'
surfa(1,1) = dot(a(1:3,1),xyz_(1:3,1))
surfa(2,1) = dot(a(1:3,1),xyz_(1:3,2))
surfa(1,2) = dot(a(1:3,2),xyz_(1:3,1))
surfa(2,2) = dot(a(1:3,2),xyz_(1:3,2))
call reciprocal_2d(surfa,surfb)
end subroutine


!
!      %------------------------%
!        write surface vector
!      %------------------------%
!
subroutine write_surface_vectors(U,invU,xyz_,surfa,surfb)
integer, intent(in) :: U(3,3)
real*8, intent(in) :: invU(3,3), xyz_(3,3)
real*8, intent(in) :: surfa(2,2), surfb(2,2) ! in the newxyz basis
integer i
write(*,"(a)") " surface U ->"
do i = 1, 3
write(*,"(3i5)") U(:,i)
enddo
write(*,*)
write(*,"(a)") " invU ->"
do i = 1, 3
write(*,"(3f12.6)") invU(:,i)
enddo
write(*,*)
write(*,"(a)") " x'y'z' in xyz ->"
do i = 1, 3
write(*,"(3f12.6)") xyz_(:,i)
enddo
write(*,*)
write(*,"(a)") " surface a in x'y'z' ->"
do i = 1, 2
write(*,"(2f12.6)") surfa(:,i)
enddo
write(*,*)
write(*,"(a)") " surface b in x'y'z' ->"
do i = 1, 2
write(*,"(2f12.6)") surfb(:,i)
enddo
write(*,*)
end subroutine


!
!
!       shift vector in the new basis defined by surface
!
!
subroutine vector_in_new_basis(v, invU, w)
real*8, intent(in) :: v(3), invU(3,3)
real*8, intent(out) :: w(3)
w = v(1)*invU(1:3,1)+v(2)*invU(1:3,2)+v(3)*invU(1:3,3)
! or
!      w=v(1)*invU(1,1:3)+v(2)*invU(2,1:3)+v(3)*invU(3,1:3)   ! Wrong choice
end subroutine


!
!     %----------------------------%
!           get_SV in new basis
!     %----------------------------%
!
subroutine get_SV_in_new_basis(ns,np,degenercy,SRV,SIV,invU,newSRV,newSIV)
integer, intent(in) :: ns, np
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: invU(3,3)
type (RV), allocatable, intent(out) :: newSRV(:,:)
type (IV), allocatable, intent(out) :: newSIV(:,:)

real*8, allocatable :: rwork(:,:), iwork(:,:)
real*8 :: v(3), w(3)
integer ip, is, jp, js, k, m

allocate(newSRV(ns,np))
allocate(newSIV(ns,np))
do is = 1, ns
do jp = 1, np

m = degenercy(is,jp)
allocate(rwork(3,m), iwork(3,m))

do k = 1, m
v = SRV(is,jp)%v(1:3,k)
call vector_in_new_basis(v,invU,w)
rwork(:,k) = w
v = dble(SIV(is,jp)%v(1:3,k))
call vector_in_new_basis(v,invU,w)
iwork(:,k) = w
enddo

allocate(newSRV(is,jp)%v(3,m))
newSRV(is,jp)%v = rwork
deallocate(rwork)
!if (norm(iwork-nint(iwork)) > 1e-6) then
!write(*,"(a)") "Error: Wrong newSIV."
!stop
!end if
allocate(newSIV(is,jp)%v(3,m))
newSIV(is,jp)%v = nint(iwork)
deallocate(iwork)
enddo
enddo
end subroutine

end module

