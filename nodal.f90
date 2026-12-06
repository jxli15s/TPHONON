!######################################################################
! Module : nodal
! Version: v0.0
! Author : Q. Xie & J. X. Li
! Date   : 2018-02-03
! Content: search nodal
!######################################################################
module nodal
use vector
use dynmat


contains


!
!
!
!
! q is the starting point, which must be degenerate
subroutine search_nodal(pa,pb,ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     q,iband,radius,qmesh,tolerance,info)
! POSCAR
real*8, intent(in) :: pa(3,3), pb(3,3)
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

real*8, intent(in) :: q(3)
integer, intent(in) :: iband, nocc

real*8, allocatable, intent(out) :: WC(:,:,:)

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)

real*8, allocatable :: kpts(:,:), wc_low(:), wc_up(:)

real*8 :: theta, varphi, radius

real*8 :: v(3), w(3), qcart(3)

integer :: i, j, k, nband, Nk, Nsample


integer :: nkpt
real*8 :: nodal(:,:)

! check
call check_degenerate_q(iband,info)
if ( info /= 0 ) then
write(*,"(a)") "Error: the staring point is not degenerate."
return
end if


icount = 1
do while (.true.)
call get_next_kpts(q1, q2, info)
if (info /= 0) then
write(*,"(a)") "Not next kpt found. search done!"
exit
end if

call check_the_distance( q2, nk, nodal, info)
if (info /= 0) then
write(*,"(a)") "A closed loop has found!"
nkpt = nk + 1
nodal(:,nkpt) = q2
exit
end if
q1 = q2
enddo
end subroutine











end module
