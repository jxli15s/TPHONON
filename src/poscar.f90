!######################################################################
! Module : poscar
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content: POSCAR
!######################################################################
module poscar
use const, only : reciprocal_scale
use vector, only: norm, dot, cross
use utilities, only: is_file_exist, numofstr, locate_label
use chemical
implicit none


! POSCAR SPOSCAR part
character(len=2), allocatable :: aname(:)
integer :: ntype, np, ns, Nuc, nbz
integer, allocatable :: pnum(:), snum(:)

real*8 :: pa(3,3), pb(3,3), sa(3,3), sb(3,3)

real*8, allocatable :: ppos(:,:), spos(:,:)

! boundary points of BZ
real*8, allocatable :: bzpt(:,:)

! The supercell size
integer :: dim(3,3)

! Mapping relations
integer, allocatable :: p2s(:), s2p(:), p2a(:), s2a(:)

! Degenercy
integer, allocatable :: degenercy(:,:)

! shorest real & integer vectors
type RV
real*8, allocatable :: v(:,:)
end type
type(RV), allocatable :: SRV(:,:)

type IV
integer, allocatable :: v(:,:)
end type
type(IV), allocatable :: SIV(:,:)

! Mass part
real*8, allocatable :: Mass(:)

contains

!
!     %------------------%
!        reciprocal_2d
!     %------------------%
!      a(1:2,1) the 1st
!      a(1:2,2) the 2nd
subroutine reciprocal_2d(a,b)
real*8, intent(in) :: a(2,2)
real*8, intent(out) :: b(2,2)
real*8 :: v, coef
coef = reciprocal_scale
v = a(1,1) * a(2,2) - a(2,1) * a(1,2)
b(1,1) =   coef * a(2,2) / v
b(2,1) = - coef * a(1,2) / v
b(1,2) = - coef * a(2,1) / v
b(2,2) =   coef * a(1,1) / v
end subroutine
!
!     %------------------%
!        reciprocal_3d
!     %------------------%
!      a(1:3,1) the 1st
!      a(1:3,2) the 2nd
!      a(1:3,3) the 3rd
subroutine reciprocal_3d(a,b)
real*8, intent(in) :: a(3,3)
real*8, intent(out) :: b(3,3)
real*8 :: v, coef
coef = reciprocal_scale
v = dot(cross(a(:,1),a(:,2)),a(:,3))
b(:,1) = coef * cross(a(:,2), a(:,3)) / v
b(:,2) = coef * cross(a(:,3), a(:,1)) / v
b(:,3) = coef * cross(a(:,1), a(:,2)) / v
return
end subroutine

!
!     %----------------%
!        get_volume
!     %----------------%
!
function get_volume(a) result(ans)
real*8, intent(in) :: a(3,3)
real*8 :: ans
ans = dot(cross(a(:,1),a(:,2)),a(:,3))
end function

!
!     %---------------------------%
!        read a POSCAR-like file
!     %---------------------------%
!
subroutine read_cell(fn,a,b,ntype,num,n,pos,aname)
character(*), intent(in) :: fn
real*8, intent(out) :: a(3,3), b(3,3)
integer, intent(out) :: ntype, n
integer, allocatable, intent(out) :: num(:)
real*8, allocatable, intent(out) :: pos(:,:)
character(*), allocatable, optional :: aname(:)
character(len=79) :: s
real*8 :: len_scale
integer :: i, j

call is_file_exist(fn)

open(unit=10,file=fn,status="old")
read(10,*) ! comment line
read(10,*) len_scale
do i = 1, 3
read(10,*) (a(j,i),j=1,3)
enddo
a = a * len_scale
call reciprocal_3d(a,b)

! Please make sure NO comments in this line
read(10,"(a79)") s
ntype = numofstr(s)
if (present(aname)) then
allocate(aname(ntype))
read(s,*) (aname(i),i=1,ntype)
else
backspace(10)
end if

allocate(num(ntype))
read(10,*) (num(i),i=1,ntype)

! total sites
n = sum(num)
read(10,*) ! Must be Direct
allocate(pos(3,n)) ! pos are in direct coordinates
do i = 1, n
read(10,*) (pos(j,i),j=1,3)
enddo
close(10)
end subroutine
!
!     %---------------------------%
!        write a POSCAR-like file
!     %---------------------------%
!
subroutine write_cell(fn,a,b,ntype,num,n,pos,aname)
character(*), intent(in) :: fn
real*8, intent(in) :: a(3,3), b(3,3)
integer, intent(in) :: ntype, n
integer, intent(in) :: num(ntype)
real*8, intent(in) :: pos(3,n)
character(*), optional :: aname(ntype)
integer :: i, j
write(*,"(a)") "Write cell info to "//fn
open(unit=11,file=fn,status="replace")
if (present(aname)) then
write(11,"(11a)") "SYSTEM = ", (aname(i),i=1,ntype)
else
write(11,"(a)") "SYSTEM = Unknown"
end if
write(11,"(f6.2)") 1.00
do i = 1, 3
write(11,"(2x,3f21.16)") (a(j,i),j=1,3)
enddo

if (present(aname)) then
write(11,"(10a)") (aname(i),i=1,ntype)
end if

write(11,"(10i6)") (num(i),i=1,ntype)
write(11,"(a)") "Direct"
do i = 1, n
write(11,"(3f20.16)") (pos(j,i),j=1,3)
enddo
close(11)
end subroutine



!
!
!   write a b
!
!
subroutine write_ab(pa,pb)
real*8, intent(in) :: pa(3,3), pb(3,3)
write(*,"(a)")
write(*,"(a)") " cell -> "
write(*,"(3f15.8)") pa(:,1)
write(*,"(3f15.8)") pa(:,2)
write(*,"(3f15.8)") pa(:,3)
write(*,"(a)")
write(*,"(a)") " reciprocal -> "
write(*,"(3f15.8)") pb(:,1)
write(*,"(3f15.8)") pb(:,2)
write(*,"(3f15.8)") pb(:,3)
write(*,"(a)")
end subroutine



!
!     %-----------------------------------%
!           get the supercell dimension
!     %-----------------------------------%
!
!     Super a1 = dim(1,1) * a1 + dim(2,1) * a2 + dim(3,1) * a3
!     Super a2 = dim(1,2) * a1 + dim(2,2) * a2 + dim(3,2) * a3
!     Super a3 = dim(1,3) * a1 + dim(2,3) * a2 + dim(3,3) * a3
!
subroutine get_supercell_dim(sa,pb,dim)
real*8, intent(in) :: sa(3,3),pb(3,3)
integer, intent(out) :: dim(3,3)
real*8 :: r
integer :: i,j
do j = 1, 3
do i = 1, 3
r = dot(sa(:,j), pb(:,i))
dim(i,j) = nint(r)
if (abs(r-nint(r)) > 1e-6) then
write(*,"(a)") "Error: Wrong supercell dim."
stop
end if
enddo
enddo
end subroutine

!
!     %-----------------------------------%
!           write supercell dimension
!     %-----------------------------------%
!
subroutine write_supercell_dim(dim)
integer, intent(in) :: dim(3,3)
integer :: i
write(*,"(a)") " dim ->"
do i = 1, 3
write(*,"(3i5)") dim(:,i)
enddo
end subroutine
!
!     %---------------------------%
!         get determine for Nuc
!     %---------------------------%
!
integer function get_determine(a) result(ans)
integer :: a(3,3)
ans = a(1,1)*a(2,2)*a(3,3) &
&     + a(1,2)*a(2,3)*a(3,1) &
&     + a(1,3)*a(2,1)*a(3,2) &
&     - a(1,3)*a(2,2)*a(3,1) &
&     - a(1,1)*a(2,3)*a(3,2) &
&     - a(1,2)*a(2,1)*a(3,3)
end function

!
!     %--------------%
!         get maps
!     %--------------%
!
subroutine get_maps(ntype,pa,pnum,np,ppos,sa,snum,ns,spos,&
&    p2s,s2p,p2a,s2a)
integer, intent(in) :: ntype, np, ns
real*8, intent(in) :: pa(3,3), sa(3,3)
integer, intent(in) :: pnum(ntype), snum(ntype)
real*8, intent(in) :: ppos(3,np), spos(3,ns)
integer, allocatable :: p2s(:), s2p(:), p2a(:), s2a(:)
real*8 :: pb(3,3), pb_t(3,3)
real*8 :: v1(3), v2(3), v(3), w(3)
integer :: i, j, k

call reciprocal_3d(pa,pb)
pb_t = transpose(pb)

allocate(p2s(np), s2p(ns), p2a(np), s2a(ns))
p2s(:) = 0
do i = 1, np
v1 = ppos(1,i)*pa(:,1) + ppos(2,i)*pa(:,2) + ppos(3,i)*pa(:,3)
do j = 1, ns
v2 = spos(1,j)*sa(:,1) + spos(2,j)*sa(:,2) + spos(3,j)*sa(:,3)
v = v1 - v2
w = v(1)*pb_t(:,1) + v(2)*pb_t(:,2) + v(3)*pb_t(:,3)
if ( norm(w-nint(w)) < 1e-6 ) then
p2s(i) = j
exit
end if
enddo
enddo

s2p(:) = 0
do i = 1, ns
v1 = spos(1,i)*sa(:,1) + spos(2,i)*sa(:,2) + spos(3,i)*sa(:,3)
do j = 1, np
v2 = ppos(1,j)*pa(:,1) + ppos(2,j)*pa(:,2) + ppos(3,j)*pa(:,3)
v = v1 - v2
w = v(1)*pb_t(:,1) + v(2)*pb_t(:,2) + v(3)*pb_t(:,3)
if ( norm(w-nint(w)) < 1e-6 ) then
s2p(i) = j
exit
end if
enddo
enddo

k = 0
do i = 1, ntype
do j = 1, pnum(i)
k = k + 1
p2a(k) = i
enddo
enddo

k = 0
do i = 1, ntype
do j = 1, snum(i)
k = k + 1
s2a(k) = i
enddo
enddo
end subroutine

!
!     %-----------------%
!         write maps
!     %-----------------%
!
subroutine write_maps(Nuc,np,ns,p2s,s2p,p2a,s2a)
integer, intent(in) :: Nuc,np,ns
integer, intent(in) :: p2s(np),s2p(ns),p2a(np),s2a(ns)
integer i

write(*,"(a)") " p2s ->"
do i = 1, np
if (mod(i,Nuc) == 0) then
write(unit=6,fmt="(i4)",advance="yes") p2s(i)
else
write(unit=6,fmt="(i4)",advance="no") p2s(i)
end if
enddo
if (mod(np,Nuc) /= 0)  write(unit=6,fmt="(a)",advance="yes")

write(*,"(a)") " s2p ->"
do i = 1, ns
if (mod(i,Nuc) == 0) then
write(unit=6,fmt="(i4)",advance="yes") s2p(i)
else
write(unit=6,fmt="(i4)",advance="no") s2p(i)
end if
enddo
if (mod(ns,Nuc) /= 0)  write(unit=6,fmt="(a)",advance="yes")

write(*,"(a)") " p2a ->"
do i = 1, np
if (mod(i,Nuc) == 0) then
write(unit=6,fmt="(i4)",advance="yes") p2a(i)
else
write(unit=6,fmt="(i4)",advance="no") p2a(i)
end if
enddo
if (mod(np,Nuc) /= 0)  write(unit=6,fmt="(a)",advance="yes")

write(*,"(a)") " s2a ->"
do i = 1, ns
if (mod(i,Nuc) == 0) then
write(unit=6,fmt="(i4)",advance="yes") s2a(i)
else
write(unit=6,fmt="(i4)",advance="no") s2a(i)
end if
enddo
if (mod(ns,Nuc) /= 0)  write(unit=6,fmt="(a)",advance="yes")
end subroutine

!
!     %---------------------%
!     !    get degenercy    !
!     %---------------------%
!
subroutine get_degenercy(ntype,np,p2s,sa,ns,spos,degenercy)
integer, intent(in) :: ntype, np, ns
real*8, intent(in) :: sa(3,3), spos(3,ns)
integer, intent(in) :: p2s(np)
integer, allocatable, intent(out) :: degenercy(:,:)
integer i, j, k
allocate(degenercy(ns,np))
do i = 1, ns
do j = 1, np
k = p2s(j)
degenercy(i,j) = get_degenercy_for_ij(i,k,sa,ns,spos)
enddo
enddo
end subroutine

!
!     %----------------------%
!     !    get degenercy_ij  !
!     %----------------------%
!
function get_degenercy_for_ij(i,j,sa,ns,spos) result(ans)
integer, intent(in) :: i, j, ns
real*8, intent(in) :: sa(3,3), spos(3,ns)
integer :: ans

real*8 v1(3), v2(3), w(3), r(-1:1,-1:1,-1:1), rmin
integer p, q, s, counter

! two sites in SPOSCAR
v1 = spos(1,i)*sa(:,1)+spos(2,i)*sa(:,2)+spos(3,i)*sa(:,3)
v2 = spos(1,j)*sa(:,1)+spos(2,j)*sa(:,2)+spos(3,j)*sa(:,3)
do p = -1, 1
do q = -1, 1
do s = -1, 1
! shifting vector
w = p*sa(:,1)+q*sa(:,2)+s*sa(:,3)
r(p,q,s) = norm(v1-v2-w) ! sign infront w doesn't matter
enddo
enddo
enddo
rmin = minval(r)
counter = 0
do p = -1, 1
do q = -1, 1
do s = -1, 1
if (abs(r(p,q,s)-rmin)< 1e-6) counter=counter+1
enddo
enddo
enddo
ans = counter
end function

!
!     %-----------------------%
!     !    write degenercy    !
!     %-----------------------%
!
subroutine write_degenercy(fn,ns,np,degenercy)
character(*), intent(in) :: fn
integer, intent(in) :: ns, np
integer, intent(in) :: degenercy(ns,np)
integer :: i, j
write(*,"(a)") "Write degenercy to "//fn
open(unit=11,file=fn,status="replace")
do i = 1, ns
do j = 1, np
write(11,"(3i4)") i,j,degenercy(i,j)
enddo
enddo
close(11)
end subroutine

!
!     %---------------------%
!          get SRV SIV
!     %---------------------%
!
subroutine get_SRV_SIV(pa,np,ppos,sa,ns,spos,s2p,p2s,degenercy,SRV,SIV)
integer, intent(in) :: np, ns
real*8, intent(in) :: pa(3,3), sa(3,3)
real*8, intent(in) :: ppos(3,ns), spos(3,ns)
integer, intent(in) :: s2p(ns), p2s(np)
integer, intent(in) :: degenercy(ns,np)
type(RV), allocatable, intent(out) :: SRV(:,:)
type(IV), allocatable, intent(out) :: SIV(:,:)

real*8, allocatable :: rwork(:,:)
integer, allocatable :: iwork(:,:)
real*8 :: pb_t(3,3)
integer :: i, j, k, m

call reciprocal_3d(pa,pb)
pb_t = transpose(pb)

allocate(SRV(ns,np),SIV(ns,np))
do i = 1, ns
do j = 1, np
k = p2s(j)
m = degenercy(i,j)
allocate(rwork(3,m),iwork(3,m))
call get_SRV_SIV_for_ij(i,k,pa,np,ppos,&
&    sa,ns,spos,pb_t,s2p,m,rwork,iwork)
allocate(SRV(i,j)%v(3,m), SIV(i,j)%v(3,m))
SRV(i,j)%v = rwork
SIV(i,j)%v = iwork
deallocate(rwork,iwork)
enddo
enddo
end subroutine

!
!     %--------------------------%
!     !    get SRV SIV for ij    !
!     %--------------------------%
!
subroutine get_SRV_SIV_for_ij(i,j,pa,np,ppos,&
&    sa,ns,spos,pb_t,s2p,m,rwork,iwork)
integer, intent(in) :: i, j, np, ns, m
real*8, intent(in) :: pa(3,3), ppos(3,np), sa(3,3), spos(3,ns), pb_t(3,3)
integer, intent(in) :: s2p(ns)
real*8, intent(out) :: rwork(3,m)
integer, intent(out) :: iwork(3,m)

real*8 :: r(-1:1,-1:1,-1:1), vectors(3,-1:1,-1:1,-1:1)
real*8 :: v1(3), v2(3), v(3), w(3)
integer p, q, s, counter, ip, jp

! two sites in SPOSCAR
v1 = spos(1,i)*sa(:,1)+spos(2,i)*sa(:,2)+spos(3,i)*sa(:,3)
v2 = spos(1,j)*sa(:,1)+spos(2,j)*sa(:,2)+spos(3,j)*sa(:,3)
do p = -1, 1
do q = -1, 1
do s = -1, 1
! shifting vector
w = p*sa(:,1)+q*sa(:,2)+s*sa(:,3)
r(p,q,s) = norm(v1-v2+w)
vectors(1:3,p,q,s) = v1-v2+w
enddo
enddo
enddo

! site difference in unit cell, rwork remove this unit cell shift
! gives the real layer index
ip = s2p(i)
jp = s2p(j)
v1 = ppos(1,ip)*pa(:,1)+ppos(2,ip)*pa(:,2)+ppos(3,ip)*pa(:,3)
v2 = ppos(1,jp)*pa(:,1)+ppos(2,jp)*pa(:,2)+ppos(3,jp)*pa(:,3)

! rwork in unit of pb
! but also count the phase difference between different sites in unit cell
! Hence, we need additional iwork to label layer index
counter = 0
do p = -1, 1
do q = -1, 1
do s = -1, 1
if (abs(r(p,q,s) - minval(r)) < 1e-6 ) then
counter = counter + 1
w = vectors(1:3,p,q,s)
rwork(1:3,counter) = w(1)*pb_t(:,1)+w(2)*pb_t(:,2)+w(3)*pb_t(:,3)

v = vectors(1:3,p,q,s)-(v1-v2)
w = v(1)*pb_t(:,1)+v(2)*pb_t(:,2)+v(3)*pb_t(:,3)
iwork(1:3,counter) = nint(w)
if (norm(w - nint(w)) > 1e-6) then
write(*,"(a,i4,a,i4,a)") "Error: Wrong SIV(", i, ",", jp, ")."
stop
end if

end if
enddo
enddo
enddo
end subroutine

!
!     %----------------------%
!            write srv
!     %----------------------%
!
subroutine write_SRV(fn,ns,np,degenercy,SRV)
character(*), intent(in) :: fn
integer, intent(in) :: ns, np
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
integer i, j, k, m
write(*,"(a)") "Write srv to "//fn
open(unit=11,file=fn,status="replace")
do i = 1, ns
do j = 1, np
m = degenercy(i,j)
write(11,"(3i4)") i, j, m
do k = 1, m
write(11,"(3f12.6)") SRV(i,j)%v(:,k)
enddo
enddo
enddo
close(11)
end subroutine
!
!     %----------------------%
!            write siv
!     %----------------------%
!
subroutine write_SIV(fn,ns,np,degenercy,SIV)
character(*), intent(in) :: fn
integer, intent(in) :: ns, np
integer, intent(in) :: degenercy(ns,np)
type (IV), intent(in) :: SIV(ns,np)
integer i, j, k, m
write(*,"(a)") "Write siv to "//fn
open(unit=11,file=fn,status="replace")
do i = 1, ns
do j = 1, np
m = degenercy(i,j)
write(11,"(3i4)") i, j, m
do k = 1, m
write(11,"(12x,3i6)") SIV(i,j)%v(:,k)
enddo
enddo
enddo
close(11)
end subroutine


!
!########################
! MASS
!########################
!

!
!     %-------------------%
!           read mass
!     %-------------------%
!
subroutine read_mass(fn,ntype,Mass)
character(*), intent(in) :: fn
integer, intent(in) :: ntype
real*8, allocatable, intent(out) :: Mass(:)
integer i
!call is_file_exist(fn)
allocate(MASS(ntype))
open(unit=10,file=fn,status="old")
read(10,*) ! name line
read(10,*) (MASS(i), i=1,ntype)
close(10)
end subroutine

!
!
!     %-------------------%
!           get mass
!     %-------------------%
!
subroutine get_mass(fn,ntype, aname, Mass)
character(*), intent(in) :: fn
integer, intent(in) :: ntype
character(*), intent(in) :: aname(ntype)
real*8, allocatable, intent(out) :: Mass(:)
integer i, k
logical alive

inquire(file="MASS",exist=alive)
if (alive) then 

write(*,"(a)") " Read atom mass from "//trim(fn)
call read_mass(fn,ntype,Mass)

else 

allocate(Mass(ntype))
do i = 1, ntype
k = locate_label(aname(i),111,Atom_label)
Mass(i) = Atom_mass(k)
enddo

end if
end subroutine

!
!     %-------------------%
!          write mass
!     %-------------------%
!
subroutine write_mass(fn,ntype,aname,Mass)
character(*), intent(in) :: fn
integer, intent(in) :: ntype
character(*), intent(in) :: aname(ntype)
real*8, intent(in) :: Mass(ntype)
integer i
write(*,"(a)") "Write mass to "//fn
open(unit=11,file=fn,status="replace")
write(11,"(10(a,2x))") (trim(aname(i)),i=1,ntype)
write(11,"(10f10.4)") (MASS(i), i=1,ntype)
close(11)
end subroutine

end module

