!######################################################################
! Module : Berry Curvature
! Version: v3.1
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content:
!######################################################################
module berry
use const
use algebra, only : sort
use kpt, only : cart2dirt, dirt2cart
use poscar
use vector
use dynmat, only : DynamicalMatrix_at_Q
implicit none


! Berry curvature
real*8, allocatable :: BerryCurvature(:,:,:,:,:) ! x/y/z band, i, j, xy/yz/zx
real*8 :: maxBC(3,2,3)


contains



!
!       %---------------------------------------%
!           get berry around a point q
!       %---------------------------------------%
!
subroutine get_berry(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,qmesh,q,iband,radius,BerryCurvature,maxBC)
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

!
! index of x,y,z component
! index of band
! index of kx
! index of ky
! index of xy yz zx
real*8, allocatable, intent(out) :: BerryCurvature(:,:,:,:,:)

! index of x,y,z component
! index of band
! index of xy yz zx
real*8, intent(out) :: maxBC(3,2,3)

external :: zheev_solver

real*8 :: cartXYZ(3,3), dirtXYZ(3,3), v(3)

real*8 :: Bery(3,2)
integer :: i, j, k, l, l1, l2, N1, N2

N1 = qmesh(1)
N2 = qmesh(2)

cartXYZ(:,1) = radius * (/1.0, 0.0, 0.0/)
cartXYZ(:,2) = radius * (/0.0, 1.0, 0.0/)
cartXYZ(:,3) = radius * (/0.0, 0.0, 1.0/)

do i = 1, 3
call cart2dirt(3,pa,pb,cartXYZ(:,i),dirtXYZ(:,i))
enddo

allocate(BerryCurvature(3,2,N1,N2,3))
do l = 1, 3 ! loop over xy yz zx
l1 = l
l2 = l+1 - (l/3)*3

do j = 1, N2
do i = 1, N1

v = q + (dble(i-1)/(N1-1)-0.5)*dirtXYZ(:,l1) &
&     + (dble(j-1)/(N2-1)-0.5)*dirtXYZ(:,l2)

call get_Berry_at_Q(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,v,iband,Bery)

BerryCurvature(:,:,i,j,l) = Bery(:,:)
enddo
enddo
enddo

do l = 1, 3
do k = 1, 2
do i = 1, 3
maxBC(i,k,l) = maxval(BerryCurvature(i,k,:,:,l))
enddo
enddo
enddo
end subroutine


!
!       %---------------------------------------%
!           write berry
!       %---------------------------------------%
!
subroutine write_berry(pa,pb,qmesh,q,radius,BerryCurvature)
! POSCAR
real*8, intent(in) :: pa(3,3), pb(3,3)
integer, intent(in) :: qmesh(2)
real*8, intent(in) :: q(3), radius

real*8, intent(in) :: BerryCurvature(3,2,qmesh(1),qmesh(2),3)

character(len=20) :: fn(3)

external :: zheev_solver

real*8 :: cartXYZ(3,3), dirtXYZ(3,3), p(3), v(3)

integer :: i, j, k, l, l1, l2, N1, N2


N1 = qmesh(1)
N2 = qmesh(2)

cartXYZ(:,1) = radius * (/1.0, 0.0, 0.0/)
cartXYZ(:,2) = radius * (/0.0, 1.0, 0.0/)
cartXYZ(:,3) = radius * (/0.0, 0.0, 1.0/)

!call dirt2cart(3,pa,pb,q,p)

fn(1) = "berryxy.dat"
fn(2) = "berryyz.dat"
fn(3) = "berryzx.dat"

do l = 1, 3
l1 = l
l2 = l+1 - (l/3)*3

open(unit=11,file=fn(l),status="unknown")
do j = 1, N2
do i = 1, N1
v = (dble(i-1)/(N1-1)-0.5)*cartXYZ(:,l1) + (dble(j-1)/(N2-1)-0.5)*cartXYZ(:,l2)
write(11,"(8e15.6)") v(l1), v(l2), BerryCurvature(:,1,i,j,l), BerryCurvature(:,2,i,j,l)
enddo
write(11,"(a)")
enddo
close(11)
enddo
end subroutine





!
!     %----------------------------%
!           Berry Curvature at Q
!     %----------------------------%
!
subroutine get_Berry_at_Q(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,iband,Bery)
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
integer, intent(in) :: iband
real*8, intent(out) :: Bery(3,2)

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)

! three velocity operator
complex*16, allocatable :: v1(:,:), v2(:,:), v3(:,:)
integer :: i, m, n, nband
complex*16 v1mn, v2nm, v1nm, v2mn, v3mn, v3nm, ber(3)

nband = 3*np
call get_velocity(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     deltaXYZ,q,nband,v1,v2,v3)

allocate(h(nband,nband),e(nband))
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
call zheev_solver(nband,h,e)

do n = iband, iband+1
ber(:) = 0.0
do m = 1, nband
if (m == n) cycle
v1nm = vmv(h(:,n),v1,h(:,m))
v1mn = vmv(h(:,m),v1,h(:,n))

v2nm = vmv(h(:,n),v2,h(:,m))
v2mn = vmv(h(:,m),v2,h(:,n))

v3nm = vmv(h(:,n),v3,h(:,m))
v3mn = vmv(h(:,m),v3,h(:,n))

ber(1) =  ber(1) + (v2nm * v3mn - v2mn * v3nm) / ((e(n)-e(m))**2 + 1e-8)
ber(2) =  ber(2) + (v3nm * v1mn - v3mn * v1nm) / ((e(n)-e(m))**2 + 1e-8)
ber(3) =  ber(3) + (v1nm * v2mn - v1mn * v2nm) / ((e(n)-e(m))**2 + 1e-8)
enddo

do i = 1, 3
if ( real(ber(i)) > 1e-4 ) then
write(*,"(a,2f12.6)") " Error: Wrong berry curvature ", ber(i)
stop
end if
Bery(i,n-iband+1) = real(ber(i)/iz)
enddo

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
!       set derivation step in K space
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
!     %--------------------------%
!             plot berry
!     %--------------------------%
!
subroutine plot_berry_old(fn,maxBC)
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
subroutine plot_berry(radius,maxBC)
real*8 :: radius, maxBC(3,2,3)
character(len=20) :: fn(3)
integer i, l


fn(1) = "plotberryxy.gnu"
fn(2) = "plotberryyz.gnu"
fn(3) = "plotberryzx.gnu"


! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script -> "//fn(1)
open(unit=25, file=fn(1), status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,15' persist"
write(25,'(a)')
write(25,'(a)') "#set terminal postscript eps enhanced color font 'Times-Roman,15'"
write(25,'(a)') "#set output 'berryxy.eps'"
write(25,'(a)') "#print 'The output is berryxy.eps'"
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
write(25,'(a)') "set style arrow  3   head filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  4   head filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  5   head filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)') "set style arrow  6 nohead filled size screen 0.02,15,30 ls  3 lw 1"
write(25,'(a)') "set style arrow  7 nohead filled size screen 0.02,15,30 ls  4 lw 1"
write(25,'(a)') "set style arrow  8 nohead filled size screen 0.02,15,30 ls  5 lw 1"
write(25,'(a)')
write(25,'(a)') 'file = "berryxy.dat"'
write(25,'(a)')
write(25,'(a)') "a = 4 "
write(25,'(a)')
write(25,'(a)') "set size 1.5, 1.0"
write(25,'(a)')
write(25,'(a)') "set xlabel 'k_x'"
write(25,'(a)') "set ylabel 'k_y'"
write(25,'(a,f12.6,a,f12.6,a)') "set xrange [", -radius/2.0, ":", radius/2.0, "]"
write(25,'(a,f12.6,a,f12.6,a)') "set yrange [", -radius/2.0, ":", radius/2.0, "]"
write(25,'(a,f12.6)') "set xtics ", radius/2.0
write(25,'(a,f12.6)') "set ytics ", radius/2.0
write(25,'(a)')
write(25,'(a)') "set multiplot"
write(25,'(a)')
write(25,'(a,e15.6)') "scale = a*", max(maxBC(1,1,1),maxBC(2,1,1))/radius*10
write(25,'(a)') "set origin 0, 0"
write(25,'(a)') "set size 0.5, 0.5"
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $3/scale):( $4/scale) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$3/scale):(-$4/scale) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a,e15.6)') "scale = a*", max(maxBC(1,2,1),maxBC(2,2,1))/radius*10
write(25,'(a)') "set origin 0, 0.5"
write(25,'(a)') "set size 0.5, 0.5"
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $6/scale):( $7/scale) with vectors arrowstyle  4,\'
write(25,'(a)') 'file using 1:2:(-$6/scale):(-$7/scale) with vectors arrowstyle  7'
write(25,'(a)')
write(25,'(a)')
write(25,'(a,e15.6)') "scale = a*", max(maxBC(2,1,1),maxBC(3,1,1))/radius*10
write(25,'(a)') "set origin 0.5, 0"
write(25,'(a)') "set size 0.5, 0.5"
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $4/scale):( $5/scale) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$4/scale):(-$5/scale) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a,e15.6)') "scale = a*", max(maxBC(2,2,1),maxBC(3,2,1))/radius*10
write(25,'(a)') "set origin 0.5, 0.5"
write(25,'(a)') "set size 0.5, 0.5"
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $7/scale):( $8/scale) with vectors arrowstyle  4,\'
write(25,'(a)') 'file using 1:2:(-$7/scale):(-$8/scale) with vectors arrowstyle  7'
write(25,'(a)')
write(25,'(a)')
write(25,'(a,e15.6)') "scale = a*", max(maxBC(3,1,1),maxBC(1,1,1))/radius*10
write(25,'(a)') "set origin 1.0, 0"
write(25,'(a)') "set size 0.5, 0.5"
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $5/scale):( $3/scale) with vectors arrowstyle  3,\'
write(25,'(a)') 'file using 1:2:(-$5/scale):(-$3/scale) with vectors arrowstyle  6'
write(25,'(a)')
write(25,'(a,e15.6)') "scale = a*", max(maxBC(3,2,1),maxBC(1,2,1))/radius*10
write(25,'(a)') "set origin 1.0, 0.5"
write(25,'(a)') "set size 0.5, 0.5"
write(25,'(a)') "plot \"
write(25,'(a)') 'file using 1:2 w p ls  3 pt 7 ps 0.1 ,\'
write(25,'(a)') 'file using 1:2:( $8/scale):( $6/scale) with vectors arrowstyle  4,\'
write(25,'(a)') 'file using 1:2:(-$8/scale):(-$6/scale) with vectors arrowstyle  7'
write(25,'(a)')
write(25,'(a)') "unset multiplot"
write(25,'(a)')
close(25)
end subroutine

end module
