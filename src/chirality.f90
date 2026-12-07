!######################################################################
! Module : Berry Curvature
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content:
!######################################################################
module chirality
use const, only : iz, pi, eps
use algebra, only : sort
use poscar
use kpt, only : cart2dirt, dirt2cart
use vector
use dynmat, only : DynamicalMatrix_at_Q
implicit none


real*8, allocatable :: WC(:,:,:)

integer :: Nk, Nsample

contains


!
!     %----------------------------------%
!           get chiral for one plane
!     %----------------------------------%
!
subroutine get_wc_of_sphere(pa,pb,ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     q,radius,Nk,Nsample,iband,nocc,WC)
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

real*8 :: v(3), w(3)

integer :: i, j, k, nband, Nk, Nsample


nband = 3*np
allocate(h(nband,nband),e(nband))

allocate(kpts(3,Nk))
allocate(WC(3,Nsample,nocc))


do i = 1, Nsample
theta = dble(i-1)/(Nsample-1) ! from 0 to 1
if ( abs(theta) < 1d-6 )then
theta = 0.001
else if ( abs(theta-1.0) < 1d-6 ) then
theta = 0.999
end if
theta = theta * pi

do j = 1, Nk
varphi = 2.0*pi*(j-1)/(Nk-1)  ! from 0 to 2
v(1) = radius * sin(theta) * cos(varphi)
v(2) = radius * sin(theta) * sin(varphi)
v(3) = -radius * cos(theta)
call cart2dirt(3,pa,pb,v,w)
kpts(:,j) = q + w
enddo

call get_wc_of_line(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     Nk,kpts,iband,nocc,wc_low)

call get_wc_of_line(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     Nk,kpts,iband+1,nocc,wc_up)

WC(1,i,:) = theta/pi
WC(2,i,:) = wc_low(:)
WC(3,i,:) = wc_up(:)
deallocate(wc_low, wc_up)
enddo

! Write
open(unit=11,file="wc.dat",status="unknown")
do j = 1, nocc
do i = 1, Nsample
write(11,"(3f12.6)") WC(1,i,j), WC(2,i,j), WC(3,i,j)
enddo
write(11,"(a)")
enddo
close(11)

! Write
!open(unit=11,file="wc_periodic.dat",status="unknown")
!do j = 1, nocc
!do i = 1, Nsample
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+1.0
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+2.0
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+3.0
!enddo
!write(11,"(a)")
!enddo
!close(11)

deallocate(WC)
deallocate(kpts,h,e)
return
end subroutine





!
!     %----------------------------------%
!           get charge of cylinder at q
!     %----------------------------------%
!
subroutine get_wc_of_cylinder(pa,pb,ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     q,radius,Nk,Nsample,iband,nocc,WC)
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


nband = 3*np
allocate(h(nband,nband),e(nband))

call dirt2cart(3,pa,pb,q,qcart)

allocate(kpts(3,Nk))
allocate(WC(3,Nsample,nocc))


do i = 1, Nsample

do j = 1, Nk
theta = 2.0*dble(j-1)/(Nk-1)*pi
v(1) = radius * cos(theta)
v(2) = radius * sin(theta)
v(3) = 0.0
!v(3) = dble(i-1)/(Nsample-1)

call cart2dirt(3,pa,pb,v,w)
w(3) = dble(i-1)/dble(Nsample-1)
kpts(:,j) = q + w
kpts(3,j) = w(3)
enddo

call get_wc_of_line(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     Nk,kpts,iband,nocc,wc_low)

call get_wc_of_line(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     Nk,kpts,iband+1,nocc,wc_up)

WC(1,i,:) = w(3)
WC(2,i,:) = wc_low(:)
WC(3,i,:) = wc_up(:)
deallocate(wc_low, wc_up)
enddo

! Write
open(unit=11,file="wc.dat",status="unknown")
do j = 1, nocc
do i = 1, Nsample
write(11,"(3f12.6)") WC(1,i,j), WC(2,i,j), WC(3,i,j)
enddo
write(11,"(a)")
enddo
close(11)


! Write
!open(unit=11,file="wc_periodic.dat",status="unknown")
!do j = 1, nocc
!do i = 1, Nsample
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+1.0
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+2.0
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+3.0
!enddo
!write(11,"(a)")
!enddo
!close(11)

deallocate(WC)
deallocate(kpts,h,e)
return
end subroutine




!
!     %----------------------------------%
!           get charge of cylinder at q
!     %----------------------------------%
!
subroutine get_wc_of_cylinder2(pa,pb,ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     q,radius,Nk,Nsample,iband,nocc,WC)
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


nband = 3*np
allocate(h(nband,nband),e(nband))

call dirt2cart(3,pa,pb,q,qcart)

allocate(kpts(3,Nk))
allocate(WC(3,Nsample,nocc))

do i = 1, Nsample
theta = 2.0*dble(i-1)/(Nsample-1)*pi

v(1) = radius * cos(theta)
v(2) = radius * sin(theta)
v(3) = 0.0
!v(3) = dble(i-1)/(Nsample-1)

call cart2dirt(3,pa,pb,v,w)

do j = 1, Nk
w(3) = dble(j-1)/dble(Nk-1)
kpts(:,j) = q + w
kpts(3,j) = w(3)
enddo

call get_wc_of_line(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     Nk,kpts,iband,nocc,wc_low)

call get_wc_of_line(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     Nk,kpts,iband+1,nocc,wc_up)

WC(1,i,:) = w(3)
WC(2,i,:) = wc_low(:)
WC(3,i,:) = wc_up(:)
deallocate(wc_low, wc_up)
enddo

! Write
open(unit=11,file="wc.dat",status="unknown")
do j = 1, nocc
do i = 1, Nsample
write(11,"(3f12.6)") WC(1,i,j), WC(2,i,j), WC(3,i,j)
enddo
write(11,"(a)")
enddo
close(11)


! Write
!open(unit=11,file="wc_periodic.dat",status="unknown")
!do j = 1, nocc
!do i = 1, Nsample
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+1.0
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+2.0
!write(11,"(2f12.6)") Weyl(1,i,j), Weyl(2,i,j)+3.0
!enddo
!write(11,"(a)")
!enddo
!close(11)

deallocate(WC)
deallocate(kpts,h,e)
return
end subroutine





!
!     %----------------------------%
!           Wannier Center
!     %----------------------------%
!
subroutine get_wc_of_line(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     Nk,kpts,iband,nocc,wc)
! POSCAR
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

integer, intent(in) :: Nk
real*8, intent(in) :: kpts(3,Nk)

integer, intent(in) :: iband, Nocc

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)

complex*16, allocatable :: wave(:,:,:)
complex*16, allocatable :: D(:,:)
complex*16, allocatable :: F(:,:)
complex*16, allocatable :: lambdaD(:)

real*8, allocatable :: wc(:)

real*8 :: q(3), q1(3), q2(3), kdotr
integer :: i, j, k, l, nband

nband = 3*np
allocate(h(nband,nband),e(nband))
allocate(Wave(nband,nband,Nk))
do i = 1, Nk
q = kpts(:,i)
call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
call zheev_solver(nband,h,e)
Wave(:,:,i) = h(:,:)
enddo
deallocate(h,e)

allocate(D(Nocc,Nocc))
allocate(F(Nocc,Nocc))
allocate(lambdaD(Nocc))

allocate(wc(Nocc))
F = dble(eye(Nocc))
do i = 1, Nk

do k = iband, iband + nocc - 1
do l = iband, iband + nocc - 1
if (i /= Nk) then
D(k-iband+1,l-iband+1)=inner(Wave(:,k,i),Wave(:,l,i+1))
else
D(k-iband+1,l-iband+1)=inner(Wave(:,k,Nk),Wave(:,l,1))
end if
enddo
enddo

F = MM(Nocc,F,D)
enddo

call zgeev_solver(Nocc,F,lambdaD)

!
! Note: to match the results with kx.sx+ky*sy+kz*sz
! we put a minus sign infront
!
do k = 1, Nocc
wc(k) = - imag(log(lambdaD(k)))/pi/2.0
enddo

deallocate(Wave,D,F,lambdaD)
end subroutine



!
!     %--------------------------%
!             plot wc
!     %--------------------------%
!
subroutine plot_wc_of_sphere(fn,bfn)
character(*), intent(in) :: fn, bfn

! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script -> "//fn//".gnu"
open(unit=25, file=fn//".gnu", status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,12' persist"
write(25,'(a)')
write(25,'(a)') &
&     "#set terminal postscript eps enhanced color font 'Times-Roman,12'"
write(25,'(a)') &
&      "#set output '"//bfn//".eps'"
write(25,'(a)') &
&     "#print 'The output is "//bfn//".eps'"
write(25,'(a)')
write(25,'(a)') "#set terminal epslatex standalone color"
write(25,'(a)') "#set output '"//bfn//".tex'"
write(25,'(a)') "#print 'The output is "//bfn//".tex'"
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
write(25,'(a)')
write(25,'(a)') "set xlabel '{/Symbol q}({/Symbol p})'"
write(25,'(a)') "set ylabel '{/Symbol f}(2{/Symbol p})'"
write(25,'(a)') "set xrange [ 0 : 1]"
write(25,'(a)') "set yrange [ -0.5 : 0.5]"
write(25,'(a)') "set xtics 0.2"
write(25,'(a)') "set ytics 0.5"

write(25,'(a)')
write(25,'(a)') "set multiplot"
write(25,'(a)')
write(25,'(a)') "set origin 0.01, 0.3"
write(25,'(a)') "set size 0.45, 0.45"
write(25,'(a)') 'plot "'//bfn//'.dat" u 1:2 w p ls 5 pt 6'

write(25,'(a)')
write(25,'(a)') "set origin 0.51, 0.3"
write(25,'(a)') "set size 0.45, 0.45"
write(25,'(a)') 'plot "'//bfn//'.dat" u 1:3 w p ls 6 pt 4'
write(25,'(a)') "unset multiplot"
write(25,'(a)')
close(25)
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
call check_hermite(nband,vx,1d-6)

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
call check_hermite(nband,vy,1d-6)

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
call check_hermite(nband,vz,1d-6)

jxy = MM(nband, vx, vy)
jyx = MM(nband, vy, vx)
jyz = MM(nband, vy, vz)
jzy = MM(nband, vz, vy)
jzx = MM(nband, vz, vx)
jxz = MM(nband, vx, vz)

call check_hermite(nband,jxy,1d-6)
call check_hermite(nband,jyx,1d-6)
call check_hermite(nband,jyz,1d-6)
call check_hermite(nband,jzy,1d-6)
call check_hermite(nband,jzx,1d-6)
call check_hermite(nband,jxz,1d-6)
deallocate(h1,h2)
deallocate(vx,vy,vz)
end subroutine




end module
