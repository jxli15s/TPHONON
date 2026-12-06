!######################################################################
! Module : wanniercenter
! Version: v0.0
! Author : Q. Xie & J. X. Li
! Date   : 2017-08-21
! Content: Some constant
!######################################################################
module wanniercenter
use const, only : pi
use poscar
use vector
use algebra, only : sort
use dynmat, only : DynamicalMatrix_at_Q
implicit none


integer :: Nocc, iband

real*8, allocatable :: wc(:,:,:)


contains


!
!     %----------------------------%
!           Wannier Center
!     %----------------------------%
!       get wc for one ky
subroutine get_wc_ky(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     Nk,kpts,iband,Nocc,WC)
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
real*8, intent(in) :: kpts

integer, intent(in) :: iband, Nocc

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)

complex*16, allocatable :: Wave(:,:,:,:)
complex*16, allocatable :: D(:,:)
complex*16, allocatable :: F(:,:)
complex*16, allocatable :: lambdaD(:)

real*8, allocatable :: wc(:)

real*8 :: q(3), q1(3), q2(3), kdotr
integer :: i, j, k, l, N1, N2, nband


nband = 3*np

allocate(Wave(nband,nband,Nk))
allocate(h(nband,nband),e(nband))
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
do k = iband,iband+Nocc-1
do l = iband,iband+Nocc-1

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

do k = 1, Nocc
wc(k) = imag(log(lambdaD(k)))/pi/2.0
enddo

deallocate(Wave,D,F,lambdaD)
end subroutine






!
!     %-----------------------------------------%
!              get_WannierCenter for a band
!     %-----------------------------------------%
!
subroutine get_WannierCenter2(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     qmesh,k0,k1,k2,start_band,Nocc,WC)
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
real*8, intent(in) :: ppos(3,np)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
real*8, intent(in) :: Mass(ntype)
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)
integer, intent(in) :: qmesh(2)

! k0 k1 k2 define a k plane area
real*8, intent(in) :: k0(3),k1(3),k2(3)

integer, intent(in) :: start_band, Nocc ! Noccupay
real*8, allocatable :: WC(:,:,:)

complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)

! Wave function at each ky
complex*16, allocatable :: Wave(:,:,:,:)

! <m,kx,ky|n,kx',ky>
complex*16, allocatable :: F(:,:)

! F01 F12 F23...FN_1-1,0
complex*16, allocatable :: D(:,:)
complex*16, allocatable :: lambdaD(:)
real*8, allocatable :: thetaD(:)

real*8 :: q(3), q1(3), q2(3), kdotr, delta_k1(3)
complex*16 :: phase, tmp
integer :: i, j, k, l
integer :: N1, N2, nband

N1 = qmesh(1)
N2 = qmesh(2)
nband = 3*np
! get wavefunction for the targeted band
allocate(Wave(nband,nband,N1,N2))
allocate(h(nband,nband),e(nband))
do j = 1, N2
do i = 1, N1
! q in unit of 2pi
! q start at k0 and sample k1 k2 plane
! k1 is the integration direction,
! To avoid double counting at the boundary,
! denomenator 1/N1 is used instead of 1/(N1-1)
q = k0+(i-1)/dble(N1-1)*k1+(j-1)/dble(N2-1)*k2 ! Notice N1 and N2-1

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
call zheev_solver(nband,h,e)
Wave(:,:,i,j) = h(:,:)
enddo
enddo
deallocate(h,e)


! <m,kx,|n,kx'>
allocate(F(Nocc,Nocc))
allocate(D(Nocc,Nocc))
allocate(lambdaD(Nocc))
!      allocate(thetaD(nband))
!
allocate(WC(3,Nocc,N2))
!      ! the step in integral direction
!      ! k1 should be b1 b2 or b3

do j = 1, N2
! sum over k1 to get wannier center
F = dcmplx(eye(Nocc))
do i = 1, N1
do k = start_band,start_band+Nocc-1
do l = start_band,start_band+Nocc-1

if ( i /= N1 ) then
D(k-start_band+1,l-start_band+1) = inner(Wave(:,k,i,j),Wave(:,l,i+1,j))
else
D(k-start_band+1,l-start_band+1) = inner(Wave(:,k,N1,j),Wave(:,l,1,j))
end if
enddo
enddo
F = MM(Nocc,F,D)
enddo

!      ! diagonalize Dky
call zgeev_solver(Nocc,F,lambdaD)

do k = 1, Nocc
WC(1,k,j) = dble(j-1)/(N2-1)
WC(2,k,j) = imag(log(lambdaD(k)))/pi/2.0
WC(3,k,j) = abs(lambdaD(k))
enddo

enddo
deallocate(Wave)
deallocate(F,D,lambdaD)
end subroutine

!
!     %-----------------------------------------%
!              write WannierCenter
!     %-----------------------------------------%
!
subroutine write_WannierCenter(fn,Nocc,N2,WC)
character(*), intent(in) :: fn
integer, intent(in) :: Nocc, N2
real*8, intent(in) :: WC(3,Nocc,N2)
integer i, j

write(*,"(a)") " Write wannier center to "//fn//".dat"
open(unit=11,file=fn//".dat",status="replace")
do i = 1, Nocc
do j = 1, N2
write(11,"(3f12.6)") wc(1:3,i,j)
enddo
write(11,*)
enddo
close(11)
end subroutine



!
!     %--------------------------%
!             plot wc
!     %--------------------------%
!
subroutine plot_WannierCenter(fn,bfn)
character(*), intent(in) :: fn, bfn

! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script ->"//fn//".gnu"
open(unit=25, file=fn//".gnu", status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,'(a)') &
&     "#set terminal postscript eps enhanced color font 'Times-Roman,20'"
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
write(25,'(a)') "set xlabel 'k_y(2{/Symbol p})'"
write(25,'(a)') "set ylabel '{/Symbol q}(2{/Symbol p})'"
write(25,'(a)') "set xrange [ 0.0 : 1.0]"
write(25,'(a)') "set yrange [ -0.5 : 0.5]"
write(25,'(a)')
write(25,'(a)') 'plot "'//bfn//'.dat" w p pt 6'
write(25,'(a)')
write(25,'(a)')
close(25)
end subroutine


end module
