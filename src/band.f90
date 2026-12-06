!######################################################################
! Module : band
! Version: v0.0
! Author : Q. Xie & J. X. Lie & J. X. Li
! Date   : 2017-08-21
! Content: Some constant
!######################################################################
module band
use const
use poscar
use kpt, only : cart2dirt, dirt2cart
use dynmat, only : DynamicalMatrix_at_Q, surface_DynamicalMatrix_at_Q, surface_layer_range
implicit none


integer :: nband
real*8, allocatable :: bands(:,:,:)

integer :: nxpt
real*8, allocatable :: Xpt(:,:)

integer iband, nocc

real*8, allocatable :: bandXYZ(:,:,:,:) ! bandXYZ(2,3,N1,N2)

integer :: nlayer, nslab
real*8, allocatable :: surfband(:,:,:)


contains

!
!       %------------------%
!           get bands
!       %------------------%
!
subroutine get_bands(ntype,np,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     nkpt,nline,kpath,Yscale,nband,bands)
! POSCAR
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: SRV(ns,np)
type (IV), intent(in) :: SIV(ns,np)
! MASS
real*8, intent(in) :: Mass(ntype)
! FORCE CONSTANTS
real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)
! KPATH
integer, intent(in) :: nkpt, nline
real*8, intent(in) :: kpath(3,nline,2)
! BANDS
real*8, intent(in) :: Yscale ! VaspToCm or VaspToTHz
integer, intent(out) :: nband
real*8, allocatable, intent(out) :: bands(:,:,:)

external :: zheev_solver

real*8 :: q(3)
complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)
integer :: i, k, l

nband = 3*np
allocate(bands(nband,nkpt,nline))
allocate(h(nband,nband),e(nband))
do l = 1, nline
do k = 1, nkpt
q = kpath(1:3,l,1)+(k-1)*(kpath(1:3,l,2)-kpath(1:3,l,1))/(nkpt-1)

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)

call zheev_solver(nband,h,e)

do i = 1, nband
bands(i,k,l) = sqrt(abs(e(i)))*(abs(e(i))/e(i))*Yscale
enddo

enddo
enddo
deallocate(h,e)
end subroutine


!
!
!
subroutine read_nlayer(nlayer) 
integer, intent(inout) :: nlayer
write(unit=6,fmt="(a)",advance="no") " Please input nlayer (an integer) -> "
read(*,*) nlayer
if (nlayer < 0) nlayer = 10
end subroutine

!
!      %--------------------------%
!           slab H from unit-layer blocks
!      %--------------------------%
!     Open slab of nlayer unit layers; layer i couples to layers i..i+nrange through hm.
subroutine slab_DynamicalMatrix_at_Q(nlayer,nband,nrange,hm,hslab)
integer, intent(in) :: nlayer, nband, nrange
complex*16, intent(in) :: hm(nband,nband,0:nrange)
complex*16, intent(out) :: hslab(nlayer*nband,nlayer*nband)
integer i, j
hslab = 0.0
do i = 1, nlayer
do j = i, min(nlayer, i+nrange)
hslab((i-1)*nband+1:i*nband,(j-1)*nband+1:j*nband) = hm(:,:,j-i)
if (j > i) hslab((j-1)*nband+1:j*nband,(i-1)*nband+1:i*nband) = transpose(conjg(hm(:,:,j-i)))
enddo
enddo
end subroutine

!
!      %---------------------%
!         get_surface_dos
!      %---------------------%
!
subroutine get_surfband(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
&    Mass,FORCE_CONSTANTS,nkpt,nline,kpath,&
&    nlayer,LorR,Yscale,nslab,surfband)
! POSCAR
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: newSRV(ns,np)
type (IV), intent(in) :: newSIV(ns,np)

real*8, intent(in) :: Mass(ntype)

real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

! K POINTS
integer, intent(in) :: nkpt, nline
real*8, intent(in) :: kpath(2,nline,2)

integer, intent(in) :: nlayer

integer, intent(in) :: LorR
real*8, intent(in) :: Yscale
integer, intent(out) :: nslab
real*8, allocatable, intent(out) :: surfband(:,:,:)

complex*16, allocatable :: hm(:,:,:), hslab(:,:)
real*8, allocatable :: e(:)
real*8 :: q(2)
integer :: nband, nrange, i, k, l

nband = 3*np
nslab = nband*nlayer
nrange = surface_layer_range(ns,np,degenercy,newSIV)
write(*,"(a,i3,a)") " Couplings reach ", nrange, " unit layer(s) along the stacking direction"
allocate(surfband(nslab,nkpt,nline))
allocate(hm(nband,nband,0:nrange))
allocate(hslab(nslab,nslab),e(nslab))

do l = 1, nline
do k = 1, nkpt
q=kpath(:,l,1)+(k-1)*(kpath(:,l,2)-kpath(:,l,1))/(nkpt-1)

call Surface_DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
&    Mass,FORCE_CONSTANTS,LorR,q,nband,nrange,hm)

call slab_DynamicalMatrix_at_Q(nlayer,nband,nrange,hm,hslab)

call zheev_solver(nslab,hslab,e)

do i = 1, nslab
surfband(i,k,l) = sqrt(abs(e(i)))*(abs(e(i))/e(i))*Yscale
enddo
enddo
enddo
deallocate(hm,hslab,e)
end subroutine

! HAHAHA

!
!       %------------------%
!           write bands
!       %------------------%
!
subroutine write_bands(fn,nband,nkpt,nline,lmode,lmodes,bands)
character(*), intent(in) :: fn
integer, intent(in) :: nband, nkpt, nline
real*8, intent(in) :: lmode(nline), lmodes(nline+1)
real*8, intent(in) :: bands(nband,nkpt,nline)
real*8 :: x
integer :: i, k, l
write(*,"(a)") " Write bands to "//fn//".dat"
open(unit=11,file=fn//".dat",status="replace")
do i = 1, nband
do l = 1, nline
do k = 1, nkpt
x = lmodes(l)+(k-1)*lmode(l)/(nkpt-1)
write(11,"(2e20.10)") x, bands(i,k,l)
enddo
write(11,*)
enddo
!write(11,*)
enddo
close(11)
end subroutine

subroutine write_bands_q(fn,nband,nkpt,nline,lmode,lmodes,bands,kpath)
character(*), intent(in) :: fn
integer, intent(in) :: nband, nkpt, nline
real*8, intent(in) :: lmode(nline), lmodes(nline+1)
real*8, intent(in) :: bands(nband,nkpt,nline), kpath(3,nline,2)
real*8 :: x, q(3)
character(10) :: num
integer :: i, k, l, m
m = 0
open(unit=11,file=fn//"_2pi.dat",status="replace")
do i = 1, nband
m = m + 1
write(num,"(I4)") m
write(*,"(a)") " Write bands to "//fn//trim(adjustl(num))//".dat"
open(unit=12,file=fn//trim(adjustl(num))//".dat",status="replace")
do l = 1, nline
do k = 1, nkpt
x = (lmodes(l)+(k-1)*lmode(l)/(nkpt-1))*2*pi
write(11,"(2e20.10)") x, bands(i,k,l)
q = kpath(1:3,l,1)+(k-1)*(kpath(1:3,l,2)-kpath(1:3,l,1))/(nkpt-1)
write(12,"(3f12.6,2x,f12.6)") q, bands(i,k,l)
enddo
!write(11,*)
enddo
write(11,*)
write(12,*)
close(12)
enddo
close(11)
end subroutine


!
!       %------------------%
!           write bands_i
!       %------------------%
!
subroutine write_bands_i(fn,nband,iband,nkpt,nline,lmode,lmodes,bands)
character(*), intent(in) :: fn
integer, intent(in) :: nband, iband, nkpt, nline
real*8, intent(in) :: lmode(nline), lmodes(nline+1)
real*8, intent(in) :: bands(nband,nkpt,nline)
real*8 :: x
integer :: i, k, l
write(*,"(a)") " Write bands to "//fn//".dat"
open(unit=11,file=fn//".dat",status="replace")
do i = iband, iband+1
do l = 1, nline
do k = 1, nkpt
x = lmodes(l)+(k-1)*lmode(l)/(nkpt-1)
write(11,"(2e20.10)") x, bands(i,k,l)
enddo
write(11,*)
enddo
!write(11,*)
enddo
close(11)
end subroutine

!
!     %--------------------------%
!             plot band
!     %--------------------------%
!
subroutine plot_bands_i(fn,bfn,nband,iband,nkpt,nline,lmodes,kname,bands,Freq_unit)
character(*), intent(in) :: fn, bfn
integer, intent(in) :: nband, iband, nkpt, nline, Freq_unit
character(*), intent(in) :: kname(2,nline)
real*8, intent(in) :: lmodes(nline+1)
real*8, intent(in) :: bands(nband,nkpt,nline)
character(len=12) :: new_kname(2,nline)

real*8 :: emin, emax
integer :: i, l

! get new K name for plot
do l = 1, nline
do i = 1, 2
if (len_trim(adjustl(kname(i,l))) > 1) then
new_kname(i,l) = "{/Symbol "//kname(i,l)(1:1)//"}"
else
new_kname(i,l) = kname(i,l)
end if
enddo
enddo


! Write a gnuplot script example
write(*,"(a)") " Write a gnuplot script -> "//fn//".gnu"
open(unit=25, file=fn//".gnu", status='replace')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,'(a)') &
& "#set terminal postscript eps enhanced color font 'Times-Roman,20'"
write(25,'(a)') &
& "#set output '"//bfn//".eps'"
write(25,'(a)') &
& "#print 'The output is "//bfn//".eps'"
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

emin = minval(bands(iband,:,:))
emax = maxval(bands(iband+1,:,:))

if (nline >= 2) then
write(25,'(a)') "$vl << EOF"
do l = 2,nline
write(25,'(2f12.6)') lmodes(l), 0.0
write(25,'(2f12.6)') lmodes(l), emax
write(25,'(a)')
write(25,'(2f12.6)') lmodes(l), 0.0
write(25,'(2f12.6)') lmodes(l), emin
if (l < nline) write(25,'(a)')
enddo
write(25,'(a)') "EOF"
end if
write(25,'(a)')

write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "#set size 0.6, 0.8"
write(25,'(a)')

if (Freq_unit == 1) then
write(25,'(a)') "set ylabel 'Frequency (THz)'"
else
write(25,'(a)') "set ylabel 'Frequency (cm^{-1})'"
write(25,'(a)') "#set ylabel 'Frequency (cm$^{-1}$)'"
end if
write(25,'(a)')

write(25,'(a,f12.6,a,f12.6,a)') &
&   'set xrange [',  0.0, ' :', lmodes(nline+1), ']'
write(25,'(a,f12.6,a,f12.6,a)') &
&   'set yrange [', emin, ' :', emax, ']'
write(25,'(a)')

write(unit=25,fmt='(a)') 'set xtics (\'
write(25,'(3a,f12.6,a)') "'", trim(new_kname(1,1)), "'", &
&    lmodes(2)/3.0, ",\"
write(25,'(3a,f12.6,a)') "'", trim(new_kname(2,nline)), "'", &
&    lmodes(2)*2.0/3.0, ")"
write(25,'(a)')

write(25,'(a)')
write(25,'(a)') 'plot  \'
if (nline >= 2 ) write(25,'(a)') '$vl w l ls 2 dt (10,7),\'
if (nkpt <= 21) then
write(25,'(a)') '"'//bfn//'.dat" w lp ls 3 pt 6'
else
write(25,'(a)') '"'//bfn//'.dat" w l ls 3'
end if
write(25,'(a)')
write(25,'(a)')
close(25)
end subroutine

!
!     %--------------------------%
!             plot band
!     %--------------------------%
!
subroutine plot_bands(fn,bfn,nband,nkpt,nline,lmodes,kname,bands,Freq_unit)
character(*), intent(in) :: fn, bfn
integer, intent(in) :: nband, nkpt, nline, Freq_unit
character(*), intent(in) :: kname(2,nline)
real*8, intent(in) :: lmodes(nline+1)
real*8, intent(in) :: bands(nband,nkpt,nline)
character(len=12) :: new_kname(2,nline)

real*8 :: emin, emax
integer :: i, l

! get new K name for plot
do l = 1, nline
do i = 1, 2
if (len_trim(adjustl(kname(i,l))) > 1) then
new_kname(i,l) = "{/Symbol "//kname(i,l)(1:1)//"}"
else
new_kname(i,l) = kname(i,l)
end if
enddo
enddo


! Write a gnuplot script example
write(*,"(a)") " Write a gnuplot script -> "//fn//".gnu"
open(unit=25, file=fn//".gnu", status='replace')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,'(a)') &
& "#set terminal postscript eps enhanced color font 'Times-Roman,20'"
write(25,'(a)') &
& "#set output '"//bfn//".eps'"
write(25,'(a)') &
& "#print 'The output is "//bfn//".eps'"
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

emin = minval(bands(1,:,:))
emax = maxval(bands(nband,:,:))

if (nline >= 2) then
write(25,'(a)') "$vl << EOF"
do l = 2,nline
write(25,'(2f12.6)') lmodes(l), 0.0
write(25,'(2f12.6)') lmodes(l), emax
write(25,'(a)')
write(25,'(2f12.6)') lmodes(l), 0.0
write(25,'(2f12.6)') lmodes(l), emin
if (l < nline) write(25,'(a)')
enddo
write(25,'(a)') "EOF"
end if
write(25,'(a)')

write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "#set size 0.6, 0.8"
write(25,'(a)')

if (Freq_unit == 1) then
write(25,'(a)') "set ylabel 'Frequency (THz)'"
else
write(25,'(a)') "set ylabel 'Frequency (cm^{-1})'"
write(25,'(a)') "#set ylabel 'Frequency (cm$^{-1}$)'"
end if
write(25,'(a)')

write(25,'(a,f12.6,a,f12.6,a)') &
&   'set xrange [',  0.0, ' :', lmodes(nline+1), ']'
write(25,'(a,f12.6,a,f12.6,a)') &
&   'set yrange [', emin, ' :', emax, ']'
write(25,'(a)')

write(unit=25,fmt='(a)') 'set xtics (\'
write(25,'(3a,f12.6,a)') "'", trim(new_kname(1,1)), "'", &
&    lmodes(1), ",\"
do l = 2, nline
if (new_kname(2,l-1) == new_kname(1,l)) then
write(25,'(3a,f12.6,a)') "'", trim(new_kname(2,l-1)), "'", &
&    lmodes(l), ',\'
else
write(25,'(5a,f12.6,a)') "'", trim(new_kname(2,l-1)), ",", &
&    trim(new_kname(1,l)), "'", lmodes(l), ',\'
end if
enddo
write(25,'(3a,f12.6,a)') "'", trim(new_kname(2,nline)), "'", &
&    lmodes(nline+1), ")"
write(25,'(a)')

write(25,'(a)')
write(25,'(a)') 'plot  \'
if (nline >= 2 ) write(25,'(a)') '$vl w l ls 2 dt (10,7),\'
if (nkpt <= 21) then
write(25,'(a)') '"'//bfn//'.dat" w lp ls 3 pt 6'
else
write(25,'(a)') '"'//bfn//'.dat" w l ls 3'
end if
write(25,'(a)')
write(25,'(a)')
close(25)
end subroutine



!
!       %------------------%
!           get Xpt
!       %------------------%
!         stepest descent method to locate minimal
!
!       WAITING FOR UPDATE
!
subroutine get_Xpt(nband,nkpt,nline,bands,kpath,lmode,lmodes,nxpt,tol)
integer, intent(in) :: nband, nkpt, nline
real*8, intent(in) :: bands(nband,nkpt,nline), kpath(3,nline,2)
real*8, intent(in) :: lmode(nline), lmodes(nline+1)
integer, intent(out) :: nxpt
integer i, k, l, counter
real*8 :: x, q(3)
real*8, intent(in) :: tol

! crossing points in cart
open(unit=11,file="xpt.dat",status="unknown")

counter = 0
do l = 1, nline
do k = 1, nkpt
do i = 1, nband-1

if (bands(i+1,k,l) - bands(i,k,l) < tol) then
counter = counter + 1

q = kpath(1:3,l,1)+(k-1)*(kpath(1:3,l,2)-kpath(1:3,l,1))/(nkpt-1)

x = lmodes(l)+(k-1)*lmode(l)/(nkpt-1)
write(11,"(5f12.6,2x,i6,f12.6,i4,f12.6,e15.6)") x, (bands(i,k,l)+bands(i+1,k,l))/2.0, &
& q, i, bands(i,k,l), &
& i+1, bands(i+1,k,l), bands(i+1,k,l)-bands(i,k,l)

end if
enddo
enddo
enddo
nxpt = counter
close(11)
return
end subroutine


!
!     %--------------------------%
!             plot xpt
!     %--------------------------%
!
subroutine plot_xpt(fn,bfn,pfn,nband,nkpt,nline,lmodes,kname,bands,nxpt,Freq_unit)
character(*), intent(in) :: fn, bfn, pfn
integer, intent(in) :: nband, nkpt, nline, Freq_unit, nxpt
character(*), intent(in) :: kname(2,nline)
real*8, intent(in) :: lmodes(nline+1)
real*8, intent(in) :: bands(nband,nkpt,nline)
character(len=12) :: new_kname(2,nline)

real*8 :: emin, emax
integer :: i, l

! get new K name for plot
do l = 1, nline
do i = 1, 2
if (len_trim(adjustl(kname(i,l))) > 1) then
new_kname(i,l) = "{/Symbol "//kname(i,l)(1:1)//"}"
else
new_kname(i,l) = kname(i,l)
end if
enddo
enddo

! Write a gnuplot script example
write(*,"(a)") " Write a gnuplot script -> "//fn//".gnu"
open(unit=25, file=fn//".gnu", status='replace')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,'(a)') &
& "#set terminal postscript eps enhanced color font 'Times-Roman,20'"
write(25,'(a)') &
& "#set output '"//bfn//".eps'"
write(25,'(a)') &
& "#print 'The output is "//bfn//".eps'"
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

emin = minval(bands(1,:,:))
emax = maxval(bands(nband,:,:)) * 1.1

if (nline >= 2) then
write(25,'(a)') "$vl << EOF"
do l = 2,nline
write(25,'(2f12.6)') lmodes(l), 0.0
write(25,'(2f12.6)') lmodes(l), emax
write(25,'(a)')
write(25,'(2f12.6)') lmodes(l), 0.0
write(25,'(2f12.6)') lmodes(l), emin
if (l < nline) write(25,'(a)')
enddo
write(25,'(a)') "EOF"
end if
write(25,'(a)')

write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "#set size 0.6, 0.8"
write(25,'(a)')

if (Freq_unit == 1) then
write(25,'(a)') "set ylabel 'Frequency (THz)'"
else
write(25,'(a)') "set ylabel 'Frequency (cm^{-1})'"
end if
write(25,'(a)')

write(25,'(a,f12.6,a,f12.6,a)') &
&   'set xrange [',  0.0, ' :', lmodes(nline+1), ']'
write(25,'(a,f12.6,a,f12.6,a)') &
&   'set yrange [', emin, ' :', emax, ']'
write(25,'(a)')

write(unit=25,fmt='(a)') 'set xtics (\'
write(25,'(3a,f12.6,a)') "'", trim(new_kname(1,1)), "'", &
&    lmodes(1), ",\"

do l = 2, nline
if (new_kname(2,l-1) == new_kname(1,l)) then
write(25,'(3a,f12.6,a)') "'", trim(new_kname(2,l-1)), "'", &
&    lmodes(l), ',\'
else
write(25,'(5a,f12.6,a)') "'", trim(new_kname(2,l-1)), ",", &
&    trim(new_kname(1,l)), "'", lmodes(l), ',\'
end if
enddo
write(25,'(3a,f12.6,a)') "'", trim(new_kname(2,nline)), "'", &
&    lmodes(nline+1), ")"
write(25,'(a)')

write(25,'(a)') 'plot  \'
if (nline >= 2 ) write(25,'(a)') '$vl w l ls 2 dt (10,7),\'
if (nkpt <= 21) then
write(25,'(a)') '"'//bfn//'.dat" w lp ls 3 pt 6 ,\'
else
write(25,'(a)') '"'//bfn//'.dat" w l ls 3 ,\'
end if
if (nxpt > 0) write(25,'(a)') '"'//pfn//'.dat" w p ls 4 pt 6 ps 2'
write(25,'(a)')
write(25,'(a)')
close(25)
end subroutine


!
!       %----------------------------%
!           get band i i+1 and gap
!       %----------------------------%
!
subroutine get_bandXYZ_plane(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     qmesh,q,iband,radius,Yscale)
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

integer, intent(in) :: qmesh(2)
real*8, intent(in) :: q(3), radius
integer, intent(in) :: iband

real*8 :: dirtXYZ(3,3), cartXYZ(3,3)

! BANDS
real*8, intent(in) :: Yscale ! VaspToCm or VaspToTHz
real*8, allocatable :: bandXYZ(:,:,:,:)

external :: zheev_solver

real*8 :: v(3), q_cart(3), eq
complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)
real*8, allocatable :: bands(:)

integer :: i, j, k, l, l1, l2, N1, N2

nband = 3*np
allocate(bands(nband))
allocate(h(nband,nband),e(nband))

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
call zheev_solver(nband,h,e)
do k = 1, nband
bands(k) = sqrt(abs(e(k)))*(abs(e(k))/e(k))*Yscale
enddo
eq = (bands(iband+1) + bands(iband))/2.0
write(*,"(a,f15.8)") " E(q) = ", eq

N1 = qmesh(1)
N2 = qmesh(2)

cartXYZ(:,1) = radius * (/1.0, 0.0, 0.0/)
cartXYZ(:,2) = radius * (/0.0, 1.0, 0.0/)
cartXYZ(:,3) = radius * (/0.0, 0.0, 1.0/)
do i = 1, 3
call cart2dirt(3,pa,pb,cartXYZ(:,i),dirtXYZ(:,i))
enddo
call dirt2cart(3,pa,pb,q,q_cart)

allocate(bandXYZ(3,3,N1,N2))

do l = 1, 3 ! loop over xy yz zx

l1 = l
l2 = l+1 - (l/3)*3

do j = 1, N2
do i = 1, N1

v = q + (dble(i-1)/(N1-1)-0.5)*dirtXYZ(:,l1) &
& + (dble(j-1)/(N2-1)-0.5)*dirtXYZ(:,l2)

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,v,nband,h)
call zheev_solver(nband,h,e)
do k = 1, nband
bands(k) = sqrt(abs(e(k)))*(abs(e(k))/e(k))*Yscale
enddo

!bandXYZ(1,l,i,j) = bands(iband)
!bandXYZ(2,l,i,j) = bands(iband+1)
!bandXYZ(3,l,i,j) = bands(iband+1) - bands(iband)

bandXYZ(1,l,i,j) = bands(iband) - eq
bandXYZ(2,l,i,j) = bands(iband+1) -eq
bandXYZ(3,l,i,j) = bands(iband+1) - bands(iband)

enddo
enddo
enddo

call write_reference_plane(qmesh,q_cart,cartXYZ,eq - eq)

call write_bandXYZ_plane(qmesh,q_cart,cartXYZ,bandXYZ)

deallocate(h,e,bands,bandXYZ)
end subroutine


!
!     %----------------------%
!         write bandXYZ
!     %----------------------%
!
subroutine write_reference_plane(qmesh,q_cart,cartXYZ,e)
integer, intent(in) :: qmesh(2)
real*8, intent(in) :: q_cart(3), cartXYZ(3,3)
real*8, intent(in) :: e

character(len=12) :: fnames(3)
real*8 :: v(3)
integer i, j, k, l, l1, l2, N1, N2

N1 = qmesh(1)
N2 = qmesh(2)

fnames(1) = "Refxy.dat"
fnames(2) = "Refyz.dat"
fnames(3) = "Refzx.dat"
do l = 1, 3

l1 = l
l2 = l+1 - (l/3)*3

open(unit=11,file=trim(fnames(l)),status="unknown")
write(6,"(a)") " Write Ref to "//fnames(l)
do j = 1, N2
do i = 1, N1
v = (dble(i-1)/(N1-1)-0.5)*cartXYZ(:,l1) &
& + (dble(j-1)/(N2-1)-0.5)*cartXYZ(:,l2)
!v = q_cart + (dble(i-1)/(N1-1)-0.5)*cartXYZ(:,l1) &
!& + (dble(j-1)/(N2-1)-0.5)*cartXYZ(:,l2)
write(11,"(3e15.6)") v(l1), v(l2), e
enddo
write(11,"(a)")
enddo
close(11)
enddo
end subroutine


!
!     %----------------------%
!         write bandXYZ
!     %----------------------%
!
subroutine write_bandXYZ_plane(qmesh,q_cart,cartXYZ,bandXYZ)
integer, intent(in) :: qmesh(2)
real*8, intent(in) :: q_cart(3), cartXYZ(3,3)
real*8, intent(in) :: bandXYZ(3,3,qmesh(1),qmesh(2))

character(len=12) :: fnames(3)
real*8 :: v(3)
integer i, j, k, l, l1, l2, N1, N2

N1 = qmesh(1)
N2 = qmesh(2)

fnames(1) = "bandxy.dat"
fnames(2) = "bandyz.dat"
fnames(3) = "bandzx.dat"
do l = 1, 3

l1 = l
l2 = l+1 - (l/3)*3

open(unit=11,file=trim(fnames(l)),status="unknown")
write(6,"(a)") " Write bands to "//fnames(l)
do j = 1, N2
do i = 1, N1
v = (dble(i-1)/(N1-1)-0.5)*cartXYZ(:,l1) &
& + (dble(j-1)/(N2-1)-0.5)*cartXYZ(:,l2)
!v = q_cart + (dble(i-1)/(N1-1)-0.5)*cartXYZ(:,l1) &
!& + (dble(j-1)/(N2-1)-0.5)*cartXYZ(:,l2)
write(11,"(5e15.6)") v(l1), v(l2), bandXYZ(:,l,i,j)
enddo
write(11,"(a)")
enddo
close(11)
enddo
end subroutine


! plot bandXYZ
subroutine plot_bandXYZ_plane(Freq_unit)
integer, intent(in) :: Freq_unit

! Write a gnuplot script example
write(*,"(a)") " Write a gnuplot script -> plotbandplane.gnu"
open(unit=25, file="plotbandplane.gnu", status='replace')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,10' persist"
write(25,"(a)")
write(25,'(a)') "#set terminal postscript eps enhanced color font 'Times-Roman,10'"
write(25,'(a)') "#set output 'bandxyz.eps'"
write(25,'(a)') "#print 'The output is bandxyz.eps'"
write(25,"(a)")
write(25,'(a)') "#set terminal epslatex standalone color"
write(25,'(a)') "#set output 'bandxyz.tex'"
write(25,'(a)') "#print 'The output is bandxyz.tex'"
write(25,"(a)")
write(25,"(a)")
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
write(25,"(a)") "set border 4095"
write(25,"(a)")
write(25,"(a)") "set pm3d"
write(25,"(a)") "set hidden3d"
write(25,"(a)") "set pm3d depth lighting"
write(25,"(a)") "set ticslevel 0"
write(25,"(a)") "#set cbrange [ 0 : 1 ]"
write(25,"(a)") "#set palette defined (0 'white', 1 'black')"
write(25,"(a)") "#set palette defined (-1 'blue', 0 'white', 1 'red')"
write(25,"(a)") "#set palette defined (-1  '#a0b6cd', 0 'white', 1 '#a08020')"
write(25,"(a)") "#set palette defined (-1 'black',  0 'red', 1 'yellow')"
write(25,"(a)") "#load 'viridis.pal'"
write(25,"(a)") "#load 'plasma.pal'"
write(25,"(a)") "load 'magma.pal'"
write(25,"(a)") "#load 'inferno.pal'"
write(25,"(a)") "#load 'parula.pal'"
write(25,"(a)")
write(25,"(a)") "#set style fill transparent solid 1.0"
write(25,"(a)") "set pm3d interpolate 0, 0"
write(25,"(a)") "#unset colorbox"
write(25,"(a)") "unset surface"
write(25,"(a)")

write(25,"(a)") "unset key"
write(25,"(a)") "unset colorbox"
write(25,"(a)") "unset xtics"
write(25,"(a)") "unset ytics"
write(25,"(a)") "set ztics"
write(25,"(a)")

call write_gnuplot_palette

if (Freq_unit == 1) then
write(25,"(a)") "set zlabel 'Frequency (THz)' rotate by 90 offset -3, 0"
else
write(25,"(a)") "set zlabel 'Frequency (cm^{-1})' rotate by 90 offset -3, 0"
end if
write(25,"(a)")
write(25,"(a)") "set view 85, 10"
write(25,"(a)")
write(25,"(a)") "set multiplot"
write(25,"(a)")
write(25,"(a)") "set origin 0.01, 0.0"
write(25,"(a)") "set size 0.4, 1.0"
write(25,"(a)") "set xlabel 'k_x' offset 0, -1"
write(25,"(a)") "set ylabel 'k_y' offset -5, -1"
write(25,"(a)") 'splot "bandxy.dat" u 1:2:3 w l,\'
write(25,"(a)") '"bandxy.dat"  u 1:2:4 w l'
write(25,"(a)")
write(25,"(a)") "unset zlabel"
write(25,"(a)") "set origin 0.31, 0.0"
write(25,"(a)") "set size 0.4, 1.0"
write(25,"(a)") "set xlabel 'k_y' offset 0, -1"
write(25,"(a)") "set ylabel 'k_z' offset -5, -1"
write(25,"(a)") 'splot "bandyz.dat" u 1:2:3 w l,\'
write(25,"(a)") '"bandyz.dat"  u 1:2:4 w l'
write(25,"(a)")
write(25,"(a)") "set origin 0.61, 0.0"
write(25,"(a)") "set size 0.4, 1.0"
write(25,"(a)") "set xlabel 'k_z' offset 0, -1"
write(25,"(a)") "set ylabel 'k_x' offset -5, -1"
write(25,"(a)") 'splot "bandzx.dat" u 1:2:3 w l,\'
write(25,"(a)") '"bandzx.dat"  u 1:2:4 w l'
write(25,"(a)")
write(25,"(a)") "unset multiplot"
write(25,"(a)")
write(25,"(a)")
close(25)



write(*,"(a)") " Write a gnuplot script -> plotcontour.gnu"
open(unit=25, file="plotcontour.gnu", status='replace')
write(25,"(a)") "set terminal qt enhanced font 'Helvetica,10' persist"
write(25,"(a)")
write(25,"(a)") "#set terminal postscript eps enhanced color font 'Times-Roman,20'"
write(25,"(a)") "#set output 'gap.eps'"
write(25,"(a)") "#print 'The output is gap.eps'"
write(25,"(a)")
write(25,"(a)") "#set terminal epslatex standalone color"
write(25,"(a)") "#set output 'gap.tex'"
write(25,"(a)") "#print 'The output is gap.tex'"
write(25,"(a)")
write(25,"(a)") "set style line 1   lc rgb '#ffffff' lt 1 lw 2 # white"
write(25,"(a)") "set style line 2   lc rgb '#000000' lt 1 lw 2 # black"
write(25,"(a)") "set style line 3   lc rgb '#dd181f' lt 1 lw 2 # red"
write(25,"(a)") "set style line 4   lc rgb '#0060ad' lt 1 lw 2 # blue"
write(25,"(a)") "set style line 5   lc rgb '#006400' lt 1 lw 2 # dark-green"
write(25,"(a)") "set style line 6   lc rgb '#b8860b' lt 1 lw 2 # dark-goldenrod"
write(25,"(a)") "set style line 7   lc rgb '#c000ff' lt 1 lw 2 # dark-magenta"
write(25,"(a)") "set style line 8   lc rgb '#00eeee' lt 1 lw 2 # dark-cyan"
write(25,"(a)") "set style line 9   lc rgb '#c04000' lt 1 lw 2 # dark-orange"
write(25,"(a)") "set style line 53  lc rgb '#e5e5e5' lt 1 lw 2 # grey90"
write(25,"(a)")
write(25,"(a)") "set border linewidth 1"
write(25,"(a)") "unset key"
write(25,"(a)") "set size ratio -1"
write(25,"(a)")
write(25,"(a)") "unset xtics"
write(25,"(a)") "unset ytics"
write(25,"(a)") "set contour"
write(25,"(a)") "set view map"
write(25,"(a)") "unset surface"
write(25,"(a)") "set cntrparam levels 48"
write(25,"(a)") "set isosamples 100,100"
write(25,"(a)")
write(25,"(a)") "set multiplot layout 1,3"
write(25,"(a)") "set xlabel 'k_x'"
write(25,"(a)") "set ylabel 'k_y'"
write(25,"(a)") "splot 'bandxy.dat' u 1:2:5 w l"
write(25,"(a)") "set xlabel 'k_y'"
write(25,"(a)") "set ylabel 'k_z'"
write(25,"(a)") "splot 'bandyz.dat' u 1:2:5 w l"
write(25,"(a)") "set xlabel 'k_z'"
write(25,"(a)") "set ylabel 'k_x'"
write(25,"(a)") "splot 'bandzx.dat' u 1:2:5 w l"
write(25,"(a)") "unset multiplot"
write(25,"(a)")
write(25,"(a)")
close(25)
end subroutine


!
!       %----------------------------%
!           get band i i+1 and gap
!       %----------------------------%
!
subroutine get_bandXYZ_line(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     nkpt,q,iband,radius,Yscale)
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

integer, intent(in) :: nkpt
real*8, intent(in) :: q(3), radius
integer, intent(in) :: iband

real*8 :: dirtXYZ(3,3), cartXYZ(3,3)

! BANDS
real*8, intent(in) :: Yscale ! VaspToCm or VaspToTHz
real*8, allocatable :: bandXYZ(:,:,:)

external :: zheev_solver

real*8 :: v(3), q_cart(3), eq
complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)
real*8, allocatable :: bands(:)

integer :: i, j, k, l, l1, l2, N1, N2

nband = 3*np
allocate(bands(nband))
allocate(h(nband,nband),e(nband))

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
call zheev_solver(nband,h,e)
do k = 1, nband
bands(k) = sqrt(abs(e(k)))*(abs(e(k))/e(k))*Yscale
enddo
eq = (bands(iband+1) + bands(iband))/2.0
write(*,"(a,f15.8)") " E(q) = ", eq


cartXYZ(:,1) = radius * (/1.0, 0.0, 0.0/)
cartXYZ(:,2) = radius * (/0.0, 1.0, 0.0/)
cartXYZ(:,3) = radius * (/0.0, 0.0, 1.0/)
do i = 1, 3
call cart2dirt(3,pa,pb,cartXYZ(:,i),dirtXYZ(:,i))
enddo
call dirt2cart(3,pa,pb,q,q_cart)

allocate(bandXYZ(3,3,nkpt))

do l = 1, 3 ! loop over x y z

do i = 1, nkpt

v = q + (dble(i-1)/(nkpt-1)-0.5)*dirtXYZ(:,l)

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,v,nband,h)
call zheev_solver(nband,h,e)
do k = 1, nband
bands(k) = sqrt(abs(e(k)))*(abs(e(k))/e(k))*Yscale
enddo

bandXYZ(1,l,i) = bands(iband) - eq
bandXYZ(2,l,i) = bands(iband+1) - eq
bandXYZ(3,l,i) = bands(iband+1) - bands(iband)
enddo
enddo

call write_bandXYZ_line(nkpt,q_cart,cartXYZ,bandXYZ)

deallocate(h,e,bands)
end subroutine




!
!     %----------------------%
!         write bandXYZ
!     %----------------------%
!
subroutine write_bandXYZ_line(nkpt,q_cart,cartXYZ,bandXYZ)
integer, intent(in) :: nkpt
real*8, intent(in) :: q_cart(3), cartXYZ(3,3)
real*8, intent(in) :: bandXYZ(3,3,nkpt)

real*8 :: v(3)
integer i, j, k, l

open(unit=11,file="bandline.dat",status="unknown")
write(6,"(a)") " Write bands to bandline.dat"
do k = 1, 2 ! bands
do i = 1, nkpt
v = (dble(i-1)/(nkpt-1)-0.5)*cartXYZ(:,1)
write(11,"(4e15.6)") v(1), bandXYZ(k,:,i)
enddo
write(11,"(a)")
enddo
close(11)
end subroutine


!     %----------------------%
!         plot bandXYZ
!     %----------------------%
!
subroutine plot_bandXYZ_line(nkpt,Freq_unit)
integer, intent(in) :: nkpt
integer, intent(in) :: Freq_unit

! Write a gnuplot script example
write(*,"(a)") " Write a gnuplot script -> plotbandline.gnu"
open(unit=25, file="plotbandline.gnu", status='replace')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,10' persist"
write(25,"(a)")
write(25,'(a)') "#set terminal postscript eps enhanced color font 'Times-Roman,10'"
write(25,'(a)') "#set output 'out.eps'"
write(25,'(a)') "#print 'The output is out.eps'"
write(25,"(a)")
write(25,'(a)') "#set terminal epslatex standalone color"
write(25,'(a)') "#set output 'out.tex'"
write(25,'(a)') "#print 'The output is out.tex'"
write(25,"(a)")
write(25,"(a)")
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
write(25,"(a)")

write(25,"(a)") "unset key"
write(25,"(a)")

call write_gnuplot_palette

if (Freq_unit == 1) then
write(25,"(a)") "set ylabel 'Frequency (THz)'"
else
write(25,"(a)") "set ylabel 'Frequency (cm^{-1})'"
end if
write(25,"(a)")
write(25,"(a)") "set multiplot"

write(25,"(a)")
write(25,"(a)") "set origin 0.01, 0.3"
write(25,"(a)") "set size 0.35, 0.35"
write(25,"(a)") "set xlabel 'k_x'"
if (nkpt < 30) then
write(25,"(a)") "plot 'bandline.dat' u 1:2 w p ls 3 lw 1 pt 6"
else
write(25,"(a)") "plot 'bandline.dat' u 1:2 w l ls 3 lw 1"
end if

write(25,"(a)")
write(25,"(a)") "unset ylabel"
write(25,"(a)") "set origin 0.31, 0.3"
write(25,"(a)") "set size 0.35, 0.35"
write(25,"(a)") "set xlabel 'k_y'"
if (nkpt < 30) then
write(25,"(a)") "plot 'bandline.dat' u 1:3 w p ls 3 lw 1 pt 6"
else
write(25,"(a)") "plot 'bandline.dat' u 1:3 w l ls 3 lw 1"
end if

write(25,"(a)")
write(25,"(a)") "set origin 0.61, 0.3"
write(25,"(a)") "set size 0.35, 0.35"
write(25,"(a)") "set xlabel 'k_z'"
if (nkpt < 30) then
write(25,"(a)") "plot 'bandline.dat' u 1:4 w p ls 3 lw 1 pt 6"
else
write(25,"(a)") "plot 'bandline.dat' u 1:4 w l ls 3 lw 1"
end if

write(25,"(a)") "unset multiplot"
write(25,"(a)")
write(25,"(a)")
close(25)
end subroutine







!
!       %----------------------------%
!           get band i i+1 and gap
!       %----------------------------%
!
subroutine get_bandXYZ_3d(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     nkpt,q,iband,radius,Yscale)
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

integer, intent(in) :: nkpt
real*8, intent(in) :: q(3), radius
integer, intent(in) :: iband

real*8 :: dirtXYZ(3,3), cartXYZ(3,3)

! BANDS
real*8, intent(in) :: Yscale ! VaspToCm or VaspToTHz
!real*8, allocatable :: bandXYZ(:,:,:)

external :: zheev_solver

real*8 :: v(3), w(3), q_cart(3), eq
complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)
real*8, allocatable :: bands(:)

integer :: i, j, k, l, l1, l2, N1, N2

integer :: i1, i2, i3

nband = 3*np
allocate(bands(nband))
allocate(h(nband,nband),e(nband))

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)
call zheev_solver(nband,h,e)
do k = 1, nband
bands(k) = sqrt(abs(e(k)))*(abs(e(k))/e(k))*Yscale
enddo
eq = (bands(iband+1) + bands(iband))/2.0
write(*,"(a,f15.8)") " E(q) = ", eq



cartXYZ(:,1) = radius * (/1.0, 0.0, 0.0/)
cartXYZ(:,2) = radius * (/0.0, 1.0, 0.0/)
cartXYZ(:,3) = radius * (/0.0, 0.0, 1.0/)
do i = 1, 3
call cart2dirt(3,pa,pb,cartXYZ(:,i),dirtXYZ(:,i))
enddo
call dirt2cart(3,pa,pb,q,q_cart)

open(unit=11,file="band1.dat",status="unknown")
open(unit=12,file="band2.dat",status="unknown")
open(unit=13,file="gap.dat",status="unknown")

write(6,"(a)") " Write band to band1.dat"
write(6,"(a)") " Write band to band2.dat"
write(6,"(a)") " Write data to gap.dat"

do i3 = 1, nkpt
do i2 = 1, nkpt
do i1 = 1, nkpt

v = q + (dble(i1-1)/(nkpt-1)-0.5)*dirtXYZ(:,1) &
& + (dble(i2-1)/(nkpt-1)-0.5)*dirtXYZ(:,2) &
& + (dble(i3-1)/(nkpt-1)-0.5)*dirtXYZ(:,3)

w = (dble(i1-1)/(nkpt-1)-0.5)*cartXYZ(:,1) &
& + (dble(i2-1)/(nkpt-1)-0.5)*cartXYZ(:,2) &
& + (dble(i3-1)/(nkpt-1)-0.5)*cartXYZ(:,3)

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,v,nband,h)
call zheev_solver(nband,h,e)
do k = 1, nband
bands(k) = sqrt(abs(e(k)))*(abs(e(k))/e(k))*Yscale
enddo

write(11,"(4e15.6)") w, bands(iband) - eq
write(12,"(4e15.6)") w, bands(iband+1) - eq
write(13,"(4e15.6)") w, bands(iband+1) - bands(iband)

enddo
write(11,*)
write(12,*)
write(13,*)
enddo
write(11,*)
write(12,*)
write(13,*)
enddo

close(11)
close(12)
close(13)
deallocate(h,e,bands)
end subroutine



end module

