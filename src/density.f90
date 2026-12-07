!######################################################################
! Module : density
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content: Some constant
!######################################################################
module density
use const
use poscar
use utilities, only : Lorentz_delta
use dynmat
use green
implicit none


! bulk dos
real*8, allocatable :: dos(:,:)


! Density of state
integer :: NEDOS
real*8 :: emin, emax
real*8 :: eta, tol

real*8, allocatable :: surfdos(:,:,:)
real*8, allocatable :: bulkdos(:,:,:)
real*8, allocatable :: surfdos_only(:,:,:)


! DOS at given E
real*8 :: afreq
real*8, allocatable :: surfdose(:,:)
real*8, allocatable :: bulkdose(:,:)
real*8, allocatable :: surfdose_only(:,:)
integer :: LorR ! 1 for left, 2 for right surface


contains

!
!     %--------------------------------%
!           read kmesh eta NEDOS
!     %--------------------------------%
!           dos.in
subroutine read_dos_input(fn,kmesh,eta,NEDOS)
character(*), intent(in) :: fn
integer, intent(out) :: kmesh(3), NEDOS
real*8, intent(out) :: eta
integer i

call is_file_exist(fn)
open(unit=10,file=fn,status="old")
read(10,*) (kmesh(i), i = 1,3)
read(10,*) eta
read(10,*) NEDOS
close(10)
end subroutine

!
!     %--------------------------------%
!           write kmesh eta NEDOS
!     %--------------------------------%
!
subroutine write_dos_input(kmesh,eta,NEDOS,Freq_unit)
integer, intent(in) :: kmesh(3), NEDOS, Freq_unit
real*8, intent(in) :: eta
write(6,"(a,3i4)") " kmesh = ", kmesh
write(unit=6,fmt="(a,f10.4)",advance="no") " eta = ", eta
call write_Freq_unit(Freq_unit)
write(6,"(a,i6)") " NEDOS = ", NEDOS
end subroutine


!
!     %---------------------------%
!           read NEDOS emin emax
!     %---------------------------%
!        surf.in
subroutine read_surf_input(fn,eta,tol,NEDOS,emin,emax)
character(*), intent(in) :: fn
integer, intent(out) :: NEDOS
real*8, intent(out) :: eta, tol, emin, emax

call is_file_exist(fn)
open(unit=10,file=fn,status="old")
read(10,*) eta, tol
read(10,*) NEDOS, emin, emax
close(10)
end subroutine

subroutine write_surf_input(eta,tol,NEDOS,emin,emax,Freq_unit)
integer, intent(in) :: NEDOS, Freq_unit
real*8, intent(in) :: eta, tol, emin, emax
write(unit=6,fmt="(a,e15.6)",advance="no") " eta = ", eta
call write_Freq_unit(Freq_unit)
write(6,"(a,e15.6)") " Tolerance = ", tol
write(6,"(a,i4)") " NEDOS = ", NEDOS
write(unit=6,fmt="(a,2f10.4)",advance="no") " EMIN, EMAX = ", emin, emax
call write_Freq_unit(Freq_unit)
end subroutine


!
!     %---------------------------%
!           read NEDOS emin emax
!     %---------------------------%
!        surfe.in
subroutine read_surfe_input(fn,eta,tol,qmesh)
character(*), intent(in) :: fn
integer, intent(out) :: qmesh(2)
real*8, intent(out) :: eta, tol
integer i

call is_file_exist(fn)
open(unit=10,file=fn,status="old")
read(10,*) eta, tol
read(10,*) (qmesh(i),i=1,2)
close(10)
end subroutine

!
!     %---------------------------%
!           write surfe.in
!     %---------------------------%
!        surfe.in
subroutine write_surfe_input(eta,tol,afreq,qmesh,Freq_unit)
integer, intent(in) :: qmesh(2), Freq_unit
real*8, intent(in) :: eta, tol, afreq
write(unit=6,fmt="(a,e15.6)",advance="no") " eta = ", eta
call write_Freq_unit(Freq_unit)
write(6,"(a,e15.6)") " Tolerance = ", tol
write(6,"(a,2i6)") " qmesh = ", qmesh
write(unit=6,fmt="(a,f10.4)",advance="no") " Frequency at ", afreq
call write_Freq_unit(Freq_unit)
end subroutine


!
!       %------------------%
!           get dos
!       %------------------%
!
subroutine get_dos(ntype,np,ns,p2s,s2p,p2a,s2a,&
&     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
&     kmesh,Yscale,eta,NEDOS,dos,Freq_unit)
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
integer, intent(in) :: kmesh(3)
! dos
real*8, intent(in) :: Yscale
integer, intent(in) :: NEDOS, Freq_unit
real*8, allocatable, intent(out) :: dos(:,:)

external :: zheev_solver

real*8 :: q(3)
complex*16, allocatable :: h(:,:)
real*8, allocatable :: e(:)
integer :: nband
real*8, allocatable :: bands(:,:,:,:)

! Gaussian or Lorentz
real*8 :: eta, emin, emax, e1, e2, d_, t
integer :: i, j, k, l, m

nband = 3*np
allocate(bands(nband,kmesh(1),kmesh(2),kmesh(3)))
allocate(h(nband,nband),e(nband))

do l = 1, kmesh(3)
do k = 1, kmesh(2)
do j = 1, kmesh(1)
q(1) = dble(j-1)/dble(kmesh(1))
q(2) = dble(k-1)/dble(kmesh(2))
q(3) = dble(l-1)/dble(kmesh(3))

call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)

call zheev_solver(nband,h,e)

do i = 1, nband
bands(i,j,k,l) = sqrt(abs(e(i)))*(abs(e(i))/e(i))*Yscale
enddo
enddo
enddo
enddo
deallocate(h,e)

emin = minval(bands(1,:,:,:))
emax = maxval(bands(nband,:,:,:))

write(unit=6,fmt="(a,f10.4)",advance="no") &
& " The energy range is ", emax-emin
call write_Freq_unit(Freq_unit)

write(unit=6,fmt="(a,f10.4)",advance="no") &
& " A good eta is (1/200) ", (emax-emin)/200.0
call write_Freq_unit(Freq_unit)

e1 = emin-0.2*(emax-emin)
e2 = emax+0.2*(emax-emin)

allocate(dos(2,NEDOS))

!Total = 0.0
do m = 1, NEDOS
dos(1,m) = e1+(m-1)*(e2-e1)/(NEDOS-1)
d_ = 0.0
do l = 1, kmesh(3)
do k = 1, kmesh(2)
do j = 1, kmesh(1)
do i = 1, nband
t = dos(1,m)-bands(i,j,k,l)
d_ = d_ + Lorentz_delta(t,eta)
!      Temp = Temp + Gaussian_delta(t,eta)
!Total = Total+Temp
enddo
enddo
enddo
enddo
dos(2,m) = d_/product(kmesh)
enddo
deallocate(bands)
!write(*,"(a,e15.6)") "Total = ", Total/nband/NEDOS/product(kmesh)
end subroutine

!
!       %------------------%
!           write dos
!       %------------------%
!
subroutine write_dos(fn,NEDOS,dos)
character(*), intent(in) :: fn
integer, intent(in) :: NEDOS
real*8, intent(in) :: dos(2,NEDOS)
integer :: i
write(*,"(a)") " Write dos to "//fn//".dat"
open(unit=11,file=fn//".dat",status="replace")
do i = 1, NEDOS
write(11,"(f12.6,f15.6)") dos(1,i), dos(2,i)
enddo
close(11)
end subroutine

!
!      %---------------------%
!         get_surface_dos
!      %---------------------%
!
subroutine get_surfdos(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
&    Mass,FORCE_CONSTANTS,nkpt,nline,kpath,&
&    tol,eta,NEDOS,emin,emax,LorR,Yscale,&
&    surfdos,bulkdos,surfdos_only)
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

real*8, intent(in) :: tol, eta, emin, emax
integer, intent(in) :: NEDOS

integer, intent(in) :: LorR
real*8, intent(in) :: Yscale
real*8, allocatable, intent(out) :: surfdos(:,:,:)
real*8, allocatable, intent(out) :: bulkdos(:,:,:)
real*8, allocatable, intent(out) :: surfdos_only(:,:,:)

complex*16, allocatable :: surfGreen(:,:), bulkGreen(:,:)
complex*16, allocatable :: hm(:,:,:), h00(:,:), h01(:,:)
real*8 :: q(2), e, dr, db, invY
integer :: nband, nrange, npl, i, k, l, info
complex*16 :: z

allocate(surfdos(NEDOS,nkpt,nline))
allocate(bulkdos(NEDOS,nkpt,nline))
allocate(surfdos_only(NEDOS,nkpt,nline))

! Principal layers of nrange unit layers (npl = nband*nrange); the printed DOS is that of
! the outermost unit layer (surface) and per unit layer (bulk).
nband = 3*np
nrange = surface_layer_range(ns,np,degenercy,newSIV)
write(*,"(a,i3,a)") " Principal layer: ", nrange, " unit layer(s)"
npl = nband*nrange
allocate(hm(nband,nband,0:nrange), h00(npl,npl), h01(npl,npl))
allocate(surfGreen(npl,npl))
allocate(bulkGreen(npl,npl))

do l = 1, nline
do k = 1, nkpt
q=kpath(:,l,1)+(k-1)*(kpath(:,l,2)-kpath(:,l,1))/(nkpt-1)

call Surface_DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
&    Mass,FORCE_CONSTANTS,LorR,q,nband,nrange,hm)
call principal_layer(nband,nrange,hm,h00,h01)

do i = 1, NEDOS
e = emin+(i-1)*(emax-emin)/(NEDOS-1)
z = e/abs(e)*(e/Yscale+iz*eta)**2
call Green1985(npl,h00,h01,z,tol,surfGreen,bulkGreen,info)

call get_surfdos_from_Green(npl,nband,surfGreen,bulkGreen,dr,db)

invY = 2.0*e/Yscale ! or 1
surfdos(i,k,l) = log(dr*invY)
bulkdos(i,k,l) = log(db*invY)
surfdos_only(i,k,l) = (dr-db)*invY
enddo
enddo
enddo
deallocate(hm,h00,h01,surfGreen,bulkGreen)
end subroutine



!
!      %-------------------------------%
!                get surfdose
!      %-------------------------------%
!
subroutine get_surfdose(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
&    Mass,FORCE_CONSTANTS,n,KplaneD,qmesh,&
&    tol,eta,e,LorR,Yscale,surfdose,bulkdose,surfdose_only)

! POSCAR
integer, intent(in) :: ntype, np, ns
integer, intent(in) :: p2s(np), s2p(ns), p2a(np), s2a(ns)
integer, intent(in) :: degenercy(ns,np)
type (RV), intent(in) :: newSRV(ns,np)
type (IV), intent(in) :: newSIV(ns,np)

real*8, intent(in) :: Mass(ntype)

real*8, intent(in) :: FORCE_CONSTANTS(3,3,ns,ns)

integer, intent(in) :: n
real*8, intent(in) :: KplaneD(n,3)
integer, intent(in) :: qmesh(2)

real*8, intent(in) :: tol, eta, e
integer, intent(in) :: LorR
real*8, intent(in) :: Yscale
real*8, allocatable, intent(out) :: surfdose(:,:)
real*8, allocatable, intent(out) :: bulkdose(:,:)
real*8, allocatable, intent(out) :: surfdose_only(:,:)

complex*16, allocatable :: surfGreen(:,:), bulkGreen(:,:)
complex*16, allocatable :: hm(:,:,:), h00(:,:), h01(:,:)
real*8 :: q(2), dr, db, invY
integer :: nband, nrange, npl, i, j, info
complex*16 :: z

allocate(surfdose(qmesh(1),qmesh(2)))
allocate(bulkdose(qmesh(1),qmesh(2)))
allocate(surfdose_only(qmesh(1),qmesh(2)))

! Principal layers of nrange unit layers (npl = nband*nrange); the printed DOS is that of
! the outermost unit layer (surface) and per unit layer (bulk).
nband = 3*np
nrange = surface_layer_range(ns,np,degenercy,newSIV)
write(*,"(a,i3,a)") " Principal layer: ", nrange, " unit layer(s)"
npl = nband*nrange
allocate(hm(nband,nband,0:nrange), h00(npl,npl), h01(npl,npl))
allocate(surfGreen(npl,npl))
allocate(bulkGreen(npl,npl))

do j = 1, qmesh(2)
do i = 1, qmesh(1)
q = KplaneD(:,1) &
&    + (i-1)/dble(qmesh(1)-1) * KplaneD(:,2) &
&    + (j-1)/dble(qmesh(2)-1) * KplaneD(:,3)

call Surface_DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
&    Mass,FORCE_CONSTANTS,LorR,q,nband,nrange,hm)
call principal_layer(nband,nrange,hm,h00,h01)

z = e/abs(e)*(e/Yscale+iz*eta)**2
call Green1985(npl,h00,h01,z,tol,surfGreen,bulkGreen,info)

call get_surfdos_from_Green(npl,nband,surfGreen,bulkGreen,dr,db)

invY = 2.0*e/Yscale
surfdose(i,j) = log(dr*invY)
bulkdose(i,j) = log(db*invY)
surfdose_only(i,j) = (dr-db)*invY
enddo
enddo
deallocate(hm,h00,h01,surfGreen,bulkGreen)
end subroutine


!
!     %----------------%
!        write dos
!     %----------------%
!
subroutine write_surfdos(fn,nkpt,nline,lmode,lmodes,&
&    NEDOS,emin,emax,surfdos,bulkdos,surfdos_only)
character(*), intent(in) :: fn
integer, intent(in) :: nkpt, nline, NEDOS
real*8, intent(in) :: lmode(nline), lmodes(nline+1), emin, emax
real*8, intent(in) :: surfdos(NEDOS,nkpt,nline)
real*8, intent(in) :: bulkdos(NEDOS,nkpt,nline)
real*8, intent(in) :: surfdos_only(NEDOS,nkpt,nline)
real*8 :: e, x
integer i, k, l

open(unit=11,file=fn//".dat",status="replace")
do l = 1, nline
do k = 1, nkpt
x = lmodes(l)+(k-1)*lmode(l)/(nkpt-1)
do i = 1, NEDOS
e = emin+(i-1)*(emax-emin)/(NEDOS-1)
write(11,"(5f12.6)") x, e, surfdos(i,k,l), bulkdos(i,k,l), &
&    surfdos_only(i,k,l)
enddo
write(11,*)
enddo
enddo
close(11)
end subroutine


!
!      %-------------------------------%
!               write surfdosE
!      %-------------------------------%
!
subroutine write_surfdose(fn,n,KplaneC,qmesh,&
&    surfdose,bulkdose,surfdose_only)
character(*), intent(in) :: fn
integer, intent(in) :: n
real*8, intent(in) :: KplaneC(2,3)
integer, intent(in) :: qmesh(2)
real*8, intent(in) :: surfdose(qmesh(1),qmesh(2))
real*8, intent(in) :: bulkdose(qmesh(1),qmesh(2))
real*8, intent(in) :: surfdose_only(qmesh(1),qmesh(2))
real*8 :: q(2)
integer i, j

write(*,"(a)") " Write surfdose to "//fn//".dat"
open(unit=11,file=fn//".dat",status="replace")
do j = 1, qmesh(2)
do i = 1, qmesh(1)
q = KplaneC(:,1) &
&       + (i-1)/dble(qmesh(1)-1) * KplaneC(:,2) &
&       + (j-1)/dble(qmesh(2)-1) * KplaneC(:,3)
write(11,"(5f12.6)") q, surfdose(i,j), bulkdose(i,j), surfdose_only(i,j)
enddo
write(11,*)
enddo
close(11)
end subroutine

!
!     %-----------------------------%
!       get_dos_from_Green
!     %-----------------------------%
!
subroutine get_surfdos_from_Green(n,ntrace,surfGreen,bulkGreen,dr,db)
! -Im Tr G / pi over the first ntrace orbitals (the outermost unit layer)
integer, intent(in) :: n, ntrace
complex*16, intent(in) :: surfGreen(n,n), bulkGreen(n,n)
real*8, intent(out) :: dr, db
integer i
dr = 0.0
db = 0.0
do i = 1, ntrace
dr = dr - imag(surfGreen(i,i)) / pi
db = db - imag(bulkGreen(i,i)) / pi
enddo
end subroutine


!
!     %--------------------------%
!             plot dos
!     %--------------------------%
!
subroutine plot_dos(fn,bfn,Freq_unit)
character(*), intent(in) :: fn, bfn
integer, intent(in) :: Freq_unit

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
write(25,"(a)")
write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)')

if (Freq_unit == 1) then
write(25,'(a)') "set xlabel 'Frequency (THz)'"
else
write(25,'(a)') "set xlabel 'Frequency (cm^{-1})'"
end if

write(25,'(a)') "set ylabel 'Phonon DOS'"
write(25,'(a)') "#set xrange [# : #]"
write(25,'(a)') "#set yrange [# : #]"
write(25,'(a)') "#set xtics 2"
write(25,'(a)') '#set ytics 2'
write(25,'(a)')
write(25,'(a)') 'plot "'//bfn//'.dat" w l ls 3'
write(25,'(a)')
write(25,'(a)')
close(25)
end subroutine


!
!     %--------------------------%
!             plot_banddos
!     %--------------------------%
!
subroutine plot_banddos(fn,fb,fd,nband,nkpt,nline,lmodes,kname,bands,Freq_unit,mdos)
character(*), intent(in) :: fn, fb, fd
integer, intent(in) :: nband, nkpt, nline, Freq_unit
character(*), intent(in) :: kname(2,nline)
real*8, intent(in) :: lmodes(nline+1)
real*8, intent(in) :: bands(nband,nkpt,nline)
character(len=12) :: new_kname(2,nline)

real*8 :: emin, emax, mdos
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
& "#set output 'banddos.eps'"
write(25,'(a)') &
& "#print 'The output is banddos.eps'"
write(25,'(a)')
write(25,'(a)') "#set terminal epslatex standalone color"
write(25,'(a)') "#set output 'banddos.tex'"
write(25,'(a)') "#print 'The output is banddos.tex'"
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
write(25,'(a)')
write(25,'(a)') 'set multiplot'
write(25,'(a)') '#############################################'
write(25,'(a)') '#               the 1st plot                #'
write(25,'(a)') '#############################################'
write(25,'(a)') 'set origin 0, 0'
write(25,'(a)') 'set size 0.8, 1.0'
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

write(25,'(a)') 'plot  \'
if (nline >= 2 ) write(25,'(a)') '$vl w l ls 2 dt (10,7),\'
if (nkpt <= 21) then
write(25,'(a)') '"'//fb//'.dat" w lp ls 3 pt 6'
else
write(25,'(a)') '"'//fb//'.dat" w l ls 3'
end if
write(25,'(a)')
write(25,'(a)')

write(25,'(a)') '#############################################'
write(25,'(a)') '#               the 2nd plot                #'
write(25,'(a)') '#############################################'
write(25,'(a)') 'set origin 0.73, 0'
write(25,'(a)') 'set size 0.25, 1.0'
write(25,'(a)')

write(25,'(a)') 'unset ylabel'
write(25,'(a)') 'unset ytics'
write(25,'(a)')

write(25,'(a,f12.6)') 'MAXDOS = ', mdos*1.2
write(25,'(a)') 'set xrange [ 0.00 : MAXDOS ]'
write(25,'(a)') "#set yrange [] "
write(25,'(a)')

write(25,'(a)') 'set xtics  ( "DOS"  MAXDOS/2.0 )'
write(25,'(a)') "#set ytics 1"
write(25,'(a)')

write(25,'(a)') 'plot  \'
write(25,'(a)') '"'//fd//'.dat" u 2:1 w l ls 3'
write(25,'(a)')
write(25,'(a)')
write(25,'(a)') 'unset multiplot'
write(25,'(a)')
write(25,'(a)')
close(25)
end subroutine

!
!     %--------------------------%
!             plot surfdos
!     %--------------------------%
!
subroutine plot_surfdos(fn,bfn,nline,lmodes,kname,emin,emax,Freq_unit)
character(*), intent(in) :: fn, bfn
integer, intent(in) :: nline, Freq_unit
real*8, intent(in) :: lmodes(nline+1)
character(*), intent(in) :: kname(2,nline)
real*8, intent(in) :: emin, emax
character(len=12) :: new_kname(2,nline)
integer i, l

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
write(*,"(a)") " Write gnuplot script -> "//fn//".gnu"
open(unit=25, file=fn//".gnu", status='unknown')
write(25,'(a)')
write(25,'(a)') "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,'(a)')
write(25,'(a)') &
&     "#set terminal postscript eps enhanced color font 'Times-Roman,20'"
write(25,'(a)') &
&     "#set output '"//bfn//".eps'"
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

if (nline >= 2) then
write(25,'(a)') "$vl << EOF"
do l = 2,nline
write(25,'(3f12.6)') lmodes(l), emin, 0.0
write(25,'(3f12.6)') lmodes(l), emax, 0.0
write(25,'(a)')
write(25,'(3f12.6)') lmodes(l), emin, 0.0
write(25,'(3f12.6)') lmodes(l), emax, 0.0
if (l < nline) write(25,'(a)')
enddo
write(25,'(a)') "EOF"
end if
write(25,"(a)")

write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "set size square"
write(25,'(a)')
write(25,'(a)') "#set xlabel 'K points'"

if (Freq_unit == 1) then
write(25,'(a)') "set ylabel 'Frequency (THz)'"
else
write(25,'(a)') "set ylabel 'Frequency (cm^{-1})'"
end if
write(25,'(a)')

!~{/Symbol G}{.6\~}
write(25,'(a,f12.6,a,f12.6,a)') &
&   'set xrange [',  0.0, ' :', lmodes(nline+1), ']'
write(25,"(a,f12.6,a,f12.6,a)") &
&   'set yrange [',  emin, ' :', emax, ']'
write(25,'(a)')

write(unit=25,fmt='(a)') 'set xtics (\'
write(25,'(3a,f12.6,a)') &
&  "'~", trim(new_kname(1,1)), "{.6\~}'", lmodes(1), ",\"
do l = 2, nline
if (new_kname(2,l-1) == new_kname(1,l)) then
write(25,'(3a,f12.6,a)') "'~", trim(new_kname(2,l-1)), "{.6\~}'", &
&    lmodes(l), ',\'
else
write(25,'(5a,f12.6,a)') "'~", trim(new_kname(2,l-1)), ",", &
&    trim(new_kname(1,l)), "{.6\~}'", lmodes(l), ',\'
end if
enddo
write(25,'(3a,f12.6,a)') "'~", trim(new_kname(2,nline)), "{.6\~}'", &
&    lmodes(nline+1), ")"
write(25,'(a)') '#set ytics 2'
write(25,'(a)')
write(25,'(a)') "set pm3d map"
write(25,"(a)") "#set pm3d depth lignting"
write(25,'(a)') "set ticslevel 0"
write(25,'(a)') "#set cbrange [ 0 : 1 ]"
write(25,'(a)') "#set palette defined (0 'white', 1 'black')"
write(25,'(a)') "#set palette defined (-1 'blue', 0 'white', 1 'red')"
write(25,'(a)') "#set palette defined (-1  '#a0b6cd', 0 'white', 1 '#a08020')"
write(25,'(a)') "#set palette defined (-1 'black',  0 'red', 1 'yellow')"

call write_gnuplot_palette
write(25,'(a)') "#load 'viridis.pal'"
write(25,'(a)') "#load 'plasma.pal'"
write(25,'(a)') "load 'magma.pal'"
write(25,'(a)') "#load 'inferno.pal'"
write(25,'(a)') "#load 'parula.pal'"
write(25,'(a)')
write(25,'(a)') "set pm3d interpolate 0, 0"
write(25,'(a)')
if (nline >= 2) then
write(25,'(a)') 'splot "'//bfn//'.dat" u 1:2:3 with pm3d,\'
write(25,'(a)') '$vl w l ls 2'
else
write(25,'(a)') 'splot "'//bfn//'.dat" u 1:2:3 with pm3d'
end if
write(25,'(a)')
write(25,'(a)')
close(25)
end subroutine




!
!     %--------------------------%
!             plot surfdose
!     %--------------------------%
!       n = 2
subroutine plot_surfdose(fn,bfn,afreq,n,KplaneC,nbz,bzpt,cmin,cmax,Freq_unit)
character(*), intent(in) :: fn, bfn
integer, intent(in) :: nbz, n
real*8, intent(in) :: aFreq, bzpt(2,nbz), KplaneC(n,3)
real*8, intent(in) :: cmin, cmax
integer, intent(in) :: Freq_unit
integer i
external write_gnuplot_palette
logical alive

! Write a gnuplot script example
write(*,"(a)") " Write gnuplot script -> "//fn//".gnu"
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
write(25,'(a)') "$BZ << EOF"
do i = 1, nbz
write(25,'(3f12.6)') bzpt(:,i), 0.0
enddo
write(25,'(3f12.6)') bzpt(:,1), 0.0
write(25,'(a)') "EOF"
write(25,'(a)')
write(25,'(a)') "set border linewidth 1"
write(25,'(a)') "unset key"
write(25,'(a)') "set size ratio -1"
write(25,'(a)')
write(25,'(a)') "set pm3d map"
write(25,'(a)') "set ticslevel 0"
write(25,'(a,f12.6,a,f12.6,a)') "set cbrange [", cmin, ":", cmax, "]"
write(25,'(a)')
write(25,'(a)') "#set palette defined (0 'white', 1 'black')"
write(25,'(a)') "#set palette defined (-1 'blue', 0 'white', 1 'red')"
write(25,'(a)') "#set palette defined (-1 'black',  0 'red', 1 'yellow')"

call write_gnuplot_palette
write(25,'(a)') "#load 'viridis.pal'"
write(25,'(a)') "#load 'plasma.pal'"
write(25,'(a)') "load 'magma.pal'"
write(25,'(a)') "#load 'inferno.pal'"
write(25,'(a)') "#load 'parula.pal'"

write(25,'(a)') "set pm3d interpolate 0, 0"
write(25,'(a)')

write(unit=25,fmt='(a)',advance="no") "set title 'LDOS at "
if (abs(afreq-nint(afreq)) < 1e-4) then
write(unit=25,fmt='(i4)',advance="no") nint(afreq)
else
write(unit=25,fmt='(f6.3)',advance="no") afreq
end if
if (Freq_unit == 1) then
write(25,'(a)') " THz'"
else
write(25,'(a)') " cm^{-1}'"
end if

write(25,'(a)')
write(25,'(a)') "set xlabel 'k_x'"
write(25,'(a)') "set ylabel 'k_y'"
write(25,'(a,f12.6,a,f12.6,a)') &
&  "set xrange [", KplaneC(1,1), ":", KplaneC(1,1)+KplaneC(1,2), "]"
write(25,'(a,f12.6,a,f12.6,a)') &
&  "set yrange [", KplaneC(2,1), ":", KplaneC(2,1)+KplaneC(2,3), "]"
write(25,'(a,f12.6,a)') "#set xtics ( '-{/Symbol p}'", KplaneC(1,1), ",\"
write(25,'(a,f12.6,a)') "#'0' 0.0 ,\"
write(25,'(a,f12.6,a)') "#'{/Symbol p}'", KplaneC(1,1)+KplaneC(1,2), ")"
write(25,'(a,f12.6,a)') "#set ytics ( '-{/Symbol p}'", KplaneC(2,1), ",\"
write(25,'(a,f12.6,a)') "#'0' 0.0 ,\"
write(25,'(a,f12.6,a)') "#'{/Symbol p}'", KplaneC(2,1)+KplaneC(2,3), ")"
write(25,'(a)')
write(25,'(a)') 'splot "'//bfn//'.dat" u 1:2:3 with pm3d ,\'
inquire(file="wp.dat",exist=alive)
if (alive) write(25,'(a)') '"wp.dat" w p ls 1 pt 7 ps 1 ,\'
write(25,'(a)') '$BZ u 1:2:3 w l ls 1'
write(25,'(a)')
write(25,'(a)')
close(25)
end subroutine

end module

