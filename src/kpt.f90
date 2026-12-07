!######################################################################
! Module : kpt
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content: k point
!######################################################################
module kpt
use const, only : reciprocal_scale
use utilities, only: is_file_exist
use vector, only: dot, norm
implicit none



! K points part
integer :: nkpt, nline
character(len=12), allocatable :: kname(:,:)
real*8, allocatable :: kpath(:,:,:)
real*8, allocatable :: lmode(:), lmodes(:)

! K mesh
integer :: kmesh(3), qmesh(2)

! K points define a K plane  for K smaple
! D C means direct and Cart recpectrively
real*8, allocatable :: KplaneD(:,:), KplaneC(:,:)

real*8 :: deltaXYZ(4,3)

real*8 :: q(3), qcart(3), qdirt(3), qweyl(3), qcart1(3), qcart2(3)
real*8 ::  QQ(2)  ! a 2D

real*8 :: radius, theta, varphi


contains


!
!     %-------------------%
!            dirt2cart
!     %-------------------%
!      n the dimension
!      a b the lattices
!      Kd Kc k points in direct and cart
subroutine dirt2cart(n,a,b,Kd,Kc)
integer, intent(in) :: n
real*8, intent(in) :: a(n,n), b(n,n)
real*8, intent(in) :: Kd(n)
real*8, intent(out) :: Kc(n)
integer i
Kc = 0.0
do i = 1, n
Kc = Kc + Kd(i)*b(:,i)
enddo
end subroutine


!
!     %-------------------%
!            cart2dirt
!     %-------------------%
!
subroutine cart2dirt(n,a,b,Kc,Kd)
integer, intent(in) :: n
real*8, intent(in) :: a(n,n), b(n,n)
real*8, intent(in) :: Kc(n)
real*8, intent(out) :: Kd(n)
real*8 :: a_t(n,n), v(n), coef
integer i

coef = dot(a(:,1),b(:,1))
a_t = transpose(a)
v = 0.0
do i = 1, n
v = v + Kc(i)*a_t(:,i)
enddo
Kd = v / coef
end subroutine


!
!     %--------------------------%
!            read KPATH
!     %--------------------------%
!
subroutine read_kpath(fn,n,nkpt,nline,kname,kpath)
character(*), intent(in) :: fn
integer, intent(in) :: n ! 2 or 3
integer, intent(out) :: nkpt, nline
character(*), allocatable :: kname(:,:)
real*8, allocatable :: kpath(:,:,:)
character :: ch
real*8 :: k(n)
integer :: l, counter, info

call is_file_exist(fn)

open(unit=10,file=fn,status="old")
read(10,*) ! comment line
read(10,*) nkpt

counter = 0
do while(.true.)
read(unit=10,fmt=*,iostat=info) ch, k
if (info /= 0) exit
counter = counter + 1
enddo
nline = counter / 2

rewind(10)
do l = 1, 2
read(10,*)
enddo

allocate(kname(2,nline))
allocate(kpath(n,nline,2))
do l = 1, nline
read(10,*) kname(1,l), kpath(1:n,l,1)
read(10,*) kname(2,l), kpath(1:n,l,2)
enddo
close(10)
end subroutine


!
!     %--------------------------%
!            write KPATH
!     %--------------------------%
!
subroutine write_kpath(fn,n,nkpt,nline,kname,kpath)
character(*), intent(in) :: fn
integer, intent(in) :: n, nkpt, nline
character(*), intent(in) :: kname(2,nline)
real*8, intent(in) :: kpath(n,nline,2)
integer i, l

write(*,"(a)") " Write k path to "//fn
open(unit=11,file=fn,status="replace")
write(11,"(a)") "NEW_KPATH2D"
write(11,"(i4)") nkpt
write(11,*)

do l = 1, nline
write(unit=11,fmt="(a)",advance="no") trim(kname(1,l))
do i = 1, n
write(unit=11,fmt="(f12.6)",advance="no") kpath(i,l,1)
enddo
write(unit=11,fmt="(a)",advance="yes")

write(unit=11,fmt="(a)",advance="no") trim(kname(2,l))
do i = 1, n
write(unit=11,fmt="(f12.6)",advance="no") kpath(i,l,2)
enddo
write(unit=11,fmt="(a)",advance="yes")

write(11,*)
enddo
close(11)
end subroutine


!
!     %----------------------%
!           get_lmodes
!     %----------------------%
!
subroutine get_lmodes(n,b,nline,kpath,lmode,lmodes)
integer, intent(in) :: n, nline
real*8, intent(in) :: b(n,n)
real*8, intent(in) :: kpath(n,nline,2)
real*8, allocatable, intent(out) :: lmode(:), lmodes(:)
real*8 :: v(n), w(n)
integer i, l

allocate(lmode(nline), lmodes(nline+1))
do l = 1, nline
v(:) = kpath(:,l,2) - kpath(:,l,1)

w = 0.0
do i = 1, n
w = w + v(i)*b(:,i)
enddo
lmode(l) = norm(w)
enddo

lmodes(1) = 0.0
do l = 1, nline
lmodes(l+1) = lmodes(l) + lmode(l)
enddo
end subroutine


!
!     %----------------------%
!           write_lmodes
!     %----------------------%
!
subroutine write_lmodes(fn,nline,lmode,lmodes)
character(*), intent(in) :: fn
integer, intent(in) :: nline
real*8, intent(in) :: lmode(nline), lmodes(nline+1)
integer l
open(unit=11,file=fn,status="replace")
write(11,"(a)") "lmode ->"
do l = 1, nline
write(11,"(20f12.6)") lmode(l)
enddo
write(11,*)
write(11,"(a)") "lmodes ->"
do l = 1, nline + 1
write(11,"(21f12.6)") lmodes(l)
enddo
close(11)
end subroutine




!
!
!      %-----------------------------------%
!                get Kplane for surfdose
!      %-----------------------------------%
!       n = 2
subroutine get_Kplane(surfa,surfb,nbz,bzpt,n,KplaneC,KplaneD)
real*8, intent(in) :: surfa(2,2), surfb(2,2)
integer, intent(in) :: nbz, n
real*8, intent(in) :: bzpt(2,nbz)
!real*8, intent(out) :: KplaneD(n,3), KplaneC(n,3)
real*8, allocatable :: KplaneC(:,:), KplaneD(:,:)
real*8 :: Xmin, Xmax, Ymin, Ymax, bz_scale
integer i

if ( abs(surfb(1,1)*surfb(1,2)+surfb(2,1)*surfb(2,2))<1e-6) then
bz_scale = 1.0
else
bz_scale = 1.5
end if

Xmin = minval(bzpt(1,:))*bz_scale
Xmax = maxval(bzpt(1,:))*bz_scale
Ymin = minval(bzpt(2,:))*bz_scale
Ymax = maxval(bzpt(2,:))*bz_scale

allocate(KplaneC(n,3), KplaneD(n,3))

KplaneC(:,1) = (/Xmin, Ymin/)
!KplaneC(:,1) = (/0.d0, Ymin/)

KplaneC(:,2) = (/Xmax-Xmin, 0.d0/)
KplaneC(:,3) = (/0.d0, Ymax-Ymin/)

do i = 1, 3
call cart2dirt(2,surfa,surfb,KplaneC(:,i),KplaneD(:,i))
enddo
end subroutine




!
! q3 q2 are in dirt
!
subroutine bulk2surf(a,b,q3,xyz_,surfa,surfb,q2)
real*8, intent(in) :: a(3,3), b(3,3), q3(3)
real*8, intent(in) :: xyz_(3,3), surfa(2,2), surfb(2,2)
real*8, intent(out) :: q2(2)
real*8 v(3), w(2)
v = q3(1)*b(:,1)+q3(2)*b(:,2)+q3(3)*b(:,3)
w(1) = dot(v, xyz_(:,1))
w(2) = dot(v, xyz_(:,2))
call cart2dirt(2,surfa,surfb,w,q2)
end subroutine



!
!
!      %-----------------------------------%
!                get Kplane for surfdose
!      %-----------------------------------%
!       n = 2
subroutine get_Kplane_i(Qi,surfa,surfb,nbz,bzpt,n,KplaneC,KplaneD)
real*8, intent(in) :: Qi(2), surfa(2,2), surfb(2,2)
integer, intent(in) :: nbz, n
real*8, intent(in) :: bzpt(2,nbz)
!real*8, intent(out) :: KplaneD(n,3), KplaneC(n,3)
real*8, allocatable :: KplaneC(:,:), KplaneD(:,:)
real*8 :: Xmin, Xmax, Ymin, Ymax, bz_scale
real*8 :: v(2)
integer i

write(unit=6,fmt="(a)",advance="no") " Please input a Brillouin zone scale -> "
read(*,*) bz_scale

Xmin = minval(bzpt(1,:))*bz_scale
Xmax = maxval(bzpt(1,:))*bz_scale
Ymin = minval(bzpt(2,:))*bz_scale
Ymax = maxval(bzpt(2,:))*bz_scale

allocate(KplaneC(n,3), KplaneD(n,3))

KplaneC(:,1) = (/Xmin, Ymin/)
KplaneC(:,2) = (/Xmax-Xmin, 0.d0/)
KplaneC(:,3) = (/0.d0, Ymax-Ymin/)

do i = 1, 3
call cart2dirt(2,surfa,surfb,KplaneC(:,i),KplaneD(:,i))
enddo
KplaneD(:,1) = KplaneD(:,1) + Qi(:)
call dirt2cart(2,surfa,surfb,Qi,v)
KplaneC(:,1) = KplaneC(:,1) + v(:)
end subroutine


!
!     %-------------------%
!         read Kplane
!     %-------------------%
!      n the dimension
subroutine read_Kplane(fn,a,b,n,KplaneD,KplaneC)
character(*), intent(in) :: fn
integer, intent(in) :: n
real*8, intent(in) :: a(n,n), b(n,n)
real*8, allocatable :: KplaneD(:,:), KplaneC(:,:)
integer i, j

call is_file_exist(fn)
allocate(KplaneD(n,3), KplaneC(n,3))
open(unit=11,file=fn,status="old")
do i = 1, n
read(11,*) (KplaneD(j,i), j = 1,3)
enddo
close(11)

do i = 1, 3
call dirt2cart(n,a,b,KplaneD(:,i),KplaneC(:,i))
enddo
end subroutine


!
!     %-------------------%
!          read qmesh
!     %-------------------%
!
subroutine read_qmesh(qmesh)
integer, intent(out) :: qmesh(2)
write(unit=6,fmt="(a)",advance="no") &
& " Please input qmesh (dim = 2) -> "
read(*,*) qmesh(1), qmesh(2)
end subroutine

!
!     %-------------------%
!          read kmesh
!     %-------------------%
!
subroutine read_kmesh(kmesh)
integer, intent(out) :: kmesh(2)
write(unit=6,fmt="(a)",advance="no") &
& " Please input kmesh (dim = 3) -> "
read(*,*) kmesh
end subroutine


!
!    %-----------------------------%
!       read kpoints from xpt.dat
!    %-----------------------------%
!
subroutine read_Weyl(fn,q,iband)
character(*), intent(in) :: fn
real*8, intent(out) :: q(3)
integer, optional, intent(out) :: iband
integer :: i, which, Nq, info
character :: ch*4
logical :: alive
real*8 x, y

inquire(file=fn,exist=alive)
if (.not. alive ) then
!q(1) = 1.d0/3.d0
!q(2) = 1.d0/3.d0
!write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
!read(*,*) q(3)

write(unit=6,fmt="(a)",advance="no") " Please input a K (dim = 3) -> "
read(*,*) q

if (present(iband)) then
write(unit=6,fmt="(a)",advance="no") " Please input iband -> "
read(*,*) iband
end if

else

! read from xpt.dat
open(unit=10,file=fn,status="old")
Nq = 0
do while(.true.)
read(unit=10,fmt=*,iostat=info) x, y
if (info/=0) exit
Nq = Nq+1
enddo

rewind(10)
write(ch,"(i4)") Nq

write(unit=6,fmt="(a,a,a)",advance="no") &
& " Please chose a Weyl point [1, ", trim(adjustl(ch)),"] -> "
read(*,*) which
which = mod(which,Nq)+which/Nq*Nq
do i = 1, which-1
read(10,*) x, y
enddo
if (present(iband)) read(10,*) x, y, q, iband
if (.not.present(iband)) read(10,*) x, y, q
close(10)
end if

if (present(iband)) write(*,"(a,3f10.6,i6)") " q -> ", q, iband
if (.not.present(iband)) write(*,"(a,3f10.6)") " q -> ", q
end subroutine


!
!    %-----------------------------%
!       read kpoints from qpt.dat
!    %-----------------------------%
!
subroutine read_qpt(fn,q,iband)
character(*), intent(in) :: fn
real*8, intent(out) :: q(3)
integer, optional, intent(out) :: iband
integer :: i, which, Nq, info
character :: ch*4
logical :: alive

inquire(file=fn,exist=alive)
if (.not. alive ) then
q(1) = 1.d0/3.d0
q(2) = 1.d0/3.d0
write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
read(*,*) q(3)

if (present(iband)) then
write(unit=6,fmt="(a)",advance="no") " Please input iband -> "
read(*,*) iband
end if

else

! read from xpt.dat
open(unit=10,file=fn,status="old")
Nq = 0
do while(.true.)
read(unit=10,fmt=*,iostat=info) q
if (info/=0) exit
Nq = Nq+1
enddo

rewind(10)
write(ch,"(i4)") Nq-1

write(unit=6,fmt="(a,a,a)",advance="no") &
& " Please chose a Qi point [0, ", trim(adjustl(ch)),"] -> "
read(*,*) which
which = mod(which,Nq)
do i = 1, which
read(10,*) q
enddo
if (present(iband)) read(10,*) q, iband
if (.not.present(iband)) read(10,*) q
close(10)
end if

if (present(iband)) write(*,"(a,3f10.6,i6)") " q -> ", q, iband
if (.not.present(iband)) write(*,"(a,3f10.6)") " q -> ", q
end subroutine


!
!    %-----------------------------%
!       read frequency from xpt.dat
!    %-----------------------------%
!
subroutine read_frequency(fn,Freq_unit,freq)
character(*), intent(in) :: fn
integer, intent(in) :: Freq_unit
real*8, intent(out) :: freq
integer :: i, which, Nq, info
real*8 :: x
character :: ch*4
logical :: alive

inquire(file=fn,exist=alive)
if (.not. alive ) then

if (Freq_unit == 1) then
write(unit=6,fmt="(a)",advance="no") &
&    " Please input a frequence (THz) -> "
else
write(unit=6,fmt="(a)",advance="no") &
&    " Please input a frequence (cm^-1) -> "
end if
read(*,*) freq

else

! read from xpt.dat
open(unit=10,file=fn,status="old")
Nq = 0
do while(.true.)
read(unit=10,fmt=*,iostat=info) x
if (info/=0) exit
Nq = Nq+1
enddo

rewind(10)
write(ch,"(i4)") Nq


write(unit=6,fmt="(a,a,a)",advance="no") &
& " Please chose a Weyl point [1, ", trim(adjustl(ch)),"] -> "
read(*,*) which
which = mod(which,Nq)+which/Nq*Nq
do i = 1, which - 1
read(10,*) x
enddo
read(10,*) x, freq
close(10)
end if
end subroutine


subroutine read_weyl_frequency(fn,q,afreq)
character(*), intent(in) :: fn
real*8, intent(out) :: q(3), afreq
integer :: i, which, Nq, info
character :: ch*4
logical :: alive
real*8 x, y

! read from xpt.dat
open(unit=10,file=fn,status="old")
Nq = 0
do while(.true.)
read(unit=10,fmt=*,iostat=info) x, y
if (info/=0) exit
Nq = Nq+1
enddo

rewind(10)
write(ch,"(i4)") Nq

write(unit=6,fmt="(a,a,a)",advance="no") &
& " Please chose a Weyl point [1, ", trim(adjustl(ch)),"] -> "
read(*,*) which
which = mod(which,Nq)+which/Nq*Nq
do i = 1, which-1
read(10,*) x, y
enddo
read(10,*) x, afreq, q
close(10)

write(*,"(a,3f10.6)") " q -> ", q
write(*,"(a,f8.2)") " Freq -> ", afreq

end subroutine


end module



