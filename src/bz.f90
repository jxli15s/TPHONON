!######################################################################
! Module : bz
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content: Brillouin Zone
!######################################################################
module bz
use const, only : pi
use vector, only : norm
use poscar, only: reciprocal_2d
use algebra, only : sort
implicit none

contains
!
!     %----------------------------%
!         get 2d brullouun zone
!     %----------------------------%
!       Works for simple lattices
!       a general version is needed
subroutine BrillouinZone(a,b,nbz,bzpt)
real*8, intent(in) :: a(2,2)
real*8, intent(out) :: b(2,2)
integer, intent(out) :: nbz
real*8, allocatable, intent(out) :: bzpt(:,:) ! (2,nbz)

real*8 :: bmid(2,8), Angle(8)

real*8 :: Xpt(2,8,8), Xangle(8,8)

real*8 :: d(6)

real*8, allocatable :: NXP(:,:), MXP(:,:), Ang(:)

integer, allocatable :: idx(:)

real*8, parameter :: zero(2) = (/0.0, 0.0/)

real*8 :: r, d1, d2, p(2)

logical :: outside, alive

integer :: i, j, k, counter, n, info

call reciprocal_2d(a,b)

! All 8 mid points
bmid(:,1) = b(:,1)/2.0
bmid(:,2) = b(:,2)/2.0
bmid(:,3) = (b(:,1) - b(:,2))/2.0
bmid(:,4) = (b(:,1) + b(:,2))/2.0
bmid(:,5) = - bmid(:,1)
bmid(:,6) = - bmid(:,2)
bmid(:,7) = - bmid(:,3)
bmid(:,8) = - bmid(:,4)

! Write mid points
!open(unit=11,file="M.dat",status="unknown")
!do i = 1, 8
!write(11,"(2f12.6)") bmid(:,i)
!enddo
!close(11)

! The angle
do i = 1, 8
r = atan(bmid(2,i)/(bmid(1,i)+1e-12))
if ( r > 0 ) then
Angle(i) = r - pi/2.0  ! angle of Bragg plane in the range of [-pi/2,pi/2]
else
Angle(i) = r + pi/2.0
end if
enddo

!open(unit=11,file="X.dat",status="unknown")
do i = 1, 8
do j = 1, 8
if (abs(Angle(i)-Angle(j)) > 1e-6) then
call get_crossing_point(bmid(:,i),Angle(i),bmid(:,j),Angle(j),Xpt(:,i,j))
Xangle(i,j) = atan(Xpt(2,i,j)/(Xpt(1,i,j)+1e-12))
!write(11,"(2f12.6)") Xpt(:,i,j)
end if
enddo
enddo
!close(11)


!r = 0.5
!open(unit=11,file="Bragg.dat",status="unknown")
!do i = 1, 8
!write(11,*) bmid(1,i)-r*cos(Angle(i)),  bmid(2,i)-r*sin(Angle(i))
!write(11,*) bmid(1,i)+r*cos(Angle(i)),  bmid(2,i)+r*sin(Angle(i))
!write(11,*)
!enddo
!close(11)

counter = 0
do i = 1, 8
do j = 1, 8
if (abs(Angle(i)-Angle(j)) > 1e-6) then ! two bragg planes have crossing point

outside = .true.
do k = 1, 8
if (abs(Angle(k)-Xangle(i,j)) > 1e-6) then

call get_crossing_point(bmid(:,k),Angle(k),Xpt(:,i,j),Xangle(i,j),p)
alive = between_line(zero,Xpt(:,i,j),p)
if (alive) then
outside = .false.
exit
end if

end if
enddo

if (outside) then
counter = counter + 1
end if

end if
enddo
enddo

n = counter
allocate(NXP(2,n))
counter = 0
do i = 1, 8
do j = 1, 8
if (abs(Angle(i)-Angle(j)) > 1e-6) then ! two bragg planes have crossing point

outside = .true.
Bragg: do k = 1, 8
if (abs(Angle(k)-Xangle(i,j)) > 1e-6) then

call get_crossing_point(bmid(:,k),Angle(k),Xpt(:,i,j),Xangle(i,j),p)
alive = between_line(zero,Xpt(:,i,j),p)
if (alive) then
outside = .false.
exit Bragg
end if

end if
enddo Bragg

if (outside) then
counter = counter + 1
NXP(:,counter) = Xpt(:,i,j)
end if

end if
enddo
enddo

allocate(MXP(2,n))
MXP(:,1) = NXP(:,1)

counter = 1
do i = 2, n
if (.not. find_point(counter,MXP,NXP(:,i))) then
counter = counter + 1
MXP(:,counter) = NXP(:,i)
end if
enddo

nbz = counter
allocate(Ang(nbz))
do i =1, nbz
call get_Angle(MXP(:,i),Ang(i),info)
enddo

allocate(idx(nbz))
call sort(nbz,Ang,idx)

allocate(bzpt(2,nbz))
do i = 1, nbz
bzpt(:,i) = MXP(:,idx(i))
enddo
deallocate(NXP,MXP,Ang,idx)
end subroutine


!
!     %------------------%
!         cross point
!     %------------------%
!  p(1:2) p(1:2) two points
!  a1 a2 two angles
subroutine get_crossing_point(p1,a1,p2,a2,X)
real*8, intent(in) :: p1(2), a1, p2(2), a2
real*8, intent(out) :: X(2)
real*8 :: t1, t2
t1 = tan(a1)
t2 = tan(a2)
X(1) = (p2(2)-p1(2)+t1*p1(1)-t2*p2(1))/(t1-t2)
X(2) = (t2*p1(2)-t1*p2(2)+t1*t2*(p2(1)-p1(1)))/(t2-t1)
end subroutine

!
!     %------------------%
!          find_point
!     %------------------%
!      a array contains n points, find if b is belong to set a
logical function find_point(n,a,b) result(ans)
integer, intent(in) :: n
real*8, intent(in) :: a(2,n), b(2)
integer i
ans = .false.
do i = 1, n
if (norm(a(:,i)-b) < 1e-6) then
ans = .true.
return
end if
enddo
end function

!
!     %------------------%
!           on_line
!     %------------------%
!   p1 and p2 form a line
!   if p between p1 & p2  return true
!   if p outside p1 & p2(include p1 & p2) return false
logical function between_line(p1,p2,p) result(ans)
real*8, intent(in) :: p1(2), p2(2), p(2)
real*8 :: d1, d2, d12
d1 = norm(p1-p)
d2 = norm(p2-p)
d12 = norm(p1-p2)

ans = .false.
if (abs(d12-d1) < 1e-6 .or. abs(d12-d2) < 1e-6) then
  ans =.false.
  return
end if

if ( abs(d12-d1-d2) < 1e-6 ) then
  ans = .true.
  return
end if
return
end function

!
!     %------------------%
!          get_Angle
!     %------------------%
!
subroutine get_Angle(r, Ang, info)
real*8, intent(in) :: r(2)
real*8, intent(out) :: Ang
integer, intent(out) :: info
real*8 :: x, y

info = 0
x = r(1)
y = r(2)
if ( abs(x) < 1e-10 .and. abs(y) < 1e-10) then
info = -1
return
end if

if ( x > 0.0 .and. y > 0.0 ) then
Ang = atan(y/(x+1e-12))
else if ( x < 0.0 .and. y > 0.0 ) then
Ang = atan(y/(x+1e-12)) + pi
else if ( x < 0.0 .and. y < 0.0 ) then
Ang = atan(y/(x+1e-12)) + pi
else if ( x > 0.0 .and. y < 0.0 ) then
Ang = atan(y/(x+1e-12)) + 2.0*pi
else if ( abs(x) < 1e-10 .and. y > 0.0 ) then
Ang = pi / 2.0
else if ( abs(x) < 1e-10 .and. y < 0.0 ) then
Ang = 3.0*pi/2.0
else if ( abs(y) < 1e-10 .and. x > 0.0 ) then
Ang = 0.0
else if ( abs(y) < 1e-10 .and. x < 0.0 ) then
Ang = pi
end if
end subroutine


subroutine plotbz(a)
real*8, intent(in) :: a(2,2)
real*8 :: b(2,2)
integer :: nbz
real*8, allocatable :: bzpt(:,:)
integer i

call BrillouinZone(a,b,nbz,bzpt)

write(*,"(a)") " Write gnuplot script to plotbz.gnu"
open(unit=25,file="plotbz.gnu",status="unknown")
write(25,"(a)")
write(25,"(a)") "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,"(a)")
write(25,"(a)") "#set terminal postscript eps enhanced color font 'Times-Roman,20'"
write(25,"(a)") "#set output 'bz.eps'"
write(25,"(a)") "#print 'The output is bz.eps'"
write(25,"(a)")
write(25,"(a)") "#set terminal epslatex standalone color"
write(25,"(a)") "#set output 'bz.tex'"
write(25,"(a)") "#print 'The output is bz.tex'"
write(25,"(a)")
write(25,"(a)") "set style line 1   lc rgb '#ffffff' lt 1 lw 1 # white"
write(25,"(a)") "set style line 2   lc rgb '#000000' lt 1 lw 1 # black"
write(25,"(a)") "set style line 3   lc rgb '#dd181f' lt 1 lw 1 # red"
write(25,"(a)") "set style line 4   lc rgb '#0060ad' lt 1 lw 1 # blue"
write(25,"(a)") "set style line 5   lc rgb '#006400' lt 1 lw 1 # dark-green"
write(25,"(a)") "set style line 6   lc rgb '#b8860b' lt 1 lw 1 # dark-goldenrod"
write(25,"(a)")
write(25,"(a)") "set style arrow 1 head filled size screen 0.02,15,45 ls 3"
write(25,"(a)") "set style arrow 2 head filled size screen 0.02,15,45 ls 4"
write(25,"(a)")
write(25,"(a,f12.6,a,f12.6,a)") "set arrow from 0,0 to ", a(1,1), ",", a(2,1), " as 1"
write(25,"(a,f12.6,a,f12.6,a)") "set arrow from 0,0 to ", a(1,2), ",", a(2,2), " as 1"
write(25,"(a,f12.6,a,f12.6,a)") "set arrow from 0,0 to ", b(1,1), ",", b(2,1), " as 2"
write(25,"(a,f12.6,a,f12.6,a)") "set arrow from 0,0 to ", b(1,2), ",", b(2,2), " as 2"
write(25,"(a)")
write(25,"(a,f12.6,a,f12.6,a)") "set label 'a_1' at ", a(1,1), ",", a(2,1), "tc ls 3"
write(25,"(a,f12.6,a,f12.6,a)") "set label 'a_2' at ", a(1,2), ",", a(2,2), "tc ls 3"
write(25,"(a,f12.6,a,f12.6,a)") "set label 'b_1' at ", b(1,1), ",", b(2,1), "tc ls 4"
write(25,"(a,f12.6,a,f12.6,a)") "set label 'b_2' at ", b(1,2), ",", b(2,2), "tc ls 4"
write(25,"(a)")
write(25,"(a)") "unset border"
write(25,"(a)") "unset key"
write(25,"(a)") "set size ratio -1"
write(25,"(a)")
write(25,"(a)") "$UC << EOF"
write(25,"(2f12.6)") 0.0,0.0
write(25,"(2f12.6)") a(:,1)
write(25,"(2f12.6)")
write(25,"(2f12.6)") 0.0,0.0
write(25,"(2f12.6)") a(:,2)
write(25,"(a)") "EOF"
write(25,"(a)") "$RUC << EOF"
write(25,"(2f12.6)") 0.0,0.0
write(25,"(2f12.6)") b(:,1)
write(25,"(2f12.6)")
write(25,"(2f12.6)") 0.0,0.0
write(25,"(2f12.6)") b(:,2)
write(25,"(a)") "EOF"
write(25,"(a)") "$BZ << EOF"
do i = 1, nbz
write(25,"(2f12.6)") bzpt(:,i)
enddo
write(25,"(2f12.6)") bzpt(:,1)
write(25,"(a)") "EOF"
write(25,"(a)")
write(25,"(a)") "unset xtics"
write(25,"(a)") "unset ytics"
write(25,"(a)")
write(25,"(a)") "plot \"
write(25,"(a)") "$UC   w l ls 3 ,\"
write(25,"(a)") "$RUC  w l ls 4 ,\"
write(25,"(a)") "$BZ   w l ls 2 "
write(25,"(a)")
close(25)
end subroutine


subroutine plot_kpath(a,nline,kpath)
real*8, intent(in) :: a(2,2)
integer, intent(in) :: nline
real*8, intent(in) :: kpath(2,nline,2)
real*8 :: b(2,2), v1(2), v2(2)
integer :: nbz
real*8, allocatable :: bzpt(:,:)
integer i

call BrillouinZone(a,b,nbz,bzpt)

write(*,"(a)") " Write gnuplot script to plotpath.gnu"
open(unit=25,file="plotpath.gnu",status="unknown")
write(25,"(a)")
write(25,"(a)") "set terminal qt enhanced font 'Helvetica,20' persist"
write(25,"(a)")
write(25,"(a)") "#set terminal postscript eps enhanced color font 'Times-Roman,20'"
write(25,"(a)") "#set output 'bz.eps'"
write(25,"(a)") "#print 'The output is bz.eps'"
write(25,"(a)")
write(25,"(a)") "#set terminal epslatex standalone color"
write(25,"(a)") "#set output 'bz.tex'"
write(25,"(a)") "#print 'The output is bz.tex'"
write(25,"(a)")
write(25,"(a)") "set style line 1   lc rgb '#ffffff' lt 1 lw 1 # white"
write(25,"(a)") "set style line 2   lc rgb '#000000' lt 1 lw 1 # black"
write(25,"(a)") "set style line 3   lc rgb '#dd181f' lt 1 lw 1 # red"
write(25,"(a)") "set style line 4   lc rgb '#0060ad' lt 1 lw 1 # blue"
write(25,"(a)") "set style line 5   lc rgb '#006400' lt 1 lw 1 # dark-green"
write(25,"(a)") "set style line 6   lc rgb '#b8860b' lt 1 lw 1 # dark-goldenrod"
write(25,"(a)")
write(25,"(a)") "set style arrow 1 head filled size screen 0.02,15,45 ls 3"
write(25,"(a)") "set style arrow 2 head filled size screen 0.02,15,45 ls 4"
write(25,"(a)") "set style arrow 3 head filled size screen 0.02,15,45 ls 6"
write(25,"(a)")
write(25,"(a,f12.6,a,f12.6,a)") "set arrow from 0,0 to ", a(1,1), ",", a(2,1), " as 1"
write(25,"(a,f12.6,a,f12.6,a)") "set arrow from 0,0 to ", a(1,2), ",", a(2,2), " as 1"
write(25,"(a,f12.6,a,f12.6,a)") "set arrow from 0,0 to ", b(1,1), ",", b(2,1), " as 2"
write(25,"(a,f12.6,a,f12.6,a)") "set arrow from 0,0 to ", b(1,2), ",", b(2,2), " as 2"
write(25,"(a)")

do i = 1, nline
v1 = b(:,1)*kpath(1,i,1)+b(:,2)*kpath(2,i,1)
v2 = b(:,1)*kpath(1,i,2)+b(:,2)*kpath(2,i,2)
write(25,"(a,f12.6,a,f12.6,a,f12.6,a,f12.6,a)") &
& "set arrow from ", v1(1), ",", v1(2), " to ", v2(1), ",", v2(2), " as 3"
enddo
write(25,"(a)")

write(25,"(a,f12.6,a,f12.6,a)") "set label 'a_1' at ", a(1,1), ",", a(2,1), "tc ls 3"
write(25,"(a,f12.6,a,f12.6,a)") "set label 'a_2' at ", a(1,2), ",", a(2,2), "tc ls 3"
write(25,"(a,f12.6,a,f12.6,a)") "set label 'b_1' at ", b(1,1), ",", b(2,1), "tc ls 4"
write(25,"(a,f12.6,a,f12.6,a)") "set label 'b_2' at ", b(1,2), ",", b(2,2), "tc ls 4"
write(25,"(a)")
write(25,"(a)") "unset border"
write(25,"(a)") "unset key"
write(25,"(a)") "set size ratio -1"
write(25,"(a)")
write(25,"(a)") "$UC << EOF"
write(25,"(2f12.6)") 0.0,0.0
write(25,"(2f12.6)") a(:,1)
write(25,"(2f12.6)")
write(25,"(2f12.6)") 0.0,0.0
write(25,"(2f12.6)") a(:,2)
write(25,"(a)") "EOF"
write(25,"(a)") "$RUC << EOF"
write(25,"(2f12.6)") 0.0,0.0
write(25,"(2f12.6)") b(:,1)
write(25,"(2f12.6)")
write(25,"(2f12.6)") 0.0,0.0
write(25,"(2f12.6)") b(:,2)
write(25,"(a)") "EOF"
write(25,"(a)") "$BZ << EOF"
do i = 1, nbz
write(25,"(2f12.6)") bzpt(:,i)
enddo
write(25,"(2f12.6)") bzpt(:,1)
write(25,"(a)") "EOF"
write(25,"(a)") "$KPATH << EOF"
do i = 1, nline
write(25,"(2f12.6)") b(:,1)*kpath(1,i,1)+b(:,2)*kpath(2,i,1)
write(25,"(2f12.6)") b(:,1)*kpath(1,i,2)+b(:,2)*kpath(2,i,2)
write(25,"(2f12.6)")
enddo
write(25,"(a)") "EOF"

write(25,"(a)")
write(25,"(a)") "unset xtics"
write(25,"(a)") "unset ytics"
write(25,"(a)")
write(25,"(a)") "plot \"
write(25,"(a)") "$UC   w l ls 3 ,\"
write(25,"(a)") "$RUC  w l ls 4 ,\"
write(25,"(a)") "$BZ   w l ls 2 ,\"
write(25,"(a)") "$KPATH   w l ls 5"
write(25,"(a)")
close(25)
end subroutine

end module

