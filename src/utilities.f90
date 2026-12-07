!######################################################################
! Module : utilities
! Version: v3.2
! Author : Jiangxu Li & Qing Xie
! Date   : 2019-08-21
! Content: Some useful functions
!######################################################################
module utilities
use const, only : pi
implicit none

contains

!
!     %-------------------%
!          date_time
!     %-------------------%
!
subroutine date_time()
integer :: t(8)
call date_and_time(values = t)
!write(6,"(a)") "+--------------------------------------------+"
write(6, 1000) t(1), t(2), t(3), t(5), t(6), t(7), t(8)
!write(6,"(a)") "+--------------------------------------------+"
1000  format('Date and time : ', i4.4, '-', i2.2, '-', i2.2, 2x, &
&       i2.2, ":", i2.2, ":", i2.2, ":", i3.3)
write(*,*)
end subroutine
!
!     %-------------------%
!          sayHello
!     %-------------------%
!
subroutine sayHi
write(*,"(a)") "*****************************************************"
write(*,"(a)") "             Welcome to TPHONON v4.1.2"
write(*,"(a)") "               Jiangxu Li & Qing Xie Aug 22, 2019"
write(*,"(a)") " /Users/qingxie/Computer/Methods/Phonons/src/v3.2"
write(*,"(a)") "*****************************************************"
end subroutine
!
!     %--------------------%
!           write_time
!     %--------------------%
!
subroutine write_time( t )
real*8, intent(in) :: t
integer :: hour, minute, second

hour   = floor(t) / 3600
minute = floor(t - hour * 3600) / 60
second = floor(t - hour * 3600 - minute * 60)

write(6,"(a)")
if ( hour == 0 .and. minute == 0 ) then
write(6,"(a,i2,a)") &
& " Total time: ", second, " sec"
else if ( hour == 0 .and. minute /= 0 ) then
write(6,"(a,i2,a,i2,a)") &
& " Total time: ", minute, " min ", second, " sec"
else
write(6,"(a,i4,a,i2,a,i2,a)") &
& " Total time: ", hour, " h ", minute, " min ", second, " sec"
end if
end subroutine
!
!     %------------------%
!        check existence
!     %------------------%
!
subroutine is_file_exist(fn)
character(*), intent(in) :: fn
logical :: alive
inquire(file=fn,exist=alive)
if (.not.alive) then
write(*,"(a)") "Error: file "//trim(fn)//" doesn't exist"
stop
end if
end subroutine


!
!     %------------------------%
!        read a real
!     %------------------------%
!
subroutine read_a_real(s,r)
character(*), intent(in) :: s
real*8, intent(out) :: r
write(unit=6,fmt="(a)",advance="no") s
read(*,*) r
end subroutine

!
!     %------------------------%
!        read real array
!     %------------------------%
!
subroutine read_real_array(s,n,r)
character(*), intent(in) :: s
integer, intent(in) :: n
real*8, intent(out) :: r(n)
write(unit=6,fmt="(a)",advance="no") s
read(*,*) r
end subroutine


!
!     %---------------------------%
!        read an integer number
!     %---------------------------%
!
subroutine read_an_integer(s,a)
character(*), intent(in) :: s
integer, intent(out) :: a
write(unit=6,fmt="(a)",advance="no") s
read(*,*) a
end subroutine

!
!     %---------------------------%
!        read two integer numbers
!     %---------------------------%
!
subroutine read_two_integers(s,a,b)
character(*), intent(in) :: s
integer, intent(out) :: a,b
write(unit=6,fmt="(a)",advance="no") s
read(*,*) a,b
end subroutine


!
!     %---------------------------%
!        read integer array
!     %---------------------------%
!
subroutine read_integer_array(s,n,a)
character(*), intent(in) :: s
integer, intent(in) :: n
integer, intent(out) :: a(n)
write(unit=6,fmt="(a)",advance="no") s
read(*,*) a
end subroutine




!
!     %-------------------%
!          num of str
!     %-------------------%
!
integer function numofstr( str )
character(*), intent(in) :: str
character(len=256) :: s
integer :: i, l, n

s = adjustl(str)
n = len_trim(s)
l = 0
do i = 1, n
if (s(i:i) == " " .and. s(i+1:i+1) /= " ") l = l + 1
if (s(i:i) /= " " .and. s(i+1:i+1) == " ") l = l + 1
enddo
numofstr = l / 2 + 1
end function

!
!       %-------------------%
!          Gaussian delta
!       %-------------------%
!
real*8 function Gaussian_delta(t,eta)
real*8, intent(in) :: t, eta
Gaussian_delta = exp(-(t/eta)**2/2.0)/(sqrt(2.0*pi)*eta)
end function
!
!       %-------------------%
!          Lorentz delta
!       %-------------------%
!
real*8 function Lorentz_delta(t,eta)
real*8, intent(in) :: t, eta
Lorentz_delta = eta/(t*t+eta*eta)/pi
end function



!
!       %-------------------%
!          locate_label
!       %-------------------%
!
integer function locate_label(s,n,A) result (ans)
character(*), intent(in) :: s
integer, intent(in) :: n
character(*), intent(in) :: A(n)
integer i
logical found

found = .false.
do i = 1, n
if (same_str(s,A(i))) then
found = .true.
ans = i
exit
end if
enddo

if (.not. found) then
write(*,"(a)") &
& " Error: unknown chemical label -> ", trim(adjustl(s))
stop
end if
end function


!
!      %-----------------------%
!             same str
!      %-----------------------%
!
logical function same_str(s1,s2) result (ans)
character(*), intent(in) :: s1, s2
integer :: i, l1, l2
logical, external :: lsame

ans = .true.

l1 = len_trim(s1)
l2 = len_trim(s2)
if (l1 /= l2 ) then
ans = .false.
return
else

do i = 1, l1
if (.not. lsame(s1(i:i), s2(i:i)) ) then
ans = .false.
return
end if
enddo
end if
end function


end module


