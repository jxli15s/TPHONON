!######################################################################
! Module : algebra
! Version: v0.0
! Author : Q. Xie & J. X. Lie & J. X. Li
! Date   : 2017-08-21
! Content: sort
!######################################################################
module algebra
implicit none

interface swap
module procedure swap_I
module procedure swap_R
module procedure swap_C
end interface

contains

!
!     %----------------%
!          swap
!     %----------------%
!
subroutine swap_I(a,b)
integer, intent(inout) :: a, b
integer c
c = a
a = b
b = c
return
end subroutine

subroutine swap_R(a,b)
real*8, intent(inout) :: a, b
real*8 c
c = a
a = b
b = c
return
end subroutine

subroutine swap_C(a,b)
complex*16, intent(inout) :: a, b
complex*16 c
c = a
a = b
b = c
return
end subroutine

!
!     %------------------------%
!          sort real array
!     %------------------------%
!
subroutine sort(n,a,idx)
integer, intent(in) :: n
real*8, intent(inout) :: a(n)
integer, optional :: idx(n)
if (present(idx)) then
call sort_idx(n,a,idx)
else
call sort_no_idx(n,a)
end if
end subroutine

subroutine sort_idx(n,a,idx)
integer, intent(in) :: n
real*8, intent(inout) :: a(n)
integer, intent(inout) :: idx(n)
integer i, j

do i = 1, n
idx(i) = i
enddo

do i = 1, n
do j = i+1, n
if ( a(i) > a(j)) then
call swap_R(a(i), a(j))
call swap_I(idx(i),idx(j))
end if
enddo
enddo
end subroutine

subroutine sort_no_idx(n,a)
integer, intent(in) :: n
real*8, intent(inout) :: a(n)
integer i, j

do i = 1, n
do j = i+1, n
if ( a(i) > a(j)) then
call swap_R(a(i), a(j))
end if
enddo
enddo
end subroutine

end module

