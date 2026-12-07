!######################################################################
! Module : fc
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content: FORCE CONSTANT
!######################################################################
module fc
use utilities, only: is_file_exist
implicit none

! FORCE_CONSTANTS part
real*8, allocatable :: FORCE_CONSTANTS(:,:,:,:)

contains
!
!     %-----------------------------------%
!            read FORCE_CONSTANTS
!     %-----------------------------------%
!
subroutine read_force_constants(fn,FORCE_CONSTANTS)
character(*), intent(in) :: fn
real*8, allocatable, intent(out) :: FORCE_CONSTANTS(:,:,:,:)
integer :: i, j, k, l, n

call is_file_exist(fn)
open(unit=10,file=fn,status="old")
read(10,*) n
allocate(FORCE_CONSTANTS(3,3,n,n))
do i = 1, n
do j = 1, n
read(10,*)
! Notice the k, l, order
do k = 1, 3
read(10,*) (FORCE_CONSTANTS(k,l,j,i), l = 1, 3)
enddo
enddo
enddo
close(10)
end subroutine

!
!     %-----------------------------------%
!            write FORCE_CONSTANTS
!     %-----------------------------------%
!
subroutine write_force_constants(fn,n,FORCE_CONSTANTS)
character(*), intent(in) :: fn
integer, intent(in) :: n
real*8, intent(out) :: FORCE_CONSTANTS(3,3,n,n)
integer :: i, j, k, l
write(*,"(a)") "Write force constants to "//fn
open(unit=11,file=fn,status="replace")
write(11,"(i4)") n
do i = 1, n
do j = 1, n
write(11,"(2i4)") i, j
! Notice the k, l, order
do k = 1, 3
write(11,"(3f22.15)") FORCE_CONSTANTS(k,:,j,i)
enddo
enddo
enddo
close(11)
end subroutine


end module
