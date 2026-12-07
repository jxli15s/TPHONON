!######################################################################
! Subroutine: solver
! Version: v0.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2017-08-21
! Content: Some solver
!######################################################################!
!     %------------------%
!            zheev
!     %------------------%
!       for symmetric hermite matrix
subroutine zheev_solver(n, h, w)
integer, intent(in) :: n
complex*16, intent(inout) :: h(n,n)
real*8, intent(out) :: w(n)

integer, parameter :: lwmax = 5000
character  :: jobz, uplo
real*8    :: rwork(3*n-2)
complex*16 :: work(lwmax)
integer   :: info, lwork

jobz = 'v'  ! get eigenvectors also
uplo = 'u'  ! upper triangle

lwork = -1
call zheev(jobz,uplo,n,h,n,w,work,lwork,rwork,info)

lwork = int(work(1))
call zheev(jobz,uplo,n,h,n,w,work,lwork,rwork,info)

if (info /= 0) then
write(*,"(a)") 'Error: zheev failed to compute eigenvalues'
stop
end if
end subroutine
!
!     %------------------%
!            zgeev
!     %------------------%
!       for general complex matrix
subroutine zgeev_solver(n, h, w)
integer, intent(in) :: n
complex*16, intent(inout) :: h(n,n)
complex*16, intent(out) :: w(n)

complex*16 :: vr(n,n), vl(n,n)
complex*16 :: work(2*n)
integer :: lwork
real*8 :: rwork(2*n)
integer info

! only eigenvalues returned

lwork = -1
call zgeev('n','n',n,h,n,w,vl,n,vr,n,work,lwork,rwork,info)

lwork = int(work(1))
call zgeev('n','v',n,h,n,w,vl,n,vr,n,work,lwork,rwork,info)

if (info /= 0) then
write(*,"(a)") 'Error: zgeev failed to compute eigenvalues'
stop
end if
end subroutine


