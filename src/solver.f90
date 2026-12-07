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

character  :: jobz, uplo
real*8    :: rwork(3*n-2)
complex*16 :: query(1)
complex*16, allocatable :: work(:)  ! sized by LAPACK's workspace query
integer   :: info, lwork

jobz = 'v'  ! get eigenvectors also
uplo = 'u'  ! upper triangle

lwork = -1
call zheev(jobz,uplo,n,h,n,w,query,lwork,rwork,info)

lwork = max(1, 2*n-1, int(query(1)))
allocate(work(lwork))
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
complex*16 :: query(1)
complex*16, allocatable :: work(:)  ! sized by LAPACK's workspace query
integer :: lwork
real*8 :: rwork(2*n)
integer info

! only eigenvalues returned

! query with the same arguments as the computation
lwork = -1
call zgeev('n','v',n,h,n,w,vl,n,vr,n,query,lwork,rwork,info)

lwork = max(1, 2*n, int(query(1)))
allocate(work(lwork))
call zgeev('n','v',n,h,n,w,vl,n,vr,n,work,lwork,rwork,info)

if (info /= 0) then
write(*,"(a)") 'Error: zgeev failed to compute eigenvalues'
stop
end if
end subroutine


