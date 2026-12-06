
!######################################################################
! Module : vector
! Version: v0.0
! Author : Q. Xie & J. X. Li
! Date   : 2017-08-21
! Content: functions for vector and matrix
!######################################################################
module vector
implicit none

interface dot
module procedure dot_I
module procedure dot_R
end interface

interface norm
module procedure norm_vector_I
module procedure norm_vector_R
module procedure norm_vector_C
module procedure norm_matrix_I
module procedure norm_matrix_R
module procedure norm_matrix_C
end interface


interface invMatrix
module procedure invMatrix_R
module procedure invMatrix_C
end interface


interface MM
module procedure MM_I
module procedure MM_R
module procedure MM_C
end interface

interface MMM
module procedure MMM_I
module procedure MMM_R
module procedure MMM_C
end interface

interface VMV
module procedure VMV_I
module procedure VMV_R
module procedure VMV_C
end interface

interface MVM
module procedure MVM_I
module procedure MVM_R
module procedure MVM_C
end interface

interface printVector
module procedure printVector_I
module procedure printVector_R
module procedure printVector_C
end interface

interface printMatrix
module procedure printMatrix_I
module procedure printMatrix_R
module procedure printMatrix_C
end interface

contains

!
!     %---------%
!        dot_I
!     %---------%
!
real*8 function dot_I(a, b) result (ans)
integer, intent(in) :: a(:), b(:)
integer :: n, na, nb
integer :: s
integer :: i
na = size(a)
nb = size(b)

n = min(na, nb)
s = 0
do i = 1, n
s = s + a(i) * b(i)
enddo
ans = dble(s)
end function
!
!     %---------%
!        dot_R
!     %---------%
!
real*8 function dot_R(a, b) result (ans)
real*8, intent(in) :: a(:), b(:)
integer :: n, na, nb
real*8 :: s
integer :: i
na = size(a)
nb = size(b)

n = min(na, nb)
s = 0.0
do i = 1, n
s = s + a(i) * b(i)
enddo
ans = s
end function
!
!     %---------%
!        inner
!     %---------%
!
complex*16 function inner(a, b) result (ans)
complex*16, intent(in) :: a(:), b(:)
integer :: n, na, nb
complex*16 :: z
integer :: i
na = size(a)
nb = size(b)

n = min(na, nb)
z = 0.0
do i = 1, n
z = z + conjg(a(i)) * b(i)
enddo
ans = z
end function
!
!     %-------------------%
!        norm for vector
!     %-------------------%
!
real*8 function norm_vector_I(a) result(ans)
integer, intent(in) :: a(:)
integer :: n
integer :: s
integer :: i
n = size(a)
s = 0
do i = 1, n
s = s + a(i) * a(i)
enddo
ans = dsqrt(dble(s))
end function

real*8 function norm_vector_R(a) result(ans)
real*8, intent(in) :: a(:)
integer :: n
real*8 :: s
integer :: i
n = size(a)
s = 0.0
do i = 1, n
s = s + a(i) * a(i)
enddo
ans = dsqrt(s)
end function

real*8 function norm_vector_C(a) result(ans)
complex*16, intent(in) :: a(:)
integer :: n
complex*16 :: z
integer :: i
n = size(a)
z = 0.0
do i = 1, n
z = z + conjg(a(i)) * a(i)
enddo
ans = dsqrt(dble(z))
end function
!
!     %-------------------%
!        norm for matrix
!     %-------------------%
!
real*8 function norm_matrix_I(a) result(ans)
integer, intent(in) :: a(:,:)
integer :: m, n
integer :: s
integer :: i, j
m = size(a, 1)
n = size(a, 2)
s = 0
do j = 1, n
do i = 1, m
s = s + a(i,j) * a(i,j)
enddo
enddo
ans = dsqrt(dble(s))
end function

real*8 function norm_matrix_R(a) result(ans)
real*8, intent(in) :: a(:,:)
integer :: m, n
real*8 :: s
integer :: i, j
m = size(a, 1)
n = size(a, 2)
s = 0.0
do j = 1, n
do i = 1, m
s = s + a(i,j) * a(i,j)
enddo
enddo
ans = dsqrt(s)
end function

real*8 function norm_matrix_C(a) result(ans)
complex*16, intent(in) :: a(:,:)
integer :: m, n
complex*16 :: z
integer i, j
m = size(a, 1)
n = size(a, 2)
z = 0.0
do j = 1, n
do i = 1, m
z = z + conjg(a(i,j)) * a(i,j)
enddo
enddo
ans = dsqrt(dble(z))
end function

!
!     %---------%
!        cross
!     %---------%
!
function cross(a,b)
real*8, intent(in) :: a(3), b(3)
real*8 :: cross(3)
cross(1) = a(2) * b(3) - a(3) * b(2)
cross(2) = a(3) * b(1) - a(1) * b(3)
cross(3) = a(1) * b(2) - a(2) * b(1)
end function

!
!     %------------------------------%
!       Matrix Matrix Multiplication
!     %------------------------------%
!
function MM_I(n, M1, M2) result( ans )
integer, intent(in) :: n
integer, intent(in) :: M1(n,n), M2(n,n)
integer :: ans(n,n)
integer i, j, k
do j = 1, n
do i = 1, n
ans(i,j) = 0.0
do k = 1, n
ans(i,j) = ans(i,j) + M1(i,k) * M2(k,j)
enddo
enddo
enddo
return
end function

function MM_R(n, M1, M2) result( ans )
integer, intent(in) :: n
real*8, intent(in) :: M1(n,n), M2(n,n)
real*8 :: ans(n,n)
integer i, j, k
do j = 1, n
do i = 1, n
ans(i,j) = 0.0
do k = 1, n
ans(i,j) = ans(i,j) + M1(i,k) * M2(k,j)
enddo
enddo
enddo
return
end function

function MM_C(n, M1, M2) result( ans )
integer, intent(in) :: n
complex*16, intent(in) :: M1(n,n), M2(n,n)
complex*16 :: ans(n,n)
integer i, j, k
do j = 1, n
do i = 1, n
ans(i,j) = 0.0
do k = 1, n
ans(i,j) = ans(i,j) + M1(i,k) * M2(k,j)
enddo
enddo
enddo
return
end function

!
!     %-------------------------------------%
!       Matrix Matrix Matrix Multiplication
!     %-------------------------------------%
!
function MMM_I(n, M1, M2, M3) result( ans )
integer, intent(in) :: n
integer, intent(in) :: M1(n,n), M2(n,n), M3(n,n)
integer :: ans(n,n)
integer WS(n,n) ! Work Space
WS = MM_I(n, M1, M2)
ans = MM_I(n, WS, M3)
return
end function

function MMM_R(n, M1, M2, M3) result( ans )
integer, intent(in) :: n
real*8, intent(in) :: M1(n,n), M2(n,n), M3(n,n)
real*8 :: ans(n,n)
real*8 WS(n,n) ! Work Space
WS = MM_R(n, M1, M2)
ans = MM_R(n, WS, M3)
return
end function

function MMM_C(n, M1, M2, M3) result( ans )
integer, intent(in) :: n
complex*16, intent(in) :: M1(n,n), M2(n,n), M3(n,n)
complex*16 :: ans(n,n)
complex*16 WS(n,n) ! Work Space
WS = MM_C(n, M1, M2)
ans = MM_C(n, WS, M3)
return
end function


!
!      %---------------------------%
!                  vmv
!      %---------------------------%
!
!       Calculate <v1|A|v2>
integer function VMV_I(v1,A,v2) result(ans)
integer, intent(in) :: v1(:), A(:,:), v2(:)
integer :: n1, n2, ma, na, i, j

n1 = size(v1)
n2 = size(v2)
ma = size(a,1)
na = size(a,2)

if ( n1 /= ma .or. na /= n2 ) then
write(*,*) "Error: dimension doesn't match in VMV"
stop
end if

ans = 0
do i = 1, n1
do j = 1, n2
ans = ans + v1(i) * A(i,j) * v2(j)
enddo
enddo
end function

!
!      %---------------------------%
!                  vmv
!      %---------------------------%
!
real*8 function VMV_R(v1,A,v2) result(ans)
real*8, intent(in) :: v1(:), A(:,:), v2(:)
integer :: n1, n2, ma, na, i, j

n1 = size(v1)
n2 = size(v2)
ma = size(a,1)
na = size(a,2)

if ( n1 /= ma .or. na /= n2 ) then
write(*,*) "Error: dimension doesn't match in VMV"
stop
end if

ans = 0
do i = 1, n1
do j = 1, n2
ans = ans + v1(i) * A(i,j) * v2(j)
enddo
enddo
end function
!
!      %---------------------------%
!                  vmv
!      %---------------------------%
!
complex*16 function VMV_C(v1,A,v2) result(ans)
complex*16, intent(in) :: v1(:), A(:,:), v2(:)
integer :: n1, n2, ma, na, i, j

n1 = size(v1)
n2 = size(v2)
ma = size(a,1)
na = size(a,2)

if ( n1 /= ma .or. na /= n2 ) then
write(*,*) "Error: dimension doesn't match in VMV"
stop
end if

ans = 0
do i = 1, n1
do j = 1, n2
ans = ans + conjg(v1(i)) * A(i,j) * v2(j)
enddo
enddo
end function

!
!      %----------------------------------%
!       mvm: matrix vector multiplication
!      %----------------------------------%
!
!       Calculate  v2 = A|v1>
subroutine MVM_I(m,n,A,v1,v2)
integer, intent(in) :: m, n
integer, intent(in) :: A(m,n), v1(n)
integer, intent(out) :: v2(m)
integer :: i, j
do i = 1, m
v2(i) = 0.0
do j = 1, n
v2(i) = v2(i) + A(i,j)*v1(j)
enddo
enddo
end subroutine

subroutine MVM_R(m,n,A,v1,v2)
integer, intent(in) :: m, n
real*8, intent(in) :: A(m,n), v1(n)
real*8, intent(out) :: v2(m)
integer :: i, j
do i = 1, m
v2(i) = 0.0
do j = 1, n
v2(i) = v2(i) + A(i,j)*v1(j)
enddo
enddo
end subroutine

subroutine MVM_C(m,n,A,v1,v2)
integer, intent(in) :: m, n
complex*16, intent(in) :: A(m,n), v1(n)
complex*16, intent(out) :: v2(m)
integer :: i, j
do i = 1, m
v2(i) = 0.0
do j = 1, n
v2(i) = v2(i) + A(i,j)*v1(j)
enddo
enddo
end subroutine



!
!     %------------%
!        Hermite
!     %------------%
!
function Hermite(n, A) result(ans)
integer, intent(in) :: n
complex*16, intent(in) :: A(n,n)
complex*16 :: ans(n,n)
integer :: i, j
do j = 1, n
do i = 1, n
ans(i,j) = conjg(A(j,i))
enddo
enddo
return
end function

!
!     %-------%
!        EYE
!     %-------%
!
function eye(n) result(ans)
integer, intent(in) :: n
integer :: ans(n,n)
integer i
ans(:,:) = 0
do i = 1, n
ans(i,i) = 1
enddo
end function

!
!     %-------%
!        ONES
!     %-------%
!
function ones(n) result(ans)
integer, intent(in) :: n
integer :: ans(n,n)
integer i, j
do j = 1, n
do i = 1, n
ans(i,j) = 1
enddo
enddo
end function


!
!     %-------------------%
!        inverse Matrix
!     %-------------------%
!
subroutine invMatrix_R(n, A, B)
integer, intent(in) :: n
real*8, intent(in) :: A(n,n)
real*8 :: B(n,n)

! matrix inverse
integer :: ipiv(n)
real*8 :: work(2*n)
integer :: lwork, info

B = A
lwork = 2*n
call dgetrf(n, n, B, n, ipiv, info)
call dgetri(n, B, n, ipiv, work, lwork, info)
end subroutine

!
subroutine invMatrix_C(n, A, B)
integer, intent(in) :: n
complex*16, intent(in) :: A(n,n)
complex*16 :: B(n,n)

! matrix inverse
integer :: ipiv(n)
complex*16 :: work(2*n)
integer :: lwork, info

B = A
lwork = 2*n
call zgetrf(n, n, B, n, ipiv, info)
call zgetri(n, B, n, ipiv, work, lwork, info)
end subroutine


!
!     %------------------%
!        check hermite
!     %------------------%
!
subroutine check_hermite(n, h, eps)
integer, intent(in) :: n
complex*16, intent(in) :: h(n,n)
real*8, intent(in) :: eps
integer :: i, j
do i = 1, n
do j = 1, n
if ( abs(h(i,j) - conjg(h(j,i))) > abs(eps * h(i,j)) + 1e-6 &
&     .and. abs(h(i,j) - conjg(h(j,i))) > eps ) then
write(*,*) "Error: Hamiltonian is not hermite"
write(*,"(a,i4,a,i4,a,2f12.6)") "h(", i, ",", j, ") =", h(i,j)
write(*,"(a,i4,a,i4,a,2f12.6)") "h(", j, ",", i, ") =", h(j,i)
stop
end if
enddo
enddo
end subroutine


!
!     %------------------%
!        check unitary
!     %------------------%
!
subroutine check_unitary(n, h, eps)
integer, intent(in) :: n
complex*16, intent(in) :: h(n,n)
real*8, intent(in) :: eps
complex*16 :: invh(n,n), a(n,n)
call invMatrix(n,h,invh)
a = invh - conjg(transpose(h))
if (norm(a) > eps) then
write(*,*) "Error: Matrix is not a unitary"
stop
end if
end subroutine


!
!     %----------------%
!        symmetrize
!     %----------------%
!
subroutine symmetrize( n, h )
integer, intent(in) :: n
complex*16, intent(inout) :: h(n,n)
complex*16 :: z, w
integer :: i, j

do i = 1, n
z = h(i,i)
h(i,i) = (z + conjg(z)) / 2.0
enddo

do i = 1, n
do j = i+1, n
z = h(i,j)
w = h(j,i)
h(i,j) = (z + conjg(w)) / 2.0
h(j,i) = conjg(h(i,j))
enddo
enddo
end subroutine


!
!     %-----------------%
!       print Vector
!     %-----------------%
!
subroutine printVector_I(n,a)
integer, intent(in) :: n
integer, intent(in) :: a(n)
integer :: i
do i = 1, n
write(unit=6,fmt="(i4)",advance="no") a(i)
enddo
write(*,*)
write(*,*)
end subroutine

subroutine printVector_R(n,a)
integer, intent(in) :: n
real*8, intent(in) :: a(n)
integer :: i
do i = 1, n
write(unit=6,fmt="(f6.2)",advance="no") a(i)
enddo
write(*,*)
write(*,*)
end subroutine

subroutine printVector_C(n,a)
integer, intent(in) :: n
complex*16, intent(in) :: a(n)
integer :: i
do i = 1, n
write(unit=6,fmt="(2f6.2)",advance="no") a(i)
enddo
write(*,*)
write(*,*)
end subroutine

!
!     %-----------------%
!       print Matrix
!     %-----------------%
!
subroutine printMatrix_I(m,n,a)
integer, intent(in) :: m, n
integer, intent(in) :: a(m,n)
integer :: i, j
do i = 1, m
do j = 1, n
write(unit=6,fmt="(i4)",advance="no") a(i,j)
enddo
write(*,*)
enddo
write(*,*)
end subroutine

subroutine printMatrix_R(m,n,a)
integer, intent(in) :: m, n
real*8, intent(in) :: a(m,n)
integer :: i, j
do i = 1, m
do j = 1, n
write(unit=6,fmt="(f6.2)",advance="no") a(i,j)
enddo
write(*,*)
enddo
write(*,*)
end subroutine

subroutine printMatrix_C(m,n,a)
integer, intent(in) :: m, n
complex*16, intent(in) :: a(m,n)
integer :: i, j
do i = 1, m
do j = 1, n
write(unit=6,fmt="(2f6.2)",advance="no") a(i,j)
enddo
write(*,*)
enddo
write(*,*)
end subroutine

end module
