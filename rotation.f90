!######################################################################
! Program: main
! Version: v3.0
! Author : Q. Xie & J. X. Li
! Date   : 2017-07-18
! Content: Read POSCAR SPOSCAR MASS FORCE_CONSTANTS KPATH
!          Calculate 1 bulk band 2 bulk dos 3 surface dos
!######################################################################
      program main
      use const
      use vector
      use utilities

      use poscar
      use bz
      use kpt
      use fc

      use band
      use density
      use surf
      use chern
      use WannierCenter

      implicit none

      integer :: cal_mode ! calculation mode
      integer :: Freq_unit ! 1 for THz 2 for cm-1
      real*8 :: Yscale ! VaspToTHz or VaspToCm
      real*8 :: time1, time2
!
!     %--------------------------%
!            S. T. A. R. T.
!     %--------------------------%
!
      call date_time
      call cpu_time(time1)

      ! POSCAR
      call read_cell("POSCAR",pa,pb,ntype,pnum,np,ppos,aname)
!      call write_cell("NEW_POSCAR",pa,pb,ntype,pnum,np,ppos,aname)

      call read_cell("SPOSCAR",sa,sb,ntype,snum,ns,spos)
!      call write_cell("NEW_SPOSCAR",sa,sb,ntype,snum,ns,spos)

      call get_supercell_dim(sa,pb,dim)
      call write_supercell_dim(dim)
      Nuc = get_determine(dim)
      write(*,"(a,i4)") "Number of unit cell = ", Nuc

      ! get maps
      call get_maps(ntype,pa,pnum,np,ppos,sa,snum,ns,spos,&
     &    p2s,s2p,p2a,s2a)
      call write_maps(Nuc,np,ns,p2s,s2p,p2a,s2a)

      ! get degenercy
      call get_degenercy(ntype,np,p2s,sa,ns,spos,degenercy)
!      call write_degenercy("NEW_DEGENERCY",ns,np,degenercy)

      ! get vectors
      call get_SRV_SIV(pa,np,ppos,sa,ns,spos,s2p,p2s,degenercy,SRV,SIV)
!      call write_SRV("NEW_SRV",ns,np,degenercy,SRV)
!      call write_SIV("NEW_SIV",ns,np,degenercy,SIV)

      ! MASS
      call read_mass("MASS",ntype,Mass)
!      call write_mass("NEW_MASS",ntype,aname,Mass)

      ! FORCE_CONSTANTS
      call read_force_constants("FORCE_CONSTANTS",FORCE_CONSTANTS)
!      call write_force_constants("NEW_FORCE_CONSTANTS",ns,FORCE_CONSTANTS)


9998   continue

      write(*,"(a)") "**********************************************"
      write(*,"(a)") " 1 for bulk bandstructure"
      write(*,"(a)") " 2 for bulk dos"
      write(*,"(a)") " 3 for surface state"
      write(*,"(a)") " 4 for surface state at given frequence"
      write(*,"(a)") " 5 for Wannier center"
      write(*,"(a)") " 6 for Wannier center"
      write(*,"(a)") " 7 for Chern number"
      write(*,"(a)") " 8 for k Rk comparison"
      write(*,"(a)") " 9 for rotation eigenvalues"
      write(*,"(a)") " 10 for rotation eigenvalues"
      write(unit=6,fmt="(a)",advance="no") &
     &    " Choose a calculation mode -> "
      read(*,*) cal_mode
      write(*,*)

      if (cal_mode < 8 .or. cal_mode > 10) then
        write(*,"(a)") "Warning: Wrong calculation mode!!!"
        stop
      end if

      if (cal_mode == 7) then

      else if (cal_mode == 8) then
!#################################################################
! Compare eigenvalues at two k points
!#################################################################

      write(unit=6,fmt="(a)",advance="no") " n-fold symmetry -> "
      read(*,*) nfold

      write(unit=6,fmt="(a)",advance="no") " The rotation center -> "
      read(*,*) (center(i), i = 1,2)

      write(unit=6,fmt="(a)",advance="no") " a k point -> "
      read(*,*) (q(i), i=1,3)

      call rotate_momentum(pa,pb,nfold,center,q,Rk)

      nband = 3*np
      allocate(h(nband,nband),e(nband))
      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,q,nband,h)

      call zheev_solver(nband,h,e)

      write(*,"(a,3f10.4)") " The k point", q
      write(*,"(a)") " Frequencies:"
      do i = 1, nband
      write(*,"(f12.6)") e(i)
      enddo

      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,Rk,nband,h)

      call zheev_solver(nband,h,e)

      write(*,"(a,3f10.4)") " The Rk point ", Rk
      write(*,"(a)") " Frequencies:"
      do i = 1, nband
      write(*,"(f12.6)") e(i)
      enddo



call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,q,nband,h)

call get_rotation_operator(1,nfold,np,Cm,invCm)
allocate(h_(nband,nband))
h_ = MMM(nband,dcmplx(Cm),h,dcmplx(invCm)) ! Cm*H(k)*invCm



call DynamicalMatrix_at_Q(ntype,np,ns,&
&    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
&    FORCE_CONSTANTS,Rk,nband,h) ! H(Rk)

write(*,*) " Cm*H(k)*invCm - H(Rk):"
do i = 1, nband
do j = 1, nband
write(*,"(2f12.6)") h_(i,j) - h(i,j)
enddo
enddo

write(*,*) " eigenvalues of Cm*H(k)*invCm:"
      call zheev_solver(nband,h_,e)
call printVector(nband,e)

write(*,*) " eigenvalues of H(Rk):"
      call zheev_solver(nband,h,e)
call printVector(nband,e)

allocate(Cmband(nband,nband))
write(*,*) " Cm in basis of Cm*H(k)*invCm:"
do i = 1, nband
do j = 1, nband
Cmband(i,j) = VMV(h_(:,i), dcmplx(Cm), h_(:,j))
enddo
enddo
call printMatrix(nband,nband,Cmband)


write(*,*) " Cm in basis of H(Rk):"
do i = 1, nband
do j = 1, nband
Cmband(i,j) = VMV(h(:,i), dcmplx(Cm), h(:,j))
enddo
enddo
call printMatrix(nband,nband,Cmband)








      else if (cal_mode == 9) then
!#################################################################
! For square    calculate the eigenvalue of C4 at each k along Gamma to A
! For hexagonal calculate the eigenvalues of C6 at each k along Gamma to A
!#################################################################

      write(unit=6,fmt="(a)",advance="no") " n-fold symmetry -> "
      read(*,*) nfold

      write(unit=6,fmt="(a)",advance="no") " a k point -> "
      read(*,*) (q(i), i=1,3)

      nband = 3*np
      allocate(h(nband,nband),e(nband))
      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,q,nband,h)

      call zheev_solver(nband,h,e)

      write(*,"(a)") " Frequencies:"
      do i = 1, nband
      write(*,"(f12.6)") e(i)
      enddo
      write(*,*)


      call get_rotation_operator(1,nfold,np,Cm,invCm)
      write(*,"(a)") " Rotation matrix:"
      do i = 1, nband
      do j = 1, nband
      Rota = VMV(h(:,i), dcmplx(Cm), h(:,j))
      write(unit=6,fmt="(a,2f6.2,a)",advance="no") "(", Rota, ")"
      enddo
      write(*,*)
      enddo


      write(*,"(a)") " Rotation eigenvalues:"
      do i = 1, nfold
      write(*,"(i4)") i
      call get_rotation_operator(i,nfold,np,Cm,invCm)

      do j = 1, nband
      Rota = VMV(h(:,j), dcmplx(Cm), h(:,j))
      write(*,"(2f10.4,2x,f10.4)") Rota, abs(Rota)
      enddo
      enddo


      else if (cal_mode == 10) then
!#################################################################
! For square    calculate the eigenvalue of C4 at each k along Gamma to A
! For hexagonal calculate the eigenvalues of C6 at each k along Gamma to A
!#################################################################

      write(unit=6,fmt="(a)",advance="no") " n-fold symmetry -> "
      read(*,*) nfold

      write(unit=6,fmt="(a)",advance="no") " a k point -> "
      read(*,*) (q(i), i=1,3)

      nband = 3*np
      allocate(h(nband,nband),e(nband))
      allocate(h_(nband,nband))
      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,q,nband,h)

      h_ = h
      call zheev_solver(nband,h,e)

      call get_rotation_operator(1,nfold,np,Cm,invCm)



      write(*,"(a)") " Rotation eigenvalues:"
      do i = 1, nband
      Rota = VMV(h(:,i), dcmplx(Cm), h(:,i))
      write(*,"(4f12.6)") e(i), Rota, abs(Rota)
      enddo

      h = MMM(nband,dcmplx(Cm),h_,dcmplx(invCm))
      call zheev_solver(nband,h,e)

      write(*,"(a)") " Rotation eigenvalues:"
      do i = 1, nband
      Rota = VMV(h(:,i), dcmplx(Cm), h(:,i))
      write(*,"(4f12.6)") e(i), Rota, abs(Rota)
      enddo

      else

        write(*,"(a)") "Error: Wrong calculation mode."
        goto 9998

      end if

      deallocate(aname)
      deallocate(pnum,snum)
      deallocate(ppos,spos)
      deallocate(p2s,s2p,p2a,s2a)
      deallocate(degenercy)
      deallocate(SRV,SIV)

      deallocate(Mass)
      deallocate(FORCE_CONSTANTS)

      if (allocated(kpath)) deallocate(kpath)
      if (allocated(kname)) deallocate(kname)
      if (allocated(lmode)) deallocate(lmode)
      if (allocated(lmodes)) deallocate(lmodes)

      call cpu_time(time2)
      call write_time(time2-time1)
      stop
      end program
