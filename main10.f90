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
      call cpu_time(time1)
      call sayHi
      call date_time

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
      write(*,"(a)") " 9 for band crossing points"
      write(*,"(a)") " 10 for rotation eigenvalues"
      write(unit=6,fmt="(a)",advance="no") &
     &    " Choose a calculation mode -> "
      read(*,*) cal_mode
      write(*,*)

      if (cal_mode < 1 .or. cal_mode > 10) then
        write(*,"(a)") "Warning: Wrong calculation mode!!!"
        stop
      end if


      if (cal_mode == 1 .or. cal_mode == 2. &
     &     .or. cal_mode == 3 .or. cal_mode == 4 ) then
        write(*,"(a)") "**********************************************"
        write(*,"(a)") " 1 for THz"
        write(*,"(a)") " 2 for cm^-1"
        write(unit=6,fmt="(a)",advance="no") &
     &    " Choose a unit for frequence -> "
        read(*,*) Freq_unit
        write(*,*)

        if (Freq_unit == 1) then
          Yscale = VaspToTHz
        else
          Yscale = VaspToCm
        end if
      end if

      if (cal_mode == 3 .or. cal_mode == 4) then
        write(*,"(a)") "**********************************************"
        write(*,"(a)") " 1 for left surface (-1)"
        write(*,"(a)") " 2 for right surface (+1)"
        write(unit=6,fmt="(a)",advance="no") " Choose a surface -> "
        read(*,*) LorR
        write(*,*)
        if (LorR == 1) then
          LorR = -1
        else
          LorR = 1
        end if 
      end if


      if (cal_mode == 1) then
!##########################################
! Calculate bulk band
!##########################################

      call read_kpath("KPATH3D",nkpt,nline,kname,kpath)
      call get_lmodes(pb,nline,kpath,lmode,lmodes)
      call get_bands(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,nline,kpath,Yscale,nband,bands)
      call write_bands("bands",nband,nkpt,nline,lmode,lmodes,bands)
      call plot_bands("plotband","bands",nband,nkpt,nline,lmodes,&
     &     kname,bands,Freq_unit)

      call plot_banddos(nband,nkpt,nline,lmodes,kname,bands,Freq_unit)

      deallocate(bands)


      else if (cal_mode == 2) then
!##########################################
! Calculate bulk dos
!##########################################

      call read_kpath("KPATH3D",nkpt,nline,kname,kpath)
      call get_lmodes(pb,nline,kpath,lmode,lmodes)

      call read_dos_input("dos.in",KMESH,eta,NEDOS)
      call write_dos_input(KMESH,eta,NEDOS)

      call get_dos(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     KMESH,Yscale,eta,NEDOS,dos)
      call write_dos("dos",NEDOS,dos)
      call plot_dos("plotdos","dos",Freq_unit)
      deallocate(dos)

      else if (cal_mode == 3) then
!##########################################
! Calculate surface state
!##########################################

      ! surface
      call read_surface_U("SURFACE",U)
      call get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
      call write_surface_vectors(U,invU,xyz_,surfa,surfb)
      ! KPATH
      call read_kpath2d("KPATH2D",nkpt,nline,kname,kpath)
!      call write_kpath2d("NEW_KPATH2D",nkpt,nline,kname,kpath)
      call get_lmodes2d(surfb,nline,kpath,lmode,lmodes)
!      call write_lmodes("NEW_LMODES",nline,lmode,lmodes)
      call plot_kpath(surfa,nline,kpath)

      call read_surf_input("surf.in",eta,tol,NEDOS,emin,emax)
      call write_surf_input(eta,tol,NEDOS,emin,emax)

      call get_SV_in_new_basis(ns,np,degenercy,SRV,SIV,invU,newSRV,newSIV)
!      call write_SRV("NEW_newSRV",ns,np,degenercy,newSRV)
!      call write_SIV("NEW_newSIV",ns,np,degenercy,newSIV)

      call get_surfdos(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
     &    Mass,FORCE_CONSTANTS,nkpt,nline,kpath,&
     &    tol,eta,NEDOS,emin,emax,LorR,Yscale,&
     &    surfdos,bulkdos,surfdos_only)

      call write_surfdos("surf",nkpt,nline,lmode,lmodes,&
     &    NEDOS,emin,emax,surfdos,bulkdos,surfdos_only)

      call plot_surfdos("plotsurf","surf",nline,lmodes,kname,emin,emax,Freq_unit)

      deallocate(newSRV,newSIV)
      deallocate(surfdos,bulkdos,surfdos_only)

      else if (cal_mode == 4) then
!##########################################
! Calculate surface state at fixed energy
!##########################################

      write(unit=6,fmt="(a)",advance="no") " Input a frequence -> "
      read(*,*) afreq

      ! surface
      call read_surface_U("SURFACE",U)
      call get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
      call write_surface_vectors(U,invU,xyz_,surfa,surfb)

      call BrillouinZone(surfa,surfb,nbz,bzpt)
      call get_Qwin_Qdirt(surfa,surfb,nbz,bzpt,Qwin,Qdirt)

      call read_surfe_input("surfe.in",eta,tol,QMESH)
      call write_surfe_input(eta,tol,afreq,QMESH)

      call get_SV_in_new_basis(ns,np,degenercy,SRV,SIV,invU,newSRV,newSIV)
!      call write_SRV("NEW_newSRV",ns,np,degenercy,newSRV)
!      call write_SIV("NEW_newSIV",ns,np,degenercy,newSIV)

      call get_surfdose(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
     &    Mass,FORCE_CONSTANTS,&
     &    Qdirt,qmesh,&
     &    tol,eta,afreq,LorR,Yscale,surfdosE,bulkdosE,surfdosE_only)

      call write_surfdose("surfe",surfb,Qdirt,qmesh,surfdosE,bulkdosE,surfdosE_only)

      call plot_surfdose("plotsurfe","surfe",afreq,Qwin,&
     &    nbz,bzpt,dble(nint(min(minval(surfdosE),minval(bulkdose)))),&
     &    dble(nint(max(maxval(surfdosE),maxval(bulkdose)))),Freq_unit)

      deallocate(newSRV,newSIV)
      deallocate(surfdosE,bulkdosE,surfdosE_only)


      else if (cal_mode == 5) then
!##########################################
! Calculate Wilson loop and Chern number
!##########################################

      ! For 3D topological materials, we calculate kz = 0 and pi plane
      qmesh = (/31,61/)

      write(unit=6,fmt="(a)",advance="no") " start_band -> "
      read(*,*) start_band
      write(unit=6,fmt="(a)",advance="no") " Nocc -> "
      read(*,*) Nocc

      ! fix k1 = 0
      ! integration over b1
      ! Wannier center along b2
      k0 = (/0.0, 0.0, 0.5/)
      k1 = (/1.0, 0.0, 0.0/)
      k2 = (/0.0, 1.0, 0.0/)

!      call get_WannierCenter(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
!     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
!     &     qmesh,k0,k1,k2,start_band,Nocc,WC )
!      call write_WannierCenter("WC.dat",Nocc,qmesh(2),WC )
!      deallocate(WannierCenter)

      call get_WannierCenter1(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     qmesh,k0,k1,k2,start_band,Nocc,WC )
      call write_WannierCenter("wc",Nocc,qmesh(2),WC )
      deallocate(WC)
      call plot_WannierCenter("plotwc","wc")

      else if (cal_mode == 6) then
!#################################################################
! For square    calculate the eigenvalue of C4 at each k along Gamma to A
! For hexagonal calculate the eigenvalues of C6 at each k along Gamma to A
!#################################################################

! For 3D topological materials, we calculate kz = 0 and pi plane
      qmesh = (/31,61/)

      write(unit=6,fmt="(a)",advance="no") " start_band -> "
      read(*,*) start_band
      write(unit=6,fmt="(a)",advance="no") " Nocc -> "
      read(*,*) Nocc

! fix k1 = 0
! integration over b1
! Wannier center along b2
      k0 = (/0.0, 0.0, 0.0/)
      k1 = (/1.0, 0.0, 0.0/)
      k2 = (/0.0, 1.0, 0.0/)

!      call get_WannierCenter(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
!     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
!     &     qmesh,k0,k1,k2,start_band,Nocc,WC )
!      call write_WannierCenter("WC.dat",Nocc,qmesh(2),WC )
!      deallocate(WannierCenter)

      call get_WannierCenter2(ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     qmesh,k0,k1,k2,start_band,Nocc,WC )
      call write_WannierCenter("wc",Nocc,qmesh(2),WC )
      deallocate(WC)
      call plot_WannierCenter("plotwc","wc")

      else if (cal_mode == 7) then
!##########################################
! Calculate Chern number
!##########################################

      qmesh = (/40, 40/)
      kz = 0.0
      call get_chern(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS, qmesh, kz)

      else if (cal_mode == 8) then
!#################################################################
! Compare eigenvalues at two k points
!#################################################################

      write(unit=6,fmt="(a)",advance="no") " n-fold symmetry -> "
      read(*,*) nfold

      write(unit=6,fmt="(a)",advance="no") " The rotation center -> "
      read(*,*) (center(i), i = 1,2)

      write(unit=6,fmt="(a)",advance="no") " a k point -> "
      read(*,*) (q1(i), i=1,3)

      call rotate_momentum(pa,pb,nfold,center,1,q1,q2)

      nband = 3*np
      allocate(h(nband,nband),e(nband))
      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,q1,nband,h)

      call zheev_solver(nband,h,e)

      write(*,"(a,3f10.4)") " The k point", q1
      write(*,"(a)") " Frequencies:"
      do i = 1, nband
      write(*,"(f12.6)") e(i)
      enddo

      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,q2,nband,h)

      call zheev_solver(nband,h,e)

      write(*,"(a,3f10.4)") " The Rk point ", q2
      write(*,"(a)") " Frequencies:"
      do i = 1, nband
      write(*,"(f12.6)") e(i)
      enddo


      else if (cal_mode == 9) then
!##########################################
! Calculate bulk band
!##########################################

      call read_kpath("KPATH3D",nkpt,nline,kname,kpath)
      call get_lmodes(pb,nline,kpath,lmode,lmodes)
      call get_bands(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,nline,kpath,Yscale,nband,bands)

      write(unit=6,fmt="(a)",advance="no") " Please input a eps -> "
      read(*,*) eps
      call get_Xpt(nband,nkpt,nline,bands,kpath,lmode,lmodes,nxpt,eps)

      call write_bands("bands",nband,nkpt,nline,lmode,lmodes,bands)
      call plot_xpt("plotxpt","bands","xptc",nband,nkpt,nline,lmodes,&
     &     kname,bands,nxpt,Freq_unit)
      deallocate(bands)


      else if (cal_mode == 10) then
!#################################################################
! For square    calculate the eigenvalue of C4 at each k along Gamma to A
! For hexagonal calculate the eigenvalues of C6 at each k along Gamma to A
!#################################################################

      call plotbz(pa(1:2,1:2))

      write(unit=6,fmt="(a)",advance="no") " nfold -> "
      read(*,*) nfold

      write(unit=6,fmt="(a)",advance="no") " Input a invariant k -> "
      read(*,*) (symK(i), i=1,3)

      center(1:2) = symK(1:2)

      write(unit=6,fmt="(a)",advance="no") " Input the lower crossing band -> "
      read(*,*) iband

      write(unit=6,fmt="(a)",advance="no") " Input a small perturbation -> "
      read(*,*) (q0(i), i=1,2)

      ! add a small perturbation to q1
      q1(1) = symK(1) + q0(1)
      q1(2) = symK(2) + q0(2)
      q1(3) = symK(3)

      call rotate_momentum(pa,pb,nfold,center,1,q1,q2)

      write(*,"(a,3f12.6)") " q1 = ", q1
      write(*,"(a,3f12.6)") " q2 = ", q2
      write(*,"(a)")

      open(unit=11,file="r.dat",status="unknown")
      write(11,"(2f12.6)") q1(1)*pb(1:2,1) + q1(2)*pb(1:2,2)
      write(11,"(2f12.6)") q2(1)*pb(1:2,1) + q2(2)*pb(1:2,2)
      close(11)

      nband = 3*np
      allocate(e(nband))

      allocate(h(nband,nband),wave(nband,nband))
      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,symK,nband,h)
      wave = h
      call zheev_solver(nband,wave,e)

      if ( abs(e(iband)-e(iband+1)) > 1e-2 ) then
        write(*,"(a)") " No degeneracy at symmetric point found"
        stop
      end if

      ! Hamiltonian at k
      allocate(h1(nband,nband),wave1(nband,nband))
      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,q1,nband,h1)

      ! Hamiltonian at Rm k
      allocate(h2(nband,nband),wave2(nband,nband))
      call DynamicalMatrix_at_Q(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,SRV,SIV,MASS,&
     &    FORCE_CONSTANTS,q2,nband,h2)

      z = h2(iband,iband+1) / h1(iband,iband+1)
      write(*,"(3f12.6)") z, abs(z)

      ! transform to the band basis
!      allocate(h3(nband,nband),h4(nband,nband))
!      h3 = MMM(nband,transpose(conjg(wave)),h1,wave)
!      h4 = MMM(nband,transpose(conjg(wave)),h2,wave)

!      z = h4(iband,iband+1) / h3(iband,iband+1)
!      write(*,"(3f12.6)") z, abs(z)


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
