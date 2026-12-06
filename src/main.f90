!######################################################################
! Program: main
! Version: v3.0
! Author : Jiangxu Li & Qing Xie
! Date   : 2019-07-18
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
!      use chern
!      use WannierCenter
      use berry
      use chirality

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
      call write_ab(pa,pb)

      call read_cell("SPOSCAR",sa,sb,ntype,snum,ns,spos)
!      call write_cell("NEW_SPOSCAR",sa,sb,ntype,snum,ns,spos)

      call get_supercell_dim(sa,pb,dim)
!      call write_supercell_dim(dim)
      Nuc = get_determine(dim)
!      write(*,"(a,i4)") " Number of unit cell = ", Nuc

      ! get maps
      call get_maps(ntype,pa,pnum,np,ppos,sa,snum,ns,spos,&
     &    p2s,s2p,p2a,s2a)
!      call write_maps(Nuc,np,ns,p2s,s2p,p2a,s2a)

      ! get degenercy
      call get_degenercy(ntype,np,p2s,sa,ns,spos,degenercy)

      ! get vectors
      call get_SRV_SIV(pa,np,ppos,sa,ns,spos,s2p,p2s,degenercy,SRV,SIV)

      ! MASS
      call get_mass("MASS",ntype,aname,Mass)

      ! FORCE_CONSTANTS
      call read_force_constants("FORCE_CONSTANTS",FORCE_CONSTANTS)

      ! setup calculation parameters
      call setup_calculation(cal_mode, Freq_unit, Yscale, LorR )


      if (cal_mode == 1) then
!##########################################
! Calculate bulk band
!##########################################

      call read_kpath("KPATH3D",3,nkpt,nline,kname,kpath)
      call get_lmodes(3,pb,nline,kpath,lmode,lmodes)
      call get_bands(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,nline,kpath,Yscale,nband,bands)
      call write_bands("bands",nband,nkpt,nline,lmode,lmodes,bands)
     ! call write_bands_q("bands",nband,nkpt,nline,lmode,lmodes,bands,kpath)
      call plot_bands("plotband","bands",nband,nkpt,nline,lmodes,&
     &     kname,bands,Freq_unit)
      deallocate(bands)


      else if (cal_mode == 2) then
!##########################################
! Calculate bulk dos
!##########################################

      call read_dos_input("dos.in",kmesh,eta,NEDOS)
      call write_dos_input(kmesh,eta,NEDOS,Freq_unit)

      call get_dos(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     kmesh,Yscale,eta,NEDOS,dos,Freq_unit)
      call write_dos("dos",NEDOS,dos)
      call plot_dos("plotdos","dos",Freq_unit)
      deallocate(dos)


      else if (cal_mode == 3) then
!##########################################
! Calculate bulk banddos
!##########################################

      call read_kpath("KPATH3D",3,nkpt,nline,kname,kpath)
      call get_lmodes(3,pb,nline,kpath,lmode,lmodes)
      call get_bands(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,nline,kpath,Yscale,nband,bands)
      call write_bands("bands",nband,nkpt,nline,lmode,lmodes,bands)

      call read_dos_input("dos.in",kmesh,eta,NEDOS)
      call write_dos_input(kmesh,eta,NEDOS,Freq_unit)
      call get_dos(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     kmesh,Yscale,eta,NEDOS,dos,Freq_unit)
      call write_dos("dos",NEDOS,dos)

      call plot_bands("plotband","bands",nband,nkpt,nline,lmodes,&
     &     kname,bands,Freq_unit)
      call plot_dos("plotdos","dos",Freq_unit)
      call plot_banddos("plotbanddos","bands","dos",nband,nkpt,nline,&
     &     lmodes,kname,bands,Freq_unit,maxval(dos(2,:)))
      deallocate(bands)
      deallocate(dos)


      else if (cal_mode == 4) then
!##########################################
! Calculate bulk crossing point
!##########################################

      call read_kpath("KPATH3D",3,nkpt,nline,kname,kpath)
      call get_lmodes(3,pb,nline,kpath,lmode,lmodes)
      call get_bands(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,nline,kpath,Yscale,nband,bands)
      
      write(unit=6,fmt="(a)",advance="no") " Please input a tolerance -> "
      read(*,*) tol
      call get_Xpt(nband,nkpt,nline,bands,kpath,lmode,lmodes,nxpt,tol)
      
      call write_bands("bands",nband,nkpt,nline,lmode,lmodes,bands)
      call plot_xpt("plotxpt","bands","xpt",nband,nkpt,nline,lmodes,&
     &     kname,bands,nxpt,Freq_unit)
      deallocate(bands)
      
      
      else if (cal_mode == 5) then
!##########################################
! Calculate gap and band
!##########################################

      call read_Weyl("xpt.dat",q,iband)
!      q(1) = 1.d0/3.d0
!      q(2) = 1.d0/3.d0
!      write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
!      read(*,*) q(3)


!      write(unit=6,fmt="(a)",advance="no") " Please input a k point (dim = 3) -> "
!      read(*,*) q
      
!      write(unit=6,fmt="(a)",advance="no") " Please input iband -> "
!      read(*,*) iband

      call read_a_real(" Please input a radius -> ",radius)
!      radius = 0.001

!      call read_integer_array(" Please input qmesh (dim = 2) -> ",qmesh)
      qmesh = (/31, 31/)

      ! xy yz zx plane
      call get_bandXYZ_plane(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     qmesh,q,iband,radius,Yscale)
      call plot_bandXYZ_plane(Freq_unit)

      ! x y z line
!      write(unit=6,fmt="(a)",advance="no") " Please input nkpt for 1d band: nkpt = "
!      read(*,*) nkpt
      nkpt = 1001
      call get_bandXYZ_line(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,q,iband,radius,Yscale)
      call plot_bandXYZ_line(nkpt,Freq_unit)

      ! 3D data
!      write(unit=6,fmt="(a)",advance="no") " Please input nkpt for fitting: nkpt = "
!      read(*,*) nkpt
      nkpt = 20
      call get_bandXYZ_3d(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,q,iband,radius,Yscale)




      else if (cal_mode == 6) then
!##########################################
! Calculate band around Qi
!##########################################

      call read_Weyl("xpt.dat",qweyl,iband)

      call read_qpt("qpt.dat",qcart)
      call cart2dirt(3,pa,pb,qcart,qdirt)

      q = qweyl + qdirt
      write(*,"(a,3f15.6)") " q -> ", q

!      q(1) = 1.d0/3.d0
!      q(2) = 1.d0/3.d0
!      write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
!      read(*,*) q(3)

!      write(unit=6,fmt="(a)",advance="no") " Please input a k point (dim = 3) -> "
!      read(*,*) q

!      write(unit=6,fmt="(a)",advance="no") " Please input iband -> "
!      read(*,*) iband

      call read_a_real(" Please input a radius -> ",radius)
!      radius = 0.001

!      write(unit=6,fmt="(a)",advance="no") " Please input qmesh (dim = 2) -> "
!      read(*,*) qmesh
      qmesh = (/41, 41/)

! xy yz zx plane
      call get_bandXYZ_plane(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     qmesh,q,iband,radius,Yscale)
      call plot_bandXYZ_plane(Freq_unit)

! x y z line
!      write(unit=6,fmt="(a)",advance="no") " Please input nkpt for 1d band: nkpt = "
!      read(*,*) nkpt
      nkpt = 100
      call get_bandXYZ_line(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,q,iband,radius,Yscale)
      call plot_bandXYZ_line(nkpt,Freq_unit)


else if (cal_mode == 7) then
!##########################################
! Calculate band around Q0 - Qi
!##########################################

      call read_Weyl("xpt.dat",qweyl,iband)

      call read_qpt("qpt.dat",qcart)
      call cart2dirt(3,pa,pb,qcart,qdirt)

      nkpt = 201
      nline = 1

      allocate(kpath(3,2,1), kname(2,1))
      kpath(:,1,1) = qweyl - qdirt
      kpath(:,2,1) = qweyl + 2.0*qdirt

      kname(1,1) = "Q"
      kname(2,1) = "Q"

      call get_lmodes(3,pb,nline,kpath,lmode,lmodes)
      call get_bands(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     nkpt,nline,kpath,Yscale,nband,bands)
     call write_bands_i("bandij",nband,iband,nkpt,nline,lmode,lmodes,bands)
     call plot_bands_i("plotbandij","bandij",nband,iband,nkpt,nline,lmodes,&
     &     kname,bands,Freq_unit)
      deallocate(bands)


      else if (cal_mode == 8) then
!##########################################
! Calculate surface state
!##########################################

      ! surface
      call read_surface_U("SURFACE",U)
      call get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
      call write_surface_vectors(U,invU,xyz_,surfa,surfb)

      ! KPATH
      call read_kpath("KPATH2D",2,nkpt,nline,kname,kpath)
      call get_lmodes(2,surfb,nline,kpath,lmode,lmodes)
      call write_lmodes("lmode.dat",nline,lmode,lmodes)

      call plot_kpath(surfa,nline,kpath)

      call read_surf_input("surf.in",eta,tol,NEDOS,emin,emax)
      call write_surf_input(eta,tol,NEDOS,emin,emax,Freq_unit)

      call get_SV_in_new_basis(ns,np,degenercy,SRV,SIV,invU,newSRV,newSIV)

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


      else if (cal_mode == 9) then
!##########################################
! Calculate surface state  slab geometry
!##########################################

      ! surface
      call read_surface_U("SURFACE",U)
      call get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
      call write_surface_vectors(U,invU,xyz_,surfa,surfb)

      ! KPATH
      call read_kpath("KPATH2D",2,nkpt,nline,kname,kpath)
      call get_lmodes(2,surfb,nline,kpath,lmode,lmodes)
      call plot_kpath(surfa,nline,kpath)

      call get_SV_in_new_basis(ns,np,degenercy,SRV,SIV,invU,newSRV,newSIV)

!    call read_surf_input("surf.in",eta,tol,NEDOS,emin,emax)
!    call write_surf_input(eta,tol,NEDOS,emin,emax,Freq_unit)

      call read_nlayer(nlayer)

      call get_surfband(ntype,np,ns,&
     &    p2s,s2p,p2a,s2a,degenercy,newSRV,newSIV,&
     &    Mass,FORCE_CONSTANTS,nkpt,nline,kpath,&
     &    nlayer,LorR,Yscale,nslab,surfband)

      call write_bands("surfband",nslab,nkpt,nline,lmode,lmodes,surfband)

      call plot_bands("plotsurfband","surfband",nslab,nkpt,nline,&
     &    lmodes,kname,surfband,Freq_unit)

      deallocate(newSRV,newSIV)
      deallocate(surfband)


      else if (cal_mode == 10) then
!##########################################
! Calculate project point in cart
!##########################################

      ! surface
      call read_surface_U("SURFACE",U)
      call get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
      call write_surface_vectors(U,invU,xyz_,surfa,surfb)

!      q(1) = 1.d0/3.d0
!      q(2) = 1.d0/3.d0
!      write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
!      read(*,*) q(3)
     call read_Weyl("xpt.dat",q)

      qcart = q(1)*pb(:,1)+q(2)*pb(:,2)+q(3)*pb(:,3)

      write(unit=6,fmt="(a)",advance="yes") &
     &     " The projected point is -> "
      write(*,"(2f12.6)") dot(qcart, xyz_(:,1)), dot(qcart, xyz_(:,2))

      open(unit=11,file="wp.dat",status="unknown")
      write(11,"(3f12.6)") dot(qcart, xyz_(:,1)), &
     &     dot(qcart, xyz_(:,2)), 0.0
      close(11)



      else if (cal_mode == 11) then
!##########################################
! Calculate project point in cart
!##########################################

!      surface
      call read_surface_U("SURFACE",U)
      call get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
      call write_surface_vectors(U,invU,xyz_,surfa,surfb)

!      q(1) = 1.d0/3.d0
!      q(2) = 1.d0/3.d0
!      write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
!      read(*,*) q(3)
      call read_Weyl("xpt.dat",q)
      qcart = q(1)*pb(:,1)+q(2)*pb(:,2)+q(3)*pb(:,3)

      call read_qpt("qpt.dat",q)
      qcart2 = qcart + q

      write(unit=6,fmt="(a)",advance="yes") &
     &     " The projected point is -> "
      write(*,"(2f12.6)") dot(qcart, xyz_(:,1)), dot(qcart, xyz_(:,2))
      write(*,"(2f12.6)") dot(qcart2, xyz_(:,1)), dot(qcart2, xyz_(:,2))

      open(unit=11,file="wp.dat",status="unknown")
      write(11,"(3f12.6)") dot(qcart, xyz_(:,1)), &
     &     dot(qcart, xyz_(:,2)), 0.0
      write(11,"(3f12.6)") dot(qcart2, xyz_(:,1)), &
     &     dot(qcart2, xyz_(:,2)), 0.0
      close(11)


      else if (cal_mode == 12) then
!##########################################
! Calculate surface state at given frequence
!##########################################

!      if (Freq_unit == 1) then
!        write(unit=6,fmt="(a)",advance="no") &
!     &    " Please input a frequence (THz) -> "
!      else
!        write(unit=6,fmt="(a)",advance="no") &
!     &    " Please input a frequence (cm^-1) -> "
!      end if
!      read(*,*) afreq
      call read_frequency("xpt.dat",Freq_unit,afreq)

      ! surface
      call read_surface_U("SURFACE",U)
      call get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
      call write_surface_vectors(U,invU,xyz_,surfa,surfb)

      call BrillouinZone(surfa,surfb,nbz,bzpt)
      call get_Kplane(surfa,surfb,nbz,bzpt,2,KplaneC,KplaneD)

      call read_surfe_input("surfe.in",eta,tol,qmesh)
      call write_surfe_input(eta,tol,afreq,qmesh,Freq_unit)

      call get_SV_in_new_basis(ns,np,degenercy,SRV,SIV,invU,newSRV,newSIV)
!      call write_SRV("NEW_newSRV",ns,np,degenercy,newSRV)
!      call write_SIV("NEW_newSIV",ns,np,degenercy,newSIV)

      call get_surfdose(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &    degenercy,newSRV,newSIV,Mass,FORCE_CONSTANTS,&
     &    2,KplaneD,qmesh,&
     &    tol,eta,afreq,LorR,Yscale,surfdose,bulkdose,surfdose_only)

      call write_surfdose("surfe",2,KplaneC,qmesh,&
     &    surfdose,bulkdose,surfdose_only)

      call plot_surfdose("plotsurfe","surfe",afreq,2,KplaneC,&
     &    nbz,bzpt,dble(int(min(minval(surfdose),minval(bulkdose)))),&
     &    dble(int(max(maxval(surfdose),maxval(bulkdose)))),Freq_unit)

      deallocate(newSRV,newSIV)
      deallocate(surfdose,bulkdose,surfdose_only)
      deallocate(KplaneD,KplaneC)


      else if (cal_mode == 13) then
!##########################################
! Calculate surface state around a Weyl point
!##########################################

!      if (Freq_unit == 1) then
!        write(unit=6,fmt="(a)",advance="no") &
!     &    " Please input a frequence (THz) -> "
!      else
!        write(unit=6,fmt="(a)",advance="no") &
!     &    " Please input a frequence (cm^-1) -> "
!      end if
!      read(*,*) afreq

! qweyl in direct
      call read_weyl_frequency("xpt.dat",qweyl,afreq)

! surface
      call read_surface_U("SURFACE",U)
      call get_surface_vectors(pa,U,invU,xyz_,surfa,surfb)
      call write_surface_vectors(U,invU,xyz_,surfa,surfb)

      call BrillouinZone(surfa,surfb,nbz,bzpt)

      call bulk2surf(pa,pb,qweyl,xyz_,surfa,surfb,QQ)
      call get_Kplane_i(QQ,surfa,surfb,nbz,bzpt,2,KplaneC,KplaneD)

      call read_surfe_input("surfe.in",eta,tol,qmesh)
      call write_surfe_input(eta,tol,afreq,qmesh,Freq_unit)

      call get_SV_in_new_basis(ns,np,degenercy,SRV,SIV,invU,newSRV,newSIV)
!      call write_SRV("NEW_newSRV",ns,np,degenercy,newSRV)
!      call write_SIV("NEW_newSIV",ns,np,degenercy,newSIV)

      call get_surfdose(ntype,np,ns,p2s,s2p,p2a,s2a,&
     &    degenercy,newSRV,newSIV,Mass,FORCE_CONSTANTS,&
     &    2,KplaneD,qmesh,&
     &    tol,eta,afreq,LorR,Yscale,surfdose,bulkdose,surfdose_only)

      call write_surfdose("surfe",2,KplaneC,qmesh,&
     &    surfdose,bulkdose,surfdose_only)

      call plot_surfdose("plotsurfe","surfe",afreq,2,KplaneC,&
     &    nbz,bzpt,dble(int(min(minval(surfdose),minval(bulkdose)))),&
     &    dble(int(max(maxval(surfdose),maxval(bulkdose)))),Freq_unit)

      deallocate(newSRV,newSIV)
      deallocate(surfdose,bulkdose,surfdose_only)
      deallocate(KplaneD,KplaneC)


      else if (cal_mode == 14) then
!##########################################
! Calculate Berry curvature around a Weyl point
!##########################################

!      q(1) = 1.d0/3.d0
!      q(2) = 1.d0/3.d0
!      write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
!      read(*,*) q(3)

!      write(unit=6,fmt="(a)",advance="no") " Please input a k point (dim = 3) -> "
!      read(*,*) q

!      write(unit=6,fmt="(a)",advance="no") " Please input iband -> "
!      read(*,*) iband
      call read_Weyl("xpt.dat",q,iband)

      write(unit=6,fmt="(a)",advance="no") " Please input radius -> "
      read(*,*) radius

      call read_qmesh(qmesh)
      call set_derivation_step(pa,pb,deltaXYZ)

      call get_berry(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     deltaXYZ,qmesh,q,iband,radius,BerryCurvature,maxBC)

     call write_berry(pa,pb,qmesh,q,radius,BerryCurvature)
     call plot_berry(radius,maxBC)


!      else if (cal_mode == 15) then
!!##########################################
!! Calculate Berry phase of a closed loop 
!!##########################################
!
!!      q(1) = 1.d0/3.d0
!!      q(2) = 1.d0/3.d0
!!      write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
!!      read(*,*) q(3)
!
!!      write(unit=6,fmt="(a)",advance="no") " Please input a k point (dim = 3) -> "
!!      read(*,*) q
!
!!      write(unit=6,fmt="(a)",advance="no") " Please input iband -> "
!!      read(*,*) iband
!      call read_Weyl("xpt.dat",q,iband)
!
!      call read_a_real(" Please input a radius -> ", radius)
!      call read_an_integer(" Please input nkpt -> ", nkpt)
!
!      call read_an_integer(" Please chose a looptype (0: xy; 1: yz, 2: zx) -> ", looptype)
!
!      call get_berryphase(pa,pb,ntype,np,ns,p2s,s2p,p2a,s2a,&
!     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
!     &     q,radius,nkpt,iband,berryphase)
!

      else if (cal_mode == 15) then
!##########################################
! Calculate Wannier center around a Weyl point
!##########################################

!      q(1) = 1.d0/3.d0
!      q(2) = 1.d0/3.d0
!      write(unit=6,fmt="(a)",advance="no") " Please input a Kz -> "
!      read(*,*) q(3)
      call read_Weyl("xpt.dat",q,iband)

!      write(unit=6,fmt="(a)",advance="no") " Please input a k point (dim = 3) -> "
!      read(*,*) q

!      write(unit=6,fmt="(a)",advance="no") " Please input iband -> "
!      read(*,*) iband
      nocc = 1

      write(*,"(a)") " The reciprocal vector lengths: "
      write(unit=6,fmt="(e13.4)",advance="no") norm(pb(:,1))
      write(unit=6,fmt="(e13.4)",advance="no") norm(pb(:,2))
      write(unit=6,fmt="(e13.4)",advance="yes") norm(pb(:,3))

      call read_a_real(" Please input a radius -> ",radius)
!      radius = 0.001d0

      call read_two_integers(" Please input Nk, Nsample -> ",Nk,Nsample)
!      Nk = 30
!      Nsample = 100

      call get_wc_of_sphere(pa,pb,ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     q,radius,Nk,Nsample,iband,nocc,WC)

      call plot_wc_of_sphere("plotwc","wc")


      else if (cal_mode == 16) then
!##########################################
! Calculate wc around Qi
!##########################################

      call read_Weyl("xpt.dat",qweyl,iband)

      call read_qpt("qpt.dat",qcart)
      call cart2dirt(3,pa,pb,qcart,qdirt)

      q = qweyl + qdirt
      write(*,"(a,3f10.6)") " q -> ", q

      nocc = 1

      write(*,"(a)") " The reciprocal vector lengths: "
      write(unit=6,fmt="(e13.4)",advance="no") norm(pb(:,1))
      write(unit=6,fmt="(e13.4)",advance="no") norm(pb(:,2))
      write(unit=6,fmt="(e13.4)",advance="yes") norm(pb(:,3))

      call read_a_real(" Please input a radius -> ",radius)
!      radius = 0.001d0

      call read_two_integers(" Please input Nk, Nsample -> ",Nk,Nsample)
!      Nk = 30
!      Nsample = 100

      call get_wc_of_sphere(pa,pb,ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     q,radius,Nk,Nsample,iband,nocc,WC)

      call plot_wc_of_sphere("plotwc","wc")

      else if (cal_mode == 17) then
!##########################################
! Calculate Wannier center around a Weyl point
!##########################################

      call read_Weyl("xpt.dat",q,iband)

!      call read_integer_array(" Please input a k point (dim = 3) -> ",3,q)
!      call read_an_integer(" Please input iband -> ",iband)
      nocc = 1

      write(*,"(a)") " The reciprocal vector lengths: "
      write(unit=6,fmt="(e13.4)",advance="no") norm(pb(:,1))
      write(unit=6,fmt="(e13.4)",advance="no") norm(pb(:,2))
      write(unit=6,fmt="(e13.4)",advance="yes") norm(pb(:,3))

      call read_a_real(" Please input a radius -> ",radius)
!      radius = 0.001d0

      call read_two_integers(" Please input Nk, Nsample -> ",Nk,Nsample)
!      Nk = 30
!      Nsample = 100

      call get_wc_of_cylinder(pa,pb,ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
     &     q,radius,Nk,Nsample,iband,nocc,WC)

      call plot_wc_of_sphere("plotwc","wc")





      else if (cal_mode == 18) then
!##########################################
! Calculate Wannier center around a Weyl point
!##########################################

      call read_Weyl("xpt.dat",q,iband)

      write(*,"(a)") " The reciprocal vector lengths: "
      write(unit=6,fmt="(e13.4)",advance="no") norm(pb(:,1))
      write(unit=6,fmt="(e13.4)",advance="no") norm(pb(:,2))
      write(unit=6,fmt="(e13.4)",advance="yes") norm(pb(:,3))

!      call read_a_real(" Please input a radius -> ",radius)
!      read(*,*) radius
      radius = norm(pb(:,1)) / 100.0

!      call read_two_integers(" Please input a kmesh (dim = 2) -> ",kmesh(1),kmesh(2))
      qmesh = (/30, 30/)

!      call search_nodal(pa,pb,ntype,np,ppos,ns,p2s,s2p,p2a,s2a,&
!     &     degenercy,SRV,SIV,Mass,FORCE_CONSTANTS,&
!     &     q,radius,qmesh)


      else if (cal_mode == 19) then
!##########################################
! Calculate Wannier center around a Weyl point
!##########################################
      write(*,"(a)") "This is a test"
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
