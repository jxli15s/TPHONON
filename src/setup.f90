!
!     %----------------------------%
!        setup some parameters
!     %----------------------------%
!
      subroutine setup_calculation(cal_mode, Freq_unit, Yscale, LorR)
      integer, intent(out) :: cal_mode, Freq_unit, LorR
      real*8, intent(out) :: Yscale

      real*8, parameter :: VaspToTHz = 15.633302d0
      real*8, parameter :: VaspToCm = 521.47083d0

      character(len=79) :: description(50) ! maximal 50 calcultion modes
      integer i, icounter, nmode
      character(len=4) :: ch

      icounter = 1
      description(icounter) = "band"
      icounter = icounter + 1
      description(icounter) = "dos"
      icounter = icounter + 1
      description(icounter) = "band + dos"
      icounter = icounter + 1
      description(icounter) = "band touching points"
      icounter = icounter + 1
      description(icounter) = "3D band around a K point"
      icounter = icounter + 1
      description(icounter) = "3D band around Qi point"
      icounter = icounter + 1
      description(icounter) = "1D band between Q0 and Q1"
      icounter = icounter + 1
      description(icounter) = "surface dos along path on surface BZ"
      icounter = icounter + 1
      description(icounter) = "surface band from slab geometry"
      icounter = icounter + 1
      description(icounter) = "compute projected Weyl point"
      icounter = icounter + 1
      description(icounter) = "compute  projected Weyl and Qi"
      icounter = icounter + 1
      description(icounter) = "surface dos at a given frequency"
      icounter = icounter + 1
      description(icounter) = "surface dos centered at a Weyl point"
      icounter = icounter + 1
      description(icounter) = "Berry curvature around a Weyl point"
!      icounter = icounter + 1
!      description(icounter) = "Berry phase along a close loop"
      icounter = icounter + 1
      description(icounter) = "Wannier center around a Weyl point"
      icounter = icounter + 1
      description(icounter) = "Wannier center around Qi"
      icounter = icounter + 1
      description(icounter) = "Wannier center of a nodal line"
      icounter = icounter + 1
      description(icounter) = "Search a nodal line"
      icounter = icounter + 1
      description(icounter) = "surface DOS along frequency"

      nmode = icounter
      do i = 1, nmode
      write(ch,"(i4)") i
      write(*,"(a)") " ["//trim(adjustl(ch))//"] "//trim(description(i))
      enddo

      write(unit=6,fmt="(a)",advance="no") &
     &    " Choose a calculation mode -> "
      read(*,*) cal_mode
      write(*,*)

      if (cal_mode < 1 .or. cal_mode > nmode) then
        write(*,"(a)") "Warning: Wrong calculation mode!!!"
        stop
      end if

      Freq_unit = 1
!      if (cal_mode == 1 .or. cal_mode == 2. &
!     &     .or. cal_mode == 3 .or. cal_mode == 4 &
!     &     .or. cal_mode == 5 .or. cal_mode == 6 &
!     &     .or. cal_mode == 61 .or. cal_mode == 8) then
!      write(*,"(a)") "*****************************************************"
!      write(*,"(a)") " [1] THz"
!      write(*,"(a)") " [2] cm^-1"
!      write(unit=6,fmt="(a)",advance="no") &
!     &    " Choose a unit for frequence -> "
!      read(*,*) Freq_unit
!      write(*,*)
!      end if

      if (Freq_unit == 1) then
        Yscale = VaspToTHz
      else
        Yscale = VaspToCm
      end if

      LorR = 1
      if (cal_mode == 8 .or. cal_mode == 9 &
     &     .or. cal_mode == 12 .or. cal_mode == 13) then
      write(*,"(a)") " [1] left surface"
      write(*,"(a)") " [2] right surface"
      write(unit=6,fmt="(a)",advance="no") " Choose a surface -> "
      read(*,*) LorR
      write(*,*)
      end if

      if (LorR == 1) then
        LorR = -1
      else
        LorR = 1
      end if

      end subroutine

!
!     %----------------------------%
!        write freq unit
!     %----------------------------%
!
      subroutine write_Freq_unit(Freq_unit)
      integer, intent(in) :: Freq_unit
      if (Freq_unit == 1) then
        write(*,*) " (THz)"
      else
        write(*,*) " (cm^-1)"
      end if
      end subroutine


