Subroutine input_data

    use variables
    implicit none
    real(8) :: dummy
    integer :: iii

 !===================
 ! NES cross section
 !===================
    !... test particle header
    test_ch(1)  = "p"
    test_ch(2)  = "d"
    test_ch(3)  = "t"
    !test_ch(4)  = "He3"
    test_ch(5)  = "a"

    !... target particle header
    target_ch(1)  = "p"
    target_ch(2)  = "d"
    target_ch(3)  = "t"
    !target_ch(4)  = "He3"
    target_ch(5)  = "a"   
    !target_ch(11) = "B11"

    !... input cross section data
    if (target_switch/=11) then   ! not 11B

    open(1,file="../dat/sgm_"//trim(test_ch(beam_switch))//trim(target_ch(target_switch))//".dat",action="read")
    read(1,*) sgmmx
    allocate(Esdat(sgmmx),sgmdat(sgmmx))
    do iii=1,sgmmx
     read(1,*,end=111) Esdat(iii), sgmdat(iii)   ! injected particle energy [MeV], NES cross section [barns]
    end do
  111 continue
    close(1)

    end if


 !============================================
 ! fusion-produced particle energy spectrum
 !============================================
    !... header
    plasma_ch(1) = "DT"
    !plasma_ch(2) = "DD"
    !plasma_ch(3) = "DHe3"
    plasma_ch(4) = "pB"

    !... input energy spectrum data
    if (plasma_switch==1) then  !## DT
      do it=1,itmx
        open(1,file="../dat/"//trim(plasma_ch(1))//"/fe_"//trim(adjustl(TikeV_ch(it)))//"keV.dat",action="read")
        read(1,*)
        do iii=1,fEmx
         read(1,*) Efdat(iii), dummy,dummy, fEdat(iii,it), dummy, dummy, dummy   ! [MeV], [MeV-1]
         !check->OK  print '(10(1x,1pe11.4))', Efdat(iii), fEdat(iii,it)
        end do
        close(1)
      end do
  
    else if (plasma_switch==4) then  ! ## pB
      do it=1,itmx
        open(1,file="../dat/"//trim(plasma_ch(4))//"/fe_"//trim(adjustl(TikeV_ch(it)))//"keV.dat",action="read")
        read(1,*)
        do iii=1,fEmx
         read(1,*) Efdat(iii), dummy,dummy,dummy,dummy, fEdat(iii,it)   ! [MeV], [MeV-1]
        end do
        close(1)
      end do
    
    else
      print *, "CAUTION : check 'plasma_switch'"
      stop

    end if


 !============================================
 ! <sgmv>(E,T) data (for consider thermal thermal motion of field particle)
 !============================================
    !... for header
    write(Erec_min_ch,'(i4)') int(Erec_min*1d3)  ! [MeV]->[keV]

    if (sgmv_switch==1) then

    !====== for NES
      !... input data
      open(1,file="../dat/"//trim(plasma_ch(plasma_switch))//"/sgmv_NES_"//trim(test_ch(beam_switch))//trim(target_ch(target_switch))//"_log.dat",action="read")
      read(1,*)
      read(1,*)
      allocate(sgmvdat(iedat,itdat))
      do it=1,itdat
        do ie=1,iedat
          read(1,*) Tidat(it), ELdat(ie), sgmvdat(ie,it), dummy
          ! check OK ! print *, Tidat(it), ELdat(ie), sgmvdat(ie,it)
        end do
      end do
      close(1)

      !... bilinear interpolation of <sgmv>(E,T)
      do it=1,itmx
        do ie=1,iemx
          call bilinear (iedat,itdat,ELdat,Tidat,sgmvdat,EMeV(ie),TikeV(it),sgmvcms_nes(ie,it))
          ! check OK 20241205 ! print *, EMeV(ie),TikeV(it),sgmvcms_nes(ie,it)
        end do
      end do

    !====== for CLS
      !... input data
      open(1,file="../dat/"//trim(plasma_ch(plasma_switch))//"/sgmv_CLS_"//trim(test_ch(beam_switch))//trim(target_ch(target_switch))//"&
         &_Emin="//trim(adjustl(Erec_min_ch))//"keV.dat",action="read")
      read(1,*)
      read(1,*)
      allocate(sgmvdat3(iedat3,itdat3))
      do it=1,itdat3
        do ie=1,iedat3
          read(1,*) Tidat3(it), ELdat3(ie), sgmvdat3(ie,it), dummy
          ! check ! print *, Tidat3(it), ELdat3(ie), sgmvdat3(ie,it)
        end do
      end do
      close(1)

      !... bilinear interpolation of <sgmv>(E,T)
      do it=1,itmx
        do ie=1,iemx
          call bilinear (iedat3,itdat3,ELdat3,Tidat3,sgmvdat3,EMeV(ie),TikeV(it),sgmvcms_cls(ie,it))
          ! check ! print *, EMeV(ie),TikeV(it),sgmvcms_cls(ie,it)
        end do
      end do


    !====== for fusion
      !... input data
      open(1,file="../dat/"//trim(plasma_ch(plasma_switch))//"/sgmv.dat",action="read")
      read(1,*)
      read(1,*)
      allocate(sgmvdat2(iedat2,itdat2))
      do it=1,itdat2
        do ie=1,iedat2
          read(1,*) Tidat2(it), ELdat2(ie), sgmvdat2(ie,it), dummy
          ! check OK ! print *, Tidat2(it), ELdat2(ie), sgmvdat2(ie,it)
        end do
      end do
      close(1)

      !... bilinear interpolation of <sgmv>(E,T)
      do it=1,itmx
        do ie=1,iemx
          call bilinear (iedat2,itdat2,ELdat2,Tidat2,sgmvdat2,EMeV(ie),TikeV(it),sgmvcms_non(ie,it))
          ! check OK ! print *, EMeV(ie),TikeV(it),sgmvcms_non(ie,it)
        end do
      end do

      
      
    end if



End Subroutine input_data