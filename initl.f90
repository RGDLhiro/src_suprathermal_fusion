Subroutine initial

    use common
    use variables
    implicit none
    namelist/switch/beam_switch,target_switch,plasma_switch,&
                    fix_switch,rogcc_fix,pPa_fix,nicc_fix, Te_switch,sgmv_switch,&
                    Erec_min,thermal_cutoff_switch,cutoff_factor,cutoff_energy,recoil_cutoff,ir_diag,it_diag, pBcross_switch,&
                    sigmav_nes_factor,stpw_factor,ir_skip,it_skip


    !... read 'input.dat'
    open(9999,file="input.dat")
    read(9999,switch)


    !... set ion temperature [eV]
      if (plasma_switch==1) then     ! ## DT plasma
        TieV(1) =  1d3
        TieV(2) =  5d3
        TieV(3) =  10d3
        TieV(4) =  20d3
        TieV(5) =  30d3
        TieV(6) =  50d3
        TieV(7) =  100d3
        TieV(8) =  200d3
  
      else if (plasma_switch==4) then   ! ## pB plasma
        TieV(1) =  50d3
        TieV(2) =  75d3
        TieV(3) =  100d3
        TieV(4) =  125d3
        TieV(5) =  150d3
        TieV(6) =  175d3
        TieV(7) =  200d3
        TieV(8) =  250d3
      end if
  
    !... set electron temperature [eV]
      if (Te_switch==0) then
        TeeV = TieV
      else if (Te_switch==1) then
        TeeV = 0.5d0*TieV
      else if (Te_switch==2) then
        TeeV = 0.25d0*TieV
      else if (Te_switch==3) then
        TeeV = 0.1d0*TieV
      else if (Te_switch==4) then
        do it=1,itmx
          if (TieV(it)<=100d3) then
            TeeV(it) = TieV(it)
          else
            TeeV(it) = 100d3
          end if
        end do
      else if (Te_switch==5) then
        do it=1,itmx
          if (TieV(it)<=50d3) then
            TeeV(it) = TieV(it)
          else
            TeeV(it) = 50d3
          end if
        end do

      else if (Te_switch==6) then  ! same condition as Belloni's study (2021)
        TeeV = TieV
        TieV = 1d3

      end if

    ! [eV]->[keV]
      TikeV = TieV*1d-3
      TekeV = TeeV*1d-3

    !... fusion reactivity [s-1 cm-3]
      do it=1,itmx
       call pB_sgmv(TikeV(it),sgmv_thfus(it))
      end do

    !... thermalization cutoff energy [MeV]
      do ip=1,ipmx
        if (thermal_cutoff_switch(ip) == 0) then
          EMeVcut(:,ip) = TikeV(:)*cutoff_factor(ip)*1d-3   ! [keV]->[MeV]
        else if (thermal_cutoff_switch(ip) == 1) then
          EMeVcut(:,ip) = cutoff_energy(ip)
        end if
      end do

    !... header for file open
      do it=1,itmx
       write(TikeV_ch(it),'(i3)') int(TikeV(it))
       if (Te_switch==6) write(TikeV_ch(it),'(i3)') int(TekeV(it)) !! same condition as Belloni's study (2021)
      end do

    !... set test particle energy
    do ie=0,iemx
      EMeV(ie) = dEMeV*real(ie)
      !EMeV(ie) = 10.d0**(-2+3.3*dble(ie)/iemx)   !! log
      EeV(ie)  = EMeV(ie)*1.d6
    end do


End Subroutine initial

