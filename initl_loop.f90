Subroutine set_plasma

    use common
    use variables
    implicit none


    !... initialize
    p_fraction = 0d0
    d_fraction = 0d0
    t_fraction = 0d0
    He3_fraction = 0d0
    B_fraction = 0d0

    !... set plasma
      if (plasma_switch==1) then    ! ## DT
        d_fraction = 0.4d0+0.1d0*ir
        t_fraction = 1d0 - d_fraction
      else if (plasma_switch==4) then  ! ## pB
        p_fraction = 0.4d0+0.1d0*ir
        B_fraction = 1d0 - p_fraction
      else
        print *, "CAUTION : check 'plasma_switch'"
        stop
      end if
 
    ziave = (Zp * p_fraction) + (Zd * d_fraction) + (Zt * t_fraction)&
          + (ZHe3 * He3_fraction) + (ZB * B_fraction)  ! [-]
    zi2ave = (Zp*Zp * p_fraction) + (Zd*Zd * d_fraction) + (Zt*Zt * t_fraction)&
          + (ZHe3*ZHe3 * He3_fraction) + (ZB*ZB * B_fraction)  ! [-]
    miave = (mp * p_fraction) + (md * d_fraction) + (mt * t_fraction)&
          + (mHe3 * He3_fraction) + (mB * B_fraction) ! [g]
    

    if (fix_switch==0) then   ! ## fix mass density ##
  
        rogcc(it,ir) = rogcc_fix    ! mass density [g/cm3]
        nicc(it,ir) = rogcc(it,ir)/miave
        necc(it,ir) = nicc(it,ir)*ziave
        np(it,ir)   = nicc(it,ir) * p_fraction
        nd(it,ir)   = nicc(it,ir) * d_fraction
        nt(it,ir)   = nicc(it,ir) * t_fraction
        nHe3(it,ir) = nicc(it,ir) * He3_fraction
        nB(it,ir)   = nicc(it,ir) * B_fraction
        pPa(it,ir) = (nicc(it,ir)*TieV(it) + necc(it,ir)*TeeV(it))*1d6*eVJ   ! pressure [Pa]
  
    else if (fix_switch==1) then   ! ## fix total pressure ##

        pPa(it,ir)  = pPa_fix !1.28d19 !4.5d19   ! pressure [Pa]
        nicc(it,ir) = pPa(it,ir)*10d0 / (eVerg*TieV(it) + ziave*eVerg*TeeV(it))  ! 10d0 : [Pa]->[Ba]
        necc(it,ir) = nicc(it,ir)*ziave
        np(it,ir) = nicc(it,ir)*p_fraction
        nd(it,ir) = nicc(it,ir)*d_fraction
        nt(it,ir) = nicc(it,ir)*t_fraction
        nHe3(it,ir) = nicc(it,ir)*He3_fraction
        nB(it,ir) = nicc(it,ir)*B_fraction
        rogcc(it,ir) = miave*nicc(it,ir) + me*necc(it,ir)

    else if (fix_switch==2) then  ! ## fix ion number density ##

        nicc(it,ir) = nicc_fix      ! ion number density [cm-3]
        necc(it,ir) = nicc(it,ir)*ziave
        np(it,ir)   = nicc(it,ir) * p_fraction
        nd(it,ir)   = nicc(it,ir) * d_fraction
        nt(it,ir)   = nicc(it,ir) * t_fraction
        nHe3(it,ir) = nicc(it,ir) * He3_fraction
        nB(it,ir)   = nicc(it,ir) * B_fraction
        pPa(it,ir) = (nicc(it,ir)*TieV(it) + necc(it,ir)*TeeV(it))*1d6*eVJ   ! pressure [Pa]
        rogcc(it,ir) = miave*nicc(it,ir) + me*necc(it,ir)
  
    end if


End Subroutine set_plasma



Subroutine set_particle

    use common
    use variables
    implicit none


    !==== test particle ===============================

    !... charge and mass
    if (ip==1) itest = beam_switch     ! fusion-produced particle   ex) DT-> alpha,  pB-> alpha
    if (ip==2) itest = target_switch   ! recoil particle            ex) DT-> d or t, pB-> proton

    if (itest==1) then  !## proton ##
      Ztest = Zp
      mtest = mp
    else if (itest==2) then  !## deuteron ##
      Ztest = Zd
      mtest = md
    else if (itest==3) then  !## triton ##
      Ztest = Zt
      mtest = mt
    else if (itest==4) then  !## helium3 ##
      Ztest = ZHe3
      mtest = mHe3 
    else if (itest==5) then  !## alpha ##
      Ztest = Za
      mtest = ma
    else if (itest==11) then  !## 11B ##
      Ztest = ZB
      mtest = mB     
    else 
      print *, "CAUTION : check 'beam_switch'"
      stop
    end if

    !... set test particle velocity
    do ie=0,iemx
      vcms(ie) = dsqrt(2*EeV(ie)*eVerg/mtest)  ! [cm/s]
        ! check->OK ! if (mod(ie,100)==0d0) write(6,'(1(1x,I5),10(1x,1pe10.3))') ie, EMeV(ie),EeV(ie),vcms(ie)
    end do


    !==== target particle ===============================

    !... charge and mass
    if (ip==1) then        ! target particle for NES or CLS   ex) DT-> d or t, pB-> proton
        itarget = target_switch   

    else if (ip==2) then   ! target particle for non-thermal fusion   ex) DT-> t or d, pB-> 11B
        if (plasma_switch==1) then   ! ## DT
           if (target_switch==2) itarget = 3
           if (target_switch==3) itarget = 2
        else if (plasma_switch==4) then  ! ## pB
           if (target_switch==1)  itarget = 11   
           if (target_switch==11) itarget = 1   
        end if 
    end if

    if (itarget==1) then  !## proton ##
      Ztarget  = Zp
      mtarget = mp
      ntarget = np(it,ir)
    else if (itarget==2) then  !## deuteron ##
      Ztarget  = Zd
      mtarget = md
      ntarget = nd(it,ir)
    else if (itarget==3) then  !## triton ##
      Ztarget  = Zt
      mtarget = mt
      ntarget = nt(it,ir)
    else if (itarget==4) then  !## helium3 ##
      Ztarget  = ZHe3
      mtarget = mHe3 
      ntarget = nHe3(it,ir)
    else if (itarget==11) then  !## 11B ##
      Ztarget  = ZB
      mtarget = mB
      ntarget = nB(it,ir)
    end if

    !====================================================


    !... for stopping power
    mreg = mtest*me/(mtest+me)         ! (test particle-electron) reduced mass [g]
    mrig = mtest*miave/(mtest+miave)   ! (test particle-ion     ) reduced mass [g]

    !... for NES or CLS
    mrg = mtest*mtarget/(mtest+mtarget)  ! (test particle-target particle) reduced mass [g]

    mratio = mtarget / mtest
    dEratio_max = 4d0*mratio/(1d0+mratio)**2    ! ex) (a->p) : 0.64
    const = 4d0*pi*(ztest*ztarget*esu**2d0/(2d0*mrg))**2d0   ! constant for CLS ! = 2*1.87d11 -> OK


End Subroutine set_particle
