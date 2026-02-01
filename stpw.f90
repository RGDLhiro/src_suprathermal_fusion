Subroutine stopping_power

    use common
    use variables
    implicit none
    real(8) :: coefe, coefi   ! coefficient of stopping power
    real(8) :: dummy
    integer :: i
    integer :: io1, io11


    !... plasma
    aind = (3.d0/(pi4*necc(it,ir)))**c13
    TFerg= (3*h**3*necc(it,ir)*pi8i)**c23/(2*me)
    TFeV = TFerg/eVerg
    wpe = dsqrt(pi4*esu**2*necc(it,ir)/me)
    wpi = dsqrt(pi4*esu**2*nicc(it,ir)/miave)

    TeffeV = dsqrt(TeeV(it)**2+(c23*TFev)**2)
    vith   = dsqrt(8*everg*TieV(it)/(pi*miave))
    !veth   = dsqrt(8*everg*TeeV(it)/(pi*me))                              ! ignore degeneracy
    veth   = dsqrt(8*everg*dsqrt(TeeV(it)**2+(11*TFeV/25.d0)**2)/(pi*me))  ! consider degeneracy
    if (veth>c) veth = c   !*0.99d0    ! limit of paricle velocity (= speed of light)
    lmde(it) = 1.d0/dsqrt(pi4*esu**2*necc(it,ir)/(TeffeV*eVerg))       ! Debye length
    lmdi(it) = 1.d0/dsqrt(pi4*esu**2*( &
                necc(it,ir)/(TeffeV*eVerg) + zi2ave*nicc(it,ir)/(TieV(it)*eVerg)))
    !lmdii(it) = 1.d0/dsqrt(pi4*esu**2*(nicc(it,ir)/(TieV(it)*eVerg)))
    
  
  !============
  ! LOOP START
  !============
  
    do ie=1,iemx    ! energy loop
    
          vre  = dsqrt(vcms(ie)**2+veth**2)
          vri  = dsqrt(vcms(ie)**2+vith**2)
          xe   = (wpe*lmde(it)/vcms(ie))
          xi   = (wpi*lmdi(it)/vcms(ie))
          xe2  = (me*vcms(ie)**2)/(2*everg*Teffev)
          xi2  = (miave*vcms(ie)**2)/(2*everg*TieV(it))
    
         cole = 0.d0
         coli = 0.d0
         do i=0,9
          cole = cole + acol(i)*dlog(xe)**i
          coli = coli + acol(i)*dlog(xi)**i
         end do
    
         cole = dexp(cole)
         coli = dexp(coli)
    
         if(xe>10.d0) cole=0.d0
         if(xi>10.d0) coli=0.d0
    
         bmxe = dsqrt(aind**2+lmde(it)**2)    ! maximum impact parameter
         bmxi = dsqrt(aind**2+lmdi(it)**2)
    
         b0e  = ztest    *esu**2/(mreg*vre**2)
         b0i  = ztest*ziave*esu**2/(mrig*vri**2)
         bqe  = hbar/(2*mreg*vre)
         bqi  = hbar/(2*mrig*vri)
      
         bmne = dsqrt(b0e**2+bqe**2)    ! minimum impact parameter
         bmni = dsqrt(b0i**2+bqi**2)
    
         clge = 0.5d0*dlog(1.d0+(bmxe/bmne)**2) *clg_val    ! coulomb logarithm
         clgi = 0.5d0*dlog(1.d0+(bmxi/bmni)**2) *clg_val

         !print '("ele : ", 10(1x,1pe11.4))', aind, lmde(it), bmxe, bmne, clge
         !print '("ion : ", 10(1x,1pe11.4))', aind, lmdi(it), bmxi, bmni, clgi

    
         bise=(pih2/me*derf(dsqrt(xe2))-(dsqrt(xe2))*dexp(-xe2)/mreg)*clge      ! binary collision (small angle scattering)
         bisi=(pih2/miave*derf(dsqrt(xi2))-(dsqrt(xi2))*dexp(-xi2)/mrig)*clgi
         bile= pih2/mtest*derf(dsqrt(xe2))                                      ! binary collision (large angele scattering)
         bili= pih2/mtest*derf(dsqrt(xi2))
    
         cole= cole/me     ! collective plasma effects
         coli= coli/miave

         coefe = pi4*(ztest    *esu**2)**2*necc(it,ir)/vcms(ie)**2
         coefi = pi4*(ztest*ziave*esu**2)**2*nicc(it,ir)/vcms(ie)**2
        ! coefi = pi4*zi2ave*(ztest*esu**2)**2*nicc(it,ir)/vcms(ie)**2

         stpwe(1,it) = coefe * bise     ! binary small angle  [erg/cm]
         stpwi(1,it) = coefi * bisi 
         stpwe(2,it) = coefe * bile     ! binary large angle
         stpwi(2,it) = coefi * bili
         stpwe(3,it) = coefe * cole     ! collective
         stpwi(3,it) = coefi * coli 
         stpwe(0,it) = stpwe(1,it) + stpwe(2,it) + stpwe(3,it)   ! total for electron
         stpwi(0,it) = stpwi(1,it) + stpwi(2,it) + stpwi(3,it)   ! total for ion

         stpwe(:,it) = stpw_factor * stpwe(:,it)*ergMeV*1d-4     ! [erg/cm]->[MeV/um]
         stpwi(:,it) = stpw_factor * stpwi(:,it)*ergMeV*1d-4     ! [erg/cm]->[MeV/um]
    
         stpwergcm(1,it) = stpw_factor * coefe* (bise+bile+cole)  ! electron
         stpwergcm(2,it) = stpw_factor * coefi* (bisi+bili+coli)  ! ion
        ! stpwergcm(2,it) = pi4*zi2ave*(ztest*esu**2)**2*nicc(it,ir)/vcms(ie)**2* (bisi+bili+coli)  ! ion
         stpwergcm(0,it) = stpwergcm(1,it) + stpwergcm(2,it)   ! total [erg/cm]
    
        stpwMeVum(:,it) = stpwergcm(:,it) *ergMeV*1d-4     ! [erg/cm]->[MeV/um]
        stpwMeVgcm2(:,it) = stpwergcm(:,it) *ergMeV/rogcc(it,ir)  ! [erg/cm]->[MeV g-1 cm2]

        !... output
        if (ir==ir_diag) then
          io1 = 10000 + it
          if (ip==1) then  ! for fusion-produced particle
            write(io1,'(30(1x,1pe11.4))') EMeV(ie), (stpwi(i,it),i=0,3),(stpwe(i,it),i=0,3), (stpwMeVum(i,it),i=2,0,-1),&                ! [MeV/um] ion, ele, tot
              (stpwi(i,it)/stpwi(0,it)*100,i=1,3), (stpwe(i,it)/stpwe(0,it)*100,i=1,3), (stpwMeVum(i,it)/stpwMeVum(0,it)*100,i=2,1,-1),& ! percentage of total for each stpw [%]
              clgi, clge
            write(io1+1000,'(10(1x,1pe11.4))') EMeV(ie),(stpwMeVgcm2(i,it),i=2,0,-1)  ! [MeVcm2/g]
          else  ! for recoil
            write(io1+100,'(30(1x,1pe11.4))') EMeV(ie), (stpwi(i,it),i=0,3),(stpwe(i,it),i=0,3), (stpwMeVum(i,it),i=2,0,-1),&            ! [MeV/um] ion, ele, tot
              (stpwi(i,it)/stpwi(0,it)*100,i=1,3), (stpwe(i,it)/stpwe(0,it)*100,i=1,3), (stpwMeVum(i,it)/stpwMeVum(0,it)*100,i=2,1,-1),& ! percentage of total for each stpw [%]
              clgi, clge
            write(io1+1100,'(10(1x,1pe11.4))') EMeV(ie),(stpwMeVgcm2(i,it),i=2,0,-1)  ! [MeVcm2/g]
          end if
        end if

        if (it==it_diag) then
          io11 = 110000 + ir
          if (ip==1) then  ! for fusion-produced particle
            write(io11,'(10(1x,1pe11.4))') EMeV(ie),(stpwMeVgcm2(i,it),i=2,0,-1)  ! [MeVcm2/g]
          else  ! for recoil
            write(io11+100,'(10(1x,1pe11.4))') EMeV(ie),(stpwMeVgcm2(i,it),i=2,0,-1)  ! [MeVcm2/g]
          end if
        end if


        !-----------------------------------------------------------------
     
        !... for range
        stpwMeVum_inv(ie,it) = 1d0 / (stpwMeVum(0,it))   ! [um/MeV]

        !... for deceleration time
        stpwMeVs_inv(ie,it) = 1d0 / ( vcms(ie)*(stpwergcm(0,it)*ergMeV) )  ! [s/MeV]

        !... for probability  !---## calculate cross section ##---
        if (ip==1) then   ! Elastic Scattering (NES or CLS)

            !.. for NES
            call linear(sgmmx, Esdat, sgmdat, EMeV(ie), sgm_nes(ie))  
            sgm_nes(ie) = sgm_nes(ie)*barncm2  ! [barn]->[cm2]
            sgmvcms_nes_cold(ie,it) = vcms(ie)*sgm_nes(ie)
            if (sgmv_switch==0) then    ! target particle is rest
              P0nes(ie) = ntarget*sigmav_nes_factor*sgmvcms_nes_cold(ie,it) / (vcms(ie)*(stpwergcm(0,it)*ergMeV))   ! [/MeV]
              !print '(10(1x,1pe11.4))', P0non(ie), vcms(ie), ntarget, sgm_non, stpwergcm(0,it)
            else
              P0nes(ie) = ntarget*sigmav_nes_factor*sgmvcms_nes(ie,it)      / (vcms(ie)*(stpwergcm(0,it)*ergMeV))   ! [/MeV]
            end if

            !.. for CLS
            if (EMeV(ie)<Erec_min/dEratio_max) then    ! not contribute to non-thermal fusion
                sgm_cls(ie) = 0d0
            else
                myuC_min = 1d0 - Erec_min/EMeV(ie) * (1d0+mratio)**2d0/(2d0*mratio)
                thetaC_min = dacos(myuC_min)
                tan2 = (dtan(thetaC_min*0.5d0))**2d0
                sgm_cls(ie) = const/(vcms(ie)**4d0*tan2)   ! [cm2]
            end if
            sgmvcms_cls_cold(ie,it) = vcms(ie)*sgm_cls(ie)
            if (sgmv_switch==0) then    ! target particle is rest
              P0cls(ie) = ntarget*sgmvcms_cls_cold(ie,it) / (vcms(ie)*(stpwergcm(0,it)*ergMeV))   ! [/MeV]
              !print '(10(1x,1pe11.4))', P0non(ie), vcms(ie), ntarget, sgm_non, stpwergcm(0,it)
            else
              P0cls(ie) = ntarget*sgmvcms_cls(ie,it)      / (vcms(ie)*(stpwergcm(0,it)*ergMeV))   ! [/MeV]
            end if

            
        else if (ip==2) then ! non-thermal fusion

            Er = EMeV(ie)*1d3*(mtarget/(mtest+mtarget))   ! [keV] !!Assumed field particle is rest!! Er=(mf/(mt+mf))Et
            if (plasma_switch==1) then  ! ## DT
              call Bosch_cross(Er,sgm_non(ie),dummy,dummy,dummy)
              sgm_non(ie) = sgm_non(ie)*barncm2   ! [barn]->[cm2]
            else if (plasma_switch==4) then  ! ## pB
                    !sgm = sgmpBcm(Einit*1d-3) ! [cm2]
              call pB_cross(Er,sgm_Nevins,sgm_Tentori)   ! Er, Nevins, Tentori
              if (pBcross_switch==1) sgm_non(ie) = sgm_Nevins *barncm2  ! [barn]->[cm2]
              if (pBcross_switch==2) sgm_non(ie) = sgm_Tentori*barncm2  ! [barn]->[cm2]
            end if
            sgmvcms_non_cold(ie,it) = vcms(ie)*sgm_non(ie)
            if (sgmv_switch==0) then    ! target particle is rest
              P0non(ie) = ntarget*sgmvcms_non_cold(ie,it) / (vcms(ie)*(stpwergcm(0,it)*ergMeV))   ! [/MeV]
              !print '(10(1x,1pe11.4))', P0non(ie), vcms(ie), ntarget, sgm_non, stpwergcm(0,it)
            else
              P0non(ie) = ntarget*sgmvcms_non(ie,it)      / (vcms(ie)*(stpwergcm(0,it)*ergMeV))   ! [/MeV]
            end if
          
        end if
        !   if (mod(ie,10)==0d0) print '(1(1x,1I),10(1x,1pe11.4))', ie, EMeV(ie), vcms(ie), ntarget, sgm, stpwergcm(0,it), Pcls(ie)
        !  stop

    end do     ! ie loop end

    !============
    ! LOOP END
    !============
    
  

End Subroutine stopping_power