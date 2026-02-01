Subroutine recoil_spectrum

    use common 
    use variables
    implicit none
    integer :: ier   ! recoil energy loop index
    integer :: ie0   ! initial energy loop index

    real(8) :: integral   ! 
    real(8) :: check_integral

    real(8) :: weight2

    integer :: io5, io11,io15

    !... for output
    io5 = 50000 + it    ! cross section and energy spectrum

    io11 = 110000 + ir
    io15 = 150000 + ir
    


    !==== NES ===============================

    fErec(:,1) = 0d0
    integral = 0d0
    do ier=1,iemx   ! ## Erec loop ##
if (EMeV(ier)<EMeVcut(it,ip)*0.5d0) cycle    ! 0.5 * thermalization cutoff
     ! EMeV_rec = 0.5d0*(EMeV(ier)+EMeV(ier-1))
     ! if (EMeV_rec<Erec_min) cycle    ! cutoff : not contribute to non-thermal fusion

      
      EMeV_min = EMeV(ier)/dEratio_max
      do ie0=1,iemx  ! ## E0 loop ##
        if (EMeV(ie0)<EMeV_min) cycle   ! cut off ! not generate recoil    .or.EaMeV(ii)<Ecut(it)*1d-6
        dm = 0d0
        do ie=1,ie0    ! ## E loop ##
          if (EMeV(ie)<recoil_cutoff) cycle
          if (EMeV(ie)<EMeV_min) cycle  ! cut off ! not generate recoil  
          dm = dm + P0nes(ie)*(1d0/(dEratio_max*EMeV(ie)))
          !print *, ier,ie0,ie,dm
        end do
        call linear(fEmx, Efdat, fEdat(:,it), EMeV(ie0), fEfus(ie0))  ! spectrum
        fErec(ier,1) = fErec(ier,1) + fEfus(ie0)*dm
        !print *, ier,ie0,dm,fEfus(ie0)
      end do
           ! write(210+it,'(30(1x,1pe11.4))') EaMeV(ie), frecoil/check!fE(ie)*Nreact(ie)!frecoil
       integral = integral + fErec(ier,1)*dEMeV    ! for standadization
      ! if (ier==1) print *, "ier  P0nes  fE  integral"
      ! if (ier<=10) print '(1(1x,I5),10(1x,1pe11.4))', ier,P0nes(ier),fErec(ier,1),integral
    end do
! print *, "=======", integral
    check_integral = 0d0
    do ier=1,iemx ! Erec loop for standadization
if (EMeV(ier)<EMeVcut(it,ip)*0.5d0) cycle    ! 0.5 * thermalization cutoff
     ! EMeV_rec = 0.5d0*(EMeV(ier)+EMeV(ier-1))
     ! if (EMeV_rec<Erec_min) cycle    ! cutoff : not contribute to non-thermal fusion

      
     fErec(ier,1) = fErec(ier,1)/integral
    ! Rthfus = sgmv_thfus(it)*np(it,ir)*nB(it,ir)   ! [s-1 cm-3]
    ! Nthfus = Rthfus*dectime(ier)   ! [cm-3]
    ! if (Nthfus==0d0)  then
    !  fErec(ier,1) = 0d0
    ! else
    !  fErec(ier,1) = fErec(ier,1)/Nthfus 
    ! end if
     !print *, sgmv_thfus(it), Rthfus, Nthfus
     !stop

     !write(io5+100,'(30(1x,1pe11.4))') EMeV(ier), fErec(ier,1)
     check_integral = check_integral + fErec(ier,1)*dEMeV
     if (ir==ir_diag) write(io5+100,'(10(1x,1pe11.4))') EMeV(ier), fErec(ier,1), fErec(ier,1)*P0nes_sum(ier) 
     if (it==it_diag) write(io15+100,'(10(1x,1pe11.4))') EMeV(ier), fErec(ier,1), fErec(ier,1)*P0nes_sum(ier) 
    end do
    !write(210+it,*) standardize_const
    print '("NES spectrum check : ",1pe11.4)', check_integral



    !stop
  ! check = 0d0
  ! do ie=1,iemx   ! Ep loop
  !   write(210+it,'(30(1x,1pe11.4))') EaMeV(ie), frecoil(ie,it,ir)!fE(ie)*Nreact(ie)!frecoil
  !   check = check + frecoil(ie,it,ir)*dEMeV
  ! end do

 !fErec(:,1) = 1d0


    !==== CLS ===============================
    fErec(:,2) = 0d0
    integral = 0d0
    do ier=1,iemx    ! ## Erec loop ##

        EMeV_rec = 0.5d0*(EMeV(ier)+EMeV(ier-1))
        if (EMeV_rec<Erec_min) cycle    ! cutoff : not contribute to non-thermal fusion

        !fErec(ier,2) = 0d0

        do ie0=1,iemx   ! ## E0 loop ##

          if (EMeV(ie0)<(Erec_min/dEratio_max)) cycle    ! not contribute to non-thermal fusion
          if (EMeV(ie0)<(EMeV_rec/dEratio_max)) cycle    ! 'EMeV' is too small to generate the recoil particle with the energy of 'EMeV_rec'

          dm = 0d0

          do ie=1,ie0   ! ## E loop ##

            if (EMeV(ie)<recoil_cutoff) cycle
            !if (EMeV(ie)<EMeVcut(it,ip)) cycle    ! thermalization cutoff　こちらだと、myuC_minが-1より小さくなるのでダメ
            if (EMeV(ie)<(Erec_min/dEratio_max)) cycle   ! not contribute to non-thermal fusion

            EMeVav = 0.5d0*(EMeV(ie)+EMeV(ie-1))

            if (EMeVav<(EMeV_rec/dEratio_max)) cycle    ! 'EMeV' is too small to generate the recoil particle with the energy of 'EMeV_rec'


            !.. thetaC_min
            myuC_min = 1d0 - Erec_min/EMeVav * (1d0+mratio)**2d0/(2d0*mratio)
            thetaC_min = dacos(myuC_min)
            tan2 = (dtan(thetaC_min*0.5d0))**2d0
            !.. thetaC
            myuC = 1d0 - EMeV_rec/EMeVav * (1d0+mratio)**2d0/(2d0*mratio)
            thetaC = dacos(myuC)
            sin4 = (dsin(thetaC*0.5d0))**4d0
  
            weight = tan2/(sin4*dEratio_max*EMeVav)
            weight2 = 1/sin4
           ! write(io5,'(10(1x,1pe11.4))') EMeV(ie), 1d0/sin4

!print *, ier, ie0, ie, tan2, sin4, weight
!print *, EMeVav, myuC_min, myuC
!print *, Erec_min, EMeVav, mratio
            dm = dm + 0.5d0*dEMeV*(P0cls(ie)+P0cls(ie-1))*weight
!if (ier==100) print '(3(1x,1I),10(1x,1pe11.4))', ier, ie0, ie, dm, weight, myuC, thetaC, EMeV_rec, EMeVav, mratio
          end do
!stop
          !.. fusion produced particle energy spectrum
          call linear(fEmx, Efdat, fEdat(:,it), EMeV(ie0), fEfus(ie0))
          fErec(ier,2) = fErec(ier,2) + 0.5d0*dEMeV*dm*fEfus(ie0)
    !print '(2(1x,1I),10(1x,1pe11.4))', ier, ie0, dm, fE, fE(ier,2)

        end do
!stop
        !if (mod(ier,100)==0d0) 
        !print '(10(1x,1pe11.4))', EMeV_rec, fE(ier,2)
        integral = integral + fErec(ier,2)*dEMeV

    end do


    check_integral = 0d0
    do ier=1,iemx    ! ## Erec loop ## for output

        EMeV_rec = 0.5d0*(EMeV(ier)+EMeV(ier-1))
        if (EMeV_rec<Erec_min) cycle    ! cutoff : not contribute to non-thermal fusion    
        fErec(ier,2) = fErec(ier,2)/integral
        !Rthfus = sgmv_thfus(it)*np(it,ir)*nB(it,ir)   ! [s-1 cm-3]
        !Nthfus = Rthfus*dectime(ier)   ! [cm-3]
        !if (Nthfus==0d0)  then
        !  fErec(ier,2) = 0d0
        !else 
        !  fErec(ier,2) = fErec(ier,2)/Nthfus
        !end if
        check_integral = check_integral + fErec(ier,2)*dEMeV

        !if (ir==ir_diag) write(io5,'(10(1x,1pe11.4))') EMeV_rec, fEfus(ier), fErec(ier,1), fErec(ier,2), 0.5d0*(fErec(ier,1)+fErec(ier,2)),&
        !                                        fErec(ier,1)*P0nes_sum(ier), fErec(ier,2)*P0cls_sum(ier)
        if (ir==ir_diag) write(io5+200,'(10(1x,1pe11.4))') EMeV_rec, fErec(ier,2), fErec(ier,2)*P0cls_sum(ier) 
        if (it==it_diag) write(io15+200,'(10(1x,1pe11.4))') EMeV_rec, fErec(ier,2), fErec(ier,2)*P0cls_sum(ier) 

    end do
            print '("CLS spectrum check : ",1pe11.4)', check_integral
           ! print *

    !... output
   ! if (ir==ir_diag) then
   !   do ier=1,iemx    ! ## Erec loop ## for output
   !     EMeV_rec = 0.5d0*(EMeV(ier)+EMeV(ier-1))
   !     if (EMeV_rec<Erec_min) cycle    ! cutoff : not contribute to non-thermal fusion      
   !     write(io5,'(10(1x,1pe11.4))') EMeV_rec, fEfus(ier), fErec(ier,1), fErec(ier,2), 0.5d0*(fErec(ier,1)+fErec(ier,2)),&
   !          fErec(ier,1)*P0nes_sum(ier), fErec(ier,2)*P0cls_sum(ier)
!
   !   end do
   ! end if



End Subroutine recoil_spectrum