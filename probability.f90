Subroutine probability

    use variables
    implicit none
    integer :: io5


    !... for output
    io5 = 50000 + it    ! cross section and energy spectrum


!    if (ip==1) then    !... ES
!        
!        !.. energy spectrum of thermal fusion-produced particle
!        do ie=1,iemx
!            call linear(fEmx, Efdat, fEdat(:,it), EMeV(ie), fEfus(ie))
!            if (ir==ir_diag) write(io5,'(10(1x,1pe11.4))') EMeV(ie), fEfus(ie) 
!        end do
!    
!        !==== NES ===============================
!        !P(ip,1,it,ir) = 0d0
!        do ie=1,iemx
!            if (EMeV(ie)<EMeVcut(it)) cycle  ! thermalization cutoff
!            P(ip,1,it,ir) = P(ip,1,it,ir) + P0nes_sum(ie)*fEfus(ie)*dEMeV
!        end do
!    
!        !==== CLS ===============================
!        !P(ip,2,it,ir) = 0d0
!        do ie=1,iemx
!            if (EMeV(ie)<EMeVcut(it)) cycle  ! thermalization cutoff
!            P(ip,2,it,ir) = P(ip,2,it,ir) + P0cls_sum(ie)*fEfus(ie)*dEMeV
!        end do
!    
!    else   !... non-thermal fusion
!        !==== NES ===============================
!        !P(ip,1,it,ir) = 0d0
!        do ie=1,iemx
!            if (EMeV(ie)<EMeVcut(it)) cycle  ! thermalization cutoff
!            P(ip,1,it,ir) = P(ip,1,it,ir) + P0non_sum(ie)*fErec(ie,1)*dEMeV
!                    write(9,'(10(1x,1pe11.4))') EMeV(ie),P(ip,1,it,ir), P0non_sum(ie), fErec(ie,1)
!        end do
!    
!        !==== CLS ===============================
!        !P(ip,2,it,ir) = 0d0
!        do ie=1,iemx
!            if (EMeV(ie)<EMeVcut(it)) cycle  ! thermalization cutoff
!            P(ip,2,it,ir) = P(ip,2,it,ir) + P0non_sum(ie)*fErec(ie,2)*dEMeV
!            !print '(10(1x,1pe11.4))', P(ip,2,it,ir), P0non_sum(ie), fErec(ie,2)
!        end do
    
    if (ip==1) then     ! ## Elastic Scattering

        !.. energy spectrum of thermal fusion-produced particle
        do ie=1,iemx
            call linear(fEmx, Efdat, fEdat(:,it), EMeV(ie), fEfus(ie))
            if (ir==ir_diag) write(io5,'(10(1x,1pe11.4))') EMeV(ie), fEfus(ie) 
        end do

        do is=1,2    ! 1-> NES, 2-> CLS
            do ie=1,iemx
                if (EMeV(ie)<EMeVcut(it,ip)) cycle  ! thermalization cutoff
                P(ip,is,it,ir) = P(ip,is,it,ir) + P0es_sum(ie,is)*fEfus(ie)*dEMeV
            end do
        end do    

    else    ! ## non-thermal fusion

        do is=1,2    ! 1-> NES, 2-> CLS
            do ie=1,iemx
                if (EMeV(ie)<EMeVcut(it,ip)) cycle  ! thermalization cutoff
                P(ip,is,it,ir) = P(ip,is,it,ir) + P0non_sum(ie)*fErec(ie,is)*dEMeV
            end do
        end do    

    end if

    
End Subroutine probability


Subroutine probability_final

    use variables
    implicit none

    if (plasma_switch==1) then   ! ## DT
        Pnonthr(it,ir,1) = P(1,1,it,ir)*P(2,1,it,ir)   ! for NES [-]
        Pnonthr(it,ir,2) = P(1,2,it,ir)*P(2,2,it,ir)   ! for CLS [-]
    else if (plasma_switch==4) then  ! ## pB
        Pnonthr(it,ir,1) = 3d0*P(1,1,it,ir)*P(2,1,it,ir)   ! for NES [-]  three alpha particles are produced per fusion reaction
        Pnonthr(it,ir,2) = 3d0*P(1,2,it,ir)*P(2,2,it,ir)   ! for CLS [-]
    end if

    print *, "          Pes        Pnon       Pnon/thr"
    print '("NES : ",10(1x,1pe11.4))', P(1,1,it,ir), P(2,1,it,ir), Pnonthr(it,ir,1)
    print '("CLS : ",10(1x,1pe11.4))', P(1,2,it,ir), P(2,2,it,ir), Pnonthr(it,ir,2)
    print '("NES+CLS :                     ",10(1x,1pe11.4))', Pnonthr(it,ir,1)+Pnonthr(it,ir,2)

    write(999,'(20(1x,1pe11.4))') TikeV(it),TekeV(it),0.4d0+0.1d0*ir,np(it,ir),nB(it,ir),nicc(it,ir),necc(it,ir),rogcc(it,ir),pPa(it,ir),&
      ((P(1,is,it,ir), P(2,is,it,ir), Pnonthr(it,ir,is)),is=1,ismx)  ! is= 1-> NES, 2->CLS 


End Subroutine probability_final