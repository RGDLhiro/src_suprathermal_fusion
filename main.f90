!*****************************************************
! Multiplication factor calculation
!  (number of non-thermal fusion per thermal fusion)
!   
!    + particle range
!    +          deceleration time
!    + stopping power
!    + NES/CLS probability
!    + recoil ion spectrum
!    + non-thermal fusion probability
! 
!  --- CGS unit
!  --- based on classical theory
!
!                          2024/11 ~ 2025/03 S.Hirose
!*****************************************************


Program main

    use common
    use variables
    implicit none
    integer :: irr

    call system_clock(time_begin, countpersec, countmax)  !## RUN-TIME

    call initial
    call input_data    ! NES cross section, energy spectrum

    call file_open

   ! do irr=1,8     ! density LOOP
   !   if (irr==1) nicc_fix = 1d21    !rogcc_fix = 1d0
   !   if (irr==2) nicc_fix = 1d22    !rogcc_fix = 10d0
   !   if (irr==3) nicc_fix = 1d23    !rogcc_fix = 100d0
   !   if (irr==4) nicc_fix = 1d24    !rogcc_fix = 500d0
   !   if (irr==5) nicc_fix = 1d25    !rogcc_fix = 1000d0
   !   if (irr==6) nicc_fix = 1d26    !rogcc_fix = 5000d0
   !   if (irr==7) nicc_fix = 1d27    !rogcc_fix = 10000d0
   !   if (irr==8) nicc_fix = 1d28    !rogcc_fix = 50000d0
   !   print '(1f8.1,1A)', rogcc_fix, " g/cm3"

    do ir=1,irmx   ! concentration in plasma LOOP
                    if (ir_skip>0 .and. ir/=ir_skip) cycle
                    print *
                    print *, "ir=",ir
      do it=1,itmx   ! plasma temperature LOOP
                    if (it_skip>0 .and. it/=it_skip) cycle
                    print *, "it=", it
        call set_plasma

        do ip=1,2   ! 1-> Pes, 2-> Pnon

          call set_particle

          call stopping_power
          call integral   ! calculate 'range', 'deceleration time', 'P0'
          if (ip==1) call recoil_spectrum

          call probability   ! calculate 'P'

        end do

        call probability_final  ! calculate 'Pnonthr' : non-thermal fusion per thermal fusion 

      end do

    end do

 ! end do  ! density loop end

    call final_output
    call file_close

    call system_clock(time_end)  !## RUN-TIME
    time_lapse = (time_end - time_begin) / countpersec
    write(6,*)
    if (time_lapse < 60) then
      write(6,*) "run-time", time_lapse, "sec"
    else
      write(6,*) "run-time", time_lapse/60, "min", mod(time_lapse,60), "sec"
    end if
    write(6,*)

End Program main