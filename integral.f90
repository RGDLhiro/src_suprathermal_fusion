Subroutine integral

    use common
    use variables
    implicit none
    integer :: io2,io3,io6,  io13,io16
    integer :: ie0

    !... for output
    io2 = 20000 + 100*(ip-1) + it
    io3 = 30000 + 100*(ip-1) + it
    io6 = 60000 + it    ! P0

    io13 = 130000 + 100*(ip-1) + ir    ! dectime (concentration loop)
    io16 = 160000 + ir                 ! P0      (concentration loop)


    !... range
    range = 0d0
    do ie0=1,iemx
        do ie=1,ie0
            if (EMeV(ie)<EMeVcut(it,ip)) cycle  ! thermalization cutoff
            range(ie0) = range(ie0) + 0.5d0*(stpwMeVum_inv(ie,it)+stpwMeVum_inv(ie-1,it))*dEMeV
        end do
        if (ir==ir_diag) write(io2,'(10(1x,1pe11.4))') EMeV(ie0), range(ie0), range(ie0)*per_micro*centi*rogcc(it,ir)  ! [MeV],[um],[g/cm2]
    end do


    !... deceleration time [ps]
    dectime = 0d0
    do ie0=1,iemx
        do ie=1,ie0
            if (EMeV(ie)<EMeVcut(it,ip)) cycle  ! thermalization cutoff
            dectime(ie0) = dectime(ie0) + 0.5d0*(stpwMeVs_inv(ie,it)+stpwMeVs_inv(ie-1,it))*dEMeV
        end do
        if (ir==ir_diag) write(io3,'(10(1x,1pe11.4))') EMeV(ie0), dectime(ie0)*1d12   ! [s]->[ps]
        if (it==it_diag) write(io13,'(10(1x,1pe11.4))') EMeV(ie0), dectime(ie0)*1d12   ! [s]->[ps]
    end do



    !... probability P0 [-]
    if (ip==1) then   ! ES (NES or CLS)
      !==== NES ===============================
      P0nes_sum = 0d0
      do ie0=1,iemx
          do ie=1,ie0
              if (EMeV(ie)<EMeVcut(it,ip)) cycle  ! thermalization cutoff
              P0nes_sum(ie0) = P0nes_sum(ie0) + 0.5d0*(P0nes(ie)+P0nes(ie-1))*dEMeV
          end do
          !print *, ie, EMeV(ie), P0nes_sum(ie0)
          if (ir==ir_diag) write(io6,'(10(1x,1pe11.4))') EMeV(ie0), P0nes_sum(ie0)
          if (it==it_diag) write(io16,'(10(1x,1pe11.4))') EMeV(ie0), P0nes_sum(ie0)
      end do

      !==== CLS ===============================
      P0cls_sum = 0d0
      do ie0=1,iemx
          do ie=1,ie0
              if (EMeV(ie)<EMeVcut(it,ip)) cycle  ! thermalization cutoff
              P0cls_sum(ie0) = P0cls_sum(ie0) + 0.5d0*(P0cls(ie)+P0cls(ie-1))*dEMeV
          end do
          !print *, EMeV(ie), P0cls_sum(ie0)
          if (ir==ir_diag) write(io6+100,'(10(1x,1pe11.4))') EMeV(ie0), P0cls_sum(ie0)
          if (it==it_diag) write(io16+100,'(10(1x,1pe11.4))') EMeV(ie0), P0cls_sum(ie0)

      end do

      P0es_sum(:,1) = P0nes_sum(:)
      P0es_sum(:,2) = P0cls_sum(:)

    else
      !==== non-thermal fusion ===============================
      P0non_sum = 0d0
      do ie0=1,iemx
          do ie=1,ie0
              if (EMeV(ie)<EMeVcut(it,ip)) cycle  ! thermalization cutoff
              P0non_sum(ie0) = P0non_sum(ie0) + 0.5d0*(P0non(ie)+P0non(ie-1))*dEMeV
             ! print '(10(1x,1pe11.4))', P0non_sum(ie0), P0non(ie), P0non(ie-1)
          end do
          !print *, EMeV(ie), P0cls_sum(ie0)
          if (ir==ir_diag) write(io6+200,'(10(1x,1pe11.4))') EMeV(ie0), P0non_sum(ie0)
          if (it==it_diag) write(io16+200,'(10(1x,1pe11.4))') EMeV(ie0), P0non_sum(ie0)
          !print '(10(1x,1pe11.4))', P0non_sum(ie0), P0non(ie), P0non(ie-1)
      end do

    end if


End Subroutine integral