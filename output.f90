Subroutine file_open

    use variables
    implicit none
    integer :: io1,io2,io3,io4,io5,io6,io7,io8, io11,io13,io15,io16


    !... header
      write(ir_ch,'(i3)') int((0.4d0+0.1d0*ir_diag)*100d0)   ! [%]
      if (plasma_switch==1) then    ! ## DT
        fraction_ch = "fd"
      else if (plasma_switch==4) then  ! ## pB
        fraction_ch = "fp"
      end if

      is_ch(1) = "NES"
      is_ch(2) = "CLS"
      is_ch(3) = "NES+CLS"
      ip_ch(1) = "ES"
      ip_ch(2) = "non"
  



    do it=1,itmx   ! plasma temperature LOOP

        if (it_skip>0 .and. it/=it_skip) cycle

        !... 1. stopping power
        !.. stopping power [MeV/um]
        io1 = 10000 + it
        open(io1,file="../out/1_stpw_test_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
        write(io1,'(30(1x,A11))') "E[MeV]","toti","bisi","bili","coli","tote","bise","bile","cole","i[MeV/um]","e[MeV/um]","tot[MeV/um]",&
                                  "bisi[%]","bili[%]","coli[%]","bise[%]","bile[%]","cole[%]","i[%]","e[%]","clgi[-]","clge[-]"
        open(io1+100,file="../out/1_stpw_recoil_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
        write(io1+100,'(30(1x,A11))') "E[MeV]","toti","bisi","bili","coli","tote","bise","bile","cole","i[MeV/um]","e[MeV/um]","tot[MeV/um]",&
                                  "bisi[%]","bili[%]","coli[%]","bise[%]","bile[%]","cole[%]","i[%]","e[%]","clgi[-]","clge[-]"
        
        !.. mass stopping power [MeVcm2/g]
        io1 = io1 + 1000
        open(io1,file="../out/1_mass_stpw_test_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
        write(io1,'(10(1x,A11))') "E[MeV]","i[MeVcm2/g]","e[MeVcm2/g]","t[MeVcm2/g]"
        open(io1+100,file="../out/1_mass_stpw_recoil_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
        write(io1+100,'(10(1x,A11))') "E[MeV]","i[MeVcm2/g]","e[MeVcm2/g]","t[MeVcm2/g]"

        !... 2. range
        io2 = 20000 + it
        open(io2,file="../out/2_range_test_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
        write(io2,'(10(1x,A11))') "E[MeV]","[um]","[g/cm2]"
        open(io2+100,file="../out/2_range_recoil_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
        write(io2+100,'(10(1x,A11))') "E[MeV]","[um]","[g/cm2]"    
    
     !   open(82,file="../"//trim(plasma_ch)//"/"//trim(adjustl(beam_ch))//"/range_tecplot_"//trim(adjustl(ro_ch))//&
     !   &"gcc_"//trim(fraction_ch)//".dat")
     !  write(82,*)"variables= E,T,range"
     !  write(82,*) "zone I=",100+1,", J=",itmx,", F=point"
  
        !... 3. deceleration time
        io3 = 30000 + it
        open(io3,file="../out/3_dectime_test_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
        write(io3,'(10(1x,A11))') "E0[MeV]","tau[ps]"
        open(io3+100,file="../out/3_dectime_recoil_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
        write(io3+100,'(10(1x,A11))') "E0[MeV]","tau[ps]"
  
        !... 5. energy spectrum
        io5 = 50000 + it
        !open(io5   ,file="../out/5_energy_spectrum_Ti="//trim(adjustl(TikeV_ch(it)))//"keV_Erecmin="//trim(adjustl(Erec_min_ch))//"keV.dat")
        !write(io5,'(10(1x,A11))') "E[MeV]", "ftest", "fnes", "fcls", "ftot","f*Pnes","f*Pcls"
        open(io5,file="../out/5_fEtest_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
         write(io5,'(10(1x,A11))') "E[MeV]", "f[MeV-1]"
        open(io5+100   ,file="../out/5_fEnes_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
         write(io5+100,'(10(1x,A11))') "E[MeV]", "fnes[MeV-1]", "f*Pnes"
        open(io5+200   ,file="../out/5_fEcls_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
         write(io5+200,'(10(1x,A11))') "E[MeV]", "fcls[MeV-1]", "f*Pcls"
   
        !... 6. P0 : NES/CLS/non-thermal fusion probability of one particle produced at energy 'E0'
        io6 = 60000 + it
        open(io6   ,file="../out/6_P0nes_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
         write(io6,   '(10(1x,A11))') "E0[MeV]", "P0nes[-]"
        open(io6+100,file="../out/6_P0cls_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
         write(io6+100,'(10(1x,A11))') "E0[MeV]", "P0cls[-]"
        open(io6+200,file="../out/6_P0non_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it)))//"keV.dat")
         write(io6+200,'(10(1x,A11))') "E0[MeV]", "P0non[-]"
    end do

    do ir=1,irmx    ! concentration loop

        if (ir_skip>0 .and. ir/=ir_skip) cycle
        write(ir_ch,'(i3)') int((0.4d0+0.1d0*ir)*100d0)   ! [%]

        !... 11. stopping power
        !.. mass stopping power [MeVcm2/g]
        io11 = 110000 + ir
        open(io11,file="../out/11_mass_stpw_test_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
        write(io11,'(10(1x,A11))') "E[MeV]","i[MeVcm2/g]","e[MeVcm2/g]","t[MeVcm2/g]"
        open(io11+100,file="../out/11_mass_stpw_recoil_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
        write(io11+100,'(10(1x,A11))') "E[MeV]","i[MeVcm2/g]","e[MeVcm2/g]","t[MeVcm2/g]"

        !... 13. concentration analysis
        io13 = 130000 + ir
        open(io13,file="../out/13_dectime_test_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
         write(io13,'(10(1x,A11))') "E0[MeV]","tau[ps]"
        open(io13+100,file="../out/13_dectime_recoil_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
         write(io13+100,'(10(1x,A11))') "E0[MeV]","tau[ps]"

        !... 15. energy spectrum
        io15 = 150000 + ir
        open(io15,file="../out/15_fEtest_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
         write(io15,'(10(1x,A11))') "E[MeV]", "f[MeV-1]"
        open(io15+100   ,file="../out/15_fEnes_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
         write(io15+100,'(10(1x,A11))') "E[MeV]", "fnes[MeV-1]", "f*Pnes"
        open(io15+200   ,file="../out/15_fEcls_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
         write(io15+200,'(10(1x,A11))') "E[MeV]", "fcls[MeV-1]", "f*Pcls"

        !... 16. P0
        io16 = 160000 + ir
        open(io16,file="../out/16_P0nes_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
         write(io16,'(10(1x,A11))') "E0[MeV]","P0nes[ps]"
        open(io16+100,file="../out/16_P0cls_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
         write(io16+100,'(10(1x,A11))') "E0[MeV]","P0cls[ps]"
        open(io16+200,file="../out/16_P0non_"//trim(fraction_ch)//"="//trim(ir_ch)//"%_"//trim(adjustl(TikeV_ch(it_diag)))//"keV.dat")
         write(io16+200,'(10(1x,A11))') "E0[MeV]","P0non[ps]"

    end do


    open(999,file="../out/0_aaresult.dat")
    write(999,'(20(1x,1A11))') "Ti[keV]","Te[keV]","fp[-]","n1[cm-3]","n2[cm-3]","ni[cm-3]","ne[cm-3]","rho[g/cm3]","pt[Pa]",&
                               "Pnes[-]","Pnon[-]","Pnonthr[-]","Pcls[-]","Pnon[-]","Pnonthr[-]"

    open(9,file="../out/debug.dat")

End Subroutine file_open


Subroutine output

    use variables
    implicit none
    integer :: io1,io2,io3,io4,io5,io6,io7,io8


End Subroutine output


Subroutine final_output

    use common
    use variables
    implicit none
    real(8) :: x_fraction, n1, n2
    integer :: io4, io7,io8

    !... output <sgmv>
    open(101,file="../out/0_sgmv_cm3s-1_check_NES.dat")
     write(101,'(10(1x,A11))') "E[MeV]","cold",(trim(TikeV_ch(it))//"keV", it=1,itmx)
    open(102,file="../out/0_sgmv_cm3s-1_check_CLS.dat")
     write(102,'(10(1x,A11))') "E[MeV]","cold",(trim(TikeV_ch(it))//"keV", it=1,itmx)
    open(103,file="../out/0_sgmv_cm3s-1_check_non.dat")
     write(103,'(10(1x,A11))') "E[MeV]","cold",(trim(TikeV_ch(it))//"keV", it=1,itmx)
   
    do ie=1,iemx
      write(101,'(10(1x,1pe11.4))') EMeV(ie), sgmvcms_nes_cold(ie,1), (sgmvcms_nes(ie,it), it=1,itmx)
      write(102,'(10(1x,1pe11.4))') EMeV(ie), sgmvcms_cls_cold(ie,1), (sgmvcms_cls(ie,it), it=1,itmx)
      write(103,'(10(1x,1pe11.4))') EMeV(ie), sgmvcms_non_cold(ie,1), (sgmvcms_non(ie,it), it=1,itmx)
    end do
    close(101)
    close(102)
    close(103)


    !... 4. cross section
    io4 = 40000
    open(io4,file="../out/4_cross_section_Erecmin="//trim(adjustl(Erec_min_ch))//"keV.dat")
    write(io4,'(10(1x,A11))') "E[MeV]","NES[b]","CLS[b]","non[b]"
    !write(io4,'(10(1x,A11))') "E[MeV]","NES[b]","fus[b]","CLS[b]", (trim(TikeV_ch(it))//"keV", it=1,itmx)
    do ie=0,iemx
        write(io4,'(10(1x,1pe11.4))') EMeV(ie), sgm_nes(ie)*cm2barn, sgm_cls(ie)*cm2barn, sgm_non(ie)*cm2barn
    end do
    close(io4)

    !... 8. non-thermal fusion probability per thermal fuison

    !.. it loop が内側
    io8 = 80000
    open(io8,file="../out/0_result_Tiloop.dat")
    write(io8,'(20(1x,1A11))') "Ti[keV]","Te[keV]","fp[-]","n1[cm-3]","n2[cm-3]","ni[cm-3]","ne[cm-3]","rho[g/cm3]","pt[Pa]",&
                               "Pnes[-]","Pnon[-]","Pnonthr[-]","Pcls[-]","Pnon[-]","Pnonthr[-]","Gnes+cls"
    do ir=1,irmx

        x_fraction = 0.4d0+0.1d0*ir
        do it=1,itmx
            
            if (plasma_switch==1) then  ! DT
                n1 = nd(it,ir)
                n2 = nt(it,ir)  
            else if (plasma_switch==4) then  ! pB
                n1 = np(it,ir)
                n2 = nB(it,ir)  
            end if
      
            write(io8,'(20(1x,1pe11.4))') TikeV(it),TekeV(it),x_fraction,n1,n2,nicc(it,ir),necc(it,ir),rogcc(it,ir),pPa(it,ir),&
                                          ((P(1,is,it,ir), P(2,is,it,ir), Pnonthr(it,ir,is)),is=1,ismx),Pnonthr(it,ir,1)+Pnonthr(it,ir,2)  ! is= 1-> NES, 2->CLS 
        end do
        write(io8,*)
    end do
    close(io8)

    !.. ir loop が内側
    io8 = 80000
    open(io8,file="../out/0_result_fraction_loop.dat")
    write(io8,'(20(1x,1A11))') "Ti[keV]","Te[keV]","fp[-]","n1[cm-3]","n2[cm-3]","ni[cm-3]","ne[cm-3]","rho[g/cm3]","pt[Pa]",&
                               "Pnes[-]","Pnon[-]","Pnonthr[-]","Pcls[-]","Pnon[-]","Pnonthr[-]","Gnes+cls"
    do it=1,itmx

        do ir=1,irmx
            x_fraction = 0.4d0+0.1d0*ir
            
            if (plasma_switch==1) then  ! DT
                n1 = nd(it,ir)
                n2 = nt(it,ir)  
            else if (plasma_switch==4) then  ! pB
                n1 = np(it,ir)
                n2 = nB(it,ir)  
            end if
      
            write(io8,'(20(1x,1pe11.4))') TikeV(it),TekeV(it),x_fraction,n1,n2,nicc(it,ir),necc(it,ir),rogcc(it,ir),pPa(it,ir),&
                                          ((P(1,is,it,ir), P(2,is,it,ir), Pnonthr(it,ir,is)),is=1,ismx),Pnonthr(it,ir,1)+Pnonthr(it,ir,2)  ! is= 1-> NES, 2->CLS 
        end do
        write(io8,*)
    end do
    close(io8)


    !... 7. P  : NES/CLS/non-thermal fusion probability (integral(f*P0))
    do is=1,ismx  ! NES or CLS
        do ip=1,2   ! Pes or Pnon
            io7 = 70000
            open(io7,file="../out/7_P"//trim(is_ch(is))//"_"//trim(ip_ch(ip))//"_tecplot.dat")
            write(io7,*) "variables= Ti,fp,nonthr"
            write(io7,*) "zone I=",itmx,", J=",irmx,", F=point"

            do ir=1,irmx
              x_fraction = 0.4d0+0.1d0*ir
              do it=1,itmx
                  write(io7,'(10(1x,1pe11.4))') TikeV(it), x_fraction, P(ip,is,it,ir)*100d0  ! [%] 
              end do
            end do

            close(io7)
        end do
    end do
  
  

    !... 8. non-thermal fusion probability per thermal fuison
    io8 = 80000 + 1000
    Pnonthr(:,:,3) = Pnonthr(:,:,1) + Pnonthr(:,:,2)
    do is=1,ismx+1  ! 1-> NES, 2-> CLS, 3-> NES+CLS 
        open(io8,file="../out/8_Pnonthr_"//trim(is_ch(is))//"_tecplot.dat")
        write(io8,*) "variables= Ti,fp,nonthr"
        write(io8,*) "zone I=",itmx,", J=",irmx,", F=point"
        do ir=1,irmx
          x_fraction = 0.4d0+0.1d0*ir
          do it=1,itmx
              write(io8,'(10(1x,1pe11.4))') TikeV(it), x_fraction, Pnonthr(it,ir,is)*100d0  ! [%] 
          end do
        end do
        close(io8)
    end do    


End Subroutine final_output


Subroutine file_close

    implicit none
    !close(io1)
    close(9)
    close(999)




End Subroutine file_close