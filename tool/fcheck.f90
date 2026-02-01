Program main

    use common
    implicit none
    real(8) :: myuC_min     ! scattering angle cosine in C.M. system [-]  (minimum for non-thermal fusion)
    real(8) :: thetaC_min   ! scattering angle in C.M. system [rad]
    real(8) :: tan2         ! tan(thetaC_min/2)**2
    real(8) :: Erec_min
    real(8) :: EaMeV
    real(8) :: mratio

    real(8) :: myuC     ! scattering angle cosine in C.M. system [-]
    real(8) :: thetaC   ! scattering angle in C.M. system [rad]
    real(8) :: sin4     ! sin(thetaC/2)**4

    real(8) :: weight     ! weight for recoil generation
    real(8) :: dm
    real(8) ::dEratio_max

    integer,parameter :: imx = 101
    real(8) ::dthetaC, dEp
    real(8) :: Ep
    integer :: i

    open(1,file="./test_out.dat")
    write(1,'(10(1x,A11))') "theta", "weight"

    dm = 0d0
    EaMeV = 4d0
    mratio = 0.25d0
    dEratio_max = 0.64d0
    Erec_min = 0.15d0

    myuC_min = 1d0 - Erec_min/EaMeV * (1d0+mratio)**2d0/(2d0*mratio)
    thetaC_min = dacos(myuC_min)
    tan2 = (dtan(thetaC_min*0.5d0))**2d0


    dthetaC = pi/real(imx-1)
    !------------------ theta
    do i=2,imx
        
        thetaC = 0d0 + dthetaC*real(i-1)
        if (thetaC<thetaC_min) cycle
        weight = 0.5d0*dsin(thetaC)/(dsin(thetaC*0.5d0))**4d0 * tan2
        dm = dm + weight*dthetaC
        print *, weight,  dthetaC
        write(1,'(10(1x,1pe11.4))') thetaC, weight
    end do
    print *, dm
    print *
    

    dm =0d0
    dEp = (EaMeV*dEratio_max)/real(imx-1)
    !------------------ energy
    do i=1,imx

      Ep = 0d0 + dEp*real(i-1)
      !!.. thetaC_min
      !myuC_min = 1d0 - Erec_min/EaMeV * (1d0+mratio)**2d0/(2d0*mratio)
      !thetaC_min = dacos(myuC_min)
      !tan2 = (dtan(thetaC_min*0.5d0))**2d0
      !.. thetaC
      myuC = 1d0 - Ep/EaMeV * (1d0+mratio)**2d0/(2d0*mratio)
      thetaC = dacos(myuC)
         if (thetaC<thetaC_min) cycle

      sin4 = (dsin(thetaC*0.5d0))**4d0
  
      weight = tan2/(sin4*dEratio_max*EaMeV)

      dm = dm + weight*dEp
      print '(10(1x,1pe11.4))', Ep, thetaC, weight, dEp, dm
    end do
    print *, dm


    close(1)

End Program main