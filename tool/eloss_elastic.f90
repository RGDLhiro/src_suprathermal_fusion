!****************************************
! loss energy of particle due to elastic scattering
!
!  particle1 -> test particle
!  particle2 -> target particle
!
!  compile
!   >> ifort module.f90 eloss_elastic.f90
!****************************************

Program main 

    use common
    implicit none

    real(8) :: NUM,DEN   ! dE = - NUM/DEN *EL1
    real(8) :: m1     ! test particle mass [g]
    real(8) :: m2     ! target             [g]
    real(8) :: EL1    ! test particle energy before scattering in Lab system [MeV]
    real(8) :: EL2    ! target                                               [MeV]
    real(8) :: vL1    ! test particle velocity [cm/s]
    real(8) :: vL2    ! target                 [cm/s]
    real(8) :: vL2_fix
    real(8) :: A      ! mass ratio (target/test) [-]
    integer,parameter :: jmax=5       ! scattering angle cosine loop
    real(8),dimension(jmax) :: myuC   ! scattering angle cosine in C.M. system [-]
    real(8),dimension(jmax) :: dE     ! loss energy [MeV]

    integer,parameter :: imax=201    ! target loop
    integer :: i,j

    !... set test particle
    m1 = ma
    EL1 = 1d0   ! [MeV]
    vL1 = dsqrt(2d0*EL1*MeVerg/m1)   ! [cm/s]


    !... set scattering angle cosine
    myuC(1) = -1d0     ! [-]
    myuC(2) = -0.5d0   ! [-]
    myuC(3) = 0d0      ! [-]
    myuC(4) = 0.5d0    ! [-]
    myuC(5) = 1d0      ! [-]

    !... file open
    open(1,file="../thermal/eloss.dat")
    write(1,'(10(1x,A11))') "v[cm/s]", "myuC=-1", "-0.5", "0", "0.5", "1"

    !======================================

  do i=1,imax  

    !... set tartget particle
    m2 = mp
    EL2 = 1d0    ! [MeV]
    vL2_fix = dsqrt(2d0*EL2*MeVerg/m2)   ! [cm/s]
    vL2 = (-1d0 + 0.01d0*(i-1))*vL2_fix

    A = m2/m1     ! [-]


    !... loss energy
    do j=1,jmax
      NUM = 2d0*A*(1d0-myuC(j))*vL1*vL1 + 2d0*A*(A-1d0)*(1d0-myuC(j))*vL1*vL2 + 2d0*A*A*(myuC(j)-1d0)*vL2*vL2
      DEN = vL1*vL1*(1d0+A)**2
      dE(j) = - NUM/DEN *EL1   ! [MeV]
    end do
    write(1,'(10(1x,1pe11.4))') vL2, (-dE(j),j=1,jmax)


  end do



    !... output
    print *
    print '("EL1  = ",10(1x,1pe10.3))', EL1
    print '("vL1  = ",10(1x,1pe10.3))', vL1
    print '("EL2  = ",10(1x,1pe10.3))', EL2
    print '("vL2  = ",10(1x,1pe10.3))', vL2
    print '("A    = ",10(1x,1pe10.3))', A
    print '("myuC = ",10(1x,1pe10.3))', myuC
    print *, "=============================="
    print '("dE   =",10(1x,1pe10.3))', dE
    print *


    close(1)


End Program main