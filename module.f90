Module common
    implicit none

    !... particle mass
    real(8),parameter  :: mn = 1.67492750056d-24   ! neutron  mass [g]
    real(8),parameter  :: me = 9.1093837139d-28    ! electron mass [g]
    real(8),parameter  :: mp = 1.672621898d-24     ! proton   mass [g]**
    real(8),parameter  :: md = mp*2d0           ! deuteron mass [g]
    real(8),parameter  :: mt = mp*3d0           ! triton   mass [g]
    real(8),parameter  :: mHe3 = mp*3d0         ! helium3  mass [g]  (mn*1 + mp*2)
    real(8),parameter  :: ma = mp*4d0           ! alpha particle mass [g]**
    real(8),parameter  :: mB = mp*11d0          ! boron    mass [g]  (mn*6 + mp*5)

    !real(8),parameter  :: mn = 1.67492750056d-24   ! neutron  mass [g]**
    !real(8),parameter  :: me = 9.1093837139d-28    ! electron mass [g]**
    !real(8),parameter  :: mp = 1.672621898d-24     ! proton   mass [g]**
    !real(8),parameter  :: md = 3.3435837768d-24    ! deuteron mass [g]**
    !real(8),parameter  :: mt = 5.0073567512d-24    ! triton   mass [g]**
    !real(8),parameter  :: mHe3 = 5.020d-24         ! helium3  mass [g]  (mn*1 + mp*2)
    !real(8),parameter  :: ma = 6.6446573450d-24    ! alpha particle mass [g]**
    !real(8),parameter  :: mB = 18.4126d-24         ! boron    mass [g]  (mn*6 + mp*5)

    ! ** Eite Tiesinga, Peter J. Mohr, David B. Newell, and Barry N. Taylor
    !    "Values of Fundamental Physical Constants", Physical Measurement Laboratory, NIST
    !         last update to data content : May 2024

    !... particle charge
    real(8),parameter :: Zn = 0d0      ! neutron  charge [-]
    real(8),parameter :: Ze = -1d0     ! electron charge [-]
    real(8),parameter :: Zp = 1d0      ! proton   charge [-]
    real(8),parameter :: Zd = 1d0      ! deuteron charge [-]
    real(8),parameter :: Zt = 1d0      ! triton   charge [-]
    real(8),parameter :: ZHe3 = 2d0    ! helium3  charge [-]
    real(8),parameter :: Za = 2d0      ! alpha particle charge [-]
    real(8),parameter :: ZB = 5d0      ! boron    charge [-]

  
    real(8),parameter :: c  = 2.99792458d10    ! light speed [cm/s]
    real(8),parameter :: esu = 4.8032d-10      ! elementary charge [esu]
    real(8),parameter :: eps0 = 8.85418781d-12   ! vacuum permittivity [F/m]
    real(8),parameter :: pi = dacos(-1.d0)
    real(8),parameter :: pih2    = dsqrt(pi)*0.5d0
    real(8),parameter :: pi2     = pi*2d0
    real(8),parameter :: pi4     = pi*4d0
    real(8),parameter :: pi8i    = 1.d0/(pi*8d0)
    real(8),parameter :: c13     = 1.d0/3.d0
    real(8),parameter :: c23     = 2.d0/3.d0  
  
    real(8),parameter  :: cmum = 1.d4    ! coef cm -> um
    real(8),parameter  :: barncm2 = 1.d-24  ! coef barn -> cm^2
    real(8),parameter  :: cm2barn = 1.d24   !      cm2  -> barn

    real(8),parameter :: h    = 6.62606876d-27        !Planck's constant [erg s]
    real(8),parameter :: hbar = h / (pi*2d0)          ! Dirac const.      [erg s] (=1.054571800d-27)

    !... prefix
    real(8),parameter :: micro = 1d6            !    -> u
    real(8),parameter :: per_micro = 1d0/micro  !  u ->
    real(8),parameter :: centi = 1d2            !    -> c
    real(8),parameter :: per_centi = 1d0/centi  !  c ->

    real(8),parameter :: kilo = 1d-3          !    -> k
    real(8),parameter :: per_kilo = 1d0/kilo  !  k ->
    real(8),parameter :: mega = 1d-6          !    -> M
    real(8),parameter :: per_mega = 1d0/mega  !  M -> 

    !... coefficient
    real(8),parameter :: eVJ    = 1.602176634d-19  ! Boltzmann const.   eV -> J  [J/eV]
    real(8),parameter :: keVJ   = 1.602176634d-16  !                   keV -> J
    real(8),parameter :: MeVJ   = 1.602176634d-13  !                   MeV -> J
    real(8),parameter :: JeV    = 1d0/eVJ          !                     J -> eV
    real(8),parameter :: JkeV   = 1d0/keVJ         !                     J -> keV
    real(8),parameter :: JMeV   = 1d0/MeVJ         !                     J -> MeV

    real(8),parameter :: eVerg  = 1.602176634d-12  ! Boltzmann const.   eV -> erg
    real(8),parameter :: keVerg = 1.602176634d-9   !                   keV -> erg
    real(8),parameter :: MeVerg = 1.602176634d-6   !                   MeV -> erg
    real(8),parameter :: ergeV  = 1d0/eVerg        !                   erg -> eV
    real(8),parameter :: ergkeV = 1d0/keVerg       !                   erg -> keV
    real(8),parameter :: ergMeV = 1d0/MeVerg       !                   erg -> MeV

    real(8),parameter  :: ergJ = 1.d-7      ! coef    erg  -> J
    real(8),parameter  :: Jerg = 1.d7       ! coef    J    -> erg

    real(8),parameter :: kB=1.380649d-23     ! Boltzmann const.  [J/K]
    real(8),parameter :: kB_erg=kB*Jerg      ! Boltzmann const.  [erg/K]

    real(8),parameter :: eVK = eVJ/kB       !         eV -> K
    real(8),parameter :: KeV = kB/eVJ       !         K  -> eV
    real(8),parameter :: KkeV = KeV*kilo    !         K  -> keV
    real(8),parameter :: keVK = 1d0/KkeV    !       keV  -> K

    !... for Zylstra stopping power
    real(8),dimension(0:9) :: acol
    data acol/-1.3731284d0,-2.1311384d0,-0.96501011d0,&
              -0.33158104d0,-0.084902295d0,-0.017270071d0,&
              -0.0028710048d0,-3.5652771d-4,-2.7337915d-5,&
              -9.2480368d-7/



End Module common

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! LINEAR INTERPOLATION

Subroutine linear (idat, xdat, ydat, x, y)

    implicit none

    integer :: idat    ! Number of reading data points
    real(8),dimension(idat) :: xdat, ydat   ! reading data
    real(8) :: x, y     ! output data
    !real(8) :: dx       ! in output data
    integer :: i        ! loop index


! liner interpolation except for boundary points
    do i=1,idat
      if(x <= xdat(i)) then
        y = (ydat(i)-ydat(i-1))/(xdat(i)-xdat(i-1))*(x-xdat(i-1)) + ydat(i-1)
        exit
      end if
    end do


End Subroutine linear


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! BILINEAR INTERPOLATION

Subroutine bilinear (mdat, ndat, x1dat, x2dat, ydat, x1, x2, y)

  implicit none
  integer :: mdat  ! Number of reading data points
  integer :: ndat  ! Number of reading data points

  real(8),dimension(mdat) :: x1dat      ! reading data
  real(8),dimension(ndat) :: x2dat      ! reading data
  real(8),dimension(mdat,ndat) :: ydat  ! reading data

  real(8),dimension(ndat) :: y_fix      ! fixed a value of x2
  real(8) :: x1  ! output data
  real(8) :: x2  ! output data
  real(8) :: y   ! output data

  !real(8) :: dx1  ! in output data
  !real(8) :: dx2  ! in output data

  integer :: m,n   ! loop index


 do n=1,ndat
   do m=1,mdat
      if(x1 <= x1dat(m)) then
        y_fix(n) = (ydat(m,n)-ydat(m-1,n))/(x1dat(m)-x1dat(m-1))*(x1-x1dat(m-1)) + ydat(m-1,n)
        exit
      end if
   end do     
 end do


! fix a value of x1 and execute linear interpolation in x2 direction
  do n=1,ndat
    if(x2 <= x2dat(n)) then
      y = (y_fix(n)-y_fix(n-1))/(x2dat(n)-x2dat(n-1))*(x2-x2dat(n-1)) + y_fix(n-1)
      exit
    end if
  end do


End Subroutine bilinear

