Module pBdata
  implicit none
  ! 1 ->   W. M. Nevins and R. Swain, Nucl. Fusion 40, 865 (2000).
  ! 2 ->   A. Tentori and F. Belloni, Nucl. Fusion 63, 086001 (2023).

  !... for cross section
  real(8),dimension(2) :: eps1, eps2, eps3      ! [keV]
  real(8),parameter :: EG = 22.589*1d3    ! Gamow energy [MeV]->[keV]

  real(8),dimension(2) :: C0,C1,C2,AL,EL,dEL    ! E <= 0.400 MeV
  real(8),dimension(2) :: D0,D1,D2,D5           ! 1->  0.400 < E <= 0.642 MeV
                                                ! 2->  0.400 < E <= 0.668 MeV
  real(8),dimension(2) :: A0,A1,A2,A3, E0,E1,E2,E3,dE0,dE1,dE2,dE3, B
                                                ! 1->  0.642 < E <= 3.50  MeV
                                                ! 2->  0.668 < E <= 9.76  MeV
  data eps1 /0.400d3, 0.400d3/   !! [keV]
  data eps2 /0.642d3, 0.668d3/
  data eps3 /3.50d3 , 5.00d3 /   ! k=2: T.Johzaki mod. (original: 9.76d3)

  data C0  /197    , 197/
  data C1  /0.240  , 0.269/
  data C2  /2.31d-4, 2.54d-4/
  data AL  /1.82d4 , 1.82d4/   !* 2-> no data
  data EL  /148    , 148/      !* 2-> no data
  data dEL /2.35   , 2.35/     !* 2-> no data

  data D0  /330  , 346/
  data D1  /66.1 , 150/
  data D2  /-20.3, -59.9/
  data D5  /-1.58, -0.460/

  data A0  /2.57d6, 1.98d6/
  data A1  /5.67d5, 3.89d6/
  data A2  /1.34d5, 1.36d6/
  data A3  /5.68d5, 3.71d6/
  data E0  /581.3 , 640.9 /
  data E1  /1083  , 1211  /
  data E2  /2405  , 2340  /
  data E3  /3344  , 3294  /
  data dE0 /85.7  , 85.5  /
  data dE1 /234   , 414   /
  data dE2 /138   , 221   /
  data dE3 /309   , 351   /
  data B   /4.38  , 0.381 /


  !... for reactivity
  real(8),dimension(2) ::  P1,P2,P3,P4,P5,P6,P7

  data P1 / 4.4467d-14,  9.7827d-14/  ! [keV m3 s-1]
  data P2 /-5.9357d-2 , -5.1610d-2 /  ! [keV-1]
  data P3 / 2.0165d-1 ,  1.3240d-1 /  !    "
  data P4 / 1.0404d-3 ,  3.8446d-4 /  ! [keV-2]
  data P5 / 2.7621d-3 ,  1.2499d-3 /  !    "
  data P6 /-9.1653d-6 , -5.6715d-6 /  ! [keV-3]
  data P7 / 9.8305d-7 ,  1.1615d-6 /  !    "

  !integer,parameter :: k = 1   ! 1 or 2  : 1-> Nevins and Swain (2000), 2-> Tentori and Belloni (2023)
  character(LEN=10),dimension(2) :: header


End Module pBdata



Subroutine pB_cross(EkeV,sgmb_Nevins, sgmb_Tentori)
    
  use pBdata
  implicit none


  real(8) :: S          ! astrophysical factor
  real(8) :: EMeV,EkeV  ! energy in C.M. frame [MeV], [keV]
  real(8),dimension(2) :: sigma      ! cross section [barns]
  real(8) :: sgmb_Nevins, sgmb_Tentori

  integer :: i, k

  

  do k=1,2   ! 1-> Nevins, 2-> Tentori

    if (EkeV <= eps3(k)) then

        if (EkeV <= eps1(k)) then
    
          S = C0(k) + C1(k)*EkeV + C2(k)*EkeV**2 + AL(k) / ( (EkeV-EL(k))**2 + dEL(k)**2 )  ! eq(3)
    
        else if (EkeV <= eps2(k)) then
      
          S = D0(k) + D1(k)*((EkeV-eps1(k))*0.01d0) + D2(k)*((EkeV-eps1(k))*0.01d0)**2 + D5(k)*((EkeV-eps1(k))*0.01d0)**5  !eq(4)
      
        else
      
          S = B(k)  + A0(k) / ( (EkeV-E0(k))**2 + dE0(k)**2 )&
                   + A1(k) / ( (EkeV-E1(k))**2 + dE1(k)**2 )&
                   + A2(k) / ( (EkeV-E2(k))**2 + dE2(k)**2 )&
                   + A3(k) / ( (EkeV-E3(k))**2 + dE3(k)**2 )   ! eq(5)
    
        end if
    
        S = S*1d6    !! [MeV b] -> [keV mb]
    
        sigma(k) = (S / EkeV) * dexp( - dsqrt(EG/EkeV))*1d-3   ! [mb]->[b]   : eq(1)

    else  ! liner fit in log-log space (by T.Johzaki) : E>3.5 MeV for Nevins, E>5.0 MeV for Tentori
      if (k==1) sigma(k) = exp(43.39167d0 - 4.65819*dlog(EkeV))*1d-3    ! [mb]->[b]
      if (k==2) sigma(k) = exp(-32.974360452d0 - 2.97*dlog(EkeV))*1d24  ! [cm2]->[b] 
    end if

  end do

  sgmb_Nevins  = sigma(1)
  sgmb_Tentori = sigma(2)


End Subroutine pB_cross


Subroutine pB_sgmv(TkeV, sgmvpB)

  !use general
  use common
  use pBdata
  implicit none

  real(8),dimension(2) :: R3pB       ! fusion reactivity [cm-3 s-1]
  real(8) :: Rcm3s_Nevins,Rcm3s_Tentori
  real(8) :: sigmav     ! [m3/s]
  real(8),dimension(2) :: sgmvpB  ! [cm3/s]
  real(8) :: sigmav_nr  ! LT : for non-resonance
  real(8) :: sigmav_r   ! LT : for resonance at E = 148 keV
  real(8) :: theta      ! Pade approximant
  real(8) :: gamma, xi
  real(8) :: myu        ! reduced mass of the reacting ions (p and 11B)
  real(8),parameter :: myuc2 = 859.526d3      !! [keV] (for pB reaction)
  real(8),parameter :: c3536 = 35d0/36d0
  real(8),parameter :: c8936 = 89d0/36d0
  !real(8),parameter :: c13   = 1d0/3d0
  !real(8),parameter :: c23   = 2d0/3d0
  real(8),parameter :: T_bound = 70d0         ! LT-HT boundary [keV]

  real(8) :: Ehat, dEhat, tau, Seff
  integer,parameter :: imax=500   ! ~500keV
  real(8) :: TkeV       ! plasma temperature [keV]
  real(8) :: kT         ! 
  integer :: i, k

  myu = myuc2*keVerg / (c*c) *1d-3   ! [g]->[kg]  *1
  ! check : myu = mp*mB / (mp+mB) *1d-3       ! [g]->[kg]   *2
  ! check : print '(30(1x,1pe11.4))', myu
  ! check :  >>>  *1-> 1.5322d-27 kg, *2-> 1.5333d-27 kg     : OK

  !... for output
  ! open(2,file="./pB_sigmav_"//trim(header(k))//".dat")
  ! write(2,'(20(1x,A11))') "E[MeV]", "sigmav[m3/s" 
  ! write(6,*)
  ! write(6,'(20(1x,A11))') "E[MeV]", "sigmav[m3/s" 
  ! write(2,'(30(1x,1pe11.4))') 0d0, 0d0

  
 ! do i=1,imax
!
 !   TkeV = 0d0 + i*1d0
 !   !TK   = TkeV*per_keV *eVK    ! [keV] -> [eV] -> [K]
 !   !kT   = 1d-3*TkeV    ! keV -> MeV
    kT = TkeV

  do k=1,2   ! 1-> Nevins, 2-> Tentori

    if (TkeV <= T_bound) then !  LT

      Ehat  = (EG*0.25d0)**c13 * kT**(c23)  ! eq(11)
      dEhat = 4d0*dsqrt(kT*Ehat*c13)        ! eq(12)
      tau   = 3d0*Ehat/kT                   ! eq(13)
      Seff  = ( C0(k)*(1d0+5d0/(12d0*tau)) + C1(k)*(Ehat+c3536*kT) + C2(k)*(Ehat*Ehat+c8936*Ehat*kT) )*1d3*1d-28  ! eq(14)  [MeV b]->[keV m2]
!print '(30(1x,1pe11.4))', myu, kT, Ehat, dEhat, tau, Seff
      sigmav_nr = dsqrt(2d0/myu) * (dEhat*Seff/(kT**1.5d0))*keVJ**0.5d0 * exp(-tau)  ! eq(10)

      sigmav_r = dsqrt(8d0*pi*kT*keVJ/myu) * (1d0/kT)**2 * AL(k)*1d3*1.d-28/dEL(k) * exp(-(dsqrt(EG/EL(k))+(EL(k)/kT)))  ! eq(15)  AL : [MeV b]->[keV m2]
!print *, exp(-(dsqrt(EG/EL(k))+(EL(k)/kT)))
      sigmav = sigmav_nr + sigmav_r  ! eq(9)   [m3/s]


    else  ! HT

      theta = kT / ( 1d0 - kT * ( (P2(k)+kT*(P4(k)+kT*P6(k))) / (1d0+kT*(P3(k)+kT*(P5(k)+kT*P7(k)))) ) )  ! eq(8)
      xi    = (EG / (4d0*theta))**(c13)

      sigmav = P1(k) * theta * dsqrt(xi/(myuc2*(kT)**3d0)) * exp(-3d0*xi)  ! eq(7)   [m3/s]


    end if

    sgmvpB(k) = sigmav*1d6    ! [cm3/s]

  end do

  !Rcm3s_Nevins  = R3pB(1)
  !Rcm3s_Tentori = R3pB(2)

   ! write(2,'(30(1x,1pe11.4))') TkeV, sigmav
   ! write(6,'(30(1x,1pe11.4))') TkeV, sigmav, sigmav_nr,  sigmav_r


! end do

 ! close(2)


End Subroutine pB_sgmv

