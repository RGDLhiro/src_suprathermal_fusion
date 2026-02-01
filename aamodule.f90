Module variables

    implicit none

    integer,parameter :: ipmx=2   ! 1-> elastic scattering, 2-> non-thermal fusion

    !... switch (>> input.dat)
    integer :: beam_switch = 5      ! 1-> p, 2-> d, 3-> t, 5-> a
    integer :: target_switch = 1    ! 1-> p, 2-> d, 3-> t, 5-> a

    integer :: plasma_switch        ! 1-> DT, 4-> pB11

    integer :: fix_switch = 0   ! 0-> fix 'rho', 1-> fix 'pt', 2-> fix 'nicc(it,ir)'
     real(8) :: rogcc_fix       ! mass density of plasma [g/cm3] (applied when 'fix_switch=0')
     real(8) :: pPa_fix         ! ! total pressure of plasma [Pa]  (applied when 'fix_switch=1')
     real(8) :: nicc_fix        ! ion number density [cm-3] (applied when 'fix_switch=2')

    real(8) :: Te_switch = 0     ! 0-> Te=Ti, 1-> Te=0.5Ti, 2-> Te=0.25Ti, 3-> Te=0.1Ti
                                           ! 4-> Ti=0-100keV:Te=Ti  Ti=100keV-:Te=100keV 
                                           ! 5-> Ti=0-50keV:Te=Ti  Ti=50keV-:Te=50keV 
    real(8) :: sgmv_switch = 0    ! 0-> assume target particle is rest, 1-> use <sgmv>(E,T) data
  
    real(8) :: Erec_min = 0.5d0     ! cut off energy of recoil particle [MeV]

    ! 0-> fusion reaction produced particle, 1-> recoil particle
    integer,dimension(ipmx) :: thermal_cutoff_switch = 0  ! 0-> use 'cutoff_factor', 1-> use 'cutoff_energy'
    real(8),dimension(ipmx) :: cutoff_factor = 1d0   ! 'cutoff energy' = cutoff_factor * TikeV
    real(8),dimension(ipmx) :: cutoff_energy = 1d0   ! [MeV]
    
    real(8) :: recoil_cutoff = 0d0  ! stop calculating recoil ion spectrum under this energy [MeV]
     
    integer :: ir_diag = 1   ! for stpw output 
    integer :: it_diag = 7   ! for output
    integer :: ir_skip = 0
    integer :: it_skip = 0

    integer :: pBcross_switch    ! pB cross section: 1-> Nevins, 2-> Tentori

    real(8) :: sigmav_nes_factor = 1d0  ! factor to artificially increase the NES reactivity (sigmav)
    real(8) :: stpw_factor = 1d0    ! factor to aratificially increace the Coulomb stopping power


    !... for test particle
    integer,parameter :: iemx = 500  ! energy loop
    !********************************************************************
    real(8),parameter :: dEMeV = 0.02d0    ! 0.01 MeV * 1000 = 10 MeV
    !********************************************************************
    real(8),dimension(0:iemx) :: EMeV, EeV   ! particle energy
    real(8),dimension(0:iemx) :: vcms        ! particle velocity [cm/s]
    real(8) :: Ztest      ! particle charge [-]
    real(8) :: mtest      ! particle mass [g]
    real(8) :: mrg        ! reduced mass [g] mtest*mtarget/(mtest+mtarget)

    integer :: itest      ! test particle species
    integer :: itarget    ! target particle species


    !... for plasma
    integer,parameter :: itmx = 8    ! temperature loop
    real(8),dimension(itmx) :: TieV, TikeV     ! ion temperature
    real(8),dimension(itmx) :: TeeV, TekeV     ! electron temperature
    real(8),dimension(itmx,ipmx) :: EMeVcut    ! thermalization cutoff energy [MeV]

    integer,parameter :: irmx = 5    ! concentration loop
    !real(8),dimension(irmx) :: x_fraction
    real(8) :: p_fraction   = 0d0
    real(8) :: d_fraction   = 0d0
    real(8) :: t_fraction   = 0d0
    real(8) :: He3_fraction = 0d0
    real(8) :: B_fraction   = 0d0
    real(8),dimension(itmx,irmx) :: rogcc                ! plasma mass density [g/cm3]
    real(8),dimension(itmx,irmx) :: pPa                  ! total pressure of plasma [Pa]
    real(8),dimension(itmx,irmx) :: nicc,necc            ! plasma number dencity [cm-3]
    real(8),dimension(itmx,irmx) :: np,nd,nt,nHe3,nB     !        number density [cm-3]
    real(8) :: ziave       ! average charge of plasma <Z> [-]
    real(8) :: zi2ave      ! <Z^2> [-]
    real(8) :: miave       ! average mass   of plasma [g]

    character(LEN=5),dimension(itmx) :: TikeV_ch
    character(LEN=5),dimension(4) :: plasma_ch

    real(8),dimension(itmx) :: sgmv_thfus   ! <sgmv> of thermal fusion [cm3/s]
    real(8) :: Rthfus    ! thermal fusion reactivity [s-1 cm-3]
    real(8) :: Nthfus    ! number of thermal fusion per volume [cm-3]


    !... for input NES cross section data
    integer :: sgmmx   ! data point
    real(8),allocatable,dimension(:) :: Esdat,sgmdat   ! [MeV], [barns]
    character(LEN=5),dimension(5) :: test_ch, target_ch

    !... for input energy spectrum data
    integer,parameter :: fEmx=1000   ! data point
    real(8),dimension(fEmx)      :: Efdat   ! [MeV], [barns]
    real(8),dimension(fEmx,itmx) :: fEdat   ! [MeV], [barns]
  
    !... for input <sgmv>(EL,Ti) data
        !.. for NES
        integer,parameter :: itdat=56   ! data point ! Ti loop
        integer,parameter :: iedat=301  ! data point ! EL loop
        real(8),dimension(itdat) :: Tidat   ! [keV]
        real(8),dimension(iedat) :: ELdat   ! [MeV]
        real(8),allocatable,dimension(:,:) :: sgmvdat   ! [cm3/s]
        real(8),dimension(iemx,itmx) :: sgmvcms_nes    ! <sgmv>(E,T) [cm3/s]
        real(8),dimension(iemx,itmx) :: sgmvcms_nes_cold    ! <sgmv>(E,T) [cm3/s]
    
        !.. for CLS
        integer,parameter :: itdat3=56   ! data point ! Ti loop
        integer,parameter :: iedat3=301  ! data point ! EL loop
        real(8),dimension(itdat3) :: Tidat3   ! [keV]
        real(8),dimension(iedat3) :: ELdat3   ! [MeV]
        real(8),allocatable,dimension(:,:) :: sgmvdat3   ! [cm3/s]
        real(8),dimension(iemx,itmx) :: sgmvcms_cls    ! <sgmv>(E,T) [cm3/s]
        real(8),dimension(iemx,itmx) :: sgmvcms_cls_cold    ! <sgmv>(E,T) [cm3/s]
    
        !.. for fusion
        integer,parameter :: itdat2=56   ! data point ! Ti loop
        integer,parameter :: iedat2=351  ! data point ! EL loop
        real(8),dimension(itdat2) :: Tidat2   ! [keV]
        real(8),dimension(iedat2) :: ELdat2   ! [MeV]
        real(8),allocatable,dimension(:,:) :: sgmvdat2   ! [cm3/s]
    
        real(8),dimension(iemx,itmx) :: sgmvcms_non    ! <sgmv>(E,T) [cm3/s]
        real(8),dimension(iemx,itmx) :: sgmvcms_non_cold    ! <sgmv>(E,T) [cm3/s]


    !... for fusion cross section
    real(8) :: Er     ! realative energy in C.M. [keV]


    !... for stopping power
    real(8) :: wpi,wpe      ! plasma frequency [s-1]
    real(8) :: aind         ! average distance between the ions [cm]
    real(8) :: TFeV,TFerg   ! Fermi temperature [erg]
    real(8) :: mreg,mrig    ! reduced mass [g]
    
    real(8) :: TeffeV   ! effective electron temperature [eV]
    real(8),dimension(itmx) :: lmde,lmdi,lmdii     ! Debye length [cm]
    real(8) :: veth,vith           ! thermal velocity of plasma particle [cm/s]
  
    real(8) :: vre,vri         ! realative velocity [cm]
    real(8) :: xe,xi,xe2,xi2   ! for collective
    real(8) :: b0e,b0i         ! classical impact parameter for 90 degree scattering
    real(8) :: bqe,bqi         ! quantum
    real(8) :: bmne,bmni       ! minimum impact parameter
    real(8) :: bmxe,bmxi       ! maximum impact parameter
  
    real(8) :: clge,clgi       ! coulomb logalithm
    real(8),parameter :: clg_val = 1d0   ! clg = clg*clg_val
    real(8) :: bise,bisi       ! binary collision (small angle) term
    real(8) :: bile,bili       ! binary collision (large angle) term
    real(8) :: cole,coli       ! collective plasma effect term 
  
    real(8),dimension(0:3,itmx) :: stpwe,stpwi    ! 0-> total, 1-> binary(small), 2-> binary(large), 3-> colloctive
    real(8),dimension(0:2,itmx) :: stpwergcm,stpwMeVgcm2,stpwMeVum   ! 0-> total, 1-> ele, 2-> ion

    real(8),dimension(iemx,itmx) :: stpwMeVum_inv  ! for range
    real(8),dimension(iemx,itmx) :: stpwMeVs_inv   ! for deceleration time

    real(8),dimension(0:iemx) :: range      ! range of test particle [um]
    real(8),dimension(0:iemx) :: dectime    ! deceleration time of test particle [s]->[ps]


    !... for probability
    integer,parameter :: ismx=2   ! 1-> NES, 2-> CLS
    real(8),dimension(ipmx,ismx,itmx,irmx) :: P=0d0    ! probability [-]  | ipmx: 1->ES, 2->non, ismx: 1->NES, 2->CLS
    real(8),dimension(itmx,irmx,ismx+1) :: Pnonthr=0d0   ! non-thermal fusion probability per thermal fusion [-]

    real(8) :: ntarget   ! target particle number density [cm-3]
    real(8),dimension(0:iemx) :: P0cls=0d0   ! CLS probability [-]
    real(8),dimension(0:iemx) :: P0cls_sum=0d0
    real(8),dimension(0:iemx) :: P0nes=0d0   ! NES probability [-]
    real(8),dimension(0:iemx) :: P0nes_sum=0d0
    real(8),dimension(0:iemx) :: P0non=0d0   ! non-thermal fusion probability [-]
    real(8),dimension(0:iemx) :: P0non_sum=0d0

    real(8),dimension(0:iemx,ismx) :: P0es_sum=0d0  ! elastic sattering probability (1->NES, 2->CLS)

    real(8),dimension(0:iemx) :: sgm_non
    real(8) :: sgm_Nevins, sgm_Tentori
    real(8),dimension(0:iemx) :: sgm_nes,sgm_cls      ! cross section [cm2]


    !... for CLS (Coulomb Large angle Scattering)
    real(8) :: Ztarget   ! target particle charge [-]
    real(8) :: mtarget   ! target particle mass [g]

    real(8) :: mratio                ! mass ratio [-] (mtarget/mtest)
    real(8) :: dEratio_max           ! [-] (maximum energy of recoil particle) = E*dEratio_max
    
    real(8) :: const        ! constant for CLS cross section
    real(8) :: myuC_min     ! scattering angle cosine in C.M. system [-]  (minimum for non-thermal fusion)
    real(8) :: thetaC_min   ! scattering angle in C.M. system [rad]
    real(8) :: tan2         ! tan(thetaC_min/2)**2

    !... for NES recoil spectrum
    real(8) :: EMeV_min    ! minimum energy of test particle to generate recoil particle

    !... for CLS recoil spectrum
    real(8) :: EMeVav     ! average energy of E- and E+ [MeV]
    real(8),dimension(iemx) :: fEfus
    real(8),dimension(iemx,ismx) :: fErec      ! energy spectrum : 1-> fusion-produced particle, 2-> recoil particle
    real(8) :: EMeV_rec   ! recoil particle energy [MeV]
    real(8) :: weight     ! weight for recoil generation
    real(8) :: myuC     ! scattering angle cosine in C.M. system [-]
    real(8) :: thetaC   ! scattering angle in C.M. system [rad]
    real(8) :: sin4     ! sin(thetaC/2)**4

    real(8) :: dm


    !... file header
    character(LEN=10),dimension(ismx+1) :: is_ch
    character(LEN=5),dimension(ipmx) :: ip_ch
    character(LEN=5) :: ir_ch, fraction_ch
    character(LEN=5) :: Erec_min_ch

    !... for run-time
    integer(8) :: time_begin, time_end, time_lapse, countpersec, countmax


    !... loop index
    integer :: it     ! temperature loop
    integer :: ir     ! fraction loop
    integer :: ip     ! probability loop  1-> ES, 2-> non
    integer :: is     ! scattering loop  1-> NES, 2-> CLS
    integer :: ie     ! energy loop


End Module variables