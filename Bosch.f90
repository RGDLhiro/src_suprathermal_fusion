!*********************************************************
! FUSION REACTIVITY   ( Bocsh's model )
!     1.  D + D -> T + p (50%)
!     2.  D + D -> He3 + n (50%)
!     3.  D + T -> He4 + n
!     4.  D + He3 -> He4 + p
!
!  H. S. Bosch and G. M. Hale, Nucl. Fusion 32, 611 (1992).
!*********************************************************     

 Module reactdata
    Real(kind=8),dimension(10)::COF1,COF2,COF3,COF4
        DATA COF3/&
        4.8313049d+01,-7.8564041d+01, 1.8110535d+01,-1.8147249d+00,&
        8.3910525d-02,-1.4720727d-03,0.d0,0.d0,0.d0,0.d0/
        DATA COF1/&
        -1.4685643d+02, 1.2808502d+01, 1.4458609d+00,-3.7967342d-01,&
        2.5952950d-02,-5.9766113d-04,0.d0,0.d0,0.d0,0.d0/
        DATA COF2/&
        -1.9491579d+02, 3.7032959d+01,-3.2567854d+00, 6.1460197d-02,&
        5.8908463d-03,-2.4334388d-04,0.d0,0.d0,0.d0,0.d0/
        DATA COF4/&
        -2.9870239d+02, 7.9567017d+01,-1.1983440d+01, 1.0601444d+00,&
        -5.1521808d-02, 1.0292809d-03,0.d0,0.d0,0.d0,0.d0/

    Real(kind=8),dimension(4)::a11,a12,a13,a2,a3,a4,a5, &
                                b11,b21,b31,b41, b12,b22,b32,b42, b13, b23, b33, b43, bg
        data bg/34.3827d0, 68.7508d0, 31.3970d0, 31.3970d0/

        data a11/ 6.927d+04, 5.7501d+06, 5.5576d+04, 5.3701d+04/
        data a12/-1.4714d+06,5.7501d+06, 5.5576d+04, 5.3701d+04/
        data a13/-1.4714d+06,-8.3993d+05, 5.5576d+04, 5.3701d+04/
        data a2/ 7.454d+08, 2.5226d+03, 2.1054d+02, 3.3027d+02/
        data a3/ 2.050d+06, 4.5566d+01,-3.2638d-02,-1.2706d-01/
        data a4/ 5.2002d+04, 0.d0,      1.4987d-06, 2.9327d-05/
        data a5/ 0.d0,      0.d0,       1.8181d-10,-2.5151d-09/

        data b11/ 6.38d+01,-3.1995d-03, 0.d0, 0.d0/
        data b21/-9.95d-01,-8.5530d-06, 0.d0, 0.d0/
        data b31/ 6.981d-05, 5.9014d-08, 0.d0, 0.d0/
        data b41/ 1.728d-04, 0.d0,       0.d0, 0.d0/

        data b12/-8.4127d-03,-3.1995d-03, 0.d0, 0.d0/
        data b22/ 4.7983d-06,-8.5530d-06, 0.d0, 0.d0/
        data b32/-1.0748d-09, 5.9014d-08, 0.d0, 0.d0/
        data b42/ 8.5184d-14, 0.d0,       0.d0, 0.d0/

        data b13/-8.4127d-03,-2.6830d-03, 0.d0, 0.d0/
        data b23/ 4.7983d-06, 1.1633d-06, 0.d0, 0.d0/
        data b33/-1.0748d-09,-2.1332d-10, 0.d0, 0.d0/
        data b43/ 8.5184d-14, 1.4250d-14, 0.d0, 0.d0/
  
    Real(kind=8),dimension(4)::c1,c2,c3,c4,c5,c6,c7,rm
         data rm/1124656.d0,1124572.d0,937814.d0,937814.d0/     ! rm = mr*c*c
         data c1/ 1.17302d-09, 5.51036d-10, 5.65718d-12, 5.43360d-12/
         data c2/ 1.51361d-02, 6.41918d-03, 3.41267d-03, 5.85778d-03/
         data c3/ 7.51886d-02,-2.02896d-03, 1.99167d-03, 7.68222d-03/
         data c4/ 4.60643d-03,-1.91080d-05, 0.0, 0.0/
         data c5/ 1.35000d-02, 1.35776d-04, 1.05060d-05,-2.96400d-06/
         data c6/-1.06750d-04, 0.d0, 0.d0, 0.d0/
         data c7/ 1.36000d-05, 0.d0, 0.d0, 0.d0/
End Module reactdata
  


Subroutine Bosch_sgmv (Tf, sgmvDT, sgmvDDp, sgmvDDn, sgmvDHe3)

    !use common,only:md,mt !mhe3
    use reactdata  
    Implicit none
    double precision,dimension(4) :: zeta, theta, sgmv
    double precision :: sgmvDT, sgmvDDp, sgmvDDn, sgmvDHe3
    double precision ::ZTIKEV,Y,Y2,Y3,Y4,Y5 &
        & ,R1X,R11,R2X,R22,R3X,R33,R4X,R44,ZT0,X1,X2
    double precision :: Tf  ! plasma temperature [keV]

    integer :: jj


!** <sigma*v> ************************************************************

    !    !-- Miley's model (T>10keV) --------------------------------
    !          if(t(j,i,2).gt.10.d0) then
    !            ZTIKEV = T(j,i,2)*1.d3  !eV
    !            Y=LOG(ZTIKEV)
    !            Y2=Y*Y
    !            Y3=Y*Y2
    !            Y4=Y*Y3
    !            Y5=Y*Y4
    !    !        Y6=Y*Y5
    !    !        Y7=Y*Y6
    !    !        Y8=Y*Y7
    !          R1X=COF1(1)+COF1(2)*Y+COF1(3)*Y2+COF1(4)*Y3+COF1(5)*Y4+COF1(6)*Y5
    !          R2X=COF2(1)+COF2(2)*Y+COF2(3)*Y2+COF2(4)*Y3+COF2(5)*Y4+COF2(6)*Y5
    !          R3X=COF3(1)+COF3(2)*Y+COF3(3)*Y2+COF3(4)*Y3+COF3(5)*Y4+COF3(6)*Y5
    !          R4X=COF4(1)+COF4(2)*Y+COF4(3)*Y2+COF4(4)*Y3+COF4(5)*Y4+COF4(6)*Y5
    !    !..                by JOH, July 9th, 1998
    !            R11=EXP(R1X)      !  svddp  [m3/sec]
    !            R22=EXP(R2X)      !  svddn
    !            R33=EXP(R3X)      !  svdt
    !            R44=EXP(R4X)      !  svd3he


    !--0.2 < T < 100keV -----------------------
        if(Tf>0.2d0) then 
          do jj=1,4
            X1 = Tf*( c2(jj) + Tf*(c4(jj) + Tf*c6(jj)) )
            X2 = 1.d0 + Tf*( c3(jj) + Tf*(c5(jj) + Tf*c7(jj)) )
            theta(jj) = Tf / (1.d0 - X1/X2)
            zeta(jj) = (bg(jj)*bg(jj)/4.d0/theta(jj))**0.33333333d0
            sgmv(jj) = c1(jj) * theta(jj) * sqrt(zeta(jj)/(rm(jj)*Tf**3)) * exp(-3.d0*zeta(jj)) ! cm3/s
          enddo

          R11 = sgmv(3)  !svddp  [cm3/s]
          R22 = sgmv(4)  !svddn  [cm3/s]
          R33 = sgmv(1)  !svdt   [cm3/s]
          R44 = sgmv(2)  !svd3he [cm3/s]

    !-- 0.05keV < T ---------------------------
        else
          R11=0.d0
          R22=0.d0
          R33=0.d0
          R44=0.d0
        endif

!************************************************************************

        sgmvDT   = R33   ! [cm3/s]
        sgmvDDp  = R11
        sgmvDDn  = R22
        sgmvDHe3 = R44        

     return

End Subroutine Bosch_sgmv
        

Subroutine Bosch_cross(Ei_M, sgmDT,sgmDDp, sgmDDn, sgmDHe3)

    use reactdata
    implicit none
    double precision :: Ei, Ei_M      ! ion energy [keV], [MeV]
    double precision,dimension(4) :: a1,b1,b2,b3,b4
    double precision :: Y1,Y2
    double precision,dimension(4) :: S 
    double precision :: sgmDDp,sgmDDn,sgmDT,sgmDHe3
    integer :: i, jj

    a1 = a11
    b1 = b11
    b2 = b21
    b3 = b31
    b4 = b41

    Ei = Ei_M * 1.d3

    do jj=1,4
        Y1 = a1(jj) + Ei*( a2(jj) + Ei*( a3(jj) + Ei*(a4(jj)+Ei*a5(jj)) ) )
        Y2 = 1d0 + Ei*( b1(jj) + Ei*( b2(jj) + Ei*(b3(jj)+Ei*b4(jj)) ) ) 
        S(jj) = Y1/Y2
    end do

    sgmDDp = S(3) / ( Ei*exp(bg(3)/sqrt(Ei)) ) *1.d-3     ! [millibarn] -> [barn]
    sgmDDn = S(4) / ( Ei*exp(bg(4)/sqrt(Ei)) ) *1.d-3     ! [millibarn] -> [barn]
    sgmDT = S(1) / ( Ei*exp(bg(1)/sqrt(Ei)) )  *1.d-3     ! [millibarn] -> [barn]
    sgmDHe3 = S(2) / ( Ei*exp(bg(2)/sqrt(Ei)) ) *1.d-3     ! [millibarn] -> [barn]


End Subroutine Bosch_cross
