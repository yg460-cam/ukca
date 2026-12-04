! *****************************COPYRIGHT*******************************
!
! (c) [University of Cambridge] [2008]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
!
! *****************************COPYRIGHT*******************************
!
! Purpose: Heterogeneous chemistry routine (includes aqueous phase reactions).
!
!     The purpose of this routine is to set and return the heterogeneous
!     reaction rates. If the user has heterogeneous chemistry turned on
!     then this subroutine will be called. The user must supply their
!     own version of this routine to compute the heterogeneous rates.
!
!     Note that this subroutine is called repeatedly. It should not
!     therefore be used to do any I/O unless absolutely necessary. The
!     routine inihet is provided to initialise the heterogeneous chemist
!     by reading in files etc.
!
!  Part of the UKCA model, a community model supported by
!  The Met Office and NCAS, with components provided initially
!  by The University of Cambridge, University of Leeds and
!  The Met. Office.  See www.ukca.ac.uk
!
!          Called from ASAD_CDRIVE
!
! Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: UKCA
!
! Code description:
!   Language: FORTRAN 90
!   This code is written to UMDP3 programming standards.
!
! ---------------------------------------------------------------------
!
MODULE asad_hetero_mod

IMPLICIT NONE

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'ASAD_HETERO_MOD'

CONTAINS

! Yao add HPMTF hetro+aq phase calculation variable:cdnc
SUBROUTINE asad_hetero(n_points, cld_f, cld_l, rc_het, H_plus_1d_arr, cdnc)

USE asad_findreaction_mod, ONLY: asad_findreaction
USE asad_mod,        ONLY: t, p, tnd, rk, ih_o3, ih_h2o2, ih_so2, ih_hpmtf,    &
                           ih_hno3, ihso3_h2o2, ihpmtf_aq, iho2_h, in2o5_h,    &
                           ihpmtf_h, iso3_o3, ihso3_o3, ih2o2_oh,              &
                           ihno3_oh, spb, sph, nbrkx, nhrkx,                   &
                           jpspb, jpsph, jpeq, ih_o3_const,                    &
                           jpbk, jphk, jpdw
USE ukca_config_specification_mod, ONLY: ukca_config
USE ukca_chem_offline, ONLY: nwet_constant
USE ukca_fdiss_constant_mod, ONLY: ukca_fdiss_constant
USE ukca_config_constants_mod,  ONLY: rho_water, avogadro
!Yao add related var for aq uptake
USE c_rmol,               ONLY: rmol 
USE ukca_constants,  ONLY: m_air, H_plus, m_hpmtf, pi
USE parkind1,        ONLY: jprb, jpim
USE yomhook,         ONLY: lhook, dr_hook
USE ereport_mod,     ONLY: ereport
USE umPrintMgr, ONLY:                                                          &
    umPrint,                                                                   &
    umMessage

USE errormessagelength_mod, ONLY: errormessagelength

USE ukca_fdiss_mod, ONLY: ukca_fdiss
IMPLICIT NONE


INTEGER, INTENT(IN) :: n_points         ! No of spatial points

REAL, INTENT(IN) :: cld_f(n_points)     ! Cloud fraction
REAL, INTENT(IN) :: cld_l(n_points)     ! Cloud liquid water (kg/kg)
REAL, INTENT(IN) :: rc_het(n_points,3)  ! Heterog. Chem. Rates (tropospheric); Yao + HPMTF rate
! 1-D pH array to be used in asad_hetero
REAL, INTENT(IN) :: H_plus_1d_arr(n_points)
!Yao Inputs for calculating aqueous uptake of HPMTF
REAL, INTENT(IN) :: cdnc(n_points)      ! Cloud droplet number concentration (m^-3)

!     Local variables

REAL, PARAMETER    :: qcl_min = 1.0e-12 ! do calcs when qcl > qcl_min
REAL               :: vr(n_points)      ! volume ratio
REAL               :: fdiss(n_points, jpdw, jpeq+1)
                                        ! fractional dissociation array
                                        ! final index: 1) dissolved
                                        !              2) 1st dissociation
                                        !              3) 2nd dissociation
REAL, ALLOCATABLE  :: fdiss_constant(:,:,:)
                                    ! As fdiss, but for constant species
REAL               :: fdiss_o3(n_points) ! fractional dissociation for O3

!Yao - for calculating HPTMF Aqueous uptake
REAL :: cld_radius(n_points)     ! Average cloud droplet radius [m]
REAL :: cld_diam(n_points)       ! Average cloud droplet diameter [m]
REAL :: cld_sarea(n_points)      ! Total cloud droplet surface area [cm^2/cm^3]
REAL :: dfkg(n_points)           ! Gas phase diffusion coefficient [cm2/s]
REAL :: rho_a(n_points)          ! Air density in [kg/m^3]
REAL :: mw_s                     ! molec_weight of species [kg/mol]
REAL, PARAMETER :: cf=1.0e-2     ! conversion factor 1/(m/s) to 1/(cm/s)
REAL, PARAMETER :: dq=4.5e-10    ! Diameter of air molecule [m]
REAL, PARAMETER :: gamma = 0.01  ! Gamma coefficient for HPMTF

INTEGER            :: icode = 0         ! Error code
CHARACTER (LEN=errormessagelength) :: cmessage          ! Error message
CHARACTER(LEN=10)  :: prods(2)          ! Products
LOGICAL, SAVE      :: first = .TRUE.    ! Identifies first call
LOGICAL, SAVE      :: first_pass = .TRUE.    ! Identifies if thread has
                                             ! been through CRITICAL region
LOGICAL            :: todo(n_points)    ! T where cloud frac above threshold

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='ASAD_HETERO'


IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

!       1. Identify equations and calculate fractional dissociation
!          --------------------------------------------------------
! OMP CRITICAL will only allow one thread through this code at a time,
! while the other threads are held until completion.
!$OMP CRITICAL (asad_hetero_init)
IF (first_pass) THEN
  IF (first) THEN

    IF (ukca_config%l_ukca_achem) THEN
      ! Check that the indicies of the aqueous arrays are identified
      IF (ih_o3 == 0 .OR. ih_h2o2 == 0 .OR. ih_so2 == 0 .OR.                   &
          ih_hno3 == 0 ) THEN
        cmessage=' Indicies for Aqueous chemistry uninitialised'//             &
                 ' - O3, H2O2, SO2, and HNO3 must be made '//                  &
                 ' soluble species in chch_defs array'
        WRITE(umMessage,'(A9,I5)') 'ih_o3:   ',ih_o3
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A9,I5)') 'ih_h2o2: ',ih_h2o2
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A9,I5)') 'ih_hno3: ',ih_hno3
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A9,I5)') 'ih_so2:  ',ih_so2
        CALL umPrint(umMessage,src='asad_hetero')
        icode=1
        CALL ereport('ASAD_HETERO',icode,cmessage)
      END IF
    END IF

    IF (ukca_config%l_ukca_offline .OR. ukca_config%l_ukca_offline_be) THEN
      ! Check that the indices of the aqueous arrays are identified
      IF (ih_h2o2 == 0 .OR. ih_so2 == 0 ) THEN
        cmessage=' Indices for Aqueous chemistry uninitialised'//              &
                 ' - H2O2, and SO2, must be made '//                           &
                 ' soluble species in chch_defs array'
        icode=1
      END IF

      IF (icode /= 0) THEN
        WRITE(umMessage,'(A10,I5)') 'ih_h2o2: ',ih_h2o2
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A10,I5)') 'ih_so2:  ',ih_so2
        CALL umPrint(umMessage,src='asad_hetero')
        CALL ereport('ASAD_HETERO',icode,cmessage)
      END IF
    END IF

    IF (ukca_config%l_ukca_trophet .AND. .NOT. ukca_config%l_ukca_mode) THEN
      cmessage=' Tropospheric heterogeneous chemistry is flagged'//            &
             ' but MODE aerosol scheme is not in use'
      icode=1
      CALL ereport('ASAD_HETERO',icode,cmessage)
    END IF

    ! Find reaction locations
    ihso3_h2o2 = 0
    iso3_o3    = 0
    ihso3_o3   = 0
    ih2o2_oh   = 0
    ihno3_oh   = 0
    in2o5_h    = 0
    iho2_h     = 0
    ihpmtf_h   = 0
    ihpmtf_aq = 0

    IF (ukca_config%l_ukca_nr_aqchem .OR. ukca_config%l_ukca_offline_be) THEN

      prods = ['NULL0     ','          ']
      ihso3_h2o2 = asad_findreaction( 'SO2       ', 'H2O2      ',              &
                               prods, 2, sph, nhrkx, jphk+1, jpsph )
      prods = ['NULL1     ','          ']   ! Identifies HSO3- + O3(aq)
      ihso3_o3 = asad_findreaction( 'SO2       ', 'O3        ',                &
                               prods, 2, sph, nhrkx, jphk+1, jpsph )
      prods = ['NULL2     ','          ']   ! Identifies SO3-- + O3(aq)
      iso3_o3 = asad_findreaction( 'SO2       ', 'O3        ',                 &
                               prods, 2, sph, nhrkx, jphk+1, jpsph )

      IF (ukca_config%l_ukca_offline .OR. ukca_config%l_ukca_offline_be) THEN
        prods = ['H2O       ','          ']
      ELSE
        prods = ['H2O       ','HO2       ']
      END IF
      ih2o2_oh = asad_findreaction( 'H2O2      ', 'OH        ',                &
                               prods, 2, spb, nbrkx, jpbk+1, jpspb )
      prods = ['H2O       ','NO3       ']
      ihno3_oh = asad_findreaction( 'HONO2     ', 'OH        ',                &
                               prods, 2, spb, nbrkx, jpbk+1, jpspb )

      icode = 0
      IF (ihso3_h2o2 == 0 .OR. iso3_o3 == 0 .OR. ih2o2_oh == 0 .OR.            &
          ihso3_o3 == 0 ) THEN
        WRITE(umMessage,'(A12,I5)') 'ihso3_h2o2: ',ihso3_h2o2
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A12,I5)') 'ihso3_o3: ',ihso3_o3
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A12,I5)') 'iso3_o3: ',iso3_o3
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A12,I5)') 'ih2o2_oh: ',ih2o2_oh
        CALL umPrint(umMessage,src='asad_hetero')
        icode = 1
      END IF
      IF (ukca_config%l_ukca_achem .AND. ihno3_oh == 0) THEN
        icode = 1
        WRITE(umMessage,'(A12,I5)') 'ihno3_oh: ',ihno3_oh
        CALL umPrint(umMessage,src='asad_hetero')
      END IF
      IF (icode > 0) THEN
        cmessage=' Heterogeneous chemistry called, but eqns'//                 &
                  ' not found - see output'
        CALL ereport('ASAD_HETERO',icode,cmessage)
      END IF
    END IF   ! l_ukca_achem.....

    ! Search for tropospheric heterogeneous reactions
    IF (ukca_config%l_ukca_trophet) THEN
      prods = ['HONO2     ','          ']
      in2o5_h = asad_findreaction( 'N2O5      ', '          ',                 &
                               prods, 2, sph, nhrkx, jphk+1, jpsph )
      prods = ['H2O2      ','          ']
      iho2_h = asad_findreaction( 'HO2       ', '          ',                  &
                               prods, 2, sph, nhrkx, jphk+1, jpsph )

      IF (iho2_h == 0 .OR. in2o5_h == 0) THEN
        WRITE(umMessage,'(A9,I5)') 'in2o5_h: ',in2o5_h
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A9,I5)') 'iho2_h: ',iho2_h
        CALL umPrint(umMessage,src='asad_hetero')
        cmessage=' Tropospheric heterogeneous chemistry is flagged,'//         &
                 ' but equations not found - see output'
        icode = 1
        CALL ereport('ASAD_HETERO',icode,cmessage)
      END IF   ! iho3_h=0 etc

    END IF      ! l_ukca_trophet
    
    !++Yao add 2 Search for HPMTF heterogeneous+aqueous reactions
    IF (ukca_config%l_ukca_st_hpmtf_a) THEN
      prods = ['NULL3     ','          ']
      ihpmtf_h = asad_findreaction( 'HPMTF     ', '          ',                &
                               prods, 2, sph, nhrkx, jphk+1, jpsph )
      prods = ['NULL4     ','          ']
      ihpmtf_aq = asad_findreaction( 'HPMTF     ', '          ',               &
                               prods, 2, sph, nhrkx, jphk+1, jpsph )
      IF (ihpmtf_h == 0 .OR. ihpmtf_aq == 0) THEN
        WRITE(umMessage,'(A9,I5)') 'ihpmtf_h: ',ihpmtf_h
        CALL umPrint(umMessage,src='asad_hetero')
        WRITE(umMessage,'(A9,I5)') 'ihpmtf_aq: ',ihpmtf_aq
        CALL umPrint(umMessage,src='asad_hetero')
        cmessage=' HPMTF heterogenous+aqueous chemistry is flagged,'//          &
                 ' but equations not found - see output'
        icode = 1
        CALL ereport('ASAD_HETERO',icode,cmessage)
      END IF ! ihpmtf_h/ihpmtf_aq=0
    END IF ! l_ukca_st_hpmtf_a
    !--Yao end of HPMTF searches

    first = .FALSE.

  END IF      ! first
END IF        ! first_pass
!$OMP END CRITICAL (asad_hetero_init)

! calculate fraction of dissolved species for online NR and offline BE
IF ((ukca_config%l_ukca_nr_aqchem .OR. ukca_config%l_ukca_offline_be) .AND.    &
    ANY(cld_l > qcl_min)) THEN
  ! send new H_plus array to calculate fraction dissolved in solvers
  CALL ukca_fdiss(n_points, qcl_min, t, p, cld_l, fdiss, H_plus_1d_arr)
  todo(:) = cld_l(:) > qcl_min
ELSE
  fdiss(:,:,:) = 0.0
  todo(:) = .FALSE.
END IF

! Assign fraction of O3 dissolved
IF (ANY(cld_l > qcl_min)) THEN
  IF ((ukca_config%l_ukca_offline .OR. ukca_config%l_ukca_offline_be) .AND.    &
      nwet_constant > 0 ) THEN
    ALLOCATE(fdiss_constant(n_points, nwet_constant, jpeq+1))
    ! send H_plus array to calculate fraction dissolved in offline oxidants
    CALL ukca_fdiss_constant(n_points, qcl_min, t, p, cld_l,                   &
                           fdiss_constant, H_plus_1d_arr)
    fdiss_o3(:) = fdiss_constant(:,ih_o3_const,1)
    DEALLOCATE(fdiss_constant)
  ELSE
    fdiss_o3(:) = fdiss(:,ih_o3,1)
  END IF
END IF

!    2. Calculate heterogeneous rates and reduce rates due to aqueous fraction
!       ----------------------------------------------------------------------

IF (ukca_config%l_ukca_nr_aqchem .OR. ukca_config%l_ukca_offline_be) THEN

  ! use new H_plus array in calculating reaction rates
  WHERE (todo(:))

    ! Convert clw in kg/kg to volume ratio
    vr(:) = cld_l(:)*tnd(:)*m_air*(1e6/avogadro)/rho_water

    ! HSO3- + H2O2(aq) => SO4--  [Kreidenweis et al. (2003), optimised]
    ! optimised means incorporated the EXP[(E/R)/298] part of the rate
    ! expression with K298 (7.45E7) from Kreidenweis (2003)
    rk(:,ihso3_h2o2) = 2.1295e+14*EXP(-4430.0/t(:))*                           &
       (H_plus_1d_arr(:)/(1.0 + 13.0*H_plus_1d_arr(:)))                        &
       *cld_f(:)*fdiss(:,ih_so2,2)*fdiss(:,ih_h2o2,1)*1000.0/(avogadro*vr(:))

    ! HSO3- + O3(aq) => SO4--  [Kreidenweis et al. (2003), optimised]
    ! optimised means incorporated the EXP[(E/R)/298] part of the rate
    ! expression with K298 (3.5E5) from Kreidenweis (2003)
    rk(:,ihso3_o3) = 4.0113e+13*EXP(-5530.0/t(:))*                             &
                     cld_f(:)*fdiss(:,ih_so2,2)*fdiss_o3(:)*                   &
                     1000.0/(avogadro*vr(:))

    ! SO3-- + O3(aq) => SO4-- [Kreidenweis et al. (2003), optimised]
    ! optimised means incorporated the EXP[(E/R)/298] part of the rate
    ! expression with K298 (1.5E9) from Kreidenweis (2003)
    rk(:,iso3_o3) = 7.43e+16*EXP(-5280.0/t(:))*cld_f(:)*                       &
                       fdiss(:,ih_so2,3)*fdiss_o3(:)*                          &
                       1000.0/(avogadro*vr(:))

    ! H2O2 + OH: reduce to take account of dissolved fraction
    rk(:,ih2o2_oh) = rk(:,ih2o2_oh)*                                           &
          (1.0 - (fdiss(:,ih_h2o2,1)+fdiss(:,ih_h2o2,2))*cld_f(:))
  ELSE WHERE
    rk(:,ihso3_h2o2) = 0.0
    rk(:,ihso3_o3) = 0.0
    rk(:,iso3_o3) = 0.0
  END WHERE

END IF      ! l_ukca_achem .....

IF (ukca_config%l_ukca_achem) THEN
  !  HNO3 + OH : reduce to take account of dissolved fraction
  WHERE (todo(:))
    rk(:,ihno3_oh) = rk(:,ihno3_oh)*                                           &
        (1.0 - (fdiss(:,ih_hno3,1)+fdiss(:,ih_hno3,2))*cld_f(:))
  END WHERE
END IF

IF (ukca_config%l_ukca_trophet) THEN
  ! N2O5 => HNO3 (heterogeneous)
  rk(:,in2o5_h) = rc_het(:,1)

  ! HO2 + HO2 => H2O2 (heterogeneous)
  rk(:,iho2_h) = rc_het(:,2)
ELSE
  IF (in2o5_h > 0) rk(:,in2o5_h) = 0.0
  IF (iho2_h > 0)  rk(:,iho2_h) = 0.0
END IF

!++Yao add HPMTF hetero aerosol and cloud aqueous uptake
IF (ukca_config%l_ukca_st_hpmtf_a) THEN
  ! HPMTF heterogenous uptake (aerosol)
  rk(:,ihpmtf_h) = rc_het(:,3)
  IF (ukca_config%l_ukca_scale_h019_HPMTFaer) THEN
    rk(:,ihpmtf_h) = rk(:,ihpmtf_h) * ukca_config%h019_HPMTFaer_scaling
  END IF
  
  ! HPMTF aqueous uptake (cloud)
  ! Convert molecular weight from g/mol to kg/mol
  mw_s = m_hpmtf/1.0e3
  ! Use an independent cloud mask (cld_l > qcl_min .AND. cdnc > 0) rather
  ! than todo(:), because todo(:) is only set .TRUE. when l_ukca_nr_aqchem
  ! or l_ukca_offline_be is active, which are not directly related to HPMTF uptake.
  ! Guard cdnc > 0 is required to avoid divide-by-zero in cld_radius.
  WHERE (cld_l(:) > qcl_min .AND. cdnc(:) > 0.0)
   !! Previous attempt to copy aqueous oxidation of HSO3-
   !! As for HSO3- + H2O2(aq) => SO4--  [Kreidenweis et al. (2003), optimised]
   !! Convert clw in kg/kg to volume ratio
   !  vr(:) = cld_l(:)*tnd(:)*m_air*(1e6/avogadro)/rho_water
   !  rk(:,ihpmtf_aq) = 2.1295e+14*EXP(-4430.0/t(:))*                           &
   !    (H_plus/(1.0 + 13.0*H_plus))*cld_f(:)*fdiss(:,ih_hpmtf,1)*              &
   !     fdiss(:,ih_h2o2,1)*1000.0/(avogadro*vr(:))
  
   !! Yao modified to use cal_loss1k function in ukca_trop_hetchem.F90,
   !! but replace surface area of wet aerosol with cloud droplet surface area
   !! Yao find the bug of wetdp between ukca_trop_hetchem (radius)
   !! and ukca_aero_step (diamter); after referencing literature and UKCA
   !! documentation, here Yao use cloud radius.
   !! Constant uptake coefficient of 0.01 is from Novak et al PNAS,2021
    !Calculate air density in kg/m3
    rho_a(:)      = m_air * p(:) / (rmol * t(:))
    !Calculate cloud droplet radius [m] using liquid water content and CDNC
    cld_radius(:) = ((3*cld_l(:)*rho_a)/(4*pi*cdnc(:)*rho_water))**(1.0/3.0)
    cld_diam(:)   = cld_radius(:)*2.

    ! Calculate the surface area concentration of cloud droplets 
    ! The factor 0.01 is used to convert m2/m3 to [cm2/cm3]
    cld_sarea(:)  = 0.01*4*pi*cdnc(:)*cld_radius(:)**2

    ! dfkg = Gas phase diffusion coeff [cm2/s] (order of 0.1)
    ! see  Bauer et al., 2004, JGR 109, D02304 (eqn 7), with
    ! factor of 1e4 => [cm^2/s]
    dfkg(:) = (3.0e4/(8.0 * avogadro * dq**2 * rho_a(:))) *                   &
         SQRT((rmol*t(:)*m_air/(2.0*pi))*(mw_s + m_air)/mw_s)

    !!cal_loss1k(:) = sarea(:)/( wetdp(:)/dfkg(:) +                            &
    !!     (cf/mode_gamma(:))*SQRT(2.0*pi*mw_s/(rmol*temp(:))))
    !! note the above wetdp is radius in ukca_trop_hetchem and UKCA documentation
    ! The factor 100.0 is used to convert cld_radius [m] to cm
    rk(:,ihpmtf_aq) = cld_sarea(:)/(100.0*cld_radius(:)/dfkg(:) +              &
            (cf/gamma)*SQRT(2.0*pi*mw_s/(rmol*t(:))))

  ELSE WHERE
    rk(:,ihpmtf_aq) = 0.0
  END WHERE
  IF (ukca_config%l_ukca_scale_h020_HPMTFcld) THEN
    WHERE (cld_l(:) > qcl_min .AND. cdnc(:) > 0.0)
      rk(:,ihpmtf_aq) = rk(:,ihpmtf_aq) * ukca_config%h020_HPMTFcld_scaling
    END WHERE
  END IF

ELSE
  IF (ihpmtf_h > 0) rk(:,ihpmtf_h) = 0.0
  IF (ihpmtf_aq > 0) rk(:,ihpmtf_aq) = 0.0
END IF ! l_ukca_st_hpmtf_a
!--Yao end of HPMTF hetero aerosol and cloud aqueous uptake

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
RETURN
END SUBROUTINE asad_hetero
END MODULE asad_hetero_mod
