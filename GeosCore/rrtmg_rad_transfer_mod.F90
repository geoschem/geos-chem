#ifdef RRTMG
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: rrtmg_rad_transfer_mod.F90
!
! !DESCRIPTION: Module RRTMG\_RAD\_TRANSFER\_MOD contains arrays and routines
!  for performing online radiative transfer in GEOS-Chem.
!\\
!\\
! !INTERFACE:
!
MODULE RRTMG_RAD_TRANSFER_MOD
!
! !USES:
!
  USE CMN_SIZE_MOD, ONLY : NDUST, NAER
#ifdef MODEL_CLASSIC
  USE OMP_LIB
#endif
  USE PARRRTM,      ONLY : NBNDLW
  USE PARRRSW,      ONLY : NBNDSW

  IMPLICIT NONE
!
! !PUBLIC MEMBER FUNCTIONS
!
  PUBLIC  :: Cleanup_RRTMG_Rad_Transfer
  PUBLIC  :: Do_RRTMG_All_Outputs
  PUBLIC  :: Do_RRTMG_Rad_Transfer
  PUBLIC  :: Init_RRTMG_Rad_Transfer
!
! !PRIVATE:
!
  PRIVATE :: AttachPointersFromHemco
  PRIVATE :: Init_FDH_Arrays
  PRIVATE :: Init_MCICA_Clouds
  PRIVATE :: Init_Surface_Rad
!
! !PUBLIC DATA MEMBERS:
!
  ! NOTE: Changed to pointers to get inputs from HEMCO (bmy, 10/30/18)
  ! NOTE: These should eventually go into fields of State_Chm
  REAL*4,  POINTER,     PUBLIC         :: MODIS_ALBDFNIR(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_ALBDFVIS(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_ALBDRNIR(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_ALBDRVIS(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_01(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_02(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_03(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_04(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_05(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_06(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_07(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_08(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_09(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_10(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_11(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_12(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_13(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_14(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_15(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: MODIS_EMISS_16(:,:  )
  REAL*4,  POINTER,     PUBLIC         :: CH4CLIM       (:,:,:)
  REAL*4,  POINTER,     PUBLIC         :: N2OCLIM       (:,:,:)
  REAL*4,  POINTER,     PUBLIC         :: CFC11CLIM     (:,:,:)
  REAL*4,  POINTER,     PUBLIC         :: CFC12CLIM     (:,:,:)
  REAL*4,  POINTER,     PUBLIC         :: CCL4CLIM      (:,:,:)
  REAL*4,  POINTER,     PUBLIC         :: CFC22CLIM     (:,:,:)

  !MCICA cloud variables now stored for reuse
  !NOTE: These should eventually go into fields of State_Chm
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: CLDFMCL_LW(:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: CIWPMCL_LW(:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: CLWPMCL_LW(:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: TAUCMCL_LW(:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: CLDFMCL_SW(:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: CIWPMCL_SW(:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: CLWPMCL_SW(:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: TAUCMCL_SW(:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: SSACMCL   (:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: ASMCMCL   (:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: FSFCMCL   (:,:,:,:)
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: REICMCL   (:,:,:  )
  REAL*8,  ALLOCATABLE, PUBLIC, TARGET :: RELQMCL   (:,:,:  )
!
! !REVISION HISTORY:
!  18 Jun 2013 - D.A. Ridley - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
  REAL*8,  ALLOCATABLE  :: LW_UFLUX(:,:,:)
  REAL*8,  ALLOCATABLE  :: LW_DFLUX(:,:,:)
  REAL*8,  ALLOCATABLE  :: SW_UFLUX(:,:,:)
  REAL*8,  ALLOCATABLE  :: SW_DFLUX(:,:,:)
  REAL*8,  ALLOCATABLE  :: LW_UFLUXC(:,:,:)
  REAL*8,  ALLOCATABLE  :: LW_DFLUXC(:,:,:)
  REAL*8,  ALLOCATABLE  :: SW_UFLUXC(:,:,:)
  REAL*8,  ALLOCATABLE  :: SW_DFLUXC(:,:,:)
  REAL*8,  ALLOCATABLE  :: FDH_DT(:,:,:)         ! Temperature adjustment [K]
  REAL*8,  ALLOCATABLE  :: FDH_DT_Update(:,:,:)  ! End-of-step adj (SEFDH) [K]
  REAL*8,  ALLOCATABLE  :: FDH_HR(:,:,:)         ! Dyn. heating rate [K/day]

  REAL*8                :: RRTMG_LMB(NBNDLW+NBNDSW)

  INTEGER               :: ID_AER_LMB0(NBNDLW+NBNDSW)
  INTEGER               :: ID_AER_LMB1(NBNDLW+NBNDSW)

CONTAINS
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: do_rrtmg_rad_transfer
!
! !DESCRIPTION: Interface between GEOS-Chem and the RRTMG radiative
!  transfer model.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE DO_RRTMG_RAD_TRANSFER( ThisDay,    ThisMonth,  iCld,       &
                                    iSpecMenu,  iNcDiag,    iSeed,      &
                                    Input_Opt,  State_Chm,  State_Diag, &
                                    State_Grid, State_Met,  DT_3D,      &
                                    HR_3D,      RC                      )
!
! !USES:
!
    !-----------------------------------------------------------------
    ! Modules from GeosRad
    !-----------------------------------------------------------------
    USE MCICA_SUBCOL_GEN_LW, ONLY : MCICA_SUBCOL_LW
    USE MCICA_SUBCOL_GEN_SW, ONLY : MCICA_SUBCOL_SW
    USE PARKIND,             ONLY : IM=>KIND_IM, RB=>KIND_RB
    USE RRLW_CON,            ONLY : GASCON, AVOGAD
    USE PARRRTM,             ONLY : NBNDLW, NGPTLW
    USE PARRRSW,             ONLY : NBNDSW, NGPTSW,NAEREC
    USE RRTMG_LW_RAD,        ONLY : RRTMG_LW
    USE RRTMG_SW_RAD,        ONLY : RRTMG_SW

    !-----------------------------------------------------------------
    ! GEOS-Chem modules
    !-----------------------------------------------------------------
    USE ErrCode_Mod
    USE ERROR_MOD
    USE Input_Opt_Mod,       ONLY : OptInput
    USE PhysConstants,       ONLY : AIRMW, PI, AVO
    USE PRESSURE_MOD,        ONLY : GET_PCENTER, GET_PEDGE
    USE Species_Mod,         ONLY : SpcConc
    USE State_Chm_Mod,       ONLY : ChmState
    USE State_Chm_Mod,       ONLY : Ind_
    USE State_Diag_Mod,      ONLY : DgnState
    USE State_Grid_Mod,      ONLY : GrdState
    USE State_Met_Mod,       ONLY : MetState
    USE TIME_MOD,            ONLY : GET_DAY_OF_YEAR, GET_HOUR
    USE Timers_Mod,          ONLY : Timer_End, Timer_Start
    USE TOMS_MOD,            ONLY : GET_OVERHEAD_O3
    USE UnitConv_Mod
!
! !INPUT PARAMETERS:
!
    INTEGER,        INTENT(IN)    :: ThisDay    ! CURRENT DAY
    INTEGER,        INTENT(IN)    :: ThisMonth  ! CURRENT MONTH
    INTEGER,        INTENT(IN)    :: iSpecMenu  ! THE SPECIES BEING INCLUDED
                                                ! NEEDED FOR OUTPUT PURPOSES
    INTEGER,        INTENT(IN)    :: iNcDiag    ! Index for netCDF diag arrays
    INTEGER,        INTENT(IN)    :: iSeed      ! Seed value
    TYPE(OptInput), INTENT(IN)    :: Input_Opt  ! Input Options object
    TYPE(GrdState), INTENT(IN)    :: State_Grid ! Grid State object
    TYPE(MetState), INTENT(IN)    :: State_Met  ! Meteorology State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm  ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag ! Diagnostics State object
    INTEGER,        INTENT(INOUT) :: iCld       ! CLOUD FLAG FOR RRTMG
                                                ! 0-NOCLOUD, 1-GREY CLOUD
    ! Used only for fixed dynamical heating work
    REAL(RB), ALLOCATABLE, INTENT(INOUT) :: DT_3D(:,:,:) ! Layer temperature adjustment (K)
    REAL(RB), ALLOCATABLE, INTENT(INOUT) :: HR_3D(:,:,:) ! Heating rate (K/day)
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC         ! Failure or success
!
! !REMARKS:
!  THIS ROUTINE PASSES INPUTS TO THE RRTMG DRIVER ROUTINE "RAD_DRIVER"
!  VIA THE ARGUMENT LIST.  THIS PREVENTS CIRCULAR REFERENCES.
!
! !REVISION HISTORY:
!  17 AUG 2012 - R. YANTOSCA - INITIAL VERSION
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !DEFINED PARAMETERS
!
    INTEGER, PARAMETER :: NWV=37
!
! !LOCAL VARIABLES:
!
    LOGICAL            :: DOAERAD      ! INCLUDE AEROSOL DETERMINED FROM
                                           ! SPECMASK
    LOGICAL            :: LOUTPUTAERO  ! OUTPUT AEROSOL DIAGNOSTICS?
    INTEGER            :: ITIMEVALS(8)
    INTEGER            :: IDIAGOUT     ! INDEX OF SPC OPTICS FOR OUTPUT
    INTEGER            :: previous_units
    REAL*8             :: OLDSECS, NEWSECS

    ! SAVEd scalars
    LOGICAL, SAVE      :: FIRST    = .TRUE.
    INTEGER, SAVE      :: id_O3,    id_CH4,  id_N2O, id_CFC11
    INTEGER, SAVE      :: id_CFC12, id_CCL4, id_HCFC22, id_H2O

    !-----------------------------------------------------------------
    ! TEMPORARY AEROSOL VARIABLES
    !-----------------------------------------------------------------
    REAL*8             :: LAMBDA(NWV)

    !-----------------------------------------------------------------
    ! SCALARS
    !-----------------------------------------------------------------
    INTEGER            :: I, J ,L, LL, N, W
    INTEGER            :: IL, OMPID, LCHEM
    INTEGER            :: OUTIDX,IOUTWV
    INTEGER            :: IB,IBX,IB_SW,IS,NBNDS,NSPEC
    INTEGER            :: IS_ON,NASPECRAD_ON
    INTEGER            :: IASPECRAD_ON(State_Chm%Phot%NASPECRAD)
    INTEGER            :: BaseIndex
    REAL*8             :: RHOICE=0.9167, RHOLIQ=1.    ! G/CM3

    !-----------------------------------------------------------------
    ! REL AND REI FROM PERSONAL COMMUNICATION FROM LAZAROS OREOPOULOS
    ! (GSFC) 12/12/12
    !-----------------------------------------------------------------
    REAL*8             :: REL_DEF = 14.2, REI_DEF=24.8    ! MICRONS
    INTEGER            :: DOY

    INTEGER            :: IHR
    CHARACTER(LEN=2)   :: CHR

    !-----------------------------------------------------------------
    ! ARRAYS FROM GC
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: PCENTER(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: PEDGE  (State_Grid%NX,State_Grid%NY,State_Grid%NZ)

    !-----------------------------------------------------------------
    !ARRAYS FOR RRTMG
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: O3VMR (State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: CH4VMR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: N2OVMR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: CFC11VMR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: CFC12VMR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: CFC22VMR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: CCL4VMR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)

    REAL(KIND=RB)      :: TAUCLD(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: CLDFR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: RELIQ(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: REICE(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: CLIQWP(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: CICEWP(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: ALBVIS(State_Grid%NX,State_Grid%NY)

    REAL(KIND=RB)      :: TAUAER_LW(State_Grid%NX,State_Grid%NY,State_Grid%NZ,&
                                    NBNDLW)
    REAL(KIND=RB)      :: TAUAER_SW(State_Grid%NX,State_Grid%NY,State_Grid%NZ,&
                                    NBNDSW)
    REAL(KIND=RB)      :: SSAAER(State_Grid%NX,State_Grid%NY,State_Grid%NZ,&
                                 NBNDSW)
    REAL(KIND=RB)      :: ASMAER(State_Grid%NX,State_Grid%NY,State_Grid%NZ,&
                                 NBNDSW)

    !-----------------------------------------------------------------
    !TO STORE THE OPTICS FOR THE AEROSOLS WE ARE INTERESTED IN
    !-----------------------------------------------------------------
    REAL*8             :: TAUAERDIAG(State_Grid%NX,State_Grid%NY,State_Grid%NZ,&
                                     NBNDSW)
    REAL*8             :: SSAAERDIAG(State_Grid%NX,State_Grid%NY,State_Grid%NZ,&
                                     NBNDSW)
    REAL*8             :: ASMAERDIAG(State_Grid%NX,State_Grid%NY,State_Grid%NZ,&
                                     NBNDSW)

    REAL(KIND=RB)      :: H2OVMR   (State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: TLAY     (State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: TLAY_SW  (State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: PLAY     (State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: SUNCOS   (State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(KIND=RB)      :: TSFC     (State_Grid%NX,State_Grid%NY)

    !-----------------------------------------------------------------
    !VARIABLES FOR OBTAINING STRATOSPHERIC VARIABLES
    !-----------------------------------------------------------------
    REAL*8             :: O3COL, YLAT, AIR_TMP

    !-----------------------------------------------------------------
    !SURFACE
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: ALBDIRVIS(State_Grid%NX,State_Grid%NY)
    REAL(KIND=RB)      :: ALBDIFVIS(State_Grid%NX,State_Grid%NY)
    REAL(KIND=RB)      :: ALBDIRNIR(State_Grid%NX,State_Grid%NY)
    REAL(KIND=RB)      :: ALBDIFNIR(State_Grid%NX,State_Grid%NY)
    REAL(KIND=RB)      :: RTEMISS  (State_Grid%NX,State_Grid%NY, NBNDLW)

    REAL*8             :: NUMER,DENOM
    REAL*4             :: AODTMP,AODOUT,SSATMP,SSAOUT
    REAL*4             :: ASYMTMP,ASYMOUT
    INTEGER            :: FLG_FIRST_STRAT(State_Grid%NX,State_Grid%NY)
    INTEGER            :: ONECOL
    REAL*4             :: CH4SCL(State_Grid%NX,State_Grid%NY)

    !-----------------------------------------------------------------
    ! FROM RAD_DRIVER... TO BE MERGED
    ! FLAGS AND DIMENSIONS
    !-----------------------------------------------------------------
    INTEGER (KIND=IM)  :: IDRV
    INTEGER (KIND=IM)  :: INFLGLW, ICEFLGLW,LIQFLGLW
    INTEGER (KIND=IM)  :: INFLGSW, ICEFLGSW,LIQFLGSW

    !-----------------------------------------------------------------
    ! PROFILE VARIABLES
    !-----------------------------------------------------------------
    REAL (KIND=RB)     :: PLEV(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1)
    REAL (KIND=RB)     :: TLEV(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1)
    REAL (KIND=RB)     :: TLEV_SW(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1)
    REAL (KIND=RB)     :: CO2VMR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL (KIND=RB)     :: O2VMR(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL (KIND=RB)     :: T_CTM(State_Grid%NZ+1)
    REAL (KIND=RB)     :: P_CTM(State_Grid%NZ+2)
    REAL (KIND=RB)     :: O3_CTM(State_Grid%NZ+1)
    REAL (KIND=RB)     :: T_CLIM(State_Grid%NZ+1)
    REAL (KIND=RB)     :: O3_CLIM(State_Grid%NZ+1)
    REAL (KIND=RB)     :: Z_CLIM(State_Grid%NZ+2)
    REAL (KIND=RB)     :: AIR_CLIM(State_Grid%NZ+1)

    !-----------------------------------------------------------------
    ! SW SOLAR VARIABLES
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: ADJES=1.0     ! FLUX ADJUSTMENT FOR EARTH/SUN DIST
    REAL(KIND=RB)      :: SCON=1368.22  ! SOLAR CONSTANT (W/M2)

    !-----------------------------------------------------------------
    ! SW CLOUD VARIABLES
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: TAUCLD_SW(NBNDSW,State_Grid%NX,State_Grid%NY,State_Grid%NZ) ! IN-CLOUD OPTICAL DEPTH
    REAL(KIND=RB)      :: TAUCLD_LW(NBNDLW,State_Grid%NX,State_Grid%NY,State_Grid%NZ) ! NOT USED BUT PASSED TO MCICA_LW
    REAL(KIND=RB)      :: SSACLD(NBNDSW,State_Grid%NX,State_Grid%NY,State_Grid%NZ)    ! IN-CLOUD SINGLE SCATTERING ALBEDO
    REAL(KIND=RB)      :: ASMCLD(NBNDSW,State_Grid%NX,State_Grid%NY,State_Grid%NZ)    ! IN-CLOUD ASYMMETRY PARAMETER
    REAL(KIND=RB)      :: FSFCLD(NBNDSW,State_Grid%NX,State_Grid%NY,State_Grid%NZ)    ! IN-CLOUD FORWARD SCATTERING FRACTION
    REAL(KIND=RB)      :: ECAER(1,State_Grid%NZ,NAEREC)               ! AEROSOL OPTICAL DEPTH AT 0.55UM (IAER=6 ONLY)

    !-----------------------------------------------------------------
    ! LONGWAVE FLUX VARIABLES
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: UFLX(1,State_Grid%NZ+1)  ! TOTAL SKY LONGWAVE UPWARD FLUX (W/M2)
    REAL(KIND=RB)      :: DFLX(1,State_Grid%NZ+1)  ! TOTAL SKY LONGWAVE DOWNWARD FLUX (W/M2)
    REAL(KIND=RB)      :: HR(1,State_Grid%NZ)      ! TOTAL SKY LONGWAVE RADIATIVE HEATING RATE (K/D)
    REAL(KIND=RB)      :: UFLXC(1,State_Grid%NZ+1) ! CLEAR SKY LONGWAVE UPWARD FLUX (W/M2)
    REAL(KIND=RB)      :: DFLXC(1,State_Grid%NZ+1) ! CLEAR SKY LONGWAVE DOWNWARD FLUX (W/M2)
    REAL(KIND=RB)      :: HRC(1,State_Grid%NZ)     ! CLEAR SKY LONGWAVE RADIATIVE HEATING RATE (K/D)

    !-----------------------------------------------------------------
    !- OPTIONAL OUTPUT
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: DUFLX_DT(1,State_Grid%NZ) ! CHANGE IN UPWARD LONGWAVE FLUX (W/M2/K)
    REAL(KIND=RB)      :: DUFLXC_DT(1,State_Grid%NZ)! CHANGE IN CLEAR SKY UPWARD LONGWAVE FLUX (W/M2/K)

    !-----------------------------------------------------------------
    ! SHORTWAVE FLUX VARIABLES
    !-----------------------------------------------------------------
    ! ----- OUTPUT -----
    REAL(KIND=RB)      :: SWUFLX(1,State_Grid%NZ+1)  ! TOTAL SKY SHORTWAVE UPWARD FLUX (W/M2)
    REAL(KIND=RB)      :: SWDFLX(1,State_Grid%NZ+1)  ! TOTAL SKY SHORTWAVE DOWNWARD FLUX (W/M2)
    REAL(KIND=RB)      :: SWHR(1,State_Grid%NZ)      ! TOTAL SKY SHORTWAVE RADIATIVE HEATING RATE (K/D)
    REAL(KIND=RB)      :: SWUFLXC(1,State_Grid%NZ+1) ! CLEAR SKY SHORTWAVE UPWARD FLUX (W/M2)
    REAL(KIND=RB)      :: SWDFLXC(1,State_Grid%NZ+1) ! CLEAR SKY SHORTWAVE DOWNWARD FLUX (W/M2)
    REAL(KIND=RB)      :: SWHRC(1,State_Grid%NZ)     ! CLEAR SKY SHORTWAVE RADIATIVE HEATING RATE (K/D)

    !-----------------------------------------------------------------
    ! LOCAL VARIABLES
    !-----------------------------------------------------------------
    REAL*8             :: GCAIR
    REAL*8             :: RHOA, RHOB, RHOSUM
    REAL*8             :: HR_TEMP

    !-----------------------------------------------------------------
    ! MCICA VARIABLES
    !-----------------------------------------------------------------
    INTEGER(KIND=IM)   :: SEEDSW, SEEDLW
    INTEGER(KIND=IM)   :: IRNG=1  ! MERSENNE TWISTER RANDOM NUMBER GENERATOR
    INTEGER(KIND=IM)   :: ICLDMCL
    REAL(KIND=RB)      :: RELQMCL0(1,State_Grid%NZ)
    REAL(KIND=RB)      :: REICMCL0(1,State_Grid%NZ)

    !-----------------------------------------------------------------
    ! MCICA LW SPECIFIC
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: CLDFMCL_LW0(NGPTLW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: CIWPMCL_LW0(NGPTLW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: CLWPMCL_LW0(NGPTLW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: TAUCMCL_LW0(NGPTLW,1,State_Grid%NZ)

    !-----------------------------------------------------------------
    ! MCICA SW SPECIFIC
    !-----------------------------------------------------------------
    REAL(KIND=RB)      :: CLDFMCL_SW0(NGPTSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: CIWPMCL_SW0(NGPTSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: CLWPMCL_SW0(NGPTSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: TAUCMCL_SW0(NGPTSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: SSACMCL0(NGPTSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: ASMCMCL0(NGPTSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: FSFCMCL0(NGPTSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: PCENTER0(1,State_Grid%NZ)
    REAL(KIND=RB)      :: CLDFR0(1,State_Grid%NZ)
    REAL(KIND=RB)      :: CICEWP0(1,State_Grid%NZ)
    REAL(KIND=RB)      :: CLIQWP0(1,State_Grid%NZ)
    REAL(KIND=RB)      :: REICE0(1,State_Grid%NZ)
    REAL(KIND=RB)      :: RELIQ0(1,State_Grid%NZ)
    REAL(KIND=RB)      :: TAUCLD_SW0(NBNDSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: SSACLD0(NBNDSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: ASMCLD0(NBNDSW,1,State_Grid%NZ)
    REAL(KIND=RB)      :: FSFCLD0(NBNDSW,1,State_Grid%NZ)

    !-----------------------------------------------------------------
    ! Variables used to avoid array temporaries (bmy, 6/3/15)
    !
    ! NOTE: Use temporary arrays instead of pointers.  For unknown
    ! reasons the pointer references incur segfaults. (bmy, 6/3/15)
    !-----------------------------------------------------------------

    ! For MCICA_SUBCOL_LW and MCICA_SUBCOL_LW
    REAL(KIND=RB)      :: p_PCENTER   (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CLDFR     (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CICEWP    (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CLIQWP    (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_REICE     (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_RELIQ     (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_TAUCLD_LW ( NBNDLW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_TAUCLD_SW ( NBNDSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_SSACLD    ( NBNDSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_ASMCLD    ( NBNDSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_FSFCLD    ( NBNDSW, State_Grid%NZ  )

    ! For RRTMG_LW and RRTMG_SW
    REAL(KIND=RB)      :: p_PLEV      (         State_Grid%NZ+1)
    REAL(KIND=RB)      :: p_TLAY      (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_TLAY_SW   (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_TLEV      (         State_Grid%NZ+1)
    REAL(KIND=RB)      :: p_TLEV_SW   (         State_Grid%NZ+1)
    REAL(KIND=RB)      :: p_H2OVMR    (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_O3VMR     (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CO2VMR    (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CH4VMR    (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_N2OVMR    (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_O2VMR     (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CFC11VMR  (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CFC12VMR  (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CFC22VMR  (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CCL4VMR   (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_REICMCL   (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_RELQMCL   (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_SUNCOS    (         State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CLDFMCL_LW( NGPTLW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_TAUCMCL_LW( NGPTLW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CIWPMCL_LW( NGPTLW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CLWPMCL_LW( NGPTLW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CLDFMCL_SW( NGPTSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_TAUCMCL_SW( NGPTSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_SSACMCL   ( NGPTSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_ASMCMCL   ( NGPTSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_FSFCMCL   ( NGPTSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CIWPMCL_SW( NGPTSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_CLWPMCL_SW( NGPTSW, State_Grid%NZ  )
    REAL(KIND=RB)      :: p_RTEMISS   (         NBNDLW )
    REAL(KIND=RB)      :: p_TAUAER_LW ( State_Grid%NZ,  NBNDLW )
    REAL(KIND=RB)      :: p_TAUAER_SW ( State_Grid%NZ,  NBNDSW )
    REAL(KIND=RB)      :: p_SSAAER    ( State_Grid%NZ,  NBNDSW )
    REAL(KIND=RB)      :: p_ASMAER    ( State_Grid%NZ,  NBNDSW )

    ! Stratospheric adjustment
    REAL(KIND=RB)              :: DT_Col(State_Grid%NZ) ! Temperature difference, column (K)
    REAL(KIND=RB)              :: HRStrat(State_Grid%NZ)! Strat. dyn. heating rate, column (K/day)
    REAL(KIND=RB)              :: HRDyn(State_Grid%NZ)  ! Dynamical heating rate, column (K/day)
    LOGICAL                    :: Do_Adjust(State_Grid%NZ)! Do we perform adjustment here?
    LOGICAL                    :: StratImbal            ! Is the net heating rate >> 0?
    LOGICAL                    :: Calc_DeltaT           ! Are we calculating the T difference?
    LOGICAL                    :: Store_DHR             ! Are we estimating the dynamical heating rate?
    REAL(KIND=RB), PARAMETER   :: HRMax        = 1.0d-3 ! Maximum residual heating rate (K/day)
    REAL(KIND=RB), PARAMETER   :: TSadj_max    = 0.5d0  ! Outer time step used in strat adjustment (days)
    REAL(KIND=RB), PARAMETER   :: TSadj_min    = 0.5d-1 ! Minimum time step that we can adjust to (days)
    REAL(KIND=RB)              :: TSadj                 ! 
    REAL(KIND=RB)              :: TSadj_adapt           ! 
    REAL(KIND=RB)              :: last_max, curr_max    ! Track the current maximum heating rate imbalance
    REAL(KIND=RB)              :: last_max_stored       ! For debug only
    Integer                    :: i_max                 !
    REAL(KIND=RB), PARAMETER   :: dtadj_max    = 150d0  ! Time allowable to reach equilbrium (days)
    REAL(KIND=RB)              :: dtadj                 ! Total time to reach equilibrium (days)
    Integer                    :: i_iter                ! Iteration number
    Integer                    :: N_Failed              ! Number of columns failing to converge
    Integer                    :: N_Column              ! Total number of columns (NX * NY)

    ! For SEFDH calculations
    Real(kind=RB)              :: Relax_Factor
    Real(kind=RB)              :: DT_Days
    Real(kind=RB), Parameter   :: Relax_Time = 1.0d0 ! E-folding time in days

    ! For RK4 integrations
    INTEGER, PARAMETER         :: N_PC = 4
    INTEGER                    :: I_PC
    REAL(KIND=RB)              :: p_TLAY_0(State_Grid%NZ)
    ! Data from predictor step(s)
    REAL(KIND=RB)              :: HR_P(4,State_Grid%NZ)
    REAL(KIND=RB)              :: p_TLAY_P(State_Grid%NZ)
    REAL(KIND=RB)              :: UFLX_P(1,State_Grid%NZ+1)
    REAL(KIND=RB)              :: DFLX_P(1,State_Grid%NZ+1)
    REAL(KIND=RB)              :: UFLXC_P(1,State_Grid%NZ+1)
    REAL(KIND=RB)              :: DFLXC_P(1,State_Grid%NZ+1)

    ! For RF at tropopause
    Integer                    :: iTrop

    ! To simplify ozone RF calculation
    Logical                    :: in_Trop

    ! Strings
    CHARACTER(LEN=255) :: ErrMsg, ThisLoc

    ! Pointers
    TYPE(SpcConc), POINTER :: Spc        (:)
    INTEGER,       POINTER :: SPECMASK   (:)
    INTEGER,       POINTER :: IRTWVSELECT(:,:)
    REAL*8,        POINTER :: ACOEF_RTWV (:)
    REAL*8,        POINTER :: BCOEF_RTWV (:)
    REAL*8,        POINTER :: CCOEF_RTWV (:)
    REAL*8,        POINTER :: WVAA       (:,:)
    REAL*8,        POINTER :: RTODAER    (:,:,:,:,:)
    REAL*8,        POINTER :: RTSSAER    (:,:,:,:,:)
    REAL*8,        POINTER :: RTASYMAER  (:,:,:,:,:)

    !=================================================================
    ! DO_RRTMG_RAD_TRANSFER begins here!
    !=================================================================

    ! Initialize
    RC      = GC_SUCCESS
    ErrMsg  = ''
    ThisLoc = ' -> at DO_RRTMG_RAD_TRANSFER (in rrtmg_rad_transfer_mod.F90)'

    ! Set pointers
    Spc         => State_Chm%Species
    SPECMASK    => State_Chm%Phot%SPECMASK
    IRTWVSELECT => State_Chm%Phot%IRTWVSELECT
    ACOEF_RTWV  => State_Chm%Phot%ACOEF_RTWV
    BCOEF_RTWV  => State_Chm%Phot%BCOEF_RTWV
    CCOEF_RTWV  => State_Chm%Phot%CCOEF_RTWV
    WVAA        => State_Chm%Phot%WVAA
    RTODAER     => State_Chm%Phot%RTODAER
    RTSSAER     => State_Chm%Phot%RTSSAER
    RTASYMAER   => State_Chm%Phot%RTASYMAER

    ! Halt RRTMG timer (so that unit conv can be timed separately)
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_End( "RRTMG", RC )
    ENDIF

    ! Convert species units to [kg/kg dry] for RRTMG
    CALL Convert_Spc_Units(                                                  &
         Input_Opt       = Input_Opt,                                        &
         State_Chm       = State_Chm,                                        &
         State_Grid      = State_Grid,                                       &
         State_Met       = State_Met,                                        &
         mapping         = State_Chm%Map_Advect,                             &
         new_units       = KG_SPECIES_PER_KG_DRY_AIR,                        &
         previous_units  = previous_units,                                   &
         RC              = RC                                               )

    ! Trap potential errors
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Unit conversion error in DO_RRTMG_RAD_TRANSFER!"'
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    ! Start RRTMG timer again
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_Start( "RRTMG", RC )
    ENDIF

    ! Also make sure that the ncDiag arguement is valid,
    ! as this is the index for the netCDF diagnostic arrays.
    IF ( iNcDiag <= 0 ) THEN
       ErrMsg = 'The iNcDiag argument is <= 0!'
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !=================================================================
    ! PREPARE INPUTS FOR RAD_DRIVER
    !=================================================================

    !CALL GET_SPECIES( .TRUE., THISMONTH, 'O3',  GMI_O3  )
    !CALL GET_SPECIES( .TRUE., THISMONTH, 'CH4', GMI_CH4 )

    !=================================================================
    ! PREPARE INPUTS FOR RRTMG
    !=================================================================

    ! INITIALIZE
    NSPEC                = NAER+NDUST+4
    FLG_FIRST_STRAT(:,:) = 0 !FLAG TO DETERMINE IF THE FIRST STRATOSPHERIC
                             ! LEVEL HAS BEEN REACHED

    ! Are we calculating delta-T?
    Calc_DeltaT = (Input_Opt%Read_Dyn_Heating .and. (ISPECMENU.eq.0) .and. Input_Opt%RRTMG_FDH)
    ! Are we storing the dynamical heating rate?
    Store_DHR   = ((.not. Input_Opt%Read_Dyn_Heating) .and. (ISPECMENU.eq.0) .and. Input_Opt%RRTMG_FDH)

    ! Factor to relax non-stratospheric temperatures by
    If (Input_Opt%RRTMG_SEFDH) Then
        ! Time step length in days
        DT_Days = (Input_Opt%ts_rad * 1.0e+0_RB) / (3600.0e+0_RB * 24.0e+0_RB)
        ! One day e-folding time
        Relax_Factor = exp(-1.0 * DT_Days / relax_time)
    Else
        Relax_Factor = 0.0
    End If

    !DETERMINE IF WE ARE RUNNING WITH AEROSOL
    !CREATE INDEX FOR AEROSOLS REQUIRED
    LOUTPUTAERO     = .TRUE. !SET AEROSOL DIAG OUTPUT TO TRUE INITIALLY
    DOAERAD         = .FALSE.
    NASPECRAD_ON    = 0
    IASPECRAD_ON(:) = 0

    DO N=1,State_Chm%Phot%NASPECRAD
       IF (SPECMASK(N).GT.0) THEN
          DOAERAD = .TRUE.
          NASPECRAD_ON = NASPECRAD_ON +1
          !create list of species required and tag with index
          IASPECRAD_ON(NASPECRAD_ON) = N
          IDIAGOUT = MAX(IDIAGOUT,SPECMASK(N))
       ENDIF
    ENDDO
    !write(6,*) 'SPECMASK:',SPECMASK

    ! Initialize arrays
    TAUCLD(:,:,:)       = 0.0
    CLDFR(:,:,:)        = 0.0
    RELIQ(:,:,:)        = 0.0
    REICE(:,:,:)        = 0.0
    CLIQWP(:,:,:)       = 0.0
    CICEWP(:,:,:)       = 0.0
    TAUAER_LW(:,:,:,:)  = 0.0
    TAUAER_SW(:,:,:,:)  = 0.0
    SSAAER(:,:,:,:)     = 0.0
    ASMAER(:,:,:,:)     = 0.0
    TAUAERDIAG(:,:,:,:) = 0.0D0
    SSAAERDIAG(:,:,:,:) = 0.0D0
    ASMAERDIAG(:,:,:,:) = 0.0D0
    UFLX(:,:)           = 0.0
    DFLX(:,:)           = 0.0
    HR(:,:)             = 0.0
    UFLXC(:,:)          = 0.0
    DFLXC(:,:)          = 0.0
    HRC(:,:)            = 0.0
    DUFLX_DT(:,:)       = 0.0
    DUFLXC_DT(:,:)      = 0.0
    SWUFLX(:,:)         = 0.0
    SWDFLX(:,:)         = 0.0
    SWHR(:,:)           = 0.0
    SWUFLXC(:,:)        = 0.0
    SWDFLXC(:,:)        = 0.0
    SWHRC(:,:)          = 0.0
    O3VMR(:,:,:)        = 0.0
    CH4VMR(:,:,:)       = 0.0
    H2OVMR(:,:,:)       = 0.0
    CO2VMR(:,:,:)       = 0.0
    N2OVMR(:,:,:)       = 0.0
    CFC11VMR(:,:,:)     = 0.0
    CFC12VMR(:,:,:)     = 0.0
    CCL4VMR(:,:,:)      = 0.0
    CFC22VMR(:,:,:)     = 0.0
    NBNDS               = NBNDLW+NBNDSW

    !=================================================================
    ! First-time setup
    !=================================================================
    IF ( FIRST ) THEN

       ! Define species ID flags
       id_O3     = Ind_('O3')
       id_CH4    = Ind_('CH4')
       id_H2O    = Ind_('H2O')
       id_N2O    = Ind_('N2O')
       id_CFC11  = Ind_('CFC11')
       id_CFC12  = Ind_('CFC12')
       id_CCL4   = Ind_('CCL4')
       id_HCFC22 = Ind_('HCFC22')

       ! Get pointers to data fields that are read by HEMCO
       ! NOTE: This has to be done here and not in initialization
       ! because we have to wait for HEMCO to read the data from disk,
       ! which is done after initialization. (bmy, 10/30/18)
       CALL AttachPointersFromHemco( RC )
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Error encountered in "AttachPointersFromHemco"!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF

       ! Reset first-time flag
       FIRST = .FALSE.

    ENDIF

    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I, J, IB                                                 )&
    !$OMP COLLAPSE( 2                                                       )&
    !$OMP SCHEDULE( DYNAMIC, 8                                              )
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX

       ! BROADBAND ALBEDO
       ! Attache the HEMCO pointers to RRTMG albedo variables (bmy, 11/1/18)
       ALBDIRVIS(I,J) = MODIS_ALBDRVIS(I,J)
       ALBDIFVIS(I,J) = MODIS_ALBDFVIS(I,J)
       ALBDIRNIR(I,J) = MODIS_ALBDRNIR(I,J)
       ALBDIFNIR(I,J) = MODIS_ALBDFNIR(I,J)

       IF ((ALBDIRVIS(I,J).GT.0.999)  .OR. &
           (ALBDIRVIS(I,J).LT.0.001)) THEN
          WRITE(6,*) 'ALBEDO DRVIS OUT OF RANGE',I,J,ALBDIRVIS(I,J)
       ENDIF
       IF ((ALBDIFVIS(I,J).GT.0.999)  .OR. &
           (ALBDIFVIS(I,J).LT.0.001)) THEN
          WRITE(6,*) 'ALBEDO DFVIS OUT OF RANGE',I,J,ALBDIFVIS(I,J)
       ENDIF
       IF ((ALBDIRNIR(I,J).GT.0.999)  .OR. &
           (ALBDIRNIR(I,J).LT.0.001)) THEN
          WRITE(6,*) 'ALBEDO DRNIR OUT OF RANGE',I,J,ALBDIRNIR(I,J)
       ENDIF
       IF ((ALBDIFNIR(I,J).GT.0.999)  .OR. &
           (ALBDIFNIR(I,J).LT.0.001)) THEN
          WRITE(6,*) 'ALBEDO DFNIR OUT OF RANGE',I,J,ALBDIFNIR(I,J)
       ENDIF

       ! Assign the MODIS emissivity pointers from HEMCO to the
       ! different slots of the RTEMISS array (for each spectral band)
       ! Hardcode the assignments, which is much faster (bmy, 11/2/18)
       RTEMISS(I,J,1 ) = MODIS_EMISS_01(I,J)
       RTEMISS(I,J,2 ) = MODIS_EMISS_02(I,J)
       RTEMISS(I,J,3 ) = MODIS_EMISS_03(I,J)
       RTEMISS(I,J,4 ) = MODIS_EMISS_04(I,J)
       RTEMISS(I,J,5 ) = MODIS_EMISS_05(I,J)
       RTEMISS(I,J,6 ) = MODIS_EMISS_06(I,J)
       RTEMISS(I,J,7 ) = MODIS_EMISS_07(I,J)
       RTEMISS(I,J,8 ) = MODIS_EMISS_08(I,J)
       RTEMISS(I,J,9 ) = MODIS_EMISS_09(I,J)
       RTEMISS(I,J,10) = MODIS_EMISS_10(I,J)
       RTEMISS(I,J,11) = MODIS_EMISS_11(I,J)
       RTEMISS(I,J,12) = MODIS_EMISS_12(I,J)
       RTEMISS(I,J,13) = MODIS_EMISS_13(I,J)
       RTEMISS(I,J,14) = MODIS_EMISS_14(I,J)
       RTEMISS(I,J,15) = MODIS_EMISS_15(I,J)
       RTEMISS(I,J,16) = MODIS_EMISS_16(I,J)

    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I, J, L                                                  )&
    !$OMP COLLAPSE( 2                                                       )&
    !$OMP SCHEDULE( STATIC                                                  )
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX
       DO L = 1, State_Grid%NZ
          PCENTER(I,J,L) = GET_PCENTER( I, J, L )
          PEDGE  (I,J,L) = GET_PEDGE  ( I, J, L )
          ! H2O will be overwritten later except above the
          ! chemistry grid
          H2OVMR (I,J,L) = State_Met%AVGW(I,J,L)
          TLAY   (I,J,L) = State_Met%T(I,J,L)
          SUNCOS (I,J,L) = State_Met%SUNCOS(I,J)
       ENDDO
       TSFC  (I,J)   = State_Met%TSKIN(I,J)
    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

    ! Incorporate temperature adjustment if not the baseline
    ! call and we are using fixed dynamical heating
    ! In either case, shortwave calculation is unaffected
    If (.not. Input_Opt%RRTMG_SEFDH) Then
       TLAY_SW(:,:,:) = TLAY(:,:,:)
    End If
    ! If pure FDH, DT_3D will be zero on the baseline call
    ! and non-zero for the single-species calls. If this is
    ! SEFDH, DT_3D will evolve consistently and be either
    ! modified by this routine (baseline call) or unchanged
    ! (single-species call); however, for single-species
    ! calls, the DT_3D will match that which was PROVIDED to
    ! the baseline call.
    If (Input_Opt%RRTMG_FDH) Then
       TLAY(:,:,:) = TLAY(:,:,:) + DT_3D(:,:,:)
    End If
    ! If using SEFDH, adjust temperatures for all (why not)
    If (Input_Opt%RRTMG_SEFDH) Then
       TLAY_SW(:,:,:) = TLAY(:,:,:)
    End If

    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I,       J,      L,      IN_TROP, LCHEM                  )&
    !$OMP PRIVATE( AIR_TMP, YLAT,   O3COL,  O3_CTM,  T_CTM                  )&
    !$OMP PRIVATE( P_CTM,   T_CLIM, Z_CLIM, O3_CLIM, AIR_CLIM               )&
    !$OMP COLLAPSE( 2                                                       )&
    !$OMP SCHEDULE( DYNAMIC, 8                                              )
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX

       ALBVIS(I,J) = State_Met%ALBD(I,J)

       ! Grid box latitude [degrees]
       YLAT = State_Grid%YMid(I,J)

#if defined( EXTERNAL_GRID ) || defined( EXTERNAL_FORCING )
       ! Define the P array here, using GCM pressures
       DO L = 1, State_Grid%NZ+1
          P_CTM(L) = State_Met%PEDGE(I,J,L)
       ENDDO
#else
       ! Define the P array here, using Ap and Bp from GEOS-Chem
       DO L = 1, State_Grid%NZ+1
          P_CTM(L) = GET_PEDGE(I,J,L)
       ENDDO
#endif

       ! Top edge of P_CTM is top of atmosphere
       P_CTM(State_Grid%NZ+2)  = 0d0

       ! Temperature profile [K]
       T_CTM(1:State_Grid%NZ)  = State_Met%T(I,J,1:State_Grid%NZ)

       ! Top of atmosphere
       T_CTM(State_Grid%NZ+1)  = T_CTM(State_Grid%NZ)

       ! Overhead ozone column [DU]
       ! These values are either from the met fields or TOMS/SBUV,
       ! depending on the settings in geoschem_config.yml
       O3COL = GET_OVERHEAD_O3(State_Chm, I,J)

       ! CTM ozone densities (molec/cm3)
       O3_CTM          = 0d0
       LCHEM           = State_Met%ChemGridLev(I,J)
       DO L = 1, LCHEM
          O3_CTM(L)    = State_Chm%Species(id_O3)%Conc(I,J,L)
       ENDDO

       DO L = 1, State_Grid%NZ

          !-----------------------------
          ! GET CLOUD PROPERTIES BY SETTING REASONABLE VALUES FOR REL
          ! AND REI IN MICRONS AND CALCULATING LWP AND IWP FROM
          ! VISIBLE OPTICAL DEPTH  (IN G/M2)
          !-----------------------------

          IF (ICLD.NE.0) THEN
             ! LIQUID
             CLIQWP(I,J,L) = 0.667*State_Met%TAUCLW(I,J,L)*RHOLIQ*REL_DEF
             RELIQ(I,J,L)  = REL_DEF
             ! ICE
             CICEWP(I,J,L) = 0.667*State_Met%TAUCLI(I,J,L)*RHOICE*REI_DEF
             REICE(I,J,L)  = REI_DEF
             !TAUCLD DERIVED IN MCICA SUB, NOT NEEDED
             CLDFR(I,J,L)  = State_Met%CLDF(I,J,L)
          ENDIF !CLOUDS

          ! SET O3, CH4, N2O AND CFC PROFILES

          !IF O3 REQUESTED THEN SPECMASK WILL BE SET TO ZERO
          !SO THAT O3 WILL BE REMOVED RELATIVE TO THE BASELINE CASE
          !(WHEN SPECMASK DEFAULTS TO 1)
          !I.E. WE WANT TO RUN WITHOUT THE GAS IF IT HAS BEEN
          !REQUESTED SO THAT WE CAN DIFFERENCE WITH THE BASELINE RUN

          ! Treat tropospheric and stratospheric ozone seprately
          In_Trop = State_Met%InTroposphere(I,J,L)
          IF ( ((.not. In_Trop) .and. (SPECMASK(State_Chm%Phot%NASPECRAD+1).EQ.1) ) .or. &
               (    In_Trop     .and. (SPECMASK(State_Chm%Phot%NASPECRAD+2).EQ.1) ) ) Then
             O3VMR(I,J,L)  = Spc(id_O3)%Conc(I,J,L) * AIRMW / &
                             State_Chm%SpcData(id_O3)%Info%MW_g
          ENDIF

          IF (SPECMASK(State_Chm%Phot%NASPECRAD+3).EQ.1) THEN
             CH4VMR(I,J,L) = Spc(id_CH4)%Conc(I,J,L) * AIRMW /&
                             State_Chm%SpcData(id_CH4)%Info%MW_g

          ENDIF

          IF (SPECMASK(State_Chm%Phot%NASPECRAD+4).EQ.1) THEN
             H2OVMR(I,J,L) = Spc(id_H2O)%Conc(I,J,L) * AIRMW / &
                             State_Chm%SpcData(id_H2O)%Info%MW_g
          ELSE
             ! Set to zero to override the default (AVGW)
             H2OVMR(I,J,L) = 0.0
          ENDIF

          IF (SPECMASK(State_Chm%Phot%NASPECRAD+7).EQ.1) THEN
              N2OVMR(I,J,L) = Spc(id_N2O)%Conc(I,J,L) * AIRMW / &
                              State_Chm%SpcData(id_N2O)%Info%MW_g
          ENDIF

          IF (SPECMASK(State_Chm%Phot%NASPECRAD+6).EQ.1) THEN
              CFC11VMR(I,J,L) =Spc(id_CFC11)%Conc(I,J,L) * AIRMW /&
                               State_Chm%SpcData(id_CFC11)%Info%MW_g

              CFC12VMR(I,J,L) =Spc(id_CFC12)%Conc(I,J,L) * AIRMW / &
                               State_Chm%SpcData(id_CFC12)%Info%MW_g

              CCL4VMR(I,J,L)  =Spc(id_CCL4)%Conc(I,J,L) * AIRMW / &
                               State_Chm%SpcData(id_CCL4)%Info%MW_g

              CFC22VMR(I,J,L) =Spc(id_HCFC22)%Conc(I,J,L) * AIRMW/ &
                               State_Chm%SpcData(id_HCFC22)%Info%MW_g
          ENDIF
       ENDDO
    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

    IF (DOAERAD) THEN
       DO IB = 1,NBNDS
          !RRTMG WAVEBANDS START AFTER WVAA0 STANDARD WAVELNGTHS IN GC ARRAYS
          !BASED ON LUT ORDER. JUST APPLY OFFSET
          IBX=IB+State_Chm%Phot%NWVAA0
          IB_SW = IB-NBNDLW
          DO IS = 1,State_Chm%Phot%NASPECRAD
             !THE AEROSOL SPECIES WE ARE CURRENTLY CALCULATING FOR WILL BE
             !SET TO THE LSPECRADMENU VALUE FOR THAT SPECIES.
             !THIS MEANS THAT RRTMG REQUIRES *ALL OTHER* SPECIES SO THAT THE
             !FLUX IN ABSENCE OF THE SPECIES CAN BE CALCULATED (THE
             !DIFFERENCE OF THIS WITH THE BASELINE GIVES THE FLUX CHANGE FOR
             !THAT SPECIES).
             !
             !THEREFORE WE COMPILE TWO SETS OF AEROSOL PROPERTIES:
             !(1) ALL BUT THE CURRENT SPECIES TO SEND TO RRTMG
             !(2) THE CURRENT SPECIES FOR OUTPUT TO THE RT DIAGNOSTICS
             ! ALSO, WE MUST MERGE AEROSOL PROPERTIES FOR THE SPECIES TO BE OUTPUT
             ! (I.E. COMBINE HYDROPHILIC/PHOBIC AND MULTIPLE SIZES)

             !$OMP PARALLEL DO                                               &
             !$OMP DEFAULT( SHARED                                          )&
             !$OMP PRIVATE( I, J, L                                         )&
             !$OMP COLLAPSE( 3                                              )&
             !$OMP SCHEDULE( DYNAMIC, 8                                     )
             DO L = 1, State_Grid%NZ
             DO J = 1, State_Grid%NY
             DO I = 1, State_Grid%NX

                !MAKE SURE WE HAVE SENSIBLE DATA
                !DONT WASTE TIME IF VIRTUALLY NO AEROSOL
                IF (RTODAER(I,J,L,IBX,IS).GT.1e-10) THEN
                   IF (IB.LE.16) THEN !LW
                      IF (SPECMASK(IS).EQ.1) THEN
                         TAUAER_LW(I,J,L,IB) = TAUAER_LW(I,J,L,IB) + &
                              RTODAER(I,J,L,IBX,IS)
                      ENDIF
                   ELSE !SW
                      !IF SPECMASK(IS)=1 THEN WE AGGREGATE THAT SPECIES FOR RRTMG
                      !IF SPECMASK(IS)>1 THEN WE SAVE THAT SPECIES FOR DIAG OUTPUT
                      IF (SPECMASK(IS).EQ.1) THEN
                         TAUAER_SW(I,J,L,IB_SW)=TAUAER_SW(I,J,L,IB_SW)+ &
                              RTODAER(I,J,L,IBX,IS)
                         SSAAER(I,J,L,IB_SW) =  SSAAER(I,J,L,IB_SW) + &
                              RTSSAER(I,J,L,IBX,IS)*RTODAER(I,J,L,IBX,IS)
                         ASMAER(I,J,L,IB_SW) = ASMAER(I,J,L,IB_SW) + &
                              RTASYMAER(I,J,L,IBX,IS) * &
                              RTODAER(I,J,L,IBX,IS)*RTSSAER(I,J,L,IBX,IS)
                      ENDIF
                      IF (SPECMASK(IS).GT.1) THEN
                         TAUAERDIAG(I,J,L,IB_SW)=TAUAERDIAG(I,J,L,IB_SW)+ &
                              RTODAER(I,J,L,IBX,IS)
                         SSAAERDIAG(I,J,L,IB_SW) = SSAAERDIAG(I,J,L,IB_SW) +&
                              RTSSAER(I,J,L,IBX,IS)*RTODAER(I,J,L,IBX,IS)
                         ASMAERDIAG(I,J,L,IB_SW) = ASMAERDIAG(I,J,L,IB_SW) +&
                              RTASYMAER(I,J,L,IBX,IS) * &
                              RTODAER(I,J,L,IBX,IS)*RTSSAER(I,J,L,IBX,IS)
                         !IF ((IS.EQ.9).AND.(L.GT.30).AND.(IB_SW.EQ.10).AND.
                         !   (RTODAER(I,J,L,IBX,IS).GT.0.0d0)) THEN
                         ! write(6,*) 'STS',I,J,L,IBX,IS,RTODAER(I,J,L,IBX,IS), &
                         !            RTSSAER(I,J,L,IBX,IS)
                         !ENDIF

                      ENDIF
                   ENDIF
                ENDIF
             ENDDO
             ENDDO
             ENDDO
             !$OMP END PARALLEL DO
          ENDDO !SPECIES

          !NOW AEROSOL HAVE BEEN SUMMED AND WEIGHTED BY AOD AND SSA
          !DIVIDE THROUGH BY TOTAL AOD (FOR SSA) AND AOD*SSA (FOR ASYM)
          IF (IB.GT.16) THEN !SW

             !$OMP PARALLEL DO                                               &
             !$OMP DEFAULT( SHARED                                          )&
             !$OMP PRIVATE( I, J, L                                         )&
             !$OMP COLLAPSE( 3                                              )&
             !$OMP SCHEDULE( DYNAMIC, 8                                     )
             DO L = 1, State_Grid%NZ
             DO J = 1, State_Grid%NY
             DO I = 1, State_Grid%NX

                ! Needs to be run on every cell, as stratosphere may contain
                ! some aerosol
                IF ((TAUAER_SW(I,J,L,IB_SW).GT.0).AND. &
                   (    SSAAER(I,J,L,IB_SW).GT.0)) THEN
                   !DIVIDE SUM(ASYM*SSA*OD) BY SUM(SSA*OD) TO GET
                   !OD*SSA WEIGHTED ASYM
                   ASMAER(I,J,L,IB_SW) = ASMAER(I,J,L,IB_SW) / &
                                         SSAAER(I,J,L,IB_SW)
                   !DIVIDE SUM(SSA*OD) BY SUM(OD) TO GET OD WEIGHTED SSA
                   SSAAER(I,J,L,IB_SW) = SSAAER(I,J,L,IB_SW) / &
                                         TAUAER_SW(I,J,L,IB_SW)
                ENDIF
                !AND DO THE SAME FOR THE SPECIES WE'RE INTERESTED IN
                IF ((TAUAERDIAG(I,J,L,IB_SW).GT.0).AND. &
                   ( SSAAERDIAG(I,J,L,IB_SW).GT.0)) THEN
                   !DIVIDE SUM(ASYM*SSA*OD) BY SUM(SSA*OD) TO GET
                   !OD*SSA WEIGHTED ASYM
                   ASMAERDIAG(I,J,L,IB_SW) = ASMAERDIAG(I,J,L,IB_SW) / &
                                             SSAAERDIAG(I,J,L,IB_SW)
                   !DIVIDE SUM(SSA*OD) BY SUM(OD) TO GET OD WEIGHTED SSA
                   SSAAERDIAG(I,J,L,IB_SW) = SSAAERDIAG(I,J,L,IB_SW) / &
                                             TAUAERDIAG(I,J,L,IB_SW)
                ENDIF
                !ENDIF

             ENDDO
             ENDDO
             ENDDO
             !$OMP END PARALLEL DO

          ENDIF
       ENDDO !BAND
    ELSE

       !NO AEROSOL, SET ALL TO SAFE VALUES
       !$OMP PARALLEL DO                                                     &
       !$OMP DEFAULT( SHARED                                                )&
       !$OMP PRIVATE( I, J, L, IB, IB_SW                                    )&
       !$OMP COLLAPSE( 4                                                    )&
       !$OMP SCHEDULE( STATIC                                               )
       DO IB= 1, NBNDS
          DO L = 1, State_Grid%NZ
          DO J = 1, State_Grid%NY
          DO I = 1, State_Grid%NX

             IB_SW = IB-NBNDLW
             IF (IB.LE.16) THEN
                TAUAER_LW(I,J,L,IB)    = 0.0
             ELSE
                TAUAER_SW(I,J,L,IB_SW) = 0.0D0
                SSAAER(I,J,L,IB_SW)    = 0.99D0
                ASMAER(I,J,L,IB_SW)    = 0.2D0
                TAUAERDIAG(I,J,L,IB_SW) = 0.0D0
                SSAAERDIAG(I,J,L,IB_SW) = 0.99D0
                ASMAERDIAG(I,J,L,IB_SW) = 0.2D0
             ENDIF
             !ENDIF

          ENDDO
          ENDDO
          ENDDO
       ENDDO
       !$OMP END PARALLEL DO

    ENDIF

    ! checking values
    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I, J, L, IB, IB_SW                                       )&
    !$OMP COLLAPSE( 4                                                       )&
    !$OMP SCHEDULE( STATIC                                                  )
    DO IB= NBNDLW+1, NBNDS
       DO L = 1, State_Grid%NZ
       DO J = 1, State_Grid%NY
       DO I = 1, State_Grid%NX
          IB_SW = IB-NBNDLW
          IF (ASMAER(I,J,L,IB_SW).GT.0.999d0) THEN
             ASMAER(I,J,L,IB_SW) = 0.999d0
          ENDIF
          !IF (ASMAER(I,J,L,IB_SW).LT.0.001d0) THEN
          ! ASMAER(I,J,L,IB_SW) = 0.001
          !ENDIF
          IF ((SSAAER(I,J,L,IB_SW).LT.0.001d0).OR. &
              (SSAAER(I,J,L,IB_SW).GT.1.0d0)) THEN
             SSAAER(I,J,L,IB_SW) = 0.99
          ENDIF
          IF (TAUAER_SW(I,J,L,IB_SW).GT.1.0) THEN
             TAUAER_SW(I,J,L,IB_SW) = 1.0
          ENDIF
          IF (ASMAERDIAG(I,J,L,IB_SW).GT.0.999d0) THEN
             ASMAERDIAG(I,J,L,IB_SW) = 0.999d0
          ENDIF
          !IF (ASMAERDIAG(I,J,L,IB_SW).LT.0.001d0) THEN
          ! ASMAERDIAG(I,J,L,IB_SW) = 0.001
          !ENDIF
          IF ((SSAAERDIAG(I,J,L,IB_SW).LT.0.001d0).OR. &
              (SSAAERDIAG(I,J,L,IB_SW).GT.1.0d0)) THEN
             SSAAERDIAG(I,J,L,IB_SW) = 0.99
          ENDIF
          IF (TAUAERDIAG(I,J,L,IB_SW).GT.1.0) THEN
             TAUAERDIAG(I,J,L,IB_SW) = 1.0
          ENDIF

       ENDDO
       ENDDO
       ENDDO
    ENDDO
    !$OMP END PARALLEL DO

    DOY = GET_DAY_OF_YEAR()
    ONECOL = 1

    ! GET LEVEL VALUES
    GCAIR = 1.0E-3*GASCON/AVOGAD

    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I, J, L, RHOA, RHOB, RHOSUM                              )&
    !$OMP COLLAPSE( 2                                                       )&
    !$OMP SCHEDULE( STATIC                                                  )
    DO J=1,State_Grid%NY
    DO I=1,State_Grid%NX
       PLEV(I,J,1) = PEDGE(I,J,1) ! SET LOWEST LEVEL TO SURFACE PRESSURE
       TLEV(I,J,1) = TLAY(I,J,1)  ! SET LOWEST LEVEL TO LAYER TEMPERATURE  (KLUDGE)
       TLEV_SW(I,J,1) = TLAY_SW(I,J,1)  ! SET LOWEST LEVEL TO LAYER TEMPERATURE  (KLUDGE)
       PLEV(I,J,State_Grid%NZ+1) = PCENTER(I,J,State_Grid%NZ)
       TLEV(I,J,State_Grid%NZ+1) = TLAY(I,J,State_Grid%NZ)
       TLEV_SW(I,J,State_Grid%NZ+1) = TLAY_SW(I,J,State_Grid%NZ)
       DO L=2,State_Grid%NZ
          RHOA = PCENTER(I,J,L-1)/(GCAIR*TLAY(I,J,L-1))
          RHOB = PCENTER(I,J,L)/(GCAIR*TLAY(I,J,L))
          RHOSUM = RHOA+RHOB
          PLEV(I,J,L) = (RHOA*PCENTER(I,J,L-1)+RHOB*PCENTER(I,J,L))/RHOSUM
          TLEV(I,J,L) = (RHOA*TLAY(I,J,L-1)+RHOB*TLAY(I,J,L))/RHOSUM
          ! Repeat for SW
          RHOA = PCENTER(I,J,L-1)/(GCAIR*TLAY_SW(I,J,L-1))
          RHOB = PCENTER(I,J,L)/(GCAIR*TLAY_SW(I,J,L))
          RHOSUM = RHOA+RHOB
          TLEV_SW(I,J,L) = (RHOA*TLAY_SW(I,J,L-1)+RHOB*TLAY_SW(I,J,L))/RHOSUM
       END DO
    END DO
    END DO
    !$OMP END PARALLEL DO

    ! FILL CO2, N2O AND O2 ARRAYS WITH REASONABLE ATMOSPHERIC VALUES
    IF (SPECMASK(State_Chm%Phot%NASPECRAD+5).EQ.1) THEN
       ! Was 3.90e-4 (i.e. 390 ppmv), but now set from Input_Opt
       CO2VMR(:,:,:) = Input_Opt%RRTMG_CO2_ppmv * 1.0d-6
    END IF
    O2VMR(:,:,:)  = 0.209

    SELECT CASE (ICLD)
    ! CLOUD SETUP FOR CLEAR
    CASE (0)
       IDRV = 0
       ICLDMCL = 0
       INFLGLW = 0
       INFLGSW = 0
       TAUCMCL_LW(:,:,:,:) = 0.0
       TAUCMCL_SW(:,:,:,:) = 0.0
       ICEFLGLW = 0
       LIQFLGLW = 0
       ICEFLGSW = 0
       LIQFLGSW = 0
       !PRINT *,'CLEAR'

    !  CLOUD SETUP FOR MCICA CLOUD (ONLY OPTION NOW)
    CASE (1)
       IDRV = 0
       ICLDMCL = 2                  !MAXIMUM RANDOM OVERLAP
       INFLGLW = 2
       INFLGSW = 2
       TAUCLD_LW(:,:,:,:)  = 0.0    ! TAUCLD NOT USED
       TAUCLD_SW(:,:,:,:)  = 0.0
       TAUCMCL_LW(:,:,:,:) = 0.0   ! USED ONLY AS A CHECK
       TAUCMCL_SW(:,:,:,:) = 0.0
       SSACLD(:,:,:,:) = 0.0
       ASMCLD(:,:,:,:) = 0.0
       FSFCLD(:,:,:,:) = 0.0
       ICEFLGLW = 2       !STREAMER
       LIQFLGLW = 1       !HU AND STAMNES
       ICEFLGSW = 2       !STREAMER
       LIQFLGSW = 1       !HU AND STAMNES
       RELIQ(:,:,:) = REL_DEF
       REICE(:,:,:) = REI_DEF
    END SELECT

    ! WE ONLY NEED TO CALC CLOUDS ONCE PER RT TIMESTEP
    ! DO THIS ON BASELINE CALL IF ALL-SKY IS REQUESTED
    IF (ISPECMENU.EQ.0) THEN
       SEEDLW=ISEED+NGPTSW+1
       SEEDSW=SEEDLW+NGPTLW+1

       !$OMP PARALLEL DO                                                     &
       !$OMP DEFAULT( SHARED                                                )&
       !$OMP PRIVATE( I,           J,           PCENTER0,    CLDFR0         )&
       !$OMP PRIVATE( CLIQWP0,     CICEWP0,     REICE0,      RELIQ0         )&
       !$OMP PRIVATE( TAUCLD_SW0,  SSACLD0,     ASMCLD0,     FSFCLD0        )&
       !$OMP PRIVATE( CLDFMCL_LW0, CIWPMCL_LW0, CLWPMCL_LW0, REICMCL0       )&
       !$OMP PRIVATE( RELQMCL0,    TAUCMCL_LW0, CLDFMCL_SW0, CIWPMCL_SW0    )&
       !$OMP PRIVATE( CLWPMCL_SW0, TAUCMCL_SW0, SSACMCL0,    ASMCMCL0       )&
       !$OMP PRIVATE( FSFCMCL0,    p_PCENTER,   p_CLDFR,     p_CICEWP       )&
       !$OMP PRIVATE( p_CLIQWP,    p_REICE,     p_RELIQ,     p_TAUCLD_LW    )&
       !$OMP PRIVATE( p_TAUCLD_SW, p_SSACLD,    p_ASMCLD,    p_FSFCLD       )&
       !$OMP FIRSTPRIVATE( IRNG                                             )&
       !$OMP COLLAPSE( 2                                                    )&
       !$OMP SCHEDULE( DYNAMIC, 8                                           )
       DO J=1, State_Grid%NY
       DO I=1, State_Grid%NX

          ! Avoid array temporaries in the subroutine call (bmy, 6/3/15)
          ! These arrays are used by both MCICA_SUBCOL_LW and MCICA_SUBCOL_SW
          p_PCENTER = PCENTER(I,J,:)
          p_CLDFR   = CLDFR  (I,J,:)
          p_CICEWP  = CICEWP (I,J,:)
          p_CLIQWP  = CLIQWP (I,J,:)
          p_REICE   = REICE  (I,J,:)
          p_RELIQ   = RELIQ  (I,J,:)

          !-------------------------------------------------------------
          ! Long-wave radiation
          !-------------------------------------------------------------
          IF (Input_Opt%LLWRAD) THEN

             ! Avoid array temporaries in the subroutine call (bmy, 6/3/15)
             ! These arrays are only used in MCICA_SUBCOL_LW
             p_TAUCLD_LW = TAUCLD_LW(:,I,J,:)

             ! Call MCICA longwave
             CALL MCICA_SUBCOL_LW( &
                  !-------------------------------------
                  ! Inputs
                  ONECOL,        &
                  State_Grid%NZ, &
                  ICLDMCL,       &
                  SEEDLW,        &
                  IRNG,          &
                  p_PCENTER,     &
                  p_CLDFR,       &
                  p_CICEWP,      &
                  p_CLIQWP,      &
                  p_REICE,       &
                  p_RELIQ,       &
                  p_TAUCLD_LW,   &
                  !-------------------------------------
                  ! Outputs
                  CLDFMCL_LW0,  &
                  CIWPMCL_LW0,  &
                  CLWPMCL_LW0,  &
                  REICMCL0,     &
                  RELQMCL0,     &
                  TAUCMCL_LW0 )

             ! Copy back into 3-D arrays
             CLDFMCL_LW(:,I,J,:) = CLDFMCL_LW0(:,1,:)
             CIWPMCL_LW(:,I,J,:) = CIWPMCL_LW0(:,1,:)
             CLWPMCL_LW(:,I,J,:) = CLWPMCL_LW0(:,1,:)
             TAUCMCL_LW(:,I,J,:) = TAUCMCL_LW0(:,1,:)

          ENDIF

          !-------------------------------------------------------------
          ! Short-wave radiation
          !-------------------------------------------------------------
          IF (Input_Opt%LSWRAD) THEN

             ! Avoid array temporaries in the subroutine call (bmy, 6/3/15)
             ! These arrays are only used in MCICA_SUBCOL_SW
             p_TAUCLD_SW = TAUCLD_SW(:,I,J,:)
             p_SSACLD    = SSACLD   (:,I,J,:)
             p_ASMCLD    = ASMCLD   (:,I,J,:)
             p_FSFCLD    = FSFCLD   (:,I,J,:)

             ! Call MCICA shortwave
             CALL MCICA_SUBCOL_SW( &
                  !-------------------------------------
                  ! Inputs
                  ONECOL,        &
                  State_Grid%NZ, &
                  ICLDMCL,       &
                  SEEDSW,        &
                  IRNG,          &
                  p_PCENTER,     &
                  p_CLDFR,       &
                  p_CICEWP,      &
                  p_CLIQWP,      &
                  p_REICE,       &
                  p_RELIQ,       &
                  p_TAUCLD_SW,   &
                  p_SSACLD,      &
                  p_ASMCLD,      &
                  p_FSFCLD,      &
                  !-------------------------------------
                  ! Outputs
                  CLDFMCL_SW0,   &
                  CIWPMCL_SW0,   &
                  CLWPMCL_SW0,   &
                  REICMCL0,      &
                  RELQMCL0,      &
                  TAUCMCL_SW0,   &
                  SSACMCL0,      &
                  ASMCMCL0,      &
                  FSFCMCL0  )

             ! Copy back into 3-D arrays
             CLDFMCL_SW(:,I,J,:) = CLDFMCL_SW0(:,1,:)
             CIWPMCL_SW(:,I,J,:) = CIWPMCL_SW0(:,1,:)
             CLWPMCL_SW(:,I,J,:) = CLWPMCL_SW0(:,1,:)
             TAUCMCL_SW(:,I,J,:) = TAUCMCL_SW0(:,1,:)
             SSACMCL   (:,I,J,:) = SSACMCL0   (:,1,:)
             ASMCMCL   (:,I,J,:) = ASMCMCL0   (:,1,:)
             FSFCMCL   (:,I,J,:) = FSFCMCL0   (:,1,:)

          ENDIF

          ! these should be independent of LW and SW
          ! simply rearranged by the MCICA routine
          REICMCL(I,J,:) = REICMCL0(1,:)
          RELQMCL(I,J,:) = RELQMCL0(1,:)
       ENDDO
       ENDDO
       !$OMP END PARALLEL DO

    ENDIF !DO MCICA CLOUDS

    ! Number of columns which fail to converge - initialize to zero
    N_Failed = 0

    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I,   J,       UFLX,         DFLX,         HR             )&
    !$OMP PRIVATE( UFLXC,        DFLXC,        HRC,          DUFLX_DT       )&
    !$OMP PRIVATE( DUFLXC_DT,    ECAER,        SWUFLX,       SWDFLX         )&
    !$OMP PRIVATE( SWHR,         SWUFLXC,      SWDFLXC,      SWHRC          )&
    !$OMP PRIVATE( p_PCENTER,    p_PLEV,       p_TLAY,       p_TLEV         )&
    !$OMP PRIVATE( p_H2OVMR,     p_O3VMR,      p_CO2VMR,     p_CH4VMR       )&
    !$OMP PRIVATE( p_N2OVMR,     p_O2VMR,      p_CFC11VMR,   p_CFC12VMR     )&
    !$OMP PRIVATE( p_CFC22VMR,   p_CCL4VMR,    p_RTEMISS,    p_REICMCL      )&
    !$OMP PRIVATE( p_RELQMCL,    p_CLDFMCL_LW, p_TAUCMCL_LW, p_CIWPMCL_LW   )&
    !$OMP PRIVATE( p_CLWPMCL_LW, p_TAUAER_LW,  p_CLDFMCL_SW, p_TAUCMCL_SW   )&
    !$OMP PRIVATE( p_SSACMCL,    p_ASMCMCL,    p_FSFCMCL,    p_CIWPMCL_SW   )&
    !$OMP PRIVATE( p_CLWPMCL_SW, p_TAUAER_SW,  p_SSAAER,     p_ASMAER       )&
    !$OMP PRIVATE( p_SUNCOS,     dtadj,        HRdyn,        HRstrat        )&
    !$OMP PRIVATE( RHOA,         RHOB,         RHOSUM,       StratImbal     )&
    !$OMP PRIVATE( HR_P,         p_TLAY_P,     I_PC,         p_TLAY_0       )&
    !$OMP PRIVATE( UFLXC_P,      DFLXC_P,      UFLX_P,       DFLX_P         )&
    !$OMP PRIVATE( TSadj_adapt,  TSadj,        i_Iter,       L              )&
    !$OMP PRIVATE( p_TLAY_SW,    p_TLEV_SW,    Do_Adjust                    )&
    !$OMP PRIVATE( last_max,     curr_max,     i_max,    last_max_stored    )&
    !$OMP REDUCTION( +:N_Failed                                             )&
    !$OMP COLLAPSE( 2                                                       )&
    !$OMP SCHEDULE( DYNAMIC, 8                                              )
    DO J=1, State_Grid%NY
    DO I=1, State_Grid%NX

       ! Avoid arrray temporaries in subroutines (bmy, 6/3/15)
       ! These variables are used in both RRTMG_LW and RRTMG_SW
       p_PCENTER  = PCENTER (I,J,:)
       p_PLEV     = PLEV    (I,J,:)
       p_TLAY     = TLAY    (I,J,:)
       p_TLEV     = TLEV    (I,J,:)
       p_H2OVMR   = H2OVMR  (I,J,:)
       p_O3VMR    = O3VMR   (I,J,:)
       p_CO2VMR   = CO2VMR  (I,J,:)
       p_CH4VMR   = CH4VMR  (I,J,:)
       p_N2OVMR   = N2OVMR  (I,J,:)
       p_O2VMR    = O2VMR   (I,J,:)
       p_CFC11VMR = CFC11VMR(I,J,:)
       p_CFC12VMR = CFC12VMR(I,J,:)
       p_CFC22VMR = CFC22VMR(I,J,:)
       p_CCL4VMR  = CCL4VMR (I,J,:)
       p_RTEMISS  = RTEMISS (I,J,:)
       p_REICMCL  = REICMCL (I,J,:)
       p_RELQMCL  = RELQMCL (I,J,:)

       ! For shortwave calculations we need to neglect the strat.
       ! adjustment (otherwise inconsistent with baseline)
       p_TLAY_SW = TLAY_SW(I,J,:)
       p_TLEV_SW = TLEV_SW(I,J,:)

       !--------------------------------------------------------------
       ! RRTMG - Longwave radiation
       !--------------------------------------------------------------
       IF (Input_Opt%LLWRAD) THEN

          ! Avoid array temporaries in subroutine calls (bmy, 6/3/15)
          ! These arrays are only used in RRTMG_LW
          p_CLDFMCL_LW = CLDFMCL_LW(:,I,J,:  )
          p_TAUCMCL_LW = TAUCMCL_LW(:,I,J,:  )
          p_CIWPMCL_LW = CIWPMCL_LW(:,I,J,:  )
          p_CLWPMCL_LW = CLWPMCL_LW(:,I,J,:  )
          p_TAUAER_LW  = TAUAER_LW (  I,J,:,:)

          ! Call RRTMG for longwave radiation
          CALL RRTMG_LW( &
               !-------------------------------------
               ! Inputs
               ONECOL,        &
               State_Grid%NZ, &
               ICLDMCL,       &
               IDRV,          &
               p_PCENTER,     &
               p_PLEV,        &
               p_TLAY,        &
               p_TLEV,        &
               TSFC(I,J),     &
               p_H2OVMR,      &
               p_O3VMR,       &
               p_CO2VMR,      &
               p_CH4VMR,      &
               p_N2OVMR,      &
               p_O2VMR,       &
               p_CFC11VMR,    &
               p_CFC12VMR,    &
               p_CFC22VMR,    &
               p_CCL4VMR,     &
               p_RTEMISS,     &
               INFLGLW,       &
               ICEFLGLW,      &
               LIQFLGLW,      &
               p_CLDFMCL_LW,  &
               p_TAUCMCL_LW,  &
               p_CIWPMCL_LW,  &
               p_CLWPMCL_LW,  &
               p_REICMCL,     &
               p_RELQMCL,     &
               p_TAUAER_LW,   &
               !-------------------------------------
               ! Outputs
               UFLX,          &
               DFLX,          &
               HR,            &
               UFLXC,         &
               DFLXC,         &
               HRC,           &
               DUFLX_DT,      &
               DUFLXC_DT )

          ! Copy back into 3-D arrays
          LW_UFLUX (I,J,:) = UFLX (1,:)
          LW_DFLUX (I,J,:) = DFLX (1,:)
          LW_UFLUXC(I,J,:) = UFLXC(1,:)
          LW_DFLUXC(I,J,:) = DFLXC(1,:)

       ENDIF                  !LW

       !--------------------------------------------------------------
       ! RRTMG - Shortwave radiation
       !--------------------------------------------------------------
       IF (Input_Opt%LSWRAD) THEN

          !### Debug output
          !write(6,*) 'SWSHIZ',TAUAER_SW(I,J,1,5),SWUFLX(1,1),SWDFLX(1,1), &
          !           SWUFLXC(1,1),SWDFLXC(1,1)

          ! Avoid array temporaries in subroutine calls (bmy, 6/3/15)
          ! These arrays are only used in RRTMG_SW
          p_SUNCOS     = SUNCOS    (  I,J,:  )
          p_CLDFMCL_SW = CLDFMCL_SW(:,I,J,:  )
          p_TAUCMCL_SW = TAUCMCL_SW(:,I,J,:  )
          p_SSACMCL    = SSACMCL   (:,I,J,:  )
          p_ASMCMCL    = ASMCMCL   (:,I,J,:  )
          p_FSFCMCL    = FSFCMCL   (:,I,J,:  )
          p_CIWPMCL_SW = CIWPMCL_SW(:,I,J,:  )
          p_CLWPMCL_SW = CLWPMCL_SW(:,I,J,:  )
          p_TAUAER_SW  = TAUAER_SW (  I,J,:,:)
          p_SSAAER     = SSAAER    (  I,J,:,:)
          p_ASMAER     = ASMAER    (  I,J,:,:)

          ! Call RRTMG for shortwave radiation
          CALL RRTMG_SW( &
               !-------------------------------------
               ! Inputs
               ONECOL,         &
               State_Grid%NZ,  &
               ICLDMCL,        &
               p_PCENTER,      &
               p_PLEV,         &
               p_TLAY_SW,      &
               p_TLEV_SW,      &
               TSFC(I,J),      &
               p_H2OVMR,       &
               p_O3VMR,        &
               p_CO2VMR,       &
               p_CH4VMR,       &
               p_N2OVMR,       &
               p_O2VMR,        &
               ALBDIRVIS(I,J), &
               ALBDIFVIS(I,J), &
               ALBDIRNIR(I,J), &
               ALBDIFNIR(I,J), &
               p_SUNCOS,       &
               ADJES,          &
               DOY,            &
               SCON,           &
               INFLGSW,        &
               ICEFLGSW,       &
               LIQFLGSW,       &
               p_CLDFMCL_SW,   &
               p_TAUCMCL_SW,   &
               p_SSACMCL,      &
               p_ASMCMCL,      &
               p_FSFCMCL,      &
               p_CIWPMCL_SW,   &
               p_CLWPMCL_SW,   &
               p_REICMCL,      &
               p_RELQMCL,      &
               p_TAUAER_SW,    &
               p_SSAAER,       &
               p_ASMAER,       &
               !-------------------------------------
               ! Outputs
               ECAER,          &
               SWUFLX,         &
               SWDFLX,         &
               SWHR,           &
               SWUFLXC,        &
               SWDFLXC,        &
               SWHRC    )

          ! Copy back into 3-D arrays
          SW_UFLUX (I,J,:) = SWUFLX (1,:)
          SW_DFLUX (I,J,:) = SWDFLX (1,:)
          SW_UFLUXC(I,J,:) = SWUFLXC(1,:)
          SW_DFLUXC(I,J,:) = SWDFLXC(1,:)

       ENDIF !SW

       ! If we are including stratospheric adjustment, we need
       ! to repeat calculations using the approach outlined in
       ! Maycock et al. (2011)
       If (Store_DHR .or. Calc_DeltaT) Then
          If (Store_DHR) Then
             ! Assume that dT/dt is ~ 0; therefore the dynamical
             ! heating rate is approximately -1x the net radiative
             ! heating rate
             Do L=1,State_Grid%NZ
                HRdyn(L) = -1.0e+0_RB * (HR(1,L) + SWHR(1,L))
             End Do
             ! Store in the output array
             HR_3D(I,J,:) = HRdyn(:)
          Else If (Calc_DeltaT.and.Input_Opt%RRTMG_SEFDH) Then
             ! Only performed on the baseline call
             ! Read the heating rate from the archived data
             HRdyn(:) = HR_3D(I,J,:)
             ! Update delta-T using simple forward Euler
             Do L=1,State_Grid%NZ
                If (State_Met%InStratosphere(I,J,L)) Then
                   ! March forward to end of the coming time step
                   DT_3D(I,J,L) = DT_3D(I,J,L) + (DT_days * (HR(1,L) + SWHR(1,L) + HRdyn(L)))
                Else
                   ! Relax temperature adjustment to zero
                   ! outside the stratosphere
                   DT_3D(I,J,L) = DT_3D(I,J,L) * Relax_Factor
                End If
             End Do
          Else If (Calc_DeltaT.and.Input_Opt%RRTMG_FDH) Then
             ! Read the heating rate from the archived data
             HRdyn(:) = HR_3D(I,J,:)
             ! Assume we start in an imbalanced state
             StratImbal = .True.
             ! Cumulative integration time so far in days
             dtadj = 0.0d0
             ! Iteration counter
             i_iter = 0
             ! Initial time step (days)
             tsadj_adapt = tsadj_max
             last_max = 0.0d0
             last_max_stored = 0.0d0 ! Debug
             ! Define which region we perform adjustment in
             Do_Adjust(:) = State_Met%InStratosphere(I,J,:)
             If (Input_Opt%RRTMG_SA_TOA) Then
                 Do L = 1, State_Grid%NZ
                     Do_Adjust(L) = (.not. State_Met%InTroposphere(I,J,L))
                 End Do
             End If
             Do While (StratImbal)
                i_iter = i_iter + 1
                ! Reset net stratospheric heating rate
                HRstrat(:) = 0.0e+0_RB
                StratImbal = .False.

                ! Store temperatures at the start of the step
                Do L=1,State_Grid%NZ
                   p_TLAY_0(L) = p_TLAY(L)
                End Do

                ! Perform RK4 integration forward in time
                ! Estimate heating rate at each of the 4 points
                Do I_PC = 1, N_PC
                   ! Estimate heating rate using "current" conditions
                   ! Can be skipped if i_iter == 1 because we just ran
                   ! the longwave calculation
                   If ((I_PC.gt.1).or.(i_iter.gt.1)) Then
                      ! Reinterpolate temperatures
                      p_TLEV(1) = p_TLAY(1)
                      p_TLEV(State_Grid%NZ+1) = p_TLAY(State_Grid%NZ)
                      Do L=2,State_Grid%NZ
                         RHOA = p_PCENTER(L-1)/(GCAIR*p_TLAY(L-1))
                         RHOB = p_PCENTER(L  )/(GCAIR*p_TLAY(L  ))
                         RHOSUM = RHOA+RHOB
                         p_TLEV(L) = (RHOA*p_TLAY(L-1)+ &
                                      RHOB*p_TLAY(L  ))/RHOSUM
                      End Do

                      ! Recalculate LW RT and heating
                      CALL RRTMG_LW( &
                           !-------------------------------------
                           ! Inputs
                           ONECOL,        &
                           State_Grid%NZ, &
                           ICLDMCL,       &
                           IDRV,          &
                           p_PCENTER,     &
                           p_PLEV,        &
                           p_TLAY,        &
                           p_TLEV,        &
                           TSFC(I,J),     &
                           p_H2OVMR,      &
                           p_O3VMR,       &
                           p_CO2VMR,      &
                           p_CH4VMR,      &
                           p_N2OVMR,      &
                           p_O2VMR,       &
                           p_CFC11VMR,    &
                           p_CFC12VMR,    &
                           p_CFC22VMR,    &
                           p_CCL4VMR,     &
                           p_RTEMISS,     &
                           INFLGLW,       &
                           ICEFLGLW,      &
                           LIQFLGLW,      &
                           p_CLDFMCL_LW,  &
                           p_TAUCMCL_LW,  &
                           p_CIWPMCL_LW,  &
                           p_CLWPMCL_LW,  &
                           p_REICMCL,     &
                           p_RELQMCL,     &
                           p_TAUAER_LW,   &
                           !-------------------------------------
                           ! Outputs
                           UFLX,          &
                           DFLX,          &
                           HR,            &
                           UFLXC,         &
                           DFLXC,         &
                           HRC,           &
                           DUFLX_DT,      &
                           DUFLXC_DT )
                   End If ! I_PC > 1 or i_iter > 1

                   ! Store the gradient (heating rate) from each calculation
                   HR_P(I_PC,:) = HR(1,:)

                   ! If this is the last calculation, store the output
                   ! All non-baseline calculations will use these temperatures
                   ! if convergence has been reached
                   If (I_PC == N_PC) Then
                      p_TLAY_P(:)  = p_TLAY(:)
                      ! Also store the fluxes for transfer to the 3-D arrays
                      UFLX_P(1,:)  = UFLX(1,:)
                      DFLX_P(1,:)  = DFLX(1,:)
                      UFLXC_P(1,:) = UFLXC(1,:)
                      DFLXC_P(1,:) = DFLXC(1,:)
                   End If

                   ! Update the heating rate and layer temperatures
                   ! Recall that for RK4, we will perform 4 estimates
                   ! Estimate 1: heating rate at t = T + 0
                   ! Estimate 2: heating rate at t = T + dt/2, projected 1st order from t = T using estimate 1
                   ! Estimate 3: heating rate at t = T + dt/2, projected 1st order from t = T using estimate 2
                   ! Estimate 4: heating rate at t = T + dt,   projected 1st order from t = T using estimate 3
                   ! Choose how far to project forward for the NEXT RK4 step
                   If ((I_PC == 1).or.(I_PC == 2)) Then
                      ! 2nd and 3rd evaluation to take place at t = T + dt/2
                      tsadj = tsadj_adapt / 2.0
                   Else
                      ! 4th evaluation to take place at t = T + dt
                      tsadj = tsadj_adapt
                   End If

                   ! If this is the last calculation, use the RK4 estimate of the heating rate
                   If (I_PC == N_PC) Then
                      HR(1,:) = (1.0/6.0) *        &
                                ( HR_P(1,:)      + &
                                 (HR_P(2,:)*2.0) + &
                                 (HR_P(3,:)*2.0) + &
                                  HR_P(4,:)        )
                   End If                   
                  
                   ! Reset
                   HRstrat(:) = 0.0e+0_RB
                   Do L=1,State_Grid%NZ
                      If (Do_Adjust(L)) Then
                         ! This should be approaching zero over time
                         HRstrat(L) = HR(1,L) + SWHR(1,L) + HRdyn(L)
                         ! Update layer temperature by projecting forward
                         ! from the temperature at the start of the calculation
                         ! loop (p_TLAY_0)
                         p_TLAY(L) = (TSadj_adapt * HRstrat(L)) + p_TLAY_0(L)
                      End If
                   End Do ! L = 1, State-Grid%NZ
                End Do ! I_PC = 1, N_PC
  
                ! RK4 calculations now complete - move forward one timestep
                dtadj = dtadj + tsadj_adapt
 
                ! Check how close we are to equilibrium
                i_max = MaxLoc(Abs(HRstrat),1)
                curr_max = HRstrat(i_max)
                StratImbal = (Abs(curr_max) > HRmax)

                ! Is the net heating rate ~0?
                If (.not.StratImbal) Exit
                ! Are we oscillating? If so - reduce time step
                If ((i_iter.gt.1) .and. (((curr_max.gt.0) .and. (last_max.lt.0)) .or. &
                                        (((curr_max.lt.0) .and. (last_max.gt.0))))) Then
                    tsadj_adapt = max(tsadj_adapt/2.0,tsadj_min)
                End If
                last_max_stored = last_max
                last_max = curr_max
                ! Are we taking too long to reach equilibrium?
                If (dtadj > dtadj_max) Exit
             End Do ! While StratImbal

             ! If convergence failed, record that
             If (StratImbal) N_Failed = N_Failed + 1

             ! Store the flux arrays and delta-T from the final
             ! RK4 sub-calculation. This ensures that the fluxes 
             ! and layer temperatures are all consistent. The
             ! alternative would be to run a final calculation
             ! using the "final" layer temperatures, but this would
             ! require yet another LW flux calculation.
             LW_UFLUX (I,J,:) = UFLX_P(1,:)
             LW_DFLUX (I,J,:) = DFLX_P(1,:)
             LW_UFLUXC(I,J,:) = UFLXC_P(1,:)
             LW_DFLUXC(I,J,:) = DFLXC_P(1,:)
             DT_3D(I,J,:) = p_TLAY_P(:) - TLAY(I,J,:)
          End If ! Calc_DeltaT
       End If
    ENDDO !State_Grid%NX
    ENDDO !State_Grid%NY
    !$OMP END PARALLEL DO

    If (Calc_DeltaT) Then
       ! Warn the user if there were failed columns
       If (N_Failed > 0) Then
          N_Column = State_Grid%NX*State_Grid%NY
          Write(ErrMsg,'(a,I6,a,I6,a,I6)') 'RRTMG FDH routine failed to converge for ',N_Failed, &
                                        ' of ',N_Column,' columns on CPU ', Input_Opt%thisCPU
          If (N_Failed .gt. (N_Column/10)) Then
              Call Log_Msg(Trim(ErrMsg),'WARNING','Do_RRTMG_Rad_Transfer')
          Else
              Call Log_Msg(Trim(ErrMsg),'INFO','Do_RRTMG_Rad_Transfer')
          End If
       Else
          Call Log_Msg('FDH calculation succeeded in every column','DEBUG','Do_RRTMG_Rad_Transfer')
       End If
    End If

    ! OUTPUT RADIATION VARIABLES TO DIAGNOSTIC
    ! IF CALC WITH AEROSOLS AND GASES COMPLETED
    ! USE ISPECMENU (REFERENCES THE INPUT.GEOS.RAD LIST)
    ! TO DETERMINE WHICH FLUX HAS BEEN CALCULATED
    ! OUTPUT DIAGNOSTIC INDEX IS ISPECMENU+1 (ISPECMENU=0 FOR BASELINE)
    OUTIDX = ISPECMENU + 1

    !FIRST CHECK IF WE HAVE ALREADY OUTPUT AEROSOL DIAGNOSTICS
    !(I.E. IF BOTH ALL-SKY AND CLEAR-SKY ARE SWITCHED ON)
    IF ((Input_Opt%LSKYRAD(1)).AND.(Input_Opt%LSKYRAD(2))) THEN
       !WE ONLY NEED TO OUTPUT DURING ONE OF THESE, SO DONT WHEN ICLD=0
       IF (ICLD.EQ.0) THEN
          LOUTPUTAERO=.FALSE.
       ENDIF
    ENDIF

    ! Set the state_diag index corresponding to BASE. The BASE
    ! fluxes are always calculated no matter what outputs are set
    ! in HISTORY.rc since they are needed here. They are also
    ! calculated prior to all other outputs. The index always
    ! corresponds to 1.
    baseIndex = 1

    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I,      J,      LL,      W                               )&
    !$OMP PRIVATE( AODTMP, SSATMP, ASYMTMP                                  )&
    !$OMP PRIVATE( AODOUT, SSAOUT, ASYMOUT                                  )&
    !$OMP PRIVATE( iTrop                                                    )&
    !$OMP COLLAPSE( 2                                                       )&
    !$OMP SCHEDULE( DYNAMIC, 8                                              )
    DO J=1,State_Grid%NY
    DO I=1,State_Grid%NX

       !================================================================
       ! %%%%% HISTORY (aka netCDF diagnostics) %%%%%
       !================================================================

       ! Get the tropopause level
       iTrop = State_Met%TropLev(I,J)

       !================================================================
       ! Save clear-sky and all-sky fluxes from RRTMG [W/m2]
       !================================================================
       IF ( ICLD > 0 ) THEN

          !-------------------------------------------------------
          !ALL-SKY (WE GET CLEAR-SKY WITH THIS TOO)
          !N.B. UPWELLING SHOULD BE NEGATIVE AS DOWN IS +VE
          !-------------------------------------------------------

          ! All-sky SW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadAllSkySWTOA ) THEN
             State_Diag%RadAllSkySWTOA(I,J,iNcDiag) = &
                  -SW_UFLUX(I,J,State_Grid%NZ+1)
          ENDIF

          ! All-sky SW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadAllSkySWTrop ) THEN
             State_Diag%RadAllSkySWTrop(I,J,iNcDiag) = &
                  SW_DFLUX(I,J,iTrop)-SW_UFLUX(I,J,iTrop)
          ENDIF

          ! All-sky SW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadAllSkySWSurf ) THEN
             State_Diag%RadAllSkySWSurf(I,J,iNcDiag) = &
                  SW_DFLUX(I,J,1)
          ENDIF

          ! All-sky LW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadAllSkyLWTOA ) THEN
             State_Diag%RadAllSkyLWTOA(I,J,iNcDiag) = &
                  -LW_UFLUX(I,J,State_Grid%NZ+1)
          ENDIF

          ! All-sky LW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadAllSkyLWTrop ) THEN
             State_Diag%RadAllSkyLWTrop(I,J,iNcDiag) = &
                  LW_DFLUX(I,J,iTrop)-LW_UFLUX(I,J,iTrop)
          ENDIF

          ! All-sky LW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadAllSkyLWSurf ) THEN
             State_Diag%RadAllSkyLWSurf(I,J,iNcDiag) = &
                  LW_DFLUX(I,J,1)
          ENDIF

          ! Clear-sky SW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWTOA ) THEN
             State_Diag%RadClrSkySWTOA(I,J,iNcDiag) = &
                  -SW_UFLUXC(I,J,State_Grid%NZ+1)
          ENDIF

          ! Clear-sky SW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWTrop ) THEN
             State_Diag%RadClrSkySWTrop(I,J,iNcDiag) = &
                  SW_DFLUXC(I,J,iTrop)-SW_UFLUXC(I,J,iTrop)
          ENDIF

          ! Clear-sky SW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWSurf ) THEN
             State_Diag%RadClrSkySWSurf(I,J,iNcDiag) = &
                  SW_DFLUXC(I,J,1)
          ENDIF

          ! Clear-sky LW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWTOA ) THEN
             State_Diag%RadClrSkyLWTOA(I,J,iNcDiag) = &
                  -LW_UFLUXC(I,J,State_Grid%NZ+1)
          ENDIF

          ! Clear-sky LW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWTrop ) THEN
             State_Diag%RadClrSkyLWTrop(I,J,iNcDiag) = &
                  LW_DFLUXC(I,J,iTrop)-LW_UFLUXC(I,J,iTrop)
          ENDIF

          ! Clear-sky LW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWSurf ) THEN
             State_Diag%RadClrSkyLWSurf(I,J,iNcDiag) = &
                  LW_DFLUXC(I,J,1)
          ENDIF

       ELSE

          !-------------------------------------------------------
          ! CLEAR-SKY (RUNNING WITH CLOUDS OFF)
          !-------------------------------------------------------

          ! Clear-sky SW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWTOA ) THEN
             State_Diag%RadClrSkySWTOA(I,J,iNcDiag) = &
                  -SW_UFLUXC(I,J,State_Grid%NZ+1)
          ENDIF

          ! Clear-sky SW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWTrop ) THEN
             State_Diag%RadClrSkySWTrop(I,J,iNcDiag) = &
                  SW_DFLUXC(I,J,iTrop)-SW_UFLUXC(I,J,iTrop)
          ENDIF

          ! Clear-sky SW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWSurf ) THEN
             State_Diag%RadClrSkySWSurf(I,J,iNcDiag) = &
                  SW_DFLUXC(I,J,1)
          ENDIF

          ! Clear-sky LW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWTOA ) THEN
             State_Diag%RadClrSkyLWTOA(I,J,iNcDiag) = &
                  -LW_UFLUXC(I,J,State_Grid%NZ+1)
          ENDIF

          ! Clear-sky LW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWTrop ) THEN
             State_Diag%RadClrSkyLWTrop(I,J,iNcDiag) = &
                  LW_DFLUXC(I,J,iTrop)-LW_UFLUXC(I,J,iTrop)
          ENDIF

          ! Clear-sky LW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWSurf ) THEN
             State_Diag%RadClrSkyLWSurf(I,J,iNcDiag) = &
                  LW_DFLUXC(I,J,1)
          ENDIF

       ENDIF

       !-------------------------------------------------------
       ! If not BASE, the subtract flux just calculated from BASE
       !-------------------------------------------------------
       IF ( iSpecMenu > 0 ) THEN

          ! All-sky SW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadAllSkySWTOA ) THEN
             State_Diag%RadAllSkySWTOA(I,J,iNcDiag) = &
                State_Diag%RadAllSkySWTOA(I,J,baseIndex) - &
                State_Diag%RadAllSkySWTOA(I,J,iNcDiag)
          ENDIF

          ! All-sky SW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadAllSkySWTrop ) THEN
             State_Diag%RadAllSkySWTrop(I,J,iNcDiag) = &
                State_Diag%RadAllSkySWTrop(I,J,baseIndex) - &
                State_Diag%RadAllSkySWTrop(I,J,iNcDiag)
          ENDIF

          ! All-sky SW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadAllSkySWSurf ) THEN
             State_Diag%RadAllSkySWSurf(I,J,iNcDiag) = &
                State_Diag%RadAllSkySWSurf(I,J,baseIndex) - &
                State_Diag%RadAllSkySWSurf(I,J,iNcDiag)
          ENDIF

          ! All-sky LW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadAllSkyLWTOA ) THEN
             State_Diag%RadAllSkyLWTOA(I,J,iNcDiag) = &
                State_Diag%RadAllSkyLWTOA(I,J,baseIndex) - &
                State_Diag%RadAllSkyLWTOA(I,J,iNcDiag)
          ENDIF

          ! All-sky LW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadAllSkyLWTrop ) THEN
             State_Diag%RadAllSkyLWTrop(I,J,iNcDiag) = &
                State_Diag%RadAllSkyLWTrop(I,J,baseIndex) - &
                State_Diag%RadAllSkyLWTrop(I,J,iNcDiag)
          ENDIF

          ! All-sky LW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadAllSkyLWSurf ) THEN
             State_Diag%RadAllSkyLWSurf(I,J,iNcDiag) = &
                State_Diag%RadAllSkyLWSurf(I,J,baseIndex) - &
                State_Diag%RadAllSkyLWSurf(I,J,iNcDiag)
          ENDIF

          ! Clear-sky SW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWTOA ) THEN
             State_Diag%RadClrSkySWTOA(I,J,iNcDiag) = &
                State_Diag%RadClrSkySWTOA(I,J,baseIndex) - &
                State_Diag%RadClrSkySWTOA(I,J,iNcDiag)
          ENDIF

          ! Clear-sky SW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWTrop ) THEN
             State_Diag%RadClrSkySWTrop(I,J,iNcDiag) = &
                State_Diag%RadClrSkySWTrop(I,J,baseIndex) - &
                State_Diag%RadClrSkySWTrop(I,J,iNcDiag)
          ENDIF

          ! Clear-sky SW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadClrSkySWSurf ) THEN
             State_Diag%RadClrSkySWSurf(I,J,iNcDiag) = &
                State_Diag%RadClrSkySWSurf(I,J,baseIndex) - &
                State_Diag%RadClrSkySWSurf(I,J,iNcDiag)
          ENDIF

          ! Clear-sky LW flux @ TOA [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWTOA ) THEN
             State_Diag%RadClrSkyLWTOA(I,J,iNcDiag) = &
                State_Diag%RadClrSkyLWTOA(I,J,baseIndex) - &
                State_Diag%RadClrSkyLWTOA(I,J,iNcDiag)
          ENDIF

          ! Clear-sky LW flux @ tropopause [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWTrop ) THEN
             State_Diag%RadClrSkyLWTrop(I,J,iNcDiag) = &
                State_Diag%RadClrSkyLWTrop(I,J,baseIndex) - &
                State_Diag%RadClrSkyLWTrop(I,J,iNcDiag)
          ENDIF

          ! Clear-sky LW flux @ surface [W/m2]
          IF ( State_Diag%Archive_RadClrSkyLWSurf ) THEN
             State_Diag%RadClrSkyLWSurf(I,J,iNcDiag) = &
                State_Diag%RadClrSkyLWSurf(I,J,baseIndex) - &
                State_Diag%RadClrSkyLWSurf(I,J,iNcDiag)
          ENDIF

       ENDIF

       !-------------------------------------------------------
       ! Optics diagnostics (AOD, single scattering albedo, asymmetry param)
       ! There is one diagnostic per RRTMG output, excluding BASE, ozone, CH4,
       ! H2O, CO2, CFC, and N2O (hence OUTIDX > 7), and there is one
       ! diagnostic per RRTMG wavelength (up to Input_Opt%NWVSELECT).
       ! 2022-01-10: Added water vapor, CO2, CFC, and N2O (SDE)
       !-------------------------------------------------------

       !OUTPUT OPTICS FOR EACH AEROSOL...
       !CHECK THAT WE HAVE SOME AEROSOL TO OUTPUT
       !SKIP OUTIDX=1,2,3,4,5,6,7
       !(BASELINE, OZONE, CH4, H2O,CO2,CFC,N2O)
       IF ((OUTIDX.GE.8).AND.(LOUTPUTAERO)) THEN
          !INTERPOLATE TO THE REQUESTED WAVELENGTH
          DO W=1,Input_Opt%NWVSELECT
             AODTMP  = 0.0D0
             SSATMP  = 0.0D0
             ASYMTMP = 0.0D0
             AODOUT  = 0.0D0
             SSAOUT  = 0.0D0
             ASYMOUT = 0.0D0
             DO LL=1,State_Grid%NZ
                !CHECK AOD IS NON-ZERO BEFORE LOG...
                IF((TAUAERDIAG(I,J,LL,IRTWVSELECT(2,W)).GT.0).AND. &
                   (TAUAERDIAG(I,J,LL,IRTWVSELECT(1,W)).GT.0)) THEN
                   AODTMP=SNGL(TAUAERDIAG(I,J,LL,IRTWVSELECT(2,W))* &
                        ACOEF_RTWV(W)**(BCOEF_RTWV(W)*              &
                        LOG(TAUAERDIAG(I,J,LL,IRTWVSELECT(1,W))/    &
                        TAUAERDIAG(I,J,LL,IRTWVSELECT(2,W)))))
                   SSATMP=SNGL( CCOEF_RTWV(W)*                      &
                        SSAAERDIAG(I,J,LL,IRTWVSELECT(2,W))+        &
                        (1.0D0-CCOEF_RTWV(W))*                      &
                        SSAAERDIAG(I,J,LL,IRTWVSELECT(1,W)))
                   ASYMTMP=SNGL( CCOEF_RTWV(W)*                     &
                        ASMAERDIAG(I,J,LL,IRTWVSELECT(2,W))+        &
                        (1.0D0-CCOEF_RTWV(W))*                      &
                        ASMAERDIAG(I,J,LL,IRTWVSELECT(1,W)))
                   AODOUT=AODOUT+AODTMP
                   SSAOUT=SSAOUT+SSATMP*AODTMP
                   ASYMOUT=ASYMOUT+ASYMTMP*SSATMP*AODTMP
                ENDIF
             ENDDO !State_Grid%NZ
             !WE ARE SAVING COLUMN AVERAGED VALUES FOR EACH SPECIES
             !DIVIDE THROUGH BY AOD*SSA (AOD-SSA WEIGHTING ACCOUNTS FOR
             !GRIDBOXES)
             IF ( IS_SAFE_DIV(ASYMOUT,SSAOUT) ) THEN
                ASYMOUT=ASYMOUT/SSAOUT
             ENDIF
             !DIVIDE THROUGH BY AOD
             IF ( IS_SAFE_DIV(SSAOUT,AODOUT) ) THEN
                SSAOUT=SSAOUT/AODOUT
             ENDIF
             !offsetting output depending on wavelength

             ! Netcdf diagnostics
             IF ( State_Diag%Archive_RadOptics ) THEN
                IF ( W == 1 ) THEN
                   IF ( State_Diag%Archive_RADAODWL1 ) THEN
                      State_Diag%RADAODWL1(I,J,iNcDiag) = AODOUT
                   ENDIF
                   IF ( State_Diag%Archive_RADSSAWL1 ) THEN
                   State_Diag%RADSSAWL1(I,J,iNcDiag) = SSAOUT
                      ENDIF
                   IF ( State_Diag%Archive_RADAsymWL1 ) THEN
                      State_Diag%RADAsymWL1(I,J,iNcDiag) = ASYMOUT
                   ENDIF
                ELSEIF ( W == 2 ) THEN
                   IF ( State_Diag%Archive_RADAODWL2 ) THEN
                      State_Diag%RADAODWL2(I,J,iNcDiag) = AODOUT
                   ENDIF
                   IF ( State_Diag%Archive_RADSSAWL2 ) THEN
                      State_Diag%RADSSAWL2(I,J,iNcDiag) = SSAOUT
                   ENDIF
                   IF ( State_Diag%Archive_RADAsymWL2 ) THEN
                      State_Diag%RADAsymWL2(I,J,iNcDiag) = ASYMOUT
                   ENDIF
                ELSEIF ( W == 3 ) THEN
                   IF ( State_Diag%Archive_RADAODWL3 ) THEN
                      State_Diag%RADAODWL3(I,J,iNcDiag) = AODOUT
                   ENDIF
                   IF ( State_Diag%Archive_RADSSAWL3 ) THEN
                      State_Diag%RADSSAWL3(I,J,iNcDiag) = SSAOUT
                   ENDIF
                   IF ( State_Diag%Archive_RADASYMWL3 ) THEN
                      State_Diag%RADAsymWL3(I,J,iNcDiag) = ASYMOUT
                   ENDIF
                ENDIF
             ENDIF

          ENDDO !NWVSELECT
       ENDIF
    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

    ! Halt RRTMG timer (so that unit conv can be timed separately)
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_End( "RRTMG", RC )
    ENDIF

    ! Convert species units back to original unit
    CALL Convert_Spc_Units(                                                  &
         Input_Opt  = Input_Opt,                                             &
         State_Chm  = State_Chm,                                             &
         State_Grid = State_Grid,                                            &
         State_Met  = State_Met,                                             &
         mapping    = State_Chm%Map_Advect,                                  &
         new_units  = previous_units,                                        &
         RC         = RC                                                    )

    IF ( RC /= GC_SUCCESS ) THEN
       CALL GC_Error('Unit conversion error', RC, 'DO_RRTMG_RAD_TRANSFER')
       RETURN
    ENDIF

    ! Start RRTMG timer again
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_Start( "RRTMG", RC )
    ENDIF

    ! Nullify pointers
    Spc         => NULL()
    SPECMASK    => NULL()
    IRTWVSELECT => NULL()
    ACOEF_RTWV  => NULL()
    BCOEF_RTWV  => NULL()
    CCOEF_RTWV  => NULL()
    WVAA        => NULL()
    RTODAER     => NULL()
    RTSSAER     => NULL()
    RTASYMAER   => NULL()

  END SUBROUTINE DO_RRTMG_RAD_TRANSFER
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: do_rrtmg_all_outputs
!
! !DESCRIPTION: Calls Do_RRTMG_Rad_Transfer for the BASE output and
!  for each RRTMG output requested in HISTORY.rc, and updates the fixed
!  dynamical heating (FDH/SEFDH) temperature adjustment arrays.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Do_RRTMG_All_Outputs( thisDay,   thisMonth,  Input_Opt,         &
                                   State_Chm, State_Diag, State_Grid,        &
                                   State_Met, RC                            )
!
! !USES:
!
    USE ErrCode_Mod
    USE Input_Opt_Mod,  ONLY : OptInput
    USE State_Chm_Mod,  ONLY : ChmState
    USE State_Diag_Mod, ONLY : DgnState
    USE State_Grid_Mod, ONLY : GrdState
    USE State_Met_Mod,  ONLY : MetState
!
! !INPUT PARAMETERS:
!
    INTEGER,        INTENT(IN)    :: thisDay
    INTEGER,        INTENT(IN)    :: thisMonth
    TYPE(OptInput), INTENT(IN)    :: Input_Opt
    TYPE(GrdState), INTENT(IN)    :: State_Grid
    TYPE(MetState), INTENT(IN)    :: State_Met
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm
    TYPE(DgnState), INTENT(INOUT) :: State_Diag
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC
!
! !REVISION HISTORY:
!  03 Nov 2026 - R. Yantosca - Initial version
!  See the subsequent Git history with the gitk browser!
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    ! Scalars
    INTEGER            :: N

    ! Strings
    CHARACTER(LEN=255) :: errMsg, thisLoc

    !========================================================================
    ! Do_RRTMG_All_Outputs begins here!
    !========================================================================

    ! Initialize
    RC      = GC_SUCCESS
    errMsg  = ''
    thisLoc = &
     ' -> at Do_RRTMG_All_Outputs (in GeosCore/rrtmg_rad_transfer_mod.F90)'

    !========================================================================
    ! Prepare FDH arrays (allocated in Init_FDH_Arrays)
    !========================================================================
    IF ( Input_Opt%RRTMG_FDH ) THEN

       IF ( Input_Opt%RRTMG_SEFDH ) THEN
          ! Adjustment as previously projected to this time
          FDH_DT        = State_Chm%TStrat_Adj
          ! Will hold the end-of-step value
          FDH_DT_Update = 0.0d0
       ELSE
          FDH_DT        = 0.0d0
       ENDIF

       IF ( Input_Opt%Read_Dyn_Heating ) THEN
          FDH_HR = State_Met%DynHeating
       ELSE
          FDH_HR = 0.0d0
       ENDIF
    ENDIF

    State_Chm%RRTMG_iSeed = State_Chm%RRTMG_iSeed + 15

    !========================================================================
    ! Determine if we are doing clear-sky or all-sky.  Clear-sky is
    ! output with all-sky, so we just need to run once regardless of
    ! whether both are required or just one.
    !========================================================================
    IF ( Input_Opt%LSKYRAD(2) ) THEN
       State_Chm%RRTMG_iCld = 1         ! clouds are off
    ELSE
       State_Chm%RRTMG_iCld = 0         ! clouds are on
    ENDIF

    !========================================================================
    ! Calculation for each of the potential output types
    ! See: "Radiative transfer with RRTMG" at geos-chem.readthedocs.io
    !
    !   0=BASE and then...
    !   1=O3   2=O3T  3=ME   4=H2O  5=CO2  6=CFC  7=N2O  8=SU
    !   9=NI  10=AM  11=BC  12=OA  13=SS  14=DU  15=PM  16=ST
    !
    ! State_Diag%RadOutInd(1) will ALWAYS correspond to BASE due to how
    ! it is populated from HISTORY.rc (diaglist_mod.F90).  BASE is always
    ! calculated first since its flux is used to calculate other RRTMG
    ! flux diagnostics.
    !========================================================================

    !------------------------------------------------------------------------
    ! Calculate BASE first
    !------------------------------------------------------------------------
    N = 1

    IF ( Input_Opt%amIRoot ) THEN
       WRITE( 6, 520 ) State_Diag%RadOutName(N), State_Diag%RadOutInd(N)
    ENDIF

    ! Generate mask for species in RT
    CALL Set_SpecMask( State_Diag%RadOutInd(N), State_Chm )

    ! If FDH is used, this call computes the temperature adjustment
    ! (FDH_DT) and, unless read from file, the heating rate (FDH_HR)
    CALL Do_RRTMG_Rad_Transfer( thisDay    = thisDay,                        &
                                thisMonth  = thisMonth,                      &
                                iCld       = State_Chm%RRTMG_iCld,           &
                                iSpecMenu  = State_Diag%RadOutInd(N),        &
                                iNcDiag    = N,                              &
                                iSeed      = State_Chm%RRTMG_iSeed,          &
                                Input_Opt  = Input_Opt,                      &
                                State_Chm  = State_Chm,                      &
                                State_Diag = State_Diag,                     &
                                State_Grid = State_Grid,                     &
                                State_Met  = State_Met,                      &
                                DT_3D      = FDH_DT,                         &
                                HR_3D      = FDH_HR,                         &
                                RC         = RC                             )
    IF ( RC /= GC_SUCCESS ) THEN
       errMsg = 'Error encountered in "Do_RRTMG_Rad_Transfer", '          // &
                'for RRTMG output = ' // TRIM( State_Diag%RadOutName(N) )
       CALL GC_Error( errMsg, RC, thisLoc )
       RETURN
    ENDIF

    ! SEFDH: store the end-of-step adjustment computed by the BASE call,
    ! then reset to the start-of-step value for the remaining outputs.
    ! (This step was missing in GC-Classic; it is present in GCHP.)
    IF ( Input_Opt%RRTMG_SEFDH ) THEN
       FDH_DT_Update = FDH_DT
       FDH_DT        = State_Chm%TStrat_Adj
    ENDIF

    !------------------------------------------------------------------------
    ! Calculate for rest of outputs, if any.
    ! These calls read FDH_DT but do not overwrite it.
    !------------------------------------------------------------------------
    DO N = 2, State_Diag%nRadOut

       IF ( Input_Opt%amIRoot ) THEN
          WRITE( 6, 520 ) State_Diag%RadOutName(N), State_Diag%RadOutInd(N)
       ENDIF

       CALL Set_SpecMask( State_Diag%RadOutInd(N), State_Chm )

       CALL Do_RRTMG_Rad_Transfer( thisDay    = thisDay,                     &
                                   thisMonth  = thisMonth,                   &
                                   iCld       = State_Chm%RRTMG_iCld,        &
                                   iSpecMenu  = State_Diag%RadOutInd(N),     &
                                   iNcDiag    = N,                           &
                                   iSeed      = State_Chm%RRTMG_iSeed,       &
                                   Input_Opt  = Input_Opt,                   &
                                   State_Chm  = State_Chm,                   &
                                   State_Diag = State_Diag,                  &
                                   State_Grid = State_Grid,                  &
                                   State_Met  = State_Met,                   &
                                   DT_3D      = FDH_DT,                      &
                                   HR_3D      = FDH_HR,                      &
                                   RC         = RC                          )
       IF ( RC /= GC_SUCCESS ) THEN
          errMsg = 'Error encountered in "Do_RRTMG_Rad_Transfer", '       // &
                   'for RRTMG output = ' // TRIM( State_Diag%RadOutName(N) )
          CALL GC_Error( errMsg, RC, thisLoc )
          RETURN
       ENDIF
    ENDDO

520 FORMAT( 5x, '- Calling RRTMG to compute fluxes and optics: ',            &
            a4, ' (Index = ', i4.4, ')' )

    !========================================================================
    ! Archive FDH results
    ! NB: FDH_DT is the temperature adjustment either after equilibration
    ! (pure FDH) or at the start of the NEXT radiation time step (SEFDH)
    !========================================================================
    IF ( Input_Opt%RRTMG_SEFDH ) THEN
       FDH_DT = FDH_DT_Update
    ENDIF

    IF ( Input_Opt%RRTMG_FDH ) THEN
       IF ( State_Diag%Archive_DynHeating ) State_Diag%DynHeating = FDH_HR
       IF ( State_Diag%Archive_DTRad      ) State_Diag%DTRad      = FDH_DT
       IF ( Input_Opt%RRTMG_SEFDH         ) State_Chm%TStrat_Adj  = FDH_DT
    ENDIF

  END SUBROUTINE Do_RRTMG_All_Outputs
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: set_specmask
!
! !DESCRIPTION: Subroutine SET\_SPECMASK converts the species switches in the
!  input.mod radiation section into the list of species that should be passed
!  through to RRTMG. This must be done in a subtractive way, e.g. If we require
!  the DRE of sulfate then the baseline will contain all species and the
!  sulfate run will contain everything but sulfate, this way the contribution
!  of sulfate can be inferred. Therefore, all species are initially set to 1
!  and their inclusion results in SPECMASK for the particular species being
!  set to zero. (dar 10/2013)
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Set_SpecMask( iSpecRadMenu, State_Chm )
!
! !USES:
!
    USE State_Chm_Mod, ONLY : ChmState
!
! !INPUT PARAMETERS:
!
    INTEGER,        INTENT(IN)    :: iSpecRadMenu  ! Index of RRTMG flux output
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm     ! Chemistry state object
!
! !REVISION HISTORY:
!  18 Jun 2013 - D.A. Ridley - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    INTEGER :: N0,N,I,II,NXTRA,NASPECRAD

    ! Pointers
    INTEGER, POINTER :: SPECMASK(:)

    !=================================================================
    ! SET_SPECMASK begins here!
    !=================================================================

    !ISPECRADMENU IS THE INDEX OF THE SPECIES WITHIN THE INPUT MENU
    !THE INDEX OF SPECMASK INDICATES THE POSITION OF THE SPECIES IN
    !THE RT OPTICS ARRAY FOR THE AEROSOL
    !E.G. SO4 = 1 I.E. RTODAER(*,*,*,*,1)
    !
    !===FUNCTIONALITY FOR ADDING NEW SPECIES===
    !EXTRA SPECIES ARE ADDED AFTER NAER (BEFORE NDUST AND GASES)
    !SO WE NEED TO BUMP ALL THE SPECIES AFTER THAT BY NXTRA
    !WHERE NXTRA=NUMBER OF NEW SPECIES ADDED ABOVE THE STANDARD CODE
    !E.G. FOR UCX NSPECRAD=18 AND STS AND NAT ARE INCLUDED
    !IN RTODAER INDEX 8 AND 9, BEFORE DUST
    NXTRA = State_Chm%Phot%NSPECRAD - 16
    NASPECRAD = State_Chm%Phot%NASPECRAD

    ! Set pointer
    SPECMASK => State_Chm%Phot%SpecMask

    !CONVERT THE CURRENT SPECIES SELECTION FROM THE INPUT MENU INTO
    !THE REQUIRED SPECIES TO BE INCLUDED IN THE RRTMG CALCULATION
    SPECMASK(:)=1

    !IF ISPECRADMENU IS ZERO, WE JUST WANTED BASELINE, I.E. SPECMASK(:)=1
    IF ( ISpecRadMenu .GT. 0 ) THEN

       SELECT CASE( ISpecRadMenu )

       ! O3 = Ozone
       CASE( 1 )
          SPECMASK(NASPECRAD+1)=0 ! Stratospheric
          SPECMASK(NASPECRAD+2)=0 ! Tropospheric

       ! O3T = Tropospheric ozone only
       CASE( 2 )
          SPECMASK(NASPECRAD+2)=0 ! Tropospheric

       ! ME = Methane
       CASE( 3 )
          SPECMASK(NASPECRAD+3)=0

       ! H2O = Water vapor
       CASE( 4 )
          SPECMASK(NASPECRAD+4)=0

       ! CO2 = Carbon dioxide
       CASE( 5 )
          SPECMASK(NASPECRAD+5)=0

       ! CFC = Chlorofluorocarbons
       CASE( 6 )
          SPECMASK(NASPECRAD+6)=0

       ! N2O = Nitrous oxide
       CASE( 7 )
          SPECMASK(NASPECRAD+7)=0

       ! SU = Sulfate
       CASE( 8 )
          SPECMASK(1)=8

       ! NI = Nitrate
       CASE( 9 )
          SPECMASK(2)=9

       ! AM = Ammonium
       CASE( 10 )
          SPECMASK(3)=10

       ! BC = Black carbon (Hydrophilic+phobic)
       CASE( 11 )
          SPECMASK(4)=11

       ! OA = Organic aerosol (!Hydrophilic+phobic)
       CASE( 12 )
          SPECMASK(5)=12

       ! SS = Sea salt
       CASE( 13 )
          SPECMASK(6)=13
          SPECMASK(7)=13

       ! DU = Mineral dust
       CASE( 14 )
          ! 7 dust bins for RT
          Do II=10,16
             SPECMASK(II)=14
          End Do

       ! PM = All particulate matter
       ! add all aerosols but not gases here
       CASE( 15 )
          DO II = 1, State_Chm%Phot%NASPECRAD
             SPECMASK(II)=15
          ENDDO

       ! ST = STRAT AEROSOL
       CASE( 16 )

          !LSA
          SPECMASK(8) = 16

          !NAT
          SPECMASK(9) = 16

       END SELECT
    ENDIF

    ! Nullify pointer
    SPECMASK => NULL()

  END SUBROUTINE Set_SpecMask
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: init_rrtmg_rad_transfer
!
! !DESCRIPTION: Initializes all RRTMG module varaiables.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Init_RRTMG_Rad_Transfer( Input_Opt, State_Diag, State_Grid, RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE Input_Opt_Mod,  ONLY : OptInput
    USE State_Diag_Mod, ONLY : DgnState
    USE State_Grid_Mod, ONLY : GrdState
!
! !INPUT PARAMETERS:
!
    TYPE(GrdState), INTENT(IN)    :: State_Grid  ! Grid State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(INOUT) :: Input_Opt   ! Input Options object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag  ! Diagnostics State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC          ! Success or failure
!
! !REMARKS:
!  The index fields Input_Opt%RadOutCt, Input_Opt%RadOutName, and
!  Input_Opt%RadOutInd are populated from information obtained in
!  Headers/diaglist_mod.F90.  But the geoschem_config.yml file is read before
!  the diaglist is constructed.  Therefore, we have to delay population
!  of these fields until after the call to Init_DiagList.
!
! !REVISION HISTORY:
!  09 Nov 2018 - R. Yantosca - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    ! Scalars
    INTEGER :: N

    ! Strings
    CHARACTER(LEN=255) :: ErrMsg, ThisLoc, arrayId

    !=================================================================
    ! Init_RRTMG_Inputs begins here
    !=================================================================

    ! Initialize
    RC      = GC_SUCCESS
    ErrMsg  = ''
    ThisLoc = ' -> at Init_RRTMG_Rad_Transfer (in rrtmg_rad_transfer_mod.F90)'

    !=================================================================
    ! For backwards compatibility with existing RRTMG code, we need
    ! to populate the Input_Opt%LSpecRadMenu based on the RRTMG
    ! outputs requested in the HISTORY.rc file.  Loop over all
    ! possible types of RRTMG flux outputs (excluding baseline,
    ! which is type 0).
    !
    ! Optional outputs (requested via HISTORY.rc)
    !   1=O3  2=O3T  3=ME  4=H2O  5=CO2  6=CFC  7=N2O
    !   8=SU  9=NI  10=AM 11=BC  12=OA  13=SS  14=DU  
    !  15=PM  16=ST
    !
    ! NB: "O3" is all ozone; "O3T" is tropospheric ozone only.
    !=================================================================

    ! Loop over all of the flux outputs requested in HISTORY.rc
    DO N = 1, State_Diag%nRadOut

       SELECT CASE( State_Diag%RadOutName(N) )
       CASE( 'O3' )
          Input_Opt%LSpecRadMenu(1)  = 1
       CASE( 'O3T' )
          Input_Opt%LSpecRadMenu(2)  = 1
       CASE( 'ME' )
          Input_Opt%LSpecRadMenu(3)  = 1
       CASE( 'H2O' )
          Input_Opt%LSpecRadMenu(4) = 1
       CASE( 'CO2' )
          Input_Opt%LSpecRadMenu(5) = 1
       CASE( 'CFC' )
          Input_Opt%LSpecRadMenu(6) = 1
       CASE( 'N2O' )
          Input_Opt%LSpecRadMenu(7) = 1
       CASE( 'SU' )
          Input_Opt%LSpecRadMenu(8)  = 1
       CASE( 'NI' )
          Input_Opt%LSpecRadMenu(9)  = 1
       CASE( 'AM' )
          Input_Opt%LSpecRadMenu(10) = 1
       CASE( 'BC' )
          Input_Opt%LSpecRadMenu(11) = 1
       CASE( 'OA' )
          Input_Opt%LSpecRadMenu(12) = 1
       CASE( 'SS' )
          Input_Opt%LSpecRadMenu(13) = 1
       CASE( 'DU' )
          Input_Opt%LSpecRadMenu(14) = 1
       CASE( 'PM' )
          Input_Opt%LSpecRadMenu(15) = 1
       CASE( 'ST' )
          Input_Opt%LSpecRadMenu(16) = 1
       CASE DEFAULT
          ! Nothing
       END SELECT
    ENDDO

    !=================================================================
    ! Allocate arrays
    !=================================================================
    CALL Init_Surface_Rad ( State_Grid )
    CALL Init_MCICA_Clouds( State_Grid )

#ifdef MODEL_CLASSIC
    ! GCHP keeps its own FDH arrays locally in gchp_chunk_mod.F90
    CALL Init_FDH_Arrays( Input_Opt, State_Grid, RC )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Error encountered in "Init_FDH_Arrays"!'
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF
#endif

  END SUBROUTINE Init_RRTMG_Rad_Transfer
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: init_surface_rad
!
! !DESCRIPTION: Subroutine INIT\_SURFACE\_RAD initializes all allocatable
!  module arrays.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Init_Surface_Rad( State_Grid )
!
! !USES:
!
    USE ERROR_MOD,      ONLY : ALLOC_ERR
    USE State_Grid_Mod, ONLY : GrdState
!
! !INPUT PARAMETERS:
!
    TYPE(GrdState), INTENT(IN) :: State_Grid  ! Grid State objecy
!
! !REVISION HISTORY:
!  18 Jun 2013 - D.A. Ridley - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    INTEGER :: AS

    !=================================================================
    ! INIT_SURFACE_RAD begins here!
    !=================================================================

    ALLOCATE( LW_UFLUX(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'LW_UFLUX' )
    LW_UFLUX = 0D0

    ALLOCATE( LW_DFLUX(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'LW_DFLUX' )
    LW_DFLUX = 0D0

    ALLOCATE( SW_UFLUX(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'SW_UFLUX' )
    SW_UFLUX = 0D0

    ALLOCATE( SW_DFLUX(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'SW_DFLUX' )
    SW_DFLUX = 0D0

    ALLOCATE( LW_UFLUXC(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'LW_UFLUXC' )
    LW_UFLUXC = 0D0

    ALLOCATE( LW_DFLUXC(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'LW_DFLUXC' )
    LW_DFLUXC = 0D0

    ALLOCATE( SW_UFLUXC(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'SW_UFLUXC' )
    SW_UFLUXC = 0D0

    ALLOCATE( SW_DFLUXC(State_Grid%NX,State_Grid%NY,State_Grid%NZ+1), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'SW_DFLUXC' )
    SW_DFLUXC = 0D0

  END SUBROUTINE INIT_SURFACE_RAD
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: AttachPointersFromHemco
!
! !DESCRIPTION: Subroutine AttachPointersFromHemco attaches pointers for
!  various RRTMG input data that is read in via HEMCO to module variables.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE AttachPointersFromHemco( RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE HCO_State_GC_Mod,  ONLY : HcoState
    USE HCO_EmisList_Mod,  ONLY : HCO_GetPtr
!
! !OUTPUT PARAMETERS:
!
    INTEGER, INTENT(OUT) :: RC          ! Success or failure
!
! !REVISION HISTORY:
!  18 Jun 2013 - D.A. Ridley - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    CHARACTER(LEN=20)  :: FieldName
    CHARACTER(LEN=255) :: ErrMsg, ThisLoc

    !=================================================================
    ! AttachPointersFromHemco begins here!
    !=================================================================

    ! Initialize
    RC      = GC_SUCCESS
    ErrMsg  = ''
    ThisLoc = ' -> at AttachPointersFromHemco (in rrtmg_rad_transfer_mod.F90)'

    !-------------------------------
    ! CCl4 [ppb]
    !-------------------------------
    FieldName = 'TES_CLIM_CCL4'
    CALL HCO_GetPtr( HcoState, FieldName, CCL4CLIM,  RC )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! CFC11 [ppb]
    !-------------------------------
    FieldName = 'TES_CLIM_CFC11'
    CALL HCO_GetPtr( HcoState, FieldName, CFC11CLIM, RC )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! CFC12 [ppb]
    !-------------------------------
    FieldName = 'TES_CLIM_CFC12'
    CALL HCO_GetPtr( HcoState, FieldName, CFC12CLIM, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! CFC22 [ppb]
    !-------------------------------
    FieldName = 'TES_CLIM_CFC22'
    CALL HCO_GetPtr( HcoState, FieldName, CFC22CLIM, RC  )

    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! CH4 [ppb]
    !-------------------------------
    FieldName = 'TES_CLIM_CH4'
    CALL HCO_GetPtr( HcoState, FieldName, CH4CLIM,   RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! N2O [ppb]
    !-------------------------------
    FieldName = 'TES_CLIM_N2O'
    CALL HCO_GetPtr( HcoState, FieldName, N2OCLIM,   RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! Diffuse Near-IR albedo [1]
    !-------------------------------
    FieldName = 'MODIS_ALBDFNIR'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_ALBDFNIR, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! Diffuse visible albedo [1]
    !-------------------------------
    FieldName = 'MODIS_ALBDFVIS'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_ALBDFVIS, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! Direct Near-IR albedo [1]
    !-------------------------------
    FieldName = 'MODIS_ALBDRNIR'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_ALBDRNIR, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! Direct visible albedo [1]
    !-------------------------------
    FieldName = 'MODIS_ALBDRVIS'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_ALBDRVIS, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 1 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_01'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_01, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 2 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_02'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_02, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 3 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_03'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_03, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 4 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_04'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_04, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 5 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_05'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_05, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 6 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_06'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_06, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 7 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_07'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_07, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 8 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_08'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_08, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 9 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_09'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_09, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 10 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_10'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_10, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 11 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_11'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_11, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 12 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_12'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_12, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 13 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_13'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_13, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 14 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_14'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_14, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 15 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_15'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_15, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !-------------------------------
    ! MODIS emissivity, band 16 [1]
    !-------------------------------
    FieldName = 'MODIS_EMISSIVITY_16'
    CALL HCO_GetPtr( HcoState, FieldName, MODIS_EMISS_16, RC  )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Cannot get pointer to ' // TRIM( FieldName )
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

  END SUBROUTINE AttachPointersFromHemco
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: init_mcica_clouds
!
! !DESCRIPTION: Subroutine INIT\_MCICA\_CLOUDS initializes all allocatable
!  module arrays.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE INIT_MCICA_CLOUDS( State_Grid )
!
! !USES:
!
    USE ERROR_MOD,      ONLY : ALLOC_ERR
    USE PARRRTM,        ONLY : NGPTLW
    USE PARRRSW,        ONLY : NGPTSW
    USE State_Grid_Mod, ONLY : GrdState
!
! !INPUT PARAMETERS:
!
    TYPE(GrdState), INTENT(IN) :: State_Grid  ! Grid State object
!
! !REVISION HISTORY:
!  18 Jun 2013 - D.A. Ridley - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    INTEGER :: AS

    !=================================================================
    ! INIT_MCICA_CLOUDS begins here!
    !=================================================================

    ALLOCATE( CLDFMCL_LW(NGPTLW,State_Grid%NX,State_Grid%NY,State_Grid%NZ ), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'CLDFMCL_LW' )
    CLDFMCL_LW = 0D0

    ALLOCATE( CIWPMCL_LW(NGPTLW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ),&
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'CIWPMCL_LW' )
    CIWPMCL_LW = 0D0

    ALLOCATE( CLWPMCL_LW( NGPTLW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ),&
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'CLWPMCL_LW' )
    CLWPMCL_LW = 0D0

    ALLOCATE( TAUCMCL_LW( NGPTLW, State_Grid%NX, State_Grid%NY,State_Grid%NZ ),&
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'TAUCMCL_LW' )
    TAUCMCL_LW = 0D0

    ALLOCATE( CLDFMCL_SW( NGPTSW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ),&
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'CLDFMCL_SW' )
    CLDFMCL_SW = 0D0

    ALLOCATE( CIWPMCL_SW( NGPTSW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ),&
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'CIWPMCL_SW' )
    CIWPMCL_SW = 0D0

    ALLOCATE( CLWPMCL_SW( NGPTSW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ),&
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'CLWPMCL_SW' )
    CLWPMCL_SW = 0D0

    ALLOCATE( TAUCMCL_SW( NGPTSW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ),&
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'TAUCMCL_SW' )
    TAUCMCL_SW = 0D0

    ALLOCATE( SSACMCL( NGPTSW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'SSACMCL' )
    SSACMCL = 0D0

    ALLOCATE( ASMCMCL( NGPTSW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'ASMCMCL' )
    ASMCMCL = 0D0

    ALLOCATE( FSFCMCL( NGPTSW, State_Grid%NX, State_Grid%NY, State_Grid%NZ ), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'FSFCMCL' )
    FSFCMCL = 0D0

    ALLOCATE( RELQMCL( State_Grid%NX, State_Grid%NY, State_Grid%NZ ), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'RELQMCL' )
    RELQMCL = 0D0

    ALLOCATE( REICMCL( State_Grid%NX, State_Grid%NY, State_Grid%NZ ), &
              STAT=AS )
    IF ( AS /= 0 ) CALL ALLOC_ERR( 'REICMCL' )
    REICMCL = 0D0

  END SUBROUTINE INIT_MCICA_CLOUDS
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Init_FDH_Arrays
!
! !DESCRIPTION: Allocates arrays needed for the stratosphere-adjusted
!  radiative forcing option with RRTMG
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Init_FDH_Arrays( Input_Opt, State_Grid, RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE Input_Opt_Mod,  ONLY : OptInput
    USE State_Grid_Mod, ONLY : GrdState
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)  :: Input_Opt    ! Input Options object
    TYPE(GrdState), INTENT(IN)  :: State_Grid   ! Grid State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT) :: RC           ! Success or failure?
!
! !REVISION HISTORY:
!  20 Feb 2026 - R. Yantosca - Initial version
!  See the subsequent Git history with the gitk browser!
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    ! Scalars
    INTEGER            :: NX, NY, NZ

    ! Strings
    CHARACTER(LEN=255) :: errMsg, thisLoc

    !========================================================================
    ! Init_FDH_Arrays begins here!
    !========================================================================

    ! Initialize
    RC      = GC_SUCCESS
    NX      = State_Grid%NX
    NY      = State_Grid%NY
    NZ      = State_Grid%NZ
    errMsg  = ''
    thisLoc = &
     ' -> at Init_FDH_Arrays (in GeosCore/rrtmg_rad_transfer_mod.F90)'

    ! Exit if the fixed dynamic heating (FDH) option isn't used
    IF ( .not. Input_Opt%RRTMG_FDH ) RETURN

    ! Allocate FDH arrays
    ALLOCATE( FDH_DT( NX, NY, NZ ), STAT=RC )
    IF ( RC /= GC_SUCCESS ) THEN
       errMsg = 'Error allocating FDH_DT!'
       CALL GC_Error( errMsg, RC, thisLoc )
       RETURN
    ENDIF
    FDH_DT = 0.0d0

    ALLOCATE( FDH_HR( NX, NY, NZ ), STAT=RC )
    IF ( RC /= GC_SUCCESS ) THEN
       errMsg = 'Error allocating FDH_HR!'
       CALL GC_Error( errMsg, RC, ThisLoc )
       RETURN
    ENDIF
    FDH_HR = 0.0d0

    ! Allocate SEFDH arrays
    IF ( Input_Opt%RRTMG_SEFDH ) THEN
       ALLOCATE( FDH_DT_UPDATE( NX, NY, NZ ), STAT=RC)
       IF ( RC /= GC_SUCCESS ) THEN
          errMsg = 'Error allocating FDH_DT_UPDATE'
          CALL GC_Error( errMsg, RC, thisLoc )
          RETURN
       ENDIF
       FDH_DT_UPDATE = 0.0d0
    ENDIF

  END SUBROUTINE Init_FDH_Arrays
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: cleanup_rrtmg_rad_transfer
!
! !DESCRIPTION: Deallocates all RRTMG module variables.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Cleanup_RRTMG_Rad_Transfer( RC )
!
! !USES:
!
    USE ErrCode_Mod
!
! !OUTPUT PARAMETERS:
!
    INTEGER, INTENT(OUT) :: RC          ! Success or failure
!
! !REVISION HISTORY:
!  09 Nov 2018 - R. Yantosca - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
    ! Assume success
    RC = GC_SUCCESS

    !=================================================================
    ! Nullify pointers to HEMCO fields
    !=================================================================

    ! Climatology
    CH4CLIM        => NULL()
    N2OCLIM        => NULL()
    CFC11CLIM      => NULL()
    CFC12CLIM      => NULL()
    CCL4CLIM       => NULL()
    CFC22CLIM      => NULL()

    ! Albedoes
    MODIS_ALBDFNIR => NULL()
    MODIS_ALBDFVIS => NULL()
    MODIS_ALBDRNIR => NULL()
    MODIS_ALBDRVIS => NULL()

    ! Emissivity
    MODIS_EMISS_01 => NULL()
    MODIS_EMISS_02 => NULL()
    MODIS_EMISS_03 => NULL()
    MODIS_EMISS_04 => NULL()
    MODIS_EMISS_05 => NULL()
    MODIS_EMISS_06 => NULL()
    MODIS_EMISS_07 => NULL()
    MODIS_EMISS_08 => NULL()
    MODIS_EMISS_09 => NULL()
    MODIS_EMISS_10 => NULL()
    MODIS_EMISS_11 => NULL()
    MODIS_EMISS_12 => NULL()
    MODIS_EMISS_13 => NULL()
    MODIS_EMISS_14 => NULL()
    MODIS_EMISS_15 => NULL()
    MODIS_EMISS_16 => NULL()

    !=================================================================
    ! Deallocate surface radiation arrays
    !=================================================================
    IF ( ALLOCATED( LW_UFLUX        ) ) DEALLOCATE( LW_UFLUX        )
    IF ( ALLOCATED( LW_DFLUX        ) ) DEALLOCATE( LW_DFLUX        )
    IF ( ALLOCATED( SW_UFLUX        ) ) DEALLOCATE( SW_UFLUX        )
    IF ( ALLOCATED( SW_DFLUX        ) ) DEALLOCATE( SW_DFLUX        )
    IF ( ALLOCATED( LW_UFLUXC       ) ) DEALLOCATE( LW_UFLUXC       )
    IF ( ALLOCATED( LW_DFLUXC       ) ) DEALLOCATE( LW_DFLUXC       )
    IF ( ALLOCATED( SW_UFLUXC       ) ) DEALLOCATE( SW_UFLUXC       )
    IF ( ALLOCATED( SW_DFLUXC       ) ) DEALLOCATE( SW_DFLUXC       )

    !=================================================================
    ! Deallocate MCICA cloud arrays
    !=================================================================
    IF ( ALLOCATED( CLDFMCL_LW     ) ) DEALLOCATE( CLDFMCL_LW       )
    IF ( ALLOCATED( CIWPMCL_LW     ) ) DEALLOCATE( CIWPMCL_LW       )
    IF ( ALLOCATED( CLWPMCL_LW     ) ) DEALLOCATE( CLWPMCL_LW       )
    IF ( ALLOCATED( TAUCMCL_LW     ) ) DEALLOCATE( TAUCMCL_LW       )
    IF ( ALLOCATED( CLDFMCL_SW     ) ) DEALLOCATE( CLDFMCL_SW       )
    IF ( ALLOCATED( CIWPMCL_SW     ) ) DEALLOCATE( CIWPMCL_SW       )
    IF ( ALLOCATED( CLWPMCL_SW     ) ) DEALLOCATE( CLWPMCL_SW       )
    IF ( ALLOCATED( TAUCMCL_SW     ) ) DEALLOCATE( TAUCMCL_SW       )
    IF ( ALLOCATED( SSACMCL        ) ) DEALLOCATE( SSACMCL          )
    IF ( ALLOCATED( ASMCMCL        ) ) DEALLOCATE( ASMCMCL          )
    IF ( ALLOCATED( FSFCMCL        ) ) DEALLOCATE( FSFCMCL          )
    IF ( ALLOCATED( REICMCL        ) ) DEALLOCATE( REICMCL          )
    IF ( ALLOCATED( RELQMCL        ) ) DEALLOCATE( RELQMCL          )

    !=================================================================
    ! Deallocate FDH/SEFDH arrays
    !=================================================================
    IF ( ALLOCATED( FDH_DT          ) ) DEALLOCATE( FDH_DT          )
    IF ( ALLOCATED( FDH_DT_UPDATE   ) ) DEALLOCATE( FDH_DT_UPDATE   )
    IF ( ALLOCATED( FDH_HR          ) ) DEALLOCATE( FDH_HR          )

  END SUBROUTINE Cleanup_RRTMG_Rad_Transfer
!EOC
END MODULE RRTMG_RAD_TRANSFER_MOD
#endif
