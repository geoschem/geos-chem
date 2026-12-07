!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: fullchem_mod.F90
!
! !DESCRIPTION: Contines arrays and routines for the GEOS_Chem "fullchem"
!  mechanism, which is implemented in KPP-generated Fortran code.
!\\
!\\
! !INTERFACE:
!
MODULE FullChem_Mod
!
! !USES:
!
  USE Precision_Mod

#if defined(MPI_LOAD_BALANCE)
  USE MPI
  USE, INTRINSIC :: ISO_C_BINDING
#endif

  IMPLICIT NONE
  PRIVATE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC  :: Do_FullChem
  PUBLIC  :: Init_FullChem
  PUBLIC  :: Cleanup_FullChem
!
! !REVISION HISTORY:
!  14 Dec 2015 - M.S. Long   - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !PRIVATE TYPES:
!
  ! Species ID flags (and logicals to denote if species are present)
  INTEGER               :: id_OH,      id_HO2,     id_O3P,     id_O1D
  INTEGER               :: id_CH4,     id_PCO,     id_LCH4,    id_NH3
  INTEGER               :: id_SO4,     id_SALAAL,  id_SALCAL,  id_SALC
  INTEGER               :: id_SALA,    id_DSTbin1, id_DSTbin2, id_DSTbin3
  INTEGER               :: id_DSTbin4, id_DSTbin5, id_DSTbin6, id_DSTbin7
  INTEGER               :: id_SO2,     id_pFe,     id_PSO4
#ifdef TOMAS
  INTEGER               :: id_NK05, id_NK08, id_NK10, id_NK20
#endif
#ifdef MODEL_GEOS
  INTEGER               :: id_O3
  INTEGER               :: id_A3O2, id_ATO2, id_B3O2, id_BRO2
  INTEGER               :: id_ETO2, id_LIMO2, id_MO2, id_PIO2, id_PO2
  INTEGER               :: id_PRN1, id_R4N1, id_R4O2, id_TRO2, id_XRO2
  INTEGER               :: id_IHOO1, id_IHOO4, id_IHCOO, id_ICHOO, id_IHPOO1
  INTEGER               :: id_IHPOO2, id_IHPOO3, id_IEPOXAOO, id_IEPOXBOO
  INTEGER               :: id_C4HVP1, id_C4HVP2, id_HPALD1OO, id_HPALD2OO
  INTEGER               :: id_ISOPNOO1, id_ISOPNOO2, id_INO2B, id_INO2D
  INTEGER               :: id_IDHNBOO, id_IDHNDOO1, id_IDHNDOO2
  INTEGER               :: id_IHPNBOO, id_IHPNDOO, id_ICNOO, id_IDNOO
#endif
#ifdef MODEL_CESM
  INTEGER               :: id_TSOA0, id_TSOA1, id_TSOA2, id_TSOA3
  INTEGER               :: id_ASOA1, id_ASOA2, id_ASOA3, id_ASOAN
  INTEGER               :: id_TSOG0, id_TSOG1, id_TSOG2, id_TSOG3
  INTEGER               :: id_ASOG1, id_ASOG2, id_ASOG3
  INTEGER               :: id_NIT, id_SO4s, id_NITs, id_HNO3
#endif
  LOGICAL               :: ok_OH, ok_HO2, ok_O1D, ok_O3P
  LOGICAL               :: Failed2x

  ! Diagnostic flags
  LOGICAL               :: Do_Diag_OH_HO2_O1D_O3P
#ifdef MODEL_GEOS
  LOGICAL               :: Archive_O3concAfterchem
  LOGICAL               :: Archive_RO2concAfterchem
#endif

  ! SAVEd scalars
  INTEGER,  SAVE        :: PrevDay   = -1
  INTEGER,  SAVE        :: PrevMonth = -1

  ! Arrays
  INTEGER,  ALLOCATABLE :: PL_Kpp_ID (:      )
  REAL(f4), ALLOCATABLE :: JvCountDay(:,:,:  )
  REAL(f4), ALLOCATABLE :: JvCountMon(:,:,:  )
  REAL(f4), ALLOCATABLE :: JvSumDay  (:,:,:,:)
  REAL(f4), ALLOCATABLE :: JvSumMon  (:,:,:,:)

  !=========================================================================
  ! BATCHED CHEMISTRY PATH (runtime switch: environment var GC_BATCH_CHEM=1)
  !
  ! When enabled, Do_FullChem gathers the per-cell KPP state (C, RCONST,
  ! ICNTRL, RCNTRL) built by the regular setup loop into flat batch arrays,
  ! solves all cells in a separate cost-sorted OpenMP loop through the
  ! argument-based batched integrator (gckpp_BatchIntegrator), and then
  ! scatters results back exactly as the stock post-solve code does.
  ! BatchPrevNsteps persists each cell's internal step count between
  ! chemistry timesteps and is the sort key (most expensive cells first).
  !=========================================================================
  LOGICAL, SAVE              :: BatchChemChecked = .FALSE.
  LOGICAL, SAVE              :: DoBatchChem      = .FALSE.
  INTEGER, SAVE, ALLOCATABLE :: BatchPrevNsteps(:,:,:)

  !=========================================================================
  ! GPU BATCH PATH (workstream C): GC_BATCH_CHEM=2
  !
  ! Same gather / cost-sort / scatter as GC_BATCH_CHEM=1, but the per-cell
  ! solve loop is replaced by ONE call per chemistry timestep into
  ! libgcchemgpu.so (nvfortran/OpenACC build of this tree's own KPP sources
  ! + gckpp_BatchIntegrator; see $WS/gpulib).  The library is reached
  ! through the BIND(C) interfaces below, so no .mod files cross the
  ! gfortran/nvfortran boundary.  Available only when the executable was
  ! configured with -DGC_GPU_LIB=<path to libgcchemgpu.so> (CPP: GC_GPU_CHEM).
  ! GC_BATCH_SORT=0 disables the cost sort for either batch mode.
  !=========================================================================
  INTEGER,    SAVE :: BatchMode  = 0          ! 0=off, 1=CPU batch, 2=GPU
  LOGICAL,    SAVE :: BatchSort  = .TRUE.     ! cost-sort the batch?
  INTEGER,    SAVE :: GpuNcalls  = 0          ! # of library launches
  INTEGER(8), SAVE :: GpuNcells  = 0          ! cumulative cells solved on GPU
  INTEGER(8), SAVE :: GpuNretry  = 0          ! cumulative cells retried
  REAL(KIND=8), SAVE :: GpuTapi    = 0.0d0    ! cum. s inside the API (xfer+kernel)
  REAL(KIND=8), SAVE :: GpuTkernel = 0.0d0    ! cum. s in the device kernel only
  REAL(KIND=8), SAVE :: GpuTwall   = 0.0d0    ! cum. s around the API call

  !=========================================================================
  ! HYBRID PATH: GC_BATCH_CHEM=3
  !
  ! The batch is gathered directly in cost order (pre-scan does the counting
  ! sort), so the GPU solves the expensive head [1..nGpu] with one library
  ! launch from one OpenMP thread while the remaining OpenMP threads solve
  ! the tail [nGpu+1..nCell] concurrently.  The cut is chosen on a work
  ! model (work = previous internal step count) from the measured GPU and
  ! CPU work rates so that both sides finish together.
  !   GC_GPU_FRAC=<0..1>     initial fraction of WORK sent to the GPU (0.5)
  !   GC_GPU_FRAC_FIXED=1    freeze the fraction (no adaptation)
  !=========================================================================
  REAL(KIND=8), SAVE :: HybWorkFrac = 0.5d0    ! fraction of work on the GPU
  LOGICAL,      SAVE :: HybFixedFrac = .FALSE. ! adapt the fraction?
  REAL(KIND=8), SAVE :: HybRateGpu  = -1.0d0   ! GPU work units / s (EMA)
  REAL(KIND=8), SAVE :: HybRateCpu  = -1.0d0   ! CPU work units / s (EMA)
  INTEGER(8),   SAVE :: HybCellsCpu = 0        ! cumulative cells solved on CPU
  REAL(KIND=8), SAVE :: HybTcpu     = 0.0d0    ! cum. s of the CPU tail loop
  REAL(KIND=8), SAVE :: HybTsolve   = 0.0d0    ! cum. s of the concurrent solve
  INTEGER,      SAVE :: HybNdev     = 1        ! # of GPUs driven concurrently
  INTEGER,      SAVE :: HybNdevNode = 0        ! GCHP/LB: GPU ranks on this node (shm_rank < n)
  REAL(KIND=8), SAVE :: HybDevRate(0:15) = -1.0d0 ! per-device work units / s (EMA)
  !   Device slices of the GPU head are weighted by these measured rates, so a
  !   device that is slower (e.g. shared with another job) gets less work.
  !   GC_GPU_NDEV=<n>        cap on the number of GPUs (default: all visible)

#ifdef GC_GPU_CHEM
  INTERFACE
     SUBROUTINE gc_gpu_integrate_batch( nCell, Tstart, Tend, C, RCONST,      &
                                        ATOL, RTOL, ICNTRL, RCNTRL, Perm,   &
                                        ISTAT, RSTAT, IERR, tTotal, tKernel )&
                BIND(C, name='gc_gpu_integrate_batch')
       USE ISO_C_BINDING, ONLY : c_int, c_double
       INTEGER(c_int), VALUE         :: nCell
       REAL(c_double), VALUE         :: Tstart, Tend
       REAL(c_double), INTENT(INOUT) :: C(*)        ! (NSPEC ,nCell)
       REAL(c_double), INTENT(IN)    :: RCONST(*)   ! (NREACT,nCell)
       REAL(c_double), INTENT(IN)    :: ATOL(*), RTOL(*)     ! (NVAR)
       INTEGER(c_int), INTENT(IN)    :: ICNTRL(*)   ! (20,nCell)
       REAL(c_double), INTENT(IN)    :: RCNTRL(*)   ! (20,nCell)
       INTEGER(c_int), INTENT(IN)    :: Perm(*)     ! (nCell) launch order
       INTEGER(c_int), INTENT(OUT)   :: ISTAT(*)    ! (8,nCell)
       REAL(c_double), INTENT(OUT)   :: RSTAT(*)    ! (3,nCell)
       INTEGER(c_int), INTENT(OUT)   :: IERR(*)     ! (nCell)
       REAL(c_double), INTENT(OUT)   :: tTotal, tKernel
     END SUBROUTINE gc_gpu_integrate_batch
     SUBROUTINE gc_gpu_integrate_batch_dev( dev, nCell, Tstart, Tend, C,      &
                                        RCONST, ATOL, RTOL, ICNTRL, RCNTRL, &
                                        Perm, ISTAT, RSTAT, IERR, tTotal,   &
                                        tKernel )                           &
                BIND(C, name='gc_gpu_integrate_batch_dev')
       USE ISO_C_BINDING, ONLY : c_int, c_double
       INTEGER(c_int), VALUE         :: dev         ! device for THIS host thread
       INTEGER(c_int), VALUE         :: nCell
       REAL(c_double), VALUE         :: Tstart, Tend
       REAL(c_double), INTENT(INOUT) :: C(*)        ! (NSPEC ,nCell)
       REAL(c_double), INTENT(IN)    :: RCONST(*)   ! (NREACT,nCell)
       REAL(c_double), INTENT(IN)    :: ATOL(*), RTOL(*)     ! (NVAR)
       INTEGER(c_int), INTENT(IN)    :: ICNTRL(*)   ! (20,nCell)
       REAL(c_double), INTENT(IN)    :: RCNTRL(*)   ! (20,nCell)
       INTEGER(c_int), INTENT(IN)    :: Perm(*)     ! (nCell) launch order
       INTEGER(c_int), INTENT(OUT)   :: ISTAT(*)    ! (8,nCell)
       REAL(c_double), INTENT(OUT)   :: RSTAT(*)    ! (3,nCell)
       INTEGER(c_int), INTENT(OUT)   :: IERR(*)     ! (nCell)
       REAL(c_double), INTENT(OUT)   :: tTotal, tKernel
     END SUBROUTINE gc_gpu_integrate_batch_dev
     SUBROUTINE gc_gpu_info( nDev, devName, nameLen )                        &
                BIND(C, name='gc_gpu_info')
       USE ISO_C_BINDING, ONLY : c_int, c_char
       INTEGER(c_int),         INTENT(OUT) :: nDev
       INTEGER(c_int),         VALUE       :: nameLen
       CHARACTER(KIND=c_char), INTENT(OUT) :: devName(*)
     END SUBROUTINE gc_gpu_info
     FUNCTION gc_gpu_set_device( d ) BIND(C, name='gc_gpu_set_device')
       USE ISO_C_BINDING, ONLY : c_int
       INTEGER(c_int), VALUE :: d
       INTEGER(c_int)        :: gc_gpu_set_device
     END FUNCTION gc_gpu_set_device
     SUBROUTINE gc_gpu_selftest( rc, nsteps, tTotal )                        &
                BIND(C, name='gc_gpu_selftest')
       USE ISO_C_BINDING, ONLY : c_int, c_double
       INTEGER(c_int), INTENT(OUT) :: rc, nsteps
       REAL(c_double), INTENT(OUT) :: tTotal
     END SUBROUTINE gc_gpu_selftest
  END INTERFACE
#endif

#if defined(MPI_LOAD_BALANCE)
  ! For load balancing implementation
  INTEGER                :: NCELL_MAX, NCELL_TOTAL
  INTEGER, ALLOCATABLE   :: Idx_to_IJL(:,:)
  INTEGER, POINTER       :: next_cell_index
  INTEGER, POINTER       :: ICNTRL_1D(:,:)
  INTEGER, POINTER       :: ISTATUS_1D(:,:)
  INTEGER, POINTER       :: cell_status(:)
  REAL(KIND=fp), POINTER :: C_1D(:,:)
  REAL(KIND=fp), POINTER :: RCONST_1D(:,:)
  REAL(KIND=fp), POINTER :: RCNTRL_1D(:,:)
  REAL(KIND=fp), POINTER :: RSTATE_1D(:,:)

  ! MPI Shared Memory parameters
  INTEGER :: disp, ierr, offset
  INTEGER :: shm_comm, shm_rank, shm_size
  INTEGER :: nrcntrl, nicntrl, nistatus, nrstate
  INTEGER(KIND=MPI_ADDRESS_KIND) :: size

  ! Shared memory window handles
  INTEGER :: win_C_1D, win_RCONST_1D
  INTEGER :: win_ICNTRL_1D, win_RCNTRL_1D, win_ISTATUS_1D
  INTEGER :: win_RSTATE_1D, win_next_cell_index, win_cell_status

  ! flat pointers returned by MPI (INTEGER addresses)
  INTEGER(KIND=MPI_ADDRESS_KIND) :: C_1D_flat_int
  INTEGER(KIND=MPI_ADDRESS_KIND) :: RCONST_1D_flat_int
  INTEGER(KIND=MPI_ADDRESS_KIND) :: ICNTRL_1D_flat_int
  INTEGER(KIND=MPI_ADDRESS_KIND) :: RCNTRL_1D_flat_int
  INTEGER(KIND=MPI_ADDRESS_KIND) :: ISTATUS_1D_flat_int
  INTEGER(KIND=MPI_ADDRESS_KIND) :: RSTATE_1D_flat_int
  INTEGER(KIND=MPI_ADDRESS_KIND) :: cell_status_flat_int
  INTEGER(KIND=MPI_ADDRESS_KIND) :: next_cell_index_int   ! scalar

  !Temporary C_PTRs (needed for TRANSFER to C_F_POINTER)
  TYPE(C_PTR) :: C_1D_flat_ptr
  TYPE(C_PTR) :: RCONST_1D_flat_ptr, ICNTRL_1D_flat_ptr
  TYPE(C_PTR) :: RCNTRL_1D_flat_ptr, ISTATUS_1D_flat_ptr
  TYPE(C_PTR) :: RSTATE_1D_flat_ptr, cell_status_flat_ptr
  TYPE(C_PTR) :: next_cell_index_ptr
#endif   ! MPI_LOAD_BALANCE

CONTAINS
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !ROUTINE: do_fullchem
!
! !DESCRIPTION: Driver subroutine for the KPP fullchem mechanism.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Do_FullChem( Input_Opt,  State_Chm, State_Diag,                 &
                          State_Grid, State_Met, RC                         )
!
! !USES:
!
    USE ErrCode_Mod
    USE ERROR_MOD
#ifdef KPP_INTEGRATOR_AUTOREDUCE
    USE fullchem_AutoReduceFuncs, ONLY : fullchem_AR_KeepHalogensActive
    USE fullchem_AutoReduceFuncs, ONLY : fullchem_AR_SetKeepActive
    USE fullchem_AutoReduceFuncs, ONLY : fullchem_AR_UpdateKppDiags
    USE fullchem_AutoReduceFuncs, ONLY : fullchem_AR_SetIntegratorOptions
#endif
    USE fullchem_HetStateFuncs,   ONLY : fullchem_SetStateHet
    USE fullchem_SulfurChemFuncs, ONLY : fullchem_ConvertAlkToEquiv
    USE fullchem_SulfurChemFuncs, ONLY : fullchem_ConvertEquivToAlk
    USE fullchem_SulfurChemFuncs, ONLY : fullchem_HetDropChem
    USE GcKpp_Monitor,            ONLY : SPC_NAMES, FAM_NAMES, EQN_NAMES
    USE GcKpp_Parameters
    USE GcKpp_Integrator,         ONLY : Integrate
    USE GcKpp_BatchIntegrator,    ONLY : Integrate_Model
    USE ISO_C_BINDING,            ONLY : c_char, c_int, C_NULL_CHAR
    USE GcKpp_Function
    USE GcKpp_Global
    USE GcKpp_Rates,              ONLY : UPDATE_RCONST, RCONST
    USE GcKpp_Util,               ONLY : Get_OHreactivity
    USE Input_Opt_Mod,            ONLY : OptInput
    USE KppSa_Interface_Mod
    USE Photolysis_Mod,           ONLY : Do_Photolysis, PhotRate_Adj
    USE PhysConstants,            ONLY : AVO, AIRMW
    USE PRESSURE_MOD
    USE Species_Mod,              ONLY : Species
    USE State_Chm_Mod,            ONLY : ChmState
    USE State_Chm_Mod,            ONLY : Ind_
    USE State_Diag_Mod,           ONLY : DgnState
    USE State_Diag_Mod,           ONLY : DgnMap
    USE State_Grid_Mod,           ONLY : GrdState
    USE State_Met_Mod,            ONLY : MetState
    USE TIME_MOD,                 ONLY : GET_TS_CHEM
    USE TIME_MOD,                 ONLY : Get_Day
    USE TIME_MOD,                 ONLY : Get_Month
    USE TIME_MOD,                 ONLY : Get_Year
    USE Timers_Mod
    USE UnitConv_Mod
    USE UCX_MOD,                  ONLY : CALC_STRAT_AER
    USE UCX_MOD,                  ONLY : SO4_PHOTFRAC
    USE UCX_MOD,                  ONLY : UCX_NOX
    USE UCX_MOD,                  ONLY : UCX_H2SO4PHOT
#ifdef TOMAS
    USE TOMAS_MOD,                ONLY : H2SO4_RATE
    USE TOMAS_MOD,                ONLY : PSO4AQ_RATE
#endif
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt  ! Input Options object
    TYPE(GrdState), INTENT(IN)    :: State_Grid ! Grid State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MetState), INTENT(INOUT) :: State_Met  ! Meteorology State object
    TYPE(ChmState), INTENT(INOUT) :: State_Chm  ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag ! Diagnostics State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC         ! Success or failure
!
! !REVISION HISTORY:
!  14 Dec 2015 - M.S. Long   - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    ! Scalars
    LOGICAL            :: IsLocNoon,  Size_Res,  Failed2x, doSuppress
    INTEGER            :: I,          J,         L,        N
    INTEGER            :: NA,         F,         SpcID,    KppID
    INTEGER            :: P,          MONTH,     YEAR,     Day
    INTEGER            :: IERR,       S,         Thread
    INTEGER            :: errorCount, previous_units
    REAL(fp)           :: SO4_FRAC,   SR,        LWC
    REAL(dp)           :: KPPH_before_integrate

    ! Strings
    CHARACTER(LEN=255) :: errMsg,     thisLoc

    ! SAVEd scalars
    LOGICAL,  SAVE     :: FIRSTCHEM = .TRUE.
    INTEGER,  SAVE     :: CH4_YEAR  = -1

    ! Objects
    TYPE(Species), POINTER :: SpcInfo
    TYPE(DgnMap),  POINTER :: mapData => NULL()

    ! Arrays
    INTEGER    :: ICNTRL (20)
    INTEGER    :: ISTATUS(20)
    REAL(dp)   :: RCNTRL (20)
    REAL(dp)   :: RSTATE (20)
    REAL(dp)   :: C_before_integrate(NSPEC)
    REAL(dp)   :: local_RCONST(NREACT)

    ! Fields needed for CO in the carbon simulation
    REAL(fp)   :: LCH4, PCO_TOT, PCO_CH4, PCO_NMVOC

    ! Grid box integration time diagnostic
    REAL(fp) :: TimeStart, TimeEnd

    ! OH reactivity and KPP reaction rate diagnostics
    REAL(fp) :: OHreact
    REAL(dp) :: Vloc(NVAR),     Aout(NREACT)

    ! Batched chemistry path (GC_BATCH_CHEM=1) locals
#ifdef MPI_LOAD_BALANCE
    INTEGER               :: ic, idx, sKey, sMax, sPos   ! (NCELL is the LB path's)
#else
    INTEGER               :: nCell, ic, idx, sKey, sMax, sPos
#endif
    INTEGER               :: envStat
    CHARACTER(LEN=32)     :: envVal
    INTEGER,  ALLOCATABLE :: BatchMap(:,:)      ! (3,nCell): idx -> I,J,L
    INTEGER,  ALLOCATABLE :: BatchIdxOf(:,:,:)  ! (I,J,L)   -> idx (0=skip)
    INTEGER,  ALLOCATABLE :: BatchPerm(:)       ! cost-sorted solve order
    INTEGER,  ALLOCATABLE :: sCount(:)          ! counting-sort scratch
    REAL(dp), ALLOCATABLE :: BatchC(:,:)        ! (NSPEC ,nCell) conc in/out
    REAL(dp), ALLOCATABLE :: BatchRCONST(:,:)   ! (NREACT,nCell) rate consts
    INTEGER,  ALLOCATABLE :: BatchICNTRL(:,:)   ! (20,nCell) integer options
    REAL(dp), ALLOCATABLE :: BatchRCNTRL(:,:)   ! (20,nCell) real options
    INTEGER,  ALLOCATABLE :: BatchISTATUS(:,:)  ! (20,nCell) solver counters
    REAL(dp), ALLOCATABLE :: BatchRSTATE(:,:)   ! (20,nCell) solver outputs
    REAL(dp)              :: Cb4(NSPEC)         ! pre-solve C (retry buffer)
    ! Retry tolerances: identical to the stock retry (inflated only in MODEL_GEOS)
    REAL(dp)              :: ATOLr(NVAR), RTOLr(NVAR)

    ! GPU batch path (GC_BATCH_CHEM=2) locals
    INTEGER               :: nFail, kf, gpuNdev, gpuRc, gpuNst
    INTEGER(8)            :: gpuC0, gpuC1, gpuRate
    REAL(dp)              :: gpuTa, gpuTk, gpuTw, gpuT2a, gpuT2k
    REAL(dp), ALLOCATABLE :: BatchC0(:,:)       ! (NSPEC,nCell) pre-solve C
    INTEGER,  ALLOCATABLE :: BatchISTAT8(:,:)   ! (8,nCell) solver counters
    REAL(dp), ALLOCATABLE :: BatchRSTAT3(:,:)   ! (3,nCell) Texit,Hexit,Hnew
    INTEGER,  ALLOCATABLE :: BatchIERR(:)       ! (nCell)   solver status
    INTEGER,  ALLOCATABLE :: FailIdx(:),        FailPerm(:),   FailIERR(:)
    INTEGER,  ALLOCATABLE :: FailICNTRL(:,:),   FailISTAT(:,:)
    REAL(dp), ALLOCATABLE :: FailC(:,:),        FailRCONST(:,:)
    REAL(dp), ALLOCATABLE :: FailRCNTRL(:,:),   FailRSTAT(:,:)
    CHARACTER(KIND=c_char):: gpuNameC(256)
    CHARACTER(LEN=256)    :: gpuName

    ! Hybrid CPU+GPU path (GC_BATCH_CHEM=3) locals
    INTEGER               :: nGpu, nCpu, nHead, hd
    INTEGER               :: nBlk, gpuLo, gpuHi
#if defined(MPI_LOAD_BALANCE) && defined(GC_GPU_CHEM)
    ! contiguous views of this rank's GPU block of the node-shared arrays
    REAL(fp), POINTER, CONTIGUOUS :: Cblk(:,:), RCblk(:,:), RCNblk(:,:)
    INTEGER,  POINTER, CONTIGUOUS :: ICblk(:,:)
#endif
    INTEGER               :: icl, nLoop, nXY
    REAL(dp)              :: devW(0:15), devCum, devSum
    INTEGER,  ALLOCATABLE :: LoopMap(:,:)      ! (3,nLoop) main-loop visit order
    INTEGER               :: headDone, devNext        ! shared in-loop launch state
    LOGICAL               :: tailPhase
    INTEGER(8)            :: lc0, lc1, tLoopStart, tLoopEnd, tMinLaunch
    INTEGER(8)            :: devT0(0:15)
    INTEGER(8)            :: hybC0, hybC1
    INTEGER(8), ALLOCATABLE :: HybWork(:)       ! (0:nCell) work prefix sums
    REAL(dp)              :: wTot, wTarget, tThr, tCpuMax, tRegion, rNew
    LOGICAL               :: didGpu
    INTEGER               :: tid, d, nDevUse
    INTEGER               :: devLo(0:15), devHi(0:15)
    REAL(dp)              :: devTa(0:15), devTk(0:15), devTw(0:15)
#ifdef MODEL_CLASSIC
#ifndef NO_OMP
    INTEGER, EXTERNAL     :: OMP_GET_MAX_THREADS
#endif
#endif

#ifdef MODEL_CLASSIC
#ifndef NO_OMP
    INTEGER, EXTERNAL  :: OMP_GET_THREAD_NUM
#endif
#endif

#ifdef MPI_LOAD_BALANCE
    ! Local copy of all necessary KPP inputs
    INTEGER    :: IJL_to_Idx(State_Grid%NX, State_Grid%NY, State_Grid%NZ)

    ! All the KPP inputs remapped to a 1-D array
    INTEGER    :: NCELL, NCELL_local, I_CELL
#endif

#ifdef MODEL_GEOS
    REAL(f4) :: NOxTau, NOxConc, NOx_weight, NOx_tau_weighted
    REAL(f4) :: TROP_NOx_Tau
    REAL(f4) :: TROPv_NOx_tau(State_Grid%NX,State_Grid%NY)
    REAL(f4) :: TROPv_NOx_mass(State_Grid%NX,State_Grid%NY)
#endif

#ifdef MODEL_CESM
    ! Sink rate for artificial UT/LS sink
    REAL(dp) :: ScaleCESMLossRate
#endif

!
! !DEFINED PARAMETERS
!
    ! Defines the slot in which the H-value from the KPP integrator is stored
    ! This should be the same as the value of Nhnew in gckpp_Integrator.F90
    ! Define this locally in order to break a compile-time dependency.
    !    -- Bob Yantosca (05 May 2022)
    INTEGER, PARAMETER :: Nhnew = 3

    ! Add Nhexit, the last timestep length -- Obin Sturm (30 April 2024)
    INTEGER, PARAMETER :: Nhexit = 2

    ! Suppress printing out KPP error messages after this many errors occur
    INTEGER, PARAMETER :: INTEGRATE_FAIL_TOGGLE = 20
   
#if defined(MPI_LOAD_BALANCE)
    INTEGER :: origin_val, fetched_value
    INTEGER(KIND=MPI_ADDRESS_KIND) :: disp
#endif

    !========================================================================
    ! Do_FullChem begins here!
    ! NOTE: FlexChem timer is started in DO_CHEMISTRY (the calling routine)
    !========================================================================

    ! Initialize
    RC         =  GC_SUCCESS
    ErrMsg     =  ''
    ThisLoc    =  ' -> at Do_FullChem (in module GeosCore/FullChem_mod.F90)'
    SpcInfo    => NULL()
    Day        =  Get_Day()    ! Current day
    Month      =  Get_Month()  ! Current month
    Year       =  Get_Year()   ! Current year
    Thread     =  1
    errorCount =  0
    Failed2x   = .FALSE.
    doSuppress = .FALSE.

    ! Print information the first time that DO_FULLCHEM is called
    CALL PrintFirstTimeInfo( Input_Opt, State_Chm, FirstChem )

    ! Zero diagnostic archival arrays to make sure that we don't have any
    ! leftover values from the last timestep near the top of the chemgrid
    IF (State_Diag%Archive_Loss           ) State_Diag%Loss           = 0.0_f4
    IF (State_Diag%Archive_Prod           ) State_Diag%Prod           = 0.0_f4
    IF (State_Diag%Archive_Jval           ) State_Diag%Jval           = 0.0_f4
    IF (State_Diag%Archive_JvalO3O1D      ) State_Diag%JvalO3O1D      = 0.0_f4
    IF (State_Diag%Archive_JvalO3O3P      ) State_Diag%JvalO3O3P      = 0.0_f4
    IF (State_Diag%Archive_JNoon          ) State_Diag%JNoon          = 0.0_f4
    IF (State_Diag%Archive_ProdCOfromCH4  ) State_Diag%ProdCOfromCH4  = 0.0_f4
    IF (State_Diag%Archive_ProdCOfromNMVOC) State_Diag%ProdCOfromNMVOC= 0.0_f4
    IF (State_Diag%Archive_OHreactivity   ) State_Diag%OHreactivity   = 0.0_f4
    IF (State_Diag%Archive_RxnRate        ) State_Diag%RxnRate        = 0.0_f4
    IF (State_Diag%Archive_RxnConst       ) State_Diag%RxnConst       = 0.0_f4
    IF (State_Diag%Archive_SatDiagnRxnRate) State_Diag%SatDiagnRxnRate= 0.0_f4
    IF (State_Diag%Archive_KppDiags) THEN
       IF (State_Diag%Archive_KppIntCounts) State_Diag%KppIntCounts   = 0.0_f4
       IF (State_Diag%Archive_KppJacCounts) State_Diag%KppJacCounts   = 0.0_f4
       IF (State_Diag%Archive_KppTotSteps ) State_Diag%KppTotSteps    = 0.0_f4
       IF (State_Diag%Archive_KppAccSteps ) State_Diag%KppAccSteps    = 0.0_f4
       IF (State_Diag%Archive_KppRejSteps ) State_Diag%KppRejSteps    = 0.0_f4
       IF (State_Diag%Archive_KppLuDecomps) State_Diag%KppLuDecomps   = 0.0_f4
       IF (State_Diag%Archive_KppSubsts   ) State_Diag%KppSubsts      = 0.0_f4
       IF (State_Diag%Archive_KppSmDecomps) State_Diag%KppSmDecomps   = 0.0_f4
       IF (State_Diag%Archive_KppAutoReducerNVAR)                            &
                                      State_Diag%KppAutoReducerNVAR   = 0.0_f4
       IF (State_Diag%Archive_KppcNONZERO)  State_Diag%KppcNONZERO    = 0.0_f4
       IF (State_Diag%Archive_KppNegatives) State_Diag%KppNegatives   = 0.0_f4
       IF (State_Diag%Archive_KppNegatives0) State_Diag%KppNegatives0 = 0.0_f4
    ENDIF

    ! Also zero satellite diagnostic archival arrays
    IF ( State_Diag%Archive_SatDiagnLoss ) State_Diag%SatDiagnLoss    = 0.0_f4
    IF ( State_Diag%Archive_SatDiagnProd ) State_Diag%SatDiagnProd    = 0.0_f4
    IF ( State_Diag%Archive_SatDiagnJval ) THEN
       State_Diag%SatDiagnJval = 0.0_f4
    ENDIF
    IF ( State_Diag%Archive_SatDiagnJvalO3O1D ) THEN
       State_Diag%SatDiagnJvalO3O1D = 0.0_f4
    ENDIF
    IF ( State_Diag%Archive_SatDiagnJvalO3O3P ) THEN
       State_Diag%SatDiagnJvalO3O3P = 0.0_f4
    ENDIF

    ! Keep track of the boxes where it is local noon in the JNoonFrac
    ! diagnostic. When time-averaged, this will be the fraction of time
    ! that local noon occurred at a grid box. (bmy, 4/2/19)
    IF ( State_Diag%Archive_JNoonFrac ) THEN
       WHERE( State_Met%IsLocalNoon )
          State_Diag%JNoonFrac = 1.0_f4
       ELSEWHERE
          State_Diag%JNoonFrac = 0.0_f4
       ENDWHERE
    ENDIF

#if defined( MODEL_GEOS )
    IF ( State_Diag%Archive_NoxTau     ) State_Diag%NoxTau(:,:,:) = 0.0_f4
    IF ( State_Diag%Archive_TropNOxTau ) THEN
       State_Diag%TropNOxTau(:,:) = 0.0_f4
       TROPv_NOx_mass(:,:) = 0.0_f4
       TROPv_NOx_tau(:,:)  = 0.0_f4
    ENDIF
#endif

    !========================================================================
    ! Zero out certain species
    ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
    !========================================================================
    DO N = 1, State_Chm%nSpecies

       ! Get info about this species from the species database
       SpcInfo => State_Chm%SpcData(N)%Info

       ! isoprene oxidation counter species
       IF ( TRIM( SpcInfo%Name ) == 'LISOPOH' .or. &
            TRIM( SpcInfo%Name ) == 'LISOPNO3' ) THEN
          State_Chm%Species(N)%Conc(:,:,:) = 0.0_fp
       ENDIF

       ! aromatic oxidation counter species
       IF ( Input_Opt%LSOA .or. Input_Opt%LSVPOA ) THEN
          SELECT CASE ( TRIM( SpcInfo%Name ) )
             CASE ( 'LBRO2H', 'LBRO2N', 'LTRO2H', 'LTRO2N', &
                    'LXRO2H', 'LXRO2N', 'LNRO2H', 'LNRO2N' )
                State_Chm%Species(N)%Conc(:,:,:) = 0.0_fp
          END SELECT
       ENDIF

       ! Sulfate gas/cloud prod diagnostic species
       IF ( TRIM( SpcInfo%Name ) == 'PH2SO4' .or. &
            TRIM( SpcInfo%Name ) == 'PSO4AQ' ) THEN
          State_Chm%Species(N)%Conc(:,:,:) = 0.0_fp
       ENDIF

       ! Free pointer
       SpcInfo => NULL()

    ENDDO

    !========================================================================
    ! Convert species to [molec/cm3] (ewl, 8/16/16)
    !========================================================================

    ! Halt gas-phase chem timer (so that unit conv can be timed separately)
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_End( "=> Gas-phase chem", RC )
    ENDIF

    ! Convert units of all species to molec/cm3 for KPP
    CALL Convert_Spc_Units(                                                  &
         Input_Opt      = Input_Opt,                                         &
         State_Chm      = State_Chm,                                         &
         State_Grid     = State_Grid,                                        &
         State_Met      = State_Met,                                         &
         new_units      = MOLECULES_SPECIES_PER_CM3,                         &
         previous_units = previous_units,                                    &
         RC             = RC                                                )

    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Unit conversion error!'
       CALL GC_Error( ErrMsg, RC, 'fullchem_mod.F90')
       RETURN
    ENDIF

    !========================================================================
    ! Call photolysis routine to compute J-Values
    !========================================================================
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_Start( "=> Photolysis", RC )
    ENDIF

    ! Compute J-values
    IF ( Input_Opt%Do_Photolysis ) THEN
       CALL Do_Photolysis( Input_Opt, State_Chm, State_Diag, &
                           State_Grid, State_Met, RC )
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Error encountered in "Do_Photolysis"!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF
    ENDIF

    !### Debug
    IF ( Input_Opt%Verbose ) THEN
       CALL DEBUG_MSG( '### Do_FullChem: after computing J-values' )
    ENDIF

    ! Start gas-phase chem and photolysis timers again
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_End  ( "=> Photolysis", RC )
       CALL Timer_Start( "=> Gas-phase chem", RC )
    ENDIF

#if defined( MODEL_GEOS ) || defined( MODEL_WRF ) || defined( MODEL_CESM )
    ! Init diagnostics
    IF ( ASSOCIATED(State_Diag%KppError) ) THEN
       State_Diag%KppError(:,:,:) = 0.0
    ENDIF
#endif

    !=======================================================================
    ! Archive concentrations before chemistry
    ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
    !=======================================================================
    IF ( State_Diag%Archive_ConcBeforeChem ) THEN
       ! Point to mapping obj specific to ConcBeforeChem diagnostic collection
       mapData => State_Diag%Map_ConcBeforeChem

       !$OMP PARALLEL DO       &
       !$OMP DEFAULT( SHARED ) &
       !$OMP PRIVATE( N, S   )
       DO S = 1, mapData%nSlots
          N = mapData%slot2id(S)
          State_Diag%ConcBeforeChem(:,:,:,S) = State_Chm%Species(N)%Conc(:,:,:)
       ENDDO
       !$OMP END PARALLEL DO

       ! Free pointer
       mapData => NULL()
    ENDIF

    !=======================================================================
    ! Setup for the KPP standalone interface (Obin Sturm, Bob Yantosca)
    !
    ! NOTE: These routines return immediately if the KPP standalone
    ! interface has been disabled (or if the *.yml file is missing.)
    !=======================================================================

    ! Get the (I,J) grid box indices for active cells that are on this CPU
    ! so that we can print the full chemical state to text files.
    !
    ! For computational efficency, only do this on the first call, as
    ! this information does not change with time.
    IF ( FirstChem ) THEN
       CALL KppSa_Check_Domain( RC )
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Error encountered in "Check_Domain"!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF
    ENDIF

    ! Are we within the time window for archiving model state?
    CALL KppSa_Check_Time( RC )

    !========================================================================
    ! Set up integration convergence conditions and timesteps
    ! (cf. M. J. Evans)
    !
    ! NOTE: ATOL and RTOL are defined in gckpp_Global.F90 so they
    ! are probably only used as INTENT(IN).  Therefore, it is
    ! probably safe to define them here outside the OpenMP loop.
    ! (bmy, 3/28/16)
    !
    ! ICNTRL and RCNTRL now need to be updated within the TimeLoop for
    ! the Rosenbrock_AutoReduce solver (hplin, 4/13/22)
    !========================================================================
    DT   = GET_TS_CHEM()          ! Chemistry timestep [s]
    ATOL = State_Chm%KPP_AbsTol   ! Absolute tolerance
    RTOL = State_Chm%KPP_RelTol   ! Relative tolerance
#if defined( MODEL_GEOS )
    ATOLr = 1.0e-2_dp * Input_Opt%KppTolScale   ! GEOS inflates retry tolerances
    RTOLr = 1.0e-2_dp * Input_Opt%KppTolScale   ! (same as stock MODEL_GEOS retry)
#else
    ATOLr = ATOL                                ! Classic/GCHP: stock retry keeps
    RTOLr = RTOL                                ! the original tolerances
#endif

    !========================================================================
    ! BATCHED CHEMISTRY: runtime switch + per-timestep setup
    !
    ! The switch is the environment variable GC_BATCH_CHEM (=1 to enable),
    ! read once on the first chemistry timestep.  When OFF (the default),
    ! the stock code path below runs completely unchanged.
    !========================================================================
    IF ( .not. BatchChemChecked ) THEN
       CALL Get_Environment_Variable( 'GC_BATCH_CHEM', envVal,               &
                                      STATUS=envStat )
       BatchMode = 0
       IF ( envStat == 0 ) THEN
          IF ( TRIM( envVal ) == '1' ) BatchMode = 1
          IF ( TRIM( envVal ) == '2' ) BatchMode = 2
          IF ( TRIM( envVal ) == '3' ) BatchMode = 3
       ENDIF
       DoBatchChem = ( BatchMode > 0 )
#ifndef GC_GPU_CHEM
       IF ( BatchMode >= 2 ) THEN
          ErrMsg = 'GC_BATCH_CHEM=2/3 (GPU) requires an executable '      // &
                   'configured with -DGC_GPU_LIB=<path to libgcchemgpu.so>!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF
#endif
       ! Optional: GC_BATCH_SORT=0 disables the cost sort (stock order)
       CALL Get_Environment_Variable( 'GC_BATCH_SORT', envVal,               &
                                      STATUS=envStat )
       BatchSort = .not. ( envStat == 0 .and. TRIM( envVal ) == '0' )
       ! Optional (hybrid): initial GPU work fraction and freeze switch
       CALL Get_Environment_Variable( 'GC_GPU_FRAC', envVal,                 &
                                      STATUS=envStat )
       IF ( envStat == 0 .and. LEN_TRIM( envVal ) > 0 ) THEN
          READ( envVal, * ) HybWorkFrac
       ENDIF
       CALL Get_Environment_Variable( 'GC_GPU_FRAC_FIXED', envVal,           &
                                      STATUS=envStat )
       HybFixedFrac = ( envStat == 0 .and. TRIM( envVal ) == '1' )
       HybNdev = 16
       CALL Get_Environment_Variable( 'GC_GPU_NDEV', envVal,                 &
                                      STATUS=envStat )
       IF ( envStat == 0 .and. LEN_TRIM( envVal ) > 0 ) THEN
          READ( envVal, * ) HybNdev
       ENDIF
       IF ( DoBatchChem ) THEN
          IF ( Input_Opt%Use_AutoReduce ) THEN
             ErrMsg = 'GC_BATCH_CHEM=1 is incompatible with the '         // &
                      'auto-reducing solver (set autoreduce_solver '      // &
                      'activate: false in geoschem_config.yml)!'
             CALL GC_Error( ErrMsg, RC, ThisLoc )
             RETURN
          ENDIF
          IF ( Input_Opt%amIRoot ) THEN
             WRITE( 6, '(a)' ) REPEAT( '=', 79 )
             IF ( BatchMode == 1 ) THEN
             WRITE( 6, '(a)' ) 'GC_BATCH_CHEM=1: chemistry will be '      // &
                               'solved as a gathered, cost-sorted batch'
             WRITE( 6, '(a)' ) 'through the argument-based batched '      // &
                               'integrator (gckpp_BatchIntegrator).'
             ELSEIF ( BatchMode == 2 ) THEN
             WRITE( 6, '(a)' ) 'GC_BATCH_CHEM=2: chemistry will be '      // &
                               'solved as a gathered, cost-sorted batch'
             WRITE( 6, '(a)' ) 'on the GPU through libgcchemgpu.so '      // &
                               '(gc_gpu_integrate_batch, OpenACC).'
             ELSE
             WRITE( 6, '(a)' ) 'GC_BATCH_CHEM=3: HYBRID -- the GPU '      // &
                               '(libgcchemgpu.so) solves the expensive head'
             WRITE( 6, '(a)' ) 'of the cost-ordered batch while the '     // &
                               'OpenMP threads solve the tail concurrently.'
             WRITE( 6, '(a,f6.3,a,l1)' ) 'GC_GPU_FRAC (initial GPU work '  // &
                               'fraction) = ', HybWorkFrac,                 &
                               '   fixed = ', HybFixedFrac
             ENDIF
             IF ( .not. BatchSort ) THEN
             WRITE( 6, '(a)' ) 'GC_BATCH_SORT=0: cost sort DISABLED '     // &
                               '(cells dispatched in stock L,J,I order).'
             ENDIF
             WRITE( 6, '(a)' ) REPEAT( '=', 79 )
          ENDIF
#ifdef GC_GPU_CHEM
          IF ( BatchMode >= 2 ) THEN
             ! Prove the mixed-compiler link + device before any chemistry:
             ! device query and a one-cell dummy solve inside the library.
             CALL gc_gpu_info( gpuNdev, gpuNameC, 256 )
             gpuName = ''
             DO N = 1, 255
                IF ( gpuNameC(N) == C_NULL_CHAR ) EXIT
                gpuName(N:N) = gpuNameC(N)
             ENDDO
#ifdef MPI_LOAD_BALANCE
             ! GCHP: only the node's GPU ranks (shm_rank < #devices) create a
             ! device context; every other rank stays CPU-only.
             HybNdevNode = MAX( MIN( HybNdev, gpuNdev, shm_size, 16 ), 0 )
             IF ( shm_rank < HybNdevNode ) THEN
                ! select this rank's own GPU first: without it every GPU rank's
                ! selftest context lands on device 0 (2 contexts x ~25 GB stack
                ! reservation -> CUDA out of memory with 2 GPU ranks per node)
                IF ( gc_gpu_set_device( INT( shm_rank, c_int ) ) < 0 ) THEN
                   gpuRc = -1; gpuNst = 0; gpuTa = 0.0_dp
                ELSE
                   CALL gc_gpu_selftest( gpuRc, gpuNst, gpuTa )
                ENDIF
             ELSE
                gpuRc = 1; gpuNst = 0; gpuTa = 0.0_dp
             ENDIF
             IF ( Input_Opt%amIRoot ) THEN
                WRITE( 6, '(a,i0,a,i0,a)' ) 'GC_HYB_GCHP: ', HybNdevNode,      &
                     ' GPU rank(s) per node out of ', shm_size, ' ranks'
             ENDIF
#else
             CALL gc_gpu_selftest( gpuRc, gpuNst, gpuTa )
#endif
             IF ( Input_Opt%amIRoot ) THEN
                WRITE( 6, '(a,i0,a,a)' ) 'GC_GPU_CHEM: nDev=', gpuNdev,     &
                                       '  device=', TRIM( gpuName )
                WRITE( 6, '(a,i0,a,i0,a,f8.4,a)' )                          &
                     'GC_GPU_CHEM: selftest rc=', gpuRc, ' nsteps=', gpuNst, &
                     ' t=', gpuTa, ' s'
                IF ( gpuRc == 1 .and. gpuNdev > 0 ) THEN
                   WRITE( 6, '(a)' ) 'GPU selftest OK'
                ENDIF
             ENDIF
             IF ( gpuRc /= 1 .or. gpuNdev < 1 ) THEN
                ErrMsg = 'GC_BATCH_CHEM=2: GPU selftest FAILED '          // &
                         '(no device or dummy solve did not converge)!'
                CALL GC_Error( ErrMsg, RC, ThisLoc )
                RETURN
             ENDIF
             ! Hybrid: one host thread per GPU, so never more devices than
             ! OpenMP threads (or than the 16 slots of the per-device arrays)
             HybNdev = MIN( HybNdev, gpuNdev, 16 )
#ifdef MODEL_CLASSIC
#ifndef NO_OMP
             HybNdev = MIN( HybNdev, OMP_GET_MAX_THREADS() )
#endif
#endif
             HybNdev = MAX( HybNdev, 1 )
             IF ( BatchMode == 3 .and. Input_Opt%amIRoot ) THEN
                WRITE( 6, '(a,i0,a,i0,a)' ) 'GC_HYB_CHEM: using ', HybNdev,    &
                     ' of ', gpuNdev, ' visible GPU(s) concurrently'
             ENDIF
          ENDIF
#endif
          ALLOCATE( BatchPrevNsteps( State_Grid%NX, State_Grid%NY,           &
                                     State_Grid%NZ ), STAT=RC )
          IF ( RC /= GC_SUCCESS ) THEN
             ErrMsg = 'Could not allocate BatchPrevNsteps!'
             CALL GC_Error( ErrMsg, RC, ThisLoc )
             RETURN
          ENDIF
          BatchPrevNsteps = 0
       ENDIF
       BatchChemChecked = .TRUE.
    ENDIF

    nGpu    = 0
    nHead   = 0
    nDevUse = 1
#ifndef MPI_LOAD_BALANCE
    IF ( DoBatchChem ) THEN

       ! Pre-scan the grid (serial, cheap) to index the cells that the main
       ! loop will actually solve.  The tests here MUST mirror the CYCLE
       ! conditions of the main loop below (chemistry grid + nested buffer).
       !
       ! The slot assigned to each cell is its position in a STABLE
       ! counting sort by the PREVIOUS timestep's internal step count
       ! (descending), so the batch arrays are gathered directly in cost
       ! order: the most expensive cells occupy the head of the arrays and
       ! the solve loops / GPU launch use plain contiguous index ranges.
       ! With GC_BATCH_SORT=0 (or on the first chemistry timestep, when all
       ! keys are 0) the slots follow the stock L,J,I loop order.
       ALLOCATE( BatchIdxOf( State_Grid%NX, State_Grid%NY, State_Grid%NZ ) )
       BatchIdxOf = 0
       sMax       = 0
       IF ( BatchSort ) sMax = MAXVAL( BatchPrevNsteps )
       ALLOCATE( sCount(0:sMax+1) )
       sCount     = 0
       nCell      = 0
       ! pass 1: count cells per sort key (key 0 = most expensive); the key
       ! is parked in BatchIdxOf as -(key+1) to mark the cell as selected
       DO L = 1, State_Grid%NZ
       DO J = 1, State_Grid%NY
       DO I = 1, State_Grid%NX
          IF ( .not. State_Met%InChemGrid(I,J,L) ) CYCLE
          IF ( State_Grid%NestedGrid ) THEN
             IF ( J <=                 State_Grid%SouthBuffer ) CYCLE
             IF ( J >  State_Grid%NY - State_Grid%NorthBuffer ) CYCLE
             IF ( I <=                 State_Grid%EastBuffer  ) CYCLE
             IF ( I >  State_Grid%NX - State_Grid%WestBuffer  ) CYCLE
          ENDIF
          nCell             = nCell + 1
          sKey              = 0
          IF ( BatchSort ) sKey = sMax - BatchPrevNsteps(I,J,L)
          sCount(sKey)      = sCount(sKey) + 1
          BatchIdxOf(I,J,L) = -( sKey + 1 )
       ENDDO
       ENDDO
       ENDDO
       ! prefix sums: first slot of every key
       sPos = 1
       DO sKey = 0, sMax
          idx          = sCount(sKey)
          sCount(sKey) = sPos
          sPos         = sPos + idx
       ENDDO
       ! pass 2: assign slots (stable within a key: L,J,I order)
       DO L = 1, State_Grid%NZ
       DO J = 1, State_Grid%NY
       DO I = 1, State_Grid%NX
          IF ( BatchIdxOf(I,J,L) < 0 ) THEN
             sKey              = -BatchIdxOf(I,J,L) - 1
             BatchIdxOf(I,J,L) = sCount(sKey)
             sCount(sKey)      = sCount(sKey) + 1
          ENDIF
       ENDDO
       ENDDO
       ENDDO
       DEALLOCATE( sCount )

       ALLOCATE( BatchMap( 3, nCell ), STAT=RC )
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Could not allocate BatchMap!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF
       DO L = 1, State_Grid%NZ
       DO J = 1, State_Grid%NY
       DO I = 1, State_Grid%NX
          IF ( BatchIdxOf(I,J,L) > 0 ) THEN
             BatchMap(1,BatchIdxOf(I,J,L)) = I
             BatchMap(2,BatchIdxOf(I,J,L)) = J
             BatchMap(3,BatchIdxOf(I,J,L)) = L
          ENDIF
       ENDDO
       ENDDO
       ENDDO

       !--------------------------------------------------------------------
       ! How many of the cost-ordered slots are gathered into the batch
       ! ("the head")?  Modes 1 and 2: all of them.  Mode 3 (hybrid): only
       ! the GPU's share; the tail is solved IN PLACE by the stock per-cell
       ! code inside the main loop, concurrently with the GPU launch(es)
       ! that are issued from inside the same loop as soon as the head has
       ! been gathered (so the GPU overlaps the CPU's setup AND solve of the
       ! tail, and the tail pays no gather/scatter at all).
       !--------------------------------------------------------------------
       nHead   = nCell
       nGpu    = 0
       nCpu    = nCell
       nDevUse = 1
       IF ( BatchMode == 3 ) THEN
          ! Work model: cost(slot) = MAX( previous internal step count, 1 );
          ! prefix sums over the cost-ordered slots
          ALLOCATE( HybWork(0:nCell) )
          HybWork(0) = 0
          DO ic = 1, nCell
             HybWork(ic) = HybWork(ic-1) +                                    &
                  MAX( BatchPrevNsteps( BatchMap(1,ic), BatchMap(2,ic),      &
                                        BatchMap(3,ic) ), 1 )
          ENDDO
          wTot = REAL( HybWork(nCell), dp )
          IF ( .not. HybFixedFrac .and. HybRateGpu > 0.0_dp .and.            &
               HybRateCpu > 0.0_dp ) THEN
             HybWorkFrac = HybRateGpu / ( HybRateGpu + HybRateCpu )
             HybWorkFrac = MIN( MAX( HybWorkFrac, 0.01_dp ), 0.99_dp )
          ENDIF
          HybWorkFrac = MIN( MAX( HybWorkFrac, 0.0_dp ), 1.0_dp )
          wTarget = HybWorkFrac * wTot
          DO ic = 1, nCell
             IF ( REAL( HybWork(ic), dp ) > wTarget ) EXIT
             nGpu = ic
          ENDDO
          nCpu  = nCell - nGpu
          nHead = nGpu
          ! device slices of the head (work-balanced, contiguous)
          nDevUse = HybNdev
          IF ( nGpu < nDevUse ) nDevUse = MAX( nGpu, 1 )
          devLo = 1
          devHi = 0
          devTa = 0.0_dp
          devTk = 0.0_dp
          devTw = 0.0_dp
          devT0 = 0
          ! device weights: measured rates once every device has one,
          ! equal shares before that
          devW   = 1.0_dp
          devSum = 0.0_dp
          IF ( ALL( HybDevRate(0:nDevUse-1) > 0.0_dp ) ) THEN
             devW(0:nDevUse-1) = HybDevRate(0:nDevUse-1)
          ENDIF
          DO d = 0, nDevUse-1
             devSum = devSum + devW(d)
          ENDDO
          idx    = 0
          devCum = 0.0_dp
          DO d = 0, nDevUse-1
             devLo(d) = idx + 1
             IF ( d == nDevUse-1 ) THEN
                devHi(d) = nGpu
             ELSE
                devCum  = devCum + devW(d)
                wTarget = REAL( HybWork(nGpu), dp ) * devCum / devSum
                DO ic = idx+1, nGpu
                   IF ( REAL( HybWork(ic), dp ) > wTarget ) EXIT
                   idx = ic
                ENDDO
                devHi(d) = idx
             ENDIF
             idx = devHi(d)
          ENDDO
       ENDIF
       headDone = 0
       devNext  = 0

       ! Batch state arrays: everything the per-cell solve needs, gathered
       ! by the (unchanged) setup loop below; plus the solver outputs.
       ALLOCATE( BatchC      ( NSPEC,  MAX( nHead, 1 ) ),                    &
                 BatchRCONST ( NREACT, MAX( nHead, 1 ) ),                    &
                 BatchICNTRL ( 20,     MAX( nHead, 1 ) ),                    &
                 BatchRCNTRL ( 20,     MAX( nHead, 1 ) ),                    &
                 BatchISTATUS( 20,     MAX( nHead, 1 ) ),                    &
                 BatchRSTATE ( 20,     MAX( nHead, 1 ) ),                    &
                 BatchPerm   (         MAX( nHead, 1 ) ), STAT=RC )
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Could not allocate the batch chemistry arrays!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF
       BatchISTATUS = 0
       BatchRSTATE  = 0.0_dp
       DO ic = 1, MAX( nHead, 1 )
          BatchPerm(ic) = ic
       ENDDO
       IF ( BatchMode == 3 ) THEN
          ! retry buffer + solver outputs of the GPU head (filled at gather
          ! time: the launch modifies BatchC in place)
          ALLOCATE( BatchC0    ( NSPEC, MAX( nGpu, 1 ) ),                    &
                    BatchISTAT8( 8,     MAX( nGpu, 1 ) ),                    &
                    BatchRSTAT3( 3,     MAX( nGpu, 1 ) ),                    &
                    BatchIERR  (        MAX( nGpu, 1 ) ), STAT=RC )
          IF ( RC /= GC_SUCCESS ) THEN
             ErrMsg = 'Could not allocate the hybrid GPU batch arrays!'
             CALL GC_Error( ErrMsg, RC, ThisLoc )
             RETURN
          ENDIF
          BatchIERR = 1
       ENDIF
    ENDIF
    !------------------------------------------------------------------------
    ! Main-loop visit order.  Stock: L,J,I (decoded arithmetically, same
    ! order as the COLLAPSE(3) loop).  Batched/hybrid: the cost-ordered batch
    ! slots first -- GPU head, then CPU tail -- and the non-chemistry cells
    ! (which still need their photolysis diagnostics) last.  Visiting the
    ! head first is what lets the GPU launch happen EARLY in the loop, so
    ! the GPU solve overlaps the CPU's setup and solve of the tail.
    !------------------------------------------------------------------------
    nXY   = State_Grid%NX * State_Grid%NY
    nLoop = nXY * State_Grid%NZ
    IF ( DoBatchChem ) THEN
       ALLOCATE( LoopMap( 3, nLoop ), STAT=RC )
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Could not allocate LoopMap!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF
       LoopMap(:,1:nCell) = BatchMap(:,1:nCell)
       icl = nCell
       DO L = 1, State_Grid%NZ
       DO J = 1, State_Grid%NY
       DO I = 1, State_Grid%NX
          IF ( BatchIdxOf(I,J,L) == 0 ) THEN
             icl            = icl + 1
             LoopMap(1,icl) = I
             LoopMap(2,icl) = J
             LoopMap(3,icl) = L
          ENDIF
       ENDDO
       ENDDO
       ENDDO
    ENDIF
#endif
    CALL SYSTEM_CLOCK( tLoopStart, gpuRate )
    tailPhase = .FALSE.

#if defined(MPI_LOAD_BALANCE)
    ! For load balancing
    NCELL_local = offset

    ! Indexing
    IJL_to_Idx = 0
    Idx_to_IJL = 0

    C_1D(:,offset+1:offset+NCELL_MAX)       = 0.0_fp
    RCONST_1D(:,offset+1:offset+NCELL_MAX)  = 0.0_fp
    ICNTRL_1D(:,offset+1:offset+NCELL_MAX)  = 0
    RCNTRL_1D(:,offset+1:offset+NCELL_MAX)  = 0.0_fp
    ISTATUS_1D(:,offset+1:offset+NCELL_MAX) = 0
    RSTATE_1D(:,offset+1:offset+NCELL_MAX)  = 0.0_fp
    cell_status(offset+1:offset+NCELL_MAX)  = 1
#endif

    !=======================================================================
    ! %%%%% SOLVE CHEMISTRY -- This is the main KPP solver loop %%%%%
    !=======================================================================
100 format('No. of function calls:', i6, /,                                 &
           'No. of jacobian calls:', i6, /,                                 &
           'No. of steps:         ', i6, /,                                 &
           'No. of accepted steps:', i6, /,                                 &
           'No. of rejected steps ', i6, /,                                 &
           '       (except at very beginning)',          /,                 &
           'No. of LU decompositions:             ', i6, /,                 &
           'No. of forward/backward substitutions:', i6, /,                 &
           'No. of singular matrix decompositions:', i6, /,                 &
            /,                                                              &
           'Texit, the time corresponding to the      ',        /,          &
           '       computed Y upon return:            ', f11.4, /,          &
           'Hexit, last accepted step before exit:    ', f11.4, /,          &
           'Hnew, last predicted step (not yet taken):', f11.4 )

    !------------------------------------------------------------------------
    ! Always consider halogens as "fast" species for auto-reduce
    !------------------------------------------------------------------------
#ifdef KPP_INTEGRATOR_AUTOREDUCE
    IF ( FIRSTCHEM .and. Input_Opt%ITS_A_FULLCHEM_SIM ) THEN
       IF ( Input_Opt%AutoReduce_Is_KeepActive ) THEN
          CALL fullchem_AR_KeepHalogensActive( Input_Opt%amIRoot )
       ENDIF
    ENDIF
#endif

    !========================================================================
    ! MAIN LOOP: Compute reaction rates and call chemical solver
    !
    ! For OpenMP builds:
    ! Variables not listed here are held THREADPRIVATE in gckpp_Global.F90
    ! !$OMP COLLAPSE(3) vectorizes the loop and !$OMP DYNAMIC(24) sends
    ! 24 boxes at a time to each core... then when that core is finished,
    ! it gets another chunk of 24 boxes.  This should lead to better
    ! load balancing, and will spread the sunrise/sunset boxes across
    ! more cores.
    !========================================================================
    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I,        J,        L,       N,         idx              )&
    !$OMP PRIVATE( ICNTRL,   C_before_integrate                             )&
    !$OMP PRIVATE( KPPH_before_integrate,       local_RCONST                )&
    !$OMP PRIVATE( SO4_FRAC, IERR,     RCNTRL,  ISTATUS,   RSTATE           )&
    !$OMP PRIVATE( SpcID,    KppID,    F,       P,         Vloc             )&
    !$OMP PRIVATE( Aout,     Thread,   RC,      S,         LCH4             )&
    !$OMP PRIVATE( OHreact,  PCO_TOT,  PCO_CH4, PCO_NMVOC, SR               )&
    !$OMP PRIVATE( SIZE_RES, LWC,      hd,      d,         icl              )&
    !$OMP FIRSTPRIVATE( tailPhase                                           )&
    !$OMP PRIVATE( lc0,      lc1                                            )&
#ifdef MODEL_GEOS
    !$OMP PRIVATE( NOxTau,     NOxConc, NOx_weight, NOx_tau_weighted        )&
#endif
#ifdef MPI_LOAD_BALANCE
    !$OMP COLLAPSE( 3                                                       )&
#endif
    !$OMP SCHEDULE( DYNAMIC, 24                                             )&
    !$OMP REDUCTION( +:errorCount                                           )
#ifndef MPI_LOAD_BALANCE
    DO icl = 1, nLoop
       IF ( DoBatchChem ) THEN
          I = LoopMap(1,icl)
          J = LoopMap(2,icl)
          L = LoopMap(3,icl)
       ELSE
          ! same cell order as the stock COLLAPSE(3) L,J,I loop
          L = ( icl - 1 ) / nXY + 1
          J = MOD( icl - 1, nXY ) / State_Grid%NX + 1
          I = MOD( icl - 1, State_Grid%NX ) + 1
       ENDIF
#else
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX
#endif

       ! Skip to the end of the loop if we have failed integration twice
       IF ( Failed2x ) CYCLE

#ifndef MPI_LOAD_BALANCE
#ifdef GC_GPU_CHEM
       !=====================================================================
       ! HYBRID (GC_BATCH_CHEM=3): launch the GPU(s) FROM INSIDE THE LOOP.
       ! The first nDevUse threads to notice that every head cell has been
       ! gathered each claim one device and issue its (blocking) launch
       ! right here, in their current loop iteration; the other threads
       ! keep taking iterations, i.e. they set up and solve the tail cells
       ! in place while the GPUs run.  Threads never check again once they
       ! have seen the head complete (tailPhase).
       !=====================================================================
       IF ( BatchMode == 3 .and. nGpu > 0 ) THEN
          IF ( .not. tailPhase ) THEN
             !$OMP ATOMIC READ
             hd = headDone
             IF ( hd >= nGpu ) THEN
                tailPhase = .TRUE.
                !$OMP ATOMIC CAPTURE
                d       = devNext
                devNext = devNext + 1
                !$OMP END ATOMIC
                IF ( d < nDevUse ) THEN
                   IF ( devHi(d) >= devLo(d) ) THEN
                      CALL SYSTEM_CLOCK( lc0 )
                      devT0(d) = lc0
                      CALL gc_gpu_integrate_batch_dev( d, devHi(d)-devLo(d)+1, &
                           0.0_dp, DT, BatchC(1,devLo(d)),                   &
                           BatchRCONST(1,devLo(d)), ATOL, RTOL,              &
                           BatchICNTRL(1,devLo(d)), BatchRCNTRL(1,devLo(d)), &
                           BatchPerm, BatchISTAT8(1,devLo(d)),               &
                           BatchRSTAT3(1,devLo(d)), BatchIERR(devLo(d)),     &
                           devTa(d), devTk(d) )
                      CALL SYSTEM_CLOCK( lc1 )
                      devTw(d) = REAL( lc1 - lc0, dp ) / REAL( gpuRate, dp )
                   ENDIF
                ENDIF
             ENDIF
          ENDIF
       ENDIF
#endif
#endif

       !=====================================================================
       ! Initialize private loop variables for each (I,J,L)
       ! Other private variables will be assigned in Set_Kpp_GridBox_Values
       !=====================================================================
       IERR      = 0                        ! KPP success or failure flag
       ICNTRL    = 0                        ! Rosenbrock input (integer)
       RCNTRL    = 0.0_fp                   ! Rosenbrock input (real)
       SO4_FRAC  = 0.0_fp                   ! Frac of SO4 avail for photolysis
       P         = 0                        ! GEOS-Chem photolyis species ID
       LCH4      = 0.0_fp                   ! P/L diag: Methane loss rate
       PCO_TOT   = 0.0_fp                   ! P/L diag: Total P(CO)
       PCO_CH4   = 0.0_fp                   ! P/L diag: P(CO) from CH4
       PCO_NMVOC = 0.0_fp                   ! P/L diag: P(CO) from NMVOC
       SR        = 0.0_fp                   ! Enhancement to O2 catalysis rate
       LWC       = 0.0_fp                   ! Liquid water content
       SIZE_RES  = .FALSE.                  ! Size resolved calculation?
       C         = 0.0_dp                   ! KPP species conc's
       RCONST    = 0.0_dp                   ! KPP rate constants
       PHOTOL    = 0.0_dp                   ! Photolysis array for KPP
       K_CLD     = 0.0_dp                   ! Sulfur in-cloud rxn het rates
       K_MT      = 0.0_dp                   ! Sulfur sea salt rxn het rates
       CFACTOR   = 1.0_dp                   ! KPP conversion factor
       SRO3      = 0.0_dp                   ! Enhanced sulfate production of
       SRHOBr    = 0.0_dp                   !  O3, HOBr, HCl in size-resolved
       SRHOCl    = 0.0_dp                   !  cloud droplets
#ifdef MODEL_CLASSIC
#ifndef NO_OMP
       Thread    = OMP_GET_THREAD_NUM() + 1 ! OpenMP thread number
#endif
#endif

#ifndef MPI_LOAD_BALANCE
       ! Rosenbrock output
       ISTATUS = 0.0_dp
       RSTATE  = 0.0_dp
#endif

#ifdef KPP_INTEGRATOR_AUTOREDUCE
       ! Per discussions for Lin et al., force keepActive throughout the
       ! atmosphere if keepActive option is enabled. (hplin, 2/9/22)
       CALL fullchem_AR_SetKeepActive( option=.TRUE. )
#endif

       ! Check if the current grid cell in this loop should have its
       ! full chemical state printed (concentrations, rates, constants)
       ! for use with the KPP Standalone (psturm, 03/22/24)
       CALL KppSa_Check_ActiveCell( I, J, L )

       ! Start measuring KPP-related routine timing for this grid box
       IF ( State_Diag%Archive_KppTime ) THEN
          call cpu_time(TimeStart)
       ENDIF

       !=====================================================================
       ! Get photolysis rates (daytime only)
       !
       ! NOTE: The ordering of the photolysis reactions here is
       ! the order in the Fast-J definition file FJX_j2j.dat.
       ! I've assumed that these are the same as in the text files
       ! but this may have been changed.  This needs to be checked
       ! through more thoroughly -- M. Long (3/28/16)
       !
       ! ALSO NOTE: We moved this section above the test to see if grid
       ! box (I,J,L) is in the chemistry grid.  This will ensure that
       ! J-value diagnostics are defined for all levels in the column.
       ! This modification was validated by a geosfp_4x5_standard
       ! difference test. (bmy, 1/18/18)
       !
       ! Update SUNCOSmid threshold from 0 to cos(98 degrees) since
       ! fast-jx allows for SZA down to 98 degrees. This is important in
       ! the stratosphere-mesosphere where sunlight still illuminates at
       ! high altitudes if the sun is below the horizon at the surface
       ! (update submitted by E. Fleming (NASA), 10/11/2018)
       !=====================================================================
       IF ( State_Met%SUNCOSmid(I,J) > -0.1391731e+0_fp ) THEN

          ! Only proceed if doing photolysis
          IF ( Input_Opt%Do_Photolysis ) THEN

             ! Get the fraction of H2SO4 that is available for photolysis
             ! (this is only valid for UCX-enabled mechanisms)
             SO4_FRAC = SO4_PHOTFRAC( I, J, L, State_Chm )

             ! Adjust certain photolysis rates:
             ! (1) H2SO4 + hv -> SO2 + OH + OH   (UCX-based mechanisms)
             ! (2) O3    + hv -> O2  + O         (UCX-based mechanisms)
             ! (2) O3    + hv -> OH  + OH        (trop-only mechanisms)
             CALL PHOTRATE_ADJ( Input_Opt, State_Chm,  State_Diag, State_Met,&
                                I,         J,          L,          SO4_FRAC, &
                                IERR )

             ! Loop over the FAST-JX photolysis species
             DO N = 1, State_Chm%Phot%nMaxPhotRxns

                ! Copy photolysis rate from FAST_JX into KPP PHOTOL array
                PHOTOL(N) = State_Chm%Phot%ZPJ(L,N,I,J)

                !============================================================
                ! HISTORY (aka netCDF diagnostics)
                !
                ! Instantaneous photolysis rates [s-1] (aka J-values)
                ! and noontime photolysis rates [s-1]
                !
                !    NOTE: Attach diagnostics here instead of in module
                !    fast_jx_mod.F90 so that we can get the adjusted photolysis
                !    rates (output from routne PHOTRATE_ADJ above).
                !
                ! The mapping between the GEOS-Chem photolysis species and
                ! the FAST-JX photolysis species is contained in the lookup
                ! table in input file FJX_j2j.dat.

                ! Some GEOS-Chem photolysis species may have multiple
                ! branches for photolysis reactions.  These will be
                ! represented by multiple entries in the FJX_j2j.dat
                ! lookup table.
                !
                !    NOTE: For convenience, we have stored the GEOS-Chem
                !    photolysis species index (range: 1..State_Chm%nPhotol)
                !    for each of the FAST-JX photolysis species (range;
                !    1..State_Chm%Phot%nMaxPhotRxns) in the GC_PHOTO_ID array
                !
                ! TODO: Abstract some of this to a subroutine,
                !       to simplify DO_FULLCHEM
                !============================================================

                ! GC photolysis species index
                P = State_Chm%Phot%GC_Photo_Id(N)

                ! If this FAST_JX photolysis species maps to a valid
                ! GEOS-Chem photolysis species (for this simulation)...
                IF ( P > 0 .and. P <= State_Chm%nPhotol ) THEN

                   ! Archive the instantaneous photolysis rate
                   ! (summing over all reaction branches)
                   IF ( State_Diag%Archive_Jval ) THEN
                      S = State_Diag%Map_Jval%id2slot(P)
                      IF ( S > 0 ) THEN
                         State_Diag%Jval(I,J,L,S) =                          &
                         State_Diag%Jval(I,J,L,S) + PHOTOL(N)
                      ENDIF
                   ENDIF

                   ! Satellite diagnostics
                   ! Archive the instantaneous photolysis rate
                   ! (summing over all reaction branches)
                   IF ( State_Diag%Archive_SatDiagnJval ) THEN
                      S = State_Diag%Map_SatDiagnJval%id2slot(P)
                      IF ( S > 0 ) THEN
                         State_Diag%SatDiagnJval(I,J,L,S) =                  &
                         State_Diag%SatDiagnJval(I,J,L,S) + PHOTOL(N)
                      ENDIF
                   ENDIF

                   ! Archive the noontime photolysis rate
                   ! (summing over all reaction branches)
                   IF ( State_Met%IsLocalNoon(I,J) ) THEN
                      IF ( State_Diag%Archive_JNoon ) THEN
                         S = State_Diag%Map_JNoon%id2slot(P)
                         IF ( S > 0 ) THEN
                            State_Diag%JNoon(I,J,L,S) =                      &
                            State_Diag%JNoon(I,J,L,S) + PHOTOL(N)
                         ENDIF
                      ENDIF
                   ENDIF

                ELSE IF ( P == State_Chm%nPhotol+1 ) THEN

                   ! J(O3_O1D).  This used to be stored as the nPhotol+1st
                   ! diagnostic in Jval, but needed to be broken off
                   ! to facilitate cleaner diagnostic indexing (bmy, 6/3/20)
                   IF ( State_Diag%Archive_JvalO3O1D ) THEN
                      State_Diag%JvalO3O1D(I,J,L) =                          &
                      State_Diag%JvalO3O1D(I,J,L) + PHOTOL(N)
                   ENDIF

                   ! J(O3_O1D) for satellite diagnostics
                   IF ( State_Diag%Archive_SatDiagnJvalO3O1D ) THEN
                      State_Diag%SatDiagnJvalO3O1D(I,J,L) =                  &
                      State_Diag%SatDiagnJvalO3O1D(I,J,L) + PHOTOL(N)
                   ENDIF

                ELSE IF ( P == State_Chm%nPhotol+2 ) THEN

                   ! J(O3_O3P).  This used to be stored as the nPhotol+2nd
                   ! diagnostic in Jval, but needed to be broken off
                   ! to facilitate cleaner diagnostic indexing (bmy, 6/3/20)
                   IF ( State_Diag%Archive_JvalO3O3P ) THEN
                      State_Diag%JvalO3O3P(I,J,L) =                          &
                      State_Diag%JvalO3O3P(I,J,L) + PHOTOL(N)
                   ENDIF

                   ! J(O3_O3P) for satellite diagnostics
                   IF ( State_Diag%Archive_SatDiagnJvalO3O3P ) THEN
                      State_Diag%SatDiagnJvalO3O3P(I,J,L) =                  &
                      State_Diag%SatDiagnJvalO3O3P(I,J,L) + PHOTOL(N)
                   ENDIF

                ENDIF
             ENDDO
          ENDIF

       ENDIF

#if defined( MODEL_CESM )
       !=====================================================================
       ! Unphysical fix: Photolyze soluble aerosol tracers
       ! This removes unphysical values of soluble tracers in the UT/LS due
       ! to decoupling of convection and wet scavenging in CESM dynamics.
       !
       ! This process has to be done before InChemGrid as it is supposed to
       ! be active everywhere, especially the stratosphere.
       ! (hplin, 5/30/23)
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !=====================================================================

       IF ( Input_Opt%correctConvUTLS .and. L .ge. State_Met%PBL_TOP_L(I,J) ) THEN

           ! We operate directly on [molec/cm3] species concentrations in State_Chm,
           ! because they have not been copied to C() in KPP yet. But, we can use
           ! PHOTOL(11) which is J-NO2, and scale to create the artificial sink.
           ! This is a consistent handling based off the MOZART-TS1 mechanism
           ! in Emmons et al., 2020 JAMES.
           ScaleCESMLossRate = MAX(0.0_dp, 1 - PHOTOL(11) * .0004_dp * DT)

           State_Chm%Species(id_TSOA0)%Conc(I,J,L) = State_Chm%Species(id_TSOA0)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_TSOA1)%Conc(I,J,L) = State_Chm%Species(id_TSOA1)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_TSOA2)%Conc(I,J,L) = State_Chm%Species(id_TSOA2)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_TSOA3)%Conc(I,J,L) = State_Chm%Species(id_TSOA3)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_ASOA1)%Conc(I,J,L) = State_Chm%Species(id_ASOA1)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_ASOA2)%Conc(I,J,L) = State_Chm%Species(id_ASOA2)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_ASOA3)%Conc(I,J,L) = State_Chm%Species(id_ASOA3)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_ASOAN)%Conc(I,J,L) = State_Chm%Species(id_ASOAN)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_TSOG0)%Conc(I,J,L) = State_Chm%Species(id_TSOG0)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_TSOG1)%Conc(I,J,L) = State_Chm%Species(id_TSOG1)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_TSOG2)%Conc(I,J,L) = State_Chm%Species(id_TSOG2)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_TSOG3)%Conc(I,J,L) = State_Chm%Species(id_TSOG3)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_ASOG1)%Conc(I,J,L) = State_Chm%Species(id_ASOG1)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_ASOG2)%Conc(I,J,L) = State_Chm%Species(id_ASOG2)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_ASOG3)%Conc(I,J,L) = State_Chm%Species(id_ASOG3)%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_NIT  )%Conc(I,J,L) = State_Chm%Species(id_NIT  )%Conc(I,J,L) * ScaleCESMLossRate
           State_Chm%Species(id_NITs )%Conc(I,J,L) = State_Chm%Species(id_NITs )%Conc(I,J,L) * ScaleCESMLossRate

           ! Don't apply this to sulfate as it is not applied in CAM-chem either and will affect the SO4 budget.
           !State_Chm%Species(id_SO4  )%Conc(I,J,L) = State_Chm%Species(id_SO4  )%Conc(I,J,L) * ScaleCESMLossRate
           !State_Chm%Species(id_SO4s )%Conc(I,J,L) = State_Chm%Species(id_SO4s )%Conc(I,J,L) * ScaleCESMLossRate

        ENDIF

#endif  ! MODEL_CESM

       !=====================================================================
       ! Test if we need to do the chemistry for box (I,J,L),
       ! otherwise move onto the next box.
       !=====================================================================

       ! If we are not in the troposphere don't do the chemistry!
       IF ( .not. State_Met%InChemGrid(I,J,L) ) CYCLE

       ! Skipping buffer zone (lzh, 08/10/2014)
       IF ( State_Grid%NestedGrid ) THEN
          IF ( J <=                 State_Grid%SouthBuffer ) CYCLE
          IF ( J >  State_Grid%NY - State_Grid%NorthBuffer ) CYCLE
          IF ( I <=                 State_Grid%EastBuffer  ) CYCLE
          IF ( I >  State_Grid%NX - State_Grid%WestBuffer  ) CYCLE
       ENDIF

       !=====================================================================
       ! Initialize the KPP "C" vector of species concentrations [molec/cm3]
       !=====================================================================
       DO N = 1, NSPEC
          SpcID = State_Chm%Map_KppSpc(N)
          C(N)  = 0.0_dp
          IF ( SpcId > 0 ) C(N) = State_Chm%Species(SpcID)%Conc(I,J,L)
       ENDDO

       !=====================================================================
       ! CHEMISTRY MECHANISM INITIALIZATION (#1)
       !
       ! Populate KPP global variables and arrays in gckpp_global.F90
       !
       ! NOTE: This has to be done before Set_Sulfur_Chem_Rates, so that
       ! the NUMDEN and SR_TEMP KPP variables will be populated first.
       ! Otherwise this can lead to differences in output that are evident
       ! when running with different numbers of OpenMP cores.
       ! See https://github.com/geoschem/geos-chem/issues/1157
       !    -- Bob Yantosca (08 Mar 2022)
       !=====================================================================

       ! Copy values into the various KPP global variables
       CALL Set_Kpp_GridBox_Values( I          = I,                          &
                                    J          = J,                          &
                                    L          = L,                          &
                                    Input_Opt  = Input_Opt,                  &
                                    State_Chm  = State_Chm,                  &
                                    State_Grid = State_Grid,                 &
                                    State_Met  = State_Met,                  &
                                    RC         = RC                         )

       !=====================================================================
       ! CHEMISTRY MECHANISM INITIALIZATION (#2)
       !
       ! Update reaction rates [1/s] for sulfur chemistry in cloud and on
       ! seasalt.  These will be passed to the KPP chemical solver.
       !
       ! NOTE: This has to be done before fullchem_SetStateHet so that
       ! State_Chm%HSO3_aq and State_Chm%SO3_aq will be populated first.
       ! These are copied into State_Het%HSO3_aq and State_Het%SO3_aq.
       ! See https://github.com/geoschem/geos-chem/issues/1157
       !    -- Bob Yantosca (08 Mar 2022)
       !=====================================================================

       ! Compute sulfur chemistry reaction rates [1/s]
       ! If size_res = T, we'll call fullchem_HetDropChem below.
       CALL Set_Sulfur_Chem_Rates( I          = I,                           &
                                   J          = J,                           &
                                   L          = L,                           &
                                   Input_Opt  = Input_Opt,                   &
                                   State_Chm  = State_Chm,                   &
                                   State_Diag = State_Diag,                  &
                                   State_Grid = State_Grid,                  &
                                   State_Met  = State_Met,                   &
                                   size_res   = size_res,                    &
                                   RC         = RC                          )

       !=====================================================================
       ! CHEMISTRY MECHANISM INITIALIZATION (#3)
       !
       ! Populate the various fields of the State_Het object.
       !
       ! NOTE: This has to be done after fullchem_SetStateHet so that
       ! State_Chm%HSO3_aq and State_Chm%SO3_aq will be populated first.
       ! These are copied into State_Het%HSO3_aq and State_Het%SO3_aq.
       ! See https://github.com/geoschem/geos-chem/issues/1157
       !    -- Bob Yantosca (08 Mar 2022)
       !=====================================================================

       ! Populate fields of the State_Het object
       CALL fullchem_SetStateHet( I          = I,                            &
                                  J          = J,                            &
                                  L          = L,                            &
                                  id_DSTbin1 = id_DSTbin1,                   &
                                  id_DSTbin2 = id_DSTbin2,                   &
                                  id_DSTbin3 = id_DSTbin3,                   &
                                  id_DSTbin4 = id_DSTbin4,                   &
                                  id_DSTbin5 = id_DSTbin5,                   &
                                  id_DSTbin6 = id_DSTbin6,                   &
                                  id_DSTbin7 = id_DSTbin7,                   &
                                  id_pFe     = id_pFe,                       &
                                  id_SALA    = id_SALA,                      &
                                  id_SALAAL  = id_SALAAL,                    &
                                  id_SALC    = id_SALC,                      &
                                  id_SALCAL  = id_SALCAL,                    &
                                  id_SO2     = id_SO2,                       &
                                  id_SO4     = id_SO4,                       &
                                  Input_Opt  = Input_Opt,                    &
                                  State_Chm  = State_Chm,                    &
                                  State_Met  = State_Met,                    &
                                  H          = State_Het,                    &
                                  RC         = RC                           )

       !=====================================================================
       ! CHEMISTRY MECHANISM INITIALIZATION (#5)
       !
       ! Call Het_Drop_Chem (formerly located in sulfate_mod.F90) to
       ! estimate the in-cloud sulfate production rate in heterogeneous
       ! cloud droplets based on the Yuen et al., 1996 parameterization.
       ! Code by Becky Alexander (2011) with updates by Mike Long and Bob
       ! Yantosca (2021).
       !
       ! We will only call Het_Drop_Chem if:
       ! (1) It is at least 0.01% cloudy
       ! (2) We are doing a size-resolved computation
       ! (3) The grid box is over water
       ! (4) The temperature is above -5C
       ! (5) Liquid water content is nonzero
       !=====================================================================
       IF ( State_Met%CLDF(I,J,L) > 1.0e-4_fp ) THEN

          ! Liquid water content (same formula from the old sulfate_mod.F90)
          LWC = ( State_Met%QL(I,J,L) * State_Met%AIRDEN(I,J,L)              &
              *   1.0e-3_fp           / State_Met%CLDF(I,J,L)               )


          ! Eexecute fullchem_HetDropChem if criteria are satisfied
          ! NOTE: skip if LWC is very small, which will blow up equations!
          IF ( ( size_res                                           )  .and. &
               ( State_Met%IsWater(I,J)                             )  .and. &
               ( TEMP                    > 268.15_fp                )  .and. &
               ( LWC                     > 1.0e-20_fp               ) ) THEN

             CALL fullchem_HetDropChem( I         = I,                       &
                                        J         = J,                       &
                                        L         = L,                       &
                                        Input_Opt = Input_Opt,               &
                                        State_Met = State_Met,               &
                                        State_Chm = State_Chm               )
          ENDIF

       ENDIF

       !=====================================================================
       ! Prepare arrays
       !=====================================================================

       ! Zero out dummy species index in KPP
       DO F = 1, NFAM
          KppID = PL_Kpp_Id(F)
          IF ( KppID > 0 ) C(KppID) = 0.0_dp
       ENDDO

       !=====================================================================
       ! Update reaction rates
       !=====================================================================

       ! Update the array of rate constants
       CALL Update_RCONST()

       !=====================================================================
       ! HISTORY (aka netCDF diagnostics)
       !
       ! Archive KPP reaction rates [molec cm-3 s-1]
       ! See gckpp_Monitor.F90 for a list of chemical reactions
       !
       ! NOTE: In KPP 2.5.0+, VAR and FIX are now private to the integrator
       ! and point to C.  Therefore, pass C(1:NVAR) instead of VAR and
       ! C(NVAR+1:NSPEC) instead of FIX to routine FUN.
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !=====================================================================
       IF ( State_Diag%Archive_RxnRate                                  .or. &
            State_Diag%Archive_SatDiagnRxnRate                        ) THEN
  
          ! Get equation rates (Aout)
          CALL Fun( V       = C(1:NVAR),                                     &
                    F       = C(NVAR+1:NSPEC),                               &
                    RCT     = RCONST,                                        &
                    Vdot    = Vloc,                                          &
                    Aout    = Aout                                          )

          ! Archive the RxnRate diagnostic collection
          IF ( State_Diag%Archive_RxnRate ) THEN
             DO S = 1, State_Diag%Map_RxnRate%nSlots
                N = State_Diag%Map_RxnRate%slot2Id(S)
                State_Diag%RxnRate(I,J,L,S) = Aout(N)
             ENDDO
          ENDIF

          ! Archive the SatDiagnRxnRate diagnostic collection
          IF ( State_Diag%Archive_SatDiagnRxnRate ) THEN
             DO S = 1, State_Diag%Map_SatDiagnRxnRate%nSlots
                N = State_Diag%Map_SatDiagnRxnRate%slot2Id(S)
                State_Diag%SatDiagnRxnRate(I,J,L,S) = Aout(N)
             ENDDO
          ENDIF
       ENDIF

       ! Archive KPP reaction rate constants (RCONST). The units vary.
       ! They are already updated in Update_RCONST, and do not require
       ! a call of Fun(). (hplin, 3/28/23)
       IF ( State_Diag%Archive_RxnConst ) THEN

          DO S = 1, State_Diag%Map_RxnConst%nSlots
             N = State_Diag%Map_RxnConst%slot2Id(S)
             State_Diag%RxnConst(I,J,L,S) = RCONST(N)
          ENDDO

       ENDIF

#ifdef KPP_INTEGRATOR_AUTOREDUCE
       !=====================================================================
       ! Set options for the KPP integrator in vectors ICNTRL and RCNTRL
       ! This now needs to be done within the parallel loop
       !=====================================================================
       CALL fullchem_AR_SetIntegratorOptions( Input_Opt, State_Chm,          &
                                              State_Met, FirstChem,          &
                                              I,         J,         L,       &
                                              ICNTRL,    RCNTRL             )
#endif

#ifndef MPI_LOAD_BALANCE
       !=====================================================================
       ! BATCHED CHEMISTRY: gather this cell's fully-prepared per-cell KPP
       ! state into the batch arrays and defer the solve to the cost-sorted
       ! batch loop that follows this parallel loop.  Everything gathered
       ! here was built by the unchanged setup code above (same unit
       ! conversions, same rate-constant updates, same het-chem state).
       !=====================================================================
       IF ( DoBatchChem ) THEN
          idx = BatchIdxOf(I,J,L)
          IF ( idx <= nHead ) THEN
             BatchC(:,idx)      = C
             BatchRCONST(:,idx) = RCONST
             BatchICNTRL(:,idx) = ICNTRL
             BatchRCNTRL(:,idx) = RCNTRL
             IF ( BatchMode == 3 ) THEN
                BatchC0(:,idx) = C
                !$OMP ATOMIC
                headDone = headDone + 1
             ENDIF
             CYCLE
          ENDIF
          ! tail slot (hybrid): fall through to the stock in-place solve
       ENDIF

       !=====================================================================
       ! Integrate the box forwards (if not using MPI load balancing)
       !=====================================================================

       ! Store concentrations before the call to "Integrate".  This will
       ! let us reset concentrations before calling "Integrate" a 2nd time.
       C_before_integrate = C

       ! Do the same for the KPP initial timestep
       ! Save local rate constants too
       KPPH_before_integrate = State_Chm%KPPHvalue(I,J,L)
       local_RCONST          = RCONST

       ! Call the KPP integrator
       ! NOTE: Some integrators (like LSODE) will overwrite the TIN value
       ! upon exit.  To prevent this, pass 0.0, DT as the 1st 2 arguments.
       CALL Integrate( 0.0_dp, DT, ICNTRL, RCNTRL, ISTATUS, RSTATE, IERR )

       ! Print grid box indices to screen if integrate failed
       IF ( IERR < 0 ) THEN

          ! Turn off error output after a certain limit is reached
          IF ( .not. doSuppress ) THEN
             WRITE( 6, * ) '### INTEGRATE RETURNED ERROR AT: ', I, J, L
             errorCount = errorCount + 1
             IF ( errorCount > INTEGRATE_FAIL_TOGGLE ) THEN
                WRITE( 6, '(a)' ) &
                   '### Further error output has been switched off'
                doSuppress = .TRUE.
             ENDIF
          ENDIF

#if defined( MODEL_GEOS ) || defined( MODEL_WRF ) || defined( MODEL_CESM )
          ! Keep track of number of error boxes
          IF ( State_Diag%Archive_KppError ) THEN
             State_Diag%KppError(I,J,L) = State_Diag%KppError(I,J,L) + 1.0
          ENDIF
#endif
       ENDIF

#if defined( MODEL_GEOS )
       ! Mark integration as erroneous if negative concentrations so that
       ! it will be repeated below (cakelle2, 2023/10/26)
       IF ( IERR >= 0 .AND. Input_Opt%KppCheckNegatives >= 0 ) THEN
          IF ( ( Input_Opt%KppCheckNegatives==0 .AND. &
               State_Met%InStratMeso(I,J,L) ) .OR. &
               ( L > (  State_Grid%NZ - Input_Opt%KppCheckNegatives) ) ) THEN
             IF ( ANY(C < 0.0_dp) ) THEN
                IERR = -999
                ! Include negative concentration boxes within error box
                ! diagnostic
                IF ( State_Diag%Archive_KppError ) THEN
                   State_Diag%KppError(I,J,L) = &
                        State_Diag%KppError(I,J,L) + 1.0
                ENDIF
             ENDIF
          ENDIF
       ENDIF
#endif

       !=====================================================================
       ! HISTORY: Archive KPP solver diagnostics
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !=====================================================================
       IF ( State_Diag%Archive_KppDiags ) THEN

          ! Check for negative concentrations after first integration
          IF ( State_Diag%Archive_KppNegatives0 ) THEN
             State_Diag%KppNegatives0(I,J,L) = REAL( COUNT( C < 0.0_dp ), KIND=4 )
          ENDIF
          
          ! # of integrator calls
          IF ( State_Diag%Archive_KppIntCounts ) THEN
             State_Diag%KppIntCounts(I,J,L) = ISTATUS(1)
          ENDIF

          ! # of times Jacobian was constructed
          IF ( State_Diag%Archive_KppJacCounts ) THEN
             State_Diag%KppJacCounts(I,J,L) = ISTATUS(2)
          ENDIF

          ! # of internal timesteps
          IF ( State_Diag%Archive_KppTotSteps ) THEN
             State_Diag%KppTotSteps(I,J,L) = ISTATUS(3)
          ENDIF

          ! # of accepted internal timesteps
          IF ( State_Diag%Archive_KppAccSteps ) THEN
             State_Diag%KppAccSteps(I,J,L) = ISTATUS(4)
          ENDIF

          ! # of rejected internal timesteps
          IF ( State_Diag%Archive_KppRejSteps ) THEN
             State_Diag%KppRejSteps(I,J,L) = ISTATUS(5)
          ENDIF

          ! # of LU-decompositions
          IF ( State_Diag%Archive_KppLuDecomps ) THEN
             State_Diag%KppLuDecomps(I,J,L) = ISTATUS(6)
          ENDIF

          ! # of forward and backwards substitutions
          IF ( State_Diag%Archive_KppSubsts ) THEN
             State_Diag%KppSubsts(I,J,L) = ISTATUS(7)
          ENDIF

          ! # of singular-matrix decompositions
          IF ( State_Diag%Archive_KppSmDecomps ) THEN
             State_Diag%KppSmDecomps(I,J,L) = ISTATUS(8)
          ENDIF

#ifdef KPP_INTEGRATOR_AUTOREDUCE
          ! Update autoreduce solver statistics
          ! (only if the autoreduction is turned on)
          IF ( Input_Opt%Use_AutoReduce ) THEN
             CALL fullchem_AR_UpdateKppDiags( I, J, L, RSTATE, State_Diag )
          ENDIF
#endif
       ENDIF

       !=====================================================================
       ! Try another time if it failed
       !=====================================================================
       IF ( IERR < 0 ) THEN

          ! Zero the first time step (Hstart).  Also reset C with
          ! concentrations prior to the 1st call to "Integrate".
          RCNTRL(3) = 0.0_dp
          C         = C_before_integrate

#if defined( MODEL_GEOS )
          ! In GEOS also inflate the error tolerances (cakelle2, 2023/10/26)
          ATOL = 1.0e-2_dp * Input_Opt%KppTolScale
          RTOL = 1.0e-2_dp * Input_Opt%KppTolScale
#endif

          ! Disable auto-reduce solver for the second iteration for safety
          IF ( Input_Opt%Use_AutoReduce ) THEN
             RCNTRL(12) = -1.0_dp ! without using ICNTRL
          ENDIF

          ! Update rates again
          CALL Update_RCONST()

          ! Call the integrator
          ! NOTE: Some integrators (like LSODE) will overwrite the TIN value
          ! upon exit.  To prevent this, pass 0.0, DT as the 1st 2 arguments.
          CALL Integrate( 0.0_dp, DT, ICNTRL, RCNTRL, ISTATUS, RSTATE, IERR )

          !==================================================================
          ! HISTORY: Archive KPP solver diagnostics
          ! This time, add to the existing value
          !
          ! !TODO: Abstract this into a separate routine
          !==================================================================
          IF ( State_Diag%Archive_KppDiags ) THEN

             ! # of integrator calls
             IF ( State_Diag%Archive_KppIntCounts ) THEN
                State_Diag%KppIntCounts(I,J,L) =                             &
                State_Diag%KppIntCounts(I,J,L) + ISTATUS(1)
             ENDIF

             ! # of times Jacobian was constructed
             IF ( State_Diag%Archive_KppJacCounts ) THEN
                State_Diag%KppJacCounts(I,J,L) =                             &
                State_Diag%KppJacCounts(I,J,L) + ISTATUS(2)
             ENDIF

             ! # of internal timesteps
             IF ( State_Diag%Archive_KppTotSteps ) THEN
                State_Diag%KppTotSteps(I,J,L) =                              &
                State_Diag%KppTotSteps(I,J,L) + ISTATUS(3)
             ENDIF

             ! # of accepted internal timesteps
             IF ( State_Diag%Archive_KppAccSteps ) THEN
                State_Diag%KppAccSteps(I,J,L) =                              &
                State_Diag%KppAccSteps(I,J,L) + ISTATUS(4)
             ENDIF

             ! # of rejected internal timesteps
             IF ( State_Diag%Archive_KppRejSteps ) THEN
                State_Diag%KppRejSteps(I,J,L) =                              &
                State_Diag%KppRejSteps(I,J,L) + ISTATUS(5)
             ENDIF

             ! # of LU-decompositions
             IF ( State_Diag%Archive_KppLuDecomps ) THEN
                State_Diag%KppLuDecomps(I,J,L) =                             &
                State_Diag%KppLuDecomps(I,J,L) + ISTATUS(6)
             ENDIF

             ! # of forward and backwards substitutions
             IF ( State_Diag%Archive_KppSubsts ) THEN
                State_Diag%KppSubsts(I,J,L) =                                &
                State_Diag%KppSubsts(I,J,L) + ISTATUS(7)
             ENDIF

             ! # of singular-matrix decompositions
!             IF ( State_Diag%Archive_KppSmDecomps ) THEN
!                State_Diag%KppSmDecomps(I,J,L) =                             &
!                State_Diag%KppSmDecomps(I,J,L) + ISTATUS(8)
!             ENDIF
          ENDIF

          !==================================================================
          ! Exit upon the second failure
          !==================================================================
          IF ( IERR < 0 ) THEN

             ! Print error message
             WRITE(6,     '(a   )' ) '## INTEGRATE FAILED TWICE !!! '
             WRITE(ERRMSG,'(a,i3)' ) 'Integrator error code :', IERR

#if defined( MODEL_GEOS ) || defined( MODEL_WRF ) || defined( MODEL_CESM )
             IF ( Input_Opt%KppStop ) THEN
                CALL ERROR_STOP(ERRMSG, 'INTEGRATE_KPP')
             ELSE
                ! Revert to concentrations prior to 1st call to "Integrate"
                C = C_before_integrate
             ENDIF

             ! Keep track of error boxes
             IF ( State_Diag%Archive_KppError ) THEN
                State_Diag%KppError(I,J,L) = State_Diag%KppError(I,J,L) + 1.0
             ENDIF
#else
             !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
             ! Make sure only one thread at a time executes this block
             !$OMP CRITICAL
             !
             ! Set a flag to break out of loop gracefully
             ! NOTE: You can set a GDB breakpoint here to examine the error
             Failed2x = .TRUE.

             ! Print concentrations at failure grid box
             PRINT*, REPEAT( '#', 79 )
             PRINT*, '### KPP DEBUG OUTPUT!'
             PRINT*, '### Species concentrations at problem box ', I, J, L
             PRINT*, REPEAT( '#', 79 )
             DO N = 1, NSPEC
                PRINT*, C(N), TRIM( ADJUSTL( SPC_NAMES(N) ) )
             ENDDO

             ! Print rate constants at failure grid box
             PRINT*, REPEAT( '#', 79 )
             PRINT*, '### KPP DEBUG OUTPUT!'
             PRINT*, '### Reaction rates at problem box ', I, J, L
             PRINT*, REPEAT( '#', 79 )
             DO N = 1, NREACT
                PRINT*, RCONST(N), TRIM( ADJUSTL( EQN_NAMES(N) ) )
             ENDDO
             !
             !$OMP END CRITICAL
             !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

             ! Start skipping to end of loop upon 2 failures in a row
             CYCLE
#endif
          ENDIF

       ENDIF

       !=====================================================================
       ! Continue upon successful return...
       !=====================================================================

       ! Revert Alkalinity (only when using sulfur chemistry in KPP)
       IF ( .not. State_Chm%Do_SulfateMod_SeaSalt ) THEN
          CALL fullchem_ConvertEquivToAlk()
       ENDIF

       ! Save Hnew (the last predicted but not taken step) from the 3rd slot
       ! of RSTATE into State_Chm so that it can be written to the restart
       ! file.  For simulations that are broken into multiple stages,
       ! Hstart will be initialized to the value of Hnew from the restart
       ! file at startup (see above).
       State_Chm%KPPHvalue(I,J,L) = RSTATE(Nhnew)

       ! Batched/hybrid chemistry: this cell's internal step count is the
       ! next timestep's cost-sort key (tail cells solved in place)
       IF ( DoBatchChem ) BatchPrevNsteps(I,J,L) = ISTATUS(3)

       ! Save cpu time spent for bulk of KPP-related routines for 
       ! History archival (hplin, 11/8/21)
       IF ( State_Diag%Archive_KppTime ) THEN
          call cpu_time(TimeEnd)
          State_Diag%KppTime(I,J,L) = TimeEnd - TimeStart
       ENDIF

       ! Write chemical state to file for the kpp standalone interface
       ! No external logic needed, this subroutine exits early if the
       ! chemical state should not be printed (psturm, 03/23/24)
       CALL KppSa_Write_Samples(                                             &
            I            = I,                                                &
            J            = J,                                                &
            L            = L,                                                &
            initC        = C_before_integrate,                               &
            localRCONST  = local_RCONST,                                     &
            initHvalue   = KPPH_before_integrate,                            &
            exitHvalue   = RSTATE(Nhexit),                                   &
            ICNTRL       = ICNTRL,                                           &
            RCNTRL       = RCNTRL,                                           &
            State_Grid   = State_Grid,                                       &
            State_Chm    = State_Chm,                                        &
            State_Met    = State_Met,                                        &
            Input_Opt    = Input_Opt,                                        &
            KPP_TotSteps = ISTATUS(3),                                       &
            RC           = RC                                               )

       !=====================================================================
       ! Check we have no negative values and copy the concentrations
       ! calculated from the C array back into State_Chm%Species%Conc
       !=====================================================================

       ! Loop over KPP species
       DO N = 1, NSPEC

          ! GEOS-Chem species ID
          SpcID = State_Chm%Map_KppSpc(N)

          ! Skip if this is not a GEOS-Chem species
          IF ( SpcID <= 0 ) CYCLE

          ! Scan for negatives
          IF ( State_Diag%Archive_KppNegatives ) THEN
             IF ( C(N) < 0.0_dp ) THEN 
                State_Diag%KppNegatives(I,J,L) = &
                     State_Diag%KppNegatives(I,J,L) + 1.0_f4
             ENDIF
          ENDIF

          ! Set negative concentrations to zero
          C(N) = MAX( C(N), 0.0_dp )

          ! Copy concentrations back into State_Chm%Species
          State_Chm%Species(SpcID)%Conc(I,J,L) = REAL( C(N), kind=fp )

       ENDDO

#ifdef TOMAS
       !-----------------------------------------------------------------
       ! FOR TOMAS MICROPHYSICS:
       !
       ! Obtain P/L with a unit [kg S] for tracing
       ! gas-phase sulfur species production (SO2, SO4, MSA)
       ! (win, 8/4/09)
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !-----------------------------------------------------------------

       ! Calculate H2SO4 production rate [kg s-1] in each
       ! time step (win, 8/4/09)
       H2SO4_RATE(I,J,L) = C(ind_PH2SO4) / AVO * 98.e-3_fp * &
                           State_Met%AIRVOL(I,J,L)    * &
                           1.0e+6_fp / DT  ! kg s-1 box-1

       IF ( H2SO4_RATE(I,J,L) < 0.0d0) THEN
          write(*,*) "H2SO4_RATE negative in fullchem_mod.F90!!", &
               I, J, L, "was:", H2SO4_RATE(I,J,L), "  setting to 0.0d0"
          H2SO4_RATE(I,J,L) = 0.0d0
       ENDIF

       !IF (H2SO4_RATE(I,J,L) > 0.0_fp .AND. L == 1) THEN
       !   print*, 'DEBUG H2SO4_RATE I,J,L:', I, J, L, H2SO4_RATE(I,J,L)
       !ENDIF
       ! DEBUG: check PSO4AQ accumulation after KPP integration
       !IF (C(ind_PSO4AQ) > 1.0d4 .AND. L == 1) THEN
       !   print*, 'DEBUG PSO4AQ C(ind_PSO4AQ) I,J,L:', I, J, L, C(ind_PSO4AQ)
       !ENDIF

       PSO4AQ_RATE(I,J,L) = C(ind_PSO4AQ) / AVO * 98.e-3_fp * &
                            State_Met%AIRVOL(I,J,L)    * &
                            1.0e+6_fp ! kg per timestep box-1
       ! DEBUG
       !IF (PSO4AQ_RATE(I,J,L) > 0.0_fp .AND. L == 1) THEN
       !     print*, 'DEBUG PSO4AQ_RATE I,J,L:', I, J, L, PSO4AQ_RATE(I,J,L)
       !ENDIF

       IF ( PSO4AQ_RATE(I,J,L) < 0.0d0) THEN
          write(*,*) "PSO4AQ_RATE negative in fullchem_mod.F90", &
               I, J, L, "was:", PSO4AQ_RATE(I,J,L), "  setting to 0.0d0"
          PSO4AQ_RATE(I,J,L) = 0.0d0
       ENDIF
#endif  ! TOMAS

#ifdef MODEL_CESM
       !---------------------------------------------------------------------
       ! Calculate H2SO4 production rate for coupling to CESM 
       ! (interface to MAM4 nucleation)
       !---------------------------------------------------------------------

       ! mol/mol = molec cm-3 * g * mol(Air)-1 * kg g-1 * m-3 cm3 /     &
       !           (molec mol-1 * kg m-3) = mol/molAir
       State_Chm%H2SO4_PRDR(I,J,L) = C(id_PSO4) * AIRMW * 1e-3_fp &
            * 1.0e+6_fp / (AVO * State_Met%AIRDEN(I,J,L))

       IF ( State_Chm%H2SO4_PRDR(I,J,L) < 0.0d0) THEN
          write(*,*) "H2SO4_PRDR negative in fullchem_mod.F90!!", &
               I, J, L, "was:", State_Chm%H2SO4_PRDR(I,J,L),      &
               "  setting to 0.0d0"
          State_Chm%H2SO4_PRDR(I,J,L) = 0.0d0
       ENDIF
#endif  ! MODEL_CESM

#ifdef MODEL_GEOS
       !--------------------------------------------------------------------
       ! Archive NOx lifetime [h]
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !--------------------------------------------------------------------
       IF ( State_Diag%Archive_NoxTau .OR. &
            State_Diag%Archive_TropNOxTau ) THEN
          CALL Fun( V       = C(1:NVAR),                                     &
                    F       = C(NVAR+1:NSPEC),                               &
                    RCT     = RCONST,                                        &
                    Vdot    = Vloc,                                          &
                    Aout    = Aout                                          )
          NOxTau = Vloc(ind_NO) + Vloc(ind_NO2) + Vloc(ind_NO3)         &
                 + 2.*Vloc(ind_N2O5) + Vloc(ind_ClNO2) + Vloc(ind_HNO2) &
                 + Vloc(ind_HNO4)
          NOxConc = C(ind_NO) + C(ind_NO2) + C(ind_NO3) + 2.*C(ind_N2O5)     &
                  + C(ind_ClNO2) + C(ind_HNO2) + C(ind_HNO4)
          ! NOx chemical lifetime per grid cell
          IF ( State_Diag%Archive_NoxTau ) THEN
             NoxTau = ( NOxConc / (-1.0_f4*NOxTau) ) / 3600.0_f4
             IF ( NoxTau > 0.0_f4 ) THEN
                State_Diag%NOxTau(I,J,L) = &
                     min(1.0e10_f4,max(1.0e-10_f4,NOxTau))
             ELSE
                State_Diag%NOxTau(I,J,L) = &
                     max(-1.0e10_f4,min(-1.0e-10_f4,NOxTau))
             ENDIF
          ENDIF
          ! NOx chemical lifetime per trop. column
          IF ( State_Diag%Archive_TropNOxTau ) THEN
             NOx_weight = ( NOxConc )*State_Met%AIRDEN(I,J,L) *  &
                  State_Met%DELP_DRY(I,J,L)
             NOx_tau_weighted = &
                  ( NOxConc / ( -1.0_f4*NOxTau*3600.0_f4 ) ) * NOx_weight
             IF ( ABS(NOx_tau_weighted) < 1.0e8 ) THEN
               NOx_tau_weighted = ( NINT(NOx_tau_weighted)*1.0e6 )*1.0e-6_f4
             ELSE
                IF ( NOx_tau_weighted > 0.0 ) THEN
                   NOx_tau_weighted = 1.0e8
                ELSE
                   NOx_tau_weighted = -1.0e8
                ENDIF
             ENDIF
             IF ( State_Met%InTroposphere(I,J,L) ) THEN
               TROPv_NOx_mass(I,J) = TROPv_NOx_mass(I,J) + NOx_weight
               TROPv_NOx_tau(I,J)  = TROPv_NOx_tau(I,J) + NOx_tau_weighted
             ENDIF
          ENDIF
       ENDIF
#endif  ! MODEL_GEOS

       !====================================================================
       ! HISTORY (aka netCDF diagnostics)
       !
       ! Prod and loss of families or species [molec/cm3/s]
       !
       ! NOTE: KppId is the KPP ID # for each of the prod and loss
       ! diagnostic species.  This is the value used to index the
       ! KPP "C" array (in module gckpp_Global.F90).
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !====================================================================

       ! Chemical loss of species or families [molec/cm3/s]
       IF ( State_Diag%Archive_Loss ) THEN
          DO S = 1, State_Diag%Map_Loss%nSlots
             KppId = State_Diag%Map_Loss%slot2Id(S)
             State_Diag%Loss(I,J,L,S) = C(KppID) / DT
          ENDDO
       ENDIF

       ! Chemical production of species or families [molec/cm3/s]
       IF ( State_Diag%Archive_Prod ) THEN
          DO S = 1, State_Diag%Map_Prod%nSlots
             KppID = State_Diag%Map_Prod%slot2Id(S)
             State_Diag%Prod(I,J,L,S) = C(KppID) / DT
          ENDDO
       ENDIF

       ! Satellite diagnostic: Chemical loss [molec/cm3/s]
       IF ( State_Diag%Archive_SatDiagnLoss ) THEN
          DO S = 1, State_Diag%Map_SatDiagnLoss%nSlots
             KppId = State_Diag%Map_SatDiagnLoss%slot2Id(S)
             State_Diag%SatDiagnLoss(I,J,L,S) = C(KppID) / DT
          ENDDO
       ENDIF

       ! Satellite diagnostic: Chemical production [molec/cm3/s]
       IF ( State_Diag%Archive_SatDiagnProd ) THEN
          DO S = 1, State_Diag%Map_SatDiagnProd%nSlots
             KppID = State_Diag%Map_SatDiagnProd%slot2Id(S)
             State_Diag%SatDiagnProd(I,J,L,S) = C(KppID) / DT
          ENDDO
       ENDIF

       !--------------------------------------------------------------------
       ! Archive prod/loss fields for CO in the carbon simulation
       ! [molec/cm3/s]
       ! (In practice, we only need to do this from benchmark simulations)
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !--------------------------------------------------------------------
       IF ( State_Diag%Archive_ProdCOfromCH4     .or.    &
            State_Diag%Archive_ProdCOfromNMVOC ) THEN

          ! Total production of CO
          PCO_TOT   = C(id_PCO) / DT

          ! Loss of CO from CH4
          LCH4      = C(id_LCH4) / DT

          ! P(CO)_CH4 is LCH4. Cap so that it is never greater
          ! than total P(CO) to prevent negative P(CO)_NMVOC.
          PCO_CH4   = MIN( LCH4, PCO_TOT )

          ! P(CO) from NMVOC is the remaining P(CO)
          PCO_NMVOC = PCO_TOT - PCO_CH4

          ! Archive P(CO) from CH4 for CO in carbon simulations
          IF ( State_Diag%Archive_ProdCOfromCH4 ) THEN
             State_Diag%ProdCOfromCH4(I,J,L) = PCO_CH4
          ENDIF

          ! Archive P(CO) from NMVOC for CO in carbon simulations
          IF ( State_Diag%Archive_ProdCOfromNMVOC ) THEN
             State_Diag%ProdCOfromNMVOC(I,J,L) = PCO_NMVOC
          ENDIF

       ENDIF

       !====================================================================
       ! HISTORY (aka netCDF diagnostics)
       !
       ! Write out OH reactivity.  The OH reactivity is defined here as the
       ! inverse of its life-time. In a crude ad-hoc approach, manually add
       ! all OH reactants (ckeller, 9/20/2017)
       !====================================================================
       IF ( State_Diag%Archive_OHreactivity           .or.  &
            State_Diag%Archive_SatDiagnOHreactivity ) THEN

          ! Archive OH reactivity diagnostic
          CALL Get_OHreactivity ( C, RCONST, OHreact )
          IF ( State_Diag%Archive_OHreactivity ) THEN
             State_Diag%OHreactivity(I,J,L) = OHreact
          ENDIF
          IF ( State_Diag%Archive_SatDiagnOHreactivity ) THEN
             State_Diag%SatDiagnOHreactivity(I,J,L) = OHreact
          ENDIF

       ENDIF

#else  ! MPI_LOAD_BALANCE
       !=====================================================================
       ! If doing MPI load balancing, rather than integrating, instead
       ! make a note of how many cells we actually have, then go back to
       ! the beginning of the loop. The rest of the execution that is skipped
       ! will be done following the end of this loop.
       !=====================================================================
       NCELL_local = NCELL_local + 1
       C_1D(:,NCELL_local)      = C(:)
       RCONST_1D(:,NCELL_local) = RCONST(:)
       ICNTRL_1D(:,NCELL_local) = ICNTRL(:)
       RCNTRL_1D(:,NCELL_local) = RCNTRL(:)

       ! map to shared memory
       IJL_to_Idx(I,J,L) = NCELL_local
       cell_status(NCELL_local) = cell_status(NCELL_local) - 1
#endif  ! MPI_LOAD_BALANCE

#ifndef MPI_LOAD_BALANCE
    ENDDO ! icl
#else
    ENDDO ! I
    ENDDO ! J
    ENDDO ! L
#endif
    !$OMP END PARALLEL DO
    CALL SYSTEM_CLOCK( tLoopEnd )
    IF ( ALLOCATED( LoopMap ) ) DEALLOCATE( LoopMap )

#ifndef MPI_LOAD_BALANCE
    !=======================================================================
    ! BATCHED CHEMISTRY: cost-sorted batch solve + scatter
    !
    ! (b) Sort the batch by the PREVIOUS timestep's per-cell internal step
    !     count (descending).  The sort is a permutation array only: the
    !     batch data stays in place, we just dispatch the most expensive
    !     cells first so the dynamic OpenMP schedule balances well (and so
    !     a future CPU/GPU split can peel the expensive head of the list).
    !     On the first chemistry timestep all keys are 0 => stock order.
    ! (c) Solve every cell through the ARGUMENT-BASED batched integrator
    !     (Integrate_Model -> Integrate_Cell_S), replicating the stock
    !     retry-on-failure logic.
    ! (d) Scatter results back with the same post-solve code as the stock
    !     loop (concentrations, warm-start cache, diagnostics).
    !=======================================================================
    IF ( DoBatchChem .and. ( .not. Failed2x ) ) THEN

       ! (b) The batch arrays were gathered directly in cost order (see the
       !     pre-scan); BatchPerm is the identity (set there).

#ifdef GC_GPU_CHEM
       IF ( BatchMode == 2 ) THEN
       !--------------------------------------------------------------------
       ! (c-GPU) Solve the whole batch with ONE library launch.  Cell ic of
       ! the launch solves column BatchPerm(ic), so the cost-sorted order
       ! is honoured without repacking.  The library returns the same
       ! ISTATUS(1:8)/RSTATE(1:3) bookkeeping the CPU path gets from
       ! Integrate_Model.  The retry-on-failure protocol is identical to
       ! the CPU loop (reset C, zero Hstart, solve again, accumulate
       ! counters, abort with the same debug printout on a 2nd failure);
       ! the failed cells are re-launched as a small second batch.
       !--------------------------------------------------------------------
       ALLOCATE( BatchC0    ( NSPEC, nCell ),                                &
                 BatchISTAT8( 8,     nCell ),                                &
                 BatchRSTAT3( 3,     nCell ),                                &
                 BatchIERR  (        nCell ), STAT=RC )
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Could not allocate the GPU batch arrays!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF

       ! Keep the pre-solve concentrations (retry buffer, all cells)
       !$OMP PARALLEL DO DEFAULT( SHARED ) PRIVATE( ic )
       DO ic = 1, nCell
          BatchC0(:,ic) = BatchC(:,ic)
       ENDDO
       !$OMP END PARALLEL DO

       ! ---- the launch (serial, from the master thread) ----
       CALL SYSTEM_CLOCK( gpuC0, gpuRate )
       CALL gc_gpu_integrate_batch( nCell, 0.0_dp, DT, BatchC, BatchRCONST,  &
                                    ATOL, RTOL, BatchICNTRL, BatchRCNTRL,    &
                                    BatchPerm, BatchISTAT8, BatchRSTAT3,     &
                                    BatchIERR, gpuTa, gpuTk )
       CALL SYSTEM_CLOCK( gpuC1 )
       gpuTw      = REAL( gpuC1 - gpuC0, dp ) / REAL( gpuRate, dp )
       GpuNcalls  = GpuNcalls  + 1
       GpuNcells  = GpuNcells  + nCell
       GpuTapi    = GpuTapi    + gpuTa
       GpuTkernel = GpuTkernel + gpuTk
       GpuTwall   = GpuTwall   + gpuTw

       ! Post-process attempt 1 (host, threaded): counters, negatives diag
       nFail = 0
       !$OMP PARALLEL DO                                                     &
       !$OMP DEFAULT( SHARED                                                )&
       !$OMP PRIVATE( ic, I, J, L                                           )&
       !$OMP REDUCTION( +:nFail                                             )
       DO ic = 1, nCell
          BatchISTATUS(1:8,ic) = BatchISTAT8(:,ic)
          BatchRSTATE (1:3,ic) = BatchRSTAT3(:,ic)
          IF ( State_Diag%Archive_KppDiags ) THEN
             IF ( State_Diag%Archive_KppNegatives0 ) THEN
                I = BatchMap(1,ic)
                J = BatchMap(2,ic)
                L = BatchMap(3,ic)
                State_Diag%KppNegatives0(I,J,L) =                            &
                     REAL( COUNT( BatchC(:,ic) < 0.0_dp ), KIND=4 )
             ENDIF
          ENDIF
          IF ( BatchIERR(ic) < 0 ) nFail = nFail + 1
       ENDDO
       !$OMP END PARALLEL DO

       ! Per-timestep diagnostic line (verbose runs only)
       IF ( Input_Opt%amIRoot .and. Input_Opt%Verbose ) THEN
          WRITE( 6, '(a,i4,a,i7,a,i5,a,f8.3,a,f8.3,a,f8.3,a,f9.2,a,f9.2)' )  &
               'GC_GPU_CHEM: call', GpuNcalls, ' nCell=', nCell,             &
               ' nFail=', nFail, ' api_s=', gpuTa, ' kernel_s=', gpuTk,      &
               ' wall_s=', gpuTw, ' cum_api_s=', GpuTapi,                    &
               ' cum_kernel_s=', GpuTkernel
       ENDIF

       !------------------------------------------------------------------
       ! Retry failed cells (same protocol as the CPU loop)
       !------------------------------------------------------------------
       IF ( nFail > 0 ) THEN
          ALLOCATE( FailIdx   (         nFail ), FailPerm  (      nFail ),   &
                    FailC     ( NSPEC,  nFail ), FailRCONST( NREACT, nFail ),&
                    FailICNTRL( 20,     nFail ), FailRCNTRL( 20,   nFail ),  &
                    FailISTAT ( 8,      nFail ), FailRSTAT ( 3,    nFail ),  &
                    FailIERR  (         nFail ) )
          kf = 0
          DO ic = 1, nCell
             IF ( BatchIERR(ic) < 0 ) THEN
                I = BatchMap(1,ic)
                J = BatchMap(2,ic)
                L = BatchMap(3,ic)
                ! Print grid box indices to screen if integrate failed
                IF ( .not. doSuppress ) THEN
                   WRITE( 6, * ) '### INTEGRATE RETURNED ERROR AT: ', I, J, L
                   errorCount = errorCount + 1
                   IF ( errorCount > INTEGRATE_FAIL_TOGGLE ) THEN
                      WRITE( 6, '(a)' ) &
                         '### Further error output has been switched off'
                   ENDIF
                ENDIF
                ! Zero Hstart and reset C to its pre-solve values
                kf                 = kf + 1
                FailIdx(kf)        = ic
                FailPerm(kf)       = kf
                FailC(:,kf)        = BatchC0(:,ic)
                FailRCONST(:,kf)   = BatchRCONST(:,ic)
                FailICNTRL(:,kf)   = BatchICNTRL(:,ic)
                FailRCNTRL(:,kf)   = BatchRCNTRL(:,ic)
                FailRCNTRL(3,kf)   = 0.0_dp
             ENDIF
          ENDDO

          ! Call the integrator again (2nd launch, failed cells only)
          CALL gc_gpu_integrate_batch( nFail, 0.0_dp, DT, FailC, FailRCONST, &
                                       ATOLr, RTOLr, FailICNTRL, FailRCNTRL,   &
                                       FailPerm, FailISTAT, FailRSTAT,       &
                                       FailIERR, gpuT2a, gpuT2k )
          GpuNretry  = GpuNretry  + nFail
          GpuTapi    = GpuTapi    + gpuT2a
          GpuTkernel = GpuTkernel + gpuT2k
          GpuTwall   = GpuTwall   + gpuT2a

          DO kf = 1, nFail
             ic = FailIdx(kf)
             I  = BatchMap(1,ic)
             J  = BatchMap(2,ic)
             L  = BatchMap(3,ic)
             BatchC(:,ic)         = FailC(:,kf)
             ! Accumulate counters over both attempts
             BatchISTATUS(1:8,ic) = BatchISTATUS(1:8,ic) + FailISTAT(:,kf)
             BatchRSTATE (1:3,ic) = FailRSTAT(:,kf)

             !===========================================================
             ! Exit upon the second failure
             !===========================================================
             IF ( FailIERR(kf) < 0 ) THEN
                WRITE(6,     '(a   )' ) '## INTEGRATE FAILED TWICE !!! '
                WRITE(ERRMSG,'(a,i3)' ) 'Integrator error code :',           &
                                        FailIERR(kf)
                Failed2x = .TRUE.
                PRINT*, REPEAT( '#', 79 )
                PRINT*, '### KPP DEBUG OUTPUT!'
                PRINT*, '### Species concentrations at problem box ', I, J, L
                PRINT*, REPEAT( '#', 79 )
                DO N = 1, NSPEC
                   PRINT*, BatchC(N,ic), TRIM( ADJUSTL( SPC_NAMES(N) ) )
                ENDDO
                PRINT*, REPEAT( '#', 79 )
                PRINT*, '### KPP DEBUG OUTPUT!'
                PRINT*, '### Reaction rates at problem box ', I, J, L
                PRINT*, REPEAT( '#', 79 )
                DO N = 1, NREACT
                   PRINT*, BatchRCONST(N,ic), TRIM( ADJUSTL( EQN_NAMES(N) ) )
                ENDDO
                EXIT
             ENDIF
          ENDDO
          DEALLOCATE( FailIdx, FailPerm, FailC, FailRCONST, FailICNTRL,      &
                      FailRCNTRL, FailISTAT, FailRSTAT, FailIERR )
       ENDIF

       ! Persist each cell's internal step count (next timestep's sort key)
       ! and the solve-time diagnostic.  The GPU has no per-cell timer, so
       ! KppTime is the launch wall time spread evenly over the cells.
       IF ( .not. Failed2x ) THEN
          !$OMP PARALLEL DO DEFAULT( SHARED ) PRIVATE( ic, I, J, L )
          DO ic = 1, nCell
             I = BatchMap(1,ic)
             J = BatchMap(2,ic)
             L = BatchMap(3,ic)
             BatchPrevNsteps(I,J,L) = BatchISTATUS(3,ic)
             IF ( State_Diag%Archive_KppTime ) THEN
                State_Diag%KppTime(I,J,L) = gpuTw / REAL( nCell, dp )
             ENDIF
          ENDDO
          !$OMP END PARALLEL DO
       ENDIF
       DEALLOCATE( BatchC0, BatchISTAT8, BatchRSTAT3, BatchIERR )

       ELSEIF ( BatchMode == 3 ) THEN
       !--------------------------------------------------------------------
       ! (c-HYBRID) The GPU launches were issued from inside the main loop
       ! (see there) and the CPU tail was solved in place by the stock code.
       ! Here: fall-back launches for any device slice that no thread got
       ! to claim (e.g. the head completed in the loop's very last
       ! iterations), then the head's post-processing, failure retries,
       ! rate estimates and diagnostics.
       !--------------------------------------------------------------------
       tMinLaunch = tLoopEnd
       DO d = 0, MIN( devNext, nDevUse ) - 1
          IF ( devHi(d) >= devLo(d) ) tMinLaunch = MIN( tMinLaunch, devT0(d) )
       ENDDO
       DO d = devNext, nDevUse-1
          IF ( devHi(d) >= devLo(d) ) THEN
             CALL SYSTEM_CLOCK( gpuC0 )
             devT0(d) = gpuC0
             CALL gc_gpu_integrate_batch_dev( d, devHi(d)-devLo(d)+1, 0.0_dp, &
                          DT, BatchC(1,devLo(d)), BatchRCONST(1,devLo(d)),    &
                          ATOL, RTOL, BatchICNTRL(1,devLo(d)),                &
                          BatchRCNTRL(1,devLo(d)), BatchPerm,                 &
                          BatchISTAT8(1,devLo(d)), BatchRSTAT3(1,devLo(d)),   &
                          BatchIERR(devLo(d)), devTa(d), devTk(d) )
             CALL SYSTEM_CLOCK( gpuC1 )
             devTw(d) = REAL( gpuC1 - gpuC0, dp ) / REAL( gpuRate, dp )
          ENDIF
       ENDDO
       CALL SYSTEM_CLOCK( hybC1 )
       tRegion = REAL( hybC1 - tLoopStart, dp ) / REAL( gpuRate, dp )
       ! GPU side: devices ran concurrently -> slowest device; API/kernel
       ! seconds summed over devices.  CPU side: the tail was set up and
       ! solved between the first launch and the end of the loop.
       gpuTa = 0.0_dp
       gpuTk = 0.0_dp
       gpuTw = 0.0_dp
       DO d = 0, nDevUse-1
          gpuTa = gpuTa + devTa(d)
          gpuTk = gpuTk + devTk(d)
          gpuTw = MAX( gpuTw, devTw(d) )
       ENDDO
       tCpuMax = REAL( hybC1 - tMinLaunch, dp ) / REAL( gpuRate, dp )
       tThr    = REAL( tMinLaunch - tLoopStart, dp ) / REAL( gpuRate, dp )

       ! ---- GPU head: counters, negatives diagnostic, failure count ----
       nFail = 0
       !$OMP PARALLEL DO                                                     &
       !$OMP DEFAULT( SHARED                                                )&
       !$OMP PRIVATE( ic, I, J, L                                           )&
       !$OMP REDUCTION( +:nFail                                             )
       DO ic = 1, nGpu
          BatchISTATUS(1:8,ic) = BatchISTAT8(:,ic)
          BatchRSTATE (1:3,ic) = BatchRSTAT3(:,ic)
          IF ( State_Diag%Archive_KppDiags ) THEN
             IF ( State_Diag%Archive_KppNegatives0 ) THEN
                I = BatchMap(1,ic)
                J = BatchMap(2,ic)
                L = BatchMap(3,ic)
                State_Diag%KppNegatives0(I,J,L) =                            &
                     REAL( COUNT( BatchC(:,ic) < 0.0_dp ), KIND=4 )
             ENDIF
          ENDIF
          IF ( BatchIERR(ic) < 0 ) nFail = nFail + 1
       ENDDO
       !$OMP END PARALLEL DO

       ! Cells that failed on the GPU are retried on the CPU with the stock
       ! protocol (reset C, zero Hstart, solve again; abort on 2nd failure)
       IF ( nFail > 0 .and. ( .not. Failed2x ) ) THEN
          DO ic = 1, nGpu
             IF ( BatchIERR(ic) >= 0 ) CYCLE
             I = BatchMap(1,ic)
             J = BatchMap(2,ic)
             L = BatchMap(3,ic)
             IF ( .not. doSuppress ) THEN
                WRITE( 6, * ) '### INTEGRATE RETURNED ERROR AT: ', I, J, L
                errorCount = errorCount + 1
                IF ( errorCount > INTEGRATE_FAIL_TOGGLE ) THEN
                   WRITE( 6, '(a)' ) &
                      '### Further error output has been switched off'
                   doSuppress = .TRUE.
                ENDIF
             ENDIF
             ICNTRL       = BatchICNTRL(:,ic)
             RCNTRL       = BatchRCNTRL(:,ic)
             RCNTRL(3)    = 0.0_dp
             BatchC(:,ic) = BatchC0(:,ic)
             CALL Integrate_Model( 0.0_dp, DT, ICNTRL, RCNTRL, ATOLr, RTOLr, &
                                   BatchC(1:NVAR,ic),                        &
                                   BatchC(NVAR+1:NSPEC,ic),                  &
                                   BatchRCONST(:,ic),                        &
                                   ISTATUS, RSTATE, IERR )
             BatchISTATUS(:,ic) = BatchISTATUS(:,ic) + ISTATUS
             BatchRSTATE(:,ic)  = RSTATE
             GpuNretry          = GpuNretry + 1
             IF ( IERR < 0 ) THEN
                WRITE(6,     '(a   )' ) '## INTEGRATE FAILED TWICE !!! '
                WRITE(ERRMSG,'(a,i3)' ) 'Integrator error code :', IERR
                Failed2x = .TRUE.
                PRINT*, REPEAT( '#', 79 )
                PRINT*, '### KPP DEBUG OUTPUT!'
                PRINT*, '### Species concentrations at problem box ', I, J, L
                PRINT*, REPEAT( '#', 79 )
                DO N = 1, NSPEC
                   PRINT*, BatchC(N,ic), TRIM( ADJUSTL( SPC_NAMES(N) ) )
                ENDDO
                PRINT*, REPEAT( '#', 79 )
                PRINT*, '### KPP DEBUG OUTPUT!'
                PRINT*, '### Reaction rates at problem box ', I, J, L
                PRINT*, REPEAT( '#', 79 )
                DO N = 1, NREACT
                   PRINT*, BatchRCONST(N,ic), TRIM( ADJUSTL( EQN_NAMES(N) ) )
                ENDDO
                EXIT
             ENDIF
          ENDDO
       ENDIF

       ! Persist the GPU head's step counts (next timestep's sort key and
       ! work model) and the solve-time diagnostic (launch wall time spread
       ! evenly over the head cells; the tail was timed per cell in place).
       IF ( .not. Failed2x ) THEN
          !$OMP PARALLEL DO DEFAULT( SHARED ) PRIVATE( ic, I, J, L )
          DO ic = 1, nGpu
             I = BatchMap(1,ic)
             J = BatchMap(2,ic)
             L = BatchMap(3,ic)
             BatchPrevNsteps(I,J,L) = BatchISTATUS(3,ic)
             IF ( State_Diag%Archive_KppTime ) THEN
                State_Diag%KppTime(I,J,L) = gpuTw / REAL( MAX( nGpu, 1 ), dp )
             ENDIF
          ENDDO
          !$OMP END PARALLEL DO
       ENDIF

       ! ---- update the measured work rates (EMA) for the next split ----
       DO d = 0, nDevUse-1
          IF ( devHi(d) >= devLo(d) .and. devTw(d) > 0.0_dp ) THEN
             rNew = REAL( HybWork(devHi(d)) - HybWork(devLo(d)-1), dp )      &
                    / devTw(d)
             IF ( HybDevRate(d) > 0.0_dp ) THEN
                HybDevRate(d) = 0.5_dp * HybDevRate(d) + 0.5_dp * rNew
             ELSE
                HybDevRate(d) = rNew
             ENDIF
          ENDIF
       ENDDO
       IF ( nGpu > 0 .and. gpuTw > 0.0_dp ) THEN
          rNew = REAL( HybWork(nGpu), dp ) / gpuTw
          IF ( HybRateGpu > 0.0_dp ) THEN
             HybRateGpu = 0.5_dp * HybRateGpu + 0.5_dp * rNew
          ELSE
             HybRateGpu = rNew
          ENDIF
       ENDIF
       IF ( nCpu > 0 .and. tCpuMax > 0.0_dp ) THEN
          rNew = ( wTot - REAL( HybWork(nGpu), dp ) ) / tCpuMax
          IF ( HybRateCpu > 0.0_dp ) THEN
             HybRateCpu = 0.5_dp * HybRateCpu + 0.5_dp * rNew
          ELSE
             HybRateCpu = rNew
          ENDIF
       ENDIF

       ! ---- bookkeeping + per-timestep diagnostic line ----
       GpuNcalls   = GpuNcalls   + 1
       GpuNcells   = GpuNcells   + nGpu
       GpuTapi     = GpuTapi     + gpuTa
       GpuTkernel  = GpuTkernel  + gpuTk
       GpuTwall    = GpuTwall    + gpuTw
       HybCellsCpu = HybCellsCpu + nCpu
       HybTcpu     = HybTcpu     + tCpuMax
       HybTsolve   = HybTsolve   + tRegion
       ! Per-timestep diagnostic lines (verbose runs only)
       IF ( Input_Opt%amIRoot .and. Input_Opt%Verbose ) THEN
          WRITE( 6, '(a,i4,a,i7,a,i7,a,f6.3,a,i2,a,f8.3,a,f8.3,a,f8.3,a,f8.3,a,i4,a,f9.2,a,f9.2,a,f9.2)' ) &
               'GC_HYB_CHEM: call', GpuNcalls, ' nGpu=', nGpu,               &
               ' nCpu=', nCpu, ' frac=', HybWorkFrac, ' ndev=', nDevUse,     &
               ' t_head=', tThr, ' t_gpu=', gpuTw, ' t_cpu=', tCpuMax,       &
               ' t_loop=', tRegion,                                          &
               ' nFail=', nFail, ' cum_loop=', HybTsolve,                    &
               ' cum_gpu=', GpuTwall, ' cum_cpu=', HybTcpu
          IF ( nDevUse > 1 ) THEN
             WRITE( 6, '(a,16(f7.3,1x))' ) 'GC_HYB_CHEM:   per-device t_gpu=',&
                  ( devTw(d), d = 0, nDevUse-1 )
             WRITE( 6, '(a,16(i7,1x))' )   'GC_HYB_CHEM:   per-device nCell=',&
                  ( devHi(d)-devLo(d)+1, d = 0, nDevUse-1 )
          ENDIF
       ENDIF
       DEALLOCATE( HybWork, BatchC0, BatchISTAT8, BatchRSTAT3, BatchIERR )

       ELSE   ! BatchMode == 1: CPU batch solve loop
#endif
       !--------------------------------------------------------------------
       ! (c) Solve the batch (expensive cells dispatched first)
       !--------------------------------------------------------------------
       !$OMP PARALLEL DO                                                     &
       !$OMP DEFAULT( SHARED                                                )&
       !$OMP PRIVATE( ic,      idx,      I,       J,        L,       N      )&
       !$OMP PRIVATE( IERR,    ICNTRL,   RCNTRL,  ISTATUS,  RSTATE,  Cb4    )&
       !$OMP PRIVATE( TimeStart,         TimeEnd                            )&
       !$OMP SCHEDULE( DYNAMIC, 24                                          )&
       !$OMP REDUCTION( +:errorCount                                        )
       DO ic = 1, nCell

          ! Skip to the end of the loop if we have failed integration twice
          IF ( Failed2x ) CYCLE

          idx = BatchPerm(ic)
          I   = BatchMap(1,idx)
          J   = BatchMap(2,idx)
          L   = BatchMap(3,idx)

          ! Start measuring KPP solve timing for this grid box.
          ! NOTE: on the batched path this covers the solve only (the
          ! setup work was timed inside the gather loop is not included).
          IF ( State_Diag%Archive_KppTime ) THEN
             CALL cpu_time( TimeStart )
          ENDIF

          ICNTRL = BatchICNTRL(:,idx)
          RCNTRL = BatchRCNTRL(:,idx)

          ! Keep the pre-solve concentrations so that we can reset them
          ! before calling the integrator a 2nd time (mirrors the stock
          ! C_before_integrate logic).
          Cb4 = BatchC(:,idx)

          ! Call the argument-based batched integrator (replicates the
          ! stock wrapper's option merging + ros_Integrator numerics)
          CALL Integrate_Model( 0.0_dp, DT, ICNTRL, RCNTRL, ATOL, RTOL,      &
                                BatchC(1:NVAR,idx),                          &
                                BatchC(NVAR+1:NSPEC,idx),                    &
                                BatchRCONST(:,idx),                          &
                                ISTATUS, RSTATE, IERR )

          BatchISTATUS(:,idx) = ISTATUS
          BatchRSTATE(:,idx)  = RSTATE

          ! Check for negative concentrations after first integration
          ! (stock code archives this after the FIRST attempt)
          IF ( State_Diag%Archive_KppDiags ) THEN
             IF ( State_Diag%Archive_KppNegatives0 ) THEN
                State_Diag%KppNegatives0(I,J,L) =                            &
                     REAL( COUNT( BatchC(:,idx) < 0.0_dp ), KIND=4 )
             ENDIF
          ENDIF

          ! Print grid box indices to screen if integrate failed
          IF ( IERR < 0 ) THEN
             ! Turn off error output after a certain limit is reached
             IF ( .not. doSuppress ) THEN
                WRITE( 6, * ) '### INTEGRATE RETURNED ERROR AT: ', I, J, L
                errorCount = errorCount + 1
                IF ( errorCount > INTEGRATE_FAIL_TOGGLE ) THEN
                   WRITE( 6, '(a)' ) &
                      '### Further error output has been switched off'
                   doSuppress = .TRUE.
                ENDIF
             ENDIF
          ENDIF

          !==================================================================
          ! Try another time if it failed
          !==================================================================
          IF ( IERR < 0 ) THEN

             ! Zero the first time step (Hstart).  Also reset the cell's
             ! concentrations to their values prior to the 1st solve.
             ! NOTE: the stock path calls Update_RCONST() again here, which
             ! recomputes identical values (its inputs are unchanged); the
             ! batched path reuses the gathered RCONST (same approach as
             ! the MPI load-balancing path).
             RCNTRL(3)     = 0.0_dp
             BatchC(:,idx) = Cb4

             ! Call the integrator again
             CALL Integrate_Model( 0.0_dp, DT, ICNTRL, RCNTRL, ATOLr, RTOLr, &
                                   BatchC(1:NVAR,idx),                       &
                                   BatchC(NVAR+1:NSPEC,idx),                 &
                                   BatchRCONST(:,idx),                       &
                                   ISTATUS, RSTATE, IERR )

             ! Accumulate counters over both attempts (the stock code
             ! archives attempt 1 with "=" and attempt 2 with "+=")
             BatchISTATUS(:,idx) = BatchISTATUS(:,idx) + ISTATUS
             BatchRSTATE(:,idx)  = RSTATE

             !===============================================================
             ! Exit upon the second failure
             !===============================================================
             IF ( IERR < 0 ) THEN

                ! Print error message
                WRITE(6,     '(a   )' ) '## INTEGRATE FAILED TWICE !!! '
                WRITE(ERRMSG,'(a,i3)' ) 'Integrator error code :', IERR

                !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                ! Make sure only one thread at a time executes this block
                !$OMP CRITICAL
                !
                ! Set a flag to break out of loop gracefully
                Failed2x = .TRUE.

                ! Print concentrations at failure grid box
                PRINT*, REPEAT( '#', 79 )
                PRINT*, '### KPP DEBUG OUTPUT!'
                PRINT*, '### Species concentrations at problem box ', I, J, L
                PRINT*, REPEAT( '#', 79 )
                DO N = 1, NSPEC
                   PRINT*, BatchC(N,idx), TRIM( ADJUSTL( SPC_NAMES(N) ) )
                ENDDO

                ! Print rate constants at failure grid box
                PRINT*, REPEAT( '#', 79 )
                PRINT*, '### KPP DEBUG OUTPUT!'
                PRINT*, '### Reaction rates at problem box ', I, J, L
                PRINT*, REPEAT( '#', 79 )
                DO N = 1, NREACT
                   PRINT*, BatchRCONST(N,idx), TRIM( ADJUSTL( EQN_NAMES(N) ) )
                ENDDO
                !
                !$OMP END CRITICAL
                !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

                ! Start skipping to end of loop upon 2 failures in a row
                CYCLE
             ENDIF
          ENDIF

          ! Persist this cell's internal step count: it is next timestep's
          ! cost-sort key.
          BatchPrevNsteps(I,J,L) = BatchISTATUS(3,idx)

          ! Save cpu time spent in the solve for History archival
          IF ( State_Diag%Archive_KppTime ) THEN
             CALL cpu_time( TimeEnd )
             State_Diag%KppTime(I,J,L) = TimeEnd - TimeStart
          ENDIF

       ENDDO
       !$OMP END PARALLEL DO
#ifdef GC_GPU_CHEM
       ENDIF   ! BatchMode
#endif

    ENDIF

    IF ( DoBatchChem .and. ( .not. Failed2x ) ) THEN
       !--------------------------------------------------------------------
       ! (d) Scatter results back (identical to the stock loop's post-solve
       !     code; C and RCONST are restored into the THREADPRIVATE KPP
       !     globals per cell so the same helper routines can run).
       ! NOTE: the KPP-standalone sample writer (KppSa_Write_Samples) is
       ! not supported on the batched path.
       !--------------------------------------------------------------------
       !$OMP PARALLEL DO                                                     &
       !$OMP DEFAULT( SHARED                                                )&
       !$OMP PRIVATE( ic,      I,        J,       L,        N,       S      )&
       !$OMP PRIVATE( F,       KppID,    SpcID,   ISTATUS,  RSTATE,  RC     )&
       !$OMP PRIVATE( OHreact, LCH4,     PCO_TOT, PCO_CH4,  PCO_NMVOC       )&
       !$OMP SCHEDULE( DYNAMIC, 24                                          )
       DO ic = 1, nHead

          I = BatchMap(1,ic)
          J = BatchMap(2,ic)
          L = BatchMap(3,ic)

          ! Restore this cell's state into the THREADPRIVATE KPP globals
          C       = BatchC(:,ic)
          RCONST  = BatchRCONST(:,ic)
          ISTATUS = BatchISTATUS(:,ic)
          RSTATE  = BatchRSTATE(:,ic)

          !===================================================================
          ! Continue upon successful return...
          !===================================================================

          ! Revert Alkalinity (only when using sulfur chemistry in KPP)
          IF ( .not. State_Chm%Do_SulfateMod_SeaSalt ) THEN
             CALL fullchem_ConvertEquivToAlk()
          ENDIF

          ! Save Hnew (the last predicted but not taken step) from the 3rd
          ! slot of RSTATE into State_Chm so that it can be written to the
          ! restart file.
          State_Chm%KPPHvalue(I,J,L) = RSTATE(Nhnew)

          !===================================================================
          ! HISTORY: Archive KPP solver diagnostics
          ! (KppNegatives0 was archived in the solve loop above, right
          ! after the first integration attempt, as in the stock code.)
          !===================================================================
          IF ( State_Diag%Archive_KppDiags ) THEN

             ! # of integrator calls
             IF ( State_Diag%Archive_KppIntCounts ) THEN
                State_Diag%KppIntCounts(I,J,L) = ISTATUS(1)
             ENDIF

             ! # of times Jacobian was constructed
             IF ( State_Diag%Archive_KppJacCounts ) THEN
                State_Diag%KppJacCounts(I,J,L) = ISTATUS(2)
             ENDIF

             ! # of internal timesteps
             IF ( State_Diag%Archive_KppTotSteps ) THEN
                State_Diag%KppTotSteps(I,J,L) = ISTATUS(3)
             ENDIF

             ! # of accepted internal timesteps
             IF ( State_Diag%Archive_KppAccSteps ) THEN
                State_Diag%KppAccSteps(I,J,L) = ISTATUS(4)
             ENDIF

             ! # of rejected internal timesteps
             IF ( State_Diag%Archive_KppRejSteps ) THEN
                State_Diag%KppRejSteps(I,J,L) = ISTATUS(5)
             ENDIF

             ! # of LU-decompositions
             IF ( State_Diag%Archive_KppLuDecomps ) THEN
                State_Diag%KppLuDecomps(I,J,L) = ISTATUS(6)
             ENDIF

             ! # of forward and backwards substitutions
             IF ( State_Diag%Archive_KppSubsts ) THEN
                State_Diag%KppSubsts(I,J,L) = ISTATUS(7)
             ENDIF

             ! # of singular-matrix decompositions
             IF ( State_Diag%Archive_KppSmDecomps ) THEN
                State_Diag%KppSmDecomps(I,J,L) = ISTATUS(8)
             ENDIF
          ENDIF

          !===================================================================
          ! Check we have no negative values and copy the concentrations
          ! calculated from the C array back into State_Chm%Species%Conc
          !===================================================================

          ! Loop over KPP species
          DO N = 1, NSPEC

             ! GEOS-Chem species ID
             SpcID = State_Chm%Map_KppSpc(N)

             ! Skip if this is not a GEOS-Chem species
             IF ( SpcID <= 0 ) CYCLE

             ! Scan for negatives
             IF ( State_Diag%Archive_KppNegatives ) THEN
                IF ( C(N) < 0.0_dp ) THEN
                   State_Diag%KppNegatives(I,J,L) = &
                        State_Diag%KppNegatives(I,J,L) + 1.0_f4
                ENDIF
             ENDIF

             ! Set negative concentrations to zero
             C(N) = MAX( C(N), 0.0_dp )

             ! Copy concentrations back into State_Chm%Species
             State_Chm%Species(SpcID)%Conc(I,J,L) = REAL( C(N), kind=fp )

          ENDDO

#ifdef TOMAS
          !-----------------------------------------------------------------
          ! FOR TOMAS MICROPHYSICS:
          !
          ! Obtain P/L with a unit [kg S] for tracing
          ! gas-phase sulfur species production (SO2, SO4, MSA)
          !-----------------------------------------------------------------

          ! Calculate H2SO4 production rate [kg s-1] in each
          ! time step (win, 8/4/09)
          H2SO4_RATE(I,J,L) = C(ind_PH2SO4) / AVO * 98.e-3_fp * &
                              State_Met%AIRVOL(I,J,L)    * &
                              1.0e+6_fp / DT  ! kg s-1 box-1

          IF ( H2SO4_RATE(I,J,L) < 0.0d0) THEN
             write(*,*) "H2SO4_RATE negative in fullchem_mod.F90!!", &
                  I, J, L, "was:", H2SO4_RATE(I,J,L), "  setting to 0.0d0"
             H2SO4_RATE(I,J,L) = 0.0d0
          ENDIF

          PSO4AQ_RATE(I,J,L) = C(ind_PSO4AQ) / AVO * 98.e-3_fp * &
                               State_Met%AIRVOL(I,J,L)    * &
                               1.0e+6_fp ! kg per timestep box-1

          IF ( PSO4AQ_RATE(I,J,L) < 0.0d0) THEN
             write(*,*) "PSO4AQ_RATE negative in fullchem_mod.F90", &
                  I, J, L, "was:", PSO4AQ_RATE(I,J,L), "  setting to 0.0d0"
             PSO4AQ_RATE(I,J,L) = 0.0d0
          ENDIF
#endif  ! TOMAS

          !===================================================================
          ! HISTORY (aka netCDF diagnostics)
          !
          ! Prod and loss of families or species [molec/cm3/s]
          !===================================================================

          ! Chemical loss of species or families [molec/cm3/s]
          IF ( State_Diag%Archive_Loss ) THEN
             DO S = 1, State_Diag%Map_Loss%nSlots
                KppId = State_Diag%Map_Loss%slot2Id(S)
                State_Diag%Loss(I,J,L,S) = C(KppID) / DT
             ENDDO
          ENDIF

          ! Chemical production of species or families [molec/cm3/s]
          IF ( State_Diag%Archive_Prod ) THEN
             DO S = 1, State_Diag%Map_Prod%nSlots
                KppID = State_Diag%Map_Prod%slot2Id(S)
                State_Diag%Prod(I,J,L,S) = C(KppID) / DT
             ENDDO
          ENDIF

          ! Satellite diagnostic: Chemical loss [molec/cm3/s]
          IF ( State_Diag%Archive_SatDiagnLoss ) THEN
             DO S = 1, State_Diag%Map_SatDiagnLoss%nSlots
                KppId = State_Diag%Map_SatDiagnLoss%slot2Id(S)
                State_Diag%SatDiagnLoss(I,J,L,S) = C(KppID) / DT
             ENDDO
          ENDIF

          ! Satellite diagnostic: Chemical production [molec/cm3/s]
          IF ( State_Diag%Archive_SatDiagnProd ) THEN
             DO S = 1, State_Diag%Map_SatDiagnProd%nSlots
                KppID = State_Diag%Map_SatDiagnProd%slot2Id(S)
                State_Diag%SatDiagnProd(I,J,L,S) = C(KppID) / DT
             ENDDO
          ENDIF

          !-------------------------------------------------------------------
          ! Archive prod/loss fields for CO in the carbon simulation
          ! [molec/cm3/s]
          !-------------------------------------------------------------------
          IF ( State_Diag%Archive_ProdCOfromCH4     .or.    &
               State_Diag%Archive_ProdCOfromNMVOC ) THEN

             ! Total production of CO
             PCO_TOT   = C(id_PCO) / DT

             ! Loss of CO from CH4
             LCH4      = C(id_LCH4) / DT

             ! P(CO)_CH4 is LCH4. Cap so that it is never greater
             ! than total P(CO) to prevent negative P(CO)_NMVOC.
             PCO_CH4   = MIN( LCH4, PCO_TOT )

             ! P(CO) from NMVOC is the remaining P(CO)
             PCO_NMVOC = PCO_TOT - PCO_CH4

             ! Archive P(CO) from CH4 for CO in carbon simulations
             IF ( State_Diag%Archive_ProdCOfromCH4 ) THEN
                State_Diag%ProdCOfromCH4(I,J,L) = PCO_CH4
             ENDIF

             ! Archive P(CO) from NMVOC for CO in carbon simulations
             IF ( State_Diag%Archive_ProdCOfromNMVOC ) THEN
                State_Diag%ProdCOfromNMVOC(I,J,L) = PCO_NMVOC
             ENDIF

          ENDIF

          !===================================================================
          ! HISTORY (aka netCDF diagnostics)
          !
          ! Write out OH reactivity.
          !===================================================================
          IF ( State_Diag%Archive_OHreactivity           .or.  &
               State_Diag%Archive_SatDiagnOHreactivity ) THEN

             ! Archive OH reactivity diagnostic
             CALL Get_OHreactivity ( C, RCONST, OHreact )
             IF ( State_Diag%Archive_OHreactivity ) THEN
                State_Diag%OHreactivity(I,J,L) = OHreact
             ENDIF
             IF ( State_Diag%Archive_SatDiagnOHreactivity ) THEN
                State_Diag%SatDiagnOHreactivity(I,J,L) = OHreact
             ENDIF

          ENDIF

       ENDDO
       !$OMP END PARALLEL DO
    ENDIF
#endif  ! ( .not. MPI_LOAD_BALANCE ): batched chemistry solve + scatter

#ifdef MPI_LOAD_BALANCE
    !=====================================================================
    ! Integrate the box forwards (if using MPI load balancing)
    !=====================================================================
    ! Initialize shared counter
    IF (shm_rank == 0) THEN
       next_cell_index = 1
    END IF

    ! Flush processor caches for every window
    ! Start access epochs for all shared-memory windows
    CALL MPI_Win_lock_all(0, win_C_1D, RC)
    CALL MPI_Win_lock_all(0, win_RCONST_1D, RC)
    CALL MPI_Win_lock_all(0, win_ICNTRL_1D, RC)
    CALL MPI_Win_lock_all(0, win_RCNTRL_1D, RC)
    CALL MPI_Win_lock_all(0, win_ISTATUS_1D, RC)
    CALL MPI_Win_lock_all(0, win_RSTATE_1D, RC)
    CALL MPI_Win_lock_all(0, win_cell_status, RC)
    CALL MPI_Win_lock_all(0, win_next_cell_index, RC)

    ! Ensure memory visibility of written shared-memory data
    CALL MPI_Win_sync(win_C_1D,           RC)
    CALL MPI_Win_sync(win_RCONST_1D,      RC)
    CALL MPI_Win_sync(win_ICNTRL_1D,      RC)
    CALL MPI_Win_sync(win_RCNTRL_1D,      RC)
    CALL MPI_Win_sync(win_ISTATUS_1D,     RC)
    CALL MPI_Win_sync(win_RSTATE_1D,      RC)
    CALL MPI_Win_sync(win_cell_status,    RC)
    CALL MPI_Win_sync(win_next_cell_index,RC)

    ! End access epochs
    CALL MPI_Win_unlock_all(win_C_1D, RC)
    CALL MPI_Win_unlock_all(win_RCONST_1D, RC)
    CALL MPI_Win_unlock_all(win_ICNTRL_1D, RC)
    CALL MPI_Win_unlock_all(win_RCNTRL_1D, RC)
    CALL MPI_Win_unlock_all(win_ISTATUS_1D, RC)
    CALL MPI_Win_unlock_all(win_RSTATE_1D, RC)
    CALL MPI_Win_unlock_all(win_cell_status, RC)
    CALL MPI_Win_unlock_all(win_next_cell_index, RC)

    ! Wait until all processors write data to memory
    CALL MPI_Barrier(shm_comm, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Barrier failed', RC, ThisLoc)
       RETURN
    ENDIF

#ifdef GC_GPU_CHEM
    !=======================================================================
    ! HYBRID GPU CHEMISTRY FOR GCHP (GC_BATCH_CHEM=3 with MPI load balancing)
    !
    ! All cells of this node are already in the shared-memory arrays C_1D,
    ! RCONST_1D, ...  Ranks 0..HybNdevNode-1 each own one GPU: each claims a
    ! contiguous block (fraction HybWorkFrac of NCELL_total, split evenly
    ! over the GPU ranks), marks the block taken, and after a barrier solves
    ! it on its device with ONE launch.  The other ranks meanwhile drain the
    ! remaining cells through the stock atomic work queue below; the GPU
    ! ranks join that queue when their launch returns.
    !=======================================================================
    nGpu  = 0
    gpuLo = 1
    gpuHi = 0
    IF ( BatchMode == 3 .and. HybNdevNode > 0 ) THEN
       nBlk = INT( REAL( NCELL_total, dp ) * HybWorkFrac /                    &
                   REAL( HybNdevNode, dp ) )
       IF ( shm_rank < HybNdevNode .and. nBlk > 0 ) THEN
          gpuLo = 1 + shm_rank * nBlk
          gpuHi = MIN( gpuLo + nBlk - 1, NCELL_total )
          nGpu  = gpuHi - gpuLo + 1
          DO I_CELL = gpuLo, gpuHi
             IF ( cell_status(I_CELL) == 0 ) cell_status(I_CELL) = 1
          ENDDO
       ENDIF
       CALL MPI_Barrier(shm_comm, RC)    ! claims visible before the queue starts
       CALL SYSTEM_CLOCK( hybC0, gpuRate )
    ENDIF
    IF ( nGpu > 0 ) THEN
       ALLOCATE( BatchC0( NSPEC, nGpu ), BatchISTAT8( 8, nGpu ),             &
                 BatchRSTAT3( 3, nGpu ), BatchIERR( nGpu ), BatchPerm( nGpu ) )
       DO ic = 1, nGpu
          BatchPerm(ic) = ic
          BatchC0(:,ic) = C_1D(:,gpuLo+ic-1)
       ENDDO
       Cblk   => C_1D     (:,gpuLo:gpuHi)
       RCblk  => RCONST_1D(:,gpuLo:gpuHi)
       ICblk  => ICNTRL_1D(:,gpuLo:gpuHi)
       RCNblk => RCNTRL_1D(:,gpuLo:gpuHi)
       CALL SYSTEM_CLOCK( gpuC0, gpuRate )
       CALL gc_gpu_integrate_batch_dev( shm_rank, nGpu, 0.0_dp, DT,          &
                    Cblk, RCblk, ATOL, RTOL, ICblk, RCNblk, BatchPerm,        &
                    BatchISTAT8, BatchRSTAT3, BatchIERR, gpuTa, gpuTk )
       CALL SYSTEM_CLOCK( gpuC1 )
       gpuTw = REAL( gpuC1 - gpuC0, dp ) / REAL( gpuRate, dp )
       nFail = 0
       DO ic = 1, nGpu
          I_CELL = gpuLo + ic - 1
          ISTATUS_1D(:,I_CELL)   = 0
          RSTATE_1D(:,I_CELL)    = 0.0_fp
          ISTATUS_1D(1:8,I_CELL) = BatchISTAT8(:,ic)
          RSTATE_1D(1:3,I_CELL)  = BatchRSTAT3(:,ic)
          IF ( BatchIERR(ic) < 0 ) THEN
             ! retry on the CPU with the stock protocol (reset C, zero Hstart)
             nFail = nFail + 1
             IF ( .not. doSuppress ) THEN
                WRITE( 6, * ) '### INTEGRATE RETURNED ERROR AT (GPU): ', I_CELL
                errorCount = errorCount + 1
                IF ( errorCount > INTEGRATE_FAIL_TOGGLE ) doSuppress = .TRUE.
             ENDIF
             ICNTRL         = ICNTRL_1D(:,I_CELL)
             RCNTRL         = RCNTRL_1D(:,I_CELL)
             RCNTRL(3)      = 0.0_dp
             C_1D(:,I_CELL) = BatchC0(:,ic)
             CALL Integrate_Model( 0.0_dp, DT, ICNTRL, RCNTRL, ATOLr, RTOLr, &
                                   C_1D(1:NVAR,I_CELL),                      &
                                   C_1D(NVAR+1:NSPEC,I_CELL),                &
                                   RCONST_1D(:,I_CELL), ISTATUS, RSTATE, IERR )
             ISTATUS_1D(:,I_CELL) = ISTATUS_1D(:,I_CELL) + ISTATUS
             RSTATE_1D(:,I_CELL)  = RSTATE
             IF ( IERR < 0 ) THEN
                WRITE( 6, '(a)' ) '## INTEGRATE FAILED TWICE (GPU block) !!! '
                Failed2x = .TRUE.
             ENDIF
          ENDIF
       ENDDO
       ! Same per-cell post-solve step the stock load-balance loop applies
       ! before storing C_1D: revert sea-salt alkalinity from equivalents
       ! (only when KPP handles aqueous sulfur chemistry).  Done through the
       ! stock routine on the THREADPRIVATE C so the arithmetic is identical.
       IF ( .not. State_Chm%Do_SulfateMod_SeaSalt ) THEN
          DO ic = 1, nGpu
             I_CELL = gpuLo + ic - 1
             C(:) = C_1D(:,I_CELL)
             CALL fullchem_ConvertEquivToAlk()
             C_1D(:,I_CELL) = C(:)
          ENDDO
       ENDIF
       GpuNcalls  = GpuNcalls  + 1
       GpuNcells  = GpuNcells  + nGpu
       GpuTapi    = GpuTapi    + gpuTa
       GpuTkernel = GpuTkernel + gpuTk
       GpuTwall   = GpuTwall   + gpuTw
       ! Per-timestep diagnostic line (verbose runs only)
       IF ( Input_Opt%Verbose ) THEN
          WRITE( 6, '(a,i3,a,i4,a,i7,a,i7,a,f8.3,a,f8.3,a,i4,a,f9.2)' )     &
               'GC_HYB_GCHP: rank', shm_rank, ' call', GpuNcalls,           &
               ' nGpu=', nGpu, ' of', NCELL_total, ' t_gpu=', gpuTw,        &
               ' kernel=', gpuTk, ' nFail=', nFail, ' cum_gpu=', GpuTwall
       ENDIF
       DEALLOCATE( BatchC0, BatchISTAT8, BatchRSTAT3, BatchIERR, BatchPerm )
    ENDIF
#endif

    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I,        J,        L,       N                           )&
    !$OMP PRIVATE( ICNTRL,   C_before_integrate                             )&
    !$OMP PRIVATE( SO4_FRAC, IERR,     RCNTRL,  ISTATUS,   RSTATE           )&
    !$OMP PRIVATE( SpcID,    KppID,    F,       P,         Vloc             )&
    !$OMP PRIVATE( Aout,     Thread,   RC,      S,         LCH4             )&
    !$OMP PRIVATE( OHreact,  PCO_TOT,  PCO_CH4, PCO_NMVOC, SR               )&
    !$OMP PRIVATE( SIZE_RES, LWC                                            )&
#ifdef MODEL_GEOS
    !$OMP PRIVATE( NOxTau,     NOxConc, NOx_weight, NOx_tau_weighted        )&
#endif
    !$OMP COLLAPSE( 3                                                       )&
    !$OMP SCHEDULE( DYNAMIC, 24                                             )&
    !$OMP REDUCTION( +:errorCount                                           )

    origin_val = 1                      ! add 1 each time
    disp       = 0_MPI_ADDRESS_KIND     ! first integer in the window
    CALL MPI_Win_lock_all(MPI_MODE_NOCHECK, win_next_cell_index, ierr)
    DO
       CALL MPI_Fetch_and_op(origin_val, fetched_value, MPI_INTEGER, 0, &
            disp, MPI_SUM, win_next_cell_index, ierr)

       ! CALL MPI_Win_sync(win_next_cell_index, ierr)
       CALL MPI_Win_flush_local(0, win_next_cell_index, ierr)

       ! WRITE (*,*) 'Rank', shm_rank, 'got ticket', fetched_value
       IF (fetched_value > NCELL_total) EXIT

       I_CELL = fetched_value
       IF (cell_status(I_CELL) > 0) CYCLE
       cell_status(I_CELL) = cell_status(I_CELL) + 1

       ! Skip to the end of the loop if we have failed integration twice
       IF ( Failed2x ) CYCLE

       ! Rosenbrock output
       ISTATUS = 0.0_dp
       RSTATE  = 0.0_dp
       IERR    = 0

       ! Load in data from saved arrays
       RCONST(:)   = RCONST_1D(:,I_CELL)
       C(:)        = C_1D(:,I_CELL)
       ICNTRL(:)   = ICNTRL_1D(:,I_CELL)
       RCNTRL(:)   = RCNTRL_1D(:,I_CELL)

       C_before_integrate(:) = C(:)

       ! Call the KPP integrator
       ! NOTE: Some integrators (like LSODE) will overwrite the TIN value
       ! upon exit.  To prevent this, pass 0.0, DT as the 1st 2 arguments.
       CALL Integrate( 0.0_dp, DT, ICNTRL, RCNTRL, ISTATUS, RSTATE, IERR )

       ! Add to diagnostic arrays
       RSTATE_1D(:,I_CELL)  = RSTATE(:)
       ISTATUS_1D(:,I_CELL) = ISTATUS(:)

       ! Print grid box indices to screen if integrate failed
       IF ( IERR < 0 ) THEN

          ! Turn off error output after a certain limit is reached
          IF ( .not. doSuppress ) THEN
             WRITE( 6, * ) '### INTEGRATE RETURNED ERROR AT: ', I_CELL
             errorCount = errorCount + 1
             IF ( errorCount > INTEGRATE_FAIL_TOGGLE ) THEN
                WRITE( 6, '(a)' ) &
                     '### Further error output has been switched off'
                doSuppress = .TRUE.
             ENDIF
          ENDIF

#if defined( MODEL_GEOS ) || defined( MODEL_WRF ) || defined( MODEL_CESM )
          ! TODO (ewl, 2/25/26)
          ! The following code is not compatible with the MPI load balancing
          ! implementation as is, and will need to be adapted in the future.
          !! Keep track of number of error boxes
          !IF ( State_Diag%Archive_KppError ) THEN
          !   State_Diag%KppError(I,J,L) = State_Diag%KppError(I,J,L) + 1.0
          !ENDIF
#endif
       ENDIF

#if defined( MODEL_GEOS )
       ! TODO (ewl, 2/25/26)
       ! The following code is not compatible with the MPI load balancing
       ! implementation as is, and will need to be adapted in the future.
       !! Mark integration as erroneous if negative concentrations so that
       !! it will be repeated below (cakelle2, 2023/10/26)
       !IF ( IERR >= 0 .AND. Input_Opt%KppCheckNegatives >= 0 ) THEN
       !   IF ( ( Input_Opt%KppCheckNegatives==0 .AND. &
       !        State_Met%InStratMeso(I,J,L) ) .OR. &
       !        ( L > (  State_Grid%NZ - Input_Opt%KppCheckNegatives) ) ) THEN
       !      IF ( ANY(C < 0.0_dp) ) THEN
       !         IERR = -999
       !         ! Include negative concentration boxes within error box
       !         ! diagnostic
       !         IF ( State_Diag%Archive_KppError ) THEN
       !            State_Diag%KppError(I,J,L) = &
       !                 State_Diag%KppError(I,J,L) + 1.0
       !         ENDIF
       !      ENDIF
       !   ENDIF
       !ENDIF
#endif

       !==================================================================
       ! Try another time if it failed
       !==================================================================
       IF ( IERR < 0 ) THEN

          ! Zero the first time step (Hstart, used by Rosenbrock).  Also reset
          ! C with concentrations prior to the 1st call to "Integrate".
          RCNTRL(3) = 0.0_dp
          C         = C_before_integrate

#if defined( MODEL_GEOS )
          ! In GEOS also inflate the error tolerances (cakelle2, 2023/10/26)
          ATOL = 1.0e-2_dp * Input_Opt%KppTolScale
          RTOL = 1.0e-2_dp * Input_Opt%KppTolScale
#endif

          ! Disable auto-reduce solver for the second iteration for safety
          IF ( Input_Opt%Use_AutoReduce ) THEN
             RCNTRL(12) = -1.0_dp ! without using ICNTRL
          ENDIF

          ! Update rates again
          ! Not possible to call Update_RCONST when using MPI load
          ! balancing - relevant arrays no longer exist
          !CALL Update_RCONST( )
          RCONST(:) = RCONST_1D(:,I_CELL)

          ! Call the integrator
          ! NOTE: Some integrators (like LSODE) will overwrite the TIN value
          ! upon exit.  To prevent this, pass 0.0, DT as the 1st 2 arguments.
          CALL Integrate( 0.0_dp, DT, ICNTRL, RCNTRL, ISTATUS, RSTATE, IERR )

          ! Again, store ISTATUS and RSTATE
          ! ISTATUS is all counts
          ISTATUS_1D(:,I_CELL) = ISTATUS_1D(:,I_CELL) + ISTATUS(:)
          RSTATE_1D(:,I_CELL) = RSTATE(:)

          !==================================================================
          ! Exit upon the second failure
          !==================================================================
          IF ( IERR < 0 ) THEN

             ! Print error message
             WRITE(6,     '(a   )' ) '## INTEGRATE FAILED TWICE !!! '
             WRITE(ERRMSG,'(a,i3)' ) 'Integrator error code :', IERR

#if defined( MODEL_GEOS ) || defined( MODEL_WRF ) || defined( MODEL_CESM )
             IF ( Input_Opt%KppStop ) THEN
                CALL ERROR_STOP(ERRMSG, 'INTEGRATE_KPP')
             ELSE
                ! Revert to concentrations prior to 1st call to "Integrate"
                C = C_before_integrate
             ENDIF

             ! TODO (ewl, 2/25/26)
             ! The following code is not compatible with the MPI load balancing
             ! implementation as is, and will need to be adapted in the future.
             !! Keep track of error boxes
             !IF ( State_Diag%Archive_KppError ) THEN
             !   State_Diag%KppError(I,J,L) = State_Diag%KppError(I,J,L) + 1.0
             !ENDIF
#else
             !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
             ! Make sure only one thread at a time executes this block
             !$OMP CRITICAL
             !
             ! Set a flag to break out of loop gracefully
             ! NOTE: You can set a GDB breakpoint here to examine the error
             Failed2x = .TRUE.

             ! Print concentrations at failure grid box
             PRINT*, REPEAT( '#', 79 )
             PRINT*, '### KPP DEBUG OUTPUT!'
             PRINT*, '### Species concentrations at problem box ', I_CELL
             PRINT*, REPEAT( '#', 79 )
             DO N = 1, NSPEC
                PRINT*, C(N), TRIM( ADJUSTL( SPC_NAMES(N) ) )
             ENDDO

             ! Print rate constants at failure grid box
             PRINT*, REPEAT( '#', 79 )
             PRINT*, '### KPP DEBUG OUTPUT!'
             PRINT*, '### Reaction rates at problem box ', I_CELL
             PRINT*, REPEAT( '#', 79 )
             DO N = 1, NREACT
                PRINT*, RCONST(N), TRIM( ADJUSTL( EQN_NAMES(N) ) )
             ENDDO
             !
             !$OMP END CRITICAL
             !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

             ! Start skipping to end of loop upon 2 failures in a row
             CYCLE

#endif
          ENDIF
       ENDIF

       !=====================================================================
       ! Continue upon successful return...
       !=====================================================================

       ! Revert Alkalinity (only when using sulfur chemistry in KPP)
       IF ( .not. State_Chm%Do_SulfateMod_SeaSalt ) THEN
          CALL fullchem_ConvertEquivToAlk()
       ENDIF

       ! Copy C back into C_1D
       C_1D(:,I_CELL) = C(:)
       RCONST_1D(:,I_CELL) = RCONST(:)
    ENDDO

    !end access epoch
    CALL MPI_Win_unlock_all(win_next_cell_index, ierr)

    CALL MPI_Barrier(shm_comm, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Barrier failed', RC, ThisLoc)
       RETURN
    ENDIF

#ifdef GC_GPU_CHEM
    IF ( BatchMode == 3 ) THEN
       CALL SYSTEM_CLOCK( hybC1 )
       tRegion   = REAL( hybC1 - hybC0, dp ) / REAL( gpuRate, dp )
       HybTsolve = HybTsolve + tRegion
       ! Per-timestep diagnostic line (verbose runs only)
       IF ( shm_rank == 0 .and. Input_Opt%Verbose ) THEN
          WRITE( 6, '(a,i7,a,f8.3,a,f9.2)' ) 'GC_HYB_GCHP: node solve ncell=', &
               NCELL_total, ' t_loop=', tRegion, ' cum_loop=', HybTsolve
       ENDIF
    ENDIF
#endif

    ! Loop over the grid to set all persistent 3D arrays from the 1D data
    ! When not using MPI load balancing this is done in the integration
    ! loop instead because that loop is over the 3D spatial grid. For
    ! load balancing the integration and setting of 3D arrays must be done
    ! separately because integration is done with a flattened grid (1D).
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX

       ! Figure out which cell the data should be allocated to
       N = IJL_to_Idx(I,J,L)

       ! Optional debug:
       !  WRITE (6,'(A,I4,A,3(I6,1X),A,I8)') 'shm_rank=', shm_rank, &
       !            '  I,J,L=', I, J, L, '  NCELL_local=', N

       IF (N.le.0) CYCLE

       ! Copy data back in
       C       = C_1D(:,N)
       RCONST  = RCONST_1D(:,N)
       RSTATE  = RSTATE_1D(:,N)
       ISTATUS = ISTATUS_1D(:,N)

       ! Save Hnew (the last predicted but not taken step) from the 3rd slot
       ! of RSTATE into State_Chm so that it can be written to the restart
       ! file.  For simulations that are broken into multiple stages,
       ! Hstart will be initialized to the value of Hnew from the restart
       ! file at startup (see above).
       State_Chm%KPPHvalue(I,J,L) = RSTATE(Nhnew)

       ! Save cpu time spent for bulk of KPP-related routines for 
       ! History archival (hplin, 11/8/21)
       IF ( State_Diag%Archive_KppTime ) THEN
          call cpu_time(TimeEnd)
          State_Diag%KppTime(I,J,L) = TimeEnd - TimeStart
       ENDIF

       !=====================================================================
       ! HISTORY: Archive KPP solver diagnostics
       ! For the case of MPI load balancing, ISTATUS was computed as sum
       ! so setting these arrays only has to happen once.
       !
       ! !TODO: Abstract this into a separate routine
       !=====================================================================
       IF ( State_Diag%Archive_KppDiags ) THEN

          ! Check for negative concentrations after first integration
          IF ( State_Diag%Archive_KppNegatives0 ) THEN
             State_Diag%KppNegatives0(I,J,L) =  &
                  REAL( COUNT( C < 0.0_dp ), KIND=4 )
          ENDIF

          ! # of integrator calls
          IF ( State_Diag%Archive_KppIntCounts ) THEN
             State_Diag%KppIntCounts(I,J,L) = ISTATUS(1)
          ENDIF

          ! # of times Jacobian was constructed
          IF ( State_Diag%Archive_KppJacCounts ) THEN
             State_Diag%KppJacCounts(I,J,L) = ISTATUS(2)
          ENDIF

          ! # of internal timesteps
          IF ( State_Diag%Archive_KppTotSteps ) THEN
             State_Diag%KppTotSteps(I,J,L) = ISTATUS(3)
          ENDIF

          ! # of accepted internal timesteps
          IF ( State_Diag%Archive_KppAccSteps ) THEN
             State_Diag%KppAccSteps(I,J,L) = ISTATUS(4)
          ENDIF

          ! # of rejected internal timesteps
          IF ( State_Diag%Archive_KppRejSteps ) THEN
             State_Diag%KppRejSteps(I,J,L) = ISTATUS(5)
          ENDIF

          ! # of LU-decompositions
          IF ( State_Diag%Archive_KppLuDecomps ) THEN
             State_Diag%KppLuDecomps(I,J,L) = ISTATUS(6)
          ENDIF

          ! # of forward and backwards substitutions
          IF ( State_Diag%Archive_KppSubsts ) THEN
             State_Diag%KppSubsts(I,J,L) = ISTATUS(7)
          ENDIF

          ! # of singular-matrix decompositions
          IF ( State_Diag%Archive_KppSmDecomps ) THEN
             State_Diag%KppSmDecomps(I,J,L) = ISTATUS(8)
          ENDIF

          ! ! rank of column
          !  IF ( State_Diag%Archive_KppRank ) THEN
          !     State_Diag%KppRank(I,J,L) = Input_Opt%thisCPU
          !  ENDIF

          !  ! index of column on rank
          !  IF ( State_Diag%Archive_KppIndexOnRank ) THEN
          !     State_Diag%KppIndexOnRank(I,J,L) = N - offset
          !  ENDIF
          
#ifdef KPP_INTEGRATOR_AUTOREDUCE
          ! Update autoreduce solver statistics
          ! (only if the autoreduction is turned on)
          IF ( Input_Opt%Use_AutoReduce ) THEN
             CALL fullchem_AR_UpdateKppDiags( I, J, L, RSTATE, State_Diag )
          ENDIF
#endif
       ENDIF

       ! TODO (ewl, 2/25/26)
       ! The following code is not compatible with the MPI load balancing
       ! implementation as is, and will need to be adapted in the future.
       ! This call needs several things not defined for the case of
       ! load balancing: C_before_integrat, local_RCONST,
       ! KPPH_before_integrate, ICNTRL, RCNTRL. For now, MPI load balance is
       ! turned off when building with KPP standalone turned on.
       !! Write chemical state to file for the kpp standalone interface
       !! No external logic needed, this subroutine exits early if the
       !! chemical state should not be printed (psturm, 03/23/24)
       !CALL KppSa_Write_Samples(                                             &
       !     I            = I,                                                &
       !     J            = J,                                                &
       !     L            = L,                                                &
       !     initC        = C_before_integrate,                               &
       !     localRCONST  = local_RCONST,                                     &
       !     initHvalue   = KPPH_before_integrate,                            &
       !     exitHvalue   = RSTATE(Nhexit),                                   &
       !     ICNTRL       = ICNTRL,                                           &
       !     RCNTRL       = RCNTRL,                                           &
       !     State_Grid   = State_Grid,                                       &
       !     State_Chm    = State_Chm,                                        &
       !     State_Met    = State_Met,                                        &
       !     Input_Opt    = Input_Opt,                                        &
       !     KPP_TotSteps = ISTATUS(3),                                       &
       !     RC           = RC                                               )

       !=====================================================================
       ! Check we have no negative values and copy the concentrations
       ! calculated from the C array back into State_Chm%Species%Conc
       !=====================================================================

       ! Loop over KPP species
       DO N = 1, NSPEC

          ! GEOS-Chem species ID
          SpcID = State_Chm%Map_KppSpc(N)

          ! Skip if this is not a GEOS-Chem species
          IF ( SpcID <= 0 ) CYCLE

          ! Scan for negatives
          IF ( State_Diag%Archive_KppNegatives ) THEN
             IF ( C(N) < 0.0_dp ) THEN 
                State_Diag%KppNegatives(I,J,L) = &
                     State_Diag%KppNegatives(I,J,L) + 1.0_f4
             ENDIF
          ENDIF

          ! Set negative concentrations to zero
          C(N) = MAX( C(N), 0.0_dp )

          ! Copy concentrations back into State_Chm%Species
          State_Chm%Species(SpcID)%Conc(I,J,L) = REAL( C(N), kind=fp )

       ENDDO

#ifdef TOMAS
       !-----------------------------------------------------------------
       ! FOR TOMAS MICROPHYSICS:
       !
       ! Obtain P/L with a unit [kg S] for tracing
       ! gas-phase sulfur species production (SO2, SO4, MSA)
       ! (win, 8/4/09)
       !-----------------------------------------------------------------

       ! Calculate H2SO4 production rate [kg s-1] in each
       ! time step (win, 8/4/09)
       H2SO4_RATE(I,J,L) = C(ind_PH2SO4) / AVO * 98.e-3_fp * &
            State_Met%AIRVOL(I,J,L)    * &
            1.0e+6_fp / DT  ! kg s-1 box-1

       IF ( H2SO4_RATE(I,J,L) < 0.0d0) THEN
          write(*,*) "H2SO4_RATE negative in fullchem_mod.F90!!", &
               I, J, L, "was:", H2SO4_RATE(I,J,L), "  setting to 0.0d0"
          H2SO4_RATE(I,J,L) = 0.0d0
       ENDIF

       PSO4AQ_RATE(I,J,L) = C(ind_PSO4AQ) / AVO * 98.e-3_fp * &
            State_Met%AIRVOL(I,J,L)    * &
            1.0e+6_fp ! kg per timestep box-1

       IF ( PSO4AQ_RATE(I,J,L) < 0.0d0) THEN
          write(*,*) "PSO4AQ_RATE negative in fullchem_mod.F90", &
               I, J, L, "was:", PSO4AQ_RATE(I,J,L), "  setting to 0.0d0"
          PSO4AQ_RATE(I,J,L) = 0.0d0
       ENDIF
#endif  ! TOMAS

#ifdef MODEL_CESM
       !---------------------------------------------------------------------
       ! Calculate H2SO4 production rate for coupling to CESM 
       ! (interface to MAM4 nucleation)
       !---------------------------------------------------------------------

       ! mol/mol = molec cm-3 * g * mol(Air)-1 * kg g-1 * m-3 cm3 /    &
       ! (molec mol-1 * kg m-3) = mol/molAir
       State_Chm%H2SO4_PRDR(I,J,L) = C(id_PSO4) * AIRMW * 1e-3_fp * &
            1.0e+6_fp /(AVO * State_Met%AIRDEN(I,J,L))

       IF ( State_Chm%H2SO4_PRDR(I,J,L) < 0.0d0) THEN
          write(*,*) "H2SO4_PRDR negative in fullchem_mod.F90!!", &
               I, J, L, "was:", State_Chm%H2SO4_PRDR(I,J,L), &
               "  setting to 0.0d0"
          State_Chm%H2SO4_PRDR(I,J,L) = 0.0d0
       ENDIF
#endif  ! MODEL_CESM

#ifdef MODEL_GEOS
       !--------------------------------------------------------------------
       ! Archive NOx lifetime [h]
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !--------------------------------------------------------------------
       IF ( State_Diag%Archive_NoxTau .OR. &
            State_Diag%Archive_TropNOxTau ) THEN
          CALL Fun( V       = C(1:NVAR),         &
               F       = C(NVAR+1:NSPEC),   &
               RCT     = RCONST,            &
               Vdot    = Vloc,              &
               Aout    = Aout              )
          NOxTau = Vloc(ind_NO) + Vloc(ind_NO2) + Vloc(ind_NO3)           &
               + 2.*Vloc(ind_N2O5) + Vloc(ind_ClNO2) + Vloc(ind_HNO2)   &
               + Vloc(ind_HNO4)
          NOxConc = C(ind_NO) + C(ind_NO2) + C(ind_NO3) + 2.*C(ind_N2O5)  &
               + C(ind_ClNO2) + C(ind_HNO2) + C(ind_HNO4)
          ! NOx chemical lifetime per grid cell
          IF ( State_Diag%Archive_NoxTau ) THEN
             NoxTau = ( NOxConc / (-1.0_f4*NOxTau) ) / 3600.0_f4
             IF ( NoxTau > 0.0_f4 ) THEN
                State_Diag%NOxTau(I,J,L) = &
                     min(1.0e10_f4,max(1.0e-10_f4,NOxTau))
             ELSE
                State_Diag%NOxTau(I,J,L) = &
                     max(-1.0e10_f4,min(-1.0e-10_f4,NOxTau))
             ENDIF
          ENDIF
          ! NOx chemical lifetime per trop. column
          IF ( State_Diag%Archive_TropNOxTau ) THEN
             NOx_weight = ( NOxConc )*State_Met%AIRDEN(I,J,L) *    &
                  State_Met%DELP_DRY(I,J,L)
             NOx_tau_weighted =  &
                  ( NOxConc / ( -1.0_f4*NOxTau*3600.0_f4 ) )*NOx_weight
             IF ( ABS(NOx_tau_weighted) < 1.0e8 ) THEN
                NOx_tau_weighted = ( NINT(NOx_tau_weighted)*1.0e6 )*1.0e-6_f4
             ELSE
                IF ( NOx_tau_weighted > 0.0 ) THEN
                   NOx_tau_weighted = 1.0e8
                ELSE
                   NOx_tau_weighted = -1.0e8
                ENDIF
             ENDIF
             IF ( State_Met%InTroposphere(I,J,L) ) THEN
                TROPv_NOx_mass(I,J) = TROPv_NOx_mass(I,J) + NOx_weight
                TROPv_NOx_tau(I,J)  = TROPv_NOx_tau(I,J) + NOx_tau_weighted
             ENDIF
          ENDIF
       ENDIF
#endif  ! MODEL_GEOS

       !====================================================================
       ! HISTORY (aka netCDF diagnostics)
       !
       ! Prod and loss of families or species [molec/cm3/s]
       !
       ! NOTE: KppId is the KPP ID # for each of the prod and loss
       ! diagnostic species.  This is the value used to index the
       ! KPP "C" array (in module gckpp_Global.F90).
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !====================================================================

       ! Chemical loss of species or families [molec/cm3/s]
       IF ( State_Diag%Archive_Loss ) THEN
          DO S = 1, State_Diag%Map_Loss%nSlots
             KppId = State_Diag%Map_Loss%slot2Id(S)
             State_Diag%Loss(I,J,L,S) = C(KppID) / DT
          ENDDO
       ENDIF

       ! Chemical production of species or families [molec/cm3/s]
       IF ( State_Diag%Archive_Prod ) THEN
          DO S = 1, State_Diag%Map_Prod%nSlots
             KppID = State_Diag%Map_Prod%slot2Id(S)
             State_Diag%Prod(I,J,L,S) = C(KppID) / DT
          ENDDO
       ENDIF

       ! Satellite diagnostic: Chemical loss [molec/cm3/s]
       IF ( State_Diag%Archive_SatDiagnLoss ) THEN
          DO S = 1, State_Diag%Map_SatDiagnLoss%nSlots
             KppId = State_Diag%Map_SatDiagnLoss%slot2Id(S)
             State_Diag%SatDiagnLoss(I,J,L,S) = C(KppID) / DT
          ENDDO
       ENDIF

       ! Satellite diagnostic: Chemical production [molec/cm3/s]
       IF ( State_Diag%Archive_SatDiagnProd ) THEN
          DO S = 1, State_Diag%Map_SatDiagnProd%nSlots
             KppID = State_Diag%Map_SatDiagnProd%slot2Id(S)
             State_Diag%SatDiagnProd(I,J,L,S) = C(KppID) / DT
          ENDDO
       ENDIF

       !--------------------------------------------------------------------
       ! Archive prod/loss fields for the TagCO simulation [molec/cm3/s]
       ! (In practice, we only need to do this from benchmark simulations)
       !
       ! TODO: Abstract this to a subroutine, to simplify DO_FULLCHEM
       !--------------------------------------------------------------------
       IF ( State_Diag%Archive_ProdCOfromCH4     .or.   &
            State_Diag%Archive_ProdCOfromNMVOC ) THEN

          ! Total production of CO
          PCO_TOT   = C(id_PCO) / DT

          ! Loss of CO from CH4
          LCH4      = C(id_LCH4) / DT

          ! P(CO)_CH4 is LCH4. Cap so that it is never greater
          ! than total P(CO) to prevent negative P(CO)_NMVOC.
          PCO_CH4   = MIN( LCH4, PCO_TOT )

          ! P(CO) from NMVOC is the remaining P(CO)
          PCO_NMVOC = PCO_TOT - PCO_CH4

          ! Archive P(CO) from CH4 for tagCO simulations
          IF ( State_Diag%Archive_ProdCOfromCH4 ) THEN
             State_Diag%ProdCOfromCH4(I,J,L) = PCO_CH4
          ENDIF

          ! Archive P(CO) from NMVOC for tagCO simulations
          IF ( State_Diag%Archive_ProdCOfromNMVOC ) THEN
             State_Diag%ProdCOfromNMVOC(I,J,L) = PCO_NMVOC
          ENDIF

       ENDIF

       !====================================================================
       ! HISTORY (aka netCDF diagnostics)
       !
       ! Write out OH reactivity.  The OH reactivity is defined here as the
       ! inverse of its life-time. In a crude ad-hoc approach, manually add
       ! all OH reactants (ckeller, 9/20/2017)
       !====================================================================
       IF ( State_Diag%Archive_OHreactivity           .or.     &
            State_Diag%Archive_SatDiagnOHreactivity ) THEN

          ! Archive OH reactivity diagnostic
          CALL Get_OHreactivity ( C, RCONST, OHreact )
          IF ( State_Diag%Archive_OHreactivity ) THEN
             State_Diag%OHreactivity(I,J,L) = OHreact
          ENDIF
          IF ( State_Diag%Archive_SatDiagnOHreactivity ) THEN
             State_Diag%SatDiagnOHreactivity(I,J,L) = OHreact
          ENDIF

       ENDIF
    ENDDO
    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

#endif  ! MPI_LOAD_BALANCE

    !=======================================================================
    ! Return gracefully if integration failed 2x anywhere
    ! (as we cannot break out of a parallel DO loop!)
    !=======================================================================
    IF ( Failed2x ) THEN
       ErrMsg = 'KPP failed to converge after 2 iterations!'
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

#if defined( MODEL_GEOS )
    IF ( State_Diag%Archive_TropNOxTau ) THEN
       WHERE (TROPv_NOx_mass > 0.0_f4 )
          State_Diag%TropNOxTau = TROPv_NOx_tau / TROPv_NOx_mass
       END WHERE
    ENDIF
#endif  ! MODEL_GEOS

#ifdef TOMAS
    !-----------------------------------------------------------------
    ! For TOMAS microphysics:
    ! SO4 from aqueous chemistry of SO2 (in-cloud oxidation).
    ! SO4 produced via aqueous chemistry is distributed onto 30-bin
    ! aerosol by TOMAS subroutine AQOXID.
    !-----------------------------------------------------------------
    CALL TOMAS_SO4_AQ( Input_Opt, State_Chm,  State_Grid, &
                          State_Met, State_Diag, RC )
    IF ( Input_Opt%Verbose ) THEN
       CALL DEBUG_MSG( '### CHEMSULFATE: a TOMAS_SO4_AQ' )
    ENDIF
#endif  ! TOMAS

    !=======================================================================
    ! Archive OH, HO2, O1D, O3P concentrations after solver
    !=======================================================================
    IF ( Do_Diag_OH_HO2_O1D_O3P ) THEN

       ! Save OH, HO2, O1D, O3P for the ND43 diagnostic
       ! NOTE: These might not be needed for netCDF, as they will already
       ! have been archived in State_Chm%Species%Conc output.
       CALL Diag_OH_HO2_O1D_O3P( Input_Opt,  State_Chm, State_Diag, &
                                 State_Grid, State_Met, RC )

       ! Trap potential errors
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Error encountered in "Diag_OH_HO2_O1D_O3P"!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF

       IF ( Input_Opt%Verbose ) THEN
          CALL DEBUG_MSG( '### Do_FullChem: after OHSAVE' )
       ENDIF
    ENDIF

    !=======================================================================
    ! Archive quantities for computing OH metrics
    !=======================================================================
    CALL Diag_Metrics( Input_Opt,  State_Chm, State_Diag,                    &
                       State_Grid, State_Met, RC                            )

    ! Trap potential errors
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Error encountered in "Diag_Mean_OH_and_CH4'
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    IF ( Input_Opt%Verbose ) THEN
       CALL DEBUG_MSG( '### Do_FullChem: after Diag_Metrics' )
    ENDIF

    !=======================================================================
    ! Archive concentrations after chemistry
    !=======================================================================
    IF ( State_Diag%Archive_ConcAfterChem ) THEN
       ! Point to mapping obj specific to ConcAfterChem diagnostic collection
       mapData => State_Diag%Map_ConcAfterChem

       !$OMP PARALLEL DO       &
       !$OMP DEFAULT( SHARED ) &
       !$OMP PRIVATE( N, S   )
       DO S = 1, mapData%nSlots
          N = mapData%slot2id(S)
          State_Diag%ConcAfterChem(:,:,:,S) = State_Chm%Species(N)%Conc(:,:,:)
       ENDDO
       !$OMP END PARALLEL DO

       ! Free pointer
       mapData => NULL()
    ENDIF

    !=======================================================================
    ! Convert species back to original units (ewl, 8/16/16)
    !=======================================================================

    ! Halt gas-phase chem timer (so that unit conv can be timed separately)
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_End( "=> Gas-phase chem", RC )
    ENDIF

    ! Convert units of all species back to kg
    CALL Convert_Spc_Units(                                                  &
         Input_Opt  = Input_Opt,                                             &
         State_Chm  = State_Chm,                                             &
         State_Grid = State_Grid,                                            &
         State_Met  = State_Met,                                             &
         new_units  = previous_units,                                        &
         RC         = RC                                                    )

    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Unit conversion error!'
       CALL GC_Error( ErrMsg, RC, 'fullchem_mod.F90' )
       RETURN
    ENDIF

    ! Start gas-phase chem timer again
    IF ( Input_Opt%useTimers ) THEN
       CALL Timer_Start( "=> Gas-phase chem", RC )
    ENDIF

    !=======================================================================
    ! Apply high-altitude active nitrogen partitioning and H2SO4
    ! photolysis approximations outside the chemistry grid
    !=======================================================================
    CALL UCX_NOX( Input_Opt, State_Chm, State_Grid, State_Met )
    IF ( Input_Opt%Verbose ) THEN
       CALL DEBUG_MSG( '### CHEMDR: after UCX_NOX' )
    ENDIF

    CALL UCX_H2SO4PHOT( Input_Opt, State_Chm, State_Grid, State_Met )
    IF ( Input_Opt%Verbose ) THEN
       CALL DEBUG_MSG( '### CHEMDR: after UCX_H2SO4PHOT' )
    ENDIF

    ! Set State_Chm arrays for surface J-values used in HEMCO and
    ! saved to restart file
    IF ( State_Chm%Phot%RXN_O3_1 >= 0 ) THEN
       State_Chm%JOH(:,:) = State_Chm%Phot%ZPJ(1,State_Chm%Phot%RXN_O3_1,:,:)
    ENDIF
    IF ( State_Chm%Phot%RXN_NO2 >= 0 ) THEN
       State_Chm%JNO2(:,:) = State_Chm%Phot%ZPJ(1,State_Chm%Phot%RXN_NO2,:,:)
    ENDIF

    ! Set FIRSTCHEM = .FALSE. -- we have gone thru one chem step
    FIRSTCHEM = .FALSE.

  END SUBROUTINE Do_FullChem

!EOC
#ifdef TOMAS
!---------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model               !
!---------------------------------------------------------------------------
!BOP
!
! !IROUTINE: tomas_so4_aq
!
! !DESCRIPTION: Subroutine CHEM\_SO4\_AQ takes the SO4 produced via aqueous
!  chemistry of SO2 and distribute onto the size-resolved aerosol number and
!  sulfate mass as a part of the TOMAS aerosol microphysics module
!  (win, 1/25/10)
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE TOMAS_SO4_AQ( Input_Opt, State_Chm,  State_Grid, &
                           State_Met, State_Diag, RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE ERROR_MOD
    USE Input_Opt_Mod,      ONLY : OptINput
    USE State_Chm_Mod,      ONLY : ChmState
    USE State_Grid_Mod,     ONLY : GrdState
    USE State_Met_Mod,      ONLY : MetState
    USE State_Diag_Mod,     ONLY : DgnState
    USE TOMAS_MOD,          ONLY : AQOXID, GETACTBIN,PSO4AQ_RATE
    USE UnitConv_Mod
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt   ! Input Options object
    TYPE(GrdState), INTENT(IN)    :: State_Grid  ! Grid State object
    TYPE(MetState), INTENT(IN)    :: State_Met   ! Meteorology State object

! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag  ! Diag State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC          ! Success or failure?
!
! !REMARKS:
!  NOTE: This subroutine is ignored unless we compile for TOMAS microphysics.
!
! !REVISION HISTORY:
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    INTEGER           :: I, J, L
    INTEGER           :: k, binact1, binact2
    INTEGER           :: KMIN
    INTEGER           :: previous_units
    REAL(fp)          :: SO4OXID

    !=================================================================
    ! TOMAS_SO4_AQ begins here!
    !=================================================================

    ! Assume success
    RC  = GC_SUCCESS

    ! Convert species to [kg]
    CALL Convert_Spc_Units(                                                  &
         Input_Opt      = Input_Opt,                                         &
         State_Chm      = State_Chm,                                         &
         State_Grid     = State_Grid,                                        &
         State_Met      = State_Met,                                         &
         new_units      = KG_SPECIES,                                        &
         previous_units = previous_units,                                    &
         RC             = RC                                                )

    IF ( RC /= GC_SUCCESS ) THEN
       CALL GC_Error('Unit conversion error', RC, &
                     'Start of TOMAS_SO4_AQ in sulfate_mod.F90')
       RETURN
    ENDIF

    !$OMP PARALLEL DO        &
    !$OMP DEFAULT( SHARED )  &
    !$OMP PRIVATE( I, J, L ) &
    !$OMP PRIVATE( KMIN, SO4OXID, BINACT1, BINACT2 ) &
    !$OMP SCHEDULE( DYNAMIC )
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX

       ! Skip non-chemistry boxes
       IF ( .not. State_Met%InChemGrid(I,J,L) ) CYCLE

        SO4OXID = PSO4AQ_RATE(I,J,L)

!        print*, 'Here is SO4OXID ',SO4OXID, I,J,L 

!       SO4OXID = PSO4_SO2AQ(I,J,L) * State_Met%AD(I,J,L) &
!                 / ( AIRMW / State_Chm%SpcData(id_SO4)%Info%MW_g ) ! convert v/v to kg/box

        !IF (PSO4AQ_RATE(I,J,L) > 0.0_fp .AND. L == 1) THEN
        ! print*, 'DEBUG SO4OXID in TOMAS_SO4_AQ:', I, J, L, PSO4AQ_RATE(I,J,L)
        ! ENDIF
       IF ( SO4OXID > 0e+0_fp ) THEN
          ! JKodros (6/2/15 - Set activating bin based on which TOMAS bin
          !length being used)
#if defined( TOMAS12 )
          CALL GETACTBIN( I, J, L, id_NK05, .TRUE. , BINACT1, State_Chm, RC )

          CALL GETACTBIN( I, J, L, id_NK05, .FALSE., BINACT2, State_Chm, RC )
#elif defined( TOMAS15 )
          CALL GETACTBIN( I, J, L, id_NK08, .TRUE. , BINACT1, State_Chm, RC )

          CALL GETACTBIN( I, J, L, id_NK08, .FALSE., BINACT2, State_Chm, RC )
#elif defined( TOMAS30 )
          CALL GETACTBIN( I, J, L, id_NK10, .TRUE. , BINACT1, State_Chm, RC )

          CALL GETACTBIN( I, J, L, id_NK10, .FALSE., BINACT2, State_Chm, RC )
#else
          CALL GETACTBIN( I, J, L, id_NK20, .TRUE. , BINACT1, State_Chm, RC )

          CALL GETACTBIN( I, J, L, id_NK20, .FALSE., BINACT2, State_Chm, RC )
#endif

          KMIN = ( BINACT1 + BINACT2 )/ 2.
          ! Indicate that we are NOT calling AqOxid from wetdep, which
          ! will avoid doing any further internal unit conversion (as
          ! units are already in kg here). -- Bob Yantosca (11 Apr 2024)

          CALL AqOxid(                                                       &
               I          = I,                                               &
               J          = J,                                               &
               L          = L,                                               &
               MOXID      = SO4OXID,                                         &
               KMIN       = KMIN,                                            &
               fromWetDep = .FALSE.,                                         &
               Input_Opt  = Input_Opt,                                       &
               State_Chm  = State_Chm,                                       &
               State_Grid = State_Grid,                                      &
               State_Met  = State_Met,                                       &
               State_Diag = State_Diag,                                      &
               RC         = RC                                              )
       ENDIF
    ENDDO
    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

    ! Convert species back to original units
    CALL Convert_Spc_Units(                                                  &
         Input_Opt  = Input_Opt,                                             &
         State_Chm  = State_Chm,                                             &
         State_Grid = State_Grid,                                            &
         State_Met  = State_Met,                                             &
         new_units  = previous_units,                                        &
         RC         = RC                                                    )

    IF ( RC /= GC_SUCCESS ) THEN
       CALL GC_Error('Unit conversion error', RC, &
                     'End of TOMAS_SO4_AQ in sulfate_mod.F90')
       RETURN
    ENDIF

  END SUBROUTINE TOMAS_SO4_AQ
!EOC 
#endif  ! TOMAS
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: PrintFirstTimeInfo
!
! !DESCRIPTION: Prints information the first time DO_FULLCHEM is called
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE PrintFirstTimeInfo( Input_Opt, State_Chm, FirstChem )
!
! !USES:
!
    USE Input_Opt_Mod, ONLY : OptInput
    USE State_Chm_Mod, ONLY : ChmState
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN) :: Input_Opt     ! Input Options object
    TYPE(ChmState), INTENT(IN) :: State_Chm     ! Chemistry State object
    LOGICAL,        INTENT(IN) :: FirstChem     ! Is this the first call?
!EOP
!------------------------------------------------------------------------------
!BOC

    ! Exit if we are not on the first chemistry timestep
    IF ( .not. FirstChem ) RETURN

    ! Print on the root CPU only (only if debug printout is on)
    IF ( Input_Opt%AmIRoot .and. Input_Opt%Verbose ) THEN

       ! Write header
       WRITE( 6, '(a)' ) REPEAT( '=', 79 )
       WRITE( 6, 100 )
 100   FORMAT('DO_FULLCHEM : Interface between GEOS-Chem and the solver')
       WRITE( 6, '(a)' )

       ! Print where sulfur seasalt chemistry is done
       IF ( State_Chm%Do_SulfateMod_Seasalt ) THEN
          WRITE( 6, 110 )
 110      FORMAT( '* Sulfur sea salt chemistry is computed in sulfate_mod' )
       ELSE
          WRITE( 6, 120 )
 120      FORMAT( '* Sulfur sea salt chemistry is computed in KPP' )
       ENDIF

       ! Print where sulfur in-cloud chemistry is done
       IF ( State_Chm%Do_SulfateMod_Cld ) THEN
          WRITE( 6, 130 )
 130      FORMAT( '* Sulfur in-cloud chemistry is computed in sulfate_mod' )
       ELSE
          WRITE( 6, 140 )
 140      FORMAT( '* Sulfur in-cloud chemistry is computed in KPP' )
       ENDIF

          ! Print the status of photolysis: on or off
       IF ( Input_Opt%Do_Photolysis ) THEN
          WRITE( 6, 150 )
#ifdef FASTJX
 150      FORMAT(  '* Photolysis is activated -- rates computed by FAST-JX' )
#else
 150      FORMAT(  '* Photolysis is activated -- rates computed by Cloud-J' )
#endif
       ELSE
          WRITE( 6, 160 )
 160      FORMAT(  '* Photolysis is off for testing -- using zero J-values'  )
       ENDIF

       ! Write footer
       WRITE( 6, '(a)' ) REPEAT( '=', 79 )
    ENDIF

  END SUBROUTINE PrintFirstTimeInfo
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: set_sulfur_chem_rates
!
! !DESCRIPTION: Calls functions from the KPP rate-law library to compute
!  rates for sulfate chemistry reactions.  These are passed to the KPP
!  mechanism.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Set_Sulfur_Chem_Rates( I,          J,          L,               &
                                    Input_Opt,  State_Chm,  State_Diag,      &
                                    State_Grid, State_Met,  size_res,        &
                                    RC                                      )
!
! !USES:
!
    USE ErrCode_Mod
    USE GcKpp_Global
    USE GcKpp_Parameters
    USE fullchem_SulfurChemFuncs, ONLY : fullchem_ConvertAlktoEquiv
    USE fullchem_SulfurChemFuncs, ONLY : fullchem_SulfurAqChem
    USE fullchem_SulfurChemFuncs, ONLY : fullchem_SulfurCldChem
    USE Input_Opt_Mod,            ONLY : OptInput
    USE State_Chm_Mod,            ONLY : ChmState
    USE State_Diag_Mod,           ONLY : DgnState
    USE State_Grid_Mod,           ONLY : GrdState
    USE State_Met_Mod,            ONLY : MetState
!
! !INPUT PARAMETERS:
!
    INTEGER,        INTENT(IN)    :: I, J, L      ! X, Y, Z gridbox indices
    TYPE(OptInput), INTENT(IN)    :: Input_Opt    ! Input Options object
    TYPE(GrdState), INTENT(IN)    :: State_Grid   ! Grid State object
    TYPE(MetState), INTENT(IN)    :: State_Met    ! Meteorology State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm    ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag   ! Diagnostics State object
!
! !OUTPUT PARAMETERS:
!
    LOGICAL,        INTENT(OUT)   :: size_res     ! Should we call HetDropChem?
    INTEGER,        INTENT(OUT)   :: RC           ! Success or failure!
!
! !REMARKS:
!  The routines below are based on or meant to replace reactions computed
!  outside of KPP within sulfate_mod.
!
!  Rates are set for the following:
!  1) Cloud sulfur chemistry
!  2) (If Dust acid uptake) Dust acid uptake reactions
!  - MSL, 29-Mar-2021, 7-May-2021
!
!  Seasalt aerosol chemistry reaction rate-law functions are now contained
!  in module fullchem_RateLawFuncs.F90.
!
!  NOTE This routine defines the variables State_Chm%HSO3_aq and
!  State_Chm%SO3aq.  Therefore, we must call Set_Sulfur_Chem_Rates after
!  Set_KPP_GridBox_Values, but before fullchem_SetStateHet.  Otherwise we
!  will not be able to copy State_Chm%HSO3_aq to State_Het%HSO3_aq and
!  State_Chm%SO3_aq to State_Het%SO3_aq properly.
!    -- Mike Long, Bob Yantosca (08 Mar 2022)
!EOP
!------------------------------------------------------------------------------
!BOC

    ! Initialize
    RC       = GC_SUCCESS
    size_res = .FALSE.

    !========================================================================
    ! Do this when KPP is handling aqueous sulfur chemistry
    !
    ! From Alexander et al., buffering capacity (or alkalinity) of
    ! sea-salt aerosols is equal to 0.07 equivalents per kg dry sea salt
    ! emitted Gurciullo et al., 1999. JGR 104(D17) 21,719-21,731.
    ! tdf; MSL
    !========================================================================
    IF ( .not. State_Chm%Do_SulfateMod_SeaSalt ) THEN

       ! Convert alkalinity from [molec/cm3] to equivalents
       CALL fullchem_ConvertAlkToEquiv()

       ! Compute reaction rates for aqueous sulfur chemistry
       ! (i.e. S(IV)->S(VI), HCl,  and HNO3)
       CALL fullchem_SulfurAqChem( I          = I,                           &
                                   J          = J,                           &
                                   L          = L,                           &
                                   Input_Opt  = Input_Opt,                   &
                                   State_Chm  = State_Chm,                   &
                                   State_Grid = State_Grid,                  &
                                   State_Met  = State_Met,                   &
                                   RC         = RC                          )
    ENDIF

    !========================================================================
    ! Do this when KPP is handling SO2 cloud chemistry ...
    !========================================================================
    IF ( .not. State_Chm%Do_SulfateMod_Cld ) THEN

       ! Compute reaction rates [1/s] for sulfate in cloud for KPP chem mech
       CALL fullchem_SulfurCldChem(  I          = I,                         &
                                     J          = J,                         &
                                     L          = L,                         &
                                     Input_Opt  = Input_Opt,                 &
                                     State_Chm  = State_Chm,                 &
                                     State_Diag = State_Diag,                &
                                     State_Grid = State_Grid,                &
                                     State_Met  = State_Met,                 &
                                     size_res   = size_res,                  &
                                     RC         = RC                        )

       ! Update HSO3- and SO3-- concentrations [molec/cm3]
       State_Chm%fupdateHOBr(I,J,L) = 1.0_fp
       State_Chm%fupdateHOCl(I,J,L) = 1.0_fp

    ENDIF

  END SUBROUTINE Set_Sulfur_Chem_Rates
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Set_Kpp_GridBox_Values
!
! !DESCRIPTION: Populates KPP variables in the gckpp_Global.F90 module
!  for a particular (I,J,L) grid box.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Set_Kpp_GridBox_Values( I,         J,         L,                &
                                     Input_Opt, State_Chm, State_Grid,       &
                                     State_Met, RC                          )
!
! !USES:
!
    USE ErrCode_Mod
    USE GcKpp_Global
    USE GcKpp_Parameters
    USE Input_Opt_Mod,          ONLY : OptInput
    USE PhysConstants,          ONLY : CONSVAP, RGASLATM, RSTARG
    USE Pressure_Mod,           ONLY : Get_Pcenter
    USE State_Chm_Mod,          ONLY : ChmState
    USE State_Grid_Mod,         ONLY : GrdState
    USE State_Met_Mod,          ONLY : MetState
!
! !INPUT PARAMETERS:
!
    INTEGER,        INTENT(IN)  :: I, J, L
    TYPE(OptInput), INTENT(IN)  :: Input_Opt
    TYPE(ChmState), INTENT(IN)  :: State_Chm
    TYPE(GrdState), INTENT(IN)  :: State_Grid
    TYPE(MetState), INTENT(IN)  :: State_Met
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT) :: RC
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    ! Scalars
    INTEGER            :: F,       N,        NA,    KppId,    SpcId
    REAL(f8)           :: CONSEXP, VPRESH2O

    ! Strings
    CHARACTER(LEN=255) :: ErrMsg, ThisLoc

    !========================================================================
    ! Set_Kpp_GridBox_Values begins here!
    !========================================================================

    ! Initialization
    RC      = GC_SUCCESS
    NA      = State_Chm%nAeroType
    ErrMsg  = ''
    ThisLoc = &
     ' -> at Set_Kpp_Gridbox_Values (in module GeosCore/fullchem_mod.F90)'

    !========================================================================
    ! Populate global variables in gckpp_Global.F90
    !========================================================================

    ! Solar quantities
    SUNCOS          = State_Met%SUNCOSmid(I,J)

    ! Pressure and density quantities
    NUMDEN          = State_Met%AIRNUMDEN(I,J,L)
    H2O             = State_Met%AVGW(I,J,L) * NUMDEN
    PRESS           = Get_Pcenter( I, J, L )

    ! Temperature quantities
    TEMP            = State_Met%T(I,J,L)
    INV_TEMP        = 1.0_dp   / TEMP
    TEMP_OVER_K300  = TEMP     / 300.0_dp
    K300_OVER_TEMP  = 300.0_dp / TEMP
    SR_TEMP         = SQRT( TEMP )
    FOUR_R_T        = 4.0_dp * CON_R    * TEMP
    FOUR_RGASLATM_T = 4.0_dp * RGASLATM * TEMP
    EIGHT_RSTARG_T  = 8.0_dp * RSTARG   * TEMP

    ! Relative humidity quantities
    CONSEXP         = 17.2693882_dp * (TEMP - 273.16_dp) / (TEMP - 35.86_dp)
    VPRESH2O        = CONSVAP * EXP( CONSEXP ) / TEMP
    RELHUM          = ( H2O / VPRESH2O ) * 100_dp

  END SUBROUTINE Set_Kpp_GridBox_Values
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Diag_OH_HO2_O1D_O3P
!
! !DESCRIPTION: Archives the chemical production of OH, HO2, O1D, O3P.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Diag_OH_HO2_O1D_O3P( Input_Opt,  State_Chm, State_Diag, &
                                  State_Grid, State_Met, RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE Input_Opt_Mod,  ONLY : OptInput
    USE Species_Mod,    ONLY : SpcConc
    USE State_Chm_Mod,  ONLY : ChmState
    USE State_Diag_Mod, ONLY : DgnState
    USE State_Grid_Mod, ONLY : GrdState
    USE State_Met_Mod,  ONLY : MetState
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt   ! Input Options object
    TYPE(GrdState), INTENT(IN)    :: State_Grid  ! Grid State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MetState), INTENT(INOUT) :: State_Met   ! Meteorology State object
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag  ! Diagnostics State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC          ! Success or failure
!
! !REMARKS:
!  This routine replaces both OHSAVE and DIAGOH.  Those routines were needed
!  for SMVGEAR, when we had separate arrays for the non-advected species.
!  But now, all species are stored in State_Chm%Species%Conc, so the various
!  arrays (SAVEOH, SAVEHO2, etc.) are no longer necessary.  We can now just
!  just get values directly from State_Chm%Species%Conc.
!
!  Also note: for the netCDF diagnostics, we have removed multiplication by
!  LTOH etc arrays.  These are almost always set between 0 and 24.
!
! !REVISION HISTORY:
!  06 Jan 2015 - R. Yantosca - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!

    ! Scalars
    LOGICAL            :: Do_Diag
    INTEGER            :: I,       J,       L

    ! Strings
    CHARACTER(LEN=255) :: ErrMsg, ThisLoc

    ! Pointers
    REAL(fp),      POINTER  :: AirNumDen(:,:,:)
    TYPE(SpcConc), POINTER  :: Spc      (:    )

    !=======================================================================
    ! Diag_OH_HO2_O1D_O3P begins here!
    !=======================================================================

    ! Assume success
    RC = GC_SUCCESS

    ! Point to the array of species concentrations
    AirNumDen => State_Met%AirNumDen
    Spc       => State_Chm%Species

    ! Zero the netCDF diagnostic arrays (if activated) above the
    ! tropopause or mesopause to avoid having leftover values
    ! from previous timesteps
#ifdef MODEL_GEOS
    IF ( State_Diag%Archive_O3concAfterChem  ) THEN
       State_Diag%O3concAfterChem  = 0.0_f4
    ENDIF
    IF ( State_Diag%Archive_RO2concAfterChem ) THEN
       State_Diag%RO2concAfterChem = 0.0_f4
    ENDIF
#endif
    IF ( State_Diag%Archive_OHconcAfterChem  ) THEN
       State_Diag%OHconcAfterChem  = 0.0_f4
    ENDIF
    IF ( State_Diag%Archive_HO2concAfterChem ) THEN
       State_Diag%HO2concAfterChem = 0.0_f4
    ENDIF
    IF ( State_Diag%Archive_O1DconcAfterChem ) THEN
       State_Diag%O1DconcAfterChem = 0.0_f4
    ENDIF
    IF ( State_Diag%Archive_O3PconcAfterChem ) THEN
       State_Diag%O3PconcAfterChem = 0.0_f4
    ENDIF

!$OMP PARALLEL DO        &
!$OMP DEFAULT( SHARED )  &
!$OMP PRIVATE( I, J, L ) &
!$OMP SCHEDULE( DYNAMIC )
      DO L = 1, State_Grid%NZ
      DO J = 1, State_Grid%NY
      DO I = 1, State_Grid%NX

         ! Skip non-chemistry boxes
         IF ( .not. State_Met%InChemGrid(I,J,L) ) THEN
            ! Skip to next grid box
            CYCLE
         ENDIF

         !------------------------------------------------------------------
         ! OH concentration [molec/cm3]
         !------------------------------------------------------------------
         IF ( ok_OH ) THEN

            ! HISTORY (aka netCDF diagnostics)
            IF ( State_Diag%Archive_OHconcAfterChem ) THEN
               State_Diag%OHconcAfterChem(I,J,L) = Spc(id_OH)%Conc(I,J,L)
            ENDIF
#ifdef MODEL_GEOS
            IF ( State_Diag%Archive_O3concAfterChem ) THEN
               State_Diag%O3concAfterChem(I,J,L) = Spc(id_O3)%Conc(I,J,L)
            ENDIF
            IF ( Archive_RO2concAfterChem ) THEN
               IF ( id_A3O2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_A3O2)%Conc(I,J,L)
               IF ( id_ATO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_ATO2)%Conc(I,J,L)
               IF ( id_B3O2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_B3O2)%Conc(I,J,L)
               IF ( id_BRO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_BRO2)%Conc(I,J,L)
               IF ( id_ETO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_ETO2)%Conc(I,J,L)
               IF ( id_HO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_HO2)%Conc(I,J,L)
               IF ( id_LIMO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_LIMO2)%Conc(I,J,L)
               IF ( id_MO2 > 0  ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_MO2)%Conc(I,J,L)
               IF ( id_PIO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_PIO2)%Conc(I,J,L)
               IF ( id_PO2 > 0  ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_PO2)%Conc(I,J,L)
               IF ( id_PRN1 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_PRN1)%Conc(I,J,L)
               IF ( id_R4N1 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_R4N1)%Conc(I,J,L)
               IF ( id_R4O2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_R4O2)%Conc(I,J,L)
               IF ( id_TRO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_TRO2)%Conc(I,J,L)
               IF ( id_XRO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_XRO2)%Conc(I,J,L)
               IF ( id_IHOO1 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IHOO1)%Conc(I,J,L)
               IF ( id_IHOO4 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IHOO4)%Conc(I,J,L)
               IF ( id_ICHOO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_ICHOO)%Conc(I,J,L)
               IF ( id_IHPOO1 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IHPOO1)%Conc(I,J,L)
               IF ( id_IHPOO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IHPOO2)%Conc(I,J,L)
               IF ( id_IHPOO3 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IHPOO3)%Conc(I,J,L)
               IF ( id_IEPOXAOO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IEPOXAOO)%Conc(I,J,L)
               IF ( id_IEPOXBOO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IEPOXBOO)%Conc(I,J,L)
               IF ( id_C4HVP1 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_C4HVP1)%Conc(I,J,L)
               IF ( id_C4HVP2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_C4HVP2)%Conc(I,J,L)
               IF ( id_HPALD1OO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_HPALD1OO)%Conc(I,J,L)
               IF ( id_HPALD2OO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_HPALD2OO)%Conc(I,J,L)
               IF ( id_ISOPNOO1 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_ISOPNOO1)%Conc(I,J,L)
               IF ( id_ISOPNOO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_ISOPNOO2)%Conc(I,J,L)
               IF ( id_INO2D > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_INO2D)%Conc(I,J,L)
               IF ( id_INO2B > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_INO2B)%Conc(I,J,L)
               IF ( id_IDHNBOO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IDHNBOO)%Conc(I,J,L)
               IF ( id_IDHNDOO1 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IDHNDOO1)%Conc(I,J,L)
               IF ( id_IDHNDOO2 > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IDHNDOO2)%Conc(I,J,L)
               IF ( id_IHPNBOO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IHPNBOO)%Conc(I,J,L)
               IF ( id_IHPNDOO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IHPNDOO)%Conc(I,J,L)
               IF ( id_ICNOO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_ICNOO)%Conc(I,J,L)
               IF ( id_IDNOO > 0 ) &
                  State_Diag%RO2concAfterChem(I,J,L) = &
                     State_Diag%RO2concAfterChem(I,J,L) + Spc(id_IDNOO)%Conc(I,J,L)
            ENDIF
#endif

         ENDIF

         !------------------------------------------------------------------
         ! HO2 concentration [v/v]
         !------------------------------------------------------------------
         IF ( ok_HO2 ) THEN
            IF ( State_Diag%Archive_HO2concAfterChem ) THEN
               State_Diag%HO2concAfterChem(I,J,L) = ( Spc(id_HO2)%Conc(I,J,L) &
                                                  /   AirNumDen(I,J,L)      )
            ENDIF

         ENDIF

         !---------------------------------------------------------------
         ! O1D concentration [molec/cm3]
         !---------------------------------------------------------------
         IF ( ok_O1D ) THEN
            IF ( State_Diag%Archive_O1DconcAfterChem ) THEN
               State_Diag%O1DconcAfterChem(I,J,L) = Spc(id_O1D)%Conc(I,J,L)
            ENDIF
         ENDIF


         !---------------------------------------------------------------
         ! O3P concentration [molec/cm3]
         !---------------------------------------------------------------
         IF ( ok_O3P ) THEN
            IF ( State_Diag%Archive_O3PconcAfterChem ) THEN
               State_Diag%O3PconcAfterChem(I,J,L) = Spc(id_O3P)%Conc(I,J,L)
            ENDIF
         ENDIF

      ENDDO
      ENDDO
      ENDDO
!$OMP END PARALLEL DO

      ! Free pointers
      AirNumDen => NULL()
      Spc       => NULL()

  END SUBROUTINE Diag_OH_HO2_O1D_O3P
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Diag_Metrics
!
! !DESCRIPTION: Computes mass-weighted mean OH columns (full-atmosphere and
!  trop-only) that are needed to compute the overall mean OH concentration.
!  This is used as a metric as to how reactive, or "hot" the chemistry
!  mechanism is.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Diag_Metrics( Input_Opt,  State_Chm, State_Diag,                &
                           State_Grid, State_Met, RC                        )
!
! !USES:
!
    USE ErrCode_Mod
    USE Input_Opt_Mod,  ONLY : OptInput
    USE State_Chm_Mod,  ONLY : ChmState
    USE PhysConstants,  ONLY : AVO
    USE PhysConstants,  ONLY : XNUMOLAIR
    USE State_Chm_Mod,  ONLY : Ind_
    USE State_Diag_Mod, ONLY : DgnState
    USE State_Grid_Mod, ONLY : GrdState
    USE State_Met_Mod,  ONLY : MetState
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt    ! Input Options object
    TYPE(ChmState), INTENT(IN)    :: State_Chm    ! Chemistry State object
    TYPE(GrdState), INTENT(IN)    :: State_Grid   ! Grid State object
    TYPE(MetState), INTENT(IN)    :: State_Met    ! Meteorology State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(DgnState), INTENT(INOUT) :: State_Diag   ! Diagnostics State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC           ! Success or failure?
!
! !REMARKS:
!  References:
!  (1) Prather, M. and C. Spivakovsky, "Tropospheric OH and
!       the lifetimes of hydrochlorofluorocarbons", JGR,
!       Vol 95, No. D11, 18723-18729, 1990.
!  (2) Lawrence, M.G, Joeckel, P, and von Kuhlmann, R., "What
!       does the global mean OH concentraton tell us?",
!       Atm. Chem. Phys, 1, 37-49, 2001.
!  (3) WMO/UNEP Scientific Assessment of Ozone Depletion: 2010
!
! !REVISION HISTORY:
!  18 Aug 2020 - R. Yantosca - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !DEFINED PARAMETERS:
!
    REAL(f8), PARAMETER :: M3toCM3        = 1.0e+6_f8
!
! !LOCAL VARIABLES:
!
    ! SAVEd scalars
    LOGICAL,  SAVE      :: first          = .TRUE.
    INTEGER,  SAVE      :: id_OH          = -1
    REAL(f8), SAVE      :: MCM3toKGM3_OH  = -1.0_f8

    ! Scalars
    INTEGER             :: I,           J,           L
    REAL(f8)            :: airMass_m,   airmass_kg,  airMassFull
    REAL(f8)            :: airMassTrop, Ktrop,       LossOHbyCH4
    REAL(f8)            :: LossOHbyMCF, OHconc_mcm3, OHmassWgt
    REAL(f8)            :: OHmassFull,  OHmassTrop,  volume

    ! Strings
    CHARACTER(LEN=255)  :: errMsg,      thisLoc

    !========================================================================
    ! Compute_Mean_OH_and_CH4 begins here!
    !========================================================================

    ! Initialize
    RC      = GC_SUCCESS
    errMsg  = ''
    thisLoc = ' -> at Compute_Mean_OH (in module GeosCore/diagnostics_mod.F90)'

    ! Exit if we have not turned on the Metrics collection
    IF ( .not. State_Diag%Archive_Metrics ) RETURN

    !========================================================================
    ! First-time setup
    !========================================================================
    IF ( first ) THEN

       ! Get the species ID for OH
       id_OH  = Ind_('OH')
       IF ( id_OH < 0 ) THEN
          errMsg = 'OH is not a defined species in this simulation!!!'
          CALL GC_Error( errMsg, RC, thisLoc )
          RETURN
       ENDIF

       ! Convert [molec OH cm-3] --> [kg OH m-3]
       MCM3toKGM3_OH  = M3toCM3                                              &
                      * ( State_Chm%SpcData(id_OH)%Info%MW_g * 1.0e-3_f8 )   &
                      / AVO


       ! Reset first-time flag
       first  = .FALSE.
    ENDIF

    !========================================================================
    ! Loop over surface boxes and compute mean OH in columns
    !========================================================================
    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED                                                   )&
    !$OMP PRIVATE( I,           J,           L,           airMass_kg        )&
    !$OMP PRIVATE( airMass_m,   airMassFull, airMassTrop, Ktrop             )&
    !$OMP PRIVATE( LossOHbyCH4, LossOHbyMCF, OHconc_mcm3, OHmassWgt         )&
    !$OMP PRIVATE( OHmassFull,  OHmassTrop,  volume                         )&
    !$OMP SCHEDULE( DYNAMIC, 4                                              )
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX

       !--------------------------------------------------------------------
       ! Zero column-specific quantities
       !--------------------------------------------------------------------
       airMass_kg  = 0.0_f8
       airMass_m   = 0.0_f8
       airMassFull = 0.0_f8
       airMassTrop = 0.0_f8
       Ktrop       = 0.0_f8
       LossOHbyCH4 = 0.0_f8
       LossOHbyMCF = 0.0_f8
       OHconc_mcm3 = 0.0_f8
       OHmassWgt   = 0.0_f8
       OHmassFull  = 0.0_f8
       OHmassTrop  = 0.0_f8
       volume      = 0.0_f8

       !--------------------------------------------------------------------
       ! Loop over the number of levels in the full-atmosphere column
       ! Limit the computations to boxes in the chemistry grid
       !--------------------------------------------------------------------
       DO L = 1, State_Met%ChemGridLev(I,J)

          ! Compute box volume [cm3], and air mass ([molec] and [kg])
          ! Note: air mass in [molec] is also the atmospheric burden of
          ! methyl chloroform (aka MCF, formula=CH3CCl3), since we assume
          ! a uniform mixing ratio (=1) of MCF in air.
          volume      = State_Met%AIRVOL(I,J,L)    * M3toCM3
          airMass_m   = State_Met%AIRNUMDEN(I,J,L) * volume
          airMass_kg  = airMass_m / XNUMOLAIR

          ! OH concentration [molec cm-3]
          OHconc_mcm3 = State_Chm%Species(id_OH)%Conc(I,J,L)

          ! Airmass-weighted OH [kg air * (kg OH  m-3)]
          OHmassWgt   = airMass_kg * ( OHconc_mcm3  * MCM3toKGM3_OH  )

          ! Sum the air mass, mass-weighted CH4,
          ! and mass-weighted OH in the full-atm column
          airMassFull = airMassFull + airMass_kg
          OHmassFull  = OHmassFull  + OHMassWgt

          !------------------------------------------------------------------
          ! Only do the following for tropospheric boxes ...
          !------------------------------------------------------------------
          IF ( State_Met%InTroposphere(I,J,L) ) THEN

             ! Sum the air mass, mass-weighted CH4,
             ! and mass-weighted OH in the trop-only column
             airMassTrop = airMassTrop + airMass_kg
             OHmassTrop  = OHmassTrop  + OHmassWgt

             ! Compute CH4 loss rate in troposphere
             ! Ktrop (Arrhenius parameter) has units [cm3/molec/s]
             ! OHconc has units [molec/cm3]
             ! AirMass has units [molec]
             ! Resultant units of CH4 loss rate = [molec/s]
             Ktrop = 2.45e-12_f8 * EXP( -1775.0_f8 / State_Met%T(I,J,L) )
             LossOHbyCH4 = LossOHbyCH4 + ( Ktrop * OHconc_mcm3 * airMass_m )

             ! Compute MCF loss rate in the troposphere
             ! Ktrop (Arrhenius parameter) has units [cm3/molec/s]
             ! OHconc has units [molec/cm3]
             ! AirMass has units [molec]
             ! Resultant units of MCF loss rate = [molec/s]
             Ktrop = 1.64e-12_f8 * EXP( -1520.0_f8 / State_Met%T(I,J,L) )
             LossOHbyMCF = LossOHbyMCF + ( Ktrop * OHconc_mcm3 * airMass_m )

          ENDIF
       ENDDO

       !---------------------------------------------------------------------
       ! HISTORY (aka netCDF diagnostics)
       ! Air mass [kg], full-atmosphere and trop-only column sums
       !---------------------------------------------------------------------
       IF ( State_Diag%Archive_AirMassColumnFull ) THEN
          State_Diag%AirMassColumnFull(I,J) = airMassFull
       ENDIF

       IF ( State_Diag%Archive_AirMassColumnTrop ) THEN
          State_Diag%AirMassColumnTrop(I,J) = airMassTrop
       ENDIF

       !---------------------------------------------------------------------
       ! HISTORY (aka netCDF diagnostics)
       ! Airmass-weighted mean OH [kg air * (kg OH m-3)]
       ! Full-atmosphere and trop-only column sums
       !---------------------------------------------------------------------
       IF ( State_Diag%Archive_OHwgtByAirMassColumnFull ) THEN
          State_Diag%OHwgtByAirMassColumnFull(I,J) = OHmassFull
       ENDIF

       IF ( State_Diag%Archive_OHwgtByAirMassColumnTrop ) THEN
          State_Diag%OHwgtByAirMassColumnTrop(I,J) = OHmassTrop
       ENDIF

       !-----------------------------------------------------------------
       ! HISTORY (aka netCDF diagnostics)
       !
       ! OH loss by CH4 + OH in troposphere [molec/s] and
       ! OH loss by MCF + OH in troposphere [molec/s]
       ! Full-atmosphere and trop-only column sums
       !----------------------------------------------------------------
       IF ( State_Diag%Archive_LossOHbyCH4columnTrop ) THEN
          State_Diag%LossOHbyCH4columnTrop(I,J) = LossOHbyCH4
       ENDIF

       IF ( State_Diag%Archive_LossOHbyMCFcolumnTrop ) THEN
          State_Diag%LossOHbyMCFcolumnTrop(I,J) = LossOHbyMCF
       ENDIF

    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

  END SUBROUTINE Diag_Metrics
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: init_fullchem
!
! !DESCRIPTION: Subroutine Init\_FullChem is used to allocate arrays for the
!  KPP solver.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Init_FullChem( Input_Opt, State_Chm, State_Diag, State_Grid, RC )
!
! !USES:
!
    USE aciduptake_DustChemFuncs, ONLY : aciduptake_InitDustChem
    USE ErrCode_Mod
    USE fullchem_SulfurChemFuncs, ONLY : fullchem_InitSulfurChem
    USE Gckpp_Global,             ONLY : ATOL,       Henry_CR,  Henry_K0
    USE Gckpp_Global,             ONLY : MW,         SR_MW
    USE Gckpp_Initialize,         ONLY : Initialize
    USE Gckpp_Monitor,            ONLY : Eqn_Names,  Fam_Names, Spc_Names
    USE Gckpp_Parameters,         ONLY : nFam,       nReact,    nSpec
    USE Gckpp_Precision
    USE Input_Opt_Mod,            ONLY : OptInput
    USE KppSa_Interface_Mod,      ONLY : KppSa_Config
    USE State_Chm_Mod,            ONLY : ChmState
    USE State_Chm_Mod,            ONLY : Ind_
    USE State_Diag_Mod,           ONLY : DgnState
    USE State_Grid_Mod,           ONLY : GrdState
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)  :: Input_Opt   ! Input Options object
    TYPE(ChmState), INTENT(IN)  :: State_Chm   ! Diagnostics State object
    TYPE(DgnState), INTENT(IN)  :: State_Diag  ! Diagnostics State object
    TYPE(GrdState), INTENT(IN)  :: State_Grid  ! Grid State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT) :: RC          ! Success or failure?
!
! !REVISION HISTORY:
!  14 Dec 2015 - M.S. Long   - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    ! Scalars
    INTEGER            :: KppId,    N

    ! Strings
    CHARACTER(LEN=255) :: ErrMsg,   ThisLoc

#if defined(MPI_LOAD_BALANCE)
    INTEGER :: NCELL_local, i
    INTEGER(KIND=MPI_ADDRESS_KIND) :: win_size
    INTEGER :: disp
    INTEGER, ALLOCATABLE :: sizes(:)
    INTEGER, ALLOCATABLE :: prefix(:)
#endif

    !========================================================================
    ! Init_FullChem begins here!
    !========================================================================

    ! Assume success
    RC       = GC_SUCCESS

    ! Do the following only if it is a full-chemistry simulation
    ! NOTE: If future specialty simulations use the KPP solver,
    ! modify the IF statement accordingly to allow initialization
    IF ( .not. Input_Opt%ITS_A_FULLCHEM_SIM ) RETURN

    !========================================================================
    ! Initialize variables
    !========================================================================
    ErrMsg   = ''
    ThisLoc  = ' -> at Init_FullChem (in module GeosCore/FullChem_mod.F90)'

    ! Debug output
    IF ( Input_Opt%Verbose ) THEN
       WRITE( 6, 100 )
100    FORMAT( '     - INIT_FULLCHEM: Allocating arrays' )

       WRITE( 6 ,'(a)' ) ' KPP Reaction Reference '
       DO N = 1, NREACT
          WRITE( 6, '(i8,a3,a85)' ) N,' | ',EQN_NAMES(N)
       END DO
    ENDIF

    ! Initialize species flags
    id_CH4      = Ind_( 'CH4',    'A'  ) ! CH4 advected species
    id_DSTbin1  = Ind_( 'DSTbin1'      )
    id_DSTbin2  = Ind_( 'DSTbin2'      )
    id_DSTbin3  = Ind_( 'DSTbin3'      )
    id_DSTbin4  = Ind_( 'DSTbin4'      )
    id_DSTbin5  = Ind_( 'DSTbin5'      )
    id_DSTbin6  = Ind_( 'DSTbin6'      )
    id_DSTbin7  = Ind_( 'DSTbin7'      )
    id_HO2      = Ind_( 'HO2'          )
    id_NH3      = Ind_( 'NH3'          )
    id_O3P      = Ind_( 'O'            )
    id_O1D      = Ind_( 'O1D'          )
    id_OH       = Ind_( 'OH'           )
    id_pFe      = Ind_( 'pFe'          )
    id_SO2      = Ind_( 'SO2'          )
    id_SO4      = Ind_( 'SO4'          )
    id_SALA     = Ind_( 'SALA'         )
    id_SALAAL   = Ind_( 'SALAAL'       )
    id_SALC     = Ind_( 'SALC'         )
    id_SALCAL   = Ind_( 'SALCAL'       )
#ifdef TOMAS
    id_NK05     = Ind_( 'NK05'         )
    id_NK08     = Ind_( 'NK08'         )
    id_NK10     = Ind_( 'NK10'         )
    id_NK20     = Ind_( 'NK20'         )
#endif

#ifdef MODEL_GEOS
    ! ckeller
    id_O3       = Ind_( 'O3'           )
    id_A3O2     = Ind_( 'A3O2'         )
    id_ATO2     = Ind_( 'ATO2'         )
    id_BRO2     = Ind_( 'BRO2'         )
    id_ETO2     = Ind_( 'ETO2'         )
    id_LIMO2    = Ind_( 'LIMO2'        )
    id_MO2      = Ind_( 'MO2'          )
    id_PIO2     = Ind_( 'PIO2'         )
    id_PO2      = Ind_( 'PO2'          )
    id_PRN1     = Ind_( 'PRN1'         )
    id_R4N1     = Ind_( 'R4N1'         )
    id_R4O2     = Ind_( 'R4O2'         )
    id_TRO2     = Ind_( 'TRO2'         )
    id_XRO2     = Ind_( 'XRO2'         )
    id_IHOO1    = Ind_( 'IHOO1'        )
    id_IHOO4    = Ind_( 'IHOO4'        )
    id_IHCOO    = Ind_( 'IHCOO'        )
    id_IHPOO1   = Ind_( 'IHPOO1'       )
    id_IHPOO2   = Ind_( 'IHPOO2'       )
    id_IHPOO3   = Ind_( 'IHPOO3'       )
    id_IEPOXAOO = Ind_( 'IEPOXAOO'     )
    id_IEPOXBOO = Ind_( 'IEPOXBOO'     )
    id_C4HVP1   = Ind_( 'C4HVP1'       )
    id_C4HVP2   = Ind_( 'C4HVP2'       )
    id_HPALD1OO = Ind_( 'HPALD1OO'     )
    id_HPALD2OO = Ind_( 'HPALD2OO'     )
    id_ISOPNOO1 = Ind_( 'ISOPNOO1'     )
    id_ISOPNOO2 = Ind_( 'ISOPNOO2'     )
    id_INO2B    = Ind_( 'INO2B'        )
    id_INO2D    = Ind_( 'INO2D'        )
    id_IDHNBOO  = Ind_( 'IDHNBOO'      )
    id_IDHNDOO1 = Ind_( 'IDHNDOO1'     )
    id_IDHNDOO2 = Ind_( 'IDHNDOO2'     )
    id_IHPNBOO  = Ind_( 'IHPNBOO'      )
    id_IHPNDOO  = Ind_( 'IHPNDOO'      )
    id_ICNOO    = Ind_( 'ICNOO'        )
    id_IDNOO    = Ind_( 'IDNOO'        )
#endif

#ifdef MODEL_CESM
    ! hplin
    id_TSOA0    = Ind_('TSOA0')
    id_TSOA1    = Ind_('TSOA1')
    id_TSOA2    = Ind_('TSOA2')
    id_TSOA3    = Ind_('TSOA3')
    id_ASOA1    = Ind_('ASOA1')
    id_ASOA2    = Ind_('ASOA2')
    id_ASOA3    = Ind_('ASOA3')
    id_ASOAN    = Ind_('ASOAN')
    id_TSOG0    = Ind_('TSOG0')
    id_TSOG1    = Ind_('TSOG1')
    id_TSOG2    = Ind_('TSOG2')
    id_TSOG3    = Ind_('TSOG3')
    id_ASOG1    = Ind_('ASOG1')
    id_ASOG2    = Ind_('ASOG2')
    id_ASOG3    = Ind_('ASOG3')
    id_NIT      = Ind_('NIT')
    id_SO4s     = Ind_('SO4s')
    id_NITs     = Ind_('NITs')
    id_HNO3     = Ind_('HNO3')
#endif

    ! Set flags to denote if each species is defined
    ok_HO2      = ( id_HO2 > 0         )
    ok_O1D      = ( id_O1D > 0         )
    ok_O3P      = ( id_O3P > 0         )
    ok_OH       = ( id_OH  > 0         )

    ! Should we archive OH, HO2, O1D, O3P diagnostics?
    Do_Diag_OH_HO2_O1D_O3P = (                                               &
#ifdef MODEL_GEOS
                               State_Diag%Archive_O3concAfterChem       .or. &
                               State_Diag%Archive_RO2concAfterChem      .or. &
#endif
                               State_Diag%Archive_OHconcAfterChem       .or. &
                               State_Diag%Archive_HO2concAfterChem      .or. &
                               State_Diag%Archive_O1DconcAfterChem      .or. &
                               State_Diag%Archive_O3PconcAfterChem          )

    !========================================================================
    ! Assign default values for KPP absolute and relative tolerances
    ! for species where these have not been explicitly defined.
    !========================================================================
    WHERE( State_Chm%KPP_AbsTol == MISSING_DBLE )
       State_Chm%KPP_AbsTol = 1.0e-2_f8
    ENDWHERE

    WHERE( State_Chm%KPP_RelTol == MISSING_DBLE )
       State_Chm%KPP_RelTol = 0.5e-2_f8
    ENDWHERE

    !========================================================================
    ! Call the KPP Initialize routine to zero concentration arrays
    ! and to denote dummy species as those having ATOL > 1e25.
    !========================================================================
    ATOL = State_Chm%KPP_AbsTol
    CALL Initialize( PassiveSpc_ATOL_Threshold = 1.0e+25_dp )

    !========================================================================
    ! Save physical parameters from the species database into KPP arrays
    ! in gckpp_Global.F90.  These are for the hetchem routines.
    !========================================================================
    DO KppId = 1, State_Chm%nKppSpc + State_Chm%nOmitted
       N                  = State_Chm%Map_KppSpc(KppId)
       IF ( N > 0 ) THEN
          MW(KppId)       = State_Chm%SpcData(N)%Info%MW_g
          SR_MW(KppId)    = SQRT( MW(KppId ) )
          HENRY_K0(KppId) = State_Chm%SpcData(N)%Info%Henry_K0
          HENRY_CR(KppId) = State_Chm%SpcData(N)%Info%Henry_CR
       ENDIF
    ENDDO

    !========================================================================
    ! Allocate arrays
    !========================================================================

    ! Initialize
    id_PSO4 = -1
    id_PCO  = -1
    id_LCH4 = -1

    !------------------------------------------------------------------------
    ! Pre-store the KPP indices for each KPP prod/loss species or family
    !------------------------------------------------------------------------

    IF ( nFam > 0 ) THEN

       ! Allocate mapping array for KPP Ids for prod/loss diagnostic
       ALLOCATE( PL_Kpp_Id( nFam ), STAT=RC )
       CALL GC_CheckVar( 'fullchem_mod.F90:PL_Kpp_Id', 0, RC )
       IF ( RC /= GC_SUCCESS ) RETURN

       ! Loop over all KPP prod/loss species
       DO N = 1, nFam

          ! NOTE: KppId is the KPP ID # for each of the prod and loss
          ! diagnostic species.  This is the value used to index the
          ! KPP "VAR" array (in module gckpp_Global.F90).
          KppID = Ind_( TRIM ( Fam_Names(N) ), 'K' )

          ! Find the KPP Id corresponding to PCO and LCH4
          ! so that we can save output for CO in carbon simulations
          IF ( TRIM( Fam_Names(N) ) == 'PCO'  ) id_PCO  = KppId
          IF ( TRIM( Fam_Names(N) ) == 'LCH4' ) id_LCH4 = KppId

          ! Find the KPP Id corresponding to PSO4
          ! so that we can save output for TOMAS simulations
          IF ( TRIM( Fam_Names(N) ) == 'PSO4'  ) id_PSO4  = KppId

          ! Exit if an invalid ID is encountered
          IF ( KppId <= 0 ) THEN
             ErrMsg = 'Invalid KPP ID for prod/loss species: '            // &
                       TRIM( Fam_Names(N) )
             CALL GC_Error( ErrMsg, RC, ThisLoc )
             RETURN
          ENDIF

          ! If the species ID is OK, save in ND65_Kpp_Id
          PL_Kpp_Id(N) = KppId
       ENDDO

    ENDIF

#ifdef MODEL_CESM
    !------------------------------------------------------------------------
    ! If we are finding H2SO4_RATE from a fullchem
    ! simulation for the CESM, throw an error if we cannot find
    ! the PSO4 prod family in this KPP mechanism.
    !------------------------------------------------------------------------
    IF ( id_PSO4 < 1 ) THEN
       ErrMsg = 'Could not find PSO4 in list of KPP families!  This   ' // &
                'is needed for State_Chm%H2SO4_PRDR and coupling to CESM!'
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF
#endif

    !------------------------------------------------------------------------
    ! If we are archiving the P(CO) from CH4 and from NMVOC from a fullchem
    ! simulation for the CO in carbon simulation, throw an error if we cannot
    ! find the PCO or LCH4 prod/loss families in this KPP mechanism.
    !------------------------------------------------------------------------
    IF ( State_Diag%Archive_ProdCOfromCH4    .or.                            &
         State_Diag%Archive_ProdCOfromNMVOC ) THEN

       IF ( id_PCO < 1 ) THEN
          ErrMsg = 'Could not find PCO in list of KPP families!  This   ' // &
                   'is needed to archive the ProdCOfromCH4 diagnostic!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF

       IF ( id_LCH4 < 1 ) THEN
          ErrMsg = 'Could not find LCH4 in list of KPP families!  This '  // &
                   'is needed to archive the ProdCOfromNMVOC diagnostic!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF

    ENDIF

    !------------------------------------------------------------------------
    ! Initialize sulfate chemistry code (cf Mike Long)
    !------------------------------------------------------------------------
    CALL fullchem_InitSulfurChem( RC )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Error encountered in "fullchem_InitSulfurCldChem"!'
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

    !------------------------------------------------------------------------
    ! Initialize dust acid uptake code (Mike Long, Bob Yantosca)
    !------------------------------------------------------------------------
    IF ( Input_Opt%LDSTUP ) THEN
       CALL aciduptake_InitDustChem( RC )
       IF ( RC /= GC_SUCCESS ) THEN
          ErrMsg = 'Error encountered in "aciduptake_InitDustChem"!'
          CALL GC_Error( ErrMsg, RC, ThisLoc )
          RETURN
       ENDIF
    ENDIF

    !------------------------------------------------------------------------
    ! Initialize the KPP standalone interface, which will save model state
    ! for the grid cells specified in kpp_standalone_interface.yml.
    ! This is needed for input to the KPP standalone box model.
    !------------------------------------------------------------------------
    CALL KppSa_Config( Input_Opt, RC )
    IF ( RC /= GC_SUCCESS ) THEN
       ErrMsg = 'Error encountered in "KPP_Standalone"!'
       CALL GC_Error( ErrMsg, RC, ThisLoc )
       RETURN
    ENDIF

#if defined(MPI_LOAD_BALANCE)
    ! Setup shared memory
    ! Initialize window handles
    win_C_1D        = MPI_WIN_NULL
    win_RCONST_1D   = MPI_WIN_NULL
    win_ICNTRL_1D   = MPI_WIN_NULL
    win_RCNTRL_1D   = MPI_WIN_NULL
    win_ISTATUS_1D  = MPI_WIN_NULL
    win_RSTATE_1D   = MPI_WIN_NULL
    win_cell_status = MPI_WIN_NULL

    nicntrl  = 20
    nrcntrl  = 20
    nistatus = 20
    nrstate  = 20

    ! MPI shared memory setup
    CALL MPI_Comm_split_type(Input_Opt%mpiComm, MPI_COMM_TYPE_SHARED, &
         0, MPI_INFO_NULL, shm_comm, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Comm_split_type failed', RC, ThisLoc)
       RETURN
    ENDIF
    CALL MPI_Comm_rank(shm_comm, shm_rank, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Comm_rank failed', RC, ThisLoc)
       RETURN
    ENDIF
    CALL MPI_Comm_size(shm_comm, shm_size, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Comm_size failed', RC, ThisLoc)
       RETURN
    ENDIF

    NCELL_local = State_Grid%NX * State_Grid%NY * State_Grid%NZ
    NCELL_MAX = NCELL_local

    Allocate(Idx_to_IJL(3, NCELL_MAX), STAT=RC)
    CALL GC_CheckVar( 'fullchem_mod.F90:Idx_to_IJL', 0, RC )
    IF ( RC /= GC_SUCCESS ) Then
       CALL GC_Error( 'Failed to allocate Idx_to_IJL', RC, ThisLoc )
       RETURN
    ENDIF

    !gather local sizes
    IF (shm_rank == 0) THEN
       ALLOCATE(sizes(shm_size))
    ELSE
       ALLOCATE(sizes(1)) ! dummy for non-root
    ENDIF
    CALL MPI_Gather(NCELL_local, 1, MPI_INTEGER, sizes, 1, MPI_INTEGER, &
         0, shm_comm, ierr)

    !build prefix sum and NCELL_total on rank-0    
    IF (shm_rank == 0) THEN
       ALLOCATE(prefix(shm_size))
       prefix(1) = 0
       DO i = 2, shm_size
          prefix(i) = prefix(i-1) + sizes(i-1)
       END DO
       NCELL_total = prefix(shm_size) + sizes(shm_size)
    ELSE
       ALLOCATE(prefix(1)) ! dummy for non-root
    ENDIF
    
    !broadcast node-wide constants and my true offset
    CALL MPI_Bcast(NCELL_total, 1, MPI_INTEGER, 0, shm_comm, ierr)

    CALL MPI_Scatter(prefix, 1, MPI_INTEGER, offset, 1, MPI_INTEGER, &
         0, shm_comm, ierr)

    ! Clean up
    DEALLOCATE(prefix, sizes)

    ! debug print: check shared memory size
    !  WRITE(6, *) 'shm_rank:', shm_rank, 'shm_size:', shm_size
    !  WRITE(6, *) 'NCELL_local:', NCELL_local, 'NCELL_total:', &
    !      NCELL_total, 'offset:', offset
    !  WRITE(6, *) 'NSPEC:', NSPEC, 'NREACT:', NREACT, 'NRSTATE:', NRSTATE
    !  WRITE(6, *) 'NICNTRL:', NICNTRL, 'NRCNTRL:', NRCNTRL, 'NISTATUS:', &
    !      NISTATUS
    
    ! Allocate shared memory windows
    disp = SIZEOF(C_1D(1,1))
    IF (shm_rank == 0) THEN
       win_size = INT(NSPEC, KIND=MPI_ADDRESS_KIND) * INT(NCELL_total, KIND=MPI_ADDRESS_KIND) * INT(disp, KIND=MPI_ADDRESS_KIND)
    ELSE
       win_size = 0
    END IF

    CALL MPI_Win_allocate_shared(win_size, disp, MPI_INFO_NULL, shm_comm, C_1D_flat_int, win_C_1D, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_allocate_shared failed for C_1D', RC, ThisLoc)
       RETURN
    ENDIF
    CALL MPI_Win_shared_query(win_C_1D, 0, win_size, disp, C_1D_flat_int, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_shared_query failed for C_1D', RC, ThisLoc)
       RETURN
    ENDIF
    C_1D_flat_ptr = TRANSFER(C_1D_flat_int, C_1D_flat_ptr)
    CALL C_F_POINTER(C_1D_flat_ptr, C_1D, [NSPEC, NCELL_total])
    IF (.NOT. ASSOCIATED(C_1D)) THEN
       CALL GC_Error('C_1D is not associated after C_F_POINTER', RC, ThisLoc)
       RETURN
    ENDIF

    disp = SIZEOF(RCONST_1D(1,1))
    IF (shm_rank == 0) THEN
       win_size = INT(NREACT, KIND=MPI_ADDRESS_KIND) *  &
            INT(NCELL_total, KIND=MPI_ADDRESS_KIND) *   &
            INT(disp, KIND=MPI_ADDRESS_KIND)
    ELSE
       win_size = 0
    ENDIF

    CALL MPI_Win_allocate_shared(win_size, disp, MPI_INFO_NULL, shm_comm, RCONST_1D_flat_int, win_RCONST_1D, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_allocate_shared failed for RCONST_1D', RC, ThisLoc)
       RETURN
    ENDIF
    CALL MPI_Win_shared_query(win_RCONST_1D, 0, win_size, disp, RCONST_1D_flat_int, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_shared_query failed for RCONST_1D', RC, ThisLoc)
       RETURN
    ENDIF
    RCONST_1D_flat_ptr = TRANSFER(RCONST_1D_flat_int, RCONST_1D_flat_ptr)
    CALL C_F_POINTER(RCONST_1D_flat_ptr, RCONST_1D, [NREACT, NCELL_total])
    IF (.NOT. ASSOCIATED(RCONST_1D)) THEN
       CALL GC_Error('RCONST_1D is not associated after C_F_POINTER', RC, ThisLoc)
       RETURN
    ENDIF

    disp = SIZEOF(ICNTRL_1D(1,1))
    IF (shm_rank == 0) THEN
       win_size = INT(NICNTRL, KIND=MPI_ADDRESS_KIND) * INT(NCELL_total, KIND=MPI_ADDRESS_KIND) * INT(disp, KIND=MPI_ADDRESS_KIND)
    ELSE
       win_size = 0
    END IF

    CALL MPI_Win_allocate_shared(win_size, disp, MPI_INFO_NULL, shm_comm, ICNTRL_1D_flat_int, win_ICNTRL_1D, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_allocate_shared failed for ICNTRL_1D', RC, ThisLoc)
       RETURN
    ENDIF
    CALL MPI_Win_shared_query(win_ICNTRL_1D, 0, win_size, disp, ICNTRL_1D_flat_int, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_shared_query failed for ICNTRL_1D', RC, ThisLoc)
       RETURN
    ENDIF
    ICNTRL_1D_flat_ptr = TRANSFER(ICNTRL_1D_flat_int, ICNTRL_1D_flat_ptr)
    CALL C_F_POINTER(ICNTRL_1D_flat_ptr, ICNTRL_1D, [NICNTRL, NCELL_total])
    IF (.NOT. ASSOCIATED(ICNTRL_1D)) THEN
       CALL GC_Error('ICNTRL_1D is not associated after C_F_POINTER', RC, ThisLoc)
       RETURN
    ENDIF

    disp = SIZEOF(RCNTRL_1D(1,1))
    IF (shm_rank == 0) THEN
       win_size = INT(NRCNTRL, KIND=MPI_ADDRESS_KIND) * INT(NCELL_total, KIND=MPI_ADDRESS_KIND) * INT(disp, KIND=MPI_ADDRESS_KIND)
    ELSE
       win_size = 0
    END IF

    CALL MPI_Win_allocate_shared(win_size, disp, MPI_INFO_NULL, shm_comm, RCNTRL_1D_flat_int, win_RCNTRL_1D, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_allocate_shared failed for RCNTRL_1D', RC, ThisLoc)
       RETURN
    ENDIF
    CALL MPI_Win_shared_query(win_RCNTRL_1D, 0, win_size, disp, RCNTRL_1D_flat_int, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_shared_query failed for RCNTRL_1D', RC, ThisLoc)
       RETURN
    ENDIF
    RCNTRL_1D_flat_ptr = TRANSFER(RCNTRL_1D_flat_int, RCNTRL_1D_flat_ptr)
    CALL C_F_POINTER(RCNTRL_1D_flat_ptr, RCNTRL_1D, [NRCNTRL, NCELL_total])
    IF (.NOT. ASSOCIATED(RCNTRL_1D)) THEN
       CALL GC_Error('RCNTRL_1D is not associated after C_F_POINTER', RC, ThisLoc)
       RETURN
    ENDIF

    disp = SIZEOF(ISTATUS_1D(1,1))
    IF (shm_rank == 0) THEN
       win_size = INT(NISTATUS, KIND=MPI_ADDRESS_KIND) * INT(NCELL_total, KIND=MPI_ADDRESS_KIND) * INT(disp, KIND=MPI_ADDRESS_KIND)
    ELSE
       win_size = 0
    END IF
    CALL MPI_Win_allocate_shared(win_size, disp, MPI_INFO_NULL, shm_comm, ISTATUS_1D_flat_int, win_ISTATUS_1D, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_allocate_shared failed for ISTATUS_1D', RC, ThisLoc)
       RETURN
    ENDIF
    CALL MPI_Win_shared_query(win_ISTATUS_1D, 0, win_size, disp, ISTATUS_1D_flat_int, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_shared_query failed for ISTATUS_1D', RC, ThisLoc)
       RETURN
    ENDIF
    ISTATUS_1D_flat_ptr = TRANSFER(ISTATUS_1D_flat_int, ISTATUS_1D_flat_ptr)
    CALL C_F_POINTER(ISTATUS_1D_flat_ptr, ISTATUS_1D, [NISTATUS, NCELL_total])
    IF (.NOT. ASSOCIATED(ISTATUS_1D)) THEN
       CALL GC_Error('ISTATUS_1D is not associated after C_F_POINTER', RC, ThisLoc)
       RETURN
    ENDIF

    disp = SIZEOF(RSTATE_1D(1,1))
    IF (shm_rank == 0) THEN
       win_size = INT(NRSTATE, KIND=MPI_ADDRESS_KIND) * INT(NCELL_total, KIND=MPI_ADDRESS_KIND) * INT(disp, KIND=MPI_ADDRESS_KIND)
    ELSE
       win_size = 0
    END IF
    
    CALL MPI_Win_allocate_shared(win_size, disp, MPI_INFO_NULL, shm_comm, RSTATE_1D_flat_int, win_RSTATE_1D, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_allocate_shared failed for RSTATE_1D', RC, ThisLoc)
       RETURN
    ENDIF
    CALL MPI_Win_shared_query(win_RSTATE_1D, 0, win_size, disp, RSTATE_1D_flat_int, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_shared_query failed for RSTATE_1D', RC, ThisLoc)
       RETURN
    ENDIF
    RSTATE_1D_flat_ptr = TRANSFER(RSTATE_1D_flat_int, RSTATE_1D_flat_ptr)
    CALL C_F_POINTER(RSTATE_1D_flat_ptr, RSTATE_1D, [NRSTATE, NCELL_total])
    IF (.NOT. ASSOCIATED(RSTATE_1D)) THEN
       CALL GC_Error('RSTATE_1D is not associated after C_F_POINTER', RC, ThisLoc)
       RETURN
    ENDIF

    disp = SIZEOF(cell_status(1))
    IF (shm_rank == 0) THEN
       win_size = INT(NCELL_total, KIND=MPI_ADDRESS_KIND) * INT(disp, KIND=MPI_ADDRESS_KIND)
    ELSE
       win_size = 0
    END IF

    CALL MPI_Win_allocate_shared(win_size, disp, MPI_INFO_NULL, shm_comm, cell_status_flat_int, win_cell_status, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_allocate_shared failed for cell_status', RC, ThisLoc)
       RETURN
    END IF

    CALL MPI_Win_shared_query(win_cell_status, 0, win_size, disp, cell_status_flat_int, RC)
    IF (RC /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_shared_query failed for cell_status', RC, ThisLoc)
       RETURN
    END IF

    cell_status_flat_ptr = TRANSFER(cell_status_flat_int, cell_status_flat_ptr)
    CALL C_F_POINTER(cell_status_flat_ptr, cell_status, [NCELL_total])

    IF (.NOT. ASSOCIATED(cell_status)) THEN
       CALL GC_Error('cell_status is not associated after C_F_POINTER', RC, ThisLoc)
       RETURN
    END IF

    disp = SIZEOF(next_cell_index)
    IF (shm_rank == 0) THEN
       win_size = INT(disp, KIND=MPI_ADDRESS_KIND)
    ELSE
       win_size = 0
    END IF

    CALL MPI_Win_allocate_shared(win_size, disp, MPI_INFO_NULL, shm_comm,  &
         next_cell_index_int, win_next_cell_index, ierr)
    IF (ierr /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_allocate_shared failed for next_cell_index', ierr, ThisLoc)
       RETURN
    END IF

    CALL MPI_Win_shared_query(win_next_cell_index, 0, win_size, disp,      &
         next_cell_index_int, ierr)
    IF (ierr /= MPI_SUCCESS) THEN
       CALL GC_Error('MPI_Win_shared_query failed for next_cell_index', ierr, ThisLoc)
       RETURN
    END IF

    next_cell_index_ptr = TRANSFER(next_cell_index_int, next_cell_index_ptr)
    CALL C_F_POINTER(next_cell_index_ptr, next_cell_index)

    IF (.NOT. ASSOCIATED(next_cell_index)) THEN
       CALL GC_Error('next_cell_index not associated', RC, ThisLoc)
       RETURN
    END IF

#endif   ! MPI_LOAD_BALANCE
  
  END SUBROUTINE Init_FullChem
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: cleanup_fullchem
!
! !DESCRIPTION: Subroutine Cleanup\_FullChem deallocates module variables.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Cleanup_FullChem( RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE KppSa_Interface_Mod, ONLY : KppSa_Cleanup
!
! !OUTPUT PARAMETERS:
!
    INTEGER, INTENT(OUT) :: RC          ! Success or failure?
!
! !REVISION HISTORY:
!  24 Aug 2016 - M. Sulprizio- Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC

    !=================================================================
    ! Cleanup_FullChem begins here!
    !=================================================================

    ! Initialize
    RC = GC_SUCCESS

    IF ( ALLOCATED( PL_Kpp_Id ) ) THEN
       DEALLOCATE( PL_Kpp_Id, STAT=RC  )
       CALL GC_CheckVar( 'fullchem_mod.F90:PL_Kpp_Id', 2, RC )
       IF ( RC /= GC_SUCCESS ) RETURN
    ENDIF

    IF ( ALLOCATED( JvCountDay ) ) THEN
       DEALLOCATE( JvCountDay, STAT=RC  )
       CALL GC_CheckVar( 'fullchem_mod.F90:JvCountDay', 2, RC )
       IF ( RC /= GC_SUCCESS ) RETURN
    ENDIF

    IF ( ALLOCATED( JvSumDay ) ) THEN
       DEALLOCATE( JvSumDay, STAT=RC  )
       CALL GC_CheckVar( 'fullchem_mod.F90:JvSumDay', 2, RC )
       IF ( RC /= GC_SUCCESS ) RETURN
    ENDIF

    IF ( ALLOCATED( JvCountMon ) ) THEN
       DEALLOCATE( JvCountMon, STAT=RC  )
       CALL GC_CheckVar( 'fullchem_mod.F90:JvCountMon', 2, RC )
       IF ( RC /= GC_SUCCESS ) RETURN
    ENDIF

    IF ( ALLOCATED( JvSumMon ) ) THEN
       DEALLOCATE( JvSumMon, STAT=RC  )
       CALL GC_CheckVar( 'fullchem_mod.F90:JvSumMon', 2, RC )
       IF ( RC /= GC_SUCCESS ) RETURN
    ENDIF

    ! Deallocate variables from kpp standalone module
    ! psturm, 03/22/2024
    CALL KppSa_Cleanup( RC )

#if defined(MPI_LOAD_BALANCE)

    ! Arrays for load balancing
    IF ( ASSOCIATED( C_1D            ) ) NULLIFY(C_1D           )
    IF ( ASSOCIATED( RCONST_1D       ) ) NULLIFY(RCONST_1D      )
    IF ( ASSOCIATED( ICNTRL_1D       ) ) NULLIFY(ICNTRL_1D      )
    IF ( ASSOCIATED( RCNTRL_1D       ) ) NULLIFY(RCNTRL_1D      )
    IF ( ASSOCIATED( ISTATUS_1D      ) ) NULLIFY(ISTATUS_1D     )
    IF ( ASSOCIATED( RSTATE_1D       ) ) NULLIFY(RSTATE_1D      )
    IF ( ASSOCIATED( cell_status     ) ) NULLIFY(cell_status    )
    IF ( ASSOCIATED( next_cell_index ) ) NULLIFY(next_cell_index)

    IF ( ALLOCATED( Idx_to_IJL ) ) Then
       Deallocate(Idx_to_IJL, STAT=RC)
       CALL GC_CheckVar( 'fullchem_mod.F90:Idx_to_IJL', 2, RC )
       IF ( RC /= GC_SUCCESS ) RETURN
    ENDIF

    IF (win_C_1D /= MPI_Win_NULL)           &
         CALL MPI_Win_free(win_C_1D, ierr)

    IF (win_RCONST_1D /= MPI_Win_NULL)      &
         CALL MPI_Win_free(win_RCONST_1D, ierr)

    IF (win_ICNTRL_1D /= MPI_Win_NULL)      &
         CALL MPI_Win_free(win_ICNTRL_1D, ierr)

    IF (win_RCNTRL_1D /= MPI_Win_NULL)      &
         CALL MPI_Win_free(win_RCNTRL_1D, ierr)

    IF (win_ISTATUS_1D /= MPI_Win_NULL)     &
         CALL MPI_Win_free(win_ISTATUS_1D, ierr)

    IF (win_RSTATE_1D /= MPI_Win_NULL)      &
         CALL MPI_Win_free(win_RSTATE_1D, ierr)

    IF (win_cell_status /= MPI_Win_NULL)    &
         CALL MPI_Win_free(win_cell_status, ierr)

    IF (win_next_cell_index /= MPI_Win_NULL)&
         CALL MPI_Win_free(win_next_cell_index, ierr)

    IF (shm_comm /= MPI_COMM_NULL)          &
         CALL MPI_Comm_free(shm_comm, ierr)

#endif  ! MPI_LOAD_BALANCE
   
  END SUBROUTINE Cleanup_FullChem
!EOC
#ifdef GC_GPU_CHEM
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: acc_register_library
!
! !DESCRIPTION: No-op OpenACC profiling-registration hook (GPU batch path).
!  The NVIDIA OpenACC runtime (libacchost, pulled in by libgcchemgpu.so)
!  references acc\_register\_library WEAKLY and calls it at initialisation if
!  any loaded object defines it.  gfortran's libgomp exports a stub of that
!  name that aborts with "libgomp: TODO".  Defining the hook in the
!  executable (first in the dynamic linker's global scope) makes the weak
!  reference bind here instead, which is what lets a gfortran-built model
!  link the nvfortran-built library directly.  It is a module procedure of
!  FullChem\_Mod only so that it is guaranteed to be linked in.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE acc_register_library( reg, unreg, lookup )                      &
             BIND(C, name='acc_register_library')
!
! !USES:
!
    USE ISO_C_BINDING, ONLY : C_PTR
!
! !INPUT PARAMETERS:
!
    TYPE(C_PTR), VALUE :: reg, unreg, lookup   ! ignored
!EOP
!------------------------------------------------------------------------------
!BOC
  END SUBROUTINE acc_register_library
#endif
END MODULE FullChem_Mod
