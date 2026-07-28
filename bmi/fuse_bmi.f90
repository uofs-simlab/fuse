module fuse_bmi_module
! =============================================================================
! BMI 2.0 wrapper for FUSE -- CH-Earth/fuse (FUSE2, v2.0.0 lineage) port
! Original wrapper: M. Bidarvand (anewman89/fuse base)
! Ported to CH-Earth/fuse main (commit 3df3724): initialize() mirrors
! fuse_driver.f90 setup; update() executes one iteration of the ITIM_IN loop
! body of FUSE_METRIC (fuse_metric.f90).
! =============================================================================

  use bmif_2_0_iso
  use netcdf
  use nrtype

  ! FUSE data modules -- same USEs as FUSE_METRIC + driver
  use model_defn,        only: NSTATE, SMODL, FNAME_NETCDF_RUNS, FNAME_NETCDF_PARA
  use model_defnames
  use multiparam,        only: LPARAM, NUMPAR, MPARAM, PARATT
  use multiforce,        only: MFORCE, AFORCE
  use multiforce,        only: DELTIM, ISTART, forcefile, ncid_forc
  use multiforce,        only: numtim_in, itim_in
  use multiforce,        only: numtim_sim, itim_sim
  use multiforce,        only: numtim_sub, itim_sub
  use multiforce,        only: numtim_sub_cur
  use multiforce,        only: sim_beg, sim_end
  use multiforce,        only: eval_beg, eval_end
  use multiforce,        only: nspat1, nspat2
  use multiforce,        only: ncid_var
  use multiforce,        only: gForce, gForce_3d
  use multiforce,        only: NA_VALUE, NA_VALUE_SP
  use multiforce,        only: GRID_FLAG
  use multiforce,        only: SUB_PERIODS_FLAG
  use multiforce,        only: NUMPSET, name_psets
  use multiforce,        only: ancilF, aValid
  use multistate,        only: ncid_out
  use multistate,        only: fracstate0, TSTATE, MSTATE, FSTATE, HSTATE
  use multistate,        only: gState, gState_3d
  use multiroute,        only: MROUTE, AROUTE, AROUTE_3d
  use multistats,        only: MSTATS, PCOUNT, MOD_IX
  use multi_flux
  use multibands
  use set_all_module
  use model_numerix
  use fuse_deriv_module
  use fdjac_ode_module

  ! file manager (new entries of the CH-Earth format)
  use fuse_fileManager,  only: fuse_SetDirsUndPhiles
  use fuse_fileManager,  only: SETNGS_PATH, INPUT_PATH, OUTPUT_PATH
  use fuse_fileManager,  only: FORCINGINFO, MBANDS_INFO
  use fuse_fileManager,  only: FMODEL_ID
  use fuse_fileManager,  only: suffix_forcing, suffix_elev_bands

  ! FUSE code modules
  use time_io,           only: get_modtim
  use get_gforce_module, only: get_gforce_3d, read_ginfo, get_varID
  use get_fparam_module, only: GET_PRE_PARAM
  use getPETgrid_module, only: getPETgrid
  use par_insert_module
  use getpar_str_module
  use str_2_xtry_module
  use xtry_2_str_module
  use interfaceb,        only: ode_int, fuse_solve
  use GET_TIME_INDICES_MODULE

  ! FUSE driver modules
  use selectmodl_module, only: selectmodl
  use force_info_module, only: force_info
  use get_mbands_module, only: GET_MBANDS_INFO

  implicit none

  ! -------------------------------------------------------------------------
  ! The BMI-compliant derived type wrapping FUSE
  ! -------------------------------------------------------------------------
  type, extends(bmi) :: fuse_bmi

    integer(i4b) :: current_day       ! which day of simulation we are on (1..numtim_sim)
    integer(i4b) :: last_itim_sub     ! itim_sub slot written by the last update() call
    character(len=1024) :: param_file ! path to parameter NetCDF file
    integer(i4b) :: ncid_forc         ! NetCDF ID for the open forcing file
    logical(lgt) :: output_flag       ! whether to write NetCDF output
    integer(i4b) :: ipset             ! parameter-set index (1 for standalone use)

    real(sp)     :: dt_sub
    real(sp)     :: dt_full

    real(sp), allocatable :: state0(:)
    real(sp), allocatable :: state1(:)

  contains
    procedure :: get_component_name   => fuse_component_name
    procedure :: get_input_item_count => fuse_input_item_count
    procedure :: get_output_item_count=> fuse_output_item_count
    procedure :: get_input_var_names  => fuse_input_var_names
    procedure :: get_output_var_names => fuse_output_var_names
    procedure :: initialize           => fuse_initialize
    procedure :: update               => fuse_update
    procedure :: update_until         => fuse_update_until
    procedure :: finalize             => fuse_finalize
    procedure :: get_start_time       => fuse_start_time
    procedure :: get_end_time         => fuse_end_time
    procedure :: get_current_time     => fuse_current_time
    procedure :: get_time_step        => fuse_time_step
    procedure :: get_time_units       => fuse_time_units
    procedure :: get_var_grid         => fuse_var_grid
    procedure :: get_grid_type        => fuse_grid_type
    procedure :: get_grid_rank        => fuse_grid_rank
    procedure :: get_grid_shape       => fuse_grid_shape
    procedure :: get_grid_size        => fuse_grid_size
    procedure :: get_grid_spacing     => fuse_grid_spacing
    procedure :: get_grid_origin      => fuse_grid_origin
    procedure :: get_grid_x           => fuse_grid_x
    procedure :: get_grid_y           => fuse_grid_y
    procedure :: get_grid_z           => fuse_grid_z
    procedure :: get_grid_node_count  => fuse_grid_node_count
    procedure :: get_grid_edge_count  => fuse_grid_edge_count
    procedure :: get_grid_face_count  => fuse_grid_face_count
    procedure :: get_grid_edge_nodes  => fuse_grid_edge_nodes
    procedure :: get_grid_face_edges  => fuse_grid_face_edges
    procedure :: get_grid_face_nodes  => fuse_grid_face_nodes
    procedure :: get_grid_nodes_per_face => fuse_grid_nodes_per_face
    procedure :: get_var_type         => fuse_var_type
    procedure :: get_var_units        => fuse_var_units
    procedure :: get_var_itemsize     => fuse_var_itemsize
    procedure :: get_var_nbytes       => fuse_var_nbytes
    procedure :: get_var_location     => fuse_var_location
    procedure :: get_value_int        => fuse_get_int
    procedure :: get_value_float      => fuse_get_float
    procedure :: get_value_double     => fuse_get_double
    generic   :: get_value => get_value_int, get_value_float, get_value_double
    procedure :: get_value_ptr_int    => fuse_get_ptr_int
    procedure :: get_value_ptr_float  => fuse_get_ptr_float
    procedure :: get_value_ptr_double => fuse_get_ptr_double
    generic   :: get_value_ptr => get_value_ptr_int, get_value_ptr_float, get_value_ptr_double
    procedure :: get_value_at_indices_int    => fuse_get_at_indices_int
    procedure :: get_value_at_indices_float  => fuse_get_at_indices_float
    procedure :: get_value_at_indices_double => fuse_get_at_indices_double
    generic   :: get_value_at_indices => &
         get_value_at_indices_int, get_value_at_indices_float, get_value_at_indices_double
    procedure :: set_value_int        => fuse_set_int
    procedure :: set_value_float      => fuse_set_float
    procedure :: set_value_double     => fuse_set_double
    generic   :: set_value => set_value_int, set_value_float, set_value_double
    procedure :: set_value_at_indices_int    => fuse_set_at_indices_int
    procedure :: set_value_at_indices_float  => fuse_set_at_indices_float
    procedure :: set_value_at_indices_double => fuse_set_at_indices_double
    generic   :: set_value_at_indices => &
         set_value_at_indices_int, set_value_at_indices_float, set_value_at_indices_double
  end type fuse_bmi

  private
  public :: fuse_bmi

  character(len=BMI_MAX_COMPONENT_NAME), target :: &
       component_name = "Framework for Understanding Structural Errors (FUSE)"

  integer, parameter :: output_item_count = 3
  character(len=BMI_MAX_VAR_NAME), target, &
       dimension(output_item_count) :: output_items = (/ &
       'q_routed                        ', &
       'swe_tot                         ', &
       'tens_1                          ' /)

  integer, parameter :: input_item_count = 0
  character(len=BMI_MAX_VAR_NAME), target, &
       dimension(1) :: input_items = (/ 'none                            ' /)

contains

  ! ---------------------------------------------------------------------------
  ! INITIALIZE -- mirrors fuse_driver.f90 setup + pre-loop block of FUSE_METRIC
  ! ---------------------------------------------------------------------------
  function fuse_initialize(this, config_file) result(bmi_status)
    class(fuse_bmi), intent(out) :: this
    character(len=*), intent(in) :: config_file
    integer :: bmi_status

    integer(i4b) :: err, ierr
    integer(i4b) :: NMOD
    integer(i4b) :: IPAR
    integer(i4b), parameter :: ONEMOD = 1
    character(len=1024) :: message
    character(len=1024) :: file_manager
    character(len=256)  :: dom_id
    character(len=1024) :: param_file_local
    character(len=1024) :: elev_bands_nc
    character(len=1024) :: fname_para_pre
    character(len=10)   :: bmi_fuse_mode
    character(len=64)   :: out_opt
    integer(i4b)        :: ierr_opt
    integer(i4b) :: iSpat1, iSpat2, ibands
    integer(i4b) :: iunit
    type(PARATT) :: PARAM_META
    character(len=256) :: out_tag
    integer(i4b) :: islash, ntag
    real(sp), allocatable :: XPAR(:)

    ! --- 0. Parse the BMI config file (3 lines) ---
    !   line 1: path to FUSE file manager
    !   line 2: domain ID (e.g. cesm1-cam5)
    !   line 3: parameter NetCDF filename ('none' = default parameters;
    !           relative names are resolved against OUTPUT_PATH, absolute
    !           paths starting with '/' are used as-is)
    open(newunit=iunit, file=trim(config_file), status='old', iostat=err)
    if (err /= 0) then
       write(*,*) 'fuse_bmi: cannot open config file: ', trim(config_file)
       bmi_status = BMI_FAILURE; return
    end if
    read(iunit, '(a)') file_manager
    read(iunit, '(a)') dom_id
    read(iunit, '(a)') param_file_local
    out_opt = 'output'
    read(iunit, '(a)', iostat=ierr_opt) out_opt
    if (ierr_opt /= 0) out_opt = 'output'
    close(iunit)
    out_opt = adjustl(trim(out_opt))
    file_manager     = adjustl(trim(file_manager))
    dom_id           = adjustl(trim(dom_id))
    param_file_local = adjustl(trim(param_file_local))
    this%param_file  = param_file_local
    write(*,*) 'fuse_bmi: file_manager=[', trim(file_manager), ']'
    write(*,*) 'fuse_bmi: dom_id=[', trim(dom_id), ']'
    write(*,*) 'fuse_bmi: param_file=[', trim(param_file_local), ']'
    this%output_flag = .not. (out_opt(1:2) == 'no' .or. out_opt(1:2) == 'NO')
    write(*,*) 'fuse_bmi: write time-series output = ', this%output_flag

    if (trim(param_file_local) /= 'none' .and. len_trim(param_file_local) > 0) then
       bmi_fuse_mode = 'run_pre'
    else
       bmi_fuse_mode = 'run_def'
    end if

    ! --- 1. Point FUSE at the file manager ---
    call fuse_SetDirsUndPhiles(fuseFileManagerIn=trim(file_manager), err=err, message=message)
    if (err /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if

    ! --- 2. Domain-based filenames (CH-Earth convention: dom_id + suffix) ---
    forcefile     = trim(dom_id)//trim(suffix_forcing)
    elev_bands_nc = trim(dom_id)//trim(suffix_elev_bands)

    ! --- 3. Numerical solution method ---
    call GETNUMERIX(err, message)

    ! --- 4. Read forcing metadata ---
    call force_info(bmi_fuse_mode, err, message)
    if (err /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if

    ! --- 5. Open forcing NetCDF file ---
    err = nf90_open(trim(INPUT_PATH)//trim(forcefile), nf90_nowrite, ncid_forc)
    if (err /= 0) then
       write(*,*) 'fuse_bmi: could not open forcing file: ', trim(INPUT_PATH)//trim(forcefile)
       bmi_status = BMI_FAILURE; return
    end if
    this%ncid_forc = ncid_forc

    ! --- 6. Read grid info (also sets GRID_FLAG and the number of inputs) ---
    call read_ginfo(ncid_forc, err, message)
    if (err /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if

    ! --- 7. Time indices (upstream module replaces the manual Julian block) ---
    call GET_TIME_INDICES()

    if ((.not. GRID_FLAG) .and. SUB_PERIODS_FLAG) then
       write(*,*) 'fuse_bmi: catchment mode requires numtim_sub = -9999'
       bmi_status = BMI_FAILURE; return
    end if

    ! --- 8. Allocate arrays (mirrors driver) ---
    allocate(aForce(numtim_sub), aRoute(numtim_sub), stat=ierr)
    if (ierr /= 0) then
       write(*,*) 'fuse_bmi: cannot allocate aForce/aRoute'; bmi_status = BMI_FAILURE; return
    end if

    allocate(ancilF(nspat1,nspat2), gForce(nspat1,nspat2), gState(nspat1,nspat2), stat=ierr)
    if (ierr /= 0) then
       write(*,*) 'fuse_bmi: cannot allocate ancilF/gForce/gState'; bmi_status = BMI_FAILURE; return
    end if

    allocate(AROUTE_3d(nspat1,nspat2,numtim_sub), &
             gState_3d(nspat1,nspat2,numtim_sub+1), &
             gForce_3d(nspat1,nspat2,numtim_sub), &
             aValid(nspat1,nspat2,numtim_sub), stat=ierr)
    if (ierr /= 0) then
       write(*,*) 'fuse_bmi: cannot allocate 3d arrays'; bmi_status = BMI_FAILURE; return
    end if

    ! --- 9. Elevation bands ---
    call GET_MBANDS_INFO(elev_bands_nc, err, message)
    allocate(MBANDS_VAR_4d(nspat1,nspat2,N_BANDS,numtim_sub+1), stat=ierr)
    if (ierr /= 0) then
       write(*,*) 'fuse_bmi: cannot allocate MBANDS_VAR_4d'; bmi_status = BMI_FAILURE; return
    end if

    ! --- 10. NetCDF variable IDs ---
    call get_varID(ncid_forc, err, message)
    if (err /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if

    ! --- 11. Select model structure (FMODEL_ID comes from the file manager) ---
    call UNIQUEMODL(NMOD)
    call GETPARMETA(err, message)
    if (err /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if

    call SELECTMODL(FMODEL_ID, err=err, message=message)
    if (err /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if

    call ASSIGN_STT()
    call ASSIGN_FLX()
    call ASSIGN_PAR()

    call PAR_DERIVE(err, message)
    if (err /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if

    ! --- 12. Parameter set: defaults, optionally overridden from NetCDF ---
    allocate(XPAR(NUMPAR))
    do IPAR = 1, NUMPAR
       call GETPAR_STR(LPARAM(IPAR)%PARNAME, PARAM_META)
       XPAR(IPAR) = PARAM_META%PARDEF
    end do

    if (bmi_fuse_mode == 'run_pre') then
       if (param_file_local(1:1) == '/') then
          fname_para_pre = trim(param_file_local)
       else
          fname_para_pre = trim(OUTPUT_PATH)//trim(param_file_local)
       end if
       call GET_PRE_PARAM(fname_para_pre, 1, ONEMOD, NUMPAR, XPAR)
       write(*,*) 'fuse_bmi: loaded custom parameter set from ', trim(fname_para_pre)
    end if

    ! --- 13. Define output files (driver adds DEF_PARAMS + DEF_SSTATS) ---
    PCOUNT  = 0
    NUMPSET = 1
    if (allocated(name_psets)) deallocate(name_psets)
    allocate(name_psets(1))
    if (bmi_fuse_mode == 'run_pre') then
       name_psets(1) = trim(param_file_local)
    else
       name_psets(1) = 'default_param_set'
    end if

    ! unique output tag per parameter set (output isolation for parallel tasks)
    if (bmi_fuse_mode == 'run_pre') then
       islash = index(param_file_local, '/', back=.true.)
       out_tag = param_file_local(islash+1:)
       ntag = len_trim(out_tag)
       if (ntag > 3) then
          if (out_tag(ntag-2:ntag) == '.nc') out_tag = out_tag(1:ntag-3)
       end if
    else
       out_tag = 'default'
    end if
    FNAME_NETCDF_RUNS = trim(OUTPUT_PATH)//trim(dom_id)//'_'//trim(FMODEL_ID)//'_'//trim(out_tag)//'_runs_bmi.nc'
    FNAME_NETCDF_PARA = trim(OUTPUT_PATH)//trim(dom_id)//'_'//trim(FMODEL_ID)//'_'//trim(out_tag)//'_para_bmi.nc'

    call DEF_PARAMS(NUMPSET)
    call DEF_SSTATS()
    if (this%output_flag) call DEF_OUTPUT(nSpat1, nSpat2, NUMPSET, numtim_sim)

    ! --- 14. Pre-loop block of FUSE_METRIC ---
    allocate(this%state0(NSTATE), this%state1(NSTATE), stat=ierr)
    if (ierr /= 0) then
       write(*,*) 'fuse_bmi: problem allocating STATE0/STATE1'
       bmi_status = BMI_FAILURE; return
    end if

    PCOUNT = PCOUNT + 1
    call PUT_PARSET(XPAR)
    call PAR_DERIVE(err, message)
    if (err /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if
    deallocate(XPAR)

    ! initialize model states over the 2D gridded domain
    do iSpat2 = 1, nSpat2
      do iSpat1 = 1, nSpat1
        call INIT_STATE(fracState0)
        gState_3d(iSpat1,iSpat2,1) = FSTATE
      end do
    end do

    ! initialize snow bands (upstream convention: zeros, no SWE_TOT here)
    if (SMODL%iSNOWM .eq. iopt_temp_index) then
      do iSpat2 = 1, nSpat2
        do iSpat1 = 1, nSpat1
          do ibands = 1, N_BANDS
            MBANDS_VAR_4d(iSpat1,iSpat2,ibands,1)%SWE         = 0.0_sp
            MBANDS_VAR_4d(iSpat1,iSpat2,ibands,1)%SNOWACCMLTN = 0.0_sp
            MBANDS_VAR_4d(iSpat1,iSpat2,ibands,1)%SNOWMELT    = 0.0_sp
            MBANDS_VAR_4d(iSpat1,iSpat2,ibands,1)%DSWE_DT     = 0.0_sp
          end do
        end do
      end do
    end if

    allocate(W_FLUX_3d(nspat1, nspat2, numtim_sub))

    this%dt_sub  = DELTIM
    this%dt_full = DELTIM

    call INIT_STATS()

    itim_sub           = 1
    itim_sim           = 1
    itim_in            = sim_beg
    this%current_day   = 0
    this%last_itim_sub = 1
    this%ipset         = 1

    write(*,*) 'fuse_bmi: initialize complete, ready to update()'
    bmi_status = BMI_SUCCESS

  end function fuse_initialize

  ! ---------------------------------------------------------------------------
  ! UPDATE -- one iteration of the ITIM_IN loop body of FUSE_METRIC
  ! ---------------------------------------------------------------------------
  function fuse_update(this) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    integer :: bmi_status

    integer(i4b) :: iSpat1, iSpat2
    integer(i4b) :: ierr
    character(len=1024) :: message, cmessage
    logical(lgt), parameter :: computePET = .false.

    ! guard: don't advance past end of simulation
    if (itim_in > sim_end) then
       bmi_status = BMI_FAILURE; return
    end if

    ! --- if start of subperiod: load forcing chunk ---
    if (itim_sub .eq. 1) then
       numtim_sub_cur = min(numtim_sub, numtim_sim - itim_sim + 1)
       call get_gforce_3d(itim_in, numtim_sub_cur, this%ncid_forc, ierr, message)
       if (ierr /= 0) then
          write(*,*) 'fuse_bmi update: error loading forcing'; bmi_status = BMI_FAILURE; return
       end if
    end if

    ! --- get model time for this step ---
    call get_modtim(itim_in, this%ncid_forc, ierr, message)
    if (ierr /= 0) then
       write(*,*) trim(message); bmi_status = BMI_FAILURE; return
    end if

    ! --- PET (disabled by default, as upstream) ---
    if (computePET) call getPETgrid(ierr, cmessage)

    ! --- loop over grid cells ---
    do iSpat2 = 1, nSpat2
      do iSpat1 = 1, nSpat1

        ! only run FUSE for grid points within domain defined by elev_mask
        if (.not. elev_mask(iSpat1, iSpat2)) then

           MFORCE = gForce_3d(iSpat1, iSpat2, itim_sub)

           ! forcing sanity checks (as upstream)
           if (MFORCE%PPT  <    0.0)  stop 'fuse_bmi: negative precipitation in input'
           if (MFORCE%PPT  > 5000.0)  stop 'fuse_bmi: precipitation > 5000 in input'
           if (MFORCE%PET  <    0.0)  stop 'fuse_bmi: negative PET in input'
           if (MFORCE%PET  >  100.0)  stop 'fuse_bmi: PET > 100 in input'
           if (MFORCE%TEMP < -100.0)  stop 'fuse_bmi: temperature < -100 in input'
           if (MFORCE%TEMP >  100.0)  stop 'fuse_bmi: temperature > 100 in input'

           FSTATE = gState_3d(iSpat1, iSpat2, itim_sub)
           MSTATE = FSTATE
           call STR_2_XTRY(FSTATE, this%state0)

           call INITFLUXES()

           select case(SMODL%iSNOWM)
           case(iopt_temp_index)
              Z_FORCING          = Z_FORCING_grid(iSpat1, iSpat2)
              MBANDS%Z_MID       = MBANDS_INFO_3d(iSpat1,iSpat2,:)%Z_MID
              MBANDS%AF          = MBANDS_INFO_3d(iSpat1,iSpat2,:)%AF
              MBANDS%SWE         = MBANDS_VAR_4d(iSpat1,iSpat2,:,itim_sub)%SWE
              MBANDS%SNOWACCMLTN = MBANDS_VAR_4d(iSpat1,iSpat2,:,itim_sub)%SNOWACCMLTN
              MBANDS%SNOWMELT    = MBANDS_VAR_4d(iSpat1,iSpat2,:,itim_sub)%SNOWMELT
              MBANDS%DSWE_DT     = MBANDS_VAR_4d(iSpat1,iSpat2,:,itim_sub)%DSWE_DT
              call UPDATE_SWE(DELTIM)
           case(iopt_no_snowmod)
              call QRAINERROR()
           case default
              write(*,*) 'fuse_bmi: unknown snow model option'
              bmi_status = BMI_FAILURE; return
           end select

           call ODE_INT(FUSE_SOLVE, this%state0, this%state1, &
                        this%dt_sub, this%dt_full, ierr, message)
           if (ierr /= 0) write(*,*) trim(message)

           call Q_OVERLAND()
           if (MROUTE%Q_ROUTED < 0._sp)    stop ' Q_ROUTED < 0 in fuse_bmi update'
           if (MROUTE%Q_ROUTED > 1000._sp) stop ' Q_ROUTED enormous in fuse_bmi update'

           ! transfer to 3D structures (states at itim_sub+1, fluxes at itim_sub)
           call XTRY_2_STR(this%state1, FSTATE)
           gState_3d(iSpat1, iSpat2, itim_sub+1) = FSTATE
           W_FLUX_3d(iSpat1, iSpat2, itim_sub)   = W_FLUX
           AROUTE_3d(iSpat1, iSpat2, itim_sub)   = MROUTE

           if (SMODL%iSNOWM .eq. iopt_temp_index) then
              gState_3d(iSpat1,iSpat2,itim_sub+1)%SWE_TOT = &
                   sum(MBANDS%SWE * MBANDS_INFO_3d(iSpat1,iSpat2,:)%AF)
              MBANDS_VAR_4d(iSpat1,iSpat2,:,itim_sub+1)%SWE         = MBANDS%SWE
              MBANDS_VAR_4d(iSpat1,iSpat2,:,itim_sub+1)%SNOWACCMLTN = MBANDS%SNOWACCMLTN
              MBANDS_VAR_4d(iSpat1,iSpat2,:,itim_sub+1)%SNOWMELT    = MBANDS%SNOWMELT
              MBANDS_VAR_4d(iSpat1,iSpat2,:,itim_sub+1)%DSWE_DT     = MBANDS%DSWE_DT
           end if

           if (GRID_FLAG) then
              aForce(itim_sub)%ppt = sum(gForce_3d(:,:,itim_sub)%ppt) / &
                   real(size(gForce_3d(:,:,itim_sub)), kind(sp))
              aForce(itim_sub)%pet = sum(gForce_3d(:,:,itim_sub)%pet) / &
                   real(size(gForce_3d(:,:,itim_sub)), kind(sp))
           end if

           call COMP_STATS()

        else  ! grid point outside domain: insert NA values (as upstream)
           call SET_STATE(NA_VALUE_SP)
           gState_3d(iSpat1, iSpat2, itim_sub) = FSTATE
           call SET_FLUXES(NA_VALUE_SP)
           W_FLUX_3d(iSpat1, iSpat2, itim_sub) = W_FLUX
           call SET_ROUTE(NA_VALUE_SP)
           AROUTE_3d(iSpat1, iSpat2, itim_sub) = MROUTE
        end if

      end do
    end do

    ! save the slot we just wrote before itim_sub gets reset
    this%last_itim_sub = itim_sub

    ! --- end of subperiod: write output chunk and roll state forward ---
    if (itim_sub .eq. numtim_sub_cur) then
       if (this%output_flag) then
          call PUT_GOUTPUT_3D(itim_sim-numtim_sub_cur+1, &
                              itim_in-numtim_sub_cur+1, &
                              numtim_sub_cur, this%ipset)
       end if
       ! reinitialize states for next subperiod using last time step (as upstream)
       gState_3d(:,:,1)                   = gState_3d(:,:,itim_sub+1)
       MBANDS_VAR_4d(:,:,:,1)%SWE         = MBANDS_VAR_4d(:,:,:,itim_sub+1)%SWE
       MBANDS_VAR_4d(:,:,:,1)%SNOWACCMLTN = MBANDS_VAR_4d(:,:,:,itim_sub+1)%SNOWACCMLTN
       MBANDS_VAR_4d(:,:,:,1)%SNOWMELT    = MBANDS_VAR_4d(:,:,:,itim_sub+1)%SNOWMELT
       MBANDS_VAR_4d(:,:,:,1)%DSWE_DT     = MBANDS_VAR_4d(:,:,:,itim_sub+1)%DSWE_DT
       itim_sub = 1
    else
       itim_sub = itim_sub + 1
    end if

    ! --- advance counters ---
    itim_sim         = itim_sim + 1
    itim_in          = itim_in  + 1
    this%current_day = this%current_day + 1

    bmi_status = BMI_SUCCESS

  end function fuse_update

  ! ---------------------------------------------------------------------------
  ! FINALIZE -- post-loop block of FUSE_METRIC + driver cleanup
  ! ---------------------------------------------------------------------------
  function fuse_finalize(this) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    integer :: bmi_status
    integer(i4b) :: ierr

    ! upstream computes the metric only in catchment mode
    if (.not. GRID_FLAG) call MEAN_STATS()

    call PUT_PARAMS(PCOUNT)
    call PUT_SSTATS(PCOUNT)

    if (allocated(W_FLUX_3d))   deallocate(W_FLUX_3d)
    if (allocated(this%state0)) deallocate(this%state0, stat=ierr)
    if (allocated(this%state1)) deallocate(this%state1, stat=ierr)

    ! close NetCDF files (driver does this after FUSE_METRIC returns)
    ierr = nf90_close(this%ncid_forc)
    if (this%output_flag) ierr = nf90_close(ncid_out)

    bmi_status = BMI_SUCCESS

  end function fuse_finalize

  function fuse_update_until(this, time) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    double precision, intent(in) :: time
    integer :: bmi_status
    integer :: s
    double precision :: current_time
    s = this%get_current_time(current_time)
    do while (current_time < time)
      s = this%update()
      s = this%get_current_time(current_time)
    end do
    bmi_status = BMI_SUCCESS
  end function fuse_update_until

  ! ---------------------------------------------------------------------------
  ! COMPONENT NAME / ITEM COUNTS / NAMES
  ! ---------------------------------------------------------------------------
  function fuse_component_name(this, name) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), pointer, intent(out) :: name
    integer :: bmi_status
    name => component_name
    bmi_status = BMI_SUCCESS
  end function fuse_component_name

  function fuse_input_item_count(this, count) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(out) :: count
    integer :: bmi_status
    count = input_item_count
    bmi_status = BMI_SUCCESS
  end function fuse_input_item_count

  function fuse_output_item_count(this, count) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(out) :: count
    integer :: bmi_status
    count = output_item_count
    bmi_status = BMI_SUCCESS
  end function fuse_output_item_count

  function fuse_input_var_names(this, names) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(*), pointer, intent(out) :: names(:)
    integer :: bmi_status
    names => input_items
    bmi_status = BMI_SUCCESS
  end function fuse_input_var_names

  function fuse_output_var_names(this, names) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(*), pointer, intent(out) :: names(:)
    integer :: bmi_status
    names => output_items
    bmi_status = BMI_SUCCESS
  end function fuse_output_var_names

  ! ---------------------------------------------------------------------------
  ! TIME functions
  ! ---------------------------------------------------------------------------
  function fuse_start_time(this, time) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    double precision, intent(out) :: time
    integer :: bmi_status
    time = 0.d0
    bmi_status = BMI_SUCCESS
  end function fuse_start_time

  function fuse_end_time(this, time) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    double precision, intent(out) :: time
    integer :: bmi_status
    time = dble(numtim_sim)
    bmi_status = BMI_SUCCESS
  end function fuse_end_time

  function fuse_current_time(this, time) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    double precision, intent(out) :: time
    integer :: bmi_status
    time = dble(this%current_day)
    bmi_status = BMI_SUCCESS
  end function fuse_current_time

  function fuse_time_step(this, time_step) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    double precision, intent(out) :: time_step
    integer :: bmi_status
    time_step = dble(DELTIM)
    bmi_status = BMI_SUCCESS
  end function fuse_time_step

  function fuse_time_units(this, units) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(out) :: units
    integer :: bmi_status
    units = "d"
    bmi_status = BMI_SUCCESS
  end function fuse_time_units

  ! ---------------------------------------------------------------------------
  ! GRID functions -- regular 2D grid (nspat1 x nspat2)
  ! ---------------------------------------------------------------------------
  function fuse_var_grid(this, name, grid) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    integer, intent(out) :: grid
    integer :: bmi_status
    select case(name)
    case('q_routed', 'swe_tot', 'tens_1')
       grid = 0
       bmi_status = BMI_SUCCESS
    case default
       grid = -1
       bmi_status = BMI_FAILURE
    end select
  end function fuse_var_grid

  function fuse_grid_type(this, grid, type) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    character(len=*), intent(out) :: type
    integer :: bmi_status
    select case(grid)
    case(0)
       type = "uniform_rectilinear"
       bmi_status = BMI_SUCCESS
    case default
       type = "-"
       bmi_status = BMI_FAILURE
    end select
  end function fuse_grid_type

  function fuse_grid_rank(this, grid, rank) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, intent(out) :: rank
    integer :: bmi_status
    select case(grid)
    case(0)
       rank = 2
       bmi_status = BMI_SUCCESS
    case default
       rank = -1
       bmi_status = BMI_FAILURE
    end select
  end function fuse_grid_rank

  function fuse_grid_shape(this, grid, shape) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, dimension(:), intent(out) :: shape
    integer :: bmi_status
    select case(grid)
    case(0)
       shape(:) = [nspat1, nspat2]
       bmi_status = BMI_SUCCESS
    case default
       shape(:) = -1
       bmi_status = BMI_FAILURE
    end select
  end function fuse_grid_shape

  function fuse_grid_size(this, grid, size) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, intent(out) :: size
    integer :: bmi_status
    select case(grid)
    case(0)
       size = nspat1 * nspat2
       bmi_status = BMI_SUCCESS
    case default
       size = -1
       bmi_status = BMI_FAILURE
    end select
  end function fuse_grid_size

  function fuse_grid_spacing(this, grid, spacing) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    double precision, dimension(:), intent(out) :: spacing
    integer :: bmi_status
    spacing(:) = -1.d0; bmi_status = BMI_FAILURE
  end function fuse_grid_spacing

  function fuse_grid_origin(this, grid, origin) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    double precision, dimension(:), intent(out) :: origin
    integer :: bmi_status
    origin(:) = -1.d0; bmi_status = BMI_FAILURE
  end function fuse_grid_origin

  function fuse_grid_x(this, grid, x) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    double precision, dimension(:), intent(out) :: x
    integer :: bmi_status
    x(:) = -1.d0; bmi_status = BMI_FAILURE
  end function fuse_grid_x

  function fuse_grid_y(this, grid, y) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    double precision, dimension(:), intent(out) :: y
    integer :: bmi_status
    y(:) = -1.d0; bmi_status = BMI_FAILURE
  end function fuse_grid_y

  function fuse_grid_z(this, grid, z) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    double precision, dimension(:), intent(out) :: z
    integer :: bmi_status
    z(:) = -1.d0; bmi_status = BMI_FAILURE
  end function fuse_grid_z

  function fuse_grid_node_count(this, grid, count) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, intent(out) :: count
    integer :: bmi_status
    count = -1; bmi_status = BMI_FAILURE
  end function fuse_grid_node_count

  function fuse_grid_edge_count(this, grid, count) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, intent(out) :: count
    integer :: bmi_status
    count = -1; bmi_status = BMI_FAILURE
  end function fuse_grid_edge_count

  function fuse_grid_face_count(this, grid, count) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, intent(out) :: count
    integer :: bmi_status
    count = -1; bmi_status = BMI_FAILURE
  end function fuse_grid_face_count

  function fuse_grid_edge_nodes(this, grid, edge_nodes) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, dimension(:), intent(out) :: edge_nodes
    integer :: bmi_status
    edge_nodes(:) = -1; bmi_status = BMI_FAILURE
  end function fuse_grid_edge_nodes

  function fuse_grid_face_edges(this, grid, face_edges) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, dimension(:), intent(out) :: face_edges
    integer :: bmi_status
    face_edges(:) = -1; bmi_status = BMI_FAILURE
  end function fuse_grid_face_edges

  function fuse_grid_face_nodes(this, grid, face_nodes) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, dimension(:), intent(out) :: face_nodes
    integer :: bmi_status
    face_nodes(:) = -1; bmi_status = BMI_FAILURE
  end function fuse_grid_face_nodes

  function fuse_grid_nodes_per_face(this, grid, nodes_per_face) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    integer, intent(in) :: grid
    integer, dimension(:), intent(out) :: nodes_per_face
    integer :: bmi_status
    nodes_per_face(:) = -1; bmi_status = BMI_FAILURE
  end function fuse_grid_nodes_per_face

  ! ---------------------------------------------------------------------------
  ! VARIABLE METADATA
  ! ---------------------------------------------------------------------------
  function fuse_var_type(this, name, type) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    character(len=*), intent(out) :: type
    integer :: bmi_status
    select case(name)
    case('q_routed', 'swe_tot', 'tens_1')
       type = "real"
       bmi_status = BMI_SUCCESS
    case default
       type = "-"
       bmi_status = BMI_FAILURE
    end select
  end function fuse_var_type

  function fuse_var_units(this, name, units) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    character(len=*), intent(out) :: units
    integer :: bmi_status
    select case(name)
    case('q_routed') ; units = "mm d-1" ; bmi_status = BMI_SUCCESS
    case('swe_tot')  ; units = "mm"     ; bmi_status = BMI_SUCCESS
    case('tens_1')   ; units = "mm"     ; bmi_status = BMI_SUCCESS
    case default     ; units = "-"      ; bmi_status = BMI_FAILURE
    end select
  end function fuse_var_units

  function fuse_var_itemsize(this, name, size) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    integer, intent(out) :: size
    integer :: bmi_status
    real(sp) :: dummy
    size = sizeof(dummy)
    bmi_status = BMI_SUCCESS
  end function fuse_var_itemsize

  function fuse_var_nbytes(this, name, nbytes) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    integer, intent(out) :: nbytes
    integer :: bmi_status
    integer :: s1, s2, s3, grid, grid_size, item_size
    s1 = this%get_var_grid(name, grid)
    s2 = this%get_grid_size(grid, grid_size)
    s3 = this%get_var_itemsize(name, item_size)
    if (s1==BMI_SUCCESS .and. s2==BMI_SUCCESS .and. s3==BMI_SUCCESS) then
       nbytes = item_size * grid_size
       bmi_status = BMI_SUCCESS
    else
       nbytes = -1
       bmi_status = BMI_FAILURE
    end if
  end function fuse_var_nbytes

  function fuse_var_location(this, name, location) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    character(len=*), intent(out) :: location
    integer :: bmi_status
    location = "node"
    bmi_status = BMI_SUCCESS
  end function fuse_var_location

  ! ---------------------------------------------------------------------------
  ! GET_VALUE -- read output variables from FUSE's in-memory state arrays
  ! ---------------------------------------------------------------------------
  function fuse_get_float(this, name, dest) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    real, intent(inout) :: dest(:)
    integer :: bmi_status
    integer :: i1, i2, k

    select case(name)
    case('q_routed')
       do i2 = 1, nspat2
         do i1 = 1, nspat1
           k = (i2-1)*nspat1 + i1
           dest(k) = AROUTE_3d(i1,i2,this%last_itim_sub)%Q_ROUTED
         end do
       end do
       bmi_status = BMI_SUCCESS
    case('swe_tot')
       do i2 = 1, nspat2
         do i1 = 1, nspat1
           k = (i2-1)*nspat1 + i1
           dest(k) = gState_3d(i1,i2,this%last_itim_sub)%SWE_TOT
         end do
       end do
       bmi_status = BMI_SUCCESS
    case('tens_1')
       do i2 = 1, nspat2
         do i1 = 1, nspat1
           k = (i2-1)*nspat1 + i1
           dest(k) = gState_3d(i1,i2,this%last_itim_sub)%TENS_1
         end do
       end do
       bmi_status = BMI_SUCCESS
    case default
       dest(:) = -1.0
       bmi_status = BMI_FAILURE
    end select
  end function fuse_get_float

  function fuse_get_int(this, name, dest) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    integer, intent(inout) :: dest(:)
    integer :: bmi_status
    dest(:) = -1; bmi_status = BMI_FAILURE
  end function fuse_get_int

  function fuse_get_double(this, name, dest) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    double precision, intent(inout) :: dest(:)
    integer :: bmi_status
    dest(:) = -1.d0; bmi_status = BMI_FAILURE
  end function fuse_get_double

  function fuse_get_ptr_int(this, name, dest_ptr) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    integer, pointer, intent(inout) :: dest_ptr(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_get_ptr_int

  function fuse_get_ptr_float(this, name, dest_ptr) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    real, pointer, intent(inout) :: dest_ptr(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_get_ptr_float

  function fuse_get_ptr_double(this, name, dest_ptr) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    double precision, pointer, intent(inout) :: dest_ptr(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_get_ptr_double

  function fuse_get_at_indices_int(this, name, dest, inds) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    integer, intent(inout) :: dest(:)
    integer, intent(in) :: inds(:)
    integer :: bmi_status
    dest(:) = -1; bmi_status = BMI_FAILURE
  end function fuse_get_at_indices_int

  function fuse_get_at_indices_float(this, name, dest, inds) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    real, intent(inout) :: dest(:)
    integer, intent(in) :: inds(:)
    integer :: bmi_status
    dest(:) = -1.0; bmi_status = BMI_FAILURE
  end function fuse_get_at_indices_float

  function fuse_get_at_indices_double(this, name, dest, inds) result(bmi_status)
    class(fuse_bmi), intent(in) :: this
    character(len=*), intent(in) :: name
    double precision, intent(inout) :: dest(:)
    integer, intent(in) :: inds(:)
    integer :: bmi_status
    dest(:) = -1.d0; bmi_status = BMI_FAILURE
  end function fuse_get_at_indices_double

  function fuse_set_int(this, name, src) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer, intent(in) :: src(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_set_int

  function fuse_set_float(this, name, src) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    character(len=*), intent(in) :: name
    real, intent(in) :: src(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_set_float

  function fuse_set_double(this, name, src) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    character(len=*), intent(in) :: name
    double precision, intent(in) :: src(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_set_double

  function fuse_set_at_indices_int(this, name, inds, src) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer, intent(in) :: inds(:)
    integer, intent(in) :: src(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_set_at_indices_int

  function fuse_set_at_indices_float(this, name, inds, src) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer, intent(in) :: inds(:)
    real, intent(in) :: src(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_set_at_indices_float

  function fuse_set_at_indices_double(this, name, inds, src) result(bmi_status)
    class(fuse_bmi), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer, intent(in) :: inds(:)
    double precision, intent(in) :: src(:)
    integer :: bmi_status
    bmi_status = BMI_FAILURE
  end function fuse_set_at_indices_double

end module fuse_bmi_module
