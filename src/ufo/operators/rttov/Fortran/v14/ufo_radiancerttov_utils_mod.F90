! (C) Copyright 2026 Met Office
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

!> Fortran module to provide code shared between nonlinear and tlm/adm radiance calculations

module ufo_radiancerttov_utils_mod

  use, intrinsic :: iso_c_binding, only : c_double, c_ptr
  use, intrinsic :: iso_fortran_env, only : stderr=>error_unit, &
                                            stdout=>output_unit,&
                                            int32

  use datetime_mod, only : datetime, datetime_to_yyyymmddhhmmss, datetime_delete
  use fckit_configuration_module, only : fckit_configuration
  use fckit_exception_module, only: fckit_exception

  use kinds, only : kind_real ! from oops
  use logger_mod, only: oops_log
  use missing_values_mod, only : missing_value
  use obsspace_mod, only : obsspace_get_nlocs, obsspace_has, obsspace_get_db, obsspace_put_db, &
    obsspace_get_window, obsspace_get_comm

  use rttov_types, only : rttov_options, rttov_profile, rttov_coefs, &
    rttov_radiance, rttov_transmission, rttov_emis_refl, rttov_chanprof

  use rttov_const, only : gas_id_mixed, gas_id_watervapour, gas_id_ozone, gas_id_wvcont, gas_id_co2, &
    gas_id_n2o, gas_id_co, gas_id_ch4, gas_id_so2, ngases_max, &
    gas_name, &
    mair, mh2o, mo3, mco2, mn2o, mco, mch4, mso2, &
    errorstatus_success, errorstatus_fatal, &
    interp_rochon_wfn, thermal_solver_delta_edd, solar_solver_dom, clw_perm_rosenkranz, &
    solar_refl_model_elfouhaily, ir_emis_model_iremis, mw_emis_model_fastem6, mw_emis_model_surfem_ocean, &
    rttov_sensor_id => sensor_id, sensor_id_hi, sensor_id_ir, sensor_id_mw, &
    surftype_land, surftype_sea, surftype_seaice, watertype_ocean_water, &
    gas_unit_ppmvdry, gas_unit_kg_per_kg, &
    rttov_inst_name => inst_name, rttov_platform_name => platform_name

  use rttov_emis_atlas_mod, only: &
    rttov_emis_atlas_data

  use rttov_emis_atlas_mod, only: &
       atlas_type_ir, atlas_type_mw,              &
       uwiremis_atlas_id, camel_atlas_id, camel_clim_atlas_id, telsem2_atlas_id, cnrm_mw_atlas_id

  use ufo_geovals_mod, only : ufo_geovals, ufo_geoval, ufo_geovals_get_var
  use ufo_hofxdiags_parse_mod, only : ufo_parse_hofxdiags
  use ufo_utils_mod, only : Ops_SatRad_Qsplit, Ops_Qsat, Ops_QsatWat, getindex, upper2lower
  use ufo_constants_mod, only : zero, half, one, deg2rad, min_q, min_clw, min_ciw, m_to_km, &
                                g_to_kg, pa_to_hpa, RTTOV_ToA

  use ufo_vars_mod, only : maxvarlen, &
    var_prs, var_ts, var_sfc_t2m, var_sfc_u10, var_sfc_v10, var_ps, &
    var_sfc_q2m, var_sfc_tskin, var_prsi, var_clw, var_cli, var_cldfrac_vol, &
    var_mixr, var_q, var_oz, var_co2, &
    var_radiance, var_tb_clr, var_tb, var_sfc_emiss, var_pmaxlev_weightfunc, var_total_transmit, &
    var_sfc_wdir, var_sfc_wspeed, &
    var_opt_depth, var_lvl_transmit, var_lvl_weightfunc, var_tb_overcast, &
    ufo_vars_getindex

  implicit none
  private

  public rttov_conf
  public rttov_conf_setup
  public rttov_conf_delete
  public rttov_hofxdiags
  public rttov_read_emissivity_from_obsspace

  ! Shared Parameters
  integer, parameter                    :: max_string=800
  integer, parameter                    :: maxvarin = 50

  character(len=maxvarlen), parameter   :: var_surf_type_rttov = "surfaceQualifier"  ! 0 (land), 1 (water), 2 (sea-ice)

  character(len=maxvarlen), dimension(9), public :: varin_default = &
    [var_prsi, var_prs, var_ts, var_sfc_t2m, &
    var_sfc_u10, var_sfc_v10, var_ps, var_sfc_q2m, &
    var_sfc_tskin ]

  character(len=maxvarlen), dimension(3), public :: varin_scatt = &
    [var_clw, var_cli, var_cldfrac_vol ]

  ! copy of ABSORBER_ID_NAME defined in rttov_const
  character(len=*), parameter :: &
    RTTOV_Absorbers(ngases_max+2) = &
    [character(len=12) :: gas_name(1:ngases_max),"CLW", &
     "CIW"]

  ! Convenient array of dry gas conversion ratios
  real(kind=kind_real), parameter :: mixratio_to_ppmv(ngases_max) = &
    [ 1.0_kind_real,                  & ! mixed gases not used
       (mair / mh2o) * 1e+6_kind_real, & ! WV
       (mair / mo3)  * 1e+6_kind_real, & ! Ozone
       1.0_kind_real,                  & ! WV continuum not used externally
       (mair / mco2) * 1e+6_kind_real, & ! CO2
       (mair / mn2o) * 1e+6_kind_real, & ! N2O
       (mair / mco)  * 1e+6_kind_real, & ! CO
       (mair / mch4) * 1e+6_kind_real, & ! CH4
       (mair / mso2) * 1e+6_kind_real ] ! SO2

  integer, parameter :: &
    RTTOV_Absorber_Id(ngases_max+2) = &
    [gas_id_mixed, &
    gas_id_watervapour, &
    gas_id_ozone,  &
    gas_id_wvcont,  &
    gas_id_co2,  &
    gas_id_n2o,  &
    gas_id_co, &
    gas_id_ch4,  &
    gas_id_so2, 0, 0]

  real(kind_real), parameter :: &
    gas_unit_conv(0:ngases_max) = &
    [1.0_kind_real, & ! 0 index for use with CLW/CIW
    mixratio_to_ppmv(1:ngases_max)] ! N.B. uses ufo-specific array in rttov_const

  character(len=MAXVARLEN), parameter :: null_str = ""

  character(len=MAXVARLEN), parameter :: &
    UFO_Absorbers(ngases_max+2) = &
    [character(len=MAXVARLEN) :: null_str, var_q, var_oz, null_str, var_co2, "mole_fraction_of_nitrous_oxide_in_air", &
    "mole_fraction_of_carbon_monoxide_in_air", "mole_fraction_of_methane_in_air", &
    "mole_fraction_of_sulfur_dioxide_in_air", var_clw, var_cli]

  type, public :: ufo_rttov_io

    type(rttov_emis_refl), pointer   :: emissivity(:)   ! Input/output surface emissivity
    type(rttov_profile), allocatable :: profiles(:)     ! Input profiles
    type(rttov_profile), allocatable :: profiles_k(:)   ! Output jacobian profiles
    type(rttov_chanprof), pointer    :: chanprof(:)
    type(rttov_transmission)         :: transmission    ! Output transmittances
    type(rttov_radiance)             :: radiance        ! Output radiances

    type(rttov_emis_refl), pointer   :: emissivity_k(:) ! Input/output surface emissivity
    type(rttov_transmission)         :: transmission_k  ! Output transmittances
    type(rttov_radiance)             :: radiance_k      ! Output radiances

    real(kind_real), allocatable     :: ciw(:,:)                ! pointer to either ice from MW scattering or diagnosed ice from Qsplit
    real(kind_real), allocatable     :: tc_ozone(:)             ! total column ozone
    logical                          :: tc_ozone_to_obsspace = .false. ! tc_ozone awaits writing by save_tc_ozone

    logical, allocatable             :: q_profile_reset(:,:)    ! flag to say if the humidity has been reset to a minimum value
    logical, allocatable             :: clw_profile_reset(:,:)  ! flag to say if cloud liquid water has been reset to a minimum value
    logical, allocatable             :: ciw_profile_reset(:,:)  ! flag to say if cloud ice has been reset to a minimum value
    logical, allocatable             :: print_profile(:)        ! flag to specify which profiles should have verbose output for debugging

    integer, allocatable             :: sensor_index_array(:)

    integer                          :: nchan_inst  ! number of channels being simulated (may be less than full instrument)
    integer                          :: nlocs_total ! nprofiles (including skipped)

  contains

    procedure :: alloc_direct            => ufo_rttov_alloc_direct
    procedure :: alloc_k                 => ufo_rttov_alloc_k
    procedure :: alloc_profiles          => ufo_rttov_alloc_profiles
    procedure :: alloc_profiles_k        => ufo_rttov_alloc_profiles_k
    procedure :: zero_k                  => ufo_rttov_zero_k
    procedure :: init_atlas_emissivity   => ufo_rttov_init_atlas_emissivity
    procedure :: init_default_emissivity => ufo_rttov_init_default_emissivity
    procedure :: setup_rtprof            => ufo_rttov_setup_rtprof
    procedure :: check_rtprof            => ufo_rttov_check_rtprof
    procedure :: print_rtprof            => ufo_rttov_print_rtprof
    procedure :: scale_ozone             => ufo_rttov_scale_ozone
    procedure :: calculate_tc_ozone      => ufo_rttov_calculate_tc_ozone
    procedure :: save_tc_ozone           => ufo_rttov_save_tc_ozone
    procedure :: rad_to_bt               => ufo_rttov_Rad_to_BT
    procedure :: dBT_dRad                => ufo_rttov_dBT_dRad

  end type ufo_rttov_io

  !Type for general config
  type rttov_conf
    integer                               :: nsensors
    integer                               :: ngas

    character(len=MAXVARLEN), allocatable :: Absorbers(:)
    integer, allocatable                  :: Absorber_Id(:)
    real(kind_real)                       :: scale_fac(0:ngases_max)
    logical                               :: RTTOV_GasUnitConv

    integer, allocatable                  :: wmo_id(:)
    character(len=255)                    :: COEFFICIENT_PATH
    character(len=255), allocatable       :: coeffname(:)
    integer,            allocatable       :: instrument_triplet(:,:)
    integer,            allocatable       :: rttov_sensor_type(:)

    type(rttov_coefs),  allocatable       :: rttov_coef_array(:)
    integer                               :: rttov_hydro_index_clw
    integer                               :: rttov_hydro_index_ciw
    character(len=255)                    :: rttov_hydro_name_clw
    character(len=255)                    :: rttov_hydro_name_ciw
    character(len=10)                     :: RTTOV_default_opts
    type(rttov_options)                   :: rttov_opts
    logical                               :: rttov_is_setup

    logical                               :: SatRad_compatibility
    logical                               :: UseRHwaterForQC  ! only used with SatRad compatibility
    logical                               :: BoundQToSaturation  ! keep values of q equal or below to saturation
    logical                               :: UseMinimumQ ! apply a lower threshold to the humidity
    logical                               :: UseMinimumClw ! apply a lower threshold to cloud liquid water
    logical                               :: UseMinimumCiw ! apply a lower threshold to cloud ice
    logical                               :: SplitQtotal
    logical                               :: UseQtsplitRain
    logical                               :: RTTOV_profile_checkinput
    logical                               :: Do_MW_Scatt
    logical                               :: UseQCFlagsToSkipHofX
    logical                               :: RTTOV_switchrad

    logical                               :: prof_by_prof
    logical                               :: RTTOV_scale_ref_ozone
    logical                               :: debug       ! debug output

    integer, allocatable                  :: inspect(:)
    integer                               :: nchan_max_sim

    character(len=255)                    :: surface_emissivity_group
    character(len=MAXVARLEN), allocatable :: variablesFromObsSpace(:)

    real(kind_real)                       :: MWScattZeroJacPress ! zero cloud jacobian above threshold pressure level
    real(kind_real), allocatable          :: inspectlatlonbox(:)

    logical                               :: use_emissivity_atlas
    character(len=255)                    :: emissivity_atlas_path
    character(len=255)                    :: emissivity_atlas_name
    type(rttov_emis_atlas_data)           :: rttov_emissivity_atlas ! emissivity atlases
    integer                               :: month

    logical                               :: read_Cmatrix
    character(len=255)                    :: Cmatrix_path

  contains

    procedure :: set_options => ufo_rttov_set_options
    procedure :: setup =>    ufo_rttov_setup
    procedure :: set_defaults => ufo_rttov_set_defaults

  end type rttov_conf

  type rttov_hofxdiags
    ! ystr_diags contains the name of the rttov variable for ouput e.g.
    ! transmitance or optical depth.  For jacobian output var_tb
    character(len=maxvarlen), allocatable :: ystr_diags(:)
    ! xstr_diags contains the model variable for jacobian output e.g.
    ! var_t or empty if jacobian output is not required
    character(len=maxvarlen), allocatable :: xstr_diags(:)
    integer, allocatable                  :: ch_diags(:)

  contains

    procedure :: reset => ufo_rttov_hofxdiags_delete
    procedure :: parse => ufo_rttov_parse_hofxdiags
    procedure :: populate => ufo_rttov_populate_hofxdiags

  end type rttov_hofxdiags

contains

  ! ------------------------------------------------------------------------------

  subroutine rttov_conf_setup(conf, f_confOpts, f_confOper)
    implicit none

    type(rttov_conf), intent(inout)       :: conf
    type(fckit_configuration), intent(in) :: f_confOpts   ! RTcontrol
    type(fckit_configuration), intent(in) :: f_confOper

    character(*), parameter               :: routine_name = "rttov_conf_setup"
    character(len=max_string)             :: message
    integer                               :: ivar, jspec
    integer                               :: isensor
    character(len=:), allocatable         :: str
    character(len=:), allocatable         :: tmp_str_array(:)
    character(len=16), allocatable        :: str_array(:)
    character(len=30)                     :: absorber_name

    integer                               :: delim

    logical, allocatable                  :: absorber_mask(:)
    integer                               :: rttov_errorstatus

    include 'rttov_user_check_options.interface'
    include 'rttov_coeffname.interface'

    ! set some defaults
    conf % rttov_is_setup = .false.
    conf % SplitQtotal = .false.

    call f_confOper % get_or_die("Debug",conf % debug)

    ! Absorbers
    !----------

    ! q is mandatory and us expected to be present so is not required to be present in the list of absorbers
    conf%ngas = 1
    absorber_name = "Absorbers"

    ! add additional requested absorbers
    if (f_confOper%has(trim(absorber_name))) then
      conf%ngas = conf%ngas + f_confOper%get_size(trim(absorber_name))
    end if

    if (conf%ngas > 1) then
      call f_confOper%get_or_die("Absorbers", tmp_str_array) ! tmp_str_array must be deferred size
      allocate(str_array(size(tmp_str_array)))               ! but str_array must be fixed!
      str_array(:) = tmp_str_array(:)

      allocate(absorber_mask(size(str_array)))
      absorber_mask = .false.

      ! water vapour is mandatory and already included in the RTTOV input list and not required
      ! in the absorber list as well. It is removed here.
      if ( any(RTTOV_Absorbers(gas_id_watervapour) == str_array)  ) then
        message = trim(routine_name) // trim(RTTOV_Absorbers(gas_id_watervapour)) // &
                  " is mandatory and not required to be listed in Absorbers"
        call oops_log%trace(message)
        conf%ngas = conf%ngas - 1
      end if

      ! check for duplications
      if (size(str_array) > 1) then
        do jspec = 1, size(str_array) - 1
          if (any(trim(str_array(jspec)) == str_array(jspec+1:)) ) then
            message = trim(routine_name) // trim(str_array(jspec)) // " is duplicated in Absorbers"
            call oops_log%trace(message)
            conf%ngas = conf%ngas - 1
          else
            absorber_mask(jspec) = .true.
          end if
        end do
        absorber_mask(size(str_array)) = .true. ! the last element cannot be a duplicate
      else
        absorber_mask(:) = .true.
      end if

    end if

    allocate(conf%Absorbers( conf%ngas ), conf%Absorber_Id( conf%ngas ))

    conf%Absorbers(1) = RTTOV_Absorbers(gas_id_watervapour)
    if (allocated(absorber_mask) .and. conf%ngas > 1) then
      conf%Absorbers(2:conf%ngas) = pack(str_array, absorber_mask)
      if (allocated(tmp_str_array)) deallocate(tmp_str_array)
      if (allocated(str_array)) deallocate(str_array)
      deallocate(absorber_mask)
    end if
    ! convert from RTTOV names to UFO CF names and define Id and Units
    do jspec = 1, conf%ngas
      ivar = ufo_vars_getindex(RTTOV_Absorbers, conf%Absorbers(jspec))

      if (ivar < 1 .or. ivar > size(UFO_Absorbers)) then
        message = trim(routine_name) // " error: " // trim(conf%Absorbers(jspec)) // " not supported by UFO_Absorbers"
        call abor1_ftn(message)
      end if

      conf%Absorbers(jspec) = UFO_Absorbers(ivar)

      conf%Absorber_Id(jspec) = RTTOV_Absorber_Id(ivar)
    end do

    ! set scalar mixing ratio conversion if converting units prior to use in RTTOV
    call f_confOpts % get_or_die("RTTOV_GasUnitConv",conf % RTTOV_GasUnitConv)

    if(conf%RTTOV_GasUnitConv) then
      conf%scale_fac = gas_unit_conv
    else
      conf%scale_fac = one
    end if

    ! use scaled RTTOV reference profile instead of reading from geovals if Ozone is a required Absorber
    call f_confOpts % get_or_die("RTTOV_ScaleRefOzone",conf % RTTOV_scale_ref_ozone)

    ! Determine which platform and instrument will be processed by RTTOV. If WMO_ID is present then
    ! it will be used in preference to Platform_Name/Sat_ID and enables the same instrument on
    ! multiple platforms to be processed.
    call f_confOpts % get_or_die("WMO_ID", conf % wmo_id)

    call f_confOpts % get_or_die ("Sat_ID", tmp_str_array) ! tmp_str_array must be deferred size
    allocate(str_array(size(tmp_str_array)))               ! but str_array must be fixed!
    str_array(:) = tmp_str_array(:)

    ! The number of sensors
    conf % nSensors = size(str_array)
    if (.not. (conf % nSensors == size(conf%wmo_id) .or. conf % nSensors == 1)) then
      message = trim(routine_name) // "Error. Number of Sat_IDs must match WMO_IDs or be " // &
                                      "1 (process all obs with the same coefficient) "
      call abor1_ftn(message)
    end if

    allocate(conf%instrument_triplet(3,conf%nsensors))

    ! Convert WMO identifier to RTTOV specific platform/satellite id using a lookup table.
    ! An instrument must be added to the case statement in wmo_id_to_rttov_platform if it is to
    ! be processed.
    do isensor=1, conf % nSensors
      delim = index(str_array(isensor), "_")
      if(delim > 0) then
        conf % instrument_triplet(1,isensor) = getindex(rttov_platform_name,upper2lower(str_array(isensor)(1:delim-1)))
        read(str_array(isensor)(delim+1:),*) conf % instrument_triplet(2,isensor)
      else
        message = trim(routine_name) // "Error. Invalid format for Sat_ID: " // trim(str_array(isensor))
        call abor1_ftn(message)
      end if
    end do

    call f_confOpts % get_or_die("Instrument_Name",str)
    ! inst array starts from 0 not 1 so subtract 1
    conf % instrument_triplet(3,:) = getindex(rttov_inst_name, upper2lower(trim(str))) - 1

    allocate(conf%coeffname(conf%nsensors),conf%rttov_sensor_type(conf%nsensors))

    ! For now we only support processing with one instrument type but it would be possible to
    ! extend this to full generic processing
    do isensor = 1, conf%nSensors

      ! get rtcoef name from instrument triplet
      CALL rttov_coeffname (rttov_errorstatus,  &  ! out
        conf % instrument_triplet(1:3,isensor), &  ! in
        filetype = "rtcoef",                    &  ! in
        coeffname = conf % coeffname(isensor))     ! out

      !IR=1/MW=2/HI=3/PO=4
      conf % rttov_sensor_type(isensor) = rttov_sensor_id(conf % instrument_triplet(3,isensor))
    end do

    ! Path to coefficient files
    call f_confOpts % get_or_die("CoefficientPath",str)
    conf % COEFFICIENT_PATH = str

    ! Set up the RTTOV emissivity atlas options
    conf % use_emissivity_atlas = .false.
    if (f_confOpts % has("UseSurfaceEmissivityAtlas")) then
       call f_confOpts % get_or_die("UseSurfaceEmissivityAtlas", conf % use_emissivity_atlas)
    end if

    if (conf % use_emissivity_atlas) then
       call f_confOpts % get_or_die("SurfaceEmissivityAtlasPath", str)
       conf % emissivity_atlas_path = trim(str)
       call f_confOpts % get_or_die("SurfaceEmissivityAtlasName", str)
       conf % emissivity_atlas_name = trim(str)
    end if

    ! Set the jacobians to be in brightness temperature or radiance units
    if (f_confOpts % has("RTTOV_switchrad")) then
       call f_confOpts % get_or_die("RTTOV_switchrad", conf % RTTOV_switchrad)
    end if

    ! Set up the options to read the C matrix for reconstructed radiances
    conf % read_Cmatrix = .false.
    if (f_confOpts % has("ReconstructedRadianceCorrection")) then
       call f_confOpts % get_or_die("ReconstructedRadianceCorrection", conf % read_Cmatrix)
    end if

    if (conf % read_Cmatrix) then
       call f_confOpts % get_or_die("CMatrixPath", str)
       conf % Cmatrix_path = trim(str)
    end if

    ! Set interface options - SatRad_compatibility dependent variables
    call f_confOpts % get_or_die("SatRad_compatibility",conf % SatRad_compatibility) ! default = true
    call f_confOpts % get_or_die("BoundQToSaturation",conf % BoundQToSaturation) ! default = true
    call f_confOpts % get_or_die("UseRHwaterForQC",conf % UseRHwaterForQC) ! default = true
    call f_confOpts % get_or_die("UseMinimumQ",conf % UseMinimumQ) ! default = true
    call f_confOpts % get_or_die("UseMinimumClw",conf % UseMinimumClw) ! default = true
    call f_confOpts % get_or_die("UseMinimumCiw",conf % UseMinimumCiw) ! default = true
    call f_confOpts % get_or_die("MW_Scatt_zero_jac_press",conf % MWScattZeroJacPress) ! default = 0.0

    call f_confOpts % get_or_die("MW_Scatt_hydrometeor_name_clw", str)
    conf % rttov_hydro_name_clw = trim(str)
    call f_confOpts % get_or_die("MW_Scatt_hydrometeor_name_ciw", str)
    conf % rttov_hydro_name_ciw = trim(str)

    ! Settings that control the batching
    call f_confOpts % get_or_die("prof_by_prof",conf % prof_by_prof)
    call f_confOpts % get_or_die("max_channels_per_batch",conf % nchan_max_sim)

    if (conf % nSensors > 1) then
      message = "Where more than one sensor is processed, fall back to profile-by-profile processing. Setting prof_by_prof to TRUE"
      call oops_log%trace(message)
      conf % prof_by_prof = .true.
    end if

    call f_confOpts % get_or_die("RTTOV_profile_checkinput", conf % RTTOV_profile_checkinput)

    ! Default options (e.g. UKMO_PS45)
    call f_confOpts % get_or_die("RTTOV_default_opts",str)
    conf % RTTOV_default_opts = str

    call f_confOpts % get_or_die("Do_MW_Scatt", conf % do_mw_scatt)
    conf % do_mw_scatt = conf % do_mw_scatt .and. any(conf % rttov_sensor_type(:) == sensor_id_mw)

    if(conf % do_mw_scatt) then
      conf % rttov_opts % scatt % hydrometeors = .true.
    end if

    if (conf % do_mw_scatt .and. .not. conf % prof_by_prof) then
      message = "MW scattering does not support batch processing. Setting prof_by_prof to TRUE"
      call oops_log%trace(message)
      conf % prof_by_prof = .true.
    end if

    ! Decide whether to produce HofX when no channels are active for a profile
    call f_confOpts % get_or_die("UseQCFlagsToSkipHofX", conf % UseQCFlagsToSkipHofX)
    if (conf % UseQCFlagsToSkipHofX .and. .not. conf % prof_by_prof) then
      message = "UseQCFlagsToSkipHofX does not support batch processing. Setting prof_by_prof to TRUE"
      call oops_log%trace(message)
      conf % prof_by_prof = .true.
    end if

    ! Populate RTTOV operator default options and overrides; read coefficients
    if(.not. conf % rttov_is_setup) then
      call conf % setup(f_confOpts)
    end if

    ! MW specific settings
    if (any(conf % rttov_coef_array(:) % coef % sensor_type == sensor_id_mw)) then
      conf % UseQtsplitRain = .false.
      conf % SplitQtotal = .false.

      if(conf % SatRad_compatibility) then
        conf % SplitQtotal = .true.
        if(.not. conf % Do_MW_Scatt) conf % UseQtsplitRain = .true.
      end if

      ! additional overrides
      conf % rttov_opts % rt_all % o3_data = .false.
      conf % rttov_opts % rt_all % co2_data = .false.
      conf % rttov_opts % rt_all % n2o_data = .false.
      conf % rttov_opts % rt_all % ch4_data = .false.
      conf % rttov_opts % rt_all % co_data = .false.
      conf % rttov_opts % rt_all % so2_data = .false.
    end if

    ! Ensure the RTTOV options and coefficients are consistent
    call rttov_user_check_options( rttov_errorstatus,          &
                                   conf % rttov_opts,          &
                                   conf % rttov_coef_array(1) )

    if (rttov_errorstatus /= errorstatus_success) then
      message = trim(routine_name) // ": Error in rttov_user_options_checkinput"
      call abor1_ftn(message)
    end if

    ! Default is false; satrad compatibility and mw default is true
    if(f_confOpts % has("QtSplitRain")) then
      call f_confOpts % get_or_die("QtSplitRain", conf % UseQtsplitRain)
    end if

    if (f_confOpts%has("InspectProfileNumber")) then
      call f_confOpts % get_or_die("InspectProfileNumber", conf % inspect)
    else
      allocate(conf % inspect(0))
    end if

    if (f_confOpts%has("InspectProfileLatLonBox")) then
      call f_confOpts % get_or_die("InspectProfileLatLonBox", conf % inspectlatlonbox)
    else
      allocate(conf % inspectlatlonbox(0))
    end if

    call f_confOpts % get_or_die("surface emissivity group", str)
    conf % surface_emissivity_group = str

    if (f_confOper%has("variables to use from obsspace")) then
      call f_confOper % get_or_die("variables to use from obsspace", tmp_str_array)
      allocate(conf % variablesFromObsSpace(size(tmp_str_array)))
      conf % variablesFromObsSpace(:) = tmp_str_array(:)
    else
      allocate(conf % variablesFromObsSpace(0))
    end if

  end subroutine rttov_conf_setup

  ! -----------------------------------------------------------------------------

  subroutine rttov_conf_delete(conf)

    implicit none
    type(rttov_conf), intent(inout) :: conf

    integer                         :: i, rttov_errorstatus

    include 'rttov_dealloc_coefs.interface'
    include 'rttov_deallocate_emis_atlas.interface'

    if (allocated(conf % rttov_coef_array)) then
      do i = 1, size(conf % rttov_coef_array)
        call rttov_dealloc_coefs( rttov_errorstatus,          &
                                  conf % rttov_coef_array(i) )
      end do
      deallocate(conf % rttov_coef_array)
    end if

    ! needed to prevent bugs caused when more than one obs spaces in a yaml file
    if (allocated(conf%Absorber_Id)) deallocate (conf%Absorber_Id)
    if (allocated(conf%Absorbers))   deallocate (conf%Absorbers)

    !deallocate emissivity atlas here
    if (conf % rttov_emissivity_atlas % init) then
        call rttov_deallocate_emis_atlas(conf % rttov_emissivity_atlas)
    end if

    ! Reset to defaults
    conf % rttov_is_setup = .false.
    conf % SplitQtotal = .false.

  end subroutine rttov_conf_delete

  ! -----------------------------------------------------------------------------

  subroutine ufo_rttov_set_options(self, f_confOpts)
    implicit none

    class(rttov_conf),         intent(inout) :: self
    type(fckit_configuration), intent(in)    :: f_confOpts ! RTcontrol

    include 'rttov_print_opts.interface'

    call self % set_defaults(self%RTTOV_default_opts) ! test, OPS, RTTOV

    !< Switch to enable atmospheric refraction
    if (f_confOpts % has("RTTOV_addrefrac")) then
      call f_confOpts % get_or_die("RTTOV_addrefrac", self % rttov_opts % rt_all % refraction)
    end if

    !< Switch for input units in AD/K models
    if (f_confOpts % has("RTTOV_switchrad")) then
      call f_confOpts % get_or_die("RTTOV_switchrad", self % rttov_opts % config % adk_bt)
    end if

    !< Switch to enable use of 2m q variable
    if (f_confOpts % has("RTTOV_use_q2m")) then
      call f_confOpts % get_or_die("RTTOV_use_q2m", self % rttov_opts % rt_all % use_q2m)
    end if

    !< Switch for setting Lambertian reflection
    if (f_confOpts % has("RTTOV_do_lambertian")) then
      call f_confOpts % get_or_die("RTTOV_do_lambertian", self % rttov_opts % surface % lambertian)
    end if

    !< Switch for fixed/parameterised effective angle for Lambertian option
    if (f_confOpts % has("RTTOV_lambertian_fixed_angle")) then
      call f_confOpts % get_or_die("RTTOV_lambertian_fixed_angle", self % rttov_opts % surface % lambertian_fixed_angle)
    end if

    !< Switch to ignore atmospheric curvature
    if (f_confOpts % has("RTTOV_plane_parallel")) then
      call f_confOpts % get_or_die("RTTOV_plane_parallel", self % rttov_opts % rt_all % plane_parallel)
    end if

    !< Linear-in-tau or layer-mean for downwelling radiances
    if (f_confOpts % has("RTTOV_rad_down_lin_tau")) then
      call f_confOpts % get_or_die("RTTOV_rad_down_lin_tau", self % rttov_opts % rt_all % rad_down_lin_tau)
    end if

    !< MW sea emissivity model. For v14.x: 1=FASTEM-5, 2=FASTEM-6 3=>SURFEM-Ocean
    ! Note that this is significantly different from v12 and options have been both re-numbered and removed.
    if (f_confOpts % has("RTTOV_fastem_version")) then
      call f_confOpts % get_or_die("RTTOV_fastem_version", self % rttov_opts % surface % mw_sea_emis_model)
    end if

    !< Supply a foam fraction to FASTEM
    if (f_confOpts % has("RTTOV_supply_foam_fraction")) then
      call f_confOpts % get_or_die("RTTOV_supply_foam_fraction", self % rttov_opts % surface % use_foam_fraction)
    end if

    !< Switch to enable input of cloud liquid water profile
    if (f_confOpts % has("RTTOV_clw_data")) then
      call f_confOpts % get_or_die("RTTOV_clw_data", self % rttov_opts % clw_absorption % clw_data)
    end if

    !< MW CLW scheme
    if (f_confOpts % has("RTTOV_clw_scheme")) then
      call f_confOpts % get_or_die("RTTOV_clw_scheme", self % rttov_opts % clw_absorption % permittivity_param)
    end if

    !< Lower pressure limit for MW CLW calculations (hPa)
    if (f_confOpts % has("RTTOV_clw_cloud_top")) then
      call f_confOpts % get_or_die("RTTOV_clw_cloud_top", self % rttov_opts % clw_absorption % clw_cloud_top)
    end if

    !< Switch to enable RTTOV interpolator
    if (f_confOpts % has("RTTOV_addinterp")) then
      call f_confOpts % get_or_die("RTTOV_addinterp", self % rttov_opts % interpolation % enable_interp)
    end if

    !< Interpolation mode
    if (f_confOpts % has("RTTOV_interp_mode")) then
      call f_confOpts % get_or_die("RTTOV_interp_mode", self % rttov_opts % interpolation % interp_mode)
    end if

    !< Switch to make pressure an active variable in TL/AD/K models
    if (f_confOpts % has("RTTOV_lgradp")) then
      call f_confOpts % get_or_die("RTTOV_lgradp", self % rttov_opts % interpolation % pressure_gradients)
    end if

    if (f_confOpts % has("RTTOV_verbose")) then
      call f_confOpts % get_or_die("RTTOV_verbose", self % rttov_opts % config % verbose)
    end if

    if (f_confOpts % has("RTTOV_do_checkinput")) then
      call f_confOpts % get_or_die("RTTOV_do_checkinput", self % rttov_opts % config % check_profiles)
    end if

    if (f_confOpts % has("RTTOV_apply_reg_limits")) then
      call f_confOpts % get_or_die("RTTOV_apply_reg_limits", self % rttov_opts % config % apply_reg_limits)
    end if

    !< Solar sea BRDF model
    if (f_confOpts % has("RTTOV_solar_sea_brdf_model")) then
      call f_confOpts % get_or_die("RTTOV_solar_sea_brdf_model", self % rttov_opts % surface % solar_sea_refl_model)
    end if

    !< IR sea emissivity model
    if (f_confOpts % has("RTTOV_ir_sea_emis_model")) then
      call f_confOpts % get_or_die("RTTOV_ir_sea_emis_model", self % rttov_opts % surface % ir_sea_emis_model)
    end if

    !< Switch to enable solar simulations
    if (f_confOpts % has("RTTOV_addsolar")) then
      call f_confOpts % get_or_die("RTTOV_addsolar", self % rttov_opts % rt_all % solar)
    end if

    !< Switch to enable Rayleigh single-scattering for VIS/NIR channel
    if (f_confOpts % has("RTTOV_rayleigh_single_scatt")) then
      call f_confOpts % get_or_die("RTTOV_rayleigh_single_scatt", self % rttov_opts % rt_all % rayleigh_single_scatt)
    end if

    !< Switch to enable NLTE bias correction
    if (f_confOpts % has("RTTOV_do_nlte_correction")) then
      call f_confOpts % get_or_die("RTTOV_do_nlte_correction", self % rttov_opts % rt_all % nlte_correction)
    end if

    !< Switch to enable IR aerosol calculations
    if (f_confOpts % has("RTTOV_addaerosl")) then
      call f_confOpts % get_or_die("RTTOV_addaerosl", self % rttov_opts % scatt % aerosols)
    end if

    !< Switch to supply aerosol optical properties explicitly per channel
    if (f_confOpts % has("RTTOV_user_aer_opt_param")) then
      call f_confOpts % get_or_die("RTTOV_user_aer_opt_param", self % rttov_opts % scatt % user_aer_opt_param)
    end if

    if (f_confOpts % has("Do_MW_Scatt")) then
      call f_confOpts % get_or_die("Do_MW_Scatt", self % rttov_opts % scatt % hydrometeors)
    end if

    !< Switch to supply cloud optical properties explicitly per channel
    if (f_confOpts % has("RTTOV_user_cld_opt_param")) then
      call f_confOpts % get_or_die("RTTOV_user_cld_opt_param", self % rttov_opts % scatt % user_hydro_opt_param)
    end if

    !< Effective cloud column weight threshold for determining if scattering calculations will be performed
    if (f_confOpts % has("RTTOV_cldstr_threshold")) then
      call f_confOpts % get_or_die("RTTOV_cldstr_threshold", self % rttov_opts % cloud_overlap % col_threshold)
    end if

    !< Cloud overlap parameterisation
    if (f_confOpts % has("RTTOV_cloud_overlap_param")) then
      call f_confOpts % get_or_die("RTTOV_cloud_overlap_param", self % rttov_opts % cloud_overlap % overlap_param)
    end if

    !< Upper pressure limit for two_col_max_frac option (hPa)
    if (f_confOpts % has("RTTOV_cldstr_low_cloud_top")) then
      call f_confOpts % get_or_die("RTTOV_cldstr_low_cloud_top", self % rttov_opts % cloud_overlap % two_col_max_frac_max_p)
    end if

    !< IR scattering model to use
    if (f_confOpts % has("RTTOV_ir_scatt_model")) then
      call f_confOpts % get_or_die("RTTOV_ir_scatt_model", self % rttov_opts % scatt % thermal_solver)
    end if

    !< VIS/NIR scattering model to use
    if (f_confOpts % has("RTTOV_vis_scatt_model")) then
      call f_confOpts % get_or_die("RTTOV_vis_scatt_model", self % rttov_opts % scatt % solar_solver)
    end if

    !< Number of DOM streams, must be even and not less than 2
    if (f_confOpts % has("RTTOV_dom_nstreams")) then
      call f_confOpts % get_or_die("RTTOV_dom_nstreams", self % rttov_opts % scatt % dom_nstreams)
    end if

    !< Convergence criterion for termination of DOM azimuthal loop
    if (f_confOpts % has("RTTOV_dom_accuracy")) then
      call f_confOpts % get_or_die("RTTOV_dom_accuracy", self % rttov_opts % scatt % dom_accuracy)
    end if

    !< DOM ignores levels below this optical depth:
    if (f_confOpts % has("RTTOV_dom_opdep_threshold")) then
      call f_confOpts % get_or_die("RTTOV_dom_opdep_threshold", self % rttov_opts % scatt % dom_opdep_threshold)
    end if

    !< Switch to enable input of O3 profile
    if (f_confOpts % has("RTTOV_ozone_data")) then
      call f_confOpts % get_or_die("RTTOV_ozone_data", self % rttov_opts % rt_all % o3_data)
    end if

    !< Switch to enable input of CO2 profile
    if (f_confOpts % has("RTTOV_co2_data")) then
      call f_confOpts % get_or_die("RTTOV_co2_data", self % rttov_opts % rt_all % co2_data)
    end if

    !< Switch to enable input of N2O profile
    if (f_confOpts % has("RTTOV_n2o_data")) then
      call f_confOpts % get_or_die("RTTOV_n2o_data", self % rttov_opts % rt_all % n2o_data)
    end if

    !< Switch to enable input of CO profile
    if (f_confOpts % has("RTTOV_co_data")) then
      call f_confOpts % get_or_die("RTTOV_co_data", self % rttov_opts % rt_all % co_data)
    end if

    !< Switch to enable input of CH4 profile
    if (f_confOpts % has("RTTOV_ch4_data")) then
      call f_confOpts % get_or_die("RTTOV_ch4_data", self % rttov_opts % rt_all % ch4_data)
    end if

    !< Switch to enable input of SO2 profile
    if (f_confOpts % has("RTTOV_so2_data")) then
      call f_confOpts % get_or_die("RTTOV_so2_data", self % rttov_opts % rt_all % so2_data)
    end if

    call rttov_print_opts( self % rttov_opts, &
                           lu = stderr )
  end subroutine ufo_rttov_set_options

  ! ------------------------------------------------------------------------------

  subroutine ufo_rttov_setup(self, f_confOpts)
    class(rttov_conf), intent(inout)      :: self
    type(fckit_configuration), intent(in) :: f_confOpts ! RTcontrol

    integer :: i_inst, rttov_errorstatus
    character(len=max_string) :: message

    include 'rttov_read_coefs.interface'

    rttov_errorstatus = 0

    if (.not. self%rttov_is_setup ) then

      ! --------------------------------------------------------------------------
      ! 1. Setup rttov options
      ! --------------------------------------------------------------------------
      call self % set_options(f_confOpts)

      ! --------------------------------------------------------------------------
      ! 2. Read coefficients
      ! --------------------------------------------------------------------------
      allocate(self % rttov_coef_array(self % nSensors))

      do i_inst = 1, self%nSensors

        call rttov_read_coefs(rttov_errorstatus,                                  & ! out
                              self % rttov_coef_array(i_inst),                    & ! inout
                              self % rttov_opts,                                  & ! in
                              instrument = self % instrument_triplet(1:3,i_inst), & ! in
                              path = trim(self % COEFFICIENT_PATH))                 ! in

        if (rttov_errorstatus /= errorstatus_success) then
          message = "fatal error reading coefficients: " // trim(self % coeffname(i_inst))
          call abor1_ftn(message)
        else
          message = "successfully read RT coefficients: " // trim(self % coeffname(i_inst))
          call oops_log%trace(message)
        end if

        if(self % rttov_opts % scatt % hydrometeors) then

          self % rttov_hydro_index_clw = &
            find_hydrotable_index(self % rttov_coef_array(i_inst), self % rttov_hydro_name_clw)
          self % rttov_hydro_index_ciw = &
            find_hydrotable_index(self % rttov_coef_array(i_inst), self % rttov_hydro_name_ciw)

          if( self % rttov_hydro_index_clw /= -1 .AND. self % rttov_hydro_index_ciw /= -1) THEN
            write(message,"(A,I0)") "Cloud Liquid Water hydrotable index: ", self % rttov_hydro_index_clw
            call oops_log%trace(message)
            write(message,"(A,I0)") "Cloud Ice Water hydrotable index: ", self % rttov_hydro_index_ciw
            call oops_log%trace(message)
          else
            message = "Error finding hydrometeor table index for CLW and/or CIW. Check names are correct: " // &
              trim(self % rttov_hydro_name_clw) // ", " // trim(self % rttov_hydro_name_ciw)
            call abor1_ftn(message)
          end if
        end if
      end do

      self % rttov_is_setup =.true.
    end if

    end subroutine ufo_rttov_setup

  ! ------------------------------------------------------------------------------
  !ufo_rttov_alloc is a wrapper for RTTOV12/13 allocation
  subroutine ufo_rttov_setup_rtprof(self,geovals,obss,conf,ob_info)

    use ufo_rttovonedvarcheck_ob_mod, only : ufo_rttovonedvarcheck_ob

    implicit none

    class(ufo_rttov_io), target,  intent(inout)             :: self
    type(ufo_geovals),            intent(in)                :: geovals
    type(c_ptr), value,           intent(in)                :: obss
    type(rttov_conf),             intent(inout)             :: conf
    type(ufo_rttovonedvarcheck_ob), optional, intent(inout) :: ob_info

    ! Local variables
    type(rttov_profile), pointer       :: profiles(:)
    type(ufo_geoval), pointer          :: geoval
    type(datetime), allocatable        :: date_temp(:)

    integer                            :: jspec, isensor, ivar, iprof, ilev
    integer                            :: nlevels
    integer                            :: nprofiles
    integer                            :: rttov_errorstatus
    character(MAXVARLEN)               :: ilevString
    character(MAXVARLEN)               :: varname
    character(len=max_string)          :: message

    real(kind_real), allocatable       :: TmpVar(:), windsp(:), p(:), ph(:), clw(:,:)
    real(kind_real)                    :: s2m_t(1), s2m_p(1)

    logical                            :: variable_present

    integer                            :: skinTIndexFromObsSpace
    integer                            :: ctpIndexFromObsSpace
    integer                            :: ecaIndexFromObsSpace
    integer                            :: clwIndexFromObsSpace

    integer                            :: top_level, bottom_level, stride
    integer                            :: level_1000hPa, level_950hpa
    real(kind_real)                    :: NewT

    real(kind_real), allocatable       :: t_temp(:), q_temp(:), clw_temp(:), ciw_temp(:), Qtotal(:), qsaturated(:)
    real(kind_real)                    :: scale_fac
    real(c_double)                     :: missing

    integer                            :: year, month, day, hour, minute, second

    integer, allocatable               :: sat_id(:), surf_temp(:)
    integer                            :: atlas_id, atlas_type

    include 'rttov_setup_emis_atlas.interface'

    missing = missing_value(missing)

    profiles => self % profiles
    self % tc_ozone_to_obsspace = .false.

    if(present(ob_info)) then
      self % nlocs_total = 1
    else
      self % nlocs_total = obsspace_get_nlocs(obss)
    end if
    if (self % nlocs_total == 0) return

    nprofiles = min(size(profiles), geovals%nlocs)

    allocate(self % sensor_index_array(nprofiles))
    self % sensor_index_array = -1

    ! Setup variables that need to be read from ObsSpace rather than GeoVaLs
    ! note emissivity is done via the `surface emissivity group` in the yaml
    skinTIndexFromObsSpace = 0 ! initialise
    ctpIndexFromObsSpace = 0 ! initialise
    ecaIndexFromObsSpace = 0 ! initialise
    clwIndexFromObsSpace = 0 ! initialise
    do ivar = 1, size(conf % variablesFromObsSpace)
      if (index(conf % variablesFromObsSpace(ivar), "skinTemperature") > 0) then
        skinTIndexFromObsSpace = ivar
      else if (index(conf % variablesFromObsSpace(ivar), "pressureAtTopOfCloud") > 0) then
        ctpIndexFromObsSpace = ivar
      else if (index(conf % variablesFromObsSpace(ivar), "cloudAmount") > 0) then
        ecaIndexFromObsSpace = ivar
      else if (index(conf % variablesFromObsSpace(ivar), "liquidWaterContent") > 0) then
        clwIndexFromObsSpace = ivar
      else
        message = "ERROR: " // trim(conf % variablesFromObsSpace(ivar)) // &
                  " not setup to be read from ObsSpace => Aborting"
        call fckit_exception % throw(message)
      end if
    end do

    ! store which sensor we will be using to process the observation.
    ! Primarily for choosing an RTTOV coefficient
    allocate(sat_id(nprofiles))
    if (present(ob_info)) then
      sat_id = ob_info % satellite_identifier
    else
      if (obsspace_has(obss, "MetaData", "satelliteIdentifier")) then
        call obsspace_get_db(obss, "MetaData", "satelliteIdentifier", sat_id)
      else
        self % sensor_index_array = 1
      end if
    end if

    do isensor = 1, size(conf % wmo_id)
      where(sat_id == conf % wmo_id(isensor))
        ! If conf%nsensors is 1 then sensor_idx will always be 1.
        self % sensor_index_array = min(isensor, conf%nsensors)
      end where
    end do

    if (allocated(sat_id)) deallocate(sat_id)

    if (present(ob_info)) then
      call datetime_to_yyyymmddhhmmss(ob_info % date, year, month, day, hour, minute, second)
      profiles(1) % date = [year, month, day]
      profiles(1) % time = [hour, minute, second]
    else
      if (obsspace_has(obss, "MetaData", "dateTime")) then
        allocate(date_temp(obsspace_get_nlocs(obss)))
        call obsspace_get_db(obss, "MetaData", "dateTime", date_temp)
        do iprof=1, nprofiles
          call datetime_to_yyyymmddhhmmss(date_temp(iprof), year, month, day, hour, minute, second)
          profiles(iprof) % date = [year, month, day]
          profiles(iprof) % time = [hour, minute, second]
        end do
        do iprof=1, nprofiles
          call datetime_delete(date_temp(iprof))
        end do
      else
        message = "Warning: Optional input Date/Time not in database"
        call oops_log%trace(message)
      end if
    end if

    if (conf % use_emissivity_atlas) then
      if (.not. conf % rttov_emissivity_atlas % init) then
        select case (trim(conf % emissivity_atlas_name))
        case ("CAMEL")
          atlas_id = camel_atlas_id
          atlas_type = atlas_type_ir
       case ("CAMELClim")
          atlas_id = camel_clim_atlas_id
          atlas_type = atlas_type_ir
       case ("UWIREMIS")
          atlas_id = uwiremis_atlas_id
          atlas_type = atlas_type_ir
       case ("TELSEM2")
          atlas_id = telsem2_atlas_id
          atlas_type = atlas_type_mw
       case ("CNRM")
          atlas_id = cnrm_mw_atlas_id
          atlas_type = atlas_type_mw
       case default
          write(message,*) "Unsupported atlas type. Aborting..."
          call abor1_ftn(message)
       end select

       write(message,*) "Setting up ", trim(conf % emissivity_atlas_name), " emissivity atlas for month ", profiles(1) % date(2)
       call oops_log%trace(message)
       call rttov_setup_emis_atlas (               &
            rttov_errorstatus,                   & ! in
            conf % rttov_opts,                   & ! in
            profiles(1) % date(2),               & ! in
            atlas_type,                          & ! in
            conf % rttov_emissivity_atlas,       & ! inout
            atlas_id = atlas_id,                 & ! in
            path = trim(conf % emissivity_atlas_path), & ! in
            coefs = conf % rttov_coef_array(1))    ! in
       end if
    end if

    nlevels = size(profiles(1)%p)

    ! Assume that the pressure profile coming from the geovals is increasing in pressure (ToA->surface)...
    top_level = 1
    bottom_level = nlevels
    stride=1

    ! Get pressure levels and check they're up the right way (deprecated)
    if (ufo_vars_getindex(geovals%variables, var_prs) > 0) then
      call ufo_geovals_get_var(geovals, var_prs, geoval)

      allocate(p(nlevels))
      do iprof = 1, nprofiles
        p = geoval%vals(geoval%nval-nlevels+1:geoval%nval, iprof) * Pa_to_hPa ! for RTTOV
        if (iprof == 1) then
          if (p(1) > p(2)) then ! ...but be ready to switch. Assume if one profile is 'upside-down' then they all are
            top_level = nlevels
            bottom_level = 1
            stride = -1
          end if
        end if
        profiles(iprof)%p(top_level:bottom_level:stride) = p(:)
      end do
      deallocate(p)
    end if

    if (ufo_vars_getindex(geovals%variables, var_prsi) > 0 ) then
      call ufo_geovals_get_var(geovals, var_prsi, geoval)
      allocate(ph(nlevels+1))
      do iprof = 1, nprofiles
        ph = geoval%vals(geoval%nval-(nlevels+1)+1:geoval%nval, iprof) * Pa_to_hPa
        if (ph(1) > ph(2)) then !upside-down
          profiles(iprof) % p_half(top_level+1:bottom_level:stride) = ph(:)
        else
          profiles(iprof) % p_half(top_level:bottom_level+1:stride) = ph(:)
        end if
        if( conf % debug) then
          write(*,*) "profiles(iprof) % p_half(1): ", profiles(1) % p_half(1), RTTOV_ToA
        end if
        profiles(iprof) % p_half(1) = RTTOV_ToA ! hard-code top of atmosphere 0.0001 hPa

      end do
      deallocate(ph)
    end if

! Get temperature
    varname = var_ts
    call ufo_geovals_get_var(geovals, varname, geoval)

    do iprof = 1, nprofiles
      profiles(iprof)%t(top_level:bottom_level:stride) = geoval%vals(:, iprof) ! K
    end do

! Get absorbers
    if (conf % RTTOV_GasUnitConv) then
      !gas_units = 0 is ppmv dry. Conversion will be done prior to use by RTTOV. Currently only scalar conversion performed.
      !this matches satrad conversion
      profiles(1:nprofiles)%gas_units = gas_unit_ppmvdry
    else
      !gas_units = 1 is kg/kg moist. Conversion will be done internally by RTTOV
      profiles(1:nprofiles)%gas_units = gas_unit_kg_per_kg
    end if

    do jspec = 1, conf%ngas

      scale_fac = conf%scale_fac(conf%absorber_id(jspec))

      select case (conf%Absorbers(jspec))
      case (var_mixr) ! mixr assumed to be in g/kg
        call ufo_geovals_get_var(geovals, conf%Absorbers(jspec), geoval)
        do iprof = 1, nProfiles
          profiles(iprof)%q(top_level:bottom_level:stride) = geoval%vals(:, iprof) * scale_fac * g_to_kg
        end do
      case (var_q)
        call ufo_geovals_get_var(geovals, conf%Absorbers(jspec), geoval)
        do iprof = 1, nProfiles
          profiles(iprof)%q(top_level:bottom_level:stride) = geoval%vals(:, iprof) * scale_fac
        end do
      case (var_oz)
        if (associated(profiles(1)%o3)) then
          if (.not. allocated(self % tc_ozone)) then
            allocate(self % tc_ozone(nprofiles))
            self % tc_ozone = missing
          end if
          if (conf % RTTOV_scale_ref_ozone) then
            ! scale ozone by determining TCOzone based on empirically derived coefficients
            ! and 70 hPa temperature.
            ! self % tc_ozone populated in calculate_tc_ozone and used in scale_ozone
            if(present(ob_info)) then
              if(any(ob_info % background_ozone == missing)) then
                call self % calculate_tc_ozone(obss)
                call self % scale_ozone(conf)
                ob_info % background_ozone = self % profiles(1) % o3
              else
                self % profiles(1) % o3 = ob_info % background_ozone
              end if
            else ! ob_info not present
              call self % calculate_tc_ozone(obss)
              call self % scale_ozone(conf)
            end if
          else
            call ufo_geovals_get_var(geovals, conf%Absorbers(jspec), geoval)
            do iprof = 1, nProfiles
              profiles(iprof)%o3(top_level:bottom_level:stride) = geoval%vals(:, iprof) * scale_fac
            end do
            call self % calculate_tc_ozone(obss)
          end if

          ! Written to MetaData/ozoneTotal by save_tc_ozone, which must be called on all tasks
          if(.not. present(ob_info)) self % tc_ozone_to_obsspace = .true.
        end if
      case (var_co2)
        if (associated(profiles(1)%co2)) then
          call ufo_geovals_get_var(geovals, conf%Absorbers(jspec), geoval)
          do iprof = 1, nProfiles
            profiles(iprof)%co2(top_level:bottom_level:stride) = geoval%vals(:, iprof) * scale_fac
          end do
        end if
      case (var_clw)
        call ufo_geovals_get_var(geovals, conf%Absorbers(jspec), geoval)
        if (conf % do_mw_scatt) then
          do iprof = 1, nProfiles
            profiles(iprof) % hydro(conf % rttov_hydro_index_clw, top_level:bottom_level:stride) = geoval%vals(:, iprof)
          end do
        else if (conf % rttov_opts % clw_absorption % clw_data) then
          if (associated(profiles(1)%clw)) then
            do iprof = 1, nProfiles
              profiles(iprof) % clw(top_level:bottom_level:stride) = geoval%vals(:, iprof)
            end do
          end if
        end if
      case (var_cli)
        call ufo_geovals_get_var(geovals, conf%Absorbers(jspec), geoval)
        if (conf % do_mw_scatt) then
          do iprof = 1, nProfiles
            profiles(iprof) % hydro(conf % rttov_hydro_index_ciw, top_level:bottom_level:stride) = geoval%vals(:, iprof)
          end do
        end if
      case default
        message = "ERROR: " // trim(conf%Absorbers(jspec)) // &
                  " not setup to be read from GeoVaLs => Aborting"
        call abor1_ftn(message)
      end select

    end do

! Get near-surface variables

    varname = var_ps
    if (ufo_vars_getindex(geovals%variables, varname) > 0) then
      call ufo_geovals_get_var(geovals, varname, geoval)
      do iprof = 1, nprofiles
        profiles(iprof)%p_half(nlevels+1) = geoval%vals(1,iprof) * Pa_to_hPa
      end do
    end if

    varname = var_sfc_t2m ! 2m temperature
    if (ufo_vars_getindex(geovals%variables, varname) > 0) then
      call ufo_geovals_get_var(geovals, varname, geoval)
      do iprof = 1, nprofiles
        profiles(iprof) % near_surface(1) % t2m = geoval%vals(1,iprof)
      end do
    else
      message = "No near-surface temperature. Using bottom temperature level"
      call oops_log%trace(message)
      do iprof = 1, nprofiles
        profiles(iprof) % near_surface(1) % t2m = profiles(iprof)%t(nlevels)
      end do
    end if

    varname = var_sfc_q2m ! 2m specific humidity
    if (ufo_vars_getindex(geovals%variables, varname) > 0) then
      call ufo_geovals_get_var(geovals, varname, geoval) ! lfric
      do iprof = 1, nprofiles
        profiles(iprof)%near_surface(1) % q2m = geoval%vals(1,iprof) * conf%scale_fac(gas_id_watervapour)
      end do
    else
      message = "No near-surface specific humidity. Using bottom q level"
      call oops_log%trace(message)

      do iprof = 1, nprofiles
        profiles(iprof)%near_surface(1) % q2m = profiles(iprof)%q(nlevels) * conf%scale_fac(gas_id_watervapour)
      end do
    end if

    varname = var_sfc_u10 ! Eastward-wind in m/s
    if (ufo_vars_getindex(geovals%variables, varname) > 0) then
      call ufo_geovals_get_var(geovals, varname, geoval)
      do iprof = 1, nprofiles
        profiles(iprof)%near_surface(1) % wind_u10m = geoval%vals(1,iprof)
      end do

      !assume if eastward then northward too

      varname = var_sfc_v10 ! Northward-wind in m/s
      call ufo_geovals_get_var(geovals, varname, geoval)
      do iprof = 1, nprofiles
        profiles(iprof)%near_surface(1) % wind_v10m = geoval%vals(1,iprof)
      end do
    else !! use windspeed and direction instead
      allocate(windsp(nprofiles))
      call ufo_geovals_get_var(geovals, var_sfc_wspeed, geoval)

      windsp(1:nprofiles) = geoval%vals(1,1:nprofiles)

      call ufo_geovals_get_var(geovals, var_sfc_wdir, geoval)

      ! wdir (wind_to_direction_at_10m) is the azimuth the wind blows toward, clockwise from north
      ! (the convention produced by uv_to_wdir and consumed by CRTM)
      do iprof = 1, nprofiles
        profiles(iprof)%near_surface(1) % wind_u10m = windsp(iprof) * sin(geoval%vals(1, iprof) * deg2rad)
        profiles(iprof)%near_surface(1) % wind_v10m = windsp(iprof) * cos(geoval%vals(1, iprof) * deg2rad)
      end do
      deallocate(windsp)
    end if

    allocate(TmpVar(self % nlocs_total))

    ! Get Skin (surface) temperature (K)
    if (skinTIndexFromObsSpace > 0) then
        allocate (t_temp(nprofiles))
        call get_from_obsspace(conf % variablesFromObsSpace(skinTIndexFromObsSpace), &
                               obss, t_temp)
      do iprof = 1, nprofiles
        profiles(iprof) % skin(1) % t = t_temp(iprof)
      end do
      deallocate(t_temp)
    else
      varname = var_sfc_tskin
      call ufo_geovals_get_var(geovals, varname, geoval)

      do iprof = 1, nprofiles
        profiles(iprof) % skin(1) % t = geoval%vals(1,iprof)
      end do

    end if

    ! Setup cloud values
    ! pressure at the top of cloud - ctp
    ! pressureAtTopOfCloud is stored in the ObsSpace in Pa conversion needed as
    ! rttov needs hPa.
    if (ctpIndexFromObsSpace > 0) then
      call get_from_obsspace(conf % variablesFromObsSpace(ctpIndexFromObsSpace), &
                             obss, profiles(1:nprofiles) % ctp)
      profiles(1:nprofiles) % ctp = profiles(1:nprofiles) % ctp * pa_to_hpa
    else
      profiles(1:nprofiles) % ctp = 850.0_kind_real
    end if

    ! Ensure cloud top pressure is no greater than the surface pressure
    do iprof = 1, size(profiles)
      if (profiles(iprof) % ctp > profiles(iprof) % p_half(nlevels + 1)) then
        profiles(iprof) % ctp = profiles(iprof) % p_half(nlevels + 1)
      end if
    end do

    ! cloudAmount - eca
    if (ecaIndexFromObsSpace > 0) then
      call get_from_obsspace(conf % variablesFromObsSpace(ecaIndexFromObsSpace), &
                             obss, profiles(1:nprofiles) % cfraction)
    else
      profiles(1:nprofiles) % cfraction = zero
    end if

    ! liquidWaterContent - clw - first draft
    if (clwIndexFromObsSpace > 0) then
      allocate(clw(nprofiles, nlevels))
      ! read in level by level
      do ilev = 1, nlevels
        write(ilevString, "(I0)") ilev
        varname = trim(conf % variablesFromObsSpace(clwIndexFromObsSpace)) // "/lev" // trim(ilevString)
        call get_from_obsspace(trim(varname), obss, clw(:,ilev))
      end do
      do iprof = 1, nprofiles
        profiles(iprof) % clw(:) = clw(iprof,:)
      end do
      deallocate(clw)
    end if

   if (conf % do_mw_scatt) then

     ! The input cloud concentrations must be the layer grid-box-average
     ! concentration (as opposed to the concentration within the cloudy fraction of each layer)
     call ufo_geovals_get_var(geovals, var_cldfrac_vol, geoval)
     do iprof = 1, nprofiles
       profiles(iprof) % hydro_frac(1, top_level:bottom_level:stride) = &
         geoval%vals(:, iprof)
     end do
   end if

! ---------------------------
! SatRad profile manipulation
! ---------------------------

    if(conf % SatRad_compatibility) then
      allocate(self % q_profile_reset(nProfiles, nlevels))
      self % q_profile_reset(:, :) = .false.
      allocate(self % clw_profile_reset(nProfiles, nlevels))
      self % clw_profile_reset(:, :) = .false.
      allocate(self % ciw_profile_reset(nProfiles, nlevels))
      self % ciw_profile_reset(:, :) = .false.

      do iprof = 1, nProfiles
        ! -----------------------------------------------
        ! Make sure q does not exceed saturation
        ! -----------------------------------------------
        if(conf % BoundQToSaturation) then
          allocate(qsaturated(nlevels))
          if (conf % UseRHwaterForQC) then
            call Ops_QsatWat (qsaturated(:),    & ! out
                              profiles(iprof) % t(:),  & ! in
                              profiles(iprof) % p(:) / Pa_to_hPa, & ! in convert hPa to Pa
                              nlevels)           ! in
          else
            call Ops_Qsat (qsaturated(:),    & ! out
                           profiles(iprof) % t(:),  & ! in
                           profiles(iprof) % p(:) / Pa_to_hPa, & ! in convert hPa to Pa
                           nlevels)           ! in
          end if

          qsaturated = qsaturated * conf%scale_fac(gas_id_watervapour)

          !qsaturated is assumed to be in kg/kg
          where (profiles(iprof)%q > qsaturated)
            profiles(iprof)%q = qsaturated
          end where
          deallocate(qsaturated)

          ! -----------------------------------------------
          ! Make sure q2m does not exceed saturation
          ! -----------------------------------------------
          allocate(qsaturated(1))
          s2m_t(1) = profiles(iprof) % near_surface(1) % t2m
          s2m_p(1) = profiles(iprof) % p_half(nlevels + 1) / Pa_to_hPa
          if (conf % UseRHwaterForQC) then
            call Ops_QsatWat (qsaturated(1:1),  & ! out
                              s2m_t(1:1), & ! in
                              s2m_p(1:1), & ! in
                              1)            ! in
          else
            call Ops_Qsat (qsaturated(1:1),  & ! out
                           s2m_t(1:1), & ! in
                           s2m_p(1:1), & ! in
                           1)            ! in
          end if

          qsaturated(1) = qsaturated(1) * conf%scale_fac(gas_id_watervapour)

          if (profiles(iprof) % near_surface(1) % q2m > qsaturated(1)) then
            profiles(iprof) % near_surface(1) % q2m = qsaturated(1)
          end if
          deallocate(qsaturated)
        end if

        if(conf % UseMinimumQ) then
          ! Constrain small values to min_q for q profile
          do ilev = 1, nlevels
            if (profiles(iprof) % q(ilev) < min_q * conf % scale_fac(gas_id_watervapour)) then
              profiles(iprof) % q(ilev) = min_q * conf%scale_fac(gas_id_watervapour)
              self % q_profile_reset(iprof, ilev) = .true.
            end if
          end do

          ! Constrain small values to min_q for surface q
          if(profiles(iprof) % near_surface(1) % q2m < min_q * conf%scale_fac(gas_id_watervapour)) then
             profiles(iprof) % near_surface(1) % q2m = min_q * conf%scale_fac(gas_id_watervapour)
          end if
        end if

        if(conf % UseMinimumClw) then
          if (conf % do_mw_scatt) then
            ! Constrain small values to min_clw for clw profile
            do ilev = 1, nlevels
              if (profiles(iprof) % hydro(conf % rttov_hydro_index_clw,ilev) < min_clw) then
                profiles(iprof) % hydro(conf % rttov_hydro_index_clw,ilev) = min_clw
                self % clw_profile_reset(iprof, ilev) = .true.
              end if
            end do
          else if (conf % rttov_opts % clw_absorption % clw_data) then
            ! Constrain small values to min_clw for clw profile
            if (associated(profiles(1)%clw)) then
              do ilev = 1, nlevels
                if (profiles(iprof) % clw(ilev) < min_clw) then
                  profiles(iprof) % clw(ilev) = min_clw
                  self % clw_profile_reset(iprof, ilev) = .true.
                end if
              end do
            end if
          end if
        end if

        if(conf % UseMinimumCiw .and. conf % do_mw_scatt) then
          ! Cloud Ice Water only supported for MW scattering
          ! Constrain small values to min_ciw for totalice profile
          do ilev = 1, nlevels
            if (profiles(iprof) % hydro(conf % rttov_hydro_index_ciw,ilev) < min_ciw) then
              profiles(iprof) % hydro(conf % rttov_hydro_index_ciw,ilev) = min_ciw
              self % ciw_profile_reset(iprof, ilev) = .true.
            end if
          end do
        end if

        if(conf % MWScattZeroJacPress > 0.0 .and. conf % do_mw_scatt) then
          ! set cloud jacobians to zero above MWScattZeroJacPress
          do ilev = 1, nlevels
            if (profiles(iprof) % p(ilev) < conf % MWScattZeroJacPress) then
              self % clw_profile_reset(iprof, ilev) = .true.
              self % ciw_profile_reset(iprof, ilev) = .true.
            end if
          end do
        end if

      end do
    end if

    if (.not. allocated(self % ciw)) allocate(self % ciw(nlevels,nprofiles))

    if(conf % SplitQtotal) then
      allocate(Qtotal(nlevels), q_temp(nlevels), clw_temp(nlevels), ciw_temp(nlevels))
      do iprof = 1, nprofiles

        Qtotal(:) = profiles(iprof) % q(:) / conf%scale_fac(gas_id_watervapour) ! kg/kg
        Qtotal(:) = max(Qtotal(:), min_q)

        if (conf % do_mw_scatt) then
            Qtotal(:) = Qtotal(:) + &
                        profiles(iprof) % hydro(conf % rttov_hydro_index_clw, :) + &
                        profiles(iprof) % hydro(conf % rttov_hydro_index_ciw, :)

        else if (conf % rttov_opts % clw_absorption % clw_data) then
          if (associated(profiles(iprof) % clw)) then
            Qtotal(:) = Qtotal(:) + profiles(iprof) % clw(:)
          end if
        end if

        ! generate first guess cloud and q based on the qtotal physics
        call Ops_SatRad_Qsplit (1,                     & ! in
          profiles(iprof) % p(:) / Pa_to_hPa,          & ! in convert hPa to Pa
          profiles(iprof) % t(:),                      & ! in
          Qtotal(:),                                   & ! in
          q_temp(:),                                   & ! out
          clw_temp(:),                                 & ! out
          ciw_temp(:),                                 & ! out
          UseQtSplitRain = conf % UseQtSplitRain)

        ! store the profile
        profiles(iprof) % q(:) = q_temp(:) * conf%scale_fac(gas_id_watervapour)

        if (conf % do_mw_scatt) then
          profiles(iprof) % hydro(conf % rttov_hydro_index_clw, :) = clw_temp(:)
          profiles(iprof) % hydro(conf % rttov_hydro_index_ciw, :) = ciw_temp(:)
        else if (conf % rttov_opts % clw_absorption % clw_data) then
          if (associated(profiles(iprof) % clw)) then
            profiles(iprof) % clw(:) = clw_temp(:)
          end if
        end if

        self % ciw(:,iprof) = ciw_temp(:)

      end do

      deallocate(Qtotal, q_temp, clw_temp, ciw_temp)

    else
      ! ensure ciw is available to output in the RTTOV interface
      if (conf % do_mw_scatt) then
        do iprof = 1, nprofiles
          self % ciw(:,iprof) = profiles(iprof) % hydro(conf % rttov_hydro_index_ciw, :)
        end do
      end if
    end if

! Set geometry for RTTOV calculation, either from the supplied ob info (1dvar) or the obsspace db
    if(present(ob_info)) then

      profiles(1) % elevation = ob_info % elevation / 1000.0 ! m -> km
      profiles(1) % latitude = ob_info % latitude
      profiles(1) % longitude = ob_info % longitude
      if (ob_info % retrievecloud) then
        profiles(1) % ctp = ob_info % cloudtopp
        profiles(1) % cfraction = ob_info % cloudfrac
      end if

      nprofiles = 1
      nlevels = size(profiles(1) % p)

      profiles(1) % zenangle    = abs(ob_info % sensor_zenith_angle)
      profiles(1) % azangle     = ob_info % sensor_azimuth_angle
      profiles(1) % sunzenangle = ob_info % solar_zenith_angle
      profiles(1) % sunazangle  = ob_info % solar_azimuth_angle

      profiles(1) % skin(1) % surftype = ob_info % surface_type

    else

!Set RT profile elevation (ob has priority, otherwise model height from geoval)
      if (obsspace_has(obss, "MetaData", "heightOfSurface")) then
        call obsspace_get_db(obss, "MetaData", "heightOfSurface", TmpVar)
        profiles(1:nprofiles)%elevation = TmpVar(1:nprofiles) * m_to_km !for RTTOV
        message = "Using MetaData/surface_height for profile elevation"
      else if (ufo_vars_getindex(geovals%variables, "height_above_mean_sea_level_at_surface") > 0) then
        call ufo_geovals_get_var(geovals, "height_above_mean_sea_level_at_surface", geoval)
        profiles(1:nprofiles)%elevation = geoval%vals(1, 1:nprofiles) * m_to_km
        message = "Using surf_altitude from GeoVaLs for profile elevation"
      else
        message = "MetaData elevation not in database"
      end if
      call oops_log%trace(message)

      if (allocated(TmpVar)) deallocate(TmpVar)

!lat/lon
      variable_present = obsspace_has(obss, "MetaData", "latitude")
      if (variable_present) then
        call obsspace_get_db(obss, "MetaData", "latitude", profiles(1:nprofiles)%latitude)
      else
        message = "Warning: Optional input MetaData/latitude not in database: setting to zero for RTTOV"
        call oops_log%trace(message)
        profiles(1:nprofiles)%latitude = zero
      end if

      variable_present = obsspace_has(obss, "MetaData", "longitude")
      if (variable_present) then
        call obsspace_get_db(obss, "MetaData", "longitude", profiles(1:nprofiles)%longitude)
      else
        message = "MetaData longitude not in database: check implicit filtering"
        call oops_log%trace(message)
      end if

!Set RTTOV viewing geometry

      ! sensor zenith - RTTOV convention 0-max (coef dependent). Nadir = 0 deg
      variable_present = obsspace_has(obss, "MetaData", "sensorZenithAngle")
      if (variable_present) then
        call obsspace_get_db(obss, "MetaData", "sensorZenithAngle", profiles(1:nprofiles)%zenangle)
        ! Some data streams (e.g. GSI/ncdiag-derived files) sign the zenith
        ! angle by scan side; RTTOV requires a magnitude and rejects negative
        ! values in rttov_check_profiles. The scan-side information belongs to
        ! sensorViewAngle/azimuth, so taking the absolute value here is lossless
        ! (and a no-op for data that is already non-negative).
        profiles(1:nprofiles)%zenangle = abs(profiles(1:nprofiles)%zenangle)
      else
        message = "ERROR: Mandatory input MetaData/sensorZenithAngle not in database. Aborting..."
        call abor1_ftn(message)
      end if

      ! sensor azimuth - convention is 0-360 deg. E=+90
      variable_present = obsspace_has(obss, "MetaData", "sensorAzimuthAngle")
      if (variable_present) then
        call obsspace_get_db(obss, "MetaData", "sensorAzimuthAngle", profiles(1:nprofiles)%azangle)
      else
        message = "Warning: Optional input MetaData/sensorAzimuthAngle not in database: setting to zero for RTTOV"
        call oops_log%trace(message)
        profiles(1:nprofiles)%azangle = zero
      end if

      ! solar zenith
      variable_present = obsspace_has(obss, "MetaData", "solarZenithAngle")
      if (variable_present) then
        call obsspace_get_db(obss, "MetaData", "solarZenithAngle", profiles(1:nprofiles)%sunzenangle)
      else
        message = "Warning: Optional input MetaData/solarZenithAngle not in database: setting to zero"
        call oops_log%trace(message)
        profiles(1:nprofiles)%sunzenangle = zero
      end if

      ! solar azimuth
      variable_present = obsspace_has(obss, "MetaData", "solarAzimuthAngle")
      if (variable_present) then
        call obsspace_get_db(obss, "MetaData", "solarAzimuthAngle", profiles(1:nprofiles)%sunazangle)
      else
        message = "Warning: Optional input MetaData/solarAzimuthAngle not in database: setting to zero for RTTOV"
        call oops_log%trace(message)
        profiles(1:nprofiles)%sunazangle = zero
      end if

      ! RTTOV surface type
      variable_present = obsspace_has(obss, "MetaData", var_surf_type_rttov)
      if (variable_present) then
        allocate (surf_temp(nprofiles))
        call obsspace_get_db(obss, "MetaData", var_surf_type_rttov, surf_temp)
        do iprof = 1, nprofiles
          profiles(iprof) % skin(1) % surftype = surf_temp(iprof)
        end do
        deallocate (surf_temp)
      else
        message = "ERROR: Mandatory input MetaData/surfaceQualifier not in database. Aborting..."
        call abor1_ftn(message)
      end if
    end if

    ! Setup array which details profiles that will have detailed diagnostics printed
    allocate(self % print_profile(nprofiles))
    self % print_profile(:) = .false.
    do iprof = 1, nprofiles
      if( any(conf % inspect == iprof) ) self % print_profile(iprof) = .true.
      if( size(conf % inspectlatlonbox) == 4 ) then
        if (profiles(iprof) % latitude  > conf % inspectlatlonbox(1) .and. &
            profiles(iprof) % latitude  < conf % inspectlatlonbox(2) .and. &
            profiles(iprof) % longitude > conf % inspectlatlonbox(3) .and. &
            profiles(iprof) % longitude < conf % inspectlatlonbox(4)) then
          self % print_profile(iprof) = .true.
        end if
      end if
    end do

  end subroutine ufo_rttov_setup_rtprof

  subroutine ufo_rttov_check_rtprof(self, conf, iprof, errorstatus)
    implicit none

    class(ufo_rttov_io), target,  intent(inout) :: self
    type(rttov_conf),             intent(in)    :: conf
    integer,                      intent(in)    :: iprof
    integer,                      intent(out)   :: errorstatus

    character(10)             :: prof_str
    character(len=max_string) :: message
    integer                   :: sensor_idx

    include 'rttov_print_profile.interface'
    include 'rttov_user_check_profile.interface'

    sensor_idx = self % sensor_index_array(iprof)

    errorstatus = errorstatus_success

    if (sensor_idx < 1) then

      errorstatus = errorstatus_fatal
      write(message, "(A,I4,A,I4,A)") &
      "Bad sensor index (", sensor_idx, ") for profile ", iprof, &
      " which will not be processed and no further checking will be performed"
      call oops_log%trace(message)
    else
      if(conf % RTTOV_profile_checkinput) then
        call rttov_user_check_profile( errorstatus,                         &
                                       conf % rttov_opts,                   &
                                       conf % rttov_coef_array(sensor_idx), &
                                       self % profiles(iprof) )

        if (self % profiles(iprof) % ctp < zero .or. &
            self % profiles(iprof) % ctp > maxval(self % profiles(iprof) % p_half(:))) then

          errorstatus = errorstatus_fatal
          write(message, "(A,I0,A)") "Cloud top pressure is out of bounds for profile ", iprof, &
                                     " which will not be processed"
          call oops_log%trace(message)
        end if

        ! print erroneous profile to stderr
        if(errorstatus /= errorstatus_success .and. conf % debug) then
          write(prof_str,"(I0)") iprof
          self % profiles(iprof) % id = prof_str
          call rttov_print_profile( self % profiles(iprof), &
                                    lu = stderr )
          write(message, "(A,I0)") "Error in profile ", iprof
          call oops_log%trace(message)
        end if

        if ((conf % rttov_coef_array(sensor_idx) % coef % sensor_type == sensor_id_mw) .and. &
            (self % profiles(iprof) % azangle < zero .or. &
             self % profiles(iprof) % azangle > 360.0_kind_real)) then
          errorstatus = errorstatus_fatal
          write(message, "(A,I0,A)") "Bad azimuth angle which is required for MW sensors ", &
                                     iprof, " which will not be processed"
          call oops_log%trace(message)
        end if

        if (self % profiles(iprof) % longitude < -180.0_kind_real .or. &
          self % profiles(iprof) % longitude > 360.0_kind_real) then
          errorstatus = errorstatus_fatal
          write(message, "(A,I0,A)") "Bad longitude when using emissivity atlas for profile ", iprof, &
                                     " which will not be processed"
          call oops_log%trace(message)
        end if
      end if
    end if

    end subroutine ufo_rttov_check_rtprof

  subroutine ufo_rttov_print_rtprof(self, conf, iprof)
    implicit none

    class(ufo_rttov_io), target,  intent(inout) :: self
    type(rttov_conf),             intent(in)    :: conf
    integer,                      intent(in)    :: iprof

    character(10) :: prof_str

    include 'rttov_print_profile.interface'

    write(*,*) "profile ", iprof
    write(prof_str,"(i0)") iprof
    self % profiles(iprof) % id = prof_str

    call rttov_print_profile( self % profiles(iprof), &
                              lu = stdout )

  end subroutine ufo_rttov_print_rtprof

  !ufo_rttov_alloc is a wrapper for RTTOV 14 allocation
  subroutine ufo_rttov_alloc_direct(self, errorstatus, conf, nprofiles, nchannels, nlevels, init, asw)
    implicit none

    class(ufo_rttov_io), target, intent(inout) :: self
    type(rttov_conf),    intent(in)    :: conf

    integer,             intent(out)   :: errorstatus ! Return error status of RTTOV subroutine calls
    logical,             intent(in)    :: asw ! allocate switch: .true. to allocate, .false. to deallocate
    logical, optional,   intent(in)    :: init ! initialise, default yes
    integer ,            intent(in)    :: nchannels
    integer ,            intent(in)    :: nprofiles
    integer ,            intent(in)    :: nlevels

    logical                            :: init1
    character(len=max_string)          :: message
    integer, parameter                 :: nsurfaces = 1

    include 'rttov_alloc_direct.interface'

    if (present(init)) then
      init1 = init
    else
      init1 = .true.
    end if

    ! Allocate structures for rttov_direct
    !profiles are already allocated
    call rttov_alloc_direct( errorstatus,                        &
                             asw,                                &
                             nchannels,                          &
                             nprofiles,                          &
                             nlevels+1,                          &
                             nsurfaces,                          &
                             conf % rttov_opts,                  &
                             conf % rttov_coef_array(1),         &
                             transmission = self % transmission, &
                             radiance = self % radiance,         &
                             emis_refl = self % emissivity,      &
                             init = init1 )

    if (errorstatus /= errorstatus_success) then
      write(message,"(A, I6)") "after rttov_alloc_direct error = ", errorstatus
      call abor1_ftn(message)
    end if

    if(asw) then
      ! Initialise emissivity so that if emissivity is not set then it is an error
      self % emissivity(1) % calc_emis = .false.
      self % emissivity(1) % emis_in = -one
      self % emissivity(1) % emis_out = -one
    else
      if (allocated(self % ciw))                      deallocate(self % ciw)
      if (allocated(self % tc_ozone))                 deallocate(self % tc_ozone)
      if (allocated(self % q_profile_reset))          deallocate(self % q_profile_reset)
      if (allocated(self % clw_profile_reset))        deallocate(self % clw_profile_reset)
      if (allocated(self % ciw_profile_reset))        deallocate(self % ciw_profile_reset)
      if (allocated(self % print_profile))            deallocate(self % print_profile)
    end if

  end subroutine ufo_rttov_alloc_direct

  subroutine ufo_rttov_alloc_k(self, errorstatus, conf, nprofiles, nchannels, nlevels, init, asw)
    implicit none

    class(ufo_rttov_io), target, intent(inout) :: self
    type(rttov_conf),    intent(in)    :: conf

    integer,             intent(out)   :: errorstatus ! Return error status of RTTOV subroutine calls
    logical,             intent(in)    :: asw ! allocate switch: .true. to allocate, .false. to deallocate
    logical, optional,   intent(in)    :: init ! initialise, default yes
    integer ,            intent(in)    :: nchannels
    integer ,            intent(in)    :: nprofiles
    integer ,            intent(in)    :: nlevels

    character(len=max_string)          :: message
    logical                            :: init1
    integer, parameter                 :: nsurfaces = 1

    include 'rttov_alloc_k.interface'

    if (present(init)) then
      init1 = init
    else
      init1 = .true.
    end if

    call rttov_alloc_k( errorstatus,                            &
                        asw,                                    &
                        nchannels,                              &
                        nprofiles,                              &
                        nlevels+1,                              &
                        nsurfaces,                              &
                        opts = conf % rttov_opts,               &
                        coefs = conf % rttov_coef_array(1),     &
                        transmission_k = self % transmission_k, &
                        radiance_k = self % radiance_k,         &
                        emis_refl_k = self % emissivity_k,      &
                        init = init1 )

      if (errorstatus /= errorstatus_success) then
        write(message,"(A, I6)") "after rttov_alloc_k error = ", errorstatus
        call abor1_ftn(message)
      end if

      if (asw) then
        ! Inintialize the K-matrix INPUT so that the results are dTb/dx
        self % radiance_k % bt(:) = one
        self % radiance_k % total(:) = one
      end if

      if (errorstatus /= errorstatus_success) then
        write(message,"(A, I6)") "after rttov_alloc_k error = ", errorstatus
        call abor1_ftn(message)
      end if

  end subroutine ufo_rttov_alloc_k

  subroutine ufo_rttov_alloc_profiles(self, errorstatus, conf, nprofiles, nlevels, init, asw)
    implicit none

    class(ufo_rttov_io), target, intent(inout) :: self
    type(rttov_conf),    intent(in)    :: conf

    integer,             intent(out)   :: errorstatus ! Return error status of RTTOV subroutine calls
    logical,             intent(in)    :: asw ! allocate switch: .true. to allocate, .false. to deallocate
    logical, optional,   intent(in)    :: init ! initialise, default yes
    integer ,            intent(in)    :: nprofiles
    integer ,            intent(in)    :: nlevels
    integer                            :: iprof

    character(len=max_string)          :: message
    logical                            :: init1

    integer, parameter                 :: nsurfaces = 1 ! This is hard-coded to 1 until the full capability to
                                                        ! handle multiple surfaces is added to the interface

    include 'rttov_alloc_profiles.interface'

    if (present(init)) then
      init1 = init
    else
      init1 = .true.
    end if

    if (asw) allocate (self % profiles(nprofiles))

    ! Allocate structures for rttov_direct
    call rttov_alloc_profiles( errorstatus,                        &
                               asw,                                &
                               self % profiles,                    &
                               nlevels+1,                          &
                               nsurfaces,                          &
                               conf % rttov_opts,                  &
                               coefs = conf % rttov_coef_array(1), &
                               init = init1 )
    if (errorstatus /= errorstatus_success) then
      write(message,"(A, I6)") "after rttov_alloc_profiles error = ", errorstatus
      call abor1_ftn(message)
    end if

    if (asw) then
      do iprof = 1, nprofiles
        self % profiles(iprof) % skin(1) % watertype = watertype_ocean_water
        self % profiles(iprof) % near_surface(1) % wind_fetch = 100000.0_kind_real ! wind fetch (m) taken
                                                                                   ! from users guide
        self % profiles(iprof) % skin(1) % salinity = 35.0_kind_real

      !Default fastem parameters
        self % profiles(iprof) % skin(1) % fastem = [3.0_kind_real,  &
                                                  5.0_kind_real,  &
                                                  15.0_kind_real, &
                                                  0.1_kind_real,  &
                                                  0.3_kind_real]

      ! set surftype to invalid so that it must be set explicitly otherwise an error will occur
        self % profiles(iprof) % skin(1) % surftype = -1
      end do
    else
      if (allocated(self % profiles))                 deallocate(self % profiles)
      if (allocated(self % ciw))                      deallocate(self % ciw)
      if (allocated(self % tc_ozone))                 deallocate(self % tc_ozone)
      if (allocated(self % q_profile_reset))          deallocate(self % q_profile_reset)
      if (allocated(self % clw_profile_reset))        deallocate(self % clw_profile_reset)
      if (allocated(self % ciw_profile_reset))        deallocate(self % ciw_profile_reset)
    end if

  end subroutine ufo_rttov_alloc_profiles

  !ufo_rttov_alloc is a wrapper for RTTOV12/13 allocation
  subroutine ufo_rttov_alloc_profiles_k(self, errorstatus, conf, nprofiles, nlevels, init, asw)
    implicit none

    class(ufo_rttov_io), target, intent(inout) :: self
    type(rttov_conf),    intent(in)    :: conf

    integer,             intent(out)   :: errorstatus ! Return error status of RTTOV subroutine calls
    logical,             intent(in)    :: asw ! allocate switch: .true. to allocate, .false. to deallocate
    logical, optional,   intent(in)    :: init ! initialise, default yes
    integer ,            intent(in)    :: nprofiles
    integer ,            intent(in)    :: nlevels

    character(len=max_string)          :: message
    logical                            :: init1
    integer, parameter                 :: nsurfaces = 1

    include 'rttov_alloc_profiles.interface'

    if (present(init)) then
      init1 = init
    else
      init1 = .true.
    end if

    if (asw) then
      allocate (self % profiles_k(nprofiles))
    end if

    call rttov_alloc_profiles( errorstatus,                        &
                               asw,                                &
                               self % profiles_k,                  &
                               nlevels+1,                          &
                               nsurfaces,                          &
                               conf % rttov_opts,                  &
                               coefs = conf % rttov_coef_array(1), &
                               init = init1 )

    if (errorstatus /= errorstatus_success) then
      write(message,"(A, I6)") "after rttov_alloc_profiles error = ", errorstatus
      call abor1_ftn(message)
    end if

    !don't deallocate profiles_k! That's the trajectory.

  end subroutine ufo_rttov_alloc_profiles_k

  subroutine ufo_rttov_zero_k(self, conf, reset_profiles_k)
    implicit none

    class(ufo_rttov_io), target, intent(inout) :: self
    type(rttov_conf), intent(in) :: conf
    logical, intent(in)          :: reset_profiles_k

    include 'rttov_init_emis_refl.interface'
    include 'rttov_init_profiles.interface'
    include 'rttov_init_radiance.interface'
    include 'rttov_init_transmission.interface'

    if (reset_profiles_k) then
      call rttov_init_profiles( self % profiles_k )

    end if

    call rttov_init_radiance( self % radiance_k )
    call rttov_init_transmission( self % transmission_k )
    call rttov_init_emis_refl( self % emissivity_k )

! Set radiance jacobian scaling (should equal one)
    self % radiance_k % bt(:) = one
    self % radiance_k % total(:) = one

  end subroutine ufo_rttov_zero_k

  subroutine ufo_rttov_init_atlas_emissivity(self, conf, RTTOV_Atlas_Emissivity, chanprof, &
                                             prof_start, nprof_sim, prof_list, nchan_sim, nchan_total)

    implicit none

    class(ufo_rttov_io),  intent(inout) :: self
    real(kind=kind_real), intent(inout) :: RTTOV_Atlas_Emissivity(:)
    type(rttov_conf),     intent(in)    :: conf
    type(rttov_chanprof), intent(inout) :: chanprof(:)
    integer,              intent(in)    :: prof_start
    integer,              intent(in)    :: nprof_sim

    integer,              intent(inout) :: prof_list(:,:)
    integer,              intent(inout) :: nchan_sim
    integer,              intent(in)    :: nchan_total

    integer                             :: start_chan, end_chan, iprof, all_prof_index, valid_start, valid_end
    integer                             :: errorstatus
    character(len=max_string)           :: message

    include 'rttov_get_emis.interface'

    call rttov_get_emis (errorstatus,                      & ! out
    conf % rttov_opts,                                     & ! in
    chanprof(:),                                           & ! in
    self % profiles(prof_start:prof_start + nprof_sim -1), & ! in
    1_int32,                                               & ! in !isurf
    conf % rttov_coef_array(1),                            & ! in
    conf % rttov_emissivity_atlas,                         & ! in
    RTTOV_Atlas_Emissivity(:))                               ! out

    if (errorstatus /= errorstatus_success) then
      write(message, "(A,I0)") "RTTOV emissivity atlas lookup failed with status ", errorstatus
      call oops_log%warning(message)
    end if

    start_chan = 0
    end_chan = 0
    valid_end = 0

    !Emissivity and calcemis are only set for used channels.
    !emissivity is already initialised to zero (so RTTOV doesn't complain)
    !cycle through the list of good profiles

    do iprof=1, size(prof_list, dim=1)
      if (prof_list(iprof,1) > 0) then
        all_prof_index = prof_list(iprof,2)
        start_chan = end_chan + 1
        end_chan = end_chan + self % nchan_inst
      else
        cycle
      end if

      valid_start = valid_end + 1
      if (self % profiles(all_prof_index) % skin(1) % surftype /= surftype_sea) then
        if (errorstatus /= errorstatus_success .or. &
            any(RTTOV_Atlas_Emissivity(start_chan:end_chan) <= zero) .or. &
            any(RTTOV_Atlas_Emissivity(start_chan:end_chan) > one)) then
          write(message, "(A,I0,A,F10.4,A,F10.4)") &
            "RTTOV: missing or invalid atlas emissivity; skipping profile ", all_prof_index, &
            ", latitude ", self % profiles(all_prof_index) % latitude, &
            ", longitude ", self % profiles(all_prof_index) % longitude
          call oops_log%warning(message)
          prof_list(iprof,:) = -1
          cycle
        end if
      end if

      valid_end = valid_end + self % nchan_inst
      if (valid_start /= start_chan) then
        chanprof(valid_start:valid_end) = chanprof(start_chan:end_chan)
        self % chanprof(nchan_total+valid_start:nchan_total+valid_end) = chanprof(valid_start:valid_end)
        self % chanprof(nchan_total+valid_start:nchan_total+valid_end) % prof = all_prof_index
      end if

      if (self % profiles(all_prof_index) % skin(1) % surftype == surftype_sea) then
        ! Calculate by RTTOV
        self % emissivity(1) % emis_in(valid_start:valid_end) = zero
        self % emissivity(1) % calc_emis(valid_start:valid_end) = .true.
      else
        ! Use atlas emissivity
        self % emissivity(1) % emis_in(valid_start:valid_end) = RTTOV_Atlas_Emissivity(start_chan:end_chan)
        self % emissivity(1) % calc_emis(valid_start:valid_end) = .false.
      end if
    end do
    nchan_sim = valid_end

  end subroutine ufo_rttov_init_atlas_emissivity

  subroutine ufo_rttov_init_default_emissivity(self, conf, prof_list)

    implicit none

    class(ufo_rttov_io), intent(inout) :: self
    type(rttov_conf),    intent(in)    :: conf
    integer,             intent(in)    :: prof_list(:,:)

    integer                            :: all_prof_index, iprof
    integer                            :: start_chan, end_chan

!Emissivity and calcemis are only set for used channels.
!emissivity is already initialised to zero (so RTTOV doesn't complain)
!cycle through the list of good profiles

    start_chan = 0
    end_chan = 0

    do iprof=1, size(prof_list, dim=1)
      if (prof_list(iprof,1) > 0) then
        all_prof_index = prof_list(iprof,2)
        start_chan = end_chan + 1
        end_chan = end_chan + self % nchan_inst
      else
        cycle
      end if

      if (self % profiles(all_prof_index) % skin(1) % surftype == surftype_sea) then

        ! Calculate by RTTOV
        self % emissivity(1) % emis_in(start_chan:end_chan) = zero
        self % emissivity(1) % calc_emis(start_chan:end_chan) = .true.

      else

        if (conf % rttov_coef_array(1) % coef % sensor_type == sensor_id_mw) then

          if (self % profiles(all_prof_index) % skin(1) % surftype == surftype_land) then
            self % emissivity(1) % emis_in(start_chan:end_chan) = 0.95_kind_real
          else if (self % profiles(all_prof_index) % skin(1) % surftype == surftype_seaice) then
            self % emissivity(1) % emis_in(start_chan:end_chan) = 0.92_kind_real
          end if

        else if ( conf % rttov_coef_array(1) % coef % sensor_type == sensor_id_ir .or. &
                 conf % rttov_coef_array(1) % coef % sensor_type == sensor_id_hi) then
          self % emissivity(1) % emis_in(start_chan:end_chan) = 0.98_kind_real

        end if

        self % emissivity(1) % calc_emis(start_chan:end_chan) = .false.

      end if
    end do

  end subroutine ufo_rttov_init_default_emissivity

  subroutine ufo_rttov_set_defaults(self, default_opts_set)
    implicit none

    class(rttov_conf), intent(inout) :: self
    character(10),     intent(in)    :: default_opts_set

    integer                          :: PS_Number
    logical                          :: PS_configuration
    character(len=max_string)        :: message

    message = "Setting RTTOV default options to " // trim(default_opts_set)
    call oops_log%trace(message)

    ! Get PS number if it exists
    if(default_opts_set(1:4) == "UKMO") then
      PS_configuration = .true.
      read(default_opts_set(8:9),*) PS_Number

      write(message,"(A, I3)") "Setting RTTOV default options for PS", PS_Number
      call oops_log%trace(message)
    else
      PS_configuration = .false.
      PS_Number = -1
    end if

    !Set RTTOV 14 defaults explicitly
    self % rttov_opts % cloud_overlap % col_threshold          = zero           !< Ignore cloud streams with weights lower than this
    self % rttov_opts % cloud_overlap % hydro_frac_tlad        = .true.         !< Switch for hydrometeor TL/AD sensitivity to effective cfrac
    self % rttov_opts % cloud_overlap % overlap_param          = 0              !< Cloud overlap parameter (0=auto)
    self % rttov_opts % cloud_overlap % two_col_max_frac_max_p = 750._kind_real !< Upper pressure limit for cldstr_simple option (hPa)

    self % rttov_opts % clw_absorption % clw_cloud_top         = 322                 !< Lower pressure limit for MW CLW calculations (hPa)
    self % rttov_opts % clw_absorption % clw_data              = .false.             !< Switch to enable input of cloud liquid water profile
    self % rttov_opts % clw_absorption % permittivity_param    = clw_perm_rosenkranz !< MW CLW scheme: 1 => Liebe, 2 => Rosenkranz, 3 => TKC

    self % rttov_opts % config % adk_bt                        = .true.  !< Switch for input units in AD/K models
    self % rttov_opts % config % apply_reg_limits              = .false. !< Switch to restrict input profiles to coef training limits
    self % rttov_opts % config % check_profiles                = .true.  !< Switch to apply internal profile checking
    self % rttov_opts % config % verbose                       = .false. !< Switch for verbose output

    self % rttov_opts % interpolation % enable_interp          = .true.            !< Switch to enable RTTOV interpolator
    self % rttov_opts % interpolation % interp_mode            = interp_rochon_wfn !< Interpolation mode 4 (valid options 1-5, see user guide)
    self % rttov_opts % interpolation % pressure_gradients     = .false.           !< Switch to make pressure an active variable in TL/AD/K models

    self % rttov_opts % rt_all % o3_data                       = .false. !< Switch to enable input of O3 profile
    self % rttov_opts % rt_all % co2_data                      = .false. !< Switch to enable input of CO2 profile
    self % rttov_opts % rt_all % n2o_data                      = .false. !< Switch to enable input of N2O profile
    self % rttov_opts % rt_all % co_data                       = .false. !< Switch to enable input of CO profile
    self % rttov_opts % rt_all % ch4_data                      = .false. !< Switch to enable input of CH4 profile
    self % rttov_opts % rt_all % so2_data                      = .false. !< Switch to enable input of SO2 profile

    self % rttov_opts % rt_all % nlte_correction               = .false. !< Switch to enable NLTE bias correction
    self % rttov_opts % rt_all % plane_parallel                = .false. !< Switch to ignore atmospheric curvature
    self % rttov_opts % rt_all % rad_down_lin_tau              = .true.  !< Linear-in-tau or layer-mean for downwelling radiances
    self % rttov_opts % rt_all % rayleigh_single_scatt         = .true.  !< Switch to enable Rayleigh single-scattering for VIS/NIR channels
    self % rttov_opts % rt_all % refraction                    = .true.  !< Switch to enable atmospheric refraction
    self % rttov_opts % rt_all % solar                         = .false. !< Switch to enable solar simulations
    self % rttov_opts % rt_all % use_q2m                       = .true.  !< Switch to enable use of 2m q variable
    self % rttov_opts % rt_all % use_t2m                       = .true.  !< Switch to enable use of 2m t variable

    self % rttov_opts % scatt % aerosols                       = .false.                  !< Switch to enable IR aerosol calculations
    self % rttov_opts % scatt % dom_accuracy                   = 0._kind_real             !< Convergence criterion for termination of DOM azimuthal loop
    self % rttov_opts % scatt % dom_nstreams                   = 8                        !< Number of DOM streams, must be even and not less than 2
    self % rttov_opts % scatt % dom_opdep_threshold            = 0._kind_real             !< DOM ignores levels below this optical depth:
    self % rttov_opts % scatt % hydrometeors                   = .false.                  !< Switch to enable cloudy calculations
    self % rttov_opts % scatt % solar_solver                   = solar_solver_dom         !< VIS/NIR scattering model to use
    self % rttov_opts % scatt % thermal_solver                 = thermal_solver_delta_edd !< IR scattering model to use
    self % rttov_opts % scatt % user_aer_opt_param             = .false.                  !< Switch to supply aerosol optical properties explicitly per channel
    self % rttov_opts % scatt % user_hydro_opt_param           = .false.                  !< Switch to supply cloud optical properties explicitly per channel
    self % rttov_opts % scatt % zero_hydro_tlad                = .false.                  !< Switch for hydrometeor TL/AD sensitivity in layers with zero hydrometeor concentration

    self % rttov_opts % surface % ir_sea_emis_model            = ir_emis_model_iremis        !< IR sea emissivity model
    self % rttov_opts % surface % lambertian                   = .false.                     !< Switch for setting Lambertian reflection (IR and MW)
    self % rttov_opts % surface % lambertian_fixed_angle       = .true.                      !< Switch for fixed/parameterised effective angle for Lambertian option
    self % rttov_opts % surface % mw_sea_emis_model            = mw_emis_model_surfem_ocean  !< Select MW emissivity model for ocean surfaces
    self % rttov_opts % surface % solar_sea_refl_model         = solar_refl_model_elfouhaily !< Solar sea BRDF model
    self % rttov_opts % surface % use_foam_fraction            = .false.                     !< Supply a foam fraction to the MW emissivity model for ocean surfaces

! Set options for Met Office specific PS configurations
    if (PS_configuration) then
      self % rttov_opts % cloud_overlap % col_threshold   = 0.05_kind_real ! Threshold for determining if scattering calculations will be performed (RTTOV 12 default was 0.05)
      self % rttov_opts % cloud_overlap % hydro_frac_tlad = .false.

      self % rttov_opts % clw_absorption % clw_data       = .true.  ! Set to true for allocation purposes

      self % rttov_opts % config % check_profiles         = .false. ! we will use the more thorough and verbose user_checkinput
      self % rttov_opts % config % apply_reg_limits       = .true.

      self % rttov_opts % rt_all % use_q2m                = .false. ! for some reason
      self % rttov_opts % rt_all % o3_data                = .true.  ! Set to true for allocation purposes

      self % rttov_opts % scatt % zero_hydro_tlad         = .true.

      self % rttov_opts % surface % mw_sea_emis_model     = mw_emis_model_fastem6  !< Still using Fastem6
    end if

  end subroutine ufo_rttov_set_defaults

  subroutine ufo_rttov_populate_hofxdiags(self, RTProf, chanprof, conf, prof_start, hofxdiags, &
                                          profile_k_offset, nprof_init)

    class(rttov_hofxdiags), intent(inout) :: self
    type(ufo_rttov_io),   intent(in)    :: RTProf
    type(rttov_chanprof), intent(in)    :: chanprof(:)
    type(rttov_conf),     intent(in)    :: conf
    integer,              intent(in)    :: prof_start
    type(ufo_geovals),    intent(inout) :: hofxdiags    !non-h(x) diagnostics
    integer, optional,    intent(in)    :: profile_k_offset
    integer, optional,    intent(in)    :: nprof_init

    integer                       :: jvar, prof, ichan
    integer                       :: nlhs, nrhs, nmin
    integer                       :: coefindex, chan, koffset, kchan, init_prof_end
    integer                       :: nchanprof, nlevels, nprofiles
    integer                       :: rttov_errorstatus
    real(kind_real), allocatable  :: od_level(:), wfunc(:), tstore(:), bt_overcast(:)
    real(kind_real)               :: planck1, planck2, ff_bco, ff_bcs
    real(c_double)                :: missing
    character(len=max_string)     :: message

    include 'rttov_calc_weighting_fn.interface'

    allocate(od_level(size(RTProf % transmission%tau_levels(:,1))))
    allocate(wfunc(size(RTProf % transmission%tau_levels(:,1))))
    allocate(bt_overcast(size(RTProf % radiance % overcast(:,1))))
    allocate(tstore(size(RTProf % radiance % overcast(:,1))))

    missing = missing_value(missing)
    koffset = 0
    if (present(profile_k_offset)) koffset = profile_k_offset

    nchanprof = size(chanprof)
    nlevels = size(RTProf % profiles(1) % p)
    nprofiles = RTProf % nlocs_total

    do jvar = 1, hofxdiags%nvar
      if (len(trim(hofxdiags%variables(jvar))) < 1) cycle

      !============================================
      ! Diagnostics used for QC and bias correction
      !============================================

      if (self % xstr_diags(jvar) == "") then
        ! forward h(x) diags
        select case(trim(self % ystr_diags(jvar)))

          ! variable: optical_thickness_of_atmosphere_layer_CH
          ! variable: transmittances_of_atmosphere_layer_CH
          ! variable: weightingfunction_of_atmosphere_layer_CH
          ! variable: cloud_ice_mixing_ratio_wrt_moist_air_and_condensed_water
          ! variable: brightness_temperature_overcast_of_atmosphere_layer_CH
        case (var_opt_depth, var_lvl_transmit, var_lvl_weightfunc, var_cli, var_tb_overcast)

          hofxdiags%geovals(jvar)%nval = nlevels
          ! hofxdiags may have been set up with zero levels (see ObsDiagnostics)
          if (.not. allocated(hofxdiags%geovals(jvar)%vals) .or. &
              size(hofxdiags%geovals(jvar)%vals, 1) /= hofxdiags%geovals(jvar)%nval) then
            if (allocated(hofxdiags%geovals(jvar)%vals)) deallocate(hofxdiags%geovals(jvar)%vals)
            allocate(hofxdiags%geovals(jvar)%vals(hofxdiags%geovals(jvar)%nval,nprofiles))
            hofxdiags%geovals(jvar)%vals = missing
          end if

          ! get channel/profile
          do ichan = 1, nchanprof
            ! The chanprof contains the channel indexes in the coefficient file.
            ! If cut down coefficients are used (e.g. the coeffs contain channels 6,54,75,...) then
            ! chanprof(ichan)%chan won't contain the instrument channel numbers but the index (1,2,3,...).
            ! The correct instrument channel numbers are stored in ff_ori_chn.
            coefindex = chanprof(ichan)%chan
            if (coefindex < 1) cycle
            chan = conf % rttov_coef_array(1) % coef % ff_ori_chn(coefindex)
            prof = prof_start + chanprof(ichan)%prof - 1

            if(chan == self % ch_diags(jvar)) then
              ! if profile not skipped
              if(self % ystr_diags(jvar) == var_cli) then
                hofxdiags%geovals(jvar)%vals(:,prof) = RTProf % ciw(:,prof)
              else if(self % ystr_diags(jvar) == var_opt_depth) then
                od_level(:) = log(RTProf % transmission%tau_levels(:,ichan)) !level->TOA transmittances -> od
                hofxdiags%geovals(jvar)%vals(:,prof) = od_level(1:nlevels-1) - od_level(2:nlevels) ! defined +ve
              else if (self % ystr_diags(jvar) == var_lvl_transmit) then
                hofxdiags%geovals(jvar)%vals(:,prof) = RTProf % transmission % tau_levels(1:nlevels-1,ichan) - &
                                                       RTProf % transmission%tau_levels(2:,ichan)
              else if (self % ystr_diags(jvar) == var_lvl_weightfunc) then
                od_level(:) = log(RTProf % transmission%tau_levels(:,ichan)) !level->TOA transmittances -> od
                call rttov_calc_weighting_fn( rttov_errorstatus,                    &
                                              RTProf % profiles(prof)%p_half,       &
                                              od_level(:),                          &
                                              hofxdiags%geovals(jvar)%vals(:,prof) )
              else if (self % ystr_diags(jvar) == var_tb_overcast) then
                planck1 = conf % rttov_coef_array(1) % coef % planck1(coefindex)
                planck2 = conf % rttov_coef_array(1) % coef % planck2(coefindex)
                ff_bco = conf % rttov_coef_array(1) % coef % ff_bco(coefindex)
                ff_bcs = conf % rttov_coef_array(1) % coef % ff_bcs(coefindex)

                tstore(:) = planck2 / log (1.0 + planck1 / RTProf % radiance % overcast(:, ichan))
                bt_overcast(:) = (tstore(:) - ff_bco) / ff_bcs

                nlhs = size(hofxdiags%geovals(jvar)%vals(:,prof))
                nrhs = size(bt_overcast)
                nmin = min(nlhs, nrhs)
                hofxdiags%geovals(jvar)%vals(nlhs-nmin+1:nlhs, prof) = bt_overcast(nrhs-nmin+1:nrhs)
              end if
            end if
          end do

          ! variable: toa_outgoing_radiance_per_unit_wavenumber_CH [mW / (m^2 sr cm^-1)] (nval=1)
          ! variable: brightness_temperature_assuming_clear_sky_CH
          ! variable: pressure_level_at_peak_of_weightingfunction_CH
          ! variable: toa_total_transmittance_CH
          ! variable: surface_emissivity_CH
        case (var_radiance, var_tb_clr, var_tb, var_sfc_emiss, var_pmaxlev_weightfunc, var_total_transmit)
          ! always returned
          hofxdiags%geovals(jvar)%nval = 1
          ! hofxdiags may have been set up with zero levels (see ObsDiagnostics)
          if (.not. allocated(hofxdiags%geovals(jvar)%vals) .or. &
              size(hofxdiags%geovals(jvar)%vals, 1) /= hofxdiags%geovals(jvar)%nval) then
            if (allocated(hofxdiags%geovals(jvar)%vals)) deallocate(hofxdiags%geovals(jvar)%vals)
            allocate(hofxdiags%geovals(jvar)%vals(hofxdiags%geovals(jvar)%nval,nprofiles))
            hofxdiags%geovals(jvar)%vals = missing
          end if

          do ichan = 1, nchanprof
            coefindex = chanprof(ichan)%chan
            if (coefindex < 1) cycle
            chan = conf % rttov_coef_array(1) % coef % ff_ori_chn(coefindex)
            prof = prof_start + chanprof(ichan)%prof - 1

            if(chan == self % ch_diags(jvar)) then
              if(self % ystr_diags(jvar) == var_radiance) then
                hofxdiags%geovals(jvar)%vals(1,prof) = RTProf % radiance % total(ichan)
              else if(self % ystr_diags(jvar) == var_tb_clr) then
                hofxdiags%geovals(jvar)%vals(1,prof) = RTProf % radiance % bt_clear(ichan)
              else if(self % ystr_diags(jvar) == var_tb) then
                hofxdiags%geovals(jvar)%vals(1,prof) = RTProf % radiance % bt(ichan)
              else if(self % ystr_diags(jvar) == var_pmaxlev_weightfunc) then
                call rttov_calc_weighting_fn( rttov_errorstatus,         &
                                              RTProf % profiles(prof)%p, &
                                              od_level(:),               &
                                              Wfunc(:) )
                hofxdiags%geovals(jvar)%vals(1,prof) = maxloc(Wfunc(:), DIM=1) ! scalar not array(1)
              else if(self % ystr_diags(jvar) == var_total_transmit) then
                hofxdiags%geovals(jvar)%vals(1,prof) = RTProf % transmission % tau_total(ichan)
              else if(self % ystr_diags(jvar) == var_sfc_emiss) then
                hofxdiags%geovals(jvar)%vals(1,prof) = RTProf % emissivity(1) % emis_out(ichan)
              end if
            end if
          end do

        case ("ozoneTotal")
          hofxdiags % geovals(jvar) % nval = 1
          ! hofxdiags may have been set up with zero levels (see ObsDiagnostics)
          if (.not. allocated(hofxdiags % geovals(jvar) % vals) .or. &
              size(hofxdiags % geovals(jvar) % vals, 1) /= hofxdiags % geovals(jvar) % nval) then
            if (allocated(hofxdiags % geovals(jvar) % vals)) deallocate(hofxdiags % geovals(jvar) % vals)
            allocate(hofxdiags % geovals(jvar) % vals(hofxdiags % geovals(jvar) % nval, nprofiles))
            hofxdiags % geovals(jvar) % vals = missing
          end if
          hofxdiags % geovals(jvar) % vals(1,:) = RTProf % tc_ozone(:)

        case default
          ! not a supported obsdiag but we allocate and initialise here anyway for use later on
          hofxdiags%geovals(jvar)%nval = 1
          ! hofxdiags may have been set up with zero levels (see ObsDiagnostics)
          if (.not. allocated(hofxdiags%geovals(jvar)%vals) .or. &
              size(hofxdiags%geovals(jvar)%vals, 1) /= hofxdiags%geovals(jvar)%nval) then
            if (allocated(hofxdiags%geovals(jvar)%vals)) deallocate(hofxdiags%geovals(jvar)%vals)
            allocate(hofxdiags%geovals(jvar)%vals(hofxdiags%geovals(jvar)%nval,nprofiles))
            hofxdiags%geovals(jvar)%vals = missing
          end if

          if(conf % debug) then
            write(message,*) "ufo_radiancerttov_simobs: ObsDiagnostic is unsupported but allocating anyway, ", &
                             trim(hofxdiags%variables(jvar)), shape(hofxdiags%geovals(jvar)%vals)
            call oops_log%trace(message)
          end if

        end select

      else if (self % ystr_diags(jvar) == var_tb) then
        ! var_tb jacobians
        select case (trim(self % xstr_diags(jvar)))

        case (var_ts,var_mixr,var_q,var_clw,var_cli)

          hofxdiags%geovals(jvar)%nval = nlevels
          ! hofxdiags may have been set up with zero levels (see ObsDiagnostics)
          if (.not. allocated(hofxdiags%geovals(jvar)%vals) .or. &
              size(hofxdiags%geovals(jvar)%vals, 1) /= hofxdiags%geovals(jvar)%nval) then
            if (allocated(hofxdiags%geovals(jvar)%vals)) deallocate(hofxdiags%geovals(jvar)%vals)
            allocate(hofxdiags%geovals(jvar)%vals(hofxdiags%geovals(jvar)%nval,nprofiles))
            hofxdiags%geovals(jvar)%vals = missing
          end if

          do ichan = 1, nchanprof
            coefindex = chanprof(ichan)%chan
            if (coefindex < 1) cycle
            chan = conf % rttov_coef_array(1) % coef % ff_ori_chn(coefindex)
            prof = prof_start + chanprof(ichan)%prof - 1

            if(chan == self % ch_diags(jvar)) then
              kchan = koffset + ichan
              if(self % xstr_diags(jvar) == var_ts) then
                hofxdiags%geovals(jvar)%vals(:,prof) = &
                  RTProf % profiles_k(kchan) % t(:)
              else if(self % xstr_diags(jvar) == var_mixr) then
                hofxdiags%geovals(jvar)%vals(:,prof) = &
                  RTProf % profiles_k(kchan) % q(:) * conf%scale_fac(gas_id_watervapour) / g_to_kg
              else if(self % xstr_diags(jvar) == var_q) then
                hofxdiags%geovals(jvar)%vals(:,prof) = &
                  RTProf % profiles_k(kchan) % q(:) * conf%scale_fac(gas_id_watervapour)
              else if(self % xstr_diags(jvar) == var_clw) then !clw
                if (conf % do_mw_scatt) then
                  hofxdiags%geovals(jvar)%vals(:,prof) = &
                    RTProf % profiles_k(kchan) % hydro(conf % rttov_hydro_index_clw, :)
                else if (conf % rttov_opts % clw_absorption % clw_data) then
                  if (associated(RTProf % profiles_k(kchan) % clw)) then
                    hofxdiags%geovals(jvar)%vals(:,prof) = &
                      RTProf % profiles_k(kchan) % clw(:)
                  end if
                end if
              else if(self % xstr_diags(jvar) == var_cli) then
                if (conf % do_mw_scatt) then
                    hofxdiags%geovals(jvar)%vals(:,prof) = &
                      RTProf % profiles_k(kchan) % hydro(conf % rttov_hydro_index_ciw, :)
                else
                  hofxdiags%geovals(jvar)%vals(:,prof) = zero
                  if (conf % debug) then
                    message = "ufo_radiancerttov_simobs: Cloud Ice Water only supported for MW scattering"
                    call oops_log%trace(message)
                  end if
                end if
              end if
            end if
          end do

        case (var_sfc_t2m, var_sfc_tskin, var_sfc_emiss, var_sfc_q2m, var_ps, var_sfc_u10, var_sfc_v10, &
              "cloud_top_pressure", "cloud_fraction")
          hofxdiags%geovals(jvar)%nval = 1
          ! hofxdiags may have been set up with zero levels (see ObsDiagnostics)
          if (.not. allocated(hofxdiags%geovals(jvar)%vals) .or. &
              size(hofxdiags%geovals(jvar)%vals, 1) /= hofxdiags%geovals(jvar)%nval) then
            if (allocated(hofxdiags%geovals(jvar)%vals)) deallocate(hofxdiags%geovals(jvar)%vals)
            allocate(hofxdiags%geovals(jvar)%vals(hofxdiags%geovals(jvar)%nval,nprofiles))
            hofxdiags%geovals(jvar)%vals = missing
          end if

          do ichan = 1, nchanprof
            coefindex = chanprof(ichan)%chan
            if(coefindex < 1) cycle
            chan = conf % rttov_coef_array(1) % coef % ff_ori_chn(coefindex)
            prof = prof_start + chanprof(ichan)%prof - 1

            if(chan == self % ch_diags(jvar)) then
              kchan = koffset + ichan
              if(self % xstr_diags(jvar) == var_sfc_tskin) then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % profiles_k(kchan) % skin(1) % t
              else if (self % xstr_diags(jvar) == var_sfc_t2m) then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % profiles_k(kchan) % near_surface(1) % t2m
              else if (self % xstr_diags(jvar) == var_ps) then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % profiles_k(kchan) % p(nlevels)
              else if (self % xstr_diags(jvar) == var_sfc_q2m) then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % profiles_k(kchan) % near_surface(1) % q2m * conf%scale_fac(gas_id_watervapour)
              else if (self % xstr_diags(jvar) == var_sfc_u10) then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % profiles_k(kchan) % near_surface(1) % wind_u10m
              else if (self % xstr_diags(jvar) == var_sfc_v10) then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % profiles_k(kchan) % near_surface(1) % wind_v10m
              else if (self % xstr_diags(jvar) == "cloud_top_pressure") then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % profiles_k(kchan) % ctp
              else if (self % xstr_diags(jvar) == "cloud_fraction") then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % profiles_k(kchan) % cfraction
              else if (self % xstr_diags(jvar) == var_sfc_emiss) then
                hofxdiags%geovals(jvar)%vals(1,prof) = &
                  RTProf % emissivity_k(1) % emis_in(ichan)
              end if
            end if
          end do

        case default
          if (conf % debug) then
            message = "ufo_radiancerttov_simobs: Jacobian ObsDiagnostic is unsupported, " // trim(hofxdiags%variables(jvar))
            call oops_log%trace(message)
          end if
        end select
      else
        if (conf % debug) then
          message = "ufo_radiancerttov_simobs: ObsDiagnostic is not recognised, " // trim(hofxdiags%variables(jvar))
          call oops_log%trace(message)
        end if
      end if

      if (present(nprof_init) .and. allocated(hofxdiags % geovals(jvar) % vals)) then
        init_prof_end = min(prof_start + nprof_init - 1, nprofiles)
        hofxdiags % geovals(jvar) % vals(:,prof_start:init_prof_end) = missing
      end if
    end do

    deallocate(od_level, wfunc, tstore, bt_overcast)
  end subroutine ufo_rttov_populate_hofxdiags

  !> Split hofxdiags%variables into ystr_diags, xstr_diags and ch_diags
  !> (see ufo_parse_hofxdiags)
  subroutine ufo_rttov_parse_hofxdiags(self, hofxdiags, jacobian_needed)
    implicit none

    class(rttov_hofxdiags), intent(inout)  :: self
    type(ufo_geovals),      intent(in)     :: hofxdiags    !non-h(x) diagnostics
    logical,                intent(out)    :: jacobian_needed

    jacobian_needed = .false.

    if (hofxdiags%nvar > 0) then
      if (.not. allocated(self % ystr_diags)) allocate (self % ystr_diags(hofxdiags%nvar))
      if (.not. allocated(self % xstr_diags)) allocate (self % xstr_diags(hofxdiags%nvar))
      if (.not. allocated(self % ch_diags)) allocate (self % ch_diags(hofxdiags%nvar))

      call ufo_parse_hofxdiags(hofxdiags, self % ystr_diags, self % xstr_diags, self % ch_diags, &
                               jacobian_needed, "ufo_rttov_parse_hofxdiags")
    end if

  end subroutine ufo_rttov_parse_hofxdiags

  subroutine ufo_rttov_hofxdiags_delete(self)
    implicit none

    class(rttov_hofxdiags), intent(inout) :: self

    if (allocated(self % ystr_diags)) deallocate (self % ystr_diags)
    if (allocated(self % xstr_diags)) deallocate (self % xstr_diags)
    if (allocated(self % ch_diags)) deallocate (self % ch_diags)
  end subroutine ufo_rttov_hofxdiags_delete

  subroutine rttov_read_emissivity_from_obsspace(obss, surface_emissivity_group, channels, sfc_emiss)
    implicit none

    type(c_ptr), value, intent(in)  :: obss
    character(len=*), intent(in)    :: surface_emissivity_group
    integer, intent(in)             :: channels(:)
    real(kind_real), intent(out)    :: sfc_emiss(:,:)

    logical                         :: variable_present
    character(len=200)              :: var
    character(len=max_string)       :: message
    integer                         :: ichan

    variable_present = obsspace_has(obss, trim(surface_emissivity_group), trim("emissivity"))
    if (variable_present) then
      do ichan = 1, size(channels)
        ! Read in from the db
        write(var,"(A11,I0)") "emissivity_", channels(ichan)
        call obsspace_get_db(obss, trim(surface_emissivity_group), trim(var), sfc_emiss(ichan,:))
      end do
    else
      message = "Surface emissivity group provided but not found in the database => aborting"
      call abor1_ftn(message)
    end if

  end subroutine rttov_read_emissivity_from_obsspace

  subroutine ufo_rttov_scale_ozone(self, conf)
    implicit none

    class(ufo_rttov_io), intent(inout) :: self
    type(rttov_conf), intent(in)       :: conf

    integer                            :: inst, i, iprof
    integer                            :: errorstatus
    character(len=max_string)          :: message
    real(c_double)                     :: missing

    include 'rttov_scale_ref_gas_prof.interface'

    missing = missing_value(missing)
    inst = -1

    do i = 1, size(conf % rttov_coef_array)
      if(conf % rttov_coef_array(i) % coef % nozone > 0) inst = i
    end do

    if (inst < 0) then
      message = "Error: No ozone reference profile in coefficient. Aborting"
      call abor1_ftn(message)
    end if

    if (.not. allocated(self % tc_ozone) .or. &
      (allocated(self % tc_ozone) .and. any(self % tc_ozone == missing))) then
      message = "Error: Total column ozone not calculated. Aborting"
      call abor1_ftn(message)
    end if

    !----
    ! Determine Ozone coefficients
    !----

    do iprof = 1, size(self % profiles)

      !RTTOV will scale the Ozone profile internally
      call rttov_scale_ref_gas_prof( errorstatus,                            &
                                     conf % rttov_coef_array(inst),          &
                                     self % profiles(iprof:iprof),           &
                                     o3_col_int_du = self % tc_ozone(iprof), &
                                     log_p_interp = .true. )

      if (errorstatus /= errorstatus_success) then
        message = "Error in rttov_scale_ref_gas_prof. Aborting"
        call abor1_ftn(message)
      end if
    end do

  end subroutine ufo_rttov_scale_ozone

  subroutine ufo_rttov_calculate_tc_ozone(self,obss)
    implicit none

    class(ufo_rttov_io), target, intent(inout) :: self
    type(c_ptr), value, intent(in)             :: obss

    type(datetime)                     :: win_start, win_end

    type(rttov_profile), pointer       :: profiles(:)
    integer                            :: month, day    ! satrad month for ozone calculation
    integer                            :: dummy, iprof
    integer                            :: p70hpa        ! index of pressure level closest to 70 hPa
    real(kind_real)                    :: t70hpa        ! T at pressure level closest to 70 hPa
    character(len=max_string)          :: message
    integer, parameter                 :: rk = kind_real

    real(kind_real), parameter :: Ozone_c1(12) = &
      [ -478.1_rk, -485.6_rk, -696.6_rk, -923.1_rk, -859.3_rk, -615.8_rk, &
         -431.1_rk, -449.6_rk, -681.9_rk, -780.4_rk, -528.3_rk, -424.4_rk ]

    real(kind_real), parameter :: Ozone_c2(12) = &
      [ 3.7322_rk, 3.7532_rk, 4.7797_rk, 5.8444_rk, 5.5484_rk, 4.3689_rk, &
         3.4740_rk, 3.5425_rk, 4.6397_rk, 5.1078_rk, 3.9105_rk, 3.4179_rk ]

    if (.not. allocated(self % tc_ozone)) then
      message = "Error: Total column ozone not allocated. Aborting"
      call abor1_ftn(message)
    end if

    ! Get the cycle endpoint time which we use to determine the date
    ! as this will always give the OPS equivalent month even in the case that window is shifted back
    ! by one second.
    ! SatRad changeover happens in the 'middle' of the month. This is for
    ! consistency with old code which had updated coefficients supplied on the 3rd
    ! Tuesday of each month in line with operational change practice and we persist it for now
    call obsspace_get_window(obss, win_start, win_end)
    call datetime_to_yyyymmddhhmmss(win_end, dummy, month, day, dummy, dummy, dummy)

    if( day <= 15) then
      month = month - 1
      if (month == 0) month = 12
    end if

    profiles => self % profiles

    do iprof = 1, size(profiles)

      ! calculate t at closest pressure level to 70hPa. This method is less efficent than the binary
      ! search from OPS but it's a very small array. Perhaps we can reimplement this in ufo utils?
      p70hpa = MINLOC(ABS(profiles(iprof) % p - 70.0_rk), dim=1)
      t70hpa = profiles(iprof) % t(p70hpa)

      !For calculating total column ozone from 70 hPa temperature, where the ozone
      !amount in Dobson units is given by
      !o3 = c1 + c2 * t70hPa
      self % tc_ozone(iprof) = Ozone_c1(month) + Ozone_c2(month) * t70hpa
    end do

  end subroutine ufo_rttov_calculate_tc_ozone

  ! ------------------------------------------------------------------------------
  !> Write the total column ozone flagged by setup_rtprof to MetaData/ozoneTotal.
  !!
  !! \details This is a collective call that must be made on every task of the ObsSpace
  !! communicator, including tasks with no locations (which skip setup_rtprof). If any task
  !! has total column ozone to write, every task writes the variable (tasks without profiles
  !! write zero-length data) so that the ObsSpace columns are identical across tasks.
  subroutine ufo_rttov_save_tc_ozone(self, obss)
    use fckit_mpi_module, only: fckit_mpi_comm, fckit_mpi_max

    implicit none

    class(ufo_rttov_io), intent(inout) :: self
    type(c_ptr), value,  intent(in)    :: obss

    type(fckit_mpi_comm)               :: f_comm
    integer                            :: write_flag
    real(kind_real), allocatable       :: empty(:)

    write_flag = merge(1, 0, self % tc_ozone_to_obsspace)
    call obsspace_get_comm(obss, f_comm)
    call f_comm % allreduce(write_flag, fckit_mpi_max())

    if (write_flag == 1) then
      if (self % tc_ozone_to_obsspace) then
        call obsspace_put_db(obss, "MetaData", "ozoneTotal", self % tc_ozone)
      else
        allocate(empty(0))
        call obsspace_put_db(obss, "MetaData", "ozoneTotal", empty)
      end if
    end if

    self % tc_ozone_to_obsspace = .false.

  end subroutine ufo_rttov_save_tc_ozone

  subroutine get_from_obsspace(name, obss, outarray)
    implicit none
    character(len=*), intent(in)   :: name
    type(c_ptr), value, intent(in) :: obss
    real(kind_real), intent(out)   :: outarray(:)

    integer                        :: groupindex
    character(len=MAXVARLEN)       :: groupname, varname
    character(len=max_string)      :: message
    logical                        :: variable_present

    groupindex = index(name, "/")
    groupname = name(1:groupindex-1)
    varname = name(groupindex+1:)
    variable_present = obsspace_has(obss, trim(groupname), trim(varname))
    if (variable_present) then
      call obsspace_get_db(obss, trim(groupname), trim(varname), outarray(:))
    else
      message = "Requested variable " // trim(name) // " not in ObsSpace => Aborting"
      call fckit_exception % throw(message)
    end if

  end subroutine get_from_obsspace

  integer function find_hydrotable_index(RTcoefs, hydro_name) result(idx)
    implicit none
    type(rttov_coefs), intent(in) :: RTcoefs
    character(len=*), intent(in) :: hydro_name
    integer :: i

    idx = -1  ! Default: not found
    do i = 1, RTcoefs % coef_scatt % optp_hydro % ntypes
        if (trim(RTcoefs % coef_scatt % optp_hydro % data(i) % name) == trim(hydro_name)) then
            idx = i
            exit
        end if
    end do
  end function find_hydrotable_index

! Conversion from radiance to BT
subroutine ufo_rttov_Rad_to_BT(self, cwn, rad, bt)

  use ufo_constants_mod, only: hplanck, speed_of_light, kboltz

  implicit none

  class(ufo_rttov_io),          intent(in)  :: self
  real(kind_real),              intent(in)  :: cwn(:)    ! wavenumber in m-1
  real(kind_real),              intent(in)  :: rad(:)    ! radiance in W / (m2 * sr * m-1)
  real(kind_real),              intent(inout) :: bt(:)

  character(len=*), parameter               :: RoutineName = "ufo_rttov_Rad_to_BT"
  character(len=max_string)                 :: message
  integer                                   :: nchan


  if (size(cwn) /= size(rad)) then
    write(message,*) RoutineName, "Inconsistent number of channels: ", &
      size(cwn), " and ", size(rad)
    call abor1_ftn(message)
  else
    nchan = size(cwn)
  end if

  if (any(rad(1:nchan) <= 0.0)) then
   write(message,*) RoutineName, "radiance elements should be greater than zero"
   call abor1_ftn(message)
  end if

  ! Convert radiance (W / (m2 * sr * m-1)) to brightness temperature (K) using Planck function
  bt(1:nchan) = (hplanck*speed_of_light*cwn/kboltz) / log((2.0*hplanck*speed_of_light*speed_of_light*cwn**3) / rad(1:nchan) + 1.0)

end subroutine ufo_rttov_Rad_to_BT

! Derivative of BT wrt radiance from Planck function
subroutine ufo_rttov_dBT_dRad(self, cwn, rad, dBT_dRad)

  use ufo_constants_mod, only: hplanck, speed_of_light, kboltz

  implicit none

  class(ufo_rttov_io), intent(in)           :: self
  real(kind_real),              intent(in)  :: cwn(:)    ! wavenumber in m-1
  real(kind_real),              intent(in)  :: rad(:)    ! radiance in W / (m2 * sr * m-1)
  real(kind_real), allocatable, intent(out) :: dBT_dRad(:)

  character(len=*), parameter               :: RoutineName = "ufo_rttov_dBT_dRad"
  character(len=max_string)                 :: message
  real(kind_real)                           :: const1
  real(kind_real)                           :: const2
  integer                                   :: nchan


  if (size(cwn) /= size(rad)) then
    write(message,*) RoutineName, "Inconsistent number of channels: ", &
      size(cwn), " and ", size(rad)
    call abor1_ftn(message)
  else
    nchan = size(cwn)
  end if

  if (any(rad(1:nchan) <= 0.0)) then
   write(message,*) RoutineName, "radiance elements should be greater than zero"
   call abor1_ftn(message)
  end if

  const1 = (2.0*(hplanck**2)*(speed_of_light**3)/kboltz)
  const2 = 2.0*hplanck*speed_of_light**2
  allocate(dBT_dRad(nchan))
  dBT_dRad(1:nchan) = const1*cwn(1:nchan)**4/rad(1:nchan)**2 * 1.0/(log(const2*cwn(1:nchan)**3/rad(1:nchan) + 1)**2 &
                      * (const2*cwn(1:nchan)**3/rad(1:nchan) + 1.0))

end subroutine ufo_rttov_dBT_dRad

end module ufo_radiancerttov_utils_mod
