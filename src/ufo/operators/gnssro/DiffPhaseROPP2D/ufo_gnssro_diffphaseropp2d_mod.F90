! (C) Copyright 2026 Met Office
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

!> Fortran module for gnssro differential phase ropp2d forward operator
!> following the ROPP implementation

module ufo_gnssro_diffphaseropp2d_mod

use fckit_configuration_module, only: fckit_configuration
use kinds
use ufo_vars_mod
use ufo_geovals_mod
use ufo_basis_mod,     only: ufo_basis
use vert_interp_mod
use obsspace_mod
use missing_values_mod
use ufo_gnssro_diffphase_utils_mod

use gnssro_mod_conf
use logger_mod, only: oops_log

implicit none
public             :: ufo_gnssro_diffphaseropp2d
private
  !> Fortran derived type for gnssro trajectory
type :: ufo_gnssro_diffphaseropp2d
  type(gnssro_conf)  :: roconf
  real(kind_real), allocatable  :: obsLon2d(:), obsLat2d(:)  !2d location
  contains
    procedure :: setup     => ufo_gnssro_diffphaseropp2d_setup
    procedure :: simobs    => ufo_gnssro_diffphaseropp2d_simobs
end type ufo_gnssro_diffphaseropp2d

contains

! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_setup(self, f_conf, c_size)
  implicit none
  class(ufo_gnssro_diffphaseropp2d), intent(inout) :: self
  type(fckit_configuration),   intent(in)    :: f_conf
  integer,                     intent(in)    :: c_size ! 1d obsspace vector length

  call gnssro_conf_setup(self%roconf, f_conf)

  allocate(self%obsLon2d(c_size*self%roconf%n_horiz))
  allocate(self%obsLat2d(c_size*self%roconf%n_horiz))

  self%obsLon2d = 0.0
  self%obsLat2d = 0.0

end subroutine ufo_gnssro_diffphaseropp2d_setup

! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_simobs(self, geovals, obss, hofx)
  use ropp_fm_types, only: State2dFM, State1dFM
  use ropp_fm_types, only: Obs1dBangle
  use ropp_fm, only: ropp_fm_pro_2d
  use typesizes,     only: wp => EightByteReal
  use datetimetypes, only: dp

  implicit none

  ! Subroutine arguments
  class(ufo_gnssro_diffphaseropp2d), intent(in)    :: self
  type(ufo_geovals),           intent(in)    :: geovals
  real(kind_real),             intent(inout) :: hofx(:)
  type(c_ptr), value,          intent(in)    :: obss

  ! Local variables
  real(c_double)                             :: missing

  type(State2dFM)                    :: x
  type(State1dFM)                    :: x1d
  type(Obs1dBangle)                  :: y

  character(len=*), parameter   :: myname_="ufo_gnssro_diffphaseropp2d_simobs"
  integer, parameter            :: max_string = 800
  character(max_string)         :: err_msg
  integer                       :: nlev, nlocs, iobs, nvprof
  integer                       :: iflip, i
  integer                       :: iVar                                         ! Loop counter, variable number
  integer                       :: iHydro                                       ! Loop counter, hydrometeor species number
  type(ufo_geoval), pointer     :: t, q, prs, gph, gph_sfc
  type(ufo_geoval), pointer     :: mixr, mrcl, mrcf, mrrain, mrsnow, mrcrain, mrcsnow
  real(kind_real), allocatable  :: obsImpP(:),obsLocR(:),obsGeoid(:),obsAzim(:) ! nlocs
  real(kind_real), allocatable  :: obsLat(:),obsLon(:)                          ! nlocs
  integer                       :: non_ideal                                    ! Use compressible equations to account of non-ideal gas effects
  integer                       :: n_horiz                                      ! The number of horizontal points used to compose the 2D plane
  logical                       :: spline_int                                   ! Flag to indicate if spline interpolation should be used
  integer                       :: ispline                                      ! The number of sub-divisions of the vertical levels for spline interpolation
  real(kind_real)               :: dtheta                                       ! Angular separation between horizontal points used to compose the 2D plane
  real(kind_real)               :: top_2d                                       ! The point below which we use the 2D calculation
  real(kind_real)                    :: ob_time
  integer, allocatable, dimension(:) :: ichk
  ! Hard coding of the hydrometeor species names to be used in the obs diagnostics
  ! This reflects the order of the hydrometeor species in the ROPP code
  character(len=20), parameter  :: hydrometeor_species(6) = &
    [character(len=20) :: "dphi_cloud_frozen", "dphi_cloud_liquid", "dphi_rain", &
                          "dphi_snow", "dphi_conv_rain", "dphi_conv_snow" ]
  real(kind_real), allocatable  :: dphi_hydro(:,:)  ! Array to hold the differential phase contributions from
                                                    ! each hydrometeor species

  n_horiz = self%roconf%n_horiz
  dtheta  = self%roconf%dtheta
  top_2d  = self%roconf%top_2d
  non_ideal = self%roconf%use_compress
  spline_int = self%roconf%spline_interp
  ispline = self%roconf%i_spline

  write(err_msg, "(2A)") myname_, ": begin"
  call oops_log%trace(err_msg)

! get variables from geovals
  call ufo_geovals_get_var(geovals, var_ts,    t)         ! temperature
  call ufo_geovals_get_var(geovals, var_q,     q)         ! specific humidity
  call ufo_geovals_get_var(geovals, var_prs,   prs)       ! pressure
  call ufo_geovals_get_var(geovals, var_z,     gph)       ! geopotential height
  call ufo_geovals_get_var(geovals, var_sfc_geomz, gph_sfc)   ! surface geopotential height
  call ufo_geovals_get_var(geovals, var_mixr, mixr)       ! Water vapour mixing ratio (kg/kg)
  call ufo_geovals_get_var(geovals, var_mrcl, mrcl)       ! cloud liquid water mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcf, mrcf)       ! cloud frozen water mixing ratio
  call ufo_geovals_get_var(geovals, var_mrrain, mrrain)   ! rain mixing ratio
  call ufo_geovals_get_var(geovals, var_mrsnow, mrsnow)   ! snow mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcrain, mrcrain) ! convective rain rate mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcsnow, mrcsnow) ! convective snow rate mixing ratio

! check if the number of geoval profiles is correct
  if (t%nprofiles /= size(hofx)*n_horiz .or. q%nprofiles /= size(hofx)*n_horiz .or. &
      prs%nprofiles /= size(hofx)*n_horiz .or. gph%nprofiles /= size(hofx)*n_horiz .or. &
      gph_sfc%nprofiles /= size(hofx)*n_horiz .or. mixr%nprofiles /= size(hofx)*n_horiz .or. &
      mrcl%nprofiles /= size(hofx)*n_horiz .or. mrcf%nprofiles /= size(hofx)*n_horiz .or. &
      mrrain%nprofiles /= size(hofx)*n_horiz .or. mrsnow%nprofiles /= size(hofx)*n_horiz .or. &
      mrcrain%nprofiles /= size(hofx)*n_horiz .or. mrcsnow%nprofiles /= size(hofx)*n_horiz ) then
     write(err_msg,*) myname_, " error: npaths inconsistent!"
     call abor1_ftn(err_msg)
  end if

  missing = missing_value(missing)
  nlev    = t%nval ! number of model levels
  nlocs   = obsspace_get_nlocs(obss)

  iflip = 0
  if (nlocs > 0) then
    if (prs%vals(1,1) < prs%vals(prs%nval,1) ) then
      iflip = 1
      write(err_msg,"(a)") "  ufo_gnssro_diffphaseropp2d_simobs:"//new_line("a")//                     &
                           "  Model vertical height profile is in descending order,"//new_line("a")// &
                           "  but ROPP requires it to be ascending order, need flip"
      call oops_log%debug(err_msg)
    end if
  end if

! set obs space struture
  allocate(obsLon(nlocs))
  allocate(obsLat(nlocs))
  allocate(obsImpP(nlocs))
  allocate(obsLocR(nlocs))
  allocate(obsGeoid(nlocs))
  allocate(obsAzim(nlocs))

  call obsspace_get_db(obss, "MetaData", "longitude",               obsLon)
  call obsspace_get_db(obss, "MetaData", "latitude",                obsLat)
  call obsspace_get_db(obss, "MetaData", "impactParameterRO",       obsImpP)
  call obsspace_get_db(obss, "MetaData", "earthRadiusCurvature",    obsLocR)
  call obsspace_get_db(obss, "MetaData", "geoidUndulation",         obsGeoid)
  call obsspace_get_db(obss, "MetaData", "sensorAzimuthAngle",      obsAzim)

  nvprof  = 1  ! no. of bending angles in profile
  ob_time = 0.0
  allocate(ichk(nvprof))
  ichk(:) = 0
  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs: begin observation loop, nlocs =  ", nlocs
  call oops_log%trace(err_msg)

  if (self%roconf%produce_hydro) then
    allocate(dphi_hydro(size(hydrometeor_species), nlocs))
    dphi_hydro(:,:) = 0.0
  end if

! loop through the obs
  obs_loop: do iobs = 1, nlocs

    call init_diffphase_statevec(self%obsLon2d( (iobs-1)*n_horiz+1:iobs*n_horiz ), &
                                 self%obsLat2d( (iobs-1)*n_horiz+1:iobs*n_horiz ), &
                                 t%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),       &
                                 q%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),       &
                                 prs%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),     &
                                 gph%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),     &
                                 mrcl%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                 mrcf%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                 mrrain%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                 mrsnow%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                 mrcrain%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                 mrcsnow%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                 nlev, x, n_horiz, dtheta, iflip, non_ideal,      &
                                 spline_int, ispline)
    call init_diffphase_obvec(nvprof,         &
                              obsImpP(iobs),  &
                              obsLat(iobs),   &
                              obsLon(iobs),   &
                              obsLocR(iobs),  &
                              obsGeoid(iobs), &
                              y)

    call ropp_fm_pro_2d(x, y, top_2d)

!   hack -- handling ropp missing value
    do iHydro = 1, n_hydro
      if (y%dphi(iHydro, nvprof) < -900.0_wp ) then
        y%dphi(iHydro, nvprof) = missing
      end if
    end do
!   hack -- handling ropp missing value

    hofx(iobs) = y%dphi(n_hydro, nvprof)  ! nvprof is just one point

    if (self%roconf%produce_hydro) then
      do iHydro = 1, size(hydrometeor_species)
        dphi_hydro(iHydro, iobs) = y%dphi(iHydro, nvprof)
      end do
    end if

!   deallocate ropp structures
    call diffphase_tidy_up(x,y)

  end do obs_loop

! Output the profiles of each hydrometeor species as an obs diagnostic
! These are stored in y as the first six columns of the dphi array,
! in the order of the hydrometeor_species array defined above
  if ( self % roconf % produce_hydro ) then
    do iHydro = 1, size(hydrometeor_species)
      call obsspace_put_db(obss, "ObsDiags", trim(hydrometeor_species(iHydro)), dphi_hydro(iHydro,:))
    end do
  end if

  deallocate(obsLat)
  deallocate(obsLon)
  deallocate(obsImpP)
  deallocate(obsLocR)
  deallocate(obsGeoid)
  deallocate(obsAzim)
  deallocate(ichk)

  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs: complete"
  call oops_log%trace(err_msg)

end subroutine ufo_gnssro_diffphaseropp2d_simobs
! ------------------------------------------------------------------------------

end module ufo_gnssro_diffphaseropp2d_mod
