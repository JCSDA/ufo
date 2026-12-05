! (C) Copyright 2026 Met Office
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

!> Fortran module for gnssro differential phase ropp2d tangent linear and adjoint
!> following the ROPP implementation

module ufo_gnssro_diffphaseropp2d_tlad_mod

use fckit_configuration_module, only: fckit_configuration
use kinds
use ufo_vars_mod
use ufo_geovals_mod
use vert_interp_mod
use ufo_basis_tlad_mod,  only: ufo_basis_tlad
use obsspace_mod
use gnssro_mod_conf
use missing_values_mod
use ufo_gnssro_diffphase_utils_mod
use logger_mod, only: oops_log

implicit none

private
public :: ufo_gnssro_diffphaseropp2d_tlad

integer, parameter         :: max_string=800

!> Fortran derived type for gnssro differential phase
type, extends(ufo_basis_tlad)   ::  ufo_gnssro_diffphaseropp2d_tlad
  private
  integer                       :: nval, nlocs
  real(kind_real), allocatable  :: prs(:,:), t(:,:), q(:,:), gph(:,:), gph_sfc(:,:)
  real(kind_real), allocatable  :: mrcl(:,:), mrcf(:,:), mrrain(:,:), mrsnow(:,:)
  real(kind_real), allocatable  :: mrcrain(:,:), mrcsnow(:,:)
  integer                       :: iflip        ! geoval ascending order flag
  type(gnssro_conf)             :: roconf       ! ro configuration
  real(kind_real), allocatable  :: obsLon2d(:), obsLat2d(:)  !2d locations - nlocs*n_horiz
  contains
    procedure :: setup      => ufo_gnssro_diffphaseropp2d_tlad_setup
    procedure :: delete     => ufo_gnssro_diffphaseropp2d_tlad_delete
    procedure :: settraj    => ufo_gnssro_diffphaseropp2d_tlad_settraj
    procedure :: simobs_tl  => ufo_gnssro_diffphaseropp2d_simobs_tl
    procedure :: simobs_ad  => ufo_gnssro_diffphaseropp2d_simobs_ad
end type ufo_gnssro_diffphaseropp2d_tlad

contains

! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_tlad_setup(self, f_conf)
  implicit none
  class(ufo_gnssro_diffphaseropp2d_tlad), intent(inout) :: self
  type(fckit_configuration), intent(in)           :: f_conf

  call gnssro_conf_setup(self%roconf,f_conf)

end subroutine ufo_gnssro_diffphaseropp2d_tlad_setup

! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_tlad_settraj(self, geovals, obss)

  implicit none
  class(ufo_gnssro_diffphaseropp2d_tlad), intent(inout) :: self
  type(ufo_geovals),                intent(in)    :: geovals
  type(c_ptr), value,               intent(in)    :: obss
  character(len=*), parameter   :: myname_="ufo_gnssro_diffphaseropp2d_tlad_settraj"
  character(max_string)         :: err_msg
  type(ufo_geoval), pointer     :: t, q, prs, gph, gph_sfc
  type(ufo_geoval), pointer     :: mixr, mrcl, mrcf, mrrain, mrsnow, mrcrain, mrcsnow
  integer                       :: i, kerror
  real(kind_real), allocatable  :: obsAzim(:)                    ! nlocs
  real(kind_real), allocatable  :: obsLat(:), obsLon(:)          ! nlocs
  real(kind_real), allocatable  :: obsLonnh(:),obsLatnh(:)       ! n_horiz
  integer                       :: n_horiz
  real(kind_real)               :: dtheta

  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_tlad_settraj: begin"
  call oops_log%trace(err_msg)

! get model state variables from geovals
  call ufo_geovals_get_var(geovals, var_ts,    t)         ! temperature
  call ufo_geovals_get_var(geovals, var_q,     q)         ! specific humidity
  call ufo_geovals_get_var(geovals, var_prs,   prs)       ! pressure
  call ufo_geovals_get_var(geovals, var_z,     gph)       ! geopotential height
  call ufo_geovals_get_var(geovals, var_sfc_geomz, gph_sfc)   ! surface geopotential height
  call ufo_geovals_get_var(geovals, var_mrcl, mrcl)       ! cloud liquid water mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcf, mrcf)       ! cloud frozen water mixing ratio
  call ufo_geovals_get_var(geovals, var_mrrain, mrrain)   ! rain mixing ratio
  call ufo_geovals_get_var(geovals, var_mrsnow, mrsnow)   ! snow mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcrain, mrcrain) ! convective rain rate mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcsnow, mrcsnow) ! convective snow rate mixing ratio
  call self%delete()

  self%nval    = prs%nval
  self%nlocs   = obsspace_get_nlocs(obss)
  self%iflip   = 0

  n_horiz = self%roconf%n_horiz
  dtheta  = self%roconf%dtheta

  if (self%nlocs > 0) then
    if (prs%vals(1,1) < prs%vals(prs%nval,1) ) then
      self%iflip = 1
      write(err_msg,"(a)") "  ufo_gnssro_diffphaseropp2d_tlad_settraj:"//new_line("a")//                 &
                           "  Model vertical height profile is in descending order,"//new_line("a")// &
                           "  but ROPP requires it to be ascending order, need flip"
      call oops_log%debug(err_msg)
    end if
  end if

  allocate(self%obsLat2d(self%nlocs*n_horiz))
  allocate(self%obsLon2d(self%nlocs*n_horiz))

  allocate(obsLon(self%nlocs))
  allocate(obsLat(self%nlocs))
  allocate(obsAzim(self%nlocs))

  call obsspace_get_db(obss, "MetaData", "longitude",          obsLon)
  call obsspace_get_db(obss, "MetaData", "latitude",           obsLat)
  call obsspace_get_db(obss, "MetaData", "sensorAzimuthAngle", obsAzim)

  allocate(obsLatnh(n_horiz))
  allocate(obsLonnh(n_horiz))

  do i = 1, self%nlocs
     call ropp_fm_2d_plane(obsLat(i),obsLon(i),obsAzim(i),dtheta,n_horiz,obsLatnh,obsLonnh,kerror)
     self%obsLon2d((i-1)*n_horiz+1:i*n_horiz) =  obsLonnh
     self%obsLat2d((i-1)*n_horiz+1:i*n_horiz) =  obsLatnh
  end do

  deallocate(obsLat)
  deallocate(obsLon)
  deallocate(obsLonnh)
  deallocate(obsLatnh)
  deallocate(obsAzim)

  allocate(self%t(self%nval,self%nlocs*n_horiz))
  allocate(self%q(self%nval,self%nlocs*n_horiz))
  allocate(self%prs(self%nval,self%nlocs*n_horiz))
  allocate(self%gph(self%nval,self%nlocs*n_horiz))
  allocate(self%gph_sfc(1,self%nlocs*n_horiz))
  allocate(self%mrcl(self%nval,self%nlocs*n_horiz))
  allocate(self%mrcf(self%nval,self%nlocs*n_horiz))
  allocate(self%mrrain(self%nval,self%nlocs*n_horiz))
  allocate(self%mrsnow(self%nval,self%nlocs*n_horiz))
  allocate(self%mrcrain(self%nval,self%nlocs*n_horiz))
  allocate(self%mrcsnow(self%nval,self%nlocs*n_horiz))

! allocate
  self%gph     = gph%vals
  self%t       = t%vals
  self%q       = q%vals
  self%prs     = prs%vals
  self%gph_sfc = gph_sfc%vals
  self%mrcl    = mrcl%vals
  self%mrcf    = mrcf%vals
  self%mrrain  = mrrain%vals
  self%mrsnow  = mrsnow%vals
  self%mrcrain = mrcrain%vals
  self%mrcsnow = mrcsnow%vals

  self%ltraj   = .true.

  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_tlad_settraj: complete"
  call oops_log%trace(err_msg)

end subroutine ufo_gnssro_diffphaseropp2d_tlad_settraj

! ------------------------------------------------------------------------------
! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_simobs_tl(self, geovals, hofx, obss)

  use ropp_fm_types, only: State2dFM, State1dFM
  use ropp_fm_types, only: Obs1dBangle
  use ropp_fm, only: ropp_fm_pro_2d_tl
  use datetimetypes, only: dp
  implicit none
  class(ufo_gnssro_diffphaseropp2d_tlad), intent(in)    :: self
  type(ufo_geovals),                intent(in)    :: geovals   ! perturbed quantities
  real(kind_real),                  intent(inout) :: hofx(:)
  type(c_ptr),   value,             intent(in)    :: obss
  real(c_double)                                  :: missing

  type(State2dFM)                 :: x,x_tl
  type(Obs1dBangle)               :: y,y_tl

  integer                         :: iobs,nlev, nlocs,nvprof

  character(len=*), parameter  :: myname_="ufo_gnssro_diffphaseropp2d_simobs_tl"
  character(max_string)        :: err_msg
  type(ufo_geoval), pointer    :: t_d, q_d, prs_d, gph_d
  type(ufo_geoval), pointer    :: mrcl_d, mrcf_d, mrrain_d, mrsnow_d, mrcrain_d, mrcsnow_d

  real(kind_real), allocatable  :: obsImpP(:),obsLocR(:),obsGeoid(:),obsAzim(:) !nlocs
  real(kind_real), allocatable  :: obsLat(:),obsLon(:)                          !nlocs
  integer                       :: n_horiz
  integer                       :: non_ideal                                    ! Use compressible equations to account of non-ideal gas effects
  real(kind_real)               :: dtheta
  logical                       :: spline_int                                   ! Flag to indicate if spline interpolation should be used
  integer                       :: ispline                                      ! The number of sub-divisions of the vertical levels for spline interpolation
  real(kind_real)               :: top_2d
  real(kind_real)               :: ob_time
  integer                       :: i

  missing = missing_value(missing)

  n_horiz = self%roconf%n_horiz
  dtheta  = self%roconf%dtheta
  top_2d  = self%roconf%top_2d
  non_ideal = self%roconf%use_compress
  spline_int = self%roconf%spline_interp
  ispline = self%roconf%i_spline

  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs_tl: begin"
  call oops_log%trace(err_msg)

! check if trajectory was set
  if (.not. self%ltraj) then
     write(err_msg,*) myname_, " trajectory wasnt set!"
     call abor1_ftn(err_msg)
  end if

! get variables from geovals
  call ufo_geovals_get_var(geovals, var_ts,    t_d)         ! temperature
  call ufo_geovals_get_var(geovals, var_q,     q_d)         ! specific humidity
  call ufo_geovals_get_var(geovals, var_prs,   prs_d)       ! pressure
  call ufo_geovals_get_var(geovals, var_z,     gph_d)       ! geopotential height
  call ufo_geovals_get_var(geovals, var_mrcl, mrcl_d)       ! cloud liquid water mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcf, mrcf_d)       ! cloud frozen water mixing ratio
  call ufo_geovals_get_var(geovals, var_mrrain, mrrain_d)   ! rain mixing ratio
  call ufo_geovals_get_var(geovals, var_mrsnow, mrsnow_d)   ! snow mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcrain, mrcrain_d) ! convective rain rate mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcsnow, mrcsnow_d) ! convective snow rate mixing ratio

! check if the number of geoval profiles is correct
  if (t_d%nprofiles /= size(hofx)*n_horiz .or. q_d%nprofiles /= size(hofx)*n_horiz .or. &
      prs_d%nprofiles /= size(hofx)*n_horiz .or. gph_d%nprofiles /= size(hofx)*n_horiz .or. &
      mrcl_d%nprofiles /= size(hofx)*n_horiz .or. mrcf_d%nprofiles /= size(hofx)*n_horiz .or. &
      mrrain_d%nprofiles /= size(hofx)*n_horiz .or. mrsnow_d%nprofiles /= size(hofx)*n_horiz .or. &
      mrcrain_d%nprofiles /= size(hofx)*n_horiz .or. mrcsnow_d%nprofiles /= size(hofx)*n_horiz) then
     write(err_msg,*) myname_, " error: npaths inconsistent!"
     call abor1_ftn(err_msg)
  end if

  nlev    = self%nval
  nlocs   = self%nlocs

! set obs space struture
  allocate(obsLon(nlocs))
  allocate(obsLat(nlocs))
  allocate(obsImpP(nlocs))
  allocate(obsLocR(nlocs))
  allocate(obsGeoid(nlocs))
  allocate(obsAzim(nlocs))

  call obsspace_get_db(obss, "MetaData", "longitude",            obsLon)
  call obsspace_get_db(obss, "MetaData", "latitude",             obsLat)
  call obsspace_get_db(obss, "MetaData", "impactParameterRO",    obsImpP)
  call obsspace_get_db(obss, "MetaData", "earthRadiusCurvature", obsLocR)
  call obsspace_get_db(obss, "MetaData", "geoidUndulation",      obsGeoid)
  call obsspace_get_db(obss, "MetaData", "sensorAzimuthAngle",   obsAzim)

  nvprof  = 1  ! no. of bending angles in profile
  ob_time = 0.0

! loop through the obs
  obs_loop: do iobs = 1, nlocs   ! order of loop doesn't matter

!   map the trajectory to ROPP 2D structure x
    call init_diffphase_statevec(self%obsLon2d( (iobs-1)*n_horiz+1:iobs*n_horiz ), &
                                self%obsLat2d( (iobs-1)*n_horiz+1:iobs*n_horiz ), &
                                self%t(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                self%q(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                self%prs(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                self%gph(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                self%mrcl(:,(iobs-1)*n_horiz+1:iobs*n_horiz),      &
                                self%mrcf(:,(iobs-1)*n_horiz+1:iobs*n_horiz),      &
                                self%mrrain(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                self%mrsnow(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                self%mrcrain(:,(iobs-1)*n_horiz+1:iobs*n_horiz),   &
                                self%mrcsnow(:,(iobs-1)*n_horiz+1:iobs*n_horiz),   &
                                nlev, x, n_horiz, dtheta, self%iflip, non_ideal, &
                                spline_int, ispline)

    call init_diffphase_statevec(self%obsLon2d( (iobs-1)*n_horiz+1:iobs*n_horiz ), &
                                self%obsLat2d( (iobs-1)*n_horiz+1:iobs*n_horiz ), &
                                t_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                q_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                prs_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                gph_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                mrcl_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),      &
                                mrcf_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),      &
                                mrrain_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                mrsnow_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                mrcrain_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),   &
                                mrcsnow_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),   &
                                nlev, x_tl, n_horiz, dtheta, self%iflip, non_ideal, &
                                spline_int, ispline)

!   set both y and y_tl structures
    call init_diffphase_obvec_tlad(iobs, &
                                  nvprof, &
                                  obsImpP(iobs), &
                                  obsLat(iobs), &
                                  obsLon(iobs), &
                                  obsLocR(iobs), &
                                  obsGeoid(iobs), &
                                  y, &
                                  y_tl)

!   now call TL of forward model
    call ropp_fm_pro_2d_tl(x, x_tl, y, y_tl, top_2d)

    hofx(iobs) = y_tl % dphi(n_hydro, nvprof) ! this will need to change if profile is passed

!   tidy up -deallocate ropp structures
    call diffphase_tidy_up_tlad(x, x_tl, y, y_tl)

  end do obs_loop

! tidy up - deallocate obsspace structures
  deallocate(obsLat)
  deallocate(obsLon)
  deallocate(obsImpP)
  deallocate(obsLocR)
  deallocate(obsGeoid)
  deallocate(obsAzim)

  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs_tl: complete"
  call oops_log%trace(err_msg)

end subroutine ufo_gnssro_diffphaseropp2d_simobs_tl

! ------------------------------------------------------------------------------
! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_simobs_ad(self, geovals, hofx, obss)

  use ropp_fm_types, only: State2dFM, State1dFM
  use ropp_fm_types, only: Obs1dBangle
  use typesizes,     only: wp => EightByteReal
  use datetimetypes, only: dp
  use ropp_fm, only: ropp_fm_pro_2d_ad

  implicit none
  class(ufo_gnssro_diffphaseropp2d_tlad), intent(in)    :: self
  type(ufo_geovals),                intent(inout) :: geovals   ! perturbed quantities
  real(kind_real),                  intent(in)    :: hofx(:)
  type(c_ptr),  value,              intent(in)    :: obss
  real(c_double)              :: missing

  type(ufo_geoval), pointer :: t_d, q_d, prs_d, gph_d
  type(ufo_geoval), pointer :: mrcl_d, mrcf_d, mrrain_d, mrsnow_d, mrcrain_d, mrcsnow_d

  real(kind_real),    allocatable :: obsLat(:), obsLon(:), obsImpP(:), obsLocR(:), obsGeoid(:)
  real(kind_real),    allocatable :: obsAzim(:)
  type(State2dFM)                 :: x, x_ad
  type(Obs1dBangle)               :: y, y_ad
  integer                         :: iobs,nlev,nlocs,nvprof
  character(len=*), parameter     :: myname_="ufo_gnssro_diffphaseropp2d_simobs_ad"
  character(max_string)           :: err_msg
  integer                         :: n_horiz
  real(kind_real)                 :: dtheta
  logical                         :: spline_int                                   ! Flag to indicate if spline interpolation should be used
  integer                         :: ispline                                      ! The number of sub-divisions of the vertical levels for spline interpolation
  real(kind_real)                 :: ob_time
  integer                         :: i
  integer                         :: non_ideal                                    ! Use compressible equations to account of non-ideal gas effects
  real(kind_real)                 :: top_2d

  n_horiz = self%roconf%n_horiz
  dtheta  = self%roconf%dtheta
  non_ideal = self%roconf%use_compress
  spline_int = self%roconf%spline_interp
  ispline = self%roconf%i_spline
  top_2d  = self%roconf%top_2d

  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs_ad: begin"
  call oops_log%trace(err_msg)

! check if trajectory was set
  if (.not. self%ltraj) then
     write(err_msg,*) myname_, " trajectory wasnt set!"
     call abor1_ftn(err_msg)
  end if

! get variables from geovals
  call ufo_geovals_get_var(geovals, var_ts,    t_d)         ! temperature
  call ufo_geovals_get_var(geovals, var_q,     q_d)         ! specific humidity
  call ufo_geovals_get_var(geovals, var_prs,   prs_d)       ! pressure
  call ufo_geovals_get_var(geovals, var_z,     gph_d)       ! geopotential height
  call ufo_geovals_get_var(geovals, var_mrcl, mrcl_d)       ! cloud liquid water mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcf, mrcf_d)       ! cloud frozen water mixing ratio
  call ufo_geovals_get_var(geovals, var_mrrain, mrrain_d)   ! rain mixing ratio
  call ufo_geovals_get_var(geovals, var_mrsnow, mrsnow_d)   ! snow mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcrain, mrcrain_d) ! convective rain rate mixing ratio
  call ufo_geovals_get_var(geovals, var_mrcsnow, mrcsnow_d) ! convective snow rate mixing ratio

! check if the number of geoval profiles is correct
  if (t_d%nprofiles /= size(hofx)*n_horiz .or. q_d%nprofiles /= size(hofx)*n_horiz .or. &
      prs_d%nprofiles /= size(hofx)*n_horiz .or. gph_d%nprofiles /= size(hofx)*n_horiz .or. &
      mrcl_d%nprofiles /= size(hofx)*n_horiz .or. mrcf_d%nprofiles /= size(hofx)*n_horiz .or. &
      mrrain_d%nprofiles /= size(hofx)*n_horiz .or. mrsnow_d%nprofiles /= size(hofx)*n_horiz .or. &
      mrcrain_d%nprofiles /= size(hofx)*n_horiz .or. mrcsnow_d%nprofiles /= size(hofx)*n_horiz) then
     write(err_msg,*) myname_, " error: npaths inconsistent!"
     call abor1_ftn(err_msg)
  end if

  nlev    = self%nval
  nlocs   = self%nlocs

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

  missing = missing_value(missing)

! loop through the obs
  nvprof  = 1  ! no. of bending angles in profile
  ob_time = 0.0

  obs_loop: do iobs = 1, nlocs

    if (hofx(iobs) /= missing_value(hofx(iobs))) then

!     map the trajectory to ROPP structure x
      call init_diffphase_statevec(self%obsLon2d((iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                   self%obsLat2d((iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                   self%t(:,(iobs-1)*n_horiz+1:iobs*n_horiz),       &
                                   self%q(:,(iobs-1)*n_horiz+1:iobs*n_horiz),       &
                                   self%prs(:,(iobs-1)*n_horiz+1:iobs*n_horiz),     &
                                   self%gph(:,(iobs-1)*n_horiz+1:iobs*n_horiz),     &
                                   self%mrcl(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                   self%mrcf(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                   self%mrrain(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                   self%mrsnow(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                   self%mrcrain(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                   self%mrcsnow(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                   nlev, x, n_horiz, dtheta, self%iflip, non_ideal, &
                                   spline_int, ispline)

      call init_diffphase_statevec(self%obsLon2d( (iobs-1)*n_horiz+1:iobs*n_horiz ), &
                                   self%obsLat2d( (iobs-1)*n_horiz+1:iobs*n_horiz ), &
                                   t_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                   q_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),    &
                                   prs_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                   gph_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz),  &
                                   mrcl_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                   mrcf_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                   mrrain_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                   mrsnow_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                   mrcrain_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                   mrcsnow_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
                                   nlev, x_ad, n_horiz, dtheta, self%iflip, non_ideal, &
                                   spline_int, ispline)

!     x_ad is local so initialise to 0.0
      x_ad%temp(:,:) = 0.0_wp
      x_ad%pres(:,:) = 0.0_wp
      x_ad%shum(:,:) = 0.0_wp
      x_ad%geop(:,:) = 0.0_wp
      x_ad%q_lwc(:,:) = 0.0_wp
      x_ad%q_iwc(:,:) = 0.0_wp
      x_ad%q_rwc(:,:) = 0.0_wp
      x_ad%q_swc(:,:) = 0.0_wp
      x_ad%q_rwc_conv(:,:) = 0.0_wp
      x_ad%q_swc_conv(:,:) = 0.0_wp

 !    set both y and y_ad structures
      call init_diffphase_obvec_tlad(iobs, &
                                     nvprof,  &
                                     obsImpP(iobs), &
                                     obsLat(iobs), &
                                     obsLon(iobs), &
                                     obsLocR(iobs), &
                                     obsGeoid(iobs), &
                                     y, &
                                     y_ad)


!     local variable initialise
      y_ad%dphi(:,:) = 0.0_wp

!     now call AD of forward model
      y_ad%dphi(n_hydro, nvprof)  = y_ad%dphi(n_hydro, nvprof) + hofx(iobs)
      call ropp_fm_pro_2d_ad(x, x_ad, y, y_ad, top_2d)

      call init_diffphase_statevec_ad( &
        t_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        q_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        prs_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        gph_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        mrcl_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        mrcf_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        mrrain_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        mrsnow_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        mrcrain_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        mrcsnow_d%vals(:,(iobs-1)*n_horiz+1:iobs*n_horiz), &
        nlev, x_ad, n_horiz,self%iflip)

!     tidy up - deallocate ropp structures
      call diffphase_tidy_up_tlad(x, x_ad, y, y_ad)

    end if  ! end missing value check

  end do obs_loop

! tidy up - deallocate obsspace structures
  deallocate(obsLat)
  deallocate(obsLon)
  deallocate(obsImpP)
  deallocate(obsLocR)
  deallocate(obsGeoid)
  deallocate(obsAzim)

  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs_ad: complete"
  call oops_log%trace(err_msg)

end subroutine ufo_gnssro_diffphaseropp2d_simobs_ad

!-------------------------------------------------------------------------
!-------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_tlad_delete(self)

  implicit none
  class(ufo_gnssro_diffphaseropp2d_tlad), intent(inout) :: self
  character(len=*), parameter :: myname_="ufo_gnssro_diffphaseropp2d_tlad_delete"

  self%nval = 0
  if (allocated(self%prs)) deallocate(self%prs)
  if (allocated(self%t))   deallocate(self%t)
  if (allocated(self%q))   deallocate(self%q)
  if (allocated(self%gph)) deallocate(self%gph)
  if (allocated(self%gph_sfc))  deallocate(self%gph_sfc)
  if (allocated(self%mrcl)) deallocate(self%mrcl)
  if (allocated(self%mrcf)) deallocate(self%mrcf)
  if (allocated(self%mrrain)) deallocate(self%mrrain)
  if (allocated(self%mrsnow)) deallocate(self%mrsnow)
  if (allocated(self%mrcrain)) deallocate(self%mrcrain)
  if (allocated(self%mrcsnow)) deallocate(self%mrcsnow)
  if (allocated(self%obsLat2d)) deallocate(self%obsLat2d)
  if (allocated(self%obsLon2d)) deallocate(self%obsLon2d)

  self%ltraj = .false.

end subroutine ufo_gnssro_diffphaseropp2d_tlad_delete

!-------------------------------------------------------------------------

end module ufo_gnssro_diffphaseropp2d_tlad_mod
