! (C) Copyright 2026 Met Office
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

!> Stubbed Fortran module for gnssro differential phase ropp2d forward operator
!> following the ROPP implementation

module ufo_gnssro_diffphaseropp2d_mod

use fckit_configuration_module, only: fckit_configuration
use kinds
use ufo_vars_mod
use ufo_geovals_mod
use ufo_geovals_mod_c, only: ufo_geovals_registry
use ufo_basis_mod,     only: ufo_basis
use vert_interp_mod
use lag_interp_mod,    only: lag_interp_const, lag_interp_smthWeights
use obsspace_mod
use gnssro_mod_conf
use missing_values_mod
use logger_mod, only: oops_log

implicit none
public             :: ufo_gnssro_diffphaseropp2d
private

!> Fortran derived type for gnssro trajectory
type :: ufo_gnssro_DiffPhaseROPP2D
  type(gnssro_conf)  :: roconf
  real(kind_real), allocatable  :: obsLon2d(:), obsLat2d(:)  !2d location
  contains
    procedure :: setup     => ufo_gnssro_diffphaseropp2d_setup
    procedure :: simobs    => ufo_gnssro_diffphaseropp2d_simobs
end type ufo_gnssro_DiffPhaseROPP2D

contains

! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_setup(self, f_conf, c_size)
  implicit none
  class(ufo_gnssro_DiffPhaseROPP2D), intent(inout) :: self
  type(fckit_configuration), intent(in)      :: f_conf
  integer,                     intent(in)    :: c_size ! 1d obsspace vector length

  call gnssro_conf_setup(self%roconf,f_conf)

  allocate(self%obsLon2d(c_size*self%roconf%n_horiz))
  allocate(self%obsLat2d(c_size*self%roconf%n_horiz))

end subroutine ufo_gnssro_diffphaseropp2d_setup

! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphaseropp2d_simobs(self, geovals, obss, hofx)

  implicit none
  class(ufo_gnssro_DiffPhaseROPP2D), intent(in)    :: self
  type(ufo_geovals),           intent(in)    :: geovals
  type(c_ptr), value,          intent(in)    :: obss
  real(kind_real),             intent(inout) :: hofx(:)

  real(c_double)                             :: missing

  character(len=*), parameter     :: myname_="ufo_gnssro_diffphaseropp2d_simobs"
  integer, parameter              :: max_string = 800
  character(max_string)           :: err_msg
  integer                         :: nlev, nobs, iobs, nvprof, obss_nobs
  type(ufo_geoval), pointer       :: t, q, prs, gph !, gph_sfc
  real(kind_real), allocatable    :: obsLat(:), obsLon(:), obsImpP(:), obsLocR(:), obsGeoid(:)
  integer                         :: n_horiz


  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs: begin"
  call oops_log%trace(err_msg)

  n_horiz = self%roconf%n_horiz

! get variables from geovals
  call ufo_geovals_get_var(geovals, var_ts,    t)         ! temperature
  call ufo_geovals_get_var(geovals, var_q,     q)         ! specific humidity
  call ufo_geovals_get_var(geovals, var_prs,   prs)       ! pressure
  call ufo_geovals_get_var(geovals, var_z,     gph)       ! geopotential height

! check if the number of geoval profiles is correct
  if (t%nprofiles /= size(hofx)*n_horiz .or. q%nprofiles /= size(hofx)*n_horiz .or. &
      prs%nprofiles /= size(hofx)*n_horiz .or. gph%nprofiles /= size(hofx)*n_horiz) then
     write(err_msg,*) myname_, " error: npaths inconsistent!"
     call abor1_ftn(err_msg)
  end if

  missing = missing_value(missing)

  nlev  = t%nval ! number of model levels
  nobs  = obsspace_get_nlocs(obss)

! set obs space struture
  allocate(obsLon(nobs))
  allocate(obsLat(nobs))
  allocate(obsImpP(nobs))
  allocate(obsLocR(nobs))
  allocate(obsGeoid(nobs))

  call obsspace_get_db(obss, "MetaData", "longitude",            obsLon)
  call obsspace_get_db(obss, "MetaData", "latitude",             obsLat)
  call obsspace_get_db(obss, "MetaData", "impactParameterRO",    obsImpP)
  call obsspace_get_db(obss, "MetaData", "earthRadiusCurvature", obsLocR)
  call obsspace_get_db(obss, "MetaData", "geoidUndulation",      obsGeoid)


  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs: begin observation loop, nobs =  ", nobs
  call oops_log%trace(err_msg)

  deallocate(obsLat)
  deallocate(obsLon)
  deallocate(obsImpP)
  deallocate(obsLocR)
  deallocate(obsGeoid)

  write(err_msg,*) "ufo_gnssro_diffphaseropp2d_simobs: complete"
  call oops_log%trace(err_msg)

end subroutine ufo_gnssro_diffphaseropp2d_simobs
! ------------------------------------------------------------------------------

end module ufo_gnssro_diffphaseropp2d_mod
