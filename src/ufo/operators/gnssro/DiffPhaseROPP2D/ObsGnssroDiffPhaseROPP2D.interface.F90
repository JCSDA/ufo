! (C) Copyright 2026 Met Office
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

!> Fortran module to handle GNSS-RO observations, calculating differential
!> phase shift, as observed by polarimetric RO instruments.
!> This is similar to the ROPP-2D operator.

module ufo_gnssro_diffphaseropp2d_mod_c

  use fckit_configuration_module, only: fckit_configuration
  use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_float
  use ufo_gnssro_diffphaseropp2d_mod
  use ufo_gnssro_diffphase_2d_locs_mod
  use ufo_geovals_mod
  use ufo_geovals_mod_c, only: ufo_geovals_registry

  implicit none
  private

#define LISTED_TYPE ufo_gnssro_DiffPhaseROPP2D

  !> Linked list interface - defines registry_t type
#include "oops/util/linkedList_i.f"

  !> Global registry
  type(registry_t) :: ufo_gnssro_DiffPhaseROPP2D_registry

  ! ------------------------------------------------------------------------------
contains
  ! ------------------------------------------------------------------------------
  !> Linked list implementation
#include "oops/util/linkedList_c.f"

! ------------------------------------------------------------------------------

subroutine ufo_gnssro_diffphaseropp2d_setup_c(c_key_self, c_conf,c_size) &
    bind(c,name="ufo_gnssro_diffphaseropp2d_setup_f90")
implicit none
integer(c_int), intent(inout)  :: c_key_self
type(c_ptr), value, intent(in) :: c_conf
integer(c_int), intent(in)     :: c_size  ! obsspace vector length

type(ufo_gnssro_DiffPhaseROPP2D), pointer :: self
type(fckit_configuration) :: f_conf

call ufo_gnssro_DiffPhaseROPP2D_registry%setup(c_key_self, self)
f_conf = fckit_configuration(c_conf)

call self%setup(f_conf, c_size)

call f_conf%final()

end subroutine ufo_gnssro_diffphaseropp2d_setup_c

! ------------------------------------------------------------------------------

subroutine ufo_gnssro_diffphaseropp2d_delete_c(c_key_self) &
    bind(c,name="ufo_gnssro_diffphaseropp2d_delete_f90")
implicit none
integer(c_int), intent(inout) :: c_key_self

call ufo_gnssro_DiffPhaseROPP2D_registry%remove(c_key_self)

end subroutine ufo_gnssro_diffphaseropp2d_delete_c

! ------------------------------------------------------------------------------

subroutine ufo_gnssro_diffphaseropp2d_simobs_c(c_key_self, c_key_geovals, &
                                               c_obsspace, c_nobs, c_hofx) &
    bind(c,name="ufo_gnssro_diffphaseropp2d_simobs_f90")

implicit none
integer(c_int),     intent(in)    :: c_key_self
integer(c_int),     intent(in)    :: c_key_geovals
type(c_ptr), value, intent(in)    :: c_obsspace
integer(c_int),     intent(in)    :: c_nobs
real(c_double),     intent(inout) :: c_hofx(c_nobs)

type(ufo_gnssro_DiffPhaseROPP2D),  pointer :: self
type(ufo_geovals), pointer                 :: geovals           ! Geovals object

character(len=*), parameter :: myname_="ufo_gnssro_diffphaseropp2d_simobs_c"

call ufo_gnssro_DiffPhaseROPP2D_registry%get(c_key_self, self)
call ufo_geovals_registry % get(c_key_geovals, geovals)

call self%simobs(geovals, c_obsspace, c_hofx)

end subroutine ufo_gnssro_diffphaseropp2d_simobs_c

! ------------------------------------------------------------------------------
subroutine ufo_gnssro_diffphase_2d_locs_init_c(c_key_self, c_obsspace, c_nlocs, &
                                               c_lons, c_lats) &
    bind(c,name="ufo_gnssro_diffphase_2d_locs_init_f90")
implicit none
integer(c_int),     intent(in)     :: c_key_self
type(c_ptr), value, intent(in)     :: c_obsspace
integer(c_int),     intent(in)     :: c_nlocs
real(c_float),      intent(inout)  :: c_lons(c_nlocs)
real(c_float),      intent(inout)  :: c_lats(c_nlocs)

type(ufo_gnssro_DiffPhaseROPP2D), pointer :: self

call ufo_gnssro_DiffPhaseROPP2D_registry%get(c_key_self, self)
call ufo_gnssro_diffphase_2d_locs_init(self, c_obsspace, c_nlocs, c_lons, c_lats)

end subroutine ufo_gnssro_diffphase_2d_locs_init_c

! ------------------------------------------------------------------------------

end module ufo_gnssro_diffphaseropp2d_mod_c
