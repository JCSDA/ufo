module ufo_gnssro_diffphase_2d_locs_mod

use, intrinsic :: iso_c_binding
use kinds, only : kind_real

implicit none

private
public:: ufo_gnssro_diffphase_2d_locs_init

contains

!-------------------------------------------------------------------------
!-------------------------------------------------------------------------
subroutine ufo_gnssro_diffphase_2d_locs_init(self, obss, nlocs_ext, lons, lats)
  use kinds
  use datetime_mod
  use obsspace_mod
  use ufo_gnssro_diffphaseropp2d_mod, only: ufo_gnssro_diffphaseropp2d

  implicit none

  type(ufo_gnssro_diffphaseropp2d), intent(inout) :: self
  type(c_ptr),  value, intent(in)  :: obss
  integer, intent(in) :: nlocs_ext
  real(c_float), dimension(nlocs_ext), intent(inout) :: lons, lats

  character(len=*),parameter    :: myname = "ufo_gnssro_diffphase_2d_locs_init"

  integer :: i, nlocs
  real(kind_real), dimension(:), allocatable :: lon, lat

! gnss ro data 2d location
  real(kind_real), dimension(:), allocatable :: obsAzim
  real(kind_real), dimension(self%roconf%n_horiz) :: plat_2d, plon_2d
  integer :: kerror

  nlocs = nlocs_ext / self%roconf%n_horiz

  allocate(lon(nlocs), lat(nlocs))
  call obsspace_get_db(obss, "MetaData", "longitude", lon)
  call obsspace_get_db(obss, "MetaData", "latitude", lat)

  allocate(obsAzim(nlocs))
  call obsspace_get_db(obss, "MetaData", "sensorAzimuthAngle", obsAzim)

  !Setup ufo 2d locations
  do i = 1, nlocs
    call ropp_fm_2d_plane(lat(i), lon(i), obsAzim(i), self%roconf%dtheta, self%roconf%n_horiz, plat_2d, plon_2d, kerror)
    lons( (i-1)*self%roconf%n_horiz+1 : i*self%roconf%n_horiz) =  plon_2d
    lats( (i-1)*self%roconf%n_horiz+1 : i*self%roconf%n_horiz) =  plat_2d
    ! Save ufo locs to self
    self%obsLat2d( (i-1)*self%roconf%n_horiz+1 : i*self%roconf%n_horiz) =  plat_2d
    self%obsLon2d( (i-1)*self%roconf%n_horiz+1 : i*self%roconf%n_horiz) =  plon_2d
  end do

  deallocate(lon, lat, obsAzim)

end subroutine ufo_gnssro_diffphase_2d_locs_init

!----------------------------
end module ufo_gnssro_diffphase_2d_locs_mod
