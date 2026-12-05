module ufo_gnssro_diffphase_2d_locs_mod

use, intrinsic :: iso_c_binding
use kinds, only : kind_real
use ufo_gnssro_diffphaseropp2d_mod, only : ufo_gnssro_diffphaseropp2d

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

  implicit none

  type(ufo_gnssro_diffphaseropp2d), intent(inout) :: self
  type(c_ptr),  value, intent(in)  :: obss
  integer, intent(in) :: nlocs_ext
  real(c_float), dimension(nlocs_ext), intent(inout) :: lons, lats

  character(len=*),parameter    :: myname = "ufo_gnssro_diffphase_2d_locs_init"

  integer :: i, nlocs
  real(kind_real), dimension(:), allocatable :: lon, lat

  nlocs = nlocs_ext / self%roconf%n_horiz

  allocate(lon(nlocs), lat(nlocs))
  call obsspace_get_db(obss, "MetaData", "longitude", lon)
  call obsspace_get_db(obss, "MetaData", "latitude", lat)

  !Setup ufo 2d locations
  do i = 1, nlocs
    lons( (i-1)*self%roconf%n_horiz+1 : i*self%roconf%n_horiz) =  lon(i)
    lats( (i-1)*self%roconf%n_horiz+1 : i*self%roconf%n_horiz) =  lat(i)
  end do

  deallocate(lon, lat)

end subroutine ufo_gnssro_diffphase_2d_locs_init

!----------------------------
end module ufo_gnssro_diffphase_2d_locs_mod
