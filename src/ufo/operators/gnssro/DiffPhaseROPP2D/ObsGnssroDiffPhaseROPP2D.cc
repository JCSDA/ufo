/*
 * (C) Copyright 2026 Met Office
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ufo/operators/gnssro/DiffPhaseROPP2D/ObsGnssroDiffPhaseROPP2D.h"

#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "ioda/ObsVector.h"

#include "oops/base/Locations.h"
#include "oops/base/Variables.h"
#include "oops/interface/SampledLocations.h"
#include "oops/util/Logger.h"

#include "ufo/GeoVaLs.h"
#include "ufo/ObsDiagnostics.h"
#include "ufo/ObsTraits.h"
#include "ufo/SampledLocations.h"

namespace ufo {

// -----------------------------------------------------------------------------
static ObsOperatorMaker<ObsGnssroDiffPhaseROPP2D>
  makerGnssroDiffPhaseROPP2D_("GnssroDiffPhaseROPP2D");
// -----------------------------------------------------------------------------

ObsGnssroDiffPhaseROPP2D::ObsGnssroDiffPhaseROPP2D(const ioda::ObsSpace & odb,
                                                   const Parameters_ & params)
  : ObsOperatorBase(odb), keyOperGnssroDiffPhaseROPP2D_(0), odb_(odb), varin_(),
    nhoriz_(params.options.value().nHoriz), dtheta_(params.options.value().dtheta)
{
  const std::vector<std::string> vv{"air_temperature", "water_vapor_mixing_ratio_wrt_moist_air",
                                    "air_pressure", "geopotential_height",
                                    "height_above_mean_sea_level_at_surface",
                                    "water_vapor_mixing_ratio_wrt_dry_air",
                                    "cloud_liquid_mixing_ratio_wrt_dry_air",
                                    "cloud_frozen_mixing_ratio_wrt_dry_air",
                                    "rain_mixing_ratio_wrt_dry_air",
                                    "snow_mixing_ratio_wrt_dry_air",
                                    "convective_rain_rate_mixing_ratio_wrt_dry_air",
                                    "convective_snow_rate_mixing_ratio_wrt_dry_air"};

  varin_.reset(new oops::Variables(vv));

  ufo_gnssro_diffphaseropp2d_setup_f90(keyOperGnssroDiffPhaseROPP2D_,
                                       params.options.value().toConfiguration(), odb_.nlocs());
  oops::Log::trace() << "ObsGnssroDiffPhaseROPP2D constructor done." << std::endl;
}

// -----------------------------------------------------------------------------

ObsGnssroDiffPhaseROPP2D::~ObsGnssroDiffPhaseROPP2D() {
  ufo_gnssro_diffphaseropp2d_delete_f90(keyOperGnssroDiffPhaseROPP2D_);
  oops::Log::trace() << "ObsGnssroDiffPhaseROPP2D destructor done" << std::endl;
}

// -----------------------------------------------------------------------------

void ObsGnssroDiffPhaseROPP2D::simulateObs(const GeoVaLs & gom, ioda::ObsVector & ovec,
                                           ObsDiagnostics & obsdiags,
                                           const QCFlags_t & qc_flags) const {
  ufo_gnssro_diffphaseropp2d_simobs_f90(keyOperGnssroDiffPhaseROPP2D_, gom.toFortran(), odb_,
                                        ovec.size(), ovec.toFortran());
  oops::Log::trace() << "ObsGnssroDiffPhaseROPP2D::simulateObs done" <<  std::endl;
}

// -----------------------------------------------------------------------------
ObsGnssroDiffPhaseROPP2D::Locations_
ObsGnssroDiffPhaseROPP2D::locations() const {
  typedef oops::SampledLocations<ObsTraits> SampledLocations_;

  std::vector<float> lons(odb_.nlocs()*nhoriz_);
  std::vector<float> lats(odb_.nlocs()*nhoriz_);
  std::vector<util::DateTime> times(odb_.nlocs()*nhoriz_);

  std::vector<util::DateTime> times_notduplicated(odb_.nlocs());
  odb_.get_db("MetaData", "dateTime", times_notduplicated);
  for (size_t jloc = 0; jloc < odb_.nlocs(); ++jloc) {
    for (size_t jhoriz = 0; jhoriz < nhoriz_; ++jhoriz) {
      times[jloc*nhoriz_ + jhoriz] = times_notduplicated[jloc];
    }
  }
  if (!lons.empty()) {
    ufo_gnssro_diffphase_2d_locs_init_f90(keyOperGnssroDiffPhaseROPP2D_,
                                        odb_,
                                        lons.size(),
                                        lons[0],
                                        lats[0]);
  }

  std::vector<util::Range<size_t>> pathsGroupedByLocation(odb_.nlocs());
  for (size_t jloc = 0; jloc < odb_.nlocs(); ++jloc) {
    pathsGroupedByLocation[jloc].begin = jloc * nhoriz_;
    pathsGroupedByLocation[jloc].end = (jloc + 1) * nhoriz_;
  }

  return SampledLocations_(
          std::make_unique<SampledLocations>(lons, lats, times, odb_.distribution(),
                                             std::move(pathsGroupedByLocation)));
}

// -----------------------------------------------------------------------------

void ObsGnssroDiffPhaseROPP2D::computeReducedVars(const oops::Variables & reducedVars,
                                                  GeoVaLs & /*geovals*/) const {
  // No method for reducing the set of nhoriz_ profiles sampling each location into a single profile
  // has been implemented so far, so when this obs operator is in use, neither it nor any obs
  // filters or bias predictors can request variables in the reduced format.
  if (reducedVars.size() != 0)
    throw eckit::NotImplemented("ObsGnssroDiffPhaseROPP2D is unable to compute the reduced "
                                "representation of GeoVaLs", Here());
}

// -----------------------------------------------------------------------------

void ObsGnssroDiffPhaseROPP2D::print(std::ostream & os) const {
  os << "ObsGnssroDiffPhaseROPP2D::print not implemented";
}

// -----------------------------------------------------------------------------

}  // namespace ufo
