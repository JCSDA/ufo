/*
 * (C) Copyright 2026 Met Office
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ufo/operators/gnssro/DiffPhaseROPP2D/ObsGnssroDiffPhaseROPP2DTLAD.h"

#include <ostream>
#include <string>
#include <vector>


#include "ioda/ObsSpace.h"
#include "ioda/ObsVector.h"

#include "oops/base/Variables.h"
#include "oops/util/Logger.h"

#include "ufo/GeoVaLs.h"

namespace ufo {

// -----------------------------------------------------------------------------
static LinearObsOperatorMaker<ObsGnssroDiffPhaseROPP2DTLAD>
    makerGnssroDiffPhaseROPP2DTL_("GnssroDiffPhaseROPP2D");
// -----------------------------------------------------------------------------

ObsGnssroDiffPhaseROPP2DTLAD::ObsGnssroDiffPhaseROPP2DTLAD(const ioda::ObsSpace & odb,
                                               const Parameters_ & params)
  : LinearObsOperatorBase(odb), keyOperGnssroDiffPhaseROPP2D_(0), varin_()
{
  ufo_gnssro_diffphaseropp2d_tlad_setup_f90(keyOperGnssroDiffPhaseROPP2D_,
                                            params.options.value().toConfiguration());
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
  oops::Log::info() << "ObsGnssroDiffPhaseROPP2DTLAD vars: " << *varin_ << std::endl;
  oops::Log::trace() << "ObsGnssroDiffPhaseROPP2DTLAD constructor done" << std::endl;
}

// -----------------------------------------------------------------------------

ObsGnssroDiffPhaseROPP2DTLAD::~ObsGnssroDiffPhaseROPP2DTLAD() {
  ufo_gnssro_diffphaseropp2d_tlad_delete_f90(keyOperGnssroDiffPhaseROPP2D_);
  oops::Log::trace() << "ObsGnssroDiffPhaseROPP2DTLAD destructor done" << std::endl;
}

// -----------------------------------------------------------------------------

void ObsGnssroDiffPhaseROPP2DTLAD::setTrajectory(const GeoVaLs & geovals, ObsDiagnostics &,
                                                 const QCFlags_t & qc_flags) {
  ufo_gnssro_diffphaseropp2d_tlad_settraj_f90(keyOperGnssroDiffPhaseROPP2D_,
                                              geovals.toFortran(), obsspace());
  oops::Log::trace() << "ObsGnssroDiffPhaseROPP2DTLAD::setTrajectory done" <<  std::endl;
}

// -----------------------------------------------------------------------------

void ObsGnssroDiffPhaseROPP2DTLAD::simulateObsTL(const GeoVaLs & geovals,
                                           ioda::ObsVector & ovec) const {
  ufo_gnssro_diffphaseropp2d_simobs_tl_f90(keyOperGnssroDiffPhaseROPP2D_, geovals.toFortran(),
                                           obsspace(), ovec.size(), ovec.toFortran());
  oops::Log::trace() << "ObsGnssroDiffPhaseROPP2DTLAD::simulateObsTL done" <<  std::endl;
}

// -----------------------------------------------------------------------------

void ObsGnssroDiffPhaseROPP2DTLAD::simulateObsAD(GeoVaLs & geovals,
                                           const ioda::ObsVector & ovec) const {
  ufo_gnssro_diffphaseropp2d_simobs_ad_f90(keyOperGnssroDiffPhaseROPP2D_, geovals.toFortran(),
                                           obsspace(), ovec.size(), ovec.toFortran());
  oops::Log::trace() << "ObsGnssroDiffPhaseROPP2DTLAD::simulateObsAD done" <<  std::endl;
}

// -----------------------------------------------------------------------------

void ObsGnssroDiffPhaseROPP2DTLAD::print(std::ostream & os) const {
  os << "ObsGnssroDiffPhaseROPP2DTLAD::print not implemented" << std::endl;
}

// -----------------------------------------------------------------------------

}  // namespace ufo
