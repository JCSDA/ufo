/*
 * (C) Copyright 2021-2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ufo/filters/obsfunctions/ObsErrorFactorConventional.h"

#include <cfloat>

#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <vector>

#include "eckit/exception/Exceptions.h"
#include "ioda/ObsDataVector.h"
#include "ioda/ObsSpace.h"
#include "oops/util/Logger.h"
#include "oops/util/missingValues.h"
#include "ufo/filters/ObsFilterData.h"
#include "ufo/filters/Variable.h"
#include "ufo/filters/Variables.h"
#include "ufo/utils/Constants.h"

namespace ufo {

static ObsFunctionMaker<ObsErrorFactorConventional> makerSteps_("ObsErrorFactorConventional");

namespace {

/// Great-circle distance [m] between two points given in radians
float greatCircleDistance(float lat1, float lon1, float lat2, float lon2) {
  const float dx = std::cos(lat1)*std::cos(lon1) - std::cos(lat2)*std::cos(lon2);
  const float dy = std::cos(lat1)*std::sin(lon1) - std::cos(lat2)*std::sin(lon2);
  const float dz = std::sin(lat1) - std::sin(lat2);
  const float chord = std::min(1.0f, std::sqrt(dx*dx + dy*dy + dz*dz));
  const float centralAngle = 2.0f*std::asin(chord/2.0f);
  return Constants::semi_major_axis*centralAngle;
}

}  // namespace

// -----------------------------------------------------------------------------

ObsErrorFactorConventional::ObsErrorFactorConventional(const eckit::Configuration &config)
  : invars_() {
  oops::Log::trace() << "ObsErrorFactorConventional constructor" << std::endl;

  options_.deserialize(config);

  const std::vector<std::string> inflatevars = options_.inflatevars.value();

  // QC flags come from files or by default from filters
  const std::string qcGroup = options_.testQCflag.value();

  for (size_t ivar = 0; ivar < inflatevars.size(); ++ivar) {
    invars_ += Variable(qcGroup+"/"+inflatevars[ivar]);
  }

  invars_ += Variable(options_.pressureFullName);
  if (options_.distthreshold.value() > 0.0f) {
    invars_ += Variable("MetaData/latitude");
    invars_ += Variable("MetaData/longitude");
  }

  invars_ += Variable("GeoVaLs/air_pressure");  // model layer pressure (prsl, nsig levels in GSI)
}

// -----------------------------------------------------------------------------

ObsErrorFactorConventional::~ObsErrorFactorConventional() {
  oops::Log::trace() << "ObsErrorFactorConventional destructor"  << std::endl;
}

// -----------------------------------------------------------------------------

void ObsErrorFactorConventional::compute(const ObsFilterData & data,
                                     ioda::ObsDataVector<float> & obserr) const {
  oops::Log::trace() << "ObsErrorFactorConventional compute start" << std::endl;
  const int missingInt = util::missingValue<int>();
  const float missingFloat = util::missingValue<float>();
  const float heightIntervalOverScaleHeight = options_.heightInterval.value()*
                              Constants::grav/(options_.refTemp.value()*Constants::rd);
  // Minimum total spacing, to avoid dividing by zero
  const float minSpacing = 5.0f * FLT_MIN;

  const size_t nlocs = data.nlocs();
  const size_t nlevs = data.nlevs(Variable("GeoVaLs/air_pressure"));

  if (nlocs == 0) {
    oops::Log::debug() << "ObsErrorFactorConventional: no observations on this process"
      << std::endl;
    return;
  }

  auto & obsdb = data.obsspace();

  const std::vector<std::string> &inflatevars = options_.inflatevars.value();
  if (inflatevars.size() != obserr.nvars()) {
    throw eckit::UserError("ObsErrorFactorConventional: 'inflate variables' has " +
                           std::to_string(inflatevars.size()) + " entries but " +
                           std::to_string(obserr.nvars()) + " output variables are "
                           "requested; they must match.", Here());
  }
  const std::string qcGroup = options_.testQCflag.value();

  const int qcThreshold = qcGroup == "PreQC" ? options_.qcthreshold.value() : 0;
  const float distThreshold = options_.distthreshold.value();

  std::vector<float> obsPressure(nlocs);
  data.get(Variable(options_.pressureFullName), obsPressure);

  // Latitude/longitude [rad], only needed for the horizontal distance check
  std::vector<float> obsLat(nlocs);
  std::vector<float> obsLon(nlocs);
  if (distThreshold > 0.) {
    data.get(Variable("MetaData/latitude"), obsLat);
    data.get(Variable("MetaData/longitude"), obsLon);
    for (size_t iloc = 0; iloc < nlocs; ++iloc) {
      obsLat[iloc] *= Constants::deg2rad;
      obsLon[iloc] *= Constants::deg2rad;
    }
  }

  // Get GeoVaLs of air pressure [Pa] in vertical column
  // JEDI convention is top down (model top is index 0)
  // reverse for this function so the level nearest the surface is 0
  // the layer between levels thisLev and thisLev+1 below is then the
  // model layer containing the observation
  std::vector<std::vector<float>> modelPressure(nlevs, std::vector<float>(nlocs));
  for (size_t ilev = 0; ilev < nlevs; ++ilev) {
    const size_t level = nlevs - ilev - 1;
    data.get(Variable("GeoVaLs/air_pressure"), level, modelPressure[ilev]);
  }

  // Profiles (records) from the obs grouping, each sorted by descending pressure
  std::vector<std::vector<size_t>> profiles;
  size_t nProfileLocs = 0;
  for (auto irec = obsdb.recidx_begin(); irec != obsdb.recidx_end(); ++irec) {
    profiles.push_back(obsdb.recidx_vector(irec));
    nProfileLocs += profiles.back().size();
  }
  if (nProfileLocs != nlocs) {
    std::string errString = "The data should be sorted or total number of observations "
                            "after sorting is not consistent with nlocs: ";
    oops::Log::error() << errString << nProfileLocs << ", "<< nlocs << std::endl;
    throw eckit::BadValue(errString);
  }

  // Inflation window [Pa] for each ob: neighbours closer than this in pressure cause inflation.
  // (Dp = pressure difference [Pa])
  //   halfModelLayerDp     = half the thickness of the model layer containing the ob
  //                          (thisLev <= nlevs-2, so thisLev+1 is a valid level)
  //   fractionOfPressureDp = "pressure fraction" * model pressure
  //   heightIntervalDp     = pressure thickness of a "height interval" deep layer at the
  //                          ob, isothermal at "reference temperature": dp = p*dz/H
  //   window = min(max(halfModelLayerDp, fractionOfPressureDp), heightIntervalDp)
  // The window is missing if the ob pressure or a model pressure it needs is missing.
  std::vector<float> window(nlocs, missingFloat);
  for (size_t iloc = 0; iloc < nlocs; ++iloc) {
    if (obsPressure[iloc] == missingFloat) continue;
    // Find the model level just below the ob: the level (1..nlevs-2) with the lowest pressure
    // that is still higher than the ob pressure;
    // Fallback value is the level with the highest pressure
    size_t thisLev = 0;
    size_t maxLev = 0;
    bool found = false;
    for (size_t jlev = 1; jlev < nlevs-1; ++jlev) {
      if (obsPressure[iloc] < modelPressure[jlev][iloc] &&
          (!found || modelPressure[jlev][iloc] < modelPressure[thisLev][iloc])) {
        thisLev = jlev;
        found = true;
      }
      if (modelPressure[jlev][iloc] > modelPressure[maxLev][iloc]) {
        maxLev = jlev;
      }
    }
    if (!found) thisLev = maxLev;
    if (modelPressure[thisLev][iloc] == missingFloat ||
        modelPressure[thisLev+1][iloc] == missingFloat) continue;
    const float thisLevPress = modelPressure[thisLev][iloc];

    const float halfModelLayerDp =
        0.5f*std::abs(modelPressure[thisLev][iloc] - modelPressure[thisLev+1][iloc]);
    const float fractionOfPressureDp = options_.pressureFrac.value()*thisLevPress;
    const float maxDp = std::max(halfModelLayerDp, fractionOfPressureDp);
    const float heightIntervalDp = heightIntervalOverScaleHeight*obsPressure[iloc];
    window[iloc] = std::min(maxDp, heightIntervalDp);
  }

  for (size_t ivar = 0; ivar < inflatevars.size(); ++ivar) {
    std::vector<int> qcFlagData(nlocs);
    std::vector<bool> isValid(nlocs);
    data.get(Variable(qcGroup+"/"+inflatevars[ivar]), qcFlagData);

    // Only obs with QCflag <= qcThreshold and a valid window are inflated and used as neighbours
    for (size_t iloc = 0; iloc < nlocs; ++iloc) {
      isValid[iloc] = qcFlagData[iloc] != missingInt && qcFlagData[iloc] <= qcThreshold &&
                      window[iloc] != missingFloat;
    }

    for (const std::vector<size_t> &profileLocs : profiles) {
      const int nPoints = profileLocs.size();
      for (int thisPoint = 0; thisPoint < nPoints; ++thisPoint) {
        const size_t iloc = profileLocs[thisPoint];  // location index of this ob in the obs space
        // Missing pressure: spacing can't be computed, so no inflation
        if (window[iloc] == missingFloat) {
          obserr[ivar][iloc] = 1.0f;
          continue;
        }
        float dpAbove = window[iloc];
        float dpBelow = window[iloc];

        if (isValid[iloc]) {
          // Spacing to the nearest valid ob above (lower pressure) within the window
          int nextPoint = thisPoint+1;
          while (nextPoint < nPoints) {
            const size_t jloc = profileLocs[nextPoint];
            const float dp = std::abs(obsPressure[iloc]-obsPressure[jloc]);
            if (isValid[jloc] && dp < window[iloc]) {
              dpAbove = dp;
              if (distThreshold > 0.0f &&
                  greatCircleDistance(obsLat[iloc], obsLon[iloc], obsLat[jloc], obsLon[jloc])
                    > distThreshold) {
                dpAbove = window[iloc];
              }
              break;
            }
            nextPoint++;
          }

          // Spacing to the nearest valid ob below (higher pressure) within the window
          nextPoint = thisPoint-1;
          while (nextPoint >= 0) {
            const size_t jloc = profileLocs[nextPoint];
            const float dp = std::abs(obsPressure[jloc]-obsPressure[iloc]);
            if (isValid[jloc] && dp < window[iloc]) {
              dpBelow = dp;
              if (distThreshold > 0.0f &&
                  greatCircleDistance(obsLat[iloc], obsLon[iloc], obsLat[jloc], obsLon[jloc])
                    > distThreshold) {
                dpBelow = window[iloc];
              }
              break;
            }
            nextPoint--;
          }
        }

        // Isolated obs get 1; obs with close neighbours get > 1
        const float dpTotal = std::max(dpBelow+dpAbove, minSpacing);
        obserr[ivar][iloc] = std::sqrt(2.0f*window[iloc]/dpTotal);
      }   // Ob loop
    }   // Profile loop
  }   // Variable loop
  oops::Log::trace() << "ObsErrorFactorConventional compute complete" << std::endl;
}

// -----------------------------------------------------------------------------

const ufo::Variables & ObsErrorFactorConventional::requiredVariables() const {
  return invars_;
}

// -----------------------------------------------------------------------------

}  // namespace ufo
