/*
 * (C) Copyright 2022 UK Met Office
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_UTILS_OCEANCONVERSIONS_OCEANCONVERSIONS_INTERFACE_H_
#define UFO_UTILS_OCEANCONVERSIONS_OCEANCONVERSIONS_INTERFACE_H_

#include <cmath>
#include <vector>

#include "oops/util/missingValues.h"
#include "ufo/Fortran.h"

namespace ufo {

extern "C" {
// call Fortran code
  float gsw_rho_t_exact_f90(const float & sal,
                            const float & temp,
                            const float & pressure);
  float gsw_p_from_z_f90(const float & depth,
                         const float & latitude);
  float gsw_pt_from_t_f90(const float & sal,
                          const float & temp,
                          const float & pressure);
  float gsw_ct_from_t_f90(const float & sal,
                          const float & temp,
                          const float & pressure);
  float gsw_sa_from_sp_f90(const float & sal,
                           const float & pressure,
                           const float & longitude,
                           const float & latitude);
}  // extern C

/// GSW functions return a value above this limit when they fail.
constexpr float gswErrorLimit = 1.0e10f;

/// Maximum depth (m) accepted by gswDepthIsValid.
constexpr float gswMaxDepth = 11000.0f;

/// True if the inputs are safe to pass to GSW functions of salinity, temperature and pressure.
/// GSW takes sqrt(salinity) unguarded, so a negative salinity raises a floating point exception.
inline bool gswInputsAreValid(const float sal, const float temp, const float pressure) {
  const float missingValueFloat = util::missingValue<float>();
  return std::isfinite(sal) && sal >= 0.0f && sal != missingValueFloat &&
         std::isfinite(temp) && temp != missingValueFloat &&
         std::isfinite(pressure) && pressure != missingValueFloat;
}

/// True if the depth (m, positive down) and latitude are safe to pass to gsw_p_from_z_f90.
inline bool gswDepthIsValid(const float depth, const float latitude) {
  const float missingValueFloat = util::missingValue<float>();
  return std::isfinite(depth) && depth != missingValueFloat && depth <= gswMaxDepth &&
         std::isfinite(latitude);
}

/// Apply a GSW function of (salinity, temperature, pressure) at each applied location.
/// The result is missing where not applied or where any input is missing or unsafe for GSW.
template <typename GswFunc>
std::vector<float> gswFromSalTempPressure(GswFunc gswFunc,
                                          const std::vector<float> &sal,
                                          const std::vector<float> &temp,
                                          const std::vector<float> &pressure,
                                          const std::vector<bool> &apply) {
  const float missing = util::missingValue<float>();
  std::vector<float> result(apply.size(), missing);
  for (size_t loc = 0; loc < apply.size(); ++loc) {
    if (apply[loc] &&
        gswInputsAreValid(sal[loc], temp[loc], pressure[loc])) {
      result[loc] = gswFunc(sal[loc], temp[loc], pressure[loc]);
    }
  }
  return result;
}

}  // namespace ufo
#endif  // UFO_UTILS_OCEANCONVERSIONS_OCEANCONVERSIONS_INTERFACE_H_
