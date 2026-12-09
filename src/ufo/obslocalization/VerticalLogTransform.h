/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <cfloat>
#include <cmath>

#include "oops/util/missingValues.h"

namespace ufo {

/// log(coord + offset) for vertical localization with "apply log transformation".
/// A missing coord stays missing (far from any other coordinate); log(0) is replaced by
/// log(FLT_EPSILON).
inline double logVerticalCoordinate(const double coord, const double offset) {
  if (coord == util::missingValue<double>() || coord == util::missingValue<float>()) return coord;
  double x = coord + offset;
  if (x == 0.0) x = FLT_EPSILON;
  return std::log(x);
}

}  // namespace ufo
