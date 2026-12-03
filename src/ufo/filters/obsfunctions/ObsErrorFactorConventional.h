/*
 * (C) Copyright 2021 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_FILTERS_OBSFUNCTIONS_OBSERRORFACTORCONVENTIONAL_H_
#define UFO_FILTERS_OBSFUNCTIONS_OBSERRORFACTORCONVENTIONAL_H_

#include <string>
#include <vector>

#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/Parameters.h"
#include "oops/util/parameters/RequiredParameter.h"

#include "ufo/filters/obsfunctions/ObsFunctionBase.h"
#include "ufo/filters/Variables.h"

namespace ufo {

/// \brief Options controlling ObsErrorFactorConventional ObsFunction
class ObsErrorFactorConventionalParameters : public oops::Parameters {
  OOPS_CONCRETE_PARAMETERS(ObsErrorFactorConventionalParameters, Parameters)

 public:
  /// Variables whose errors are inflated; in a filter, must match "filter variables"
  oops::RequiredParameter<std::vector<std::string>> inflatevars{"inflate variables", this};
  /// Group holding the QC flags used to select obs (e.g. PreQC); default: filter QC flags
  oops::Parameter<std::string> testQCflag{"test QCflag", "QCflagsData", this};
  /// Obs with QC flag <= threshold are used; only applies to "test QCflag: PreQC"
  /// (with filter QC flags, only passed obs are used)
  oops::Parameter<int> qcthreshold{"test QCthreshold", 3, this};
  /// Neighbouring obs farther apart than this horizontal distance [m] are not used;
  /// <= 0 disables the check
  oops::Parameter<float> distthreshold{"distance threshold", 0.0f, this};
  /// Layer depth [m] that caps the inflation window
  oops::Parameter<float> heightInterval{"height interval", 500.0f, this};
  /// Isothermal temperature [K] used to convert "height interval" to pressure
  oops::Parameter<float> refTemp{"reference temperature", 273.0f, this};
  /// Fraction of the model pressure used as a lower bound on the inflation window
  oops::Parameter<float> pressureFrac{"pressure fraction", 0.02f, this};
  /// Variable holding the observed pressure [Pa]
  oops::Parameter<std::string> pressureFullName{"pressure",
                                                "Full name of air pressure",
                                                "ObsValue/pressure",
                                                this};
};

// -----------------------------------------------------------------------------

/// \brief Observation error inflation factor for vertically dense conventional profiles,
/// following GSI subroutine errormod (qcmod.f90).
///
/// Each ob gets factor = sqrt(2 * window / (dpAbove + dpBelow)), where dpAbove/dpBelow is the
/// pressure spacing to the nearest usable ob above/below in the same profile (capped at the
/// inflation window), so isolated obs get 1 and closely spaced obs get > 1.
///
/// Obs must be grouped into profiles and sorted by descending pressure (obsgrouping).
class ObsErrorFactorConventional : public ObsFunctionBase<float> {
 public:
  static const std::string classname() {return "ObsErrorFactorConventional";}

  explicit ObsErrorFactorConventional(const eckit::Configuration &config);
  ~ObsErrorFactorConventional();

  void compute(const ObsFilterData &, ioda::ObsDataVector<float> &) const;
  const ufo::Variables & requiredVariables() const;
 private:
  ufo::Variables invars_;
  ObsErrorFactorConventionalParameters options_;
};

// -----------------------------------------------------------------------------

}  // namespace ufo

#endif  // UFO_FILTERS_OBSFUNCTIONS_OBSERRORFACTORCONVENTIONAL_H_
