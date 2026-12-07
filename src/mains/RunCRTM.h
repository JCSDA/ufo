/*
 * (C) Copyright 2017-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef MAINS_RUNCRTM_H_
#define MAINS_RUNCRTM_H_

#include <string>
#include <vector>

#include "eckit/config/LocalConfiguration.h"

#include "oops/base/Observations.h"
#include "oops/base/ObsSpaces.h"
#include "oops/interface/ObsAuxControl.h"
#include "oops/interface/ObsDataVector.h"
#include "oops/interface/ObsOperator.h"
#include "oops/interface/ObsVector.h"
#include "oops/mpi/mpi.h"
#include "oops/runs/Application.h"
#include "oops/util/DateTime.h"
#include "oops/util/Duration.h"
#include "oops/util/Logger.h"

namespace ufo {

template <typename OBS> class RunCRTM : public oops::Application {
  typedef oops::GeoVaLs<OBS>             GeoVaLs_;
  typedef oops::ObsAuxControl<OBS>       ObsAuxCtrl_;
  typedef oops::ObsDiagnostics<OBS>      ObsDiags_;
  typedef oops::Observations<OBS>        Observations_;
  typedef oops::ObsOperator<OBS>         ObsOperator_;
  typedef oops::ObsSpaces<OBS>           ObsSpaces_;
  typedef oops::ObsVector<OBS>           ObsVector_;
  typedef oops::ObsDataVector<OBS, int>   ObsDataVectorInt_;

 public:
// -----------------------------------------------------------------------------
  explicit RunCRTM(const eckit::mpi::Comm & comm = oops::mpi::world()) : Application(comm) {}
// -----------------------------------------------------------------------------
  virtual ~RunCRTM() {}
// -----------------------------------------------------------------------------
  int execute(const eckit::Configuration & fullConfig) const {
//  Setup observation window
    const util::TimeWindow timeWindow(fullConfig.getSubConfiguration("time window"));

//  Setup observations
    const eckit::LocalConfiguration obsConfig(fullConfig, "observations");
    ObsSpaces_ obsdb(obsConfig, this->getComm(), timeWindow);

    oops::ObsVariables diagvars;

    for (const auto & obspace : obsdb) {
      ObsOperator_ hop(*obspace, obspace->operator_config());

      // Non-const: simulateObs may cold-start VarBC coefficients that have no prior value.
      eckit::LocalConfiguration biasconf = obspace->obs_config().getSubConfiguration("obs bias");
      ObsAuxCtrl_ ybias(*obspace, biasconf);

      oops::Variables vars = hop.requiredVars();
      oops::Variables reducedVars = ybias.requiredVars();
      vars += reducedVars;  // the reduced format is derived from the sampled format

      const eckit::LocalConfiguration gconf(obspace->obs_config(), "geovals");
      GeoVaLs_ gval(gconf, *obspace, vars);
      hop.computeReducedVars(reducedVars, gval);
      ObsDataVectorInt_ qcflags(*obspace, obspace->obsvariables(), std::string());
      ObsVector_ hofx(*obspace);
      ObsVector_ bias(*obspace);
      bias.zero();
      ObsDiags_ diag(*obspace, hop.locations(), diagvars);

      hop.simulateObs(gval, hofx, ybias, qcflags, bias, diag);
    }

    return 0;
  }
// -----------------------------------------------------------------------------
 private:
  std::string appname() const {
    return "oops::RunCRTM<" + OBS::name() + ">";
  }
// -----------------------------------------------------------------------------
};

}  // namespace ufo

#endif  // MAINS_RUNCRTM_H_
