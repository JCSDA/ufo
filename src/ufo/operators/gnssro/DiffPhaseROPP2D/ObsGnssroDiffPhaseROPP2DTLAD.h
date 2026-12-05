/*
 * (C) Copyright 2026 Met Office
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2DTLAD_H_
#define UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2DTLAD_H_

#include <memory>
#include <ostream>
#include <string>

#include "ioda/ObsDataVector.h"
#include "oops/base/Variables.h"
#include "oops/util/ObjectCounter.h"
#include "ufo/LinearObsOperatorBase.h"
#include "ufo/operators/gnssro/DiffPhaseROPP2D/ObsGnssroDiffPhaseROPP2D.h"
#include "ufo/operators/gnssro/DiffPhaseROPP2D/ObsGnssroDiffPhaseROPP2DTLAD.interface.h"

// Forward declarations
namespace ioda {
  class ObsSpace;
  class ObsVector;
}

namespace ufo {
  class GeoVaLs;
  class ObsDiagnostics;

// -----------------------------------------------------------------------------
/// GnssroDiffPhaseROPP2D observation operator
class ObsGnssroDiffPhaseROPP2DTLAD : public LinearObsOperatorBase,
                          private util::ObjectCounter<ObsGnssroDiffPhaseROPP2DTLAD> {
 public:
  typedef GnssroDiffPhaseROPP2DParameters Parameters_;
  typedef ioda::ObsDataVector<int> QCFlags_t;

  static const std::string classname() {return "ufo::ObsGnssroDiffPhaseROPP2DTLAD";}

  ObsGnssroDiffPhaseROPP2DTLAD(const ioda::ObsSpace &, const Parameters_ &);
  virtual ~ObsGnssroDiffPhaseROPP2DTLAD();

  // Obs Operators
  void setTrajectory(const GeoVaLs &, ObsDiagnostics &, const QCFlags_t &) override;
  void simulateObsTL(const GeoVaLs &, ioda::ObsVector &) const override;
  void simulateObsAD(GeoVaLs &, const ioda::ObsVector &) const override;

  // Other
  const oops::Variables & requiredVars() const override {return *varin_;}

  int & toFortran() {return keyOperGnssroDiffPhaseROPP2D_;}
  const int & toFortran() const {return keyOperGnssroDiffPhaseROPP2D_;}

 private:
  void print(std::ostream &) const override;
  F90hop keyOperGnssroDiffPhaseROPP2D_;
  std::unique_ptr<const oops::Variables> varin_;
};

// -----------------------------------------------------------------------------

}  // namespace ufo
#endif  // UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2DTLAD_H_
