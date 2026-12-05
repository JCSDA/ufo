/*
 * (C) Copyright 2026 Met Office
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 */

#ifndef UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2D_H_
#define UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2D_H_

#include <memory>
#include <ostream>
#include <string>

#include "ioda/ObsDataVector.h"
#include "oops/base/Variables.h"
#include "oops/util/ObjectCounter.h"
#include "ufo/ObsOperatorBase.h"
#include "ufo/operators/gnssro/DiffPhaseROPP2D/ObsGnssroDiffPhaseROPP2D.interface.h"

namespace ioda {
  class ObsSpace;
  class ObsVector;
}

namespace ufo {
  class GeoVaLs;
  class ObsDiagnostics;

class GnssroDiffPhaseROPP2DOptionsParameters: public oops::Parameters {
  OOPS_CONCRETE_PARAMETERS(GnssroDiffPhaseROPP2DOptionsParameters, Parameters)

 public:
  oops::Parameter<int> useCompress{
    "use_compress",
    "Use the compressibility of air in the refractivity calculation",
    0,
    this};
  oops::Parameter<size_t> nHoriz{
    "n_horiz",
    "Number of horizontal points used to compose the 2D plane",
    31,
    this};
  oops::Parameter<double> top2D{
    "top_2d",
    "Maximum impact height at which to perform the 2D ROPP calculation",
    20.0,
    this};
  oops::Parameter<double> dtheta{
    "dtheta",
    "Angular separation between horizontal points used to compose the 2D plane",
    6.2784406E-03,
    this};
  oops::Parameter<bool> spline_interp{
    "spline_interp",
    "Flag to indicate if spline interpolation should be used",
    false,
    this};
  oops::Parameter<int> i_spline{
    "i_spline",
    "Number of sub-divisions of the vertical levels for spline interpolation",
    2,
    this};
  oops::Parameter<bool> produce_hydro{
    "produce_hydro",
    "Flag to indicate if diagnostic fields for hydrometeor contributions "
    "to the differential phase should be produced",
    false,
    this};
};

class GnssroDiffPhaseROPP2DParameters: public ObsOperatorParametersBase {
  OOPS_CONCRETE_PARAMETERS(GnssroDiffPhaseROPP2DParameters, ObsOperatorParametersBase)
 public:
  oops::Parameter<GnssroDiffPhaseROPP2DOptionsParameters> options{"obs options", {}, this};
};

// -----------------------------------------------------------------------------

/// GnssroDiffPhaseROPP2D observation operator
class ObsGnssroDiffPhaseROPP2D : public ObsOperatorBase,
                        private util::ObjectCounter<ObsGnssroDiffPhaseROPP2D> {
 public:
  typedef GnssroDiffPhaseROPP2DParameters Parameters_;
  typedef ioda::ObsDataVector<int> QCFlags_t;

  static const std::string classname() {return "ufo::ObsGnssroDiffPhaseROPP2D";}

  ObsGnssroDiffPhaseROPP2D(const ioda::ObsSpace &, const Parameters_ &);
  virtual ~ObsGnssroDiffPhaseROPP2D();

// Obs Operator
  void simulateObs(const GeoVaLs &, ioda::ObsVector &, ObsDiagnostics &,
                   const QCFlags_t &) const override;

// Other
  const oops::Variables & requiredVars() const override {return *varin_;}

  void computeReducedVars(const oops::Variables & reducedVars, GeoVaLs & geovals) const override;

  Locations_ locations() const override;

  int & toFortran() {return keyOperGnssroDiffPhaseROPP2D_;}
  const int & toFortran() const {return keyOperGnssroDiffPhaseROPP2D_;}

 private:
  void print(std::ostream &) const override;
  F90hop keyOperGnssroDiffPhaseROPP2D_;
  const ioda::ObsSpace& odb_;
  std::unique_ptr<const oops::Variables> varin_;
  const size_t nhoriz_;
  const double dtheta_;
};

// -----------------------------------------------------------------------------

}  // namespace ufo

#endif  // UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2D_H_
