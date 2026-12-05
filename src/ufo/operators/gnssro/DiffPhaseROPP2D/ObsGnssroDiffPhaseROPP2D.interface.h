/*
 * (C) Copyright 2026 Met Office
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2D_INTERFACE_H_
#define UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2D_INTERFACE_H_

#include "ioda/ObsSpace.h"
#include "ufo/Fortran.h"

namespace ufo {

/// Interface to Fortran UFO routines
/*!
 * The core of the UFO is coded in Fortran.
 * Here we define the interfaces to the Fortran code.
 */

extern "C" {
// -----------------------------------------------------------------------------
// Gnssro differential phase observation operators - (ROPP2D)
// -----------------------------------------------------------------------------
  void ufo_gnssro_diffphase_2d_locs_init_f90(const int &, const ioda::ObsSpace &, const int &,
                                             float &, float &);
  void ufo_gnssro_diffphaseropp2d_setup_f90(F90hop &, const eckit::Configuration &, const int &);
  void ufo_gnssro_diffphaseropp2d_delete_f90(F90hop &);
  void ufo_gnssro_diffphaseropp2d_simobs_f90(const F90hop &, const F90goms &,
                                             const ioda::ObsSpace &,
                                             const int &, double &);
// -----------------------------------------------------------------------------

}  // extern C

}  // namespace ufo
#endif  // UFO_OPERATORS_GNSSRO_DIFFPHASEROPP2D_OBSGNSSRODIFFPHASEROPP2D_INTERFACE_H_
