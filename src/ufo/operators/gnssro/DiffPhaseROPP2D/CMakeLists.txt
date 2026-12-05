# (C) Copyright 2026 Met Office
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
if( ROPP_PRO )
  if( ${ropp-ufo_FOUND} )
    set (  diffphaseropp2d_src_files
           ObsGnssroDiffPhaseROPP2D.h
           ObsGnssroDiffPhaseROPP2D.cc
           ObsGnssroDiffPhaseROPP2D.interface.h
           ObsGnssroDiffPhaseROPP2D.interface.F90
           ufo_gnssro_diffphaseropp2d_mod.F90
           ufo_gnssro_diffphase_utils_mod.F90
           ObsGnssroDiffPhaseROPP2DTLAD.h
           ObsGnssroDiffPhaseROPP2DTLAD.cc
           ObsGnssroDiffPhaseROPP2DTLAD.interface.h
           ObsGnssroDiffPhaseROPP2DTLAD.interface.F90
           ufo_gnssro_diffphaseropp2d_tlad_mod.F90
           ufo_gnssro_diffphase_2d_locs_mod.F90
    PARENT_SCOPE
    )
  else( ${ropp-ufo_FOUND} )
    set (  diffphaseropp2d_src_files
           ObsGnssroDiffPhaseROPP2D.h
           ObsGnssroDiffPhaseROPP2D.cc
           ObsGnssroDiffPhaseROPP2D.interface.h
           ObsGnssroDiffPhaseROPP2D.interface.F90
           ufo_gnssro_diffphaseropp2d_mod_stub.F90
           ObsGnssroDiffPhaseROPP2DTLAD.h
           ObsGnssroDiffPhaseROPP2DTLAD.cc
           ObsGnssroDiffPhaseROPP2DTLAD.interface.h
           ObsGnssroDiffPhaseROPP2DTLAD.interface.F90
           ufo_gnssro_diffphaseropp2d_tlad_mod_stub.F90
           ufo_gnssro_diffphase_2d_locs_mod_stub.F90
    PARENT_SCOPE
    )
  endif( ${ropp-ufo_FOUND} )
else()
  set( diffphaseropp2d_src_files "" PARENT_SCOPE )
endif()
