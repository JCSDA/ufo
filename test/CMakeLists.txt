# (C) Copyright 2017-2023 UCAR.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

# Include macros for creating links and symlinks
include( ufo_functions )

# CRTM test data - from tarball if not provided locally
if (crtm_FOUND AND DEFINED ENV{UFO_CRTM_TESTFILES})
  message(STATUS "Use crtm test data from local directory $ENV{UFO_CRTM_TESTFILES}")
  set (UFO_CRTM_TESTFILES_PATH "$ENV{UFO_CRTM_TESTFILES}")
elseif (crtm_FOUND)
  get_property(UFO_CRTM_TESTFILES_PATH GLOBAL PROPERTY CRTM_TESTFILES_PATH)
  message(STATUS "CRTM test data path from global property CRTM_TESTFILES_PATH: ${UFO_CRTM_TESTFILES_PATH}")
  if (EXISTS ${UFO_CRTM_TESTFILES_PATH})
    # The global property path exists, CRTM has already downloaded the coefficients
    # and stored the path in a global property so use it and skip the download
    message(STATUS "Skipping download of test data from ${crtm_data_download_url}/${crtm_data_tarball_name} since it already exists in ${UFO_CRTM_TESTFILES_PATH}")
  else()
    # Global Property did not set the path, so create a path to store the crtm coefficient
    set (UFO_CRTM_TESTFILES_PATH "${CMAKE_SOURCE_DIR}/test-data-release/crtm/${crtm_data_tag}/${crtm_data_tag_postfix}")
    if (EXISTS ${UFO_CRTM_TESTFILES_PATH})
       message(STATUS "Skipping download of test data from ${crtm_data_download_url}/${crtm_data_tarball_name} since it already exists in ${UFO_CRTM_TESTFILES_PATH}")
    else()
       message(STATUS "Download test data from ${crtm_data_download_url}/${crtm_data_tarball_name} to  ${UFO_CRTM_TESTFILES_PATH}")
       include(FetchContent)
       FetchContent_Declare(
          crtm-testdata
          DOWNLOAD_DIR ${CMAKE_SOURCE_DIR}/test-data-release
          DOWNLOAD_NO_EXTRACT ON
          URL      ${crtm_data_download_url}/${crtm_data_tarball_name}
          URL_HASH MD5=${crtm_data_tarball_hash}
       )
       FetchContent_MakeAvailable(crtm-testdata)
       if( crtm_VERSION VERSION_GREATER_EQUAL 3.0.0 )
          # Tarballs path for versions 3.0.0 and higher
          file(ARCHIVE_EXTRACT INPUT ${CMAKE_SOURCE_DIR}/test-data-release/${crtm_data_tarball_name} DESTINATION ${CMAKE_SOURCE_DIR}/test-data-release/crtm/)
       else ()
          # Tarballs for versions 2.4.0 and 2.4.1 already contain /crtm in the path
          file(ARCHIVE_EXTRACT INPUT ${CMAKE_SOURCE_DIR}/test-data-release/${crtm_data_tarball_name} DESTINATION ${CMAKE_SOURCE_DIR}/test-data-release/)
       endif ()
    endif()
  endif()
endif()
# Make UFO_CRTM_TESTFILES_PATH available at parent scope so that downstream repos have access to it
set (UFO_CRTM_TESTFILES_PATH ${UFO_CRTM_TESTFILES_PATH} PARENT_SCOPE)

# UFO test data - from ufo-data repo if found, from local directory, or from tarball (release/develop-in-future?)
if (DEFINED ENV{UFO_TESTFILES})
  message(STATUS "Use test data from local directory $ENV{UFO_TESTFILES}")
  # A bit of guesswork here, I don't know if folks using this option stored it in the same directory structure
  set (ufo_data_testinput_tier_1_local "$ENV{UFO_TESTFILES}/ufo-data/testinput_tier_1")
elseif (ufo-data_FOUND)
  message(STATUS "Use test data from ufo-data repository")
  set (ufo_data_testinput_tier_1_local "${CMAKE_SOURCE_DIR}/ufo-data/testinput_tier_1")
else()
  set (ufo_data_testinput_tier_1_local "${CMAKE_SOURCE_DIR}/test-data-release/ufo/${ufo_data_tag}/testinput_tier_1")
  if (EXISTS ${ufo_data_testinput_tier_1_local})
    message(STATUS "Skipping download of test data from ${ufo_data_download_url}/${ufo_data_tarball_name} since it already exists")
  else()
    message(STATUS "Download test data from ${ufo_data_download_url}/${ufo_data_tarball_name}")
    include(FetchContent)
    FetchContent_Declare(
      ufo-testdata
      DOWNLOAD_DIR ${CMAKE_SOURCE_DIR}/test-data-release
      DOWNLOAD_NO_EXTRACT ON
      URL      ${ufo_data_download_url}/${ufo_data_tarball_name}
      URL_HASH MD5=${ufo_data_tarball_hash}
    )
    FetchContent_MakeAvailable(ufo-testdata)
    file(ARCHIVE_EXTRACT INPUT ${CMAKE_SOURCE_DIR}/test-data-release/${ufo_data_tarball_name} DESTINATION ${CMAKE_SOURCE_DIR}/test-data-release)
  endif()
endif()
if (NOT EXISTS "${CMAKE_CURRENT_BINARY_DIR}/Data/ufo/testinput_tier_1")
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Data/ufo)
  file(CREATE_LINK ${ufo_data_testinput_tier_1_local} ${CMAKE_CURRENT_BINARY_DIR}/Data/ufo/testinput_tier_1 SYMBOLIC)
endif()

# Make UFO_UFO_TESTFILES_PATH available at parent scope so that downstream repos have access to it
set (UFO_UFO_TESTFILES_PATH ${ufo_data_testinput_tier_1_local} PARENT_SCOPE)

# Validate the testing data files
file(GLOB_RECURSE OBS_FILES
  "${ufo_data_testinput_tier_1_local}/*.nc4"
  "${ufo_data_testinput_tier_1_local}/*.nc"
  "${ufo_data_testinput_tier_1_local}/*.ioda"
)
foreach(pattern
  "(.*)geoval(.*)"
  "(.*)obsdiag(.*)"
  # Remove satbias files
  "(.*)satbias(.*)"
  # Remove misc test files
  "(.*)interpolation(.*)"
  "(.*)obserror_multi_variant(.*)"
  # Remove known buggy non-obs files
  "(.*)met_office_gauss_thinning_groundgnssnames_obs.nc4"
  "(.*)obserror_4d.nc"  # Wrong dimension attachment
  "(.*)obserror_2d_fullr.nc"
  "(.*)obserror_latitude_longitude.nc"
  "(.*)satwind_pressure_errors.nc4"
  "(.*)satwind_pressure_errors_nomissing.nc4"
  "(.*)scatwind_obs_2d_2020100106.nc4"
  "(.*)superob_testdata.nc4"
  "(.*)mtgirs_obserror_fstest.nc4"  # used with drawFromFile obsfunction
  # CRTM coefficient files, not obs
  "(.*)/crtm_coeff/(.*)"
)
  list(FILTER OBS_FILES EXCLUDE REGEX ${pattern})
endforeach()
foreach(obs_file ${OBS_FILES})
  get_filename_component(obs_name ${obs_file} NAME)
  # Note: IODA_YAML_ROOT is provided by find_package(ioda).
  # The ObsSpace.yaml file is *not* a test file. It always exists.
  ecbuild_add_test(
    TARGET "ufo_data_validate_${obs_name}"
    COMMAND ioda-validate.x
    DEPENDS ioda-validate.x
    LABELS ufo_data_validate
    ENVIRONMENT "ECKIT_COLOUR_OUTPUT=1"
    ARGS
      "--ignore-warn"
      "--ignore-error"
      "${IODA_YAML_ROOT}/validation/ObsSpace.yaml"
      "${obs_file}"
  )
endforeach()

# Create Data directory for test input config and symlink all files
list( APPEND ufo_test_input
  testinput/empty.yaml
  testinput/geovals_spec.yaml
  testinput/geovals.yaml
  testinput/locations.yaml
  testinput/operatorutils.yaml
  testinput/parameters.yaml
  testinput/primitive_variables.yaml
  testinput/recordhandler.yaml
  testinput/ufo_geovals_setup_with_mismatched_nvars.yaml
  testinput/ufo_geovals_setup_with_mismatched_nreduced_vars.yaml
  testinput/ufo_geovals_setup_with_sampling_method_set_to_0.yaml
  testinput/ufo_geovals_setup_with_sampling_method_set_to_3.yaml
  testinput/ufo_geovals_setup_with_method_mislabelled_as_trivial.yaml
  testinput/ufo_geovals_partial_setup_with_mismatched_nvars.yaml
  testinput/ufo_geovals_partial_setup_with_sampling_method_set_to_0.yaml
  testinput/ufo_geovals_partial_setup_with_sampling_method_set_to_3.yaml
  testinput/ufo_geovals_setup_sampling_method_0.yaml
  testinput/ufo_geovals_setup_sampling_method_3.yaml
  testinput/ufo_geovals_setup_sampling_method_with_mismatched_nlocs.yaml
  testinput/ufo_geovals_setup_sampling_method_mislabelled_as_trivial.yaml
  testinput/ufo_geovals_setup_trivial_sampling_method_0.yaml
  testinput/ufo_geovals_setup_trivial_sampling_method_3.yaml
  testinput/ufo_geovals_set_invalid_default_format.yaml
  testinput/ufo_geovals_get_nonexistent_var.yaml
  testinput/variables.yaml
  testinput/unit_tests/obslocalization/obs_localization.yaml
)


file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testinput)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testinput/unit_tests)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testinput/unit_tests/obslocalization)
CREATE_SYMLINK( ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR} ${ufo_test_input} )

# Create Data directory for test output files
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testoutput/)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testoutput/unit_tests)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testoutput/unit_tests/errors)

# Add files to cmake resources
ecbuild_add_resources( TARGET ufo_test_scripts
                       SOURCES_PACK
                       ${ufo_test_input}
                     )


# Create Data directory for test reference files and symlink all files
list( APPEND ufo_test_ref
  testref/unit_tests/filters/print_filter_data.ref
  testref/unit_tests/filters/print_filter_data_MPI2_rank0.ref
  testref/unit_tests/filters/print_filter_data_time_window_selection.ref
  testref/unit_tests/errors/diracDiffusion.ref
)

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testref)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testref/unit_tests)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testref/unit_tests/errors)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testref/unit_tests/filters)
CREATE_SYMLINK( ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR} ${ufo_test_ref} )

#####################################################################
# Install headers used in tests of interfaces that may be implemented by clients.

install( FILES ufo/EmptyGeoVaLs.h ufo/ObsDiagnostics.h ufo/ObsFilters.h ufo/ObsFunction.h
         ufo/Predictor.h
         DESTINATION ${INSTALL_INCLUDE_DIR}/ufo/test/ufo)

#####################################################################
# Build executables used by multiple tests

ecbuild_add_executable( TARGET  test_ObsBias.x
                        SOURCES mains/TestObsBias.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_ObsDiagnostics.x
                        SOURCES mains/TestObsDiagnostics.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_ObsError.x
                        SOURCES mains/TestObsErrorCovariance.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_ObsOperator.x
                        SOURCES mains/TestObsOperator.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_ObsOperatorTLAD.x
                        SOURCES mains/TestObsOperatorTLAD.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_ObsOperatorShared.x
                        SOURCES mains/TestObsOperatorShared.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_ObsFilters.x
                        SOURCES mains/TestObsFilters.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_EnsembleObsFilters.x
                       SOURCES mains/TestEnsembleObsFilters.cc
                       LIBS    ufo
                      )

ecbuild_add_executable( TARGET  test_ObsFunction.x
                        SOURCES mains/TestObsFunction.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_ConventionalProfileProcessing.x
                        SOURCES mains/TestConventionalProfileProcessing.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_Predictor.x
                        SOURCES mains/TestPredictor.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_RecordHandler.x
                        SOURCES mains/TestRecordHandler.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_NearestNeighborInterpolation.x
                        SOURCES mains/TestNearestNeighborInterpolation.cc
                        LIBS    ufo
                       )

ecbuild_add_executable( TARGET  test_FortranGeoVaLs.x
                        SOURCES mains/TestFortranGeoVaLs.cc ufo/geovals_test.F90
                        LIBS    ufo
                       )

####################################################################


# Test piecewise linear interpolation
ecbuild_add_test( TARGET  ufo_piecewise_linear_interpolation
                  SOURCES mains/TestPiecewiseLinearInterpolation.cc
                  ARGS    "testinput/empty.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo)

ecbuild_add_test( TARGET  ufo_recursivesplitter
                  SOURCES mains/TestRecursiveSplitter.cc
                  # This test doesn't need a configuration file, but oops::Run::Run() requires
                  # a path to a configuration file to be passed in the first command-line parameter.
                  ARGS    "testinput/empty.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

ecbuild_add_test( TARGET  ufo_dataextractor
                  SOURCES mains/TestDataExtractor.cc
                  # This test doesn't need a configuration file, but oops::Run::Run() requires
                  # a path to a configuration file to be passed in the first command-line parameter.
                  ARGS    "testinput/empty.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

# Test integral image
ecbuild_add_test( TARGET  ufo_integral_image
                  SOURCES mains/TestIntegralImage.cc
                  ARGS    "testinput/empty.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo)

# Test geometry calculations
ecbuild_add_test( TARGET  ufo_geometry_calculations
                  SOURCES mains/TestGeometryCalculations.cc
                  ARGS    "testinput/empty.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo)

# Test nearest_neighbor interpolation
ecbuild_add_test( TARGET  ufo_nearest_neighbor_interpolation
                  COMMAND test_NearestNeighborInterpolation.x
                  ARGS    "testinput/empty.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  TEST_DEPENDS test_NearestNeighborInterpolation.x)

# Test superob radar template
ecbuild_add_test( TARGET  ufo_superob_radar_template
                  SOURCES mains/TestSuperObRadarTemplate.cc
                  ARGS    "testinput/empty.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo)

# Test Parameters
ecbuild_add_test( TARGET  ufo_parameters
                  SOURCES mains/TestParameters.cc
                  ARGS    "testinput/parameters.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1 VALIDATE_PARAMETERS=1
                  LIBS    ufo )

# Test operator utils
ecbuild_add_test( TARGET  ufo_operator_utils
                  SOURCES mains/TestOperatorUtils.cc
                  ARGS    "testinput/operatorutils.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

ecbuild_add_test( TARGET  ufo_variables
                  SOURCES mains/TestVariables.cc
                  ARGS    "testinput/variables.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

# Test the iterator over primitive variables and their values
ecbuild_add_test( TARGET  ufo_primitive_variables
                  SOURCES mains/TestPrimitiveVariables.cc
                  ARGS    "testinput/primitive_variables.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

ecbuild_add_test( TARGET  ufo_geovals
                  SOURCES mains/TestGeoVaLs.cc
                  ARGS    "testinput/geovals.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

ecbuild_add_test( TARGET  ufo_geovals_mpi
                  COMMAND ufo_geovals
                  ARGS    "testinput/geovals.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  MPI     4)

ecbuild_add_test( TARGET  ufo_geovals_spec
                  SOURCES mains/TestGeoVaLsSpec.cc
                  ARGS    "testinput/geovals_spec.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

ecbuild_add_test( TARGET  ufo_sampled_locations
                  SOURCES mains/TestSampledLocations.cc
                          ufo/SampledLocations.h
                          ufo/sampled_locations_test.F90
                  ARGS    "testinput/locations.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

# Test obs-space localization computeLocalization(Point3, Point3) for Box car, GC99, SOAR
ecbuild_add_test( TARGET  ufo_obs_localization
                  SOURCES mains/TestObsLocalization.cc
                          ufo/ObsLocalization.h
                  ARGS    "testinput/unit_tests/obslocalization/obs_localization.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  LIBS    ufo )

ecbuild_add_test( TARGET  ufo_recordhandler
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_RecordHandler.x
                  ARGS    "testinput/recordhandler.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_RecordHandler.x )

ecbuild_add_test( TARGET  ufo_geovals_setup_with_mismatched_nvars
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_with_mismatched_nvars.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_with_mismatched_nvars
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup: mismatch in the number of variables.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_with_mismatched_nreduced_vars
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_with_mismatched_nreduced_vars.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_with_mismatched_nreduced_vars
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup: mismatch in the number of reduced variables.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_with_sampling_method_set_to_0
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_with_sampling_method_set_to_0.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_with_sampling_method_set_to_0
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup: sampling method +0 +does not exist.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_with_sampling_method_set_to_3
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_with_sampling_method_set_to_3.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_with_sampling_method_set_to_3
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup: sampling method +3 +does not exist.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_with_method_mislabelled_as_trivial
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_with_method_mislabelled_as_trivial.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_with_method_mislabelled_as_trivial
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup: trivial sampling methods must sample each location exactly once.*")

ecbuild_add_test( TARGET  ufo_geovals_partial_setup_with_mismatched_nvars
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_partial_setup_with_mismatched_nvars.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_partial_setup_with_mismatched_nvars
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_partial_setup: mismatch in the number of variables.*")

ecbuild_add_test( TARGET  ufo_geovals_partial_setup_with_sampling_method_set_to_0
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_partial_setup_with_sampling_method_set_to_0.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_partial_setup_with_sampling_method_set_to_0
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_partial_setup: sampling method +0 +does not exist.*")

ecbuild_add_test( TARGET  ufo_geovals_partial_setup_with_sampling_method_set_to_3
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_partial_setup_with_sampling_method_set_to_3.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_partial_setup_with_sampling_method_set_to_3
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_partial_setup: sampling method +3 +does not exist.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_sampling_method_0
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_sampling_method_0.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_sampling_method_0
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup_sampling_method: sampling method +0 +does not exist.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_sampling_method_3
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_sampling_method_3.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_sampling_method_3
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup_sampling_method: sampling method +3 +does not exist.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_sampling_method_with_mismatched_nlocs
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_sampling_method_with_mismatched_nlocs.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_sampling_method_with_mismatched_nlocs
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup_sampling_method: mismatch in nlocs.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_sampling_method_mislabelled_as_trivial
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_sampling_method_mislabelled_as_trivial.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_sampling_method_mislabelled_as_trivial
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup_sampling_method: the method should be trivial but is not.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_trivial_sampling_method_0
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_trivial_sampling_method_0.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_trivial_sampling_method_0
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup_trivial_sampling_method: sampling method +0 +does not exist.*")

ecbuild_add_test( TARGET  ufo_geovals_setup_trivial_sampling_method_3
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_setup_trivial_sampling_method_3.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_setup_trivial_sampling_method_3
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_setup_trivial_sampling_method: sampling method +3 +does not exist.*")

ecbuild_add_test( TARGET  ufo_geovals_set_invalid_default_format
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_set_invalid_default_format.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_set_invalid_default_format
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_set_default_format: format must be either ufo_geoval_sampled or ufo_geoval_reduced.*")

ecbuild_add_test( TARGET  ufo_geovals_get_nonexistent_var
                  COMMAND ${CMAKE_BINARY_DIR}/bin/test_FortranGeoVaLs.x
                  ARGS    "testinput/ufo_geovals_get_nonexistent_var.yaml"
                  ENVIRONMENT OOPS_TRAPFPE=1
                  DEPENDS test_FortranGeoVaLs.x )
set_tests_properties(ufo_geovals_get_nonexistent_var
                     PROPERTIES
                     PASS_REGULAR_EXPRESSION ".*ufo_geovals_get_var d doesnt exist.*")

#####################################################################
# Files for CRTM tests
#####################################################################

list( APPEND crtm_test_input
AerosolCoeff/Little_Endian/AerosolCoeff.bin
AerosolCoeff/netCDF/AerosolCoeff.nc4
AerosolCoeff/Little_Endian/AerosolCoeff.NAAPS.bin
AerosolCoeff/netCDF/AerosolCoeff.NAAPS.nc4
AerosolCoeff/Little_Endian/AerosolCoeff.GOCART-GEOS5.bin
AerosolCoeff/netCDF/AerosolCoeff.GOCART-GEOS5.nc4
AerosolCoeff/Little_Endian/AerosolCoeff.CMAQ.bin
AerosolCoeff/netCDF/AerosolCoeff.CMAQ.nc4
CloudCoeff/Little_Endian/CloudCoeff.bin
CloudCoeff/netCDF/CloudCoeff.nc4
CloudCoeff/netCDF/CloudCoeff_DDA_Moradi_2022.nc4
EmisCoeff/MW_Water/Little_Endian/FASTEM6.MWwater.EmisCoeff.bin
EmisCoeff/IR_Ice/SEcategory/Little_Endian/NPOESS.IRice.EmisCoeff.bin
EmisCoeff/IR_Land/SEcategory/Little_Endian/NPOESS.IRland.EmisCoeff.bin
EmisCoeff/IR_Snow/SEcategory/Little_Endian/NPOESS.IRsnow.EmisCoeff.bin
EmisCoeff/VIS_Ice/SEcategory/Little_Endian/NPOESS.VISice.EmisCoeff.bin
EmisCoeff/VIS_Land/SEcategory/Little_Endian/NPOESS.VISland.EmisCoeff.bin
EmisCoeff/VIS_Snow/SEcategory/Little_Endian/NPOESS.VISsnow.EmisCoeff.bin
EmisCoeff/VIS_Water/SEcategory/Little_Endian/NPOESS.VISwater.EmisCoeff.bin
EmisCoeff/IR_Water/Little_Endian/Nalli.IRwater.EmisCoeff.bin
EmisCoeff/IR_Land/SEcategory/Little_Endian/USGS.IRland.EmisCoeff.bin
EmisCoeff/VIS_Land/SEcategory/Little_Endian/USGS.VISland.EmisCoeff.bin
EmisCoeff/IR_Land/SEcategory/Little_Endian/IGBP.IRland.EmisCoeff.bin
EmisCoeff/VIS_Land/SEcategory/Little_Endian/IGBP.VISland.EmisCoeff.bin
SpcCoeff/Little_Endian/hirs4_metop-a.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/hirs4_metop-a.TauCoeff.bin
SpcCoeff/Little_Endian/amsr2_gcom-w1.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/amsr2_gcom-w1.TauCoeff.bin
SpcCoeff/Little_Endian/amsua_aqua.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/amsua_aqua.TauCoeff.bin
SpcCoeff/Little_Endian/amsua_metop-a.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/amsua_metop-a.TauCoeff.bin
SpcCoeff/Little_Endian/amsua_metop-b.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/amsua_metop-b.TauCoeff.bin
SpcCoeff/Little_Endian/amsua_metop-c.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/amsua_metop-c.TauCoeff.bin
SpcCoeff/Little_Endian/amsua_n15.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/amsua_n15.TauCoeff.bin
SpcCoeff/Little_Endian/amsua_n18.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/amsua_n18.TauCoeff.bin
SpcCoeff/Little_Endian/amsua_n19.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/amsua_n19.TauCoeff.bin
SpcCoeff/Little_Endian/atms_npp.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/atms_npp.TauCoeff.bin
SpcCoeff/Little_Endian/atms_n20.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/atms_n20.TauCoeff.bin
SpcCoeff/Little_Endian/atms_n21.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/atms_n21.TauCoeff.bin
SpcCoeff/Little_Endian/gmi_gpm.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/gmi_gpm.TauCoeff.bin
SpcCoeff/Little_Endian/seviri_m08.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/seviri_m08.TauCoeff.bin
SpcCoeff/Little_Endian/seviri_m09.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/seviri_m09.TauCoeff.bin
SpcCoeff/Little_Endian/seviri_m10.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/seviri_m10.TauCoeff.bin
SpcCoeff/Little_Endian/seviri_m11.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/seviri_m11.TauCoeff.bin
SpcCoeff/Little_Endian/iasi_metop-a.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/iasi_metop-a.TauCoeff.bin
SpcCoeff/Little_Endian/iasi_metop-b.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/iasi_metop-b.TauCoeff.bin
SpcCoeff/Little_Endian/iasi_metop-c.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/iasi_metop-c.TauCoeff.bin
SpcCoeff/Little_Endian/mhs_metop-a.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/mhs_metop-a.TauCoeff.bin
SpcCoeff/Little_Endian/mhs_metop-b.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/mhs_metop-b.TauCoeff.bin
SpcCoeff/Little_Endian/mhs_metop-c.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/mhs_metop-c.TauCoeff.bin
SpcCoeff/Little_Endian/mhs_n18.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/mhs_n18.TauCoeff.bin
SpcCoeff/Little_Endian/mhs_n19.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/mhs_n19.TauCoeff.bin
SpcCoeff/Little_Endian/sndrD1_g15.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/sndrD1_g15.TauCoeff.bin
SpcCoeff/Little_Endian/sndrD2_g15.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/sndrD2_g15.TauCoeff.bin
SpcCoeff/Little_Endian/sndrD3_g15.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/sndrD3_g15.TauCoeff.bin
SpcCoeff/Little_Endian/sndrD4_g15.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/sndrD4_g15.TauCoeff.bin
SpcCoeff/Little_Endian/ssmis_f17.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/ssmis_f17.TauCoeff.bin
SpcCoeff/Little_Endian/ssmis_f18.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/ssmis_f18.TauCoeff.bin
SpcCoeff/Little_Endian/airs_aqua.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/airs_aqua.TauCoeff.bin
SpcCoeff/Little_Endian/viirs-i_n21.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/viirs-i_n21.TauCoeff.bin
SpcCoeff/Little_Endian/viirs-m_n21.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/viirs-m_n21.TauCoeff.bin
SpcCoeff/Little_Endian/v.viirs-m_npp.SpcCoeff.bin
TauCoeff/ODAS/Little_Endian/v.viirs-m_npp.TauCoeff.bin
SpcCoeff/Little_Endian/v.viirs-m_j1.SpcCoeff.bin
TauCoeff/ODAS/Little_Endian/v.viirs-m_j1.TauCoeff.bin
SpcCoeff/Little_Endian/v.modis_aqua.SpcCoeff.bin
TauCoeff/ODAS/Little_Endian/v.modis_aqua.TauCoeff.bin
SpcCoeff/Little_Endian/v.modis_terra.SpcCoeff.bin
TauCoeff/ODAS/Little_Endian/v.modis_terra.TauCoeff.bin
SpcCoeff/Little_Endian/abi_g16.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/abi_g16.TauCoeff.bin
SpcCoeff/Little_Endian/abi_g17.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/abi_g17.TauCoeff.bin
SpcCoeff/Little_Endian/abi_g18.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/abi_g18.TauCoeff.bin
SpcCoeff/Little_Endian/abi_g19.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/abi_g19.TauCoeff.bin
SpcCoeff/Little_Endian/abi_gr.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/abi_gr.TauCoeff.bin
SpcCoeff/Little_Endian/v.abi_g16.SpcCoeff.bin
TauCoeff/ODAS/Little_Endian/v.abi_g16.TauCoeff.bin
SpcCoeff/Little_Endian/v.abi_g17.SpcCoeff.bin
TauCoeff/ODAS/Little_Endian/v.abi_g17.TauCoeff.bin
SpcCoeff/Little_Endian/v.abi_g18.SpcCoeff.bin
TauCoeff/ODAS/Little_Endian/v.abi_g18.TauCoeff.bin
SpcCoeff/Little_Endian/v.abi_g19.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/v.abi_g19.TauCoeff.bin
SpcCoeff/Little_Endian/ahi_himawari8.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/ahi_himawari8.TauCoeff.bin
SpcCoeff/Little_Endian/ahi_himawari9.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/ahi_himawari9.TauCoeff.bin
SpcCoeff/Little_Endian/radiometer_smap.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/radiometer_smap.TauCoeff.bin
SpcCoeff/Little_Endian/avhrr3_metop-a.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/avhrr3_metop-a.TauCoeff.bin
SpcCoeff/Little_Endian/avhrr3_n18.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/avhrr3_n18.TauCoeff.bin
SpcCoeff/Little_Endian/cris-fsr_npp.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/cris-fsr_npp.TauCoeff.bin
SpcCoeff/Little_Endian/cris-fsr_n20.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/cris-fsr_n20.TauCoeff.bin
SpcCoeff/Little_Endian/cris-fsr_n21.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/cris-fsr_n21.TauCoeff.bin
SpcCoeff/Little_Endian/tms_tropics-01.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/tms_tropics-01.TauCoeff.bin
SpcCoeff/Little_Endian/tms_tropics-02.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/tms_tropics-02.TauCoeff.bin
SpcCoeff/Little_Endian/tms_tropics-03.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/tms_tropics-03.TauCoeff.bin
SpcCoeff/Little_Endian/tms_tropics-04.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/tms_tropics-04.TauCoeff.bin
SpcCoeff/Little_Endian/tms_tropics-05.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/tms_tropics-05.TauCoeff.bin
SpcCoeff/Little_Endian/tms_tropics-06.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/tms_tropics-06.TauCoeff.bin
SpcCoeff/Little_Endian/tms_tropics-07.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/tms_tropics-07.TauCoeff.bin
SpcCoeff/Little_Endian/cowvr_ors6.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/cowvr_ors6.TauCoeff.bin
SpcCoeff/Little_Endian/tempest-D_cubesat.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/tempest-D_cubesat.TauCoeff.bin
SpcCoeff/Little_Endian/cpr_cloudsat.SpcCoeff.bin
TauCoeff/ODPS/Little_Endian/cpr_cloudsat.TauCoeff.bin
)

if( crtm_FOUND )
    # symlink to selected CRTM coefficient files.
    create_symlink_filename( ${UFO_CRTM_TESTFILES_PATH}
                             ${CMAKE_CURRENT_BINARY_DIR}/Data
                             ${crtm_test_input} )

    # CALIOP coefficients are not in the current CRTM fix release, so fall back to
    # the copies in ufo-data. Once a CRTM fix release provides them, move these
    # into crtm_test_input and delete this block and ufo-data's crtm_coeff/.
    foreach( coeff SpcCoeff/netCDF/v.caliop.SpcCoeff.nc
                   TauCoeff/ODPS/netCDF/v.caliop.TauCoeff.nc )
      get_filename_component( coeff_name ${coeff} NAME )
      if( EXISTS ${UFO_CRTM_TESTFILES_PATH}/${coeff} )
        set( coeff_src ${UFO_CRTM_TESTFILES_PATH}/${coeff} )
      else()
        set( coeff_src ${ufo_data_testinput_tier_1_local}/crtm_coeff/${coeff_name} )
      endif()
      file( CREATE_LINK ${coeff_src} ${CMAKE_CURRENT_BINARY_DIR}/Data/${coeff_name} SYMBOLIC )
    endforeach()
endif()

#####################################################################
# Files for RTTOV tests
#####################################################################
if( ${rttov_FOUND} )
  if(rttov_VERSION VERSION_GREATER_EQUAL 14.0)
    # Exercises both non-linear and linear RTTOV code paths with empty input batches.
    ecbuild_add_executable( TARGET  test_RTTOVEmptyInput.x
                            SOURCES mains/TestRTTOVEmptyInput.cc
                            LIBS    ufo
                           )
  endif()

  # Determine file extension based on RTTOV version
  if(rttov_VERSION VERSION_GREATER_EQUAL 14.0)
    set(RTTOV_COEF_EXT "nc")
    set(RTTOV_VERSION_SUFFIX "_rttov14")
    set(RTTOV_CAMEL_VERSION "3")
  else()
    set(RTTOV_COEF_EXT "H5")
    set(RTTOV_VERSION_SUFFIX "_rttov12")
    set(RTTOV_CAMEL_VERSION "2")
  endif()

  list( APPEND rttov_coef_data
    rttov7pred54L/rtcoef_dmsp_17_ssmis.dat
    rttov7pred54L/rtcoef_gcom-w_1_amsr2.dat
    rttov7pred54L/rtcoef_gpm_1_gmi.dat
    rttov7pred54L/rtcoef_metop_1_amsuamhs.dat
    rttov7pred54L/rtcoef_metop_2_amsuamhs.dat
    rttov7pred54L/rtcoef_metop_3_amsuamhs.dat
    rttov7pred54L/rtcoef_noaa_15_amsuamhs.dat
    rttov7pred54L/rtcoef_noaa_18_amsuamhs.dat
    rttov7pred54L/rtcoef_noaa_19_amsuamhs.dat
    rttov7pred54L/rtcoef_metop_1_iasi.dat
    rttov7pred54L/rtcoef_noaa_19_amsua.dat
    rttov7pred54L/rtcoef_jpss_0_atms.dat
    rttov7pred54L/rtcoef_noaa_20_atms.dat
    rttov7pred101L/rtcoef_mtg_2_irs.${RTTOV_COEF_EXT}
    rttov13pred54L/rtcoef_noaa_19_amsua_o3.dat
    hydrotable/rttov_hydrotable_noaa_19_amsua_o3.dat
    )
  list( APPEND rttov_emis_atlas_data
    CAMEL_coef_climatology_01Month_V00${RTTOV_CAMEL_VERSION}.${RTTOV_COEF_EXT}
    CAMEL_coef_climatology_06Month_V00${RTTOV_CAMEL_VERSION}.${RTTOV_COEF_EXT}
    pchsr_v10.2.${RTTOV_COEF_EXT}
    pchsr_v10.3.${RTTOV_COEF_EXT}
    pchsr_v11.3.${RTTOV_COEF_EXT}
    pchsr_v12.2.${RTTOV_COEF_EXT}
    pchsr_v12.3.${RTTOV_COEF_EXT}
    pchsr_v8.2.${RTTOV_COEF_EXT}
    pchsr_v8.3.${RTTOV_COEF_EXT}
    pchsr_v9.3.${RTTOV_COEF_EXT}
    )


  # Set RTTOV coefficient directory
  if(DEFINED ENV{RTTOV_LOCAL_COEF_DIR} AND EXISTS $ENV{RTTOV_LOCAL_COEF_DIR})
    set(RTTOV_COEF_DIR "$ENV{RTTOV_LOCAL_COEF_DIR}")
  elseif(DEFINED rttov_SOURCE_DIR AND EXISTS "${rttov_SOURCE_DIR}")
    set(RTTOV_COEF_DIR "${rttov_SOURCE_DIR}/rtcoef${RTTOV_VERSION_SUFFIX}")
  elseif(DEFINED rttov_BASE_DIR AND EXISTS "${rttov_BASE_DIR}/etc")
    set(RTTOV_COEF_DIR "${rttov_BASE_DIR}/etc/rtcoef${RTTOV_VERSION_SUFFIX}")
  endif()
  message(STATUS "RTTOV coefficient directory: ${RTTOV_COEF_DIR}")

  if(DEFINED ENV{RTTOV_LOCAL_EMIS_ATLAS_DIR} AND EXISTS $ENV{RTTOV_LOCAL_EMIS_ATLAS_DIR})
    set(RTTOV_EMIS_ATLAS_DIR "$ENV{RTTOV_LOCAL_EMIS_ATLAS_DIR}")
  elseif(DEFINED rttov_SOURCE_DIR AND EXISTS "${rttov_SOURCE_DIR}")
    set(RTTOV_EMIS_ATLAS_DIR "${rttov_SOURCE_DIR}/emis_data")
  elseif(DEFINED rttov_BASE_DIR AND EXISTS "${rttov_BASE_DIR}/etc")
    set(RTTOV_EMIS_ATLAS_DIR "${rttov_BASE_DIR}/etc/emis_data")
  endif()
  message(STATUS "RTTOV emissivity atlas directory: ${RTTOV_EMIS_ATLAS_DIR}")

  # Handle mietable (v12) or hydrotable (v14)
  if(rttov_VERSION VERSION_GREATER_EQUAL 14.0)
    # RTTOV v14: use NetCDF hydrotable file directly
    if(EXISTS "${RTTOV_COEF_DIR}/hydrotable/rttov_hydrotable_metop_amsuamhs.nc")
      list(APPEND rttov_coef_data "hydrotable/rttov_hydrotable_metop_amsuamhs.nc")
    endif()
  else()
    # RTTOV v12: extract mietable from tar.zst archive
    if(EXISTS "${RTTOV_COEF_DIR}/mietable/mietable_metop_amsuamhs.tar.zst")
      set(archive "${RTTOV_COEF_DIR}/mietable/mietable_metop_amsuamhs.tar.zst")
      set(out_dir "${CMAKE_CURRENT_BINARY_DIR}/Data/")
      if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.18)
        file(ARCHIVE_EXTRACT INPUT ${archive} DESTINATION ${out_dir} VERBOSE)
      else()
        file(MAKE_DIRECTORY ${out_dir})
        execute_process(
          COMMAND ${CMAKE_COMMAND} -E tar xf ${archive}
          WORKING_DIRECTORY {out_dir}
          RESULT_VARIABLE ret
          )
        if(NOT ret EQUAL 0)
          message(FATAL_ERROR "extract ${archive} => ${out_dir}    ${ret}")
        endif()
      endif()
    elseif(EXISTS "${RTTOV_COEF_DIR}/mietable/mietable_metop_amsuamhs.bin")
      list(APPEND rttov_coef_data "mietable/mietable_metop_amsuamhs.bin")
    endif()
  endif()

  # Symlink RTcoef files
  create_symlink_filename( ${RTTOV_COEF_DIR}
                           ${CMAKE_CURRENT_BINARY_DIR}/Data
                           ${rttov_coef_data} )

  # Create symlink for noaa hydrotable pointing to metop hydrotable (v14 only)
  if(rttov_VERSION VERSION_GREATER_EQUAL 14.0)
    file(CREATE_LINK ${CMAKE_CURRENT_BINARY_DIR}/Data/rttov_hydrotable_metop_amsuamhs.nc
                     ${CMAKE_CURRENT_BINARY_DIR}/Data/rttov_hydrotable_noaa_amsuamhs.nc
                     SYMBOLIC)
  endif()

  # Symlink Emissivity atlas files
  create_symlink_filename( ${RTTOV_EMIS_ATLAS_DIR}
                           ${CMAKE_CURRENT_BINARY_DIR}/Data
                           ${rttov_emis_atlas_data} )

endif()

######
#Files for geos-aero tests
######

if( ${geos-aero_FOUND} )
list( APPEND geos-aero_test_data
Data/optics_BC.v1_3_.nc
Data/optics_BRC.v1_5_.nc
Data/optics_DU.v15_3_.nc
Data/optics_NI.v2_5_.nc
Data/optics_OC.v1_3_.nc
Data/optics_SS.v3_3_.nc
Data/optics_SU.v1_3_.nc
)

CREATE_SYMLINK_FILENAME( ${geos-aero_SOURCE_DIR}/test/
                         ${CMAKE_CURRENT_BINARY_DIR}/Data
                         ${geos-aero_test_data} )

list( APPEND geos-aero_test_input
testinput/geosaod.rc
testinput/Chem_MieRegistry.rc)

CREATE_SYMLINK_FILENAME( ${geos-aero_SOURCE_DIR}/test/
                         ${CMAKE_CURRENT_BINARY_DIR}
                         ${geos-aero_test_input} )

endif( ${geos-aero_FOUND} )

add_subdirectory(testinput/instrumentTests)
add_subdirectory(testinput/unit_tests)
