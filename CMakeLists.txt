cmake_minimum_required(VERSION 3.12)
# the project must not have the name of the module: Gaudi writes <project>.components and
# <module>.components, and the same name gives two build rules for one file
project(DisplacedTracking LANGUAGES CXX)

# Standalone build of the CombinatorialTrackFinder of k4RecTracker
# (pull request key4hep/k4RecTracker#123). The sources are copies of k4RecTracker/Tracking:
#   components/CombinatorialTrackFinder.{h,cpp}     the Gaudi algorithm
#   include|src/combinatorial_track_finder/          the Gaudi-free tools (one library)
#   test/testCombinatorialTrackFinder/               unit tests, end-to-end test, example steering
# The Gaudi module is called CombinatorialTrackFinder (k4RecTracker's is called Tracking), so
# do not load both in one job: they provide the same component.

find_package(DD4hep REQUIRED COMPONENTS DDRec)
find_package(Eigen3 REQUIRED)
find_package(Gaudi REQUIRED)
find_package(EDM4HEP REQUIRED)
find_package(k4FWCore REQUIRED)
find_package(podio REQUIRED)

include(GNUInstallDirs)
include(CTest)

# the Key4hep defaults, as in k4RecTracker: RelWithDebInfo when no build type is given, C++20,
# the warning flags and the install RPATH (the installed module finds its tools library)
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}/cmake")
include(cmake/Key4hepConfig.cmake)

# ---- the Gaudi-free tools: the two searches, the helix, the layer geometry, the track states ----
file(GLOB tool_sources CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/src/combinatorial_track_finder/*.cpp)
file(GLOB tool_headers CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/include/combinatorial_track_finder/*.h)
add_library(CombinatorialTrackFinderTools SHARED ${tool_sources})
target_include_directories(CombinatorialTrackFinderTools PUBLIC
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include/combinatorial_track_finder>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/${PROJECT_NAME}>)
target_link_libraries(CombinatorialTrackFinderTools PUBLIC EDM4HEP::edm4hep DD4hep::DDRec DD4hep::DDCore Eigen3::Eigen)
set_target_properties(CombinatorialTrackFinderTools PROPERTIES PUBLIC_HEADER "${tool_headers}")

# ---- the Gaudi module with the CombinatorialTrackFinder algorithm ----
gaudi_add_module(CombinatorialTrackFinder
  SOURCES components/CombinatorialTrackFinder.cpp
  LINK
    Gaudi::GaudiKernel
    k4FWCore::k4FWCore
    k4FWCore::k4Interface
    EDM4HEP::edm4hep
    DD4hep::DDRec
    DD4hep::DDCore
    Eigen3::Eigen
    CombinatorialTrackFinderTools
)

install(TARGETS CombinatorialTrackFinderTools
  EXPORT ${PROJECT_NAME}Targets
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}" COMPONENT shlib
  PUBLIC_HEADER DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/${PROJECT_NAME}" COMPONENT dev
)

# ---- tests: `ctest` in the build directory ----
if(BUILD_TESTING)
  # helix extrapolation maths: analytic crossings vs an independent RK4 Lorentz-force integration
  add_executable(test_HelixExtrapolator test/testCombinatorialTrackFinder/test_HelixExtrapolator.cpp)
  target_link_libraries(test_HelixExtrapolator PRIVATE CombinatorialTrackFinderTools)
  add_test(NAME test_HelixExtrapolator COMMAND test_HelixExtrapolator)

  # toy calibration of the multiple-scattering-aware kink chi2
  add_executable(test_TrackQuality test/testCombinatorialTrackFinder/test_TrackQuality.cpp)
  target_link_libraries(test_TrackQuality PRIVATE CombinatorialTrackFinderTools)
  add_test(NAME test_TrackQuality COMMAND test_TrackQuality)

  # end-to-end test: 10 simulated muons in CLD -> digitisation -> tracks -> checks.
  # `run` (written by Gaudi in the build directory) sets the environment of the build tree.
  # It runs in the build directory, so its output files stay out of the source tree.
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testCombinatorialTrackFinder)
  add_test(NAME test_CombinatorialTrackFinder
    COMMAND ${CMAKE_BINARY_DIR}/run sh +x ${PROJECT_SOURCE_DIR}/test/testCombinatorialTrackFinder/test_CombinatorialTrackFinder.sh)
  set_tests_properties(test_CombinatorialTrackFinder PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/testCombinatorialTrackFinder")
endif()
