cmake_minimum_required(VERSION 3.20)
project(qam_fbt_artifact CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(QAMFBT_WITH_OPENFHE "Build OpenFHE-backed paper experiment drivers" ON)

enable_testing()

add_library(qamfbt_common STATIC
    src/common/params.cpp
    src/common/margin.cpp
    src/common/noise_measure.cpp
    src/common/opcount.cpp
    src/core/constellation.cpp
    src/core/radial_gate.cpp
    src/core/angular_selector.cpp
    src/core/angular_bkss.cpp
    src/core/radial_cardinal_gate.cpp
    src/core/qam_fbt_grouped.cpp
    src/core/qam_lifting.cpp
    src/core/qam_modeb_lift.cpp
    src/core/qam_fbt_v5/qam_slots_mvb.cpp
    src/core/qam_fbt_v5/qam_live_lifting.cpp
    src/core/qam_fbt_v5/qam_p1alt_modp.cpp
    src/core/qam_fbt_v5/qam_standalone_fbt.cpp
    src/core/qam_output_decode.cpp
    src/core/qam_fbt.cpp
    src/core/prewindow.cpp
    src/baseline/exp_chebyshev.cpp
    src/baseline/akp_fbt_wrapper.cpp)
target_include_directories(qamfbt_common PUBLIC src)

get_filename_component(QAMFBT_ARTIFACT_ROOT
    "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
file(MAKE_DIRECTORY
    ${QAMFBT_ARTIFACT_ROOT}/results/raw
    ${QAMFBT_ARTIFACT_ROOT}/results/paper_tables)

if(QAMFBT_WITH_OPENFHE)
  if(NOT DEFINED OpenFHE_DIR OR OpenFHE_DIR STREQUAL "")
    if(DEFINED ENV{OpenFHE_DIR} AND NOT "$ENV{OpenFHE_DIR}" STREQUAL "")
      set(OpenFHE_DIR "$ENV{OpenFHE_DIR}")
    else()
      get_filename_component(_QAMFBT_OPENFHE_DEFAULT
        "${CMAKE_CURRENT_SOURCE_DIR}/../../third_party/openfhe-1.4.0-install/lib/OpenFHE"
        ABSOLUTE)
      set(OpenFHE_DIR "${_QAMFBT_OPENFHE_DEFAULT}")
    endif()
  endif()
  set(OpenFHE_DIR "${OpenFHE_DIR}" CACHE PATH
      "OpenFHE 1.4.0 install dir; override with -DOpenFHE_DIR=...")
  message(STATUS "[qam-fbt artifact] OpenFHE_DIR = ${OpenFHE_DIR}")

  find_package(OpenFHE 1.4.0 EXACT REQUIRED PATHS ${OpenFHE_DIR}
               NO_DEFAULT_PATH)
  string(APPEND CMAKE_CXX_FLAGS " ${OpenFHE_CXX_FLAGS}")

  target_compile_definitions(qamfbt_common PUBLIC QAMFBT_WITH_OPENFHE=1)
  target_include_directories(qamfbt_common PUBLIC
      ${OpenFHE_INCLUDE}
      ${OpenFHE_INCLUDE}/third-party/include
      ${OpenFHE_INCLUDE}/core
      ${OpenFHE_INCLUDE}/pke
      ${OpenFHE_INCLUDE}/binfhe)
  target_link_directories(qamfbt_common PUBLIC ${OpenFHE_LIBDIR})
  target_link_libraries(qamfbt_common PUBLIC ${OpenFHE_SHARED_LIBRARIES})
  target_link_options(qamfbt_common PUBLIC "-Wl,--disable-new-dtags")
  set_target_properties(qamfbt_common PROPERTIES
      BUILD_RPATH "${OpenFHE_LIBDIR}"
      INSTALL_RPATH "${OpenFHE_LIBDIR}")
endif()

function(qam_add_target name source)
  add_executable(${name} ${source})
  target_link_libraries(${name} PRIVATE qamfbt_common)
  if(QAMFBT_WITH_OPENFHE)
    target_link_options(${name} PRIVATE "-Wl,--disable-new-dtags")
    set_target_properties(${name} PROPERTIES
        BUILD_RPATH "${OpenFHE_LIBDIR}"
        INSTALL_RPATH "${OpenFHE_LIBDIR}")
  endif()
endfunction()

# Fast correctness/unit checks used by the artifact smoke suite.
qam_add_target(test_margin tests/test_margin.cpp)
qam_add_target(test_constellation tests/test_constellation.cpp)
qam_add_target(test_noise_measure tests/test_noise_measure.cpp)
qam_add_target(test_radial_cardinal_gate tests/test_radial_cardinal_gate.cpp)
qam_add_target(test_angular_bkss_plain tests/test_angular_bkss_plain.cpp)
qam_add_target(test_qam_output_decode tests/test_qam_output_decode.cpp)

add_test(NAME test_margin COMMAND test_margin)
add_test(NAME test_constellation COMMAND test_constellation)
add_test(NAME test_noise_measure COMMAND test_noise_measure)
add_test(NAME test_radial_cardinal_gate COMMAND test_radial_cardinal_gate)
add_test(NAME test_angular_bkss_plain COMMAND test_angular_bkss_plain)
add_test(NAME test_qam_output_decode COMMAND test_qam_output_decode)

if(QAMFBT_WITH_OPENFHE)
  # Paper experiment drivers.
  qam_add_target(e0_margin experiments/e0_margin.cpp)
  qam_add_target(e0_sigma_measure experiments/e0_sigma_measure.cpp)
  qam_add_target(e7_rbd_sweep_e5_cross experiments/e7_rbd_sweep_e5_cross.cpp)
  qam_add_target(s1b_lifting_sigma_measure experiments/s1b_lifting_sigma_measure.cpp)
  qam_add_target(e1_baseline_akp experiments/e1_baseline_akp.cpp)
  qam_add_target(e1_standalone_to_knee experiments/e1_standalone_to_knee.cpp)
  qam_add_target(test_akp_fbt_standalone tests/test_akp_fbt_standalone.cpp)
  qam_add_target(test_qam_standalone_hom_smoke tests/test_qam_standalone_hom_smoke.cpp)

  add_test(NAME qam_standalone_smoke
      COMMAND test_qam_standalone_hom_smoke 14 33002
      WORKING_DIRECTORY ${QAMFBT_ARTIFACT_ROOT})
endif()
