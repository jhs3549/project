add_library(dumezy_common STATIC
    kproduct.cpp
    cleaning.cpp
    bmt.cpp
    cmt.cpp
    slot_mvb.cpp
    fdd.cpp
    bmt_fbt.cpp)

target_include_directories(dumezy_common PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${OpenFHE_INCLUDE}
    ${OpenFHE_INCLUDE}/third-party/include
    ${OpenFHE_INCLUDE}/core
    ${OpenFHE_INCLUDE}/pke
    ${OpenFHE_INCLUDE}/binfhe)
target_link_directories(dumezy_common PUBLIC ${OpenFHE_LIBDIR})
target_link_libraries(dumezy_common PUBLIC ${OpenFHE_SHARED_LIBRARIES})
set_target_properties(dumezy_common PROPERTIES
    BUILD_RPATH "${OpenFHE_LIBDIR}"
    INSTALL_RPATH "${OpenFHE_LIBDIR}")

set(QAMFBT_SRC ${CMAKE_CURRENT_SOURCE_DIR}/../../qam-fbt/src)
set(QAMFBT_V5_CORE_SRC
    ${QAMFBT_SRC}/core/qam_fbt_v5/qam_slots_mvb.cpp
    ${QAMFBT_SRC}/core/qam_fbt_v5/qam_live_lifting.cpp
    ${QAMFBT_SRC}/core/qam_fbt_v5/qam_p1alt_modp.cpp
    ${QAMFBT_SRC}/core/qam_modeb_lift.cpp
    ${QAMFBT_SRC}/core/angular_bkss.cpp
    ${QAMFBT_SRC}/core/angular_selector.cpp
    ${QAMFBT_SRC}/core/prewindow.cpp
    ${QAMFBT_SRC}/core/radial_cardinal_gate.cpp
    ${QAMFBT_SRC}/core/constellation.cpp)

function(add_artifact_driver name)
  add_executable(${name}
      ${ARGN}
      fdd_mvb_backend.cpp
      ${QAMFBT_V5_CORE_SRC})
  target_include_directories(${name} PRIVATE ${QAMFBT_SRC})
  target_compile_definitions(${name} PRIVATE QAMFBT_WITH_OPENFHE=1)
  target_link_libraries(${name} PRIVATE dumezy_common)
  set_target_properties(${name} PROPERTIES
      BUILD_RPATH "${OpenFHE_LIBDIR}"
      INSTALL_RPATH "${OpenFHE_LIBDIR}")
endfunction()

add_artifact_driver(test_qam_multiring_slots_mvb_smoke
    test_qam_multiring_slots_mvb_smoke.cpp)
add_artifact_driver(test_e8_multiring_lifter_k4_k8
    test_e8_multiring_lifter_k4_k8.cpp)
add_artifact_driver(test_e8_multiring_lifter_k8_angle_from_ring
    test_e8_multiring_lifter_k8_angle_from_ring.cpp)
add_artifact_driver(test_e2_r5_reportable_sweep
    test_e2_r5_reportable_sweep.cpp
    cmt_fbt_reference.cpp)
