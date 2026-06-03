# CMT-FBT reproduction harness used by the QAM-FBT artifact.
# This build intentionally links OpenFHE v1.4.0 exactly.

cmake_minimum_required(VERSION 3.16)
project(sota_dumezy2025 CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Resolution order: (1) -DOpenFHE_DIR=..., (2) $OpenFHE_DIR,
# (3) artifact-local third_party/openfhe-1.4.0-install.
if(NOT DEFINED OpenFHE_DIR OR OpenFHE_DIR STREQUAL "")
    if(DEFINED ENV{OpenFHE_DIR} AND NOT "$ENV{OpenFHE_DIR}" STREQUAL "")
        set(OpenFHE_DIR "$ENV{OpenFHE_DIR}")
    else()
        get_filename_component(_SOTA_OPENFHE_DEFAULT
            "${CMAKE_CURRENT_SOURCE_DIR}/../../third_party/openfhe-1.4.0-install/lib/OpenFHE"
            ABSOLUTE)
        set(OpenFHE_DIR "${_SOTA_OPENFHE_DEFAULT}")
    endif()
endif()
set(OpenFHE_DIR "${OpenFHE_DIR}" CACHE PATH
    "OpenFHE 1.4.0 install dir (override via -DOpenFHE_DIR=...)")
message(STATUS "[SOTA repro] OpenFHE_DIR = ${OpenFHE_DIR}")

find_package(OpenFHE 1.4.0 EXACT REQUIRED PATHS ${OpenFHE_DIR} NO_DEFAULT_PATH)

message(STATUS "[SOTA repro] Using OpenFHE ${OpenFHE_VERSION}")
message(STATUS "[SOTA repro]   include : ${OpenFHE_INCLUDE}")
message(STATUS "[SOTA repro]   libdir  : ${OpenFHE_LIBDIR}")

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenFHE_CXX_FLAGS}")

# Force DT_RPATH (not DT_RUNPATH) so the OpenFHE 1.4.0 libdir also resolves
# OpenFHE's TRANSITIVE deps (libpke NEEDS libbinfhe.so.1); otherwise the loader
# falls back to the system OpenFHE 1.5.1 → undefined-symbol crash.
set(CMAKE_EXE_LINKER_FLAGS
    "${CMAKE_EXE_LINKER_FLAGS} -Wl,--disable-new-dtags")
set(CMAKE_SHARED_LINKER_FLAGS
    "${CMAKE_SHARED_LINKER_FLAGS} -Wl,--disable-new-dtags")

add_subdirectory(common)
add_subdirectory(akp_fbt)
