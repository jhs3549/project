# AKP-FBT benchmark — uses parent's OpenFHE v1.4.0 binding.
add_executable(akp_fbt_bench akp_fbt_bench.cpp)

target_include_directories(akp_fbt_bench PRIVATE
    ${OpenFHE_INCLUDE}
    ${OpenFHE_INCLUDE}/third-party/include
    ${OpenFHE_INCLUDE}/core
    ${OpenFHE_INCLUDE}/pke
    ${OpenFHE_INCLUDE}/binfhe
)
target_link_directories(akp_fbt_bench PRIVATE ${OpenFHE_LIBDIR})
target_link_libraries(akp_fbt_bench PRIVATE ${OpenFHE_SHARED_LIBRARIES})

# Embed RPATH so the binary loads OpenFHE v1.4.0 (NOT system v1.5.1).
set_target_properties(akp_fbt_bench PROPERTIES
    BUILD_RPATH   "${OpenFHE_LIBDIR}"
    INSTALL_RPATH "${OpenFHE_LIBDIR}"
)

find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(akp_fbt_bench PRIVATE OpenMP::OpenMP_CXX)
endif()
