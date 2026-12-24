# TIAGO's inference core links fortinfer (NUTS, PSIS), built on MILCA's fortnum.
if(NOT TARGET fortinfer)
    include(FetchContent)
    set(MILCA_FORTINFER_REVISION "1173d6cbcb63cf4d2d13dfe2165b4288752a2c10")
    FetchContent_Declare(fortinfer
        GIT_REPOSITORY https://github.com/lazy-fortran/fortinfer.git
        GIT_TAG ${MILCA_FORTINFER_REVISION})
    FetchContent_MakeAvailable(fortinfer)
endif()
include("${MILCA_TIAGO_SOURCE_DIR}/cmake/TiagoInferenceCore.cmake")
add_library(milca_tiago_island STATIC "${CMAKE_CURRENT_LIST_DIR}/island_mse_posterior.f90")
target_link_libraries(milca_tiago_island PUBLIC
    milca_mhd tiago_inference_core tiago_point_diagnostics)
add_executable(test_tiago_island "${CMAKE_CURRENT_LIST_DIR}/test_tiago_island.f90")
target_link_libraries(test_tiago_island PRIVATE
    milca_tiago_island milca_nn_vacuum_test)
foreach(case IN ITEMS vacuum pressure)
    add_test(NAME tiago_island_${case} COMMAND test_tiago_island ${case})
    set_tests_properties(tiago_island_${case} PROPERTIES
        LABELS "mhd;tiago" PROCESSORS 4 TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
# Cross-model case: Biot-Savart observations with all coil harmonics, fitted
# with the P3, nr=8, three-mode provider (13 to 20 min and 8 GB at 8 threads).
add_test(NAME tiago_island_direct COMMAND test_tiago_island direct 8 3 3)
set_tests_properties(tiago_island_direct PROPERTIES
    LABELS "mhd;tiago" PROCESSORS 8 TIMEOUT 2400
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
# Magnetic sensors outside a nested equilibrium.
add_library(milca_tiago_magnetics STATIC
    "${MILCA_TIAGO_SOURCE_DIR}/src/solver/plasma_field_source.f90"
    "${MILCA_TIAGO_SOURCE_DIR}/src/solver/plasma_support.f90"
    "${CMAKE_CURRENT_LIST_DIR}/nested_magnetics.f90")
target_link_libraries(milca_tiago_magnetics PUBLIC milca_mhd fortio::fortio)
add_executable(test_tiago_magnetics "${CMAKE_CURRENT_LIST_DIR}/test_tiago_magnetics.f90")
target_link_libraries(test_tiago_magnetics PRIVATE milca_tiago_magnetics)
add_test(NAME tiago_magnetics COMMAND test_tiago_magnetics)
set_tests_properties(tiago_magnetics PROPERTIES
    LABELS "mhd;tiago" PROCESSORS 4 TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_tiago_island_magnetics
    "${CMAKE_CURRENT_LIST_DIR}/test_tiago_island_magnetics.f90")
target_link_libraries(test_tiago_island_magnetics PRIVATE
    milca_tiago_magnetics milca_nn_vacuum_test)
add_test(NAME tiago_island_magnetics COMMAND test_tiago_island_magnetics)
set_tests_properties(tiago_island_magnetics PROPERTIES
    LABELS "mhd;tiago" PROCESSORS 4 TIMEOUT 600
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Coil currents, profiles and flux from the magnetic sensors.
add_library(milca_tiago_reconstruction STATIC
    "${MILCA_TIAGO_SOURCE_DIR}/src/solver/coil_kernels.f90"
    "${CMAKE_CURRENT_LIST_DIR}/nested_posterior.f90")
target_link_libraries(milca_tiago_reconstruction PUBLIC
    milca_tiago_magnetics milca_ideal_vmec tiago_inference_core)
add_executable(test_tiago_reconstruction
    "${CMAKE_CURRENT_LIST_DIR}/test_tiago_reconstruction.f90")
target_link_libraries(test_tiago_reconstruction PRIVATE milca_tiago_reconstruction)
add_test(NAME tiago_reconstruction COMMAND test_tiago_reconstruction)
set_tests_properties(tiago_reconstruction PROPERTIES
    LABELS "mhd;tiago" PROCESSORS 4 TIMEOUT 900
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
