# Orbits with derivatives, and alpha particles on a GPU (docs/markers.md). Without the option the
# entry points report status -1, so that every caller builds and links everywhere.
option(MILCA_ENABLE_CUDA "Build the GPU paths" OFF)
if(MILCA_ENABLE_CUDA)
    if(NOT CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES native)
    endif()
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    add_library(milca_boozer_gpu OBJECT src/mhd/boozer_mc_gpu.cu)
    target_include_directories(milca_boozer_gpu PRIVATE src/generated)
    target_compile_features(milca_boozer_gpu PRIVATE cuda_std_17)
    target_sources(milca_ideal_vmec PRIVATE $<TARGET_OBJECTS:milca_boozer_gpu>)
    target_link_libraries(milca_ideal_vmec PUBLIC CUDA::cudart_static stdc++)
else()
    target_sources(milca_ideal_vmec PRIVATE src/mhd/boozer_mc_gpu_absent.c)
endif()
add_executable(test_boozer_mc_path test/test_boozer_mc_path.f90)
target_link_libraries(test_boozer_mc_path PRIVATE milca_ideal_vmec)
set(cases tables order derivatives losses kicks midpoint midpoint_losses)
if(MILCA_ENABLE_CUDA)
    list(APPEND cases gpu_double gpu_single gpu_collisions_double gpu_collisions_single
        gpu_flights_double gpu_flights_single gpu_midpoint_double gpu_midpoint_single)
endif()
foreach(case ${cases})
    add_test(NAME boozer_mc_path_${case} COMMAND test_boozer_mc_path ${case} wout_boozer_mc.nc
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/boozer-mc)
    set_tests_properties(boozer_mc_path_${case} PROPERTIES TIMEOUT 120 FIXTURES_REQUIRED boozer_mc
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(boozer_mc_path_${case} fast CLASSES mhd
        TARGETS test_boozer_mc_path nested_equilibrium)
endforeach()
