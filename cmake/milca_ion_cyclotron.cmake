# Ion cyclotron waves (docs/ion-cyclotron-waves.md).
target_sources(milca_mhd PRIVATE src/generated/milca_ion_cyclotron_leaves.f90
    src/mhd/ic_dielectric.f90 src/mhd/ic_full_wave.f90)
add_executable(test_ic_waves test/test_ic_waves.f90)
target_link_libraries(test_ic_waves PRIVATE milca_mhd)
foreach(case tensor budden oblique axes torus)
    add_test(NAME ic_waves_${case} COMMAND test_ic_waves ${case})
    set_tests_properties(ic_waves_${case} PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(ic_waves_${case} fast CLASSES mhd TARGETS test_ic_waves)
endforeach()
if(TARGET gen_ion_cyclotron)
    add_test(NAME ion_cyclotron_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ion_cyclotron>
        -DLEAF=milca_ion_cyclotron_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ion_cyclotron_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ion-cyclotron-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(ion_cyclotron_leaves_regeneration fast CLASSES mhd TARGETS gen_ion_cyclotron)
endif()
