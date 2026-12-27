# Electron cyclotron waves (docs/electron-cyclotron-waves.md).
target_sources(milca_mhd PRIVATE src/generated/milca_ec_wave_leaves.f90 src/mhd/shkarofsky.f90
    src/mhd/ec_waves.f90 src/mhd/ec_deposition.f90)
add_executable(test_ec_waves test/test_ec_waves.f90)
target_link_libraries(test_ec_waves PRIVATE milca_ideal_flux_charts)
foreach(case functions vacuum slab cutoff snell absorption depth angle relativistic derivative torus)
    add_test(NAME ec_waves_${case} COMMAND test_ec_waves ${case})
    set_tests_properties(ec_waves_${case} PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(ec_waves_${case} fast CLASSES mhd TARGETS test_ec_waves)
endforeach()
add_executable(ec_heating app/ec_heating.f90)
target_link_libraries(ec_heating PRIVATE milca_ideal_vmec)
# The sum over the shells is the absorbed power of 1 MW, for a tokamak and a stellarator
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/ec-heating)
foreach(device tokamak stellarator)
    add_test(NAME ec_heating_${device}
        COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/ec-heating
        sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/examples/heating/${device}.nml \
            && $<TARGET_FILE:ec_heating> ${CMAKE_SOURCE_DIR}/examples/heating/${device}_heating.nml \
            | awk '{print} /^absorbed/ {a = $3} NF == 3 && $1 + 0 > 0 {p += $2} \
                END {exit !(a > 0.2 && (p - a)^2 < 1e-9)}'")
    set_tests_properties(ec_heating_${device} PROPERTIES TIMEOUT 120 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(ec_heating_${device} fast CLASSES mhd apps TARGETS ec_heating nested_equilibrium)
endforeach()
if(TARGET gen_ec_waves)
    add_test(NAME ec_wave_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ec_waves>
        -DLEAF=milca_ec_wave_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ec_wave_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ec-waves-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(ec_wave_leaves_regeneration fast CLASSES mhd TARGETS gen_ec_waves)
endif()
