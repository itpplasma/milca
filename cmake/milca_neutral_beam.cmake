# Neutral beam deposition and slowing down (docs/neutral-beams.md).
target_sources(milca_mhd PRIVATE src/generated/milca_neutral_beam_leaves.f90
    src/mhd/flux_line.f90 src/mhd/beam_stopping.f90 src/mhd/fast_ions.f90
    src/mhd/neutral_beam.f90
    src/mhd/beam_source.f90 src/mhd/beam_duct.f90 src/mhd/wall_heat.f90 src/generated/milca_wall_heat_leaves.f90)
# One fast ion in a uniform plasma, reference of the tests of beams and orbits
add_library(milca_fast_ion_life STATIC test/support/fast_ion_life.f90)
add_executable(test_neutral_beam test/test_neutral_beam.f90)
target_link_libraries(test_neutral_beam PRIVATE milca_fast_ion_life milca_ideal_flux_charts milca_continuum milca_quantum)
add_test(NAME neutral_beam COMMAND test_neutral_beam)
set_tests_properties(neutral_beam PROPERTIES TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(neutral_beam fast CLASSES mhd TARGETS test_neutral_beam)
add_executable(neutral_beam app/neutral_beam.f90)
target_link_libraries(neutral_beam PRIVATE milca_ideal_vmec)
# The powers to electrons and ions and the shine-through are the 2 MW of the beam, for the tokamak
# and the stellarator of the examples of ec_heating. The account repeats that to rounding
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/neutral-beam)
foreach(device tokamak stellarator)
    add_test(NAME neutral_beam_program_${device}
        COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/neutral-beam
        sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/examples/heating/${device}.nml \
            && $<TARGET_FILE:neutral_beam> ${CMAKE_SOURCE_DIR}/examples/neutral-beams/${device}.nml \
            | awk '{print} /^shine/ {s = $4} /^to (electrons|ions)/ {p += $4} \
                /^# fast .* closed/ {c = 1} \
                END {exit !(c && s > 0.001 && s < 0.5 && (p - 2*(1 - s))^2 < 1e-6)}'")
    set_tests_properties(neutral_beam_program_${device} PROPERTIES TIMEOUT 120 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(neutral_beam_program_${device} fast CLASSES mhd apps
        TARGETS neutral_beam nested_equilibrium)
endforeach()
if(TARGET gen_neutral_beam)
    foreach(kind f90 cuh)
        add_test(NAME neutral_beam_leaves_regeneration_${kind} COMMAND ${CMAKE_COMMAND}
            -DGENERATOR=$<TARGET_FILE:gen_neutral_beam>
            -DLEAF=milca_neutral_beam_leaves.${kind}
            -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_neutral_beam_leaves.${kind}
            -DWORK=${CMAKE_BINARY_DIR}/neutral-beam-regeneration-${kind}
            -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
        milca_test_labels(neutral_beam_leaves_regeneration_${kind} fast CLASSES mhd TARGETS gen_neutral_beam)
    endforeach()
endif()

# Loads of beams on the wall (docs/beam-loads.md)
add_executable(wall_heat app/wall_heat.f90)
target_link_libraries(wall_heat PRIVATE milca_mhd)
add_executable(test_beam_loads test/test_beam_loads.f90)
target_link_libraries(test_beam_loads PRIVATE milca_mhd)
add_test(NAME beam_loads COMMAND test_beam_loads)
milca_test_labels(beam_loads fast CLASSES mhd TARGETS test_beam_loads)
add_executable(test_beam_duct test/test_beam_duct.f90)
target_link_libraries(test_beam_duct PRIVATE milca_mhd)
add_test(NAME beam_duct COMMAND test_beam_duct)
milca_test_labels(beam_duct fast CLASSES mhd TARGETS test_beam_duct)
if(TARGET gen_wall_heat)
    add_test(NAME wall_heat_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_wall_heat>
        -DLEAF=milca_wall_heat_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_wall_heat_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/wall-heat-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(wall_heat_leaves_regeneration fast CLASSES mhd TARGETS gen_wall_heat)
endif()
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/beam-loads)
add_test(NAME beam_loads_program COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_beam_loads.sh
    $<TARGET_FILE:test_fast_outside> $<TARGET_FILE:neutral_beam> $<TARGET_FILE:wall_heat>
    ${CMAKE_SOURCE_DIR}/examples $<TARGET_FILE:alpha_orbits> WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/beam-loads)
set_tests_properties(beam_loads_program PROPERTIES TIMEOUT 240 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(beam_loads_program fast CLASSES mhd apps
    TARGETS test_fast_outside neutral_beam wall_heat alpha_orbits)
