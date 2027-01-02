# Engineering limits of a device (docs/magnets.md, docs/coil-stress.md, docs/power-plant.md, docs/shield.md).
target_sources(milca_core PRIVATE src/generated/milca_magnet_leaves.f90
    src/engineering/superconductor.f90
    src/generated/milca_plant_leaves.f90 src/engineering/power_plant.f90
    src/engineering/shield_table.f90 src/engineering/neutron_shield.f90)
target_sources(milca_equilibrium PRIVATE src/engineering/conductor_field.f90
    src/engineering/coil_stress.f90)
target_sources(milca_mhd PRIVATE src/engineering/pulse_length.f90)
set_source_files_properties(src/generated/milca_magnet_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_magnets test/test_magnets.f90)
target_link_libraries(test_magnets PRIVATE milca_equilibrium)
foreach(check strands cable surface legs circle coils racetrack)
    add_test(NAME magnets_${check} COMMAND test_magnets ${check})
    set_tests_properties(magnets_${check} PROPERTIES TIMEOUT 60)
    milca_test_labels(magnets_${check} fast CLASSES equilibrium TARGETS test_magnets)
endforeach()
add_executable(device_engineering app/device_engineering.f90)
target_link_libraries(device_engineering PRIVATE milca_mhd)
# Current of the 16 coils for 2 T at 3 m by Ampere's law, 2 pi R B/(16 mu0) = 1.875 MA
add_test(NAME magnets_program COMMAND device_engineering test/data/coil_box/magnet.nml
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
set_tests_properties(magnets_program PROPERTIES TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4" PASS_REGULAR_EXPRESSION "current of one coil .MA. +1[.]8750E[+]00")
milca_test_labels(magnets_program fast CLASSES equilibrium apps TARGETS device_engineering)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/margin-error)
add_test(NAME magnets_margin_error COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_margin_error.sh
    $<TARGET_FILE:device_engineering> WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/margin-error)
set_tests_properties(magnets_margin_error PROPERTIES TIMEOUT 60)
milca_test_labels(magnets_margin_error fast CLASSES equilibrium apps TARGETS device_engineering)
# 164 MA between 2.38 and 2.99 m: 53.7 MN/m on each of the 18 legs by the integral of j B r, 53.0 MN/m
# from the forces between separate legs
add_test(NAME structure_program COMMAND device_engineering examples/engineering/structure.nml
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
set_tests_properties(structure_program PROPERTIES TIMEOUT 60
    PASS_REGULAR_EXPRESSION "centring force per length of a leg .MN/m. +5[.]37")
milca_test_labels(structure_program fast CLASSES equilibrium apps TARGETS device_engineering)
add_executable(test_coil_stress test/test_coil_stress.f90)
target_link_libraries(test_coil_stress PRIVATE milca_equilibrium)
foreach(check tube layers loads shape ring)
    add_test(NAME coil_stress_${check} COMMAND test_coil_stress ${check})
    set_tests_properties(coil_stress_${check} PROPERTIES TIMEOUT 60)
    milca_test_labels(coil_stress_${check} fast CLASSES equilibrium TARGETS test_coil_stress)
endforeach()
add_executable(test_plant test/test_plant.f90)
target_link_libraries(test_plant PRIVATE milca_mhd)
foreach(check balance ring pulse voltage cost)
    add_test(NAME plant_${check} COMMAND test_plant ${check})
    set_tests_properties(plant_${check} PROPERTIES TIMEOUT 60)
    milca_test_labels(plant_${check} fast CLASSES mhd TARGETS test_plant)
endforeach()
# Net power added up by hand from the input: 942.7 MW gross, 341.3 MW recirculated
add_test(NAME plant_program COMMAND device_engineering examples/engineering/plant.nml
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
set_tests_properties(plant_program PROPERTIES TIMEOUT 60
    PASS_REGULAR_EXPRESSION "net electric power .MW. +6[.]01[34][0-9]E[+]02")
milca_test_labels(plant_program fast CLASSES mhd apps TARGETS device_engineering)
add_executable(test_shield test/test_shield.f90)
target_link_libraries(test_shield PRIVATE milca_core)
foreach(check torus points slopes units)
    add_test(NAME shield_${check} COMMAND test_shield ${check})
    set_tests_properties(shield_${check} PROPERTIES TIMEOUT 60)
    milca_test_labels(shield_${check} fast CLASSES core TARGETS test_shield)
endforeach()
