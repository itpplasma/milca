# Engineering limits of a device (docs/magnets.md).
target_sources(milca_core PRIVATE src/generated/milca_magnet_leaves.f90
    src/engineering/superconductor.f90)
target_sources(milca_equilibrium PRIVATE src/engineering/conductor_field.f90)
set_source_files_properties(src/generated/milca_magnet_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_magnets test/test_magnets.f90)
target_link_libraries(test_magnets PRIVATE milca_equilibrium)
foreach(check strands cable surface legs circle coils racetrack)
    add_test(NAME magnets_${check} COMMAND test_magnets ${check})
    set_tests_properties(magnets_${check} PROPERTIES TIMEOUT 60)
    milca_test_labels(magnets_${check} fast CLASSES equilibrium TARGETS test_magnets)
endforeach()
