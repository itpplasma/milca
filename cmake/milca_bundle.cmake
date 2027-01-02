# Plasma bundle: one documented set of files that defines a plasma (docs/plasma-bundle.md).
add_library(milca_bundle src/import/gfile.f90 src/import/bundle.f90 src/import/bundle_imas.f90
    src/import/bundle_results.f90 src/import/bundle_difference.f90 src/import/bundle_run.f90)
target_link_libraries(milca_bundle PUBLIC milca_ideal_vmec milca_quantum fortio fortnum)
add_executable(milca_bundle_program app/milca_bundle.f90)
set_target_properties(milca_bundle_program PROPERTIES OUTPUT_NAME milca_bundle)
target_link_libraries(milca_bundle_program PRIVATE milca_bundle)

add_executable(test_plasma_bundle test/test_plasma_bundle.f90)
target_link_libraries(test_plasma_bundle PRIVATE milca_bundle)
set(directory ${CMAKE_CURRENT_BINARY_DIR}/plasma-bundle-test)
file(MAKE_DIRECTORY ${directory})
add_test(NAME plasma_bundle COMMAND test_plasma_bundle WORKING_DIRECTORY ${directory})
milca_test_labels(plasma_bundle fast CLASSES mhd TARGETS test_plasma_bundle)
add_executable(test_bundle_run test/test_bundle_run.f90)
target_link_libraries(test_bundle_run PRIVATE milca_bundle)
add_test(NAME bundle_run COMMAND test_bundle_run WORKING_DIRECTORY ${directory})
set_tests_properties(bundle_run PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
# Both write their bundles and inputs into the same directory
set_tests_properties(plasma_bundle bundle_run PROPERTIES RESOURCE_LOCK plasma-bundle-test)
milca_test_labels(bundle_run fast CLASSES mhd TARGETS test_bundle_run)
add_executable(test_bundle_routes test/test_bundle_routes.f90)
target_link_libraries(test_bundle_routes PRIVATE milca_bundle)
# 2 minutes on 16 cores, all programs twice
foreach(program nested_equilibrium neutral_beam ec_heating neutron_load mhd_stability neoclassical_surfaces)
    if(TARGET ${program})
        add_dependencies(test_bundle_routes ${program})
    endif()
endforeach()
add_dependencies(test_bundle_routes milca_bundle_program)
add_test(NAME bundle_routes COMMAND test_bundle_routes ${CMAKE_BINARY_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/examples/bundle/tokamak WORKING_DIRECTORY ${directory})
set_tests_properties(bundle_routes PROPERTIES PROCESSORS 16 ENVIRONMENT "OMP_NUM_THREADS=16")
milca_test_labels(bundle_routes slow CLASSES mhd TARGETS test_bundle_routes)
