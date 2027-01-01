# Plasma bundle: one documented set of files that defines a plasma (docs/plasma-bundle.md).
add_library(milca_bundle src/import/gfile.f90 src/import/bundle.f90 src/import/bundle_imas.f90)
target_link_libraries(milca_bundle PUBLIC milca_ideal_vmec fortio fortnum)
add_executable(milca_bundle_program app/milca_bundle.f90)
set_target_properties(milca_bundle_program PROPERTIES OUTPUT_NAME milca_bundle)
target_link_libraries(milca_bundle_program PRIVATE milca_bundle)

add_executable(test_plasma_bundle test/test_plasma_bundle.f90)
target_link_libraries(test_plasma_bundle PRIVATE milca_bundle)
set(directory ${CMAKE_CURRENT_BINARY_DIR}/plasma-bundle-test)
file(MAKE_DIRECTORY ${directory})
add_test(NAME plasma_bundle COMMAND test_plasma_bundle WORKING_DIRECTORY ${directory})
milca_test_labels(plasma_bundle fast CLASSES mhd TARGETS test_plasma_bundle)
