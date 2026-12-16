# Gyrofluid layer response (docs/layer-gyrofluid.md).
target_sources(milca_continuum PRIVATE src/generated/milca_layer_gyrofluid_leaves.f90
    src/continuum/layer_gyrofluid_closure.f90 src/continuum/layer_gyrofluid_linear.f90
    src/continuum/layer_gyrofluid_shielding.f90 src/continuum/layer_gyrofluid_steady.f90)
set_source_files_properties(src/generated/milca_layer_gyrofluid_leaves.f90
    PROPERTIES COMPILE_OPTIONS "-Wno-unused-dummy-argument")
if(MILCA_FORTSYM_BUILD)
    add_executable(gen_layer_gyrofluid gen/gen_layer_gyrofluid.f90)
    target_link_libraries(gen_layer_gyrofluid PRIVATE milca_gen_support)
    add_test(NAME layer_gyrofluid_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_layer_gyrofluid>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_layer_gyrofluid_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/layer-gyrofluid-regeneration
        -DLEAF=milca_layer_gyrofluid_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(layer_gyrofluid_leaf_regeneration fast CLASSES continuum
        TARGETS gen_layer_gyrofluid)
endif()

add_executable(test_layer_gyrofluid_closure test/test_layer_gyrofluid_closure.f90)
target_link_libraries(test_layer_gyrofluid_closure PRIVATE milca_continuum)
add_test(NAME layer_gyrofluid_closure COMMAND test_layer_gyrofluid_closure)
set_tests_properties(layer_gyrofluid_closure PROPERTIES TIMEOUT 60)
milca_test_labels(layer_gyrofluid_closure fast CLASSES continuum
    TARGETS test_layer_gyrofluid_closure)

add_executable(test_layer_gyrofluid_linear test/test_layer_gyrofluid_linear.f90)
target_link_libraries(test_layer_gyrofluid_linear PRIVATE milca_continuum)
add_test(NAME layer_gyrofluid_linear COMMAND test_layer_gyrofluid_linear)
set_tests_properties(layer_gyrofluid_linear PROPERTIES TIMEOUT 120)
milca_test_labels(layer_gyrofluid_linear fast CLASSES continuum
    TARGETS test_layer_gyrofluid_linear)

add_executable(test_layer_gyrofluid_kinetic test/test_layer_gyrofluid_kinetic.f90)
target_link_libraries(test_layer_gyrofluid_kinetic PRIVATE milca_continuum)
add_test(NAME layer_gyrofluid_kinetic COMMAND test_layer_gyrofluid_kinetic)
set_tests_properties(layer_gyrofluid_kinetic PROPERTIES TIMEOUT 300)
milca_test_labels(layer_gyrofluid_kinetic fast CLASSES continuum
    TARGETS test_layer_gyrofluid_kinetic)

add_executable(test_layer_gyrofluid_shielding test/test_layer_gyrofluid_shielding.f90)
target_link_libraries(test_layer_gyrofluid_shielding PRIVATE milca_continuum)
add_test(NAME layer_gyrofluid_shielding COMMAND test_layer_gyrofluid_shielding)
set_tests_properties(layer_gyrofluid_shielding PROPERTIES TIMEOUT 300)
milca_test_labels(layer_gyrofluid_shielding fast CLASSES continuum
    TARGETS test_layer_gyrofluid_shielding)

add_executable(test_layer_gyrofluid_steady test/test_layer_gyrofluid_steady.f90)
target_link_libraries(test_layer_gyrofluid_steady PRIVATE milca_continuum)
add_test(NAME layer_gyrofluid_steady COMMAND test_layer_gyrofluid_steady)
set_tests_properties(layer_gyrofluid_steady PROPERTIES TIMEOUT 300)
milca_test_labels(layer_gyrofluid_steady fast CLASSES continuum
    TARGETS test_layer_gyrofluid_steady)

add_executable(test_layer_gyrofluid_ion_flow test/test_layer_gyrofluid_ion_flow.f90)
target_link_libraries(test_layer_gyrofluid_ion_flow PRIVATE milca_continuum)
add_test(NAME layer_gyrofluid_ion_flow COMMAND test_layer_gyrofluid_ion_flow)
set_tests_properties(layer_gyrofluid_ion_flow PROPERTIES TIMEOUT 300)
milca_test_labels(layer_gyrofluid_ion_flow fast CLASSES continuum
    TARGETS test_layer_gyrofluid_ion_flow)

add_executable(test_layer_gyrofluid_balance test/test_layer_gyrofluid_balance.f90)
target_link_libraries(test_layer_gyrofluid_balance PRIVATE milca_continuum)
add_test(NAME layer_gyrofluid_balance COMMAND test_layer_gyrofluid_balance)
set_tests_properties(layer_gyrofluid_balance PROPERTIES TIMEOUT 300)
milca_test_labels(layer_gyrofluid_balance fast CLASSES continuum
    TARGETS test_layer_gyrofluid_balance)
