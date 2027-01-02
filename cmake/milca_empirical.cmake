# Models with coefficients from measurements on many devices, and the error budget of model chains.
# FortInfer owns the statistics: posterior distributions, evidence, comparison of models.
set(MILCA_FORTINFER_REVISION "9c23c5ca02f94ed8d41c3751caa3bead59fed49e")
FetchContent_Declare(fortinfer
    GIT_REPOSITORY https://github.com/lazy-fortran/fortinfer.git
    GIT_TAG ${MILCA_FORTINFER_REVISION})
FetchContent_MakeAvailable(fortinfer)
target_link_libraries(milca_empirical PUBLIC fortinfer)
target_sources(milca_empirical PRIVATE src/empirical/model_budget.f90 src/empirical/scaling_law.f90
 
  src/empirical/scaling_diagnosis.f90 src/empirical/scaling_variables.f90
  src/empirical/two_term_law.f90
    src/empirical/knowledge.f90 src/empirical/model_chain.f90 src/empirical/chain_case.f90
    src/generated/milca_operating_map_leaves.f90 src/empirical/operating_beams.f90
    src/empirical/operating_map.f90
    src/empirical/next_measurement.f90 src/empirical/confinement_factor.f90 src/empirical/operating_ledger.f90)
# One account of energy, power, particles and reactions (docs/power-ledger.md)
add_executable(test_power_ledger test/test_power_ledger.f90)
target_link_libraries(test_power_ledger PRIVATE milca_core)
add_test(NAME power_ledger COMMAND test_power_ledger)
add_test(NAME power_ledger_unlike COMMAND test_power_ledger unlike)
set_tests_properties(power_ledger_unlike PROPERTIES
    PASS_REGULAR_EXPRESSION "power ledger: unlike definitions")
add_test(NAME power_ledger_share COMMAND test_power_ledger share)
set_tests_properties(power_ledger_share PROPERTIES
    PASS_REGULAR_EXPRESSION "power ledger: unlike shares of the line radiation")
add_test(NAME power_ledger_boundary COMMAND test_power_ledger boundary)
set_tests_properties(power_ledger_boundary PROPERTIES
    PASS_REGULAR_EXPRESSION "power ledger: unlike boundaries")
set_tests_properties(power_ledger power_ledger_unlike power_ledger_share power_ledger_boundary
    PROPERTIES TIMEOUT 30)
milca_test_labels(power_ledger_share fast CLASSES core TARGETS test_power_ledger)
milca_test_labels(power_ledger_boundary fast CLASSES core TARGETS test_power_ledger)
milca_test_labels(power_ledger fast CLASSES core TARGETS test_power_ledger)
milca_test_labels(power_ledger_unlike fast CLASSES core TARGETS test_power_ledger)
foreach(name model_budget scaling_law scaling_diagnosis scaling_variables model_chain two_term_law confinement_laws)
    add_executable(test_${name} test/test_${name}.f90)
    target_link_libraries(test_${name} PRIVATE milca_empirical)
    add_test(NAME ${name} COMMAND test_${name} ${CMAKE_SOURCE_DIR}/knowledge)
    set_tests_properties(${name} PROPERTIES TIMEOUT 30)
    milca_test_labels(${name} fast CLASSES empirical TARGETS test_${name})
    if(EXISTS ${CMAKE_SOURCE_DIR}/app/${name}.f90)
        add_executable(${name} app/${name}.f90)
        target_link_libraries(${name} PRIVATE milca_empirical)
        set_target_properties(${name} PROPERTIES EXCLUDE_FROM_ALL $<NOT:$<BOOL:${MILCA_BUILD_EXTRAS}>>)
    endif()
endforeach()
# The same map with calculated profiles, which need the geometry of an equilibrium
add_library(milca_operating_profiles STATIC src/import/operating_profiles.f90
    src/import/plasma_response.f90 src/import/joint_model.f90)
target_link_libraries(milca_operating_profiles PUBLIC milca_empirical milca_ideal_vmec)
add_executable(joint_posterior EXCLUDE_FROM_ALL app/joint_posterior.f90)
target_link_libraries(joint_posterior PRIVATE milca_operating_profiles)
foreach(name plasma_response joint_model)
    add_executable(test_${name} test/test_${name}.f90)
    target_link_libraries(test_${name} PRIVATE milca_operating_profiles)
    add_test(NAME ${name} COMMAND test_${name})
    set_tests_properties(${name} PROPERTIES TIMEOUT 60)
    milca_test_labels(${name} fast CLASSES empirical TARGETS test_${name})
endforeach()
add_executable(test_operating_map test/test_operating_map.f90)
target_link_libraries(test_operating_map PRIVATE milca_operating_profiles)
add_test(NAME operating_map COMMAND test_operating_map ${CMAKE_SOURCE_DIR})
set_tests_properties(operating_map PROPERTIES TIMEOUT 60)
milca_test_labels(operating_map fast CLASSES empirical TARGETS test_operating_map)
add_executable(test_confinement_factor test/test_confinement_factor.f90)
target_link_libraries(test_confinement_factor PRIVATE milca_empirical)
add_test(NAME confinement_factor COMMAND test_confinement_factor ${CMAKE_SOURCE_DIR})
set_tests_properties(confinement_factor PROPERTIES TIMEOUT 30)
milca_test_labels(confinement_factor fast CLASSES empirical TARGETS test_confinement_factor)
add_executable(test_fuel_mixture test/test_fuel_mixture.f90)
target_link_libraries(test_fuel_mixture PRIVATE milca_operating_profiles)
add_test(NAME fuel_mixture COMMAND test_fuel_mixture ${CMAKE_SOURCE_DIR})
set_tests_properties(fuel_mixture PROPERTIES TIMEOUT 30)
milca_test_labels(fuel_mixture fast CLASSES empirical TARGETS test_fuel_mixture)
add_executable(test_fusion_rates test/test_fusion_rates.f90)
target_link_libraries(test_fusion_rates PRIVATE milca_core)
add_test(NAME fusion_rates COMMAND test_fusion_rates ${CMAKE_SOURCE_DIR})
set_tests_properties(fusion_rates PROPERTIES TIMEOUT 30)
milca_test_labels(fusion_rates fast CLASSES empirical TARGETS test_fusion_rates)
add_executable(test_beam_fusion test/test_beam_fusion.f90)
target_link_libraries(test_beam_fusion PRIVATE milca_core)
add_test(NAME beam_fusion COMMAND test_beam_fusion)
set_tests_properties(beam_fusion PROPERTIES TIMEOUT 60)
milca_test_labels(beam_fusion fast CLASSES empirical TARGETS test_beam_fusion)
add_executable(test_next_measurement test/test_next_measurement.f90)
target_link_libraries(test_next_measurement PRIVATE milca_empirical)
add_test(NAME next_measurement COMMAND test_next_measurement ${CMAKE_SOURCE_DIR})
set_tests_properties(next_measurement PROPERTIES TIMEOUT 30)
milca_test_labels(next_measurement fast CLASSES empirical TARGETS test_next_measurement)
add_executable(benchmark_beam_fusion EXCLUDE_FROM_ALL benchmarks/beam-fusion/yields.f90)
target_link_libraries(benchmark_beam_fusion PRIVATE milca_mhd)
add_executable(benchmark_beam_discharge EXCLUDE_FROM_ALL benchmarks/beam-fusion/discharge.f90)
target_link_libraries(benchmark_beam_discharge PRIVATE milca_mhd)
add_executable(benchmark_fuel_mixture EXCLUDE_FROM_ALL benchmarks/fuel-mixture/thermal.f90)
target_link_libraries(benchmark_fuel_mixture PRIVATE milca_empirical)
# Needs the ITPA confinement database, which is not part of this repository
add_executable(benchmark_next_device EXCLUDE_FROM_ALL benchmarks/next-measurement/next_device.f90)
target_link_libraries(benchmark_next_device PRIVATE milca_empirical)
# One target for the module, ninja refuses two rules for the same file
add_library(benchmark_scaling_table STATIC EXCLUDE_FROM_ALL benchmarks/scaling-physics/scaling_table.f90)
add_executable(benchmark_two_terms EXCLUDE_FROM_ALL benchmarks/scaling-physics/two_terms.f90)
target_link_libraries(benchmark_two_terms PRIVATE milca_empirical benchmark_scaling_table)
if(MILCA_BUILD_EXTRAS)
    add_executable(operating_map app/operating_map.f90)
    target_link_libraries(operating_map PRIVATE milca_operating_profiles)
    foreach(name plasma_chain plasma_tables ledger_compare)
        add_executable(${name} app/${name}.f90)
        target_link_libraries(${name} PRIVATE milca_empirical)
    endforeach()
    # ITER at 15 MA with a law tested from 0.16 to 5.1 MA: ln(15/5.1) is 0.623 half widths, the largest
    # distance of its best point. JET lies inside of the data of the same law and gets no line for it
    add_test(NAME operating_map_outside COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR} sh -c
        "$<TARGET_FILE:operating_map> ${CMAKE_SOURCE_DIR}/examples/operating-map/iter-published.nml \
            ${CMAKE_SOURCE_DIR}/knowledge > outside_iter.txt \
        && grep '^## Best' -A 80 outside_iter.txt | grep 'confinement time, IPB98.* |  0.62 |' \
        && $<TARGET_FILE:operating_map> ${CMAKE_SOURCE_DIR}/examples/operating-map/jet-42982.nml \
            ${CMAKE_SOURCE_DIR}/knowledge > outside_jet.txt \
        && sed -n '/^| Used outside/,/^Errors/p' outside_jet.txt > outside_list.txt \
        && grep synchrotron outside_list.txt && ! grep 'confinement time' outside_list.txt")
    set_tests_properties(operating_map_outside PROPERTIES TIMEOUT 60)
    milca_test_labels(operating_map_outside fast CLASSES empirical apps TARGETS operating_map)
    # The account that operating_map prints closes, equals itself, and is told from one with 0.1 %
    # more fusion power, whose balances are then violated, and from one of a smaller volume
    add_test(NAME ledger_programs COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR} sh -c
        "$<TARGET_FILE:operating_map> ${CMAKE_SOURCE_DIR}/examples/operating-map/iter-published.nml \
            ${CMAKE_SOURCE_DIR}/knowledge > ledger_a.txt \
        && test $(grep -c '^# thermal .* closed' ledger_a.txt) = 2 && ! grep VIOLATED ledger_a.txt \
        && awk '/^factor_ipb98_reduced/ {n += ($2 - 1)^2 < 1e-20} END {exit n != 2}' ledger_a.txt \
        && awk '/^p_fusion /{$2 *= 1.001} {print}' OFMT=%.17g ledger_a.txt > ledger_b.txt \
        && sed 's/^boundary .*/boundary 0.9/' ledger_a.txt > ledger_c.txt \
        && $<TARGET_FILE:ledger_compare> ledger_a.txt ledger_a.txt 0 \
        && $<TARGET_FILE:ledger_compare> ledger_a.txt ledger_b.txt 2e-3 2>&1 | grep 'balance violated by' \
        && ! $<TARGET_FILE:ledger_compare> ledger_a.txt ledger_b.txt 5e-4 \
        && $<TARGET_FILE:ledger_compare> ledger_a.txt ledger_c.txt 2>&1 | grep 'unlike boundaries'")
    set_tests_properties(ledger_programs PROPERTIES TIMEOUT 60)
    milca_test_labels(ledger_programs fast CLASSES empirical apps TARGETS operating_map ledger_compare)
    foreach(page core sources mhd neoclassical transport edge codes models literature verification confidence plasmas
            confinement)
        add_test(NAME quantity_page_${page} COMMAND ${CMAKE_COMMAND}
            -DPROGRAM=$<TARGET_FILE:plasma_tables> -DPAGE=${page} -DSOURCE=${CMAKE_SOURCE_DIR}
            -DWORK=${CMAKE_BINARY_DIR} -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_quantity_page.cmake)
        milca_test_labels(quantity_page_${page} fast CLASSES empirical TARGETS plasma_tables)
    endforeach()
    # The names of all tests, known at the end of the configuration, for the table of model pairs
    function(milca_write_test_names)
        get_property(names DIRECTORY ${CMAKE_SOURCE_DIR} PROPERTY TESTS)
        # Tables cite the tests of the pinned FortInfer as fortinfer/NAME
        file(GLOB upstream RELATIVE ${fortinfer_SOURCE_DIR}/test ${fortinfer_SOURCE_DIR}/test/test_*.f90)
        list(TRANSFORM upstream REPLACE "test_(.*)\\.f90" "fortinfer/\\1")
        list(APPEND names ${upstream})
        list(JOIN names "\n" text)
        file(GENERATE OUTPUT ${CMAKE_BINARY_DIR}/registered_tests.txt CONTENT "${text}\n")
    endfunction()
    cmake_language(DEFER DIRECTORY ${CMAKE_SOURCE_DIR} CALL milca_write_test_names)
    add_executable(test_verification_table test/test_verification_table.f90)
    target_link_libraries(test_verification_table PRIVATE milca_empirical)
    add_test(NAME verification_table COMMAND test_verification_table ${CMAKE_SOURCE_DIR}/knowledge
        ${CMAKE_BINARY_DIR}/registered_tests.txt ${CMAKE_SOURCE_DIR}/docs/model-confidence.md)
    milca_test_labels(verification_table fast CLASSES empirical TARGETS test_verification_table)
    file(GLOB chains ${CMAKE_SOURCE_DIR}/examples/plasma-chain/*.nml)
    foreach(chain IN LISTS chains)
        cmake_path(GET chain STEM name)
        add_test(NAME plasma_chain_${name} COMMAND plasma_chain ${chain}
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
        milca_test_labels(plasma_chain_${name} fast CLASSES empirical TARGETS plasma_chain)
    endforeach()
    # A given error of the law must not silence the warnings
    add_test(NAME plasma_chain_outside COMMAND plasma_chain
        ${CMAKE_SOURCE_DIR}/test/data/confinement_outside.nml WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    set_tests_properties(plasma_chain_outside PROPERTIES PASS_REGULAR_EXPRESSION
        "outside of its tested range, error as stated.*fitted in the regime H-mode and used in L-mode")
    milca_test_labels(plasma_chain_outside fast CLASSES empirical TARGETS plasma_chain)
    # A quantity without input takes the range of its kind of plasma, 0.0438 to 1.2 T, and says so
    add_test(NAME plasma_chain_small COMMAND plasma_chain
        ${CMAKE_SOURCE_DIR}/test/data/small_without_field.nml WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    set_tests_properties(plasma_chain_small PROPERTIES PASS_REGULAR_EXPRESSION
        "magnetic field on axis.*\\| 0\\.2[0-9]* \\|.*usual range of published small plasmas")
    milca_test_labels(plasma_chain_small fast CLASSES empirical TARGETS plasma_chain)
    # ISS04 at three cases of W7-X, printed as 179, 136 and 157 ms (Murari 2021, table 4)
    add_test(NAME confinement_laws_table COMMAND confinement_laws
        ${CMAKE_SOURCE_DIR}/benchmarks/confinement-laws/stellarator.csv ${CMAKE_SOURCE_DIR}/knowledge tau_iss04)
    set_tests_properties(confinement_laws_table PROPERTIES PASS_REGULAR_EXPRESSION
        "1,tau_iss04, +1\\.79[0-9]*E-01.*2,tau_iss04, +1\\.36[0-9]*E-01.*3,tau_iss04, +1\\.569[0-9]*E-01")
    milca_test_labels(confinement_laws_table fast CLASSES empirical TARGETS confinement_laws)
endif()
if(MILCA_FORTSYM_BUILD)
    # Exponents and coefficients of the tables, proved with FortSym
    foreach(topic mhd neoclassical transport edge sources)
        add_executable(derive_${topic} knowledge/derivations/${topic}.f90)
        target_link_libraries(derive_${topic} PRIVATE milca_gen_support)
        add_test(NAME quantity_derivations_${topic} COMMAND derive_${topic})
    endforeach()
endif()
