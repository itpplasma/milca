# Global ideal-MHD stability (docs/stability.md, P1e): pointwise delta-W leaves.
target_sources(milca_mhd PRIVATE src/generated/milca_ideal_dw_leaves.f90)
set_source_files_properties(src/generated/milca_ideal_dw_leaves.f90 PROPERTIES
    COMPILE_OPTIONS "-Wno-unused-dummy-argument")
if(TARGET milca_gen_support)
    add_executable(gen_ideal_dw gen/gen_ideal_dw.f90)
    target_link_libraries(gen_ideal_dw PRIVATE milca_gen_support)
    add_test(NAME ideal_dw_exact_identities_and_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ideal_dw>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ideal_dw_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ideal-dw-regeneration
        -DLEAF=milca_ideal_dw_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(ideal_dw_exact_identities_and_regeneration PROPERTIES
        TIMEOUT 600 LABELS "mhd;stability")
endif()
target_sources(milca_mhd PRIVATE src/mhd/ideal_dw.f90)
add_executable(test_ideal_dw test/test_ideal_dw.f90)
target_link_libraries(test_ideal_dw PRIVATE milca_mhd)
add_test(NAME ideal_dw_pinch_equivalence_and_derivatives COMMAND test_ideal_dw)
set_tests_properties(ideal_dw_pinch_equivalence_and_derivatives PROPERTIES
    TIMEOUT 30 LABELS "mhd;stability;fast")
target_sources(milca_mhd PRIVATE src/mhd/ideal_cylinder.f90)
target_sources(milca_mhd PRIVATE src/mhd/nested_ring_mesh.f90)
add_executable(test_ideal_cylinder test/test_ideal_cylinder.f90)
target_link_libraries(test_ideal_cylinder PRIVATE milca_mhd)
foreach(case uniform kink limit free)
    add_test(NAME ideal_cylinder_${case} COMMAND test_ideal_cylinder ${case})
endforeach()
set_tests_properties(ideal_cylinder_uniform ideal_cylinder_kink ideal_cylinder_limit
    ideal_cylinder_free
    PROPERTIES TIMEOUT 120 LABELS "mhd;stability;fast"
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
target_sources(milca_mhd PRIVATE src/generated/milca_ideal_flux_leaves.f90)
set_source_files_properties(src/generated/milca_ideal_flux_leaves.f90 PROPERTIES
    COMPILE_OPTIONS "-Wno-unused-dummy-argument")
if(TARGET milca_gen_support)
    add_executable(gen_ideal_flux gen/gen_ideal_flux.f90)
    target_link_libraries(gen_ideal_flux PRIVATE milca_gen_support)
    add_test(NAME ideal_flux_exact_identities_and_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ideal_flux>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ideal_flux_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ideal-flux-regeneration
        -DLEAF=milca_ideal_flux_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(ideal_flux_exact_identities_and_regeneration PROPERTIES
        TIMEOUT 600 LABELS "mhd;stability")
endif()
target_sources(milca_mhd PRIVATE src/mhd/ideal_flux.f90 src/mhd/ideal_flux_tokamak.f90
    src/mhd/ideal_mercier.f90 src/mhd/nested_flux.f90)
add_executable(test_ideal_flux test/test_ideal_flux.f90
    test/support/ideal_flux_charts.f90)
target_link_libraries(test_ideal_flux PRIVATE milca_mhd)
foreach(case leaves kink uniform family energy spectrum mercier)
    add_test(NAME ideal_flux_${case} COMMAND test_ideal_flux ${case})
endforeach()
set_tests_properties(ideal_flux_leaves ideal_flux_kink ideal_flux_uniform
    ideal_flux_family ideal_flux_energy ideal_flux_spectrum ideal_flux_mercier
    PROPERTIES TIMEOUT 120 LABELS "mhd;stability;fast"
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_nested_flux test/test_nested_flux.f90)
target_link_libraries(test_nested_flux PRIVATE milca_mhd)
foreach(case field well)
    add_test(NAME nested_flux_${case} COMMAND test_nested_flux ${case})
endforeach()
set_tests_properties(nested_flux_field nested_flux_well
    PROPERTIES TIMEOUT 120 LABELS "mhd;stability;fast"
    ENVIRONMENT "OMP_NUM_THREADS=1")
# Stability study of the sheared Landreman case (docs/stability.md), about
# 6 minutes on 16 cores; run on a cluster node.
add_test(NAME nested_flux_study COMMAND test_nested_flux study)
set_tests_properties(nested_flux_study PROPERTIES TIMEOUT 3600 PROCESSORS 16
    LABELS "mhd;stability;slow" ENVIRONMENT "OMP_NUM_THREADS=16;OPENBLAS_NUM_THREADS=1")
add_executable(test_ideal_flux_tokamak test/test_ideal_flux_tokamak.f90)
target_link_libraries(test_ideal_flux_tokamak PRIVATE milca_mhd)
foreach(case field invariance mercier)
    add_test(NAME ideal_flux_tokamak_${case} COMMAND test_ideal_flux_tokamak ${case})
endforeach()
set_tests_properties(ideal_flux_tokamak_field ideal_flux_tokamak_invariance
    ideal_flux_tokamak_mercier
    PROPERTIES TIMEOUT 120 PROCESSORS 4 LABELS "mhd;stability"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Published toroidal stability benchmarks (docs/stability.md).
add_executable(test_toroidal_benchmarks test/test_toroidal_benchmarks.f90
    test/support/circular_gs_chart.f90)
target_link_libraries(test_toroidal_benchmarks PRIVATE milca_mhd milca_rm_oracles)
foreach(case solovev_1 solovev_2 solovev_3 energy_balance internal_kink_q0_limit
        internal_kink_q1_radius)
    add_test(NAME toroidal_benchmark_${case} COMMAND test_toroidal_benchmarks ${case})
    set_tests_properties(toroidal_benchmark_${case} PROPERTIES TIMEOUT 600
        PROCESSORS 8 LABELS stability
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
# Internal-kink scans: independent spectra in parallel (each sparse
# factorization runs on one thread).
set_tests_properties(toroidal_benchmark_internal_kink_q0_limit
    toroidal_benchmark_internal_kink_q1_radius PROPERTIES TIMEOUT 3000
    PROCESSORS 16 ENVIRONMENT "OMP_NUM_THREADS=16;OPENBLAS_NUM_THREADS=1")


# Fast, reduced local ideal-MHD ballooning limit (not a global beta_N model).
target_sources(milca_mhd PRIVATE src/mhd/ballooning_s_alpha.f90)
add_executable(test_ballooning_s_alpha test/test_ballooning_s_alpha.f90)
target_link_libraries(test_ballooning_s_alpha PRIVATE milca_mhd)
add_test(NAME ballooning_s_alpha_first_boundary COMMAND test_ballooning_s_alpha)
set_tests_properties(ballooning_s_alpha_first_boundary PROPERTIES
    LABELS "mhd;stability;fast" TIMEOUT 30)

# Cylindrical kink/tearing stability and the 1D teaching discharge with its
# disruption sequence; both build for WebAssembly (web/tokamak-limits).
target_sources(milca_mhd PRIVATE src/mhd/cylinder_stability.f90
    src/continuum/tokamak_discharge.f90)
add_executable(test_cylinder_stability test/test_cylinder_stability.f90)
target_link_libraries(test_cylinder_stability PRIVATE milca_mhd)
add_test(NAME cylinder_kink_tearing COMMAND test_cylinder_stability)
add_executable(test_tokamak_discharge test/test_tokamak_discharge.f90)
target_link_libraries(test_tokamak_discharge PRIVATE milca_mhd)
add_test(NAME tokamak_discharge_disruption COMMAND test_tokamak_discharge)
set_tests_properties(cylinder_kink_tearing tokamak_discharge_disruption
    PROPERTIES LABELS "mhd;stability;fast" TIMEOUT 60)
# Interchange stability of the averaged stellarator cylinder (reduced MHD
# with Greene-Johnson curvature; Carreras et al. 2001).
target_sources(milca_mhd PRIVATE src/mhd/averaged_interchange.f90)
add_executable(test_averaged_interchange test/test_averaged_interchange.f90)
target_link_libraries(test_averaged_interchange PRIVATE milca_mhd)
foreach(case dispersion_relation suydam_limit flat_spot_beta flat_spot_width)
    add_test(NAME averaged_interchange_${case}
        COMMAND test_averaged_interchange ${case})
    set_tests_properties(averaged_interchange_${case} PROPERTIES TIMEOUT 120
        LABELS stability ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()
# Published cylinder stability benchmarks (test cases of Gruber &
# Rappaz 1985, Chap. 3, and analytic results of Freidberg 2014, Chap. 11).
add_executable(test_cylinder_benchmarks test/test_cylinder_benchmarks.f90
    test/support/cylinder_dense_spectrum.f90)
target_link_libraries(test_cylinder_benchmarks PRIVATE milca_mhd)
foreach(case homogeneous density_continuum free_kink_wall internal_kink kruskal_shafranov flat_current flat_current_wall
        step_current zpinch_sausage hard_core_pinch kinetic_norm incompressible_marginal
        scaling_rayleigh kink_scans)
    add_test(NAME cylinder_benchmark_${case} COMMAND test_cylinder_benchmarks ${case})
    set_tests_properties(cylinder_benchmark_${case} PROPERTIES TIMEOUT 120 LABELS stability
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endforeach()
