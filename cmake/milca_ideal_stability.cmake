# Global ideal-MHD stability (docs/stability.md, P1e): pointwise delta-W leaves.
target_sources(milca_mhd PRIVATE src/generated/milca_ideal_dw_leaves.f90)
set_source_files_properties(src/generated/milca_ideal_dw_leaves.f90 PROPERTIES
    COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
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
add_executable(test_ideal_cylinder test/test_ideal_cylinder.f90)
target_link_libraries(test_ideal_cylinder PRIVATE milca_mhd)
foreach(case uniform kink limit free)
    add_test(NAME ideal_cylinder_${case} COMMAND test_ideal_cylinder ${case})
endforeach()
set_tests_properties(ideal_cylinder_uniform ideal_cylinder_kink ideal_cylinder_limit
    ideal_cylinder_free
    PROPERTIES TIMEOUT 120 LABELS "mhd;stability;fast"
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
target_sources(milca_mhd PRIVATE src/mhd/cylinder_bounds.f90)
add_executable(test_cylinder_bounds test/test_cylinder_bounds.f90)
target_link_libraries(test_cylinder_bounds PRIVATE milca_mhd)
add_test(NAME ideal_cylinder_bounds COMMAND test_cylinder_bounds)
set_tests_properties(ideal_cylinder_bounds PROPERTIES TIMEOUT 120 LABELS "mhd;stability;fast")
target_sources(milca_mhd PRIVATE src/generated/milca_ideal_flux_leaves.f90)
set_source_files_properties(src/generated/milca_ideal_flux_leaves.f90 PROPERTIES
    COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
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
target_sources(milca_mhd PRIVATE src/mhd/nested_disc.f90 src/mhd/reduced_state.f90 src/mhd/vrmhd_nested.f90 src/mhd/flux_chart.f90 src/mhd/flux_label.f90 src/mhd/relaxed_layer.f90 src/mhd/ideal_flux.f90
    src/mhd/family_bounds.f90 src/mhd/ideal_flux_gradient.f90 src/mhd/flux_symmetry.f90 src/mhd/ideal_flux_tokamak.f90
    src/mhd/ideal_mercier.f90 src/mhd/local_ballooning.f90 src/mhd/vacuum_family.f90 src/mhd/vacuum_gradient.f90 src/mhd/wall_surface.f90 src/mhd/nested_flux.f90 src/mhd/ideal_families.f90
    src/mhd/resistive_families.f90 src/mhd/resistive_gradient.f90 src/mhd/resistive_wall.f90)
add_library(milca_ideal_flux_charts STATIC test/support/ideal_flux_charts.f90)
target_link_libraries(milca_ideal_flux_charts PUBLIC milca_mhd)
add_executable(test_ideal_flux_gradient test/test_ideal_flux_gradient.f90)
target_link_libraries(test_ideal_flux_gradient PRIVATE milca_ideal_flux_charts milca_ideal_vmec)
add_test(NAME ideal_flux_gradient COMMAND test_ideal_flux_gradient)
set_tests_properties(ideal_flux_gradient PROPERTIES TIMEOUT 300)
add_executable(test_family_bounds test/test_family_bounds.f90)
target_link_libraries(test_family_bounds PRIVATE milca_ideal_flux_charts)
add_test(NAME ideal_family_bounds COMMAND test_family_bounds)
set_tests_properties(ideal_family_bounds PROPERTIES TIMEOUT 120 LABELS "mhd;stability;fast"
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_ideal_flux test/test_ideal_flux.f90)
target_link_libraries(test_ideal_flux PRIVATE milca_ideal_flux_charts)
foreach(case leaves kink uniform family energy spectrum mercier ballooning continuum
        aligned free vacuum linked wall_file symmetry)
    add_test(NAME ideal_flux_${case} COMMAND test_ideal_flux ${case})
endforeach()
set_tests_properties(ideal_flux_leaves ideal_flux_kink ideal_flux_uniform
    ideal_flux_family ideal_flux_energy ideal_flux_spectrum ideal_flux_mercier
    ideal_flux_ballooning ideal_flux_continuum ideal_flux_aligned ideal_flux_free
    ideal_flux_vacuum ideal_flux_linked ideal_flux_wall_file ideal_flux_symmetry
    PROPERTIES TIMEOUT 120 LABELS "mhd;stability;fast"
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_relaxed_layer test/test_relaxed_layer.f90)
target_link_libraries(test_relaxed_layer PRIVATE milca_ideal_flux_charts)
foreach(case bessel chart current pressure)
    add_test(NAME relaxed_layer_${case} COMMAND test_relaxed_layer ${case})
    milca_test_labels(relaxed_layer_${case} fast CLASSES mhd TARGETS test_relaxed_layer)
endforeach()
add_executable(test_island_ballooning test/test_island_ballooning.f90)
target_link_libraries(test_island_ballooning PRIVATE milca_ideal_flux_charts)
add_test(NAME island_ballooning COMMAND test_island_ballooning)
milca_test_labels(island_ballooning fast CLASSES mhd TARGETS test_island_ballooning)

add_executable(test_resistive_modes test/test_resistive_modes.f90)
target_link_libraries(test_resistive_modes PRIVATE milca_ideal_flux_charts)
foreach(case waves diffusion viscous motion rotation drift ideal tearing chart free)
    add_test(NAME resistive_modes_${case} COMMAND test_resistive_modes ${case})
    set_tests_properties(resistive_modes_${case} PROPERTIES TIMEOUT 120
        LABELS "mhd;stability;fast"
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_resistive_wall test/test_resistive_wall.f90)
target_link_libraries(test_resistive_wall PRIVATE milca_ideal_flux_charts)
foreach(case shell kink distant plasma panels coils linked feedback)
    add_test(NAME resistive_wall_${case} COMMAND test_resistive_wall ${case})
    set_tests_properties(resistive_wall_${case} PROPERTIES TIMEOUT 120
        LABELS "mhd;stability;fast"
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_nested_flux test/test_nested_flux.f90)
target_link_libraries(test_nested_flux PRIVATE milca_mhd)
foreach(case field well)
    add_test(NAME nested_flux_${case} COMMAND test_nested_flux ${case})
endforeach()
set_tests_properties(nested_flux_field nested_flux_well
    PROPERTIES TIMEOUT 120 LABELS "mhd;stability;fast"
    ENVIRONMENT "OMP_NUM_THREADS=1")
# Stability study of the sheared Landreman case (docs/stability-benchmarks.md), about
# 6 minutes on 16 cores; run on a cluster node.
add_test(NAME nested_flux_study COMMAND test_nested_flux study)
set_tests_properties(nested_flux_study PROPERTIES TIMEOUT 3600 PROCESSORS 16
    LABELS "mhd;stability;slow" ENVIRONMENT "OMP_NUM_THREADS=16;OPENBLAS_NUM_THREADS=1")
# Mode families of 3D equilibria and VMEC wout input (docs/stability-flux-coordinates.md,
# stage S3).
add_library(milca_ideal_vmec src/import/ideal_flux_vmec.f90
    src/import/vmec_flux_gradient.f90 src/import/spline_fourier_flux.f90
    src/apps/spline_fourier_wout.f90 src/mhd/error_field.f90
    src/import/nested_islands.f90 src/mhd/island_drive.f90
    src/import/gvec_state.f90
    src/import/booz_xform_file.f90 src/mhd/boozer_mc_collide.f90 src/mhd/boozer_mc.f90 src/mhd/boozer_mc_path.f90 src/mhd/boozer_mc_midpoint.f90 src/generated/milca_boozer_midpoint_leaves.f90 src/mhd/boozer_mc_gpu.f90 src/mhd/boozer_mc_score.f90
    src/mhd/fast_orbits.f90 src/mhd/fast_outside.f90 src/mhd/flux_sfl.f90 src/mhd/flux_residual.f90 src/import/stream_function.f90
    src/import/terpsichore_files.f90 src/import/cobravmec_files.f90
    src/import/chart_file.f90
    src/import/assignments.f90 src/import/stability_driver.f90
    src/import/stability_convergence.f90
    src/import/state_stability.f90 src/import/rational_surfaces.f90
    src/import/coil_growth.f90)
target_link_libraries(milca_ideal_vmec PUBLIC milca milca_mhd milca_importers)
add_executable(test_vmec_flux_gradient test/test_vmec_flux_gradient.f90)
target_link_libraries(test_vmec_flux_gradient PRIVATE milca_ideal_vmec)
add_test(NAME ideal_flux_vmec_gradient COMMAND test_vmec_flux_gradient)
set_tests_properties(ideal_flux_vmec_gradient PROPERTIES TIMEOUT 900)
add_test(NAME resistive_modes_gradient COMMAND test_vmec_flux_gradient resistive)
add_test(NAME resistive_modes_gradient_edge COMMAND test_vmec_flux_gradient resistive-edge)
set_tests_properties(resistive_modes_gradient resistive_modes_gradient_edge PROPERTIES
    TIMEOUT 300 LABELS "mhd;stability")
# Force error of a plasma that is unstable within its field period.
add_executable(test_spline_fourier_smooth test/test_spline_fourier_smooth.f90)
target_link_libraries(test_spline_fourier_smooth PRIVATE milca_ideal_vmec)
add_test(NAME spline_fourier_smooth COMMAND test_spline_fourier_smooth
    ${CMAKE_SOURCE_DIR}/examples/stability/precise_qa.nml)
set_tests_properties(spline_fourier_smooth PROPERTIES TIMEOUT 300 PROCESSORS 4
    LABELS "mhd;equilibrium" ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Coils displaced as a whole, exact, and one coil against an equilibrium without symmetry,
# which takes minutes.
add_executable(test_error_field test/test_error_field.f90)
target_link_libraries(test_error_field PRIVATE milca_ideal_vmec)
add_test(NAME error_field COMMAND test_error_field rigid)
add_test(NAME mode_edge_field COMMAND test_error_field mode)
set_tests_properties(error_field mode_edge_field PROPERTIES TIMEOUT 300 PROCESSORS 4
    LABELS "mhd;stability" ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME error_field_coil COMMAND test_error_field coil)
set_tests_properties(error_field_coil PROPERTIES TIMEOUT 1800 PROCESSORS 8
    LABELS "mhd;stability;slow" ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_test(NAME error_field_gradient COMMAND test_error_field gradient)
add_test(NAME error_field_range COMMAND test_error_field range)
set_tests_properties(error_field_gradient error_field_range PROPERTIES TIMEOUT 900 PROCESSORS 8
    LABELS "mhd;stability;slow" ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_executable(test_vertical_stability test/test_vertical_stability.f90)
target_link_libraries(test_vertical_stability PRIVATE milca_ideal_vmec)
add_test(NAME vertical_stability COMMAND test_vertical_stability)
add_test(NAME vertical_stability_feedback COMMAND test_vertical_stability feedback)
add_test(NAME vertical_stability_circuits COMMAND test_vertical_stability circuits)
set_tests_properties(vertical_stability vertical_stability_feedback vertical_stability_circuits PROPERTIES TIMEOUT 300 PROCESSORS 4
    LABELS "mhd;stability;fast" ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_spline_fourier_sensitivity test/test_spline_fourier_sensitivity.f90)
target_link_libraries(test_spline_fourier_sensitivity PRIVATE milca_ideal_vmec milca_io)
add_test(NAME spline_fourier_sensitivity COMMAND test_spline_fourier_sensitivity)
add_test(NAME spline_fourier_sensitivity_asymmetric
    COMMAND test_spline_fourier_sensitivity asymmetric)
add_test(NAME spline_fourier_sensitivity_anisotropic
    COMMAND test_spline_fourier_sensitivity anisotropic)
set_tests_properties(spline_fourier_sensitivity
    spline_fourier_sensitivity_asymmetric
    spline_fourier_sensitivity_anisotropic PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_hot_pressure test/test_hot_pressure.f90)
target_link_libraries(test_hot_pressure PRIVATE milca_ideal_vmec)
add_test(NAME hot_pressure COMMAND test_hot_pressure)
set_tests_properties(hot_pressure PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_coil_pullback test/test_coil_pullback.f90)
target_link_libraries(test_coil_pullback PRIVATE milca_ideal_vmec)
add_test(NAME coil_pullback COMMAND test_coil_pullback)
set_tests_properties(coil_pullback PROPERTIES TIMEOUT 120)
add_executable(test_spline_fourier_coil_sensitivity test/test_spline_fourier_coil_sensitivity.f90)
target_link_libraries(test_spline_fourier_coil_sensitivity PRIVATE milca_ideal_vmec)
foreach(kind fixed free kink)
    add_test(NAME spline_fourier_current_sensitivity_${kind}
        COMMAND test_spline_fourier_coil_sensitivity ${kind})
    set_tests_properties(spline_fourier_current_sensitivity_${kind} PROPERTIES TIMEOUT 600
        PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_test(NAME spline_fourier_current_sensitivity_margin COMMAND test_spline_fourier_coil_sensitivity margin)
set_tests_properties(spline_fourier_current_sensitivity_margin PROPERTIES TIMEOUT 3600 PROCESSORS 12
    ENVIRONMENT "OMP_NUM_THREADS=12;OPENBLAS_NUM_THREADS=1")
milca_test_labels(spline_fourier_current_sensitivity_margin slow CLASSES mhd
    TARGETS test_spline_fourier_coil_sensitivity)
add_executable(test_state_stability test/test_state_stability.f90)
target_link_libraries(test_state_stability PRIVATE milca_ideal_vmec)
foreach(case kink hot wall tearing ballooning margin passive vertical vacuum surfaces islands
    sequence)
    add_test(NAME state_stability_${case} COMMAND test_state_stability ${case}
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/state_stability_${case})
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/state_stability_${case})
    set_tests_properties(state_stability_${case} PROPERTIES TIMEOUT 300 PROCESSORS 4
        LABELS "mhd;stability;fast"
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;OMP_WAIT_POLICY=passive")
endforeach()
# Shear-Alfven eigenmodes of the full ideal-MHD operator (docs/alfven.md).
# Elements packed at a steep edge against a fine uniform mesh (docs/spline-fourier-map.md#packed-elements)
add_executable(test_packed_elements test/test_packed_elements.f90)
target_link_libraries(test_packed_elements PRIVATE milca_ideal_vmec)
add_test(NAME packed_elements COMMAND test_packed_elements)
set_tests_properties(packed_elements PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(packed_elements fast CLASSES mhd TARGETS test_packed_elements)
add_executable(mhd_stability app/mhd_stability.f90)
target_link_libraries(mhd_stability PRIVATE milca_ideal_vmec)
add_executable(island_widths app/island_widths.f90)
target_link_libraries(island_widths PRIVATE milca_ideal_vmec)
add_executable(test_island_drive test/test_island_drive.f90)
target_link_libraries(test_island_drive PRIVATE milca_ideal_vmec)
add_test(NAME island_drive COMMAND test_island_drive)
milca_test_labels(island_drive fast CLASSES mhd TARGETS test_island_drive)
add_executable(pellet_fuelling app/pellet_fuelling.f90)
target_link_libraries(pellet_fuelling PRIVATE milca_ideal_vmec)
add_executable(test_pellet test/test_pellet.f90)
target_link_libraries(test_pellet PRIVATE milca_ideal_flux_charts)
add_test(NAME pellet COMMAND test_pellet)
# Accepted version of 2026-12-27: end at rho = 0.943 and 0.588, all atoms and 0.33 of them kept
# after the drift.
foreach(pellet_case "tokamak 0.943 1.0" "stellarator 0.588 0.33")
    separate_arguments(pellet_case)
    list(GET pellet_case 0 device)
    list(GET pellet_case 1 rho)
    list(GET pellet_case 2 kept)
    add_test(NAME pellet_program_${device} COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/pellet
        sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/examples/pellet/${device}_equilibrium.nml \
            && $<TARGET_FILE:pellet_fuelling> ${CMAKE_SOURCE_DIR}/examples/pellet/${device}.nml \
            | awk '{print} /^rho at the end/ && ($5 - ${rho})^2 < 1e-5 {found += 1} \
                /^fuelling efficiency/ && ($5 - ${kept})^2 < 1e-4 {found += 1} END {exit found != 2}'")
    milca_test_labels(pellet_program_${device} fast CLASSES mhd apps TARGETS pellet_fuelling nested_equilibrium)
endforeach()
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/pellet)
set_tests_properties(pellet pellet_program_tokamak pellet_program_stellarator PROPERTIES PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(pellet fast CLASSES mhd TARGETS test_pellet)
add_executable(reduced_tearing app/reduced_tearing.f90)
target_link_libraries(reduced_tearing PRIVATE milca_ideal_vmec)
add_executable(test_reduced_tearing test/test_reduced_tearing.f90)
add_test(NAME reduced_tearing_program COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/reduced-tearing
    sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/examples/stability/neoclassical_tokamak.nml \
        && $<TARGET_FILE:test_reduced_tearing> $<TARGET_FILE:reduced_tearing>")
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/reduced-tearing)
set_tests_properties(reduced_tearing_program PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "mhd;stability"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Accepted version of 2026-12-27: width 0.278 in Boozer angles, 0.279 in those of the VMEC file. No island without bootstrap current.
add_test(NAME island_widths_program COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/island-widths
    sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/examples/stability/neoclassical_tokamak.nml \
        && $<TARGET_FILE:island_widths> ${CMAKE_SOURCE_DIR}/examples/stability/island_widths.nml \
        | awk '{print} $1 == 2 && $2 == -1 && $4 > 0.274 && $4 < 0.282 {found = 1} END {exit !found}'")
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/island-widths)
set_tests_properties(island_widths_program PROPERTIES PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(island_widths_program fast CLASSES mhd apps TARGETS island_widths nested_equilibrium)
add_executable(test_error_field_penetration test/test_error_field_penetration.f90)
add_test(NAME reduced_tearing_error_field COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/reduced-tearing
    sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/examples/stability/rotating_tokamak.nml \
        && $<TARGET_FILE:test_error_field_penetration> $<TARGET_FILE:reduced_tearing> ${CMAKE_SOURCE_DIR}/examples/stability/error_field.nml")
set_tests_properties(reduced_tearing_error_field PROPERTIES TIMEOUT 900 PROCESSORS 8 LABELS "mhd;stability"
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1;OMP_STACKSIZE=512M")
add_executable(stellarator_evolution app/stellarator_evolution.f90)
target_link_libraries(stellarator_evolution PRIVATE milca_ideal_vmec)
add_executable(test_vrmhd_nested test/test_vrmhd_nested.f90)
target_link_libraries(test_vrmhd_nested PRIVATE milca_ideal_vmec)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/vrmhd-nested)
add_test(NAME vrmhd_nested_ellipse COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/vrmhd-nested
    sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/test/data/rotating_ellipse.nml \
        && $<TARGET_FILE:test_vrmhd_nested> wout_ellipse.nc")
set_tests_properties(vrmhd_nested_ellipse PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "mhd;stability"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;OMP_STACKSIZE=512M")
add_executable(test_reduced_state test/test_reduced_state.f90)
target_link_libraries(test_reduced_state PRIVATE milca_ideal_vmec)
add_test(NAME reduced_state_ellipse COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/reduced-tearing
    sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/test/data/rotating_ellipse.nml \
        && $<TARGET_FILE:test_reduced_state> wout_ellipse.nc")
set_tests_properties(reduced_state_ellipse PROPERTIES TIMEOUT 120 PROCESSORS 4 LABELS "mhd;stability"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME stability_equilibrium_band COMMAND ${CMAKE_COMMAND}
    -DEQUILIBRIUM=$<TARGET_FILE:nested_equilibrium> -DSTABILITY=$<TARGET_FILE:mhd_stability>
    -DDECK=${CMAKE_SOURCE_DIR}/examples/stability/precise_qa.nml
    -DWORK=${CMAKE_BINARY_DIR}/stability-equilibrium-band
    -P ${CMAKE_SOURCE_DIR}/test/check_stability_equilibrium_band.cmake)
set_tests_properties(stability_equilibrium_band PROPERTIES TIMEOUT 600 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Second route to the ideal spectrum from the map energy (docs/stability.md, M5).
add_executable(test_map_spectrum test/test_map_spectrum.f90)
target_link_libraries(test_map_spectrum PRIVATE milca_io milca_ideal_vmec)
foreach(case torus qa pinch limits)
    add_test(NAME map_spectrum_${case} COMMAND test_map_spectrum ${case})
    set_tests_properties(map_spectrum_${case} PROPERTIES TIMEOUT 600 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(map_spectrum_${case} fast CLASSES mhd TARGETS test_map_spectrum)
endforeach()
# 4.4556e6 1/s, isotropic 3.54e6, straight pinch 4.39e6.
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/hot-pinch/output)
add_test(NAME nested_equilibrium_hot_pinch COMMAND nested_equilibrium
    --config ${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/hot_pinch.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/hot-pinch)
set_tests_properties(nested_equilibrium_hot_pinch PROPERTIES TIMEOUT 120
    PASS_REGULAR_EXPRESSION "lowest ideal mode: growth rate  4\\.45[0-9]*E\\+06"
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
milca_test_labels(nested_equilibrium_hot_pinch fast CLASSES mhd TARGETS nested_equilibrium)
add_executable(benchmark_vacuum_matrix EXCLUDE_FROM_ALL
    benchmarks/stellarator-stability/vacuum_matrix.f90)
target_link_libraries(benchmark_vacuum_matrix PRIVATE milca_ideal_vmec)
add_executable(milca_terpsichore app/milca_terpsichore.f90)
target_link_libraries(milca_terpsichore PRIVATE milca_ideal_vmec)
add_executable(milca_cobravmec app/milca_cobravmec.f90)
target_link_libraries(milca_cobravmec PRIVATE milca_ideal_vmec)
add_executable(milca_m3dc1 app/milca_m3dc1.f90)
target_link_libraries(milca_m3dc1 PRIVATE milca_ideal_vmec)
add_executable(milca_jorek app/milca_jorek.f90)
target_link_libraries(milca_jorek PRIVATE milca_ideal_vmec)
add_executable(ideal_alfven_vmec app/ideal_alfven_vmec.f90)
target_link_libraries(ideal_alfven_vmec PRIVATE milca_ideal_vmec)
# Alfven and slow continua of the same operator (docs/alfven.md).
add_executable(ideal_continuum_vmec app/ideal_continuum_vmec.f90)
target_link_libraries(ideal_continuum_vmec PRIVATE milca_ideal_vmec)
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/benchmarks/alfven/itpa/wout_itpa201.nc")
    add_test(NAME ideal_alfven_itpa COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:ideal_alfven_vmec>
        -DDATA=${MILCA_DATA_DIR}/benchmarks/alfven/itpa
        -DWORK=${CMAKE_BINARY_DIR}/ideal-alfven-itpa
        -P ${CMAKE_SOURCE_DIR}/test/check_ideal_alfven_itpa.cmake)
    set_tests_properties(ideal_alfven_itpa PROPERTIES TIMEOUT 600 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(ideal_alfven_itpa slow CLASSES mhd TARGETS ideal_alfven_vmec)
endif()
add_executable(test_ideal_families test/test_ideal_families.f90)
target_link_libraries(test_ideal_families PRIVATE milca_ideal_vmec milca_ideal_flux_charts)
foreach(case count harmonics cylinder vmec_chart twisted hard_core gamma_bound
        sfl_chart chart_invariance slow_modes)
    add_test(NAME ideal_families_${case} COMMAND test_ideal_families ${case}
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
endforeach()
set_tests_properties(ideal_families_count ideal_families_harmonics
    ideal_families_cylinder ideal_families_vmec_chart ideal_families_twisted
    ideal_families_hard_core ideal_families_gamma_bound ideal_families_sfl_chart
    ideal_families_chart_invariance ideal_families_slow_modes
    PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "mhd;stability;fast"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
set_tests_properties(ideal_families_vmec_chart PROPERTIES FIXTURES_SETUP families_wout)
add_executable(test_stellarator_benchmarks test/test_stellarator_benchmarks.f90)
target_link_libraries(test_stellarator_benchmarks PRIVATE milca_ideal_vmec)
# Inward-shifted LHD of Nakamura et al. (1995) on VMEC++ equilibria
# (benchmarks/stellarator-stability). Registered when VMEC++'s vmec_standalone
# (cache variable MILCA_VMECPP) and Python with h5py and netCDF4 are found.
find_program(MILCA_VMECPP vmec_standalone)
find_package(Python3 COMPONENTS Interpreter QUIET)
if(MILCA_VMECPP AND Python3_FOUND)
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import h5py, netCDF4"
        RESULT_VARIABLE milca_lhd_python OUTPUT_QUIET ERROR_QUIET)
    if(milca_lhd_python EQUAL 0)
        set(lhd_dir ${CMAKE_BINARY_DIR}/stellarator-lhd)
        add_test(NAME stellarator_lhd_equilibria COMMAND ${CMAKE_COMMAND}
            -DPYTHON=${Python3_EXECUTABLE} -DVMECPP=${MILCA_VMECPP}
            -DSCRIPT=${CMAKE_SOURCE_DIR}/benchmarks/stellarator-stability/lhd_vmecpp.py
            -DWORK=${lhd_dir}
            -P ${CMAKE_SOURCE_DIR}/benchmarks/stellarator-stability/lhd_equilibria.cmake)
        set_tests_properties(stellarator_lhd_equilibria PROPERTIES
            FIXTURES_SETUP lhd_wout TIMEOUT 1800 PROCESSORS 8
            LABELS "mhd;stability;slow")
        add_test(NAME stellarator_lhd_field COMMAND test_stellarator_benchmarks
            field ${lhd_dir}/wout_lhd_II_3.86.nc)
        add_test(NAME stellarator_lhd_mercier COMMAND test_stellarator_benchmarks
            mercier ${lhd_dir}/wout_lhd_II_3.86.nc)
        add_test(NAME stellarator_lhd_vacuum_family COMMAND test_stellarator_benchmarks
            family ${lhd_dir}/wout_lhd_II_0.nc n0=2 expect_below=0)
        # Lowest Lambda of TERPSICHORE on 301 surfaces, 99 give -1.888e-3
        # (MODELK = 2, DELTAJP = 1e-5, github.com/krystophny/terpsichore/pull/5).
        # The rigid core at s = 0.03 lowers |Lambda| by 1.5 %. With the
        # densities as unknowns MILCA gives -3.7e-4 (docs/stability-benchmarks.md).
        add_test(NAME stellarator_lhd_terpsichore COMMAND test_stellarator_benchmarks
            family ${lhd_dir}/wout_lhd_II_3.86.nc gam=0 delta=1.5e-5 chart='boozer'
            aligned=T rows=2,0,15,-8,0,9,12,2,11 cells=24 bns=99 bm=24 bk=6 bnt=64
            bnz=24 ntheta=48 nzeta=12 expect_lambda=-1.800e-3 tol=0.06)
        set_tests_properties(stellarator_lhd_field stellarator_lhd_mercier
            stellarator_lhd_vacuum_family stellarator_lhd_terpsichore PROPERTIES
            FIXTURES_REQUIRED lhd_wout TIMEOUT 900 PROCESSORS 8
            LABELS "mhd;stability;slow"
            ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
        # The program on the same equilibrium in SI units.
        file(WRITE ${CMAKE_BINARY_DIR}/stability_lhd.nml "&stability
  equilibrium = '${lhd_dir}/wout_lhd_II_3.86.nc'
  mass_density = 3.34e-8
  gam = 0, delta = 1.5e-5, cells = 24, bm = 24, bk = 6, bnt = 64, bnz = 24
  ntheta = 48, nzeta = 12, rows = 2,0,15, -8,0,9, 12,2,11
/
")
        add_test(NAME stability_program_lhd COMMAND mhd_stability
            ${CMAKE_BINARY_DIR}/stability_lhd.nml)
        set_tests_properties(stability_program_lhd PROPERTIES
            PASS_REGULAR_EXPRESSION "growth rate .* 1/s, dominant .m, n. +3 +2"
            FIXTURES_REQUIRED lhd_wout TIMEOUT 900 PROCESSORS 8
            LABELS "mhd;stability;slow"
            ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
        # The entries of 24000 cells overflow the index of the solver.
        file(READ ${CMAKE_BINARY_DIR}/stability_lhd.nml too_large)
        string(REPLACE "cells = 24" "cells = 24000" too_large "${too_large}")
        file(WRITE ${CMAKE_BINARY_DIR}/stability_lhd_too_large.nml "${too_large}")
        add_test(NAME stability_program_too_large COMMAND mhd_stability
            ${CMAKE_BINARY_DIR}/stability_lhd_too_large.nml)
        set_tests_properties(stability_program_too_large PROPERTIES
            PASS_REGULAR_EXPRESSION "error: too many entries in the matrix"
            FIXTURES_REQUIRED lhd_wout TIMEOUT 120
            LABELS "mhd;stability;slow"
            ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
        # Refinement from 12 cells, which give 4.94e4 1/s, to the converged rate. The
        # eigenvalue of TERPSICHORE with fewer harmonics is 5.4e4 1/s.
        file(READ ${CMAKE_BINARY_DIR}/stability_lhd.nml converge)
        string(REPLACE "cells = 24" "cells = 12, accuracy = 0.15" converge "${converge}")
        file(WRITE ${CMAKE_BINARY_DIR}/stability_lhd_converge.nml "${converge}")
        add_test(NAME stability_program_lhd_converge COMMAND mhd_stability
            ${CMAKE_BINARY_DIR}/stability_lhd_converge.nml)
        set_tests_properties(stability_program_lhd_converge PROPERTIES
            PASS_REGULAR_EXPRESSION
            "family n =  2: growth rate +5\\.[4-8][0-9]+E.04 .- +[1-8]\\.[0-9]+E.03 1/s\n"
            FIXTURES_REQUIRED lhd_wout TIMEOUT 1800 PROCESSORS 8
            LABELS "mhd;stability;slow"
            ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
        # The same case through the files of TERPSICHORE, whose eigenvalue is
        # -1.213e-4 T^2/m^2 (benchmarks/stellarator-stability/README.md).
        add_test(NAME terpsichore_files_lhd COMMAND sh -c
            "$<TARGET_FILE:milca_terpsichore> from-milca ${CMAKE_BINARY_DIR}/stability_lhd.nml \
deck fort.18 && $<TARGET_FILE:milca_terpsichore> < deck" WORKING_DIRECTORY ${lhd_dir})
        set_tests_properties(terpsichore_files_lhd PROPERTIES
            PASS_REGULAR_EXPRESSION "WP / WK = +-1\\.2[0-3][0-9]+E-04"
            FIXTURES_REQUIRED lhd_wout TIMEOUT 900 PROCESSORS 8
            LABELS "mhd;stability;slow"
            ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
        # Local ballooning limit -gamma^2 of COBRAVMEC (STELLOPT 7db5c70d) on
        # the same equilibrium, 10 helical wells, zeta0 = 0, 16 field lines
        # (benchmarks/stellarator-stability/README.md): surface, turns, value.
        foreach(line "0.244897959 1.9087 6.2222e-2" "0.5 1.5945 4.5303e-2"
                "0.897959184 0.9506 2.0705e-1")
            separate_arguments(line)
            list(GET line 0 surface)
            list(GET line 1 turns)
            list(GET line 2 value)
            string(SUBSTRING ${surface} 0 3 label)
            add_test(NAME stellarator_lhd_cobravmec_${label}
                COMMAND test_stellarator_benchmarks ballooning
                ${lhd_dir}/wout_lhd_II_3.86.nc surfaces=${surface} turns=${turns} nzeta0=1
                expect_lambda=${value} tol=0.005)
            set_tests_properties(stellarator_lhd_cobravmec_${label} PROPERTIES
                FIXTURES_REQUIRED lhd_wout TIMEOUT 300 PROCESSORS 4
                LABELS "mhd;stability;slow" ENVIRONMENT "OMP_NUM_THREADS=4")
        endforeach()
        # The files of COBRAVMEC, which gives -2.6043e-1 on the line alpha = 90 degrees.
        file(WRITE ${CMAKE_BINARY_DIR}/ballooning_lhd.nml "&stability
  equilibrium = '${lhd_dir}/wout_lhd_II_3.86.nc', mass_density = 3.34e-7
  problem = 'ballooning', surfaces = 0.5, wells = 10, nalpha = 4, nzeta0 = 1
/
")
        add_test(NAME cobravmec_files_lhd COMMAND sh -c
            "$<TARGET_FILE:milca_cobravmec> from-milca ${CMAKE_BINARY_DIR}/ballooning_lhd.nml \
in_cobra.lhd && $<TARGET_FILE:milca_cobravmec> in_cobra.lhd" WORKING_DIRECTORY ${lhd_dir})
        set_tests_properties(cobravmec_files_lhd PROPERTIES
            PASS_REGULAR_EXPRESSION "alpha +90.000, zeta_k +0.000[ \n]+50 +0.5000 -2.6[01][0-9]+E-01"
            FIXTURES_REQUIRED lhd_wout TIMEOUT 300 PROCESSORS 4
            LABELS "mhd;stability;slow" ENVIRONMENT "OMP_NUM_THREADS=4")
        # Files for M3D-C1 and JOREK, read back.
        file(WRITE ${CMAKE_BINARY_DIR}/resistive_lhd.nml "&stability
  equilibrium = '${lhd_dir}/wout_lhd_II_3.86.nc', mass_density = 3.34e-7
  problem = 'resistive', resistivity = 1.5e-5, viscosity = 25, growth = 1e4
  rows = 0,1,9, -10,0,20, 10,1,9
/
")
        set(back "${CMAKE_BINARY_DIR}/resistive_lhd.nml")
        add_test(NAME m3dc1_files_lhd COMMAND sh -c "$<TARGET_FILE:milca_m3dc1> from-milca \
${back} C1input && $<TARGET_FILE:milca_m3dc1> to-milca C1input c1.nml && cat C1input c1.nml"
            WORKING_DIRECTORY ${lhd_dir})
        add_test(NAME jorek_files_lhd COMMAND sh -c "mkdir -p jorek && \
$<TARGET_FILE:milca_jorek> from-milca ${back} jorek && $<TARGET_FILE:milca_jorek> to-milca \
jorek/in_full wout_lhd_II_3.86.nc j.nml && cat jorek/run.sh j.nml" WORKING_DIRECTORY ${lhd_dir})
        set_tests_properties(m3dc1_files_lhd PROPERTIES PASS_REGULAR_EXPRESSION
            "nperiods = 10.*nplanes = 8.*density = +3.34000.E-07.*resistivity = +1.50000.E-05.*viscosity = +2.50000.E.01")
        set_tests_properties(jorek_files_lhd PROPERTIES PASS_REGULAR_EXPRESSION
            "n_tor=3 n_period=10.*density = +3.34000.E-07.*resistivity = +1.50000.E-05.*viscosity = +2.50000.E.01")
        set_tests_properties(m3dc1_files_lhd jorek_files_lhd PROPERTIES
            FIXTURES_REQUIRED lhd_wout TIMEOUT 300 LABELS "mhd;stability;slow")
        # Boozer chart against booz_xform and GVEC, each when its Python
        # package imports.
        add_test(NAME stellarator_lhd_boozer_table COMMAND test_stellarator_benchmarks
            boozer ${lhd_dir}/wout_lhd_II_3.86.nc bm=36 bk=8 bnt=96 bnz=40
            WORKING_DIRECTORY ${lhd_dir})
        set_tests_properties(stellarator_lhd_boozer_table PROPERTIES
            FIXTURES_REQUIRED lhd_wout FIXTURES_SETUP lhd_boozer TIMEOUT 600
            LABELS "mhd;stability;slow")
        foreach(ref booz_xform gvec)
            execute_process(COMMAND ${Python3_EXECUTABLE} -c "import ${ref}"
                RESULT_VARIABLE milca_ref_python OUTPUT_QUIET ERROR_QUIET)
            if(milca_ref_python EQUAL 0)
                string(REPLACE "booz_xform" "boozer" script ${ref})
                add_test(NAME stellarator_lhd_${ref} COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/benchmarks/stellarator-stability/${script}_compare.py
                    ${lhd_dir}/wout_lhd_II_3.86.nc ${lhd_dir}/boozer.txt)
                set_tests_properties(stellarator_lhd_${ref} PROPERTIES
                    FIXTURES_REQUIRED "lhd_wout;lhd_boozer" TIMEOUT 600
                    LABELS "mhd;stability;slow")
            endif()
        endforeach()
    endif()
endif()
add_executable(test_gvec_state test/test_gvec_state.f90)
target_link_libraries(test_gvec_state PRIVATE milca_ideal_vmec)
add_test(NAME gvec_state_stability_input COMMAND test_gvec_state
    ${CMAKE_SOURCE_DIR}/test/data/gvec-state)
set_tests_properties(gvec_state_stability_input PROPERTIES
    TIMEOUT 30 LABELS "mhd;stability;fast" ENVIRONMENT "OMP_NUM_THREADS=2")
add_executable(test_radial_current test/test_radial_current.f90)
target_link_libraries(test_radial_current PRIVATE milca_ideal_vmec)
add_test(NAME radial_current COMMAND test_radial_current)
set_tests_properties(radial_current PROPERTIES TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(radial_current fast CLASSES mhd stability TARGETS test_radial_current)
add_executable(test_terpsichore_files test/test_terpsichore_files.f90)
target_link_libraries(test_terpsichore_files PRIVATE milca_mhd milca_ideal_vmec)
add_test(NAME terpsichore_files_deck COMMAND test_terpsichore_files deck
    ${CMAKE_SOURCE_DIR}/test/data/terpsichore_lhd.deck)
add_test(NAME terpsichore_files_lambda COMMAND test_terpsichore_files lambda)
set_tests_properties(terpsichore_files_deck terpsichore_files_lambda PROPERTIES
    TIMEOUT 60 LABELS "mhd;stability;fast")
# Inputs that ran in M3D-C1 and JOREK. Resistivity etar mu0 v l and viscosity amu v l with
# v = 1 T/sqrt(mu0 1.6726e-7 kg/m^3) = 2.18122e6 m/s and l = 1 m, and eta sqrt(mu0/rho),
# visco/sqrt(mu0 rho) (F0/R0)^2 with rho = 2.0141 u 1e20 m^-3 (1.938e-6 Ohm m in Patil et al.)
# and R0 = 3.001 m, the axis of the analytic wout file at rho = 1e-3.
add_test(NAME m3dc1_files COMMAND sh -c "$<TARGET_FILE:milca_m3dc1> to-milca \
${CMAKE_SOURCE_DIR}/test/data/m3dc1_qa.C1input m3dc1.nml && cat m3dc1.nml")
set_tests_properties(m3dc1_files PROPERTIES PASS_REGULAR_EXPRESSION
    "'wout_qa.nc'.*density = +1.67260.E-07.*resistivity = +2.74099.E-04.*viscosity = +2.18121.E.03.*ksides = 4"
    TIMEOUT 60 LABELS "mhd;stability;fast")
file(WRITE ${CMAKE_BINARY_DIR}/resistive_m3dc1.nml "&stability
  equilibrium = 'wout_families_vmec_chart.nc', mass_density = 3.344e-7
  problem = 'resistive', resistivity = 5e-5, viscosity = 0.154, growth = 600
  rows = -1,0,8
/
")
add_test(NAME m3dc1_files_edge_pressure COMMAND sh -c "$<TARGET_FILE:milca_m3dc1> from-milca \
resistive_m3dc1.nml C1input_edge && cat C1input_edge" WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(m3dc1_files_edge_pressure PROPERTIES
    PASS_REGULAR_EXPRESSION "pedge = 1e-7.*iohmic_heating = 0"
    FIXTURES_REQUIRED families_wout TIMEOUT 60 LABELS "mhd;stability;fast")
add_test(NAME jorek_files COMMAND sh -c "$<TARGET_FILE:milca_jorek> to-milca \
${CMAKE_SOURCE_DIR}/test/data/jorek_w7a.in1 wout_families_vmec_chart.nc jorek.nml && cat jorek.nml"
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(jorek_files PROPERTIES PASS_REGULAR_EXPRESSION
    "density = +3.34449.E-07.*resistivity = +1.93838.E-06.*viscosity = +7.6340[45].E-03"
    FIXTURES_REQUIRED families_wout TIMEOUT 60 LABELS "mhd;stability;fast")
add_executable(test_cobravmec_files test/test_cobravmec_files.f90)
target_link_libraries(test_cobravmec_files PRIVATE milca_mhd milca_ideal_vmec)
add_test(NAME cobravmec_files COMMAND test_cobravmec_files)
set_tests_properties(cobravmec_files PROPERTIES TIMEOUT 60 LABELS "mhd;stability;fast")
add_executable(test_ideal_flux_tokamak test/test_ideal_flux_tokamak.f90)
target_link_libraries(test_ideal_flux_tokamak PRIVATE milca_mhd milca_ideal_vmec)
foreach(case field separatrix invariance mercier aligned)
    add_test(NAME ideal_flux_tokamak_${case} COMMAND test_ideal_flux_tokamak ${case})
endforeach()
set_tests_properties(ideal_flux_tokamak_field ideal_flux_tokamak_separatrix ideal_flux_tokamak_invariance
    ideal_flux_tokamak_mercier ideal_flux_tokamak_aligned
    PROPERTIES TIMEOUT 120 PROCESSORS 4 LABELS "mhd;stability"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Published toroidal stability benchmarks (docs/stability-benchmarks.md).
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
# Bootstrap current of quasi-symmetric fields (docs/bootstrap-current.md).
add_executable(current_diffusion app/current_diffusion.f90)
target_link_libraries(current_diffusion PRIVATE milca_ideal_vmec)
add_executable(test_current_diffusion test/test_current_diffusion.f90)
target_link_libraries(test_current_diffusion PRIVATE milca_ideal_flux_charts)
add_test(NAME current_diffusion_cylinder COMMAND test_current_diffusion)
set_tests_properties(current_diffusion_cylinder PROPERTIES TIMEOUT 60 LABELS "mhd;equilibrium")
add_executable(test_current_diffusion_gradient test/test_current_diffusion_gradient.f90)
target_link_libraries(test_current_diffusion_gradient PRIVATE milca_ideal_flux_charts)
add_test(NAME current_diffusion_gradient COMMAND test_current_diffusion_gradient)
set_tests_properties(current_diffusion_gradient PROPERTIES TIMEOUT 60 LABELS "mhd;equilibrium")
# Neutron load of the wall (docs/neutron-load.md).
add_executable(neutron_load app/neutron_load.f90)
target_link_libraries(neutron_load PRIVATE milca_ideal_vmec milca_quantum)
add_executable(test_neutron_load test/test_neutron_load.f90)
target_link_libraries(test_neutron_load PRIVATE milca_mhd milca_quantum)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/neutron-load)
foreach(case sphere cylinder ring balance symmetry distance power flights)
    add_test(NAME neutron_load_${case} COMMAND test_neutron_load ${case})
    set_tests_properties(neutron_load_${case} PROPERTIES TIMEOUT 120 PROCESSORS 4
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/neutron-load
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(neutron_load_${case} fast CLASSES mhd TARGETS test_neutron_load)
endforeach()
foreach(neutron_case "tokamak 1.3245 0.7798" "stellarator 1.1476 1.5247")
    separate_arguments(neutron_case)
    list(GET neutron_case 0 device)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/neutron-load/${device})
    add_test(NAME neutron_load_program_${device} COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_neutron_load.sh
        $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:neutron_load> ${CMAKE_SOURCE_DIR} ${neutron_case}
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/neutron-load/${device})
    set_tests_properties(neutron_load_program_${device} PROPERTIES TIMEOUT 120 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(neutron_load_program_${device} fast CLASSES mhd apps TARGETS neutron_load nested_equilibrium)
endforeach()
# Current quench and runaway electrons (docs/disruption-runaways.md).
add_executable(current_quench app/current_quench.f90)
target_link_libraries(current_quench PRIVATE milca_ideal_vmec)
add_executable(test_current_quench test/test_current_quench.f90)
target_link_libraries(test_current_quench PRIVATE milca_ideal_flux_charts milca_continuum)
foreach(case decay diffusion gain energy threshold friction conversion sources conduction derivative surfaces)
    add_test(NAME current_quench_${case} COMMAND test_current_quench ${case})
    set_tests_properties(current_quench_${case} PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(current_quench_${case} fast CLASSES mhd TARGETS test_current_quench)
endforeach()
# Distribution of runaway electrons in momentum and pitch (docs/runaway-kinetics.md).
add_executable(test_runaway_kinetics test/test_runaway_kinetics.f90)
target_link_libraries(test_runaway_kinetics PRIVATE milca_mhd)
foreach(case frequencies conductivity trapped dreicer avalanche threshold interpolation radiation steps cooling)
    add_test(NAME runaway_kinetics_${case} COMMAND test_runaway_kinetics ${case})
    set_tests_properties(runaway_kinetics_${case} PROPERTIES TIMEOUT 60 PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(runaway_kinetics_${case} fast CLASSES mhd TARGETS test_runaway_kinetics)
endforeach()
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/current-quench)
add_test(NAME current_quench_program COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_current_quench.sh
    $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:current_quench> ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/current-quench)
set_tests_properties(current_quench_program PROPERTIES TIMEOUT 120 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(current_quench_program slow CLASSES mhd apps TARGETS current_quench nested_equilibrium)
# Vertical instability with circuits (docs/vertical-stability.md).
add_executable(vertical_stability app/vertical_stability.f90)
target_link_libraries(vertical_stability PRIVATE milca_ideal_vmec)
add_executable(test_vertical_circuits test/test_vertical_circuits.f90)
target_link_libraries(test_vertical_circuits PRIVATE milca_ideal_vmec)
foreach(case derivative ellipse field shafranov wall invariance shift closed)
    add_test(NAME vertical_circuits_${case} COMMAND test_vertical_circuits ${case})
    set_tests_properties(vertical_circuits_${case} PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(vertical_circuits_${case} fast CLASSES mhd TARGETS test_vertical_circuits)
endforeach()
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/vertical-stability)
add_test(NAME vertical_stability_program COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_vertical_stability.sh
    $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:mhd_stability> $<TARGET_FILE:vertical_stability>
    $<TARGET_FILE:test_vertical_circuits> ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/vertical-stability)
set_tests_properties(vertical_stability_program PROPERTIES TIMEOUT 180 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(vertical_stability_program slow CLASSES mhd apps
    TARGETS vertical_stability nested_equilibrium mhd_stability test_vertical_circuits)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/current-diffusion)
add_test(NAME current_diffusion_bootstrap COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_current_diffusion.sh
    $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:current_diffusion> ${CMAKE_SOURCE_DIR}/test/data/bootstrap_tokamak.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/current-diffusion)
set_tests_properties(current_diffusion_bootstrap PROPERTIES TIMEOUT 120 PROCESSORS 4 LABELS "mhd;equilibrium"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/current-torax)
add_test(NAME current_diffusion_torax COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_current_torax.sh
    $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:current_diffusion> ${CMAKE_SOURCE_DIR}/benchmarks/current-diffusion
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/current-torax)
set_tests_properties(current_diffusion_torax PROPERTIES TIMEOUT 120 PROCESSORS 4 LABELS "mhd;equilibrium"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Steady profiles of the temperatures and the density (docs/profile-transport.md).
add_executable(profile_transport app/profile_transport.f90)
target_link_libraries(profile_transport PRIVATE milca_ideal_vmec)
# Needs the ITPA confinement database, which is not part of this repository
add_executable(benchmark_transport_mean EXCLUDE_FROM_ALL benchmarks/scaling-physics/transport_mean.f90)
target_link_libraries(benchmark_transport_mean PRIVATE milca_operating_profiles benchmark_scaling_table)
add_executable(benchmark_stellarator_tube EXCLUDE_FROM_ALL
    benchmarks/scaling-physics/configurations/stellarator_tube.f90)
target_link_libraries(benchmark_stellarator_tube PRIVATE milca_ideal_vmec)
add_executable(test_profile_transport test/test_profile_transport.f90)
target_link_libraries(test_profile_transport PRIVATE milca_ideal_flux_charts milca_quantum)
foreach(case parabola threshold neoclassical ripple exchange sources balance derivatives order
        geometry kinetic local impurity)
    add_test(NAME profile_transport_${case} COMMAND test_profile_transport ${case})
    set_tests_properties(profile_transport_${case} PROPERTIES TIMEOUT 60)
    milca_test_labels(profile_transport_${case} fast CLASSES mhd TARGETS test_profile_transport)
endforeach()
# The same profiles in time (docs/profile-evolution.md).
add_executable(profile_evolution app/profile_evolution.f90)
target_link_libraries(profile_evolution PRIVATE milca_ideal_vmec)
add_executable(test_profile_evolution test/test_profile_evolution.f90)
target_link_libraries(test_profile_evolution PRIVATE milca_mhd)
foreach(case decay pulse manufactured balance steady derivatives)
    add_test(NAME profile_evolution_${case} COMMAND test_profile_evolution ${case})
    set_tests_properties(profile_evolution_${case} PROPERTIES TIMEOUT 60)
    milca_test_labels(profile_evolution_${case} fast CLASSES mhd TARGETS test_profile_evolution)
endforeach()
# Largest density with a steady state (docs/density-limit.md).
add_executable(density_limit app/density_limit.f90)
target_link_libraries(density_limit PRIVATE milca_ideal_vmec)
add_executable(test_profile_limit test/test_profile_limit.f90)
target_link_libraries(test_profile_limit PRIVATE milca_mhd)
foreach(case cylinder heated layer none derivatives passage)
    add_test(NAME profile_limit_${case} COMMAND test_profile_limit ${case})
    set_tests_properties(profile_limit_${case} PROPERTIES TIMEOUT 60)
    milca_test_labels(profile_limit_${case} fast CLASSES mhd TARGETS test_profile_limit)
endforeach()
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/evolution-torax)
add_test(NAME profile_evolution_torax COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_evolution_torax.sh
    $<TARGET_FILE:profile_evolution> ${CMAKE_SOURCE_DIR}/benchmarks/profile-transport/evolution
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/evolution-torax)
set_tests_properties(profile_evolution_torax PROPERTIES TIMEOUT 60)
milca_test_labels(profile_evolution_torax fast CLASSES mhd TARGETS profile_evolution)
add_executable(test_plasma_evolution test/test_plasma_evolution.f90)
target_link_libraries(test_plasma_evolution PRIVATE milca_ideal_vmec)
add_test(NAME plasma_evolution_energy COMMAND test_plasma_evolution)
set_tests_properties(plasma_evolution_energy PROPERTIES TIMEOUT 60
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(plasma_evolution_energy fast CLASSES mhd TARGETS test_plasma_evolution)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/evolution-steady)
add_test(NAME plasma_evolution_steady COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_evolution_current.sh
    $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:profile_evolution> ${CMAKE_SOURCE_DIR}/test/data
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/evolution-steady)
set_tests_properties(plasma_evolution_steady PROPERTIES TIMEOUT 60
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(plasma_evolution_steady fast CLASSES mhd apps TARGETS nested_equilibrium profile_evolution)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/evolution-current-torax)
add_test(NAME plasma_evolution_torax COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_evolution_current_torax.sh
    $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:profile_evolution> ${CMAKE_SOURCE_DIR}/benchmarks
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/evolution-current-torax)
set_tests_properties(plasma_evolution_torax PROPERTIES TIMEOUT 60
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(plasma_evolution_torax fast CLASSES mhd apps TARGETS nested_equilibrium profile_evolution)
add_executable(test_itg_lines test/test_itg_lines.f90)
target_link_libraries(test_itg_lines PRIVATE milca milca_ideal_vmec)
foreach(case circular faces fluxes tangent wells)
    add_test(NAME itg_lines_${case} COMMAND test_itg_lines ${case})
    set_tests_properties(itg_lines_${case} PROPERTIES TIMEOUT 60)
    milca_test_labels(itg_lines_${case} fast CLASSES mhd TARGETS test_itg_lines)
endforeach()
add_executable(test_profile_transport_kinetic test/test_profile_transport_kinetic.f90)
target_link_libraries(test_profile_transport_kinetic PRIVATE milca)
foreach(case tokamak stellarator)
    add_test(NAME profile_transport_kinetic_${case} COMMAND test_profile_transport_kinetic ${case})
    set_tests_properties(profile_transport_kinetic_${case} PROPERTIES TIMEOUT 120 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(profile_transport_kinetic_${case} fast CLASSES mhd
        TARGETS test_profile_transport_kinetic)
endforeach()
add_executable(test_bootstrap_current test/test_bootstrap_current.f90)
target_link_libraries(test_bootstrap_current PRIVATE milca_ideal_flux_charts)
foreach(case formula share conductivity average chart label extremum current)
    add_test(NAME bootstrap_current_${case} COMMAND test_bootstrap_current ${case})
    set_tests_properties(bootstrap_current_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(bootstrap_current_${case} fast CLASSES mhd TARGETS test_bootstrap_current)
endforeach()
target_sources(milca_ideal_vmec PRIVATE src/import/neoclassical_chart.f90
    src/import/impurity_transport.f90 src/import/profile_kinetic.f90
    src/import/profile_turbulence.f90 src/import/profile_case.f90 src/import/profile_ledger.f90
    src/import/steady_plasma.f90 src/import/plasma_evolution.f90)
add_executable(test_neoclassical_chart test/test_neoclassical_chart.f90)
target_link_libraries(test_neoclassical_chart PRIVATE milca_ideal_vmec)
foreach(case symmetry ambipolar steady ions speeds)
    add_test(NAME neoclassical_chart_${case} COMMAND test_neoclassical_chart ${case})
    set_tests_properties(neoclassical_chart_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(neoclassical_chart_${case} fast CLASSES mhd continuum TARGETS test_neoclassical_chart)
endforeach()
# Pairs of models that hold in the same range (docs/verification-chain.md)
add_executable(test_model_pairs test/test_model_pairs.f90)
target_link_libraries(test_model_pairs PRIVATE milca_ideal_vmec milca_quantum)
foreach(case similarity fusion alpha radiation orbits current ripple avalanche resistance)
    add_test(NAME model_pairs_${case} COMMAND test_model_pairs ${case})
    set_tests_properties(model_pairs_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(model_pairs_${case} fast CLASSES mhd TARGETS test_model_pairs)
endforeach()
# Fast ions in the confined plasma (docs/wall-loads.md).
add_executable(alpha_orbits app/alpha_orbits.f90)
target_link_libraries(alpha_orbits PRIVATE milca_ideal_vmec)
add_executable(test_boozer_mc test/test_boozer_mc.f90)
target_link_libraries(test_boozer_mc PRIVATE milca_ideal_vmec)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/boozer-mc)
add_test(NAME boozer_mc_equilibrium COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_boozer_mc.sh
    $<TARGET_FILE:nested_equilibrium> ${CMAKE_SOURCE_DIR}/test/data/rotating_ellipse.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/boozer-mc)
set_tests_properties(boozer_mc_equilibrium PROPERTIES TIMEOUT 120 FIXTURES_SETUP boozer_mc
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(boozer_mc_equilibrium fast CLASSES mhd TARGETS nested_equilibrium)
foreach(case drift energy births rates slowing invariants booz_xform)
    add_test(NAME boozer_mc_${case} COMMAND test_boozer_mc ${case} wout_boozer_mc.nc
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/boozer-mc)
    set_tests_properties(boozer_mc_${case} PROPERTIES TIMEOUT 120 FIXTURES_REQUIRED boozer_mc
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(boozer_mc_${case} fast CLASSES mhd TARGETS test_boozer_mc nested_equilibrium)
endforeach()
# Fast ions as orbits (docs/fast-ions.md), in the tokamak of examples/heating
add_executable(test_fast_orbits test/test_fast_orbits.f90)
target_link_libraries(test_fast_orbits PRIVATE milca_ideal_vmec milca_fast_ion_life)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/fast-orbits)
add_test(NAME fast_orbits_equilibrium COMMAND nested_equilibrium
    --config ${CMAKE_SOURCE_DIR}/examples/heating/tokamak.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/fast-orbits)
set_tests_properties(fast_orbits_equilibrium PROPERTIES TIMEOUT 120 FIXTURES_SETUP fast_orbits
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(fast_orbits_equilibrium fast CLASSES mhd TARGETS nested_equilibrium)
foreach(case slowing losses places scatter exchange births surface reactions)
    add_test(NAME fast_orbits_${case} COMMAND test_fast_orbits ${case} wout_tokamak.nc
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/fast-orbits)
    set_tests_properties(fast_orbits_${case} PROPERTIES TIMEOUT 120 FIXTURES_REQUIRED fast_orbits
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(fast_orbits_${case} fast CLASSES mhd TARGETS test_fast_orbits nested_equilibrium)
endforeach()
add_executable(test_fast_outside test/test_fast_outside.f90)
target_link_libraries(test_fast_outside PRIVATE milca_ideal_vmec)
add_test(NAME fast_orbits_outside COMMAND test_fast_outside)
set_tests_properties(fast_orbits_outside PROPERTIES TIMEOUT 240 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(fast_orbits_outside fast CLASSES mhd TARGETS test_fast_outside)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/fast-outside)
add_test(NAME fast_orbits_wall COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_fast_outside.sh
    $<TARGET_FILE:test_fast_outside> $<TARGET_FILE:neutral_beam> $<TARGET_FILE:alpha_orbits>
    ${CMAKE_SOURCE_DIR}/examples/fast-orbits WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/fast-outside)
set_tests_properties(fast_orbits_wall PROPERTIES TIMEOUT 180 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(fast_orbits_wall fast CLASSES mhd apps
    TARGETS test_fast_outside neutral_beam alpha_orbits)
add_test(NAME fast_orbits_program COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_fast_orbits.sh
    $<TARGET_FILE:neutral_beam> $<TARGET_FILE:alpha_orbits> ${CMAKE_SOURCE_DIR}/examples/fast-orbits
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/fast-orbits)
set_tests_properties(fast_orbits_program PROPERTIES TIMEOUT 240 FIXTURES_REQUIRED fast_orbits
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(fast_orbits_program fast CLASSES mhd apps
    TARGETS neutral_beam alpha_orbits nested_equilibrium)
# Field and tables of the comparison with ASCOT5 in W7-X, where Python has the packages
if(Python3_FOUND)
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import h5py, netCDF4, scipy"
        RESULT_VARIABLE milca_w7x_python OUTPUT_QUIET ERROR_QUIET)
    if(milca_w7x_python EQUAL 0)
        file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/w7x-field)
        add_test(NAME fast_orbits_w7x_field COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/check_w7x_field.py
            ${CMAKE_SOURCE_DIR}/benchmarks/fast-orbits ${CMAKE_BINARY_DIR}/w7x-field)
        set_tests_properties(fast_orbits_w7x_field PROPERTIES TIMEOUT 60)
        milca_test_labels(fast_orbits_w7x_field fast CLASSES mhd)
    endif()
endif()
include(cmake/milca_boozer_gpu.cmake)
add_executable(neoclassical_surfaces app/neoclassical_surfaces.f90)
target_link_libraries(neoclassical_surfaces PRIVATE milca_ideal_vmec)
add_executable(neoclassical_gradient app/neoclassical_gradient.f90)
target_link_libraries(neoclassical_gradient PRIVATE milca_ideal_vmec)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/neoclassical-surfaces)
add_test(NAME neoclassical_surfaces COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_neoclassical_surfaces.sh
    $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:neoclassical_surfaces>
    $<TARGET_FILE:neoclassical_gradient> ${CMAKE_SOURCE_DIR}/test/data/bootstrap_tokamak.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/neoclassical-surfaces)
set_tests_properties(neoclassical_surfaces PROPERTIES TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(neoclassical_surfaces fast CLASSES mhd continuum
    TARGETS nested_equilibrium neoclassical_surfaces neoclassical_gradient)
add_executable(test_bootstrap_app test/test_bootstrap_app.f90)
target_link_libraries(test_bootstrap_app PRIVATE milca_io)
add_test(NAME bootstrap_current_published COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_bootstrap_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/precise-qa-bootstrap.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-precise-qa-bootstrap
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(bootstrap_current_published PROPERTIES TIMEOUT 600
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(bootstrap_current_published slow CLASSES mhd
    TARGETS test_bootstrap_app nested_equilibrium)
add_executable(test_steady_plasma test/test_steady_plasma.f90)
target_link_libraries(test_steady_plasma PRIVATE milca_io)
foreach(case voltage balance)
    set(input ${CMAKE_SOURCE_DIR}/test/data/ohmic_tokamak.nml)
    if(case STREQUAL balance)
        set(input ${CMAKE_SOURCE_DIR}/examples/steady-plasma/iter.nml)
    endif()
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/steady-plasma/${case})
    add_test(NAME steady_plasma_${case} WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/steady-plasma/${case}
        COMMAND sh -c "cp ${CMAKE_SOURCE_DIR}/examples/steady-plasma/iter-profiles.nml . \
            && $<TARGET_FILE:nested_equilibrium> --config ${input} \
            && $<TARGET_FILE:test_steady_plasma> ${case} output/nested_equilibrium.nc")
    set_tests_properties(steady_plasma_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(steady_plasma_${case} fast CLASSES mhd apps
        TARGETS test_steady_plasma nested_equilibrium)
endforeach()
set(case ${CMAKE_BINARY_DIR}/steady-plasma/beam)
file(MAKE_DIRECTORY ${case})
add_test(NAME steady_plasma_beam WORKING_DIRECTORY ${case}
    COMMAND sh -c "cp ${CMAKE_SOURCE_DIR}/examples/steady-plasma/beam*.nml . \
        && $<TARGET_FILE:nested_equilibrium> --config beam.nml \
        && $<TARGET_FILE:neutral_beam> beam-injection.nml > beam.log \
        && sed 's/^! fast_ion_files/  fast_ion_files/' beam.nml > heated.nml \
        && $<TARGET_FILE:nested_equilibrium> --config heated.nml \
        && $<TARGET_FILE:test_steady_plasma> beam output/nested_equilibrium.nc")
set_tests_properties(steady_plasma_beam PROPERTIES TIMEOUT 120
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(steady_plasma_beam fast CLASSES mhd apps
    TARGETS test_steady_plasma nested_equilibrium neutral_beam)
set(case ${CMAKE_BINARY_DIR}/steady-plasma/ash)
file(MAKE_DIRECTORY ${case})
add_test(NAME steady_plasma_ash WORKING_DIRECTORY ${case}
    COMMAND sh -c "cp ${CMAKE_SOURCE_DIR}/examples/steady-plasma/iter*.nml . \
        && sed -i.bak 's/model%zeff.*model%fuel/model%helium = 0.05, model%fuel/' iter-profiles.nml \
        && $<TARGET_FILE:nested_equilibrium> --config iter.nml \
        && mv output/nested_equilibrium.nc ash.nc \
        && sed -i.bak 's/model%helium/model%zeff = 1.1, &/' iter-profiles.nml \
        && $<TARGET_FILE:nested_equilibrium> --config iter.nml \
        && $<TARGET_FILE:test_steady_plasma> ash ash.nc output/nested_equilibrium.nc")
set_tests_properties(steady_plasma_ash PROPERTIES TIMEOUT 240
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(steady_plasma_ash fast CLASSES mhd apps
    TARGETS test_steady_plasma nested_equilibrium)
add_executable(test_fast_pressure test/test_fast_pressure.f90)
target_link_libraries(test_fast_pressure PRIVATE milca_ideal_vmec)
foreach(case alphas split current shift)
    add_test(NAME fast_pressure_${case} COMMAND test_fast_pressure ${case})
    set_tests_properties(fast_pressure_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(fast_pressure_${case} fast CLASSES mhd TARGETS test_fast_pressure)
endforeach()
target_sources(milca_mhd PRIVATE src/mhd/resonance_range.f90)
add_executable(test_resonance_range test/test_resonance_range.f90)
target_link_libraries(test_resonance_range PRIVATE milca_mhd milca)
add_test(NAME resonance_range COMMAND test_resonance_range)
set_tests_properties(resonance_range PROPERTIES TIMEOUT 30 LABELS "mhd;stability;fast")
target_sources(milca_mhd PRIVATE src/mhd/island_width.f90)
add_executable(test_island_width test/test_island_width.f90)
target_link_libraries(test_island_width PRIVATE milca_ideal_flux_charts)
add_test(NAME island_width COMMAND test_island_width)
milca_test_labels(island_width fast CLASSES mhd TARGETS test_island_width)
add_executable(benchmark_island_kinetics EXCLUDE_FROM_ALL benchmarks/island-width/kinetics.f90)
target_link_libraries(benchmark_island_kinetics PRIVATE milca)
add_executable(benchmark_island_orbits EXCLUDE_FROM_ALL benchmarks/island-width/orbits.f90)
target_link_libraries(benchmark_island_orbits PRIVATE milca)

# Relaxed regions for islands of given widths (docs/current-sheet-equilibrium.md#relaxed-region).
add_executable(test_nested_islands test/test_nested_islands.f90)
target_link_libraries(test_nested_islands PRIVATE milca_ideal_vmec)
add_test(NAME nested_islands COMMAND test_nested_islands)
set_tests_properties(nested_islands PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(nested_islands fast CLASSES mhd TARGETS test_nested_islands)
# Height of the edge barrier (docs/edge-barrier.md).
add_executable(barrier_current app/barrier_current.f90)
target_link_libraries(barrier_current PRIVATE milca_ideal_vmec)
add_test(NAME stability_period COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_stability_period.sh
    $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:mhd_stability> ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/stability-period)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/stability-period)
set_tests_properties(stability_period PROPERTIES TIMEOUT 120 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(stability_period slow CLASSES mhd apps TARGETS nested_equilibrium mhd_stability)
if(Python3_FOUND)
    # Exit code 77: NumPy is missing.
    add_test(NAME edge_barrier_current COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/check_edge_barrier.py
        $<TARGET_FILE:nested_equilibrium> $<TARGET_FILE:barrier_current> $<TARGET_FILE:neoclassical_surfaces>
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-barrier-current)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-barrier-current)
    set_tests_properties(edge_barrier_current PROPERTIES TIMEOUT 120 PROCESSORS 4 SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(edge_barrier_current fast CLASSES mhd apps
        TARGETS nested_equilibrium barrier_current neoclassical_surfaces)
endif()
