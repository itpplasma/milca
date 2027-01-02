# Ion cyclotron waves (docs/ion-cyclotron-waves.md) and the ions they heat (docs/ion-cyclotron-tail.md).
target_sources(milca_mhd PRIVATE src/generated/milca_ion_cyclotron_leaves.f90
    src/mhd/ic_dielectric.f90 src/mhd/ic_full_wave.f90 src/mhd/ic_section.f90
    src/mhd/ic_tail.f90 src/mhd/ic_passes.f90)
add_executable(test_ic_waves test/test_ic_waves.f90)
target_link_libraries(test_ic_waves PRIVATE milca_mhd)
foreach(case tensor budden oblique axes torus section passes)
    add_test(NAME ic_waves_${case} COMMAND test_ic_waves ${case})
    set_tests_properties(ic_waves_${case} PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(ic_waves_${case} fast CLASSES mhd TARGETS test_ic_waves)
endforeach()
set_tests_properties(ic_waves_passes PROPERTIES TIMEOUT 120)
add_executable(test_ic_tail test/test_ic_tail.f90)
target_link_libraries(test_ic_tail PRIVATE milca_mhd)
foreach(case isotropic absorption steady anisotropic moment weights converged slopes)
    add_test(NAME ic_tail_${case} COMMAND test_ic_tail ${case})
    set_tests_properties(ic_tail_${case} PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(ic_tail_${case} fast CLASSES mhd TARGETS test_ic_tail)
endforeach()
add_executable(ion_cyclotron app/ion_cyclotron.f90)
target_link_libraries(ion_cyclotron PRIVATE milca_ideal_vmec)
add_executable(test_ic_chart test/test_ic_chart.f90)
target_link_libraries(test_ic_chart PRIVATE milca_ideal_vmec)
add_test(NAME ion_cyclotron_chart COMMAND test_ic_chart)
set_tests_properties(ion_cyclotron_chart PROPERTIES TIMEOUT 60)
milca_test_labels(ion_cyclotron_chart fast CLASSES mhd TARGETS test_ic_chart)
# Shares of electrons, D and H of the example against AORSA (benchmarks/ion-cyclotron, case minority,
# 96 modes), with the response at the wave number of the field as in that code. Both
# codes still move by 0.0017, from 64 to 96 and from 32 to 96 modes. The printed error holds the distance
# of 32 modes to 0.0199, 0.3313, 0.6488 of the same benchmark with 96 modes and is below 1 %
add_test(NAME ion_cyclotron_program COMMAND sh -c "sed 's/modes = 32, 32/&, centred = .false./' \
    ${CMAKE_SOURCE_DIR}/examples/ion-cyclotron/tokamak.nml > ion-cyclotron.nml \
    && $<TARGET_FILE:ion_cyclotron> ion-cyclotron.nml | awk 'function off(x) {return ($2 - x)^2 < 0.0035^2} \
        function far(x) {x = ($2 - x)^2; if (x > most) most = x} \
        {print} /^e /{e = off(0.0211); far(0.0199)} /^D /{d = off(0.3319); far(0.3313)} \
        /^H /{h = off(0.6470); far(0.6488)} /numerical error/{held = $NF^2 >= most && $NF < 0.01 && most > 0} \
        END {exit !(e && d && h && held)}'")
set_tests_properties(ion_cyclotron_program PROPERTIES TIMEOUT 120 PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
milca_test_labels(ion_cyclotron_program fast CLASSES mhd apps TARGETS ion_cyclotron)
# 1 W leaves the distribution of H at the Maxwellian of the input. Its temperatures then go back into the
# wave, whose shares may change by the interpolation between the shells only
add_test(NAME ion_cyclotron_tail_weak COMMAND sh -c "sed 's/collisions = 0, 0.02, 0.02/&, tail = F, F, T/
    s/power = 1,/power = 1e-6,/' ${CMAKE_SOURCE_DIR}/examples/ion-cyclotron/tokamak.nml > ion-cyclotron-weak.nml \
    && $<TARGET_FILE:ion_cyclotron> ion-cyclotron-weak.nml | awk '{print} /^ +[12] +-12 / {n++; for (k = 5; k < 8; k++) \
        {d = $k - old[k]; old[k] = $k; if (n == 2 && d^2 > 1e-8) bad = 1}} END {exit !(n == 2 && !bad)}'")
# The profiles for the transport hold the power of the ions with a tail, and their energy is that of the ledger. The
# electrons get the power of Spitzer's slowing down
add_test(NAME ion_cyclotron_tail_profiles COMMAND sh -c "$<TARGET_FILE:nested_equilibrium> \
    --config ${CMAKE_SOURCE_DIR}/examples/heating/tokamak.nml && sed 's/modes = 32, 32/modes = 24, 24/' \
    ${CMAKE_SOURCE_DIR}/examples/ion-cyclotron/tail.nml > ion-cyclotron-tail.nml \
    && $<TARGET_FILE:ion_cyclotron> ion-cyclotron-tail.nml > ion-cyclotron-tail.log && cat ion-cyclotron-tail.log \
    && tail -n +9 tail.csv | awk -F, 'NR > FNR {if (/^w_fast/) {split($0, a, \" +\"); w = a[2]} \
        if (/^# fast .*closed/) c = 1; if (/^p_fast_born/) {split($0, a, \" +\"); b = a[2]} next} \
        {p += ($4 + $5)*$3/1e6; e += ($9/2 + $10)*$3/1e6} \
        END {exit !(c && b > 0.3 && (p/b - 1)^2 < 1e-16 && (e/w - 1)^2 < 1e-16)}' - ion-cyclotron-tail.log \
    && sh ${CMAKE_SOURCE_DIR}/test/check_tail_electrons.sh ion-cyclotron-tail.nml tail.csv")
foreach(case weak profiles)
    set_tests_properties(ion_cyclotron_tail_${case} PROPERTIES TIMEOUT 120 PROCESSORS 8
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/ion-cyclotron-tail
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(ion_cyclotron_tail_${case} fast CLASSES mhd apps TARGETS ion_cyclotron nested_equilibrium)
endforeach()
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/ion-cyclotron-tail)
if(TARGET gen_ion_cyclotron)
    add_test(NAME ion_cyclotron_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ion_cyclotron>
        -DLEAF=milca_ion_cyclotron_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ion_cyclotron_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ion-cyclotron-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(ion_cyclotron_leaves_regeneration fast CLASSES mhd TARGETS gen_ion_cyclotron)
endif()
