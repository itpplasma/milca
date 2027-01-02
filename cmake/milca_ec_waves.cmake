# Electron cyclotron waves (docs/electron-cyclotron-waves.md).
target_sources(milca_mhd PRIVATE src/generated/milca_ec_wave_leaves.f90 src/mhd/shkarofsky.f90
    src/mhd/current_drive.f90 src/mhd/ec_waves.f90 src/mhd/ec_deposition.f90 src/mhd/ec_passes.f90
    src/mhd/ec_slab.f90 src/mhd/ec_warm_slab.f90 src/mhd/ec_bernstein.f90
    src/mhd/ec_startup.f90)
add_library(ec_test_media STATIC test/support/ec_test_media.f90)
target_link_libraries(ec_test_media PUBLIC milca_ideal_flux_charts)
add_executable(test_ec_waves test/test_ec_waves.f90)
target_link_libraries(test_ec_waves PRIVATE ec_test_media)
foreach(case functions vacuum slab cutoff snell absorption depth angle relativistic derivative torus kick)
    add_test(NAME ec_waves_${case} COMMAND test_ec_waves ${case})
    set_tests_properties(ec_waves_${case} PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(ec_waves_${case} fast CLASSES mhd TARGETS test_ec_waves)
endforeach()
# Reflections, polarisation and what is left after the last pass
add_executable(test_ec_passes test/test_ec_passes.f90)
target_link_libraries(test_ec_passes PRIVATE ec_test_media)
foreach(case polarisation metal bounces conservation derivative background diffuse)
    add_test(NAME ec_passes_${case} COMMAND test_ec_passes ${case})
    set_tests_properties(ec_passes_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(ec_passes_${case} fast CLASSES mhd TARGETS test_ec_passes)
endforeach()
# Conversion of the O mode into the slow X mode and the Bernstein wave, full waves in a layer
add_executable(test_ec_slab test/test_ec_slab.f90)
target_link_libraries(test_ec_slab PRIVATE milca_mhd)
foreach(case fresnel airy budden mjolhus beam rough wkb reciprocity collisions warm)
    add_test(NAME ec_slab_${case} COMMAND test_ec_slab ${case})
    set_tests_properties(ec_slab_${case} PROPERTIES TIMEOUT 60)
    milca_test_labels(ec_slab_${case} fast CLASSES mhd TARGETS test_ec_slab)
endforeach()
# Rays of the Bernstein wave behind the conversion
add_executable(test_ec_bernstein test/test_ec_bernstein.f90)
target_link_libraries(test_ec_bernstein PRIVATE ec_test_media)
foreach(case dispersion relativistic derivative kick slab layer torus launch full)
    add_test(NAME ec_bernstein_${case} COMMAND test_ec_bernstein ${case})
    set_tests_properties(ec_bernstein_${case} PROPERTIES TIMEOUT 60)
    milca_test_labels(ec_bernstein_${case} fast CLASSES mhd TARGETS test_ec_bernstein)
endforeach()
# Energy of single electrons in the beam and absorption of a thin cold plasma
add_executable(test_ec_startup test/test_ec_startup.f90)
target_link_libraries(test_ec_startup PRIVATE milca_mhd)
foreach(case published orbit window third depth)
    add_test(NAME ec_startup_${case} COMMAND test_ec_startup ${case})
    set_tests_properties(ec_startup_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(ec_startup_${case} fast CLASSES mhd TARGETS test_ec_startup)
endforeach()
# Response of the electron current of a flux surface
add_executable(test_current_drive test/test_current_drive.f90)
target_link_libraries(test_current_drive PRIVATE milca_mhd ec_test_media)
foreach(case conductivity balance trapped electrons basis unit)
    add_test(NAME current_drive_${case} COMMAND test_current_drive ${case})
    set_tests_properties(current_drive_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(current_drive_${case} fast CLASSES mhd TARGETS test_current_drive)
endforeach()
add_executable(benchmark_drive_response EXCLUDE_FROM_ALL
    benchmarks/electron-cyclotron-waves/drive_response.f90)
target_link_libraries(benchmark_drive_response PRIVATE milca_mhd)
add_executable(ec_heating app/ec_heating.f90)
target_link_libraries(ec_heating PRIVATE milca_ideal_vmec)
# The sum over the shells is the absorbed power of 1 MW, for a tokamak and a stellarator
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/ec-heating)
foreach(device tokamak stellarator)
    add_test(NAME ec_heating_${device}
        COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/ec-heating
        sh -c "$<TARGET_FILE:nested_equilibrium> --config ${CMAKE_SOURCE_DIR}/examples/heating/${device}.nml \
            && $<TARGET_FILE:ec_heating> ${CMAKE_SOURCE_DIR}/examples/heating/${device}_heating.nml \
            | awk '{print} /^absorbed/ {a = $3} NF == 3 && $1 + 0 > 0 {p += $2} \
                /^# external .* closed/ {c = 1} END {exit !(c && a > 0.2 && (p - a)^2 < 1e-9)}'")
    set_tests_properties(ec_heating_${device} PROPERTIES TIMEOUT 120 PROCESSORS 4 FIXTURES_SETUP ec_heating_${device}
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(ec_heating_${device} fast CLASSES mhd apps TARGETS ec_heating nested_equilibrium)
endforeach()
# Three passes: the shells hold the absorbed power, and with the wall all of it
add_test(NAME ec_heating_passes
    COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/ec-heating
    sh -c "$<TARGET_FILE:ec_heating> ${CMAKE_SOURCE_DIR}/examples/heating/stellarator_passes.nml \
        | awk '{print} /^absorbed in all/ {a = $4} /^wall in all/ {w = $4} NF == 3 && $1 + 0 > 0 && $1 < 1 {p += $2} \
            /^# external .* closed/ {c = 1} END {exit !(c && a > 0.9 && (a + w - 1)^2 < 1e-9 && (p - a)^2 < 1e-8)}'")
set_tests_properties(ec_heating_passes PROPERTIES TIMEOUT 120 PROCESSORS 4 FIXTURES_REQUIRED ec_heating_stellarator
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(ec_heating_passes fast CLASSES mhd apps TARGETS ec_heating nested_equilibrium)
# O mode above the cut-off density: the shells hold what both waves deposit
add_test(NAME ec_heating_bernstein
    COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/ec-heating
    sh -c "$<TARGET_FILE:ec_heating> ${CMAKE_SOURCE_DIR}/examples/heating/bernstein_heating.nml \
        | awk '{print} /^O mode absorbed/ {o = $4} /^Bernstein absorbed/ {b = $3} /^left/ {l = $2} \
            NF == 3 && $1 + 0 > 0 && $1 < 1 {p += $2} /^# external .* closed/ {c = 1} \
            END {exit !(c && b > 0.7 && (p - o - b)^2 < 1e-9 && (o + b + l - 1)^2 < 1e-9)}'")
set_tests_properties(ec_heating_bernstein PROPERTIES TIMEOUT 120 PROCESSORS 4 FIXTURES_REQUIRED ec_heating_tokamak
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(ec_heating_bernstein fast CLASSES mhd apps TARGETS ec_heating nested_equilibrium)
# Driven current: the shells hold the power and the current. The signs are checked against GENRAY in
# benchmarks/electron-cyclotron-waves
add_test(NAME ec_heating_current
    COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/ec-heating
    sh -c "$<TARGET_FILE:ec_heating> ${CMAKE_SOURCE_DIR}/examples/heating/tokamak_current.nml \
        | awk '{print} /^absorbed/ {a = $3} /^driven current/ {c = $4; e = $5} \
            NF == 4 && $1 + 0 > 0 && $1 < 1 {p += $2; i += $4} \
            END {exit !(a > 0.2 && (p - a)^2 < 1e-9 && c < -10 && (i - c)^2 < 1e-6 && e < 0.02*(0 - c))}'")
set_tests_properties(ec_heating_current PROPERTIES TIMEOUT 120 PROCESSORS 4 FIXTURES_REQUIRED ec_heating_tokamak
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(ec_heating_current fast CLASSES mhd apps TARGETS ec_heating nested_equilibrium)
add_test(NAME ec_heating_bernstein_current
    COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR}/ec-heating
    sh -c "$<TARGET_FILE:ec_heating> ${CMAKE_SOURCE_DIR}/examples/heating/bernstein_current.nml \
        | awk '{print} /^Bernstein absorbed/ {b = $3} /^driven current/ {c = $4; e = $5} \
            NF == 4 && $1 + 0 > 0 && $1 < 1 {p += $2; i += $4} \
            END {exit !(b > 0.7 && (p - b)^2 < 1e-9 && c > 10 && (i - c)^2 < 1e-6 && e < 0.02*c)}'")
set_tests_properties(ec_heating_bernstein_current PROPERTIES TIMEOUT 120 PROCESSORS 4 FIXTURES_REQUIRED ec_heating_tokamak
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(ec_heating_bernstein_current fast CLASSES mhd apps TARGETS ec_heating nested_equilibrium)
if(TARGET gen_ec_waves)
    add_test(NAME ec_wave_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ec_waves>
        -DLEAF=milca_ec_wave_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ec_wave_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ec-waves-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(ec_wave_leaves_regeneration fast CLASSES mhd TARGETS gen_ec_waves)
endif()
add_executable(ec_conversion app/ec_conversion.f90)
target_link_libraries(ec_conversion PRIVATE milca_mhd)
# A beam of 28 GHz on a gradient of 25/k0: the cold and the warm plasma convert the same power
add_test(NAME ec_conversion_example
    COMMAND sh -c "$<TARGET_FILE:ec_conversion> ${CMAKE_SOURCE_DIR}/examples/heating/conversion.nml \
        | awk '{print} /^converted/ {c = $4} /^plane wave, warm/ {w = $5} \
            END {exit !(c > 0.9 && w > 0.9 && (c - w)^2 < 1e-4)}'")
milca_test_labels(ec_conversion_example fast CLASSES mhd apps TARGETS ec_conversion)
# A layer turned about its normal is the same layer: optimum and N_y = 0.1 across the field, with the
# field at 0 and 30 degrees, and the index of the second case given in the frame of the input
add_test(NAME ec_conversion_turned
    COMMAND sh -c "for turn in 'ny = 0.1' 'ny = 0.1, pitch = 30' \
            'ny = 0.425495, nz = 0.536979, pitch = 30'; do \
            sed \"s/field = 0.85/field = 0.85, fluctuation = 0.05, $turn/\" \
                ${CMAKE_SOURCE_DIR}/examples/heating/conversion.nml > ec_turned.nml && \
            $<TARGET_FILE:ec_conversion> ec_turned.nml || exit 1; done \
        | awk '{print} /^converted, num/ {v = $4; k = 1} /rough/ {v = $4; k = 2} /^formula/ {v = $6; k = 3} \
            /^plane/ {v = $5; k = 4} k {if (k in a && (v - a[k])^2 > 1e-10) bad = 1; a[k] = v; n++; k = 0} \
            END {exit !(n == 12 && !bad)}'")
milca_test_labels(ec_conversion_turned fast CLASSES mhd apps TARGETS ec_conversion)
add_executable(ec_startup app/ec_startup.f90)
target_link_libraries(ec_startup PRIVATE milca_mhd)
# The second harmonic ionises, the third does not, and X2 leads O2 at every state
add_test(NAME ec_startup_example
    COMMAND sh -c "$<TARGET_FILE:ec_startup> ${CMAKE_SOURCE_DIR}/examples/heating/start_up.nml \
        | awk '{print} $1 == 2 {a = $3} $1 == 3 {b = $3} $3 == \"X2\" {x = $4} $3 == \"O2\" {if ($4 >= x) bad = 1; n++} \
            END {exit !(a > 1 && b == 0 && n == 4 && !bad)}'")
milca_test_labels(ec_startup_example fast CLASSES mhd apps TARGETS ec_startup)
