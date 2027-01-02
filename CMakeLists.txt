cmake_minimum_required(VERSION 3.22)
# fo and plain `cmake -S . -B build` configure without a build type, which
# compiles without optimisation; milca is validated as Release (CMakePresets).
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
project(milca LANGUAGES Fortran C)
# The operations library (cmake/milca_operations.cmake) is a shared library and
# needs position-independent code, which slows the GS fast tests by 4.9 %
# (sCluster job 4521463). It is built in a separate PIC tree of this project,
# so the ordinary libraries and executables stay non-PIC.
option(MILCA_BUILD_OPERATIONS
    "Shared library of operations for JAX, PyTorch and Warp (fortad.op.v1)" ON)
option(MILCA_OPERATIONS_TREE "Internal: this is the PIC tree of the operations" OFF)
mark_as_advanced(MILCA_OPERATIONS_TREE)
if(MILCA_OPERATIONS_TREE)
    set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()
# Release builds take the fastest code for the host: its vector units and the
# fast-math reassociation, except finite-math-only, which would remove the
# ieee_is_finite checks of folded maps and failed solves. The dependencies
# built here (FortFEM, FortNum, FortSparse) inherit the flags. Strict IEEE
# arithmetic is kept only where results rest on it: exact predicates, level
# geometry, certified bounds and the test oracles (see below).
option(MILCA_FAST "native vector units and fast math in Release builds" ON)
set(MILCA_ARCH native CACHE STRING "-march of Release builds, a common one where a build moves between hosts")
if(MILCA_FAST)
    set(milca_fast_flags "-march=${MILCA_ARCH} -fno-math-errno -fno-trapping-math -fno-signed-zeros -fassociative-math -freciprocal-math -ffp-contract=fast")
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        string(APPEND CMAKE_Fortran_FLAGS_RELEASE " ${milca_fast_flags} -fno-protect-parens")
    else()
        # LLVM Flang rejects the individual fast-math switches of gfortran.
        string(APPEND CMAKE_Fortran_FLAGS_RELEASE " -march=${MILCA_ARCH} -ffp-contract=fast")
    endif()
    string(APPEND CMAKE_C_FLAGS_RELEASE " ${milca_fast_flags}")
endif()

# gfortran < 13 mis-optimizes an allocatable left-hand side of `x = matmul(...)`
# at -O1 and above: the inlined matmul does not reallocate x and writes past
# the heap block (minimal reproducer: gfortran 12.2 -O2, valgrind). Calling the
# library matmul avoids it; newer compilers are not affected.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU"
   AND CMAKE_Fortran_COMPILER_VERSION VERSION_LESS 13)
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-finline-matmul-limit=0>)
endif()
include(CTest)
include(FetchContent)
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED ON)
# OpenMP is on by default; MILCA_ENABLE_OPENMP=OFF gives a serial build. The
# thread count and determinism mode are written to the application provenance.
option(MILCA_ENABLE_OPENMP "Build with OpenMP threading" ON)
if(MILCA_ENABLE_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS Fortran)
endif()
# Device data, computed references and timing records live outside the
# repository in a tree that mirrors it. Tests that need them are registered
# only when this directory is given.
set(MILCA_DATA_DIR "" CACHE PATH "External MILCA data directory")
set(milca_shield_torus_eqdsk "")
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/fixtures/shield_torus_a10.eqdsk")
    set(milca_shield_torus_eqdsk "${MILCA_DATA_DIR}/test/fixtures/shield_torus_a10.eqdsk")
endif()
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
include_directories(${CMAKE_Fortran_MODULE_DIRECTORY})
# Dependency pins: one source used by FetchContent and by result provenance.
set(MILCA_FORTPLOT_REVISION "e29495c91193ceca8a37ea22f443a68a30e103b9")
set(MILCA_FORTNUM_REVISION "1f16fbc2f83bc378ee783629b42e52181992c8a7")
set(MILCA_FORTIO_REVISION 26889d0c1b6c54c99e2d6d8e7f9f38c3e490c316)
set(MILCA_FORTOPT_REVISION "5472f26953e832a869834a6dc8a3ab8728cbc3a6")
set(FORTPLOT_BUILD_FORTARRAY_ADAPTER OFF CACHE BOOL "" FORCE)
FetchContent_Declare(fortplot
    GIT_REPOSITORY https://github.com/lazy-fortran/fortplot.git
    GIT_TAG ${MILCA_FORTPLOT_REVISION})
FetchContent_MakeAvailable(fortplot)
FetchContent_Declare(fortio
    GIT_REPOSITORY https://github.com/lazy-fortran/fortio.git
    GIT_TAG ${MILCA_FORTIO_REVISION})
FetchContent_MakeAvailable(fortio)
include(CheckFortranCompilerFlag)
check_fortran_compiler_flag("-ftrampoline-impl=heap" MILCA_HAVE_HEAP_TRAMPOLINES)
if(MILCA_HAVE_HEAP_TRAMPOLINES)
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-ftrampoline-impl=heap>)
endif()
# FortNum's Metal layer (macOS, -DFORTNUM_METAL=ON) compiles Objective-C, which
# must be enabled in this top directory, above every target that links it.
option(FORTNUM_METAL "Build the Apple Metal compute layer of FortNum (macOS)" OFF)
if(FORTNUM_METAL)
    enable_language(OBJC)
endif()
# Use the complete pinned numerical target, including precision modules needed
# by FortSparse. The compatibility layer names preserve MILCA's layer graph;
# FortNum owns module compilation, strict arithmetic and OpenMP settings.
set(FORTNUM_BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(FORTNUM_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
FetchContent_Declare(fortnum
    GIT_REPOSITORY https://github.com/lazy-fortran/fortnum.git
    GIT_TAG ${MILCA_FORTNUM_REVISION})
FetchContent_MakeAvailable(fortnum)
# FortOpt reuses the fortnum target above.
FetchContent_Declare(fortopt
    GIT_REPOSITORY https://github.com/lazy-fortran/fortopt.git
    GIT_TAG ${MILCA_FORTOPT_REVISION})
FetchContent_MakeAvailable(fortopt)
add_library(milca_intervals INTERFACE)
target_link_libraries(milca_intervals INTERFACE fortnum)
# The pinned FortNum target does not yet register its geometric ODE module.
# Retain this existing consumer leaf unchanged until its upstream CMake list
# includes it; every other numerical module comes from the complete target.
add_library(milca_ode
    ${fortnum_SOURCE_DIR}/src/ode/fortnum_ode_geometric.f90)
target_link_libraries(milca_ode PUBLIC fortnum)
# MAKEGRID coils reader with circuit groups (itpplasma/libneo#469) and the ten-column
# Boozer .bc reader (itpplasma/libneo#509) and the measurement of islands shared with
# TIAGO, from libneo main. Only these modules are compiled; libneo itself is not configured.
set(MILCA_LIBNEO_REVISION "bab283be225aa20b75fae0c957c07c6caf56f762")
# SOURCE_SUBDIR names a directory without CMakeLists.txt, so MakeAvailable only
# populates; unlike a direct FetchContent_Populate it honours dependency
# providers and FETCHCONTENT_SOURCE_DIR_LIBNEO in disconnected builds.
FetchContent_Declare(libneo
    GIT_REPOSITORY https://github.com/itpplasma/libneo.git
    GIT_TAG ${MILCA_LIBNEO_REVISION}
    SOURCE_SUBDIR milca-populate-only)
FetchContent_MakeAvailable(libneo)
add_library(milca_libneo_coils
    ${libneo_SOURCE_DIR}/src/field/biotsavart.f90
    ${libneo_SOURCE_DIR}/src/field/makegrid_coils.f90
    ${libneo_SOURCE_DIR}/src/field/bc_file.f90
    ${libneo_SOURCE_DIR}/src/island_measure.f90)
target_link_libraries(milca_libneo_coils PUBLIC fortnum)
# Generated derivative families retain the primal ABI even for constant partials.
# Unused primal arguments are intentional; keep other diagnostics enabled.
set_source_files_properties(src/generated/milca_leaves.f90
    src/generated/milca_vrmhd_leaves.f90
    src/generated/milca_vrmhd_section_leaves.f90
    src/generated/milca_pp_fusion_leaves.f90
    src/generated/milca_pp_fusion_eft_leaves.f90 PROPERTIES
    COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
# Layered libraries (ROADMAP "Build structure and fast development loop"):
# L0 milca_core; L1 milca_fem2d, milca_pairs; L2 model classes; `milca` is the
# umbrella. Each source names its layer; the milca_layering test checks the use
# graph against this partition.
include(cmake/milca_layers.cmake)

# Reduced edge-shell energy-balance density limit; keep in the continuum layer.
target_sources(milca_continuum PRIVATE src/continuum/edge_radiative_limit.f90)
add_executable(test_edge_radiative_limit test/test_edge_radiative_limit.f90)
target_link_libraries(test_edge_radiative_limit PRIVATE milca_continuum)
add_test(NAME edge_radiative_thermal_fold COMMAND test_edge_radiative_limit)
set_tests_properties(edge_radiative_thermal_fold PROPERTIES
    LABELS "continuum;fast" TIMEOUT 30)

target_sources(milca_mhd PRIVATE src/generated/milca_vrmhd_leaves.f90
    src/mhd/vrmhd_parameters.f90
    src/generated/milca_vrmhd_leaf_ids.f90
    src/generated/milca_vrmhd_dispatch.f90
    src/generated/milca_vrmhd_section_leaves.f90
    src/mhd/vrmhd_point.f90 src/mhd/vrmhd_section.f90
    src/mhd/vrmhd_boundary.f90 src/mhd/vrmhd_stationary.f90
    src/mhd/vrmhd_map.f90
    src/mhd/vrmhd_drive.f90 src/mhd/vrmhd_evolve.f90 src/mhd/vrmhd_fourier.f90
    src/mhd/vrmhd_fourier_nonlinear.f90 src/mhd/vrmhd_fourier_evolve.f90
    src/generated/milca_vrmhd_cylinder_leaves.f90 src/mhd/vrmhd_cylinder.f90
    src/mhd/shift_invert.f90 src/mhd/vrmhd_steady.f90 src/mhd/vrmhd_torus.f90 src/mhd/vrmhd_rotation.f90)
add_library(milca_vrmhd_wall_test STATIC test/support/vrmhd_wall_oracle.f90)
target_link_libraries(milca_vrmhd_wall_test PUBLIC milca_mhd)
add_library(milca_vrmhd_mms_test STATIC test/support/vrmhd_mms_leaves.f90)
target_link_libraries(milca_vrmhd_mms_test PUBLIC milca_mhd)
add_executable(test_vrmhd_mms test/test_vrmhd_mms.f90)
target_link_libraries(test_vrmhd_mms PRIVATE milca_vrmhd_mms_test)
add_executable(test_vrmhd_stationary test/test_vrmhd_stationary.f90)
target_link_libraries(test_vrmhd_stationary PRIVATE milca_vrmhd_mms_test milca_vrmhd_wall_test
    fortnum)
add_executable(test_vrmhd_gs test/test_vrmhd_gs.f90
    src/generated/milca_vrmhd_gs_leaves.f90)
target_link_libraries(test_vrmhd_gs PRIVATE milca_vrmhd_wall_test)
add_test(NAME vrmhd_gs_consistency COMMAND test_vrmhd_gs)
set_tests_properties(vrmhd_gs_consistency PROPERTIES LABELS rm2 PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
foreach(gate boundary derivatives harmonic gauge solve)
    add_test(NAME vrmhd_stationary_${gate} COMMAND test_vrmhd_stationary ${gate})
    set_tests_properties(vrmhd_stationary_${gate} PROPERTIES LABELS rm2
        PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
# Measured alone: 2 threads cost at most 15 % wall against 8.
set_tests_properties(vrmhd_stationary_gauge PROPERTIES
    TIMEOUT 1800
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=8")
set_tests_properties(vrmhd_stationary_solve PROPERTIES PROCESSORS 2
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_test(NAME vrmhd_section_manufactured_consistency COMMAND test_vrmhd_mms)
set_tests_properties(vrmhd_section_manufactured_consistency PROPERTIES LABELS rm2
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_library(milca_vrmhd_slab_test STATIC test/support/vrmhd_periodic_slab.f90)
target_link_libraries(milca_vrmhd_slab_test PUBLIC milca_mhd)
add_executable(test_vrmhd_evolve test/test_vrmhd_evolve.f90)
target_link_libraries(test_vrmhd_evolve PRIVATE milca_vrmhd_slab_test
    milca_spectrum_support)
foreach(gate energy decay waves steady refactor)
    add_test(NAME vrmhd_evolve_${gate} COMMAND test_vrmhd_evolve ${gate})
    set_tests_properties(vrmhd_evolve_${gate} PROPERTIES LABELS rm2-evolve
        PROCESSORS 8 TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(helical_evolution app/helical_evolution.f90)
target_link_libraries(helical_evolution PRIVATE milca_mhd)
add_executable(toroidal_evolution app/toroidal_evolution.f90)
target_link_libraries(toroidal_evolution PRIVATE milca_ideal_vmec)
add_executable(test_helical_evolution test/test_helical_evolution.f90)
foreach(gate linear saturation)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/helical-evolution/${gate})
    add_test(NAME helical_evolution_${gate} COMMAND test_helical_evolution
        $<TARGET_FILE:helical_evolution> ${gate}
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/helical-evolution/${gate})
    set_tests_properties(helical_evolution_${gate} PROPERTIES LABELS rm-b8 PROCESSORS 8 TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_toroidal_evolution test/test_toroidal_evolution.f90)
foreach(gate linear evolution)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/toroidal-evolution/${gate})
    add_test(NAME toroidal_evolution_${gate} COMMAND test_toroidal_evolution
        $<TARGET_FILE:toroidal_evolution> ${gate}
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/toroidal-evolution/${gate})
    set_tests_properties(toroidal_evolution_${gate} PROPERTIES LABELS rm-b8 PROCESSORS 8 TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1;OMP_STACKSIZE=512M")
endforeach()
add_executable(test_vrmhd_rotation test/test_vrmhd_rotation.f90)
target_link_libraries(test_vrmhd_rotation PRIVATE milca_mhd)
add_test(NAME vrmhd_rotation COMMAND test_vrmhd_rotation)
add_executable(test_vrmhd_cylinder test/test_vrmhd_cylinder.f90)
target_link_libraries(test_vrmhd_cylinder PRIVATE milca_mhd)
add_test(NAME vrmhd_cylinder_profiles COMMAND test_vrmhd_cylinder profiles)
add_test(NAME vrmhd_cylinder_stationary COMMAND test_vrmhd_cylinder stationary
    rings=12 degree=2 dtau=10 cluster=3 chi_ratio=1 beta_p=0.01 check=1)
add_test(NAME vrmhd_cylinder_linear COMMAND test_vrmhd_cylinder linear
    rings=24 degree=2 dtau=10 cluster=3 chi_ratio=1 check=1)
set_tests_properties(vrmhd_cylinder_profiles vrmhd_cylinder_stationary
    vrmhd_cylinder_linear PROPERTIES LABELS rm-b8 PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_executable(test_vrmhd_island test/test_vrmhd_island.f90
    test/support/vrmhd_island_leaves.f90)
target_link_libraries(test_vrmhd_island PRIVATE milca_vrmhd_slab_test)
foreach(family equal mixed)
    foreach(gate boundary equilibrium width ledger graded)
        add_test(NAME vrmhd_island_${gate}_${family}
            COMMAND test_vrmhd_island ${gate} ${family})
        set_tests_properties(vrmhd_island_${gate}_${family} PROPERTIES LABELS rm-b5
            PROCESSORS 4 TIMEOUT 300
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    endforeach()
endforeach()
add_test(NAME vrmhd_island_induction_mixed
    COMMAND test_vrmhd_island induction mixed 8 8)
set_tests_properties(vrmhd_island_induction_mixed PROPERTIES LABELS rm-b5
    PROCESSORS 4 TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME vrmhd_island_preconditioner COMMAND test_vrmhd_island preconditioner mixed)
set_tests_properties(vrmhd_island_preconditioner PROPERTIES LABELS rm-b5
    PROCESSORS 4 TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME vrmhd_island_decimal_steps
    COMMAND test_vrmhd_island probe mixed 4 4 0.01 0.1 8 0.01)
set_tests_properties(vrmhd_island_decimal_steps PROPERTIES LABELS rm-b5
    PROCESSORS 4 TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME vrmhd_island_graded_input COMMAND test_vrmhd_island
    width mixed 4 6 0.01 0.125 4 0.01 supernodal
    ${CMAKE_SOURCE_DIR}/test/fixtures/vrmhd_island/radial_mesh.nml)
set_tests_properties(vrmhd_island_graded_input PROPERTIES LABELS rm-b5
    PROCESSORS 4 TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_vrmhd_section test/test_vrmhd_section.f90)
target_link_libraries(test_vrmhd_section PRIVATE milca_mhd)
add_executable(test_vrmhd_energy test/test_vrmhd_energy.f90)
target_link_libraries(test_vrmhd_energy PRIVATE milca_vrmhd_wall_test)
add_test(NAME vrmhd_section_energy COMMAND test_vrmhd_energy)
set_tests_properties(vrmhd_section_energy PROPERTIES LABELS rm2
    TIMEOUT 60 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME vrmhd_section_mixed_derivatives COMMAND test_vrmhd_section mixed)
set_tests_properties(vrmhd_section_mixed_derivatives PROPERTIES LABELS rm2-mixed
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
foreach(degree 1 2)
    add_test(NAME vrmhd_section_mixed_energy_p${degree}
        COMMAND test_vrmhd_energy mixed${degree})
    add_test(NAME vrmhd_section_mixed_mms_p${degree}
        COMMAND test_vrmhd_mms mixed${degree})
    set_tests_properties(vrmhd_section_mixed_energy_p${degree}
        vrmhd_section_mixed_mms_p${degree} PROPERTIES LABELS rm2-mixed
        TIMEOUT 900 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
foreach(gate geometry derivatives volume closure)
    add_test(NAME vrmhd_section_${gate} COMMAND test_vrmhd_section ${gate})
    set_tests_properties(vrmhd_section_${gate} PROPERTIES LABELS rm2
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()
add_library(milca_vrmhd_mms_fourier_test STATIC
    test/support/vrmhd_mms_fourier_leaves.f90
    test/support/vrmhd_mms_nonlinear_leaves.f90)
target_link_libraries(milca_vrmhd_mms_fourier_test PUBLIC milca_mhd)
add_executable(test_vrmhd_map test/test_vrmhd_map.f90)
target_link_libraries(test_vrmhd_map PRIVATE milca_mhd)
add_test(NAME vrmhd_map COMMAND test_vrmhd_map)
set_tests_properties(vrmhd_map PROPERTIES LABELS rm3b TIMEOUT 30)
add_executable(test_vrmhd_fourier_nonlinear test/test_vrmhd_fourier_nonlinear.f90)
target_link_libraries(test_vrmhd_fourier_nonlinear PRIVATE milca_mhd)
foreach(gate coupling derivatives energy preconditioner mapped)
    add_test(NAME vrmhd_fourier_nonlinear_${gate}
        COMMAND test_vrmhd_fourier_nonlinear ${gate})
    set_tests_properties(vrmhd_fourier_nonlinear_${gate} PROPERTIES LABELS rm3b
        PROCESSORS 4 TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_vrmhd_harmonics test/test_vrmhd_harmonics.f90)
target_link_libraries(test_vrmhd_harmonics PRIVATE milca_vrmhd_mms_fourier_test
    milca_spectrum_support)
foreach(gate exactness reduction decoupling manufactured spectra accumulation)
    add_test(NAME vrmhd_harmonics_${gate} COMMAND test_vrmhd_harmonics ${gate})
    set_tests_properties(vrmhd_harmonics_${gate} PROPERTIES LABELS rm3
        PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
foreach(gate exactness reduction decoupling manufactured)
    add_test(NAME vrmhd_harmonics_mixed_${gate}
        COMMAND test_vrmhd_harmonics mixed_${gate})
    set_tests_properties(vrmhd_harmonics_mixed_${gate} PROPERTIES LABELS rm3-mixed
        PROCESSORS 4 TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_test(NAME vrmhd_harmonics_spectra_fine COMMAND test_vrmhd_harmonics spectra_fine)
set_tests_properties(vrmhd_harmonics_spectra_fine PROPERTIES PROCESSORS 2
    TIMEOUT 3600 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_test(NAME vrmhd_harmonics_helical COMMAND test_vrmhd_harmonics helical)
set_tests_properties(vrmhd_harmonics_helical PROPERTIES PROCESSORS 2 TIMEOUT 900
    LABELS rm3b ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
# Measured alone: 2 threads cost at most 15 % wall against 8 or 4.
set_tests_properties(vrmhd_harmonics_spectra vrmhd_harmonics_mixed_manufactured
    vrmhd_harmonics_mixed_decoupling PROPERTIES PROCESSORS 2
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
foreach(family equal mixed)
    add_test(NAME vrmhd_fourier_nonlinear_manufactured_${family}
        COMMAND test_vrmhd_harmonics nonlinear_${family})
    set_tests_properties(vrmhd_fourier_nonlinear_manufactured_${family} PROPERTIES
        PROCESSORS 4 TIMEOUT 900 LABELS rm3b
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
foreach(family equal mixed)
    add_test(NAME vrmhd_helical_nonlinear_manufactured_${family}
        COMMAND test_vrmhd_harmonics helical_nonlinear_${family})
    set_tests_properties(vrmhd_helical_nonlinear_manufactured_${family} PROPERTIES
        PROCESSORS 4 TIMEOUT 900 LABELS rm3b
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_vrmhd_leaves test/test_vrmhd_leaves.f90
    test/support/vrmhd_leaf_dispatch.f90)
target_link_libraries(test_vrmhd_leaves PRIVATE milca_mhd)
foreach(gate derivatives physics energy covariance)
    add_test(NAME vrmhd_${gate} COMMAND test_vrmhd_leaves ${gate})
    set_tests_properties(vrmhd_${gate} PROPERTIES LABELS rm1)
endforeach()
target_sources(milca_core PRIVATE src/generated/milca_leaves.f90 src/core/laboratory.f90
    src/core/sort_keys.f90 src/core/fourier_batch.f90 src/core/real_identity.f90 src/core/power_ledger.f90
    src/generated/milca_species_leaves.f90 src/core/species.f90)
target_sources(milca_pairs PRIVATE src/generated/milca_coulomb_leaves.f90 src/pairs/ewald.f90
    src/generated/milca_ocp_leaves.f90 src/pairs/near_encounter.f90 src/pairs/pme.f90
    src/pairs/nbody.f90 src/generated/milca_interaction_leaves.f90
    src/pairs/interaction_laboratory.f90)
target_sources(milca_classical PRIVATE src/classical/ocp.f90 src/classical/pair_correlation.f90
    src/generated/milca_cloud_leaves.f90 src/classical/microscopic_cloud.f90)
target_sources(milca_continuum PRIVATE src/continuum/vlasov_response.f90 src/continuum/gk_slab.f90
    src/continuum/gk_slab_em.f90 src/continuum/gk_slab_pic.f90
    src/continuum/gk_slab_pic_metal.f90
    src/continuum/gk_flux_tube.f90 src/continuum/gk_eik.f90 src/continuum/gk_line.f90 src/continuum/gk_line_gradient.f90 src/continuum/gk_miller.f90
    src/continuum/gk_turbulent_flux.f90
    src/generated/milca_gk_line_leaves.f90 src/generated/milca_gk_tube_leaves.f90 src/generated/milca_gk_tube_batch.f90 src/continuum/gk_tube_step.f90 src/continuum/gk_tube_nonlinear.f90
    src/continuum/gk_tube_gradient.f90 src/continuum/gk_tube_modes.f90 src/continuum/gk_tube_species.f90 src/continuum/gk_tube_gpu.f90
    src/continuum/gk_dougherty.f90 src/continuum/gk_tube_moments.f90
    src/continuum/ou_susceptibility.f90 src/continuum/kinetic_layer_cylinder.f90
    src/continuum/kinetic_layer_window.f90 src/continuum/kinetic_layer_delta.f90
    src/continuum/kinetic_layer_torque.f90 src/continuum/kinetic_layer_match.f90
    src/generated/milca_toroidal_momentum_leaves.f90 src/continuum/toroidal_momentum.f90
    src/generated/milca_poisson_leaves.f90 src/continuum/poisson_laboratory.f90
    src/generated/milca_fp_leaves.f90 src/continuum/fp_laboratory.f90
    src/generated/milca_fp_relaxation_leaves.f90 src/continuum/fp_relaxation.f90
    src/generated/milca_dk_pitch_leaves.f90 src/continuum/dk_pitch.f90
    src/generated/milca_dk_mono_leaves.f90 src/continuum/dk_mono.f90
    src/generated/milca_dk_hp_leaves.f90 src/continuum/dk_hp.f90
    src/continuum/dk_hp_energy.f90
    src/generated/milca_dk_ntv_leaves.f90 src/continuum/dk_ntv.f90
    src/continuum/dk_surface_gpu.f90 src/continuum/dk_surface.f90 src/continuum/dk_moment.f90
    src/continuum/dk_surface_adjoint.f90 src/continuum/dk_moment_gradient.f90
    src/continuum/dk_surface_gradient.f90 src/continuum/dk_ripple.f90
    src/generated/milca_dk_island_leaves.f90 src/continuum/anderson.f90 src/continuum/dk_island.f90
    src/generated/milca_dk_ambipolar_leaves.f90 src/continuum/dk_ambipolar.f90
    src/generated/milca_dk_collop_leaves.f90 src/continuum/dk_collop.f90
    src/continuum/edge_wall_slab.f90 src/continuum/edge_line_kinetic.f90
    src/continuum/edge_wall_mc.f90
    src/generated/milca_edge_torus_orbit_leaves.f90 src/continuum/edge_wall_torus.f90
    src/continuum/edge_wall_3d.f90
    src/generated/milca_thermal_screening_leaves.f90 src/continuum/screening_moments.f90
    src/generated/milca_transport_leaves.f90 src/continuum/transport_laboratory.f90
    src/continuum/transport_certificate.f90 src/continuum/transport_sampling.f90
    src/generated/milca_streaming_leaves.f90 src/continuum/streaming_comparison.f90
    src/continuum/streaming_particle_density.f90
    src/generated/milca_streaming_moments_leaves.f90 src/continuum/streaming_moments.f90
    src/generated/milca_debye_sphere_leaves.f90 src/continuum/debye_sphere_reference.f90
    src/generated/milca_slab_oscillation_leaves.f90 src/continuum/slab_oscillation.f90
    src/generated/milca_shielding_dynamics_leaves.f90 src/continuum/shielding_dynamics.f90
    src/generated/milca_homma_leaves.f90 src/continuum/rosenbluth_reference.f90)
# Relativistic collision operator, shared by the continuum and the MHD layer.
target_sources(milca_core PRIVATE src/generated/milca_beliaev_budker_leaves.f90
    src/core/beliaev_budker.f90)
set_source_files_properties(
    src/generated/milca_species_leaves.f90 src/generated/milca_coulomb_leaves.f90
    src/generated/milca_ocp_leaves.f90
    src/generated/milca_poisson_leaves.f90 src/generated/milca_fp_leaves.f90
    src/generated/milca_transport_leaves.f90 src/generated/milca_streaming_leaves.f90
    src/generated/milca_streaming_moments_leaves.f90
    src/generated/milca_debye_sphere_leaves.f90
    src/generated/milca_slab_oscillation_leaves.f90
    src/generated/milca_shielding_dynamics_leaves.f90
    src/generated/milca_interaction_leaves.f90
    src/generated/milca_cloud_leaves.f90 src/generated/milca_homma_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
foreach(quantum_family fermi_gas quantum_fock quantum_evolution quantum_correlations
        quantum_reference_gallery classical_pair jellium_cell)
    set(family_layer milca_quantum)
    if(quantum_family STREQUAL "classical_pair")
        set(family_layer milca_classical)
    endif()
    string(REPLACE "milca_" "" family_directory "${family_layer}")
    target_sources(${family_layer} PRIVATE
        src/generated/milca_${quantum_family}_leaves.f90
        src/${family_directory}/${quantum_family}.f90)
    set_source_files_properties(src/generated/milca_${quantum_family}_leaves.f90
        PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
endforeach()
# BLAS and LAPACK under their standard names come from FortNum
# (fortnum_lapack77), so no system library is needed.
target_sources(milca_pairs PRIVATE src/generated/milca_coulomb_encounter_leaves.f90
    src/pairs/radial_dvr.f90)
target_sources(milca_quantum PRIVATE src/generated/milca_pp_fusion_leaves.f90
    src/quantum/pp_fusion.f90
    src/generated/milca_pp_fusion_eft_leaves.f90 src/quantum/pp_fusion_eft.f90
    src/quantum/coulomb_encounter.f90 src/quantum/coulomb_kepler.f90)
set_source_files_properties(src/generated/milca_coulomb_encounter_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
target_link_libraries(milca_core PUBLIC fortnum_lapack77)
# FortFEM main (block_csc assembly, Hiptmair-Xu, circulant BEM with per-harmonic
# Steklov form #144, exact FEEC tables, split stretched BEM fans #145,
# second-kind Nedelec edges #148, exact moment gradients #149 and the
# boundary trace projection #152, the toroidal period #154 and its tensor
# forms #160, factored anisotropic apply, the spline de Rham complex #254
# with rooted trees #255, parametric mass matrices #256, the tree for one
# t-node #259, PCG projections #261, sparse mode coupling #262, stellarator
# symmetry #263 #265 and polar quadrature at point singularities #267, on
# block sides and vertices #268, the KKT Newton with inertia and the
# parameter continuation #288, the toroidal Nystrom operators #176-#178,
# their toroidal-mode reduction #180, its exact shape derivatives #182 and
# its transposed solve #183, kernels from FortSym main #184 and the
# expression-valued facade #185, batched shape-derivative directions #186,
# period derivative in the shape tangents #187, polar geometry cached #188,
# second shape derivatives and transposed shape products #189).
set(MILCA_FORTFEM_REVISION "ec09a2a98bc21d8d575a141a02bb572361e9b17f")
FetchContent_Declare(fortfem
    GIT_REPOSITORY https://github.com/lazy-fortran/fortfem.git
    GIT_TAG ${MILCA_FORTFEM_REVISION})
FetchContent_GetProperties(fortfem)
if(NOT fortfem_POPULATED)
    FetchContent_Populate(fortfem)
endif()
# fortfem sources compiled here include their generated kernels by file name.
include_directories(${fortfem_SOURCE_DIR}/src/generated)
# Narrow, unchanged upstream geometry/meshing slice; no private FEM geometry.
file(GLOB MILCA_TRIANGLE_SOURCES CONFIGURE_DEPENDS
    ${fortfem_SOURCE_DIR}/src/triangle_compat/*.f90)
add_library(milca_spatial ${MILCA_TRIANGLE_SOURCES}
    ${fortfem_SOURCE_DIR}/src/utils/kinds.f90
    ${fortfem_SOURCE_DIR}/src/assembly/element_to_csr.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/delaunay_types.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/robust_predicates.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/geometric_predicates.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/point_location.f90
    ${fortfem_SOURCE_DIR}/src/basis/basis_p1_2d.f90
    ${fortfem_SOURCE_DIR}/src/basis/basis_p2_2d.f90
    ${fortfem_SOURCE_DIR}/src/geometry/geometry_jet_2d.f90
    ${fortfem_SOURCE_DIR}/src/elements/tetra_piola_maps.f90
    ${fortfem_SOURCE_DIR}/src/quadrature/gauss_quadrature_2d.f90
    ${fortfem_SOURCE_DIR}/src/quadrature/triangle_duffy_quadrature.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_reference_scalar_intervals.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_triangle_level_geometry.f90
    ${fortfem_SOURCE_DIR}/src/quadrature/triangle_level_quadrature.f90
    ${fortfem_SOURCE_DIR}/src/bem/axisymmetric_gs_kernel.f90
    ${fortfem_SOURCE_DIR}/src/bem/axisymmetric_gs_boundary_operators_2d.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_gs_single_layer_shape_products.f90
    ${fortfem_SOURCE_DIR}/src/bem/axisymmetric_gs_single_layer_shape_2d.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_toroidal_nystrom_products.f90
    ${fortfem_SOURCE_DIR}/src/bem/toroidal_nystrom_laplace.f90
    ${fortfem_SOURCE_DIR}/src/bem/laplace_galerkin_3d.f90
    ${fortfem_SOURCE_DIR}/src/estimators/bem_residual_energy.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_nurbs_geometry_products.f90
    ${fortfem_SOURCE_DIR}/src/elements/bspline_feec.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/tensor_line_tables.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_interval_bernstein_jets.f90
    ${fortfem_SOURCE_DIR}/src/elements/interval_bernstein_jets.f90
    ${fortfem_SOURCE_DIR}/src/elements/multipatch_dof_graph.f90
    ${fortfem_SOURCE_DIR}/src/elements/spline_extraction_1d.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_layout.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_c1.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_space.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/gll_line.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_eval.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_harmonic_disc_products.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/harmonic_disc.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_energy.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_xpoint.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_separatrix.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_thb.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/curve_chart.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_toroidal.f90
    ${fortfem_SOURCE_DIR}/src/discretisation/spline_derham.f90)
target_link_libraries(milca_spatial PUBLIC milca_ode milca_intervals milca_field)
# Field layer: what a client needs to evaluate a MILCA field at physical points
# (charts, triangle bases). FortNum only.
target_sources(milca_field PRIVATE
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_reference_basis_products.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_lagrange_product_jets.f90
    src/generated/milca_segment_leaves.f90 src/fem2d/triangle_basis.f90
    src/generated/milca_equilibrium_core_leaves.f90
    src/generated/milca_curve_chart_leaves.f90
    src/equilibrium/equilibrium_chart.f90)
# The upstream BEM assembly (panel-pair colouring) is threaded with OpenMP.
if(MILCA_ENABLE_OPENMP)
    target_link_libraries(milca_spatial PUBLIC OpenMP::OpenMP_Fortran)
endif()
# The compensated sums of the assembly vanish under reassociation.
set_source_files_properties(src/mhd/vrmhd_fourier.f90
    PROPERTIES COMPILE_OPTIONS "-fno-fast-math;-fno-associative-math;-fprotect-parens")
set_source_files_properties(
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_reference_scalar_intervals.f90
    PROPERTIES COMPILE_OPTIONS "-fno-fast-math;-ffp-contract=off")
target_sources(milca_fem2d PRIVATE src/fem2d/gs_load_batch.f90
    src/fem2d/gs_timers.f90 src/fem2d/gs_options.f90 src/fem2d/gs_csr.f90)
target_sources(milca_equilibrium PRIVATE src/equilibrium/gs_symmetry.f90
    src/generated/milca_gs_symmetry_leaves.f90
    src/generated/milca_grad_shafranov_leaves.f90
    src/generated/milca_grad_shafranov_batch.f90 src/equilibrium/grad_shafranov.f90)
if(MILCA_ENABLE_OPENMP)
    target_link_libraries(milca_core PUBLIC OpenMP::OpenMP_Fortran)
endif()
add_library(milca_gs_reference_test STATIC
    test/generated/milca_gs_reference_error_leaves.f90
    test/support/gs_reference_error.f90)
target_link_libraries(milca_gs_reference_test PUBLIC milca)
target_compile_options(milca_gs_reference_test PRIVATE -fno-fast-math -ffp-contract=off)
target_sources(milca_equilibrium PRIVATE src/generated/milca_gs_coarea_leaves.f90 src/equilibrium/gs_coarea.f90)
target_sources(milca_equilibrium PRIVATE src/generated/milca_boozer_file_leaves.f90
    src/equilibrium/boozer_file.f90 src/generated/milca_boozer_orbit_leaves.f90
    src/equilibrium/boozer_orbit.f90)
target_sources(milca_equilibrium PRIVATE src/generated/milca_gs_inverse_leaves.f90
    src/equilibrium/gs_inverse.f90 src/equilibrium/gs_prescribed_q.f90)
set_source_files_properties(src/generated/milca_gs_inverse_leaves.f90
    src/generated/milca_gs_coarea_leaves.f90
    src/generated/milca_boozer_file_leaves.f90
    src/generated/milca_dk_pitch_leaves.f90
    src/generated/milca_dk_mono_leaves.f90
    src/generated/milca_dk_ambipolar_leaves.f90
    src/generated/milca_dk_hp_leaves.f90
    src/generated/milca_dk_ntv_leaves.f90
    src/generated/milca_dk_collop_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
set_source_files_properties(src/generated/milca_grad_shafranov_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
target_link_libraries(milca_fem2d PUBLIC milca_spatial)
add_executable(test_real_identity test/test_real_identity.f90)
target_link_libraries(test_real_identity PRIVATE milca)
add_test(NAME real_value_identity_edge_cases COMMAND test_real_identity)
target_sources(milca_core PRIVATE src/core/newton_certificate.f90 src/core/plasma_closures.f90
    src/generated/milca_plasma_closure_leaves.f90)
add_executable(test_plasma_closures test/test_plasma_closures.f90)
target_link_libraries(test_plasma_closures PRIVATE milca_core)
add_test(NAME plasma_closures COMMAND test_plasma_closures)
milca_test_labels(plasma_closures fast CLASSES core TARGETS test_plasma_closures)
# Edge species, mass-action reaction ledgers, rate tables and surface tags
# (docs/edge-physics.md).
target_sources(milca_core PRIVATE src/edge/species.f90 src/edge/reactions.f90
    src/edge/rate_table.f90 src/edge/surfaces.f90
    src/generated/milca_edge_background_leaves.f90 src/edge/background.f90
    src/edge/background_wall.f90
    src/generated/milca_edge_atomic_leaves.f90 src/generated/milca_edge_impurity_leaves.f90
    src/edge/atomic_data.f90
    src/edge/atomic_fits.f90 src/edge/atomic_readers.f90 src/edge/charge_state.f90
    src/edge/impurity_background.f90 src/edge/impurity_surface.f90
    src/edge/impurity_mc.f90 src/edge/impurity_balance.f90)
# Heat balance along the line with radiation (docs/divertor-detachment.md).
target_sources(milca_core PRIVATE src/generated/milca_divertor_detachment_leaves.f90
    src/edge/cooling_rate.f90 src/edge/divertor_detachment.f90)
# Divertor geometry layer (docs/edge-divertor.md).
target_sources(milca_core PRIVATE src/generated/milca_edge_divertor_leaves.f90
    src/generated/milca_cerfon_freidberg_leaves.f90 src/edge/field.f90 src/edge/solovev.f90
    src/edge/targets.f90 src/edge/fieldline.f90 src/edge/background_3d.f90
    src/edge/grid_field.f90 src/edge/plates.f90 src/generated/milca_edge_loop_leaves.f90
    src/edge/divertor_coils.f90 src/edge/obj_mesh.f90 src/edge/orbit.f90
    src/edge/cells.f90 src/edge/test_collisions.f90 src/edge/plasma_mc.f90)
# Transport in three dimensions from the axis to the wall (docs/transport-3d.md).
target_sources(milca_core PRIVATE src/generated/milca_edge_transport_leaves.f90
    src/edge/field_aligned_mesh.f90 src/edge/aligned_mesh.f90)
target_sources(milca_continuum PRIVATE src/edge/field_aligned_solver.f90
    src/edge/state_file.f90 src/edge/heat_3d.f90
    src/edge/atoms_3d.f90 src/edge/atoms_kinetic_3d.f90 src/edge/flow_3d.f90
    src/edge/transport_profiles.f90 src/edge/edge_probes.f90
    src/edge/charge_states_3d.f90 src/edge/impurity_line.f90 src/edge/line_heat.f90
    src/generated/milca_landau_ring_leaves.f90 src/edge/ion_line.f90)
add_library(edge_cells_grid STATIC EXCLUDE_FROM_ALL test/edge_cells_grid.f90)
target_link_libraries(edge_cells_grid PRIVATE milca_core)
add_executable(test_heat_3d test/test_heat_3d.f90)
target_link_libraries(test_heat_3d PRIVATE edge_cells_grid milca_continuum milca_mhd)
foreach(check conservation exchange_place derivative two_point line order aligned aligned_drift cells_file pollution island walk radius boxes loads
        coupled refactor between_grids flute sonic potential sheath conductivity spreading diamagnetic closed_surface rotation response drift drift_wall surface_steps drift_sheath viscosity wall_viscosity charge_states charge_drifts limits density_choices fast_ions low_collisionality mixture impurity_radius closure
        ripple atoms atom_line atoms_kinetic detachment cold_node inner_surface inner_drift)
    add_test(NAME heat_3d_${check} COMMAND test_heat_3d ${check})
    set_tests_properties(heat_3d_${check} PROPERTIES PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4")
endforeach()
set_source_files_properties(src/generated/milca_edge_background_leaves.f90
    src/generated/milca_divertor_detachment_leaves.f90
    src/generated/milca_edge_atomic_leaves.f90 src/generated/milca_edge_impurity_leaves.f90
    src/generated/milca_edge_divertor_leaves.f90
    src/generated/milca_cerfon_freidberg_leaves.f90 src/generated/milca_edge_loop_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
foreach(edge_test edge_reactions edge_rate_table edge_surfaces edge_background
        edge_atomic_fits edge_atomic_readers divertor_detachment)
    add_executable(test_${edge_test} test/test_${edge_test}.f90)
    target_link_libraries(test_${edge_test} PRIVATE milca_core)
    add_test(NAME ${edge_test} COMMAND test_${edge_test})
endforeach()
# Trace-impurity transport (docs/edge-impurities.md): one check per test.
add_executable(test_edge_impurity test/test_edge_impurity.f90)
target_link_libraries(test_edge_impurity PRIVATE milca_core)
foreach(check coefficients sputtering parallel kinetic retention leakage perp return charge wall
        prompt)
    add_test(NAME edge_impurity_${check} COMMAND test_edge_impurity ${check})
    set_tests_properties(edge_impurity_${check} PROPERTIES PROCESSORS 8
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
# Continuum solution of the charge states on a field line (docs/edge-impurities.md).
add_executable(test_edge_impurity_line test/test_edge_impurity_line.f90)
target_link_libraries(test_edge_impurity_line PRIVATE milca_continuum)
foreach(check balance chain mirror)
    add_test(NAME edge_impurity_line_${check} COMMAND test_edge_impurity_line ${check})
    set_tests_properties(edge_impurity_line_${check} PROPERTIES PROCESSORS 8
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
# Particle cases of plasma-edge, cases/particles.
add_executable(benchmark_line_cases EXCLUDE_FROM_ALL benchmarks/edge-particles/line_cases.f90)
target_link_libraries(benchmark_line_cases PRIVATE milca_continuum)
add_executable(benchmark_orbit_cases EXCLUDE_FROM_ALL benchmarks/edge-particles/orbit_cases.f90)
target_link_libraries(benchmark_orbit_cases PRIVATE milca_mhd)
# Atomic-data tiers (docs/edge-physics.md): the fetched default data
# (tools/fetch_atomic_data.sh, MILCA_ATOMIC_DATA_DIR) and a user-supplied
# directory (MILCA_ATOMIC_DATA_USER); each test skips when its data is absent.
add_executable(test_edge_charge_state test/test_edge_charge_state.f90)
target_link_libraries(test_edge_charge_state PRIVATE milca_core)
foreach(check two_level three_level coronal_limit tangent carbon)
    add_test(NAME edge_charge_state_${check} COMMAND test_edge_charge_state ${check})
endforeach()
foreach(edge_test edge_atomic_default edge_atomic_user edge_charge_state_default)
    add_executable(test_${edge_test} test/test_${edge_test}.f90)
    target_link_libraries(test_${edge_test} PRIVATE milca_core)
    add_test(NAME ${edge_test} COMMAND test_${edge_test})
    set_tests_properties(${edge_test} PROPERTIES SKIP_RETURN_CODE 77)
endforeach()
option(MILCA_FETCH_ATOMIC_DATA
    "Fetch the open default atomic data set (about 0.5 GB download) at configure time" OFF)
if(MILCA_FETCH_ATOMIC_DATA)
    execute_process(COMMAND ${CMAKE_SOURCE_DIR}/tools/fetch_atomic_data.sh
        RESULT_VARIABLE milca_atomic_fetch_result)
    if(NOT milca_atomic_fetch_result EQUAL 0)
        message(FATAL_ERROR "tools/fetch_atomic_data.sh failed")
    endif()
endif()
add_executable(test_resonant_surface_certificate test/test_resonant_surface_certificate.f90)
target_link_libraries(test_resonant_surface_certificate PRIVATE milca)
add_test(NAME resonant_surface_certificate COMMAND test_resonant_surface_certificate)
add_executable(test_gs_mirror_mesh test/test_gs_mirror_mesh.f90)
target_link_libraries(test_gs_mirror_mesh PRIVATE milca)
add_test(NAME gs_mirror_mesh COMMAND test_gs_mirror_mesh)
set_tests_properties(gs_mirror_mesh PROPERTIES TIMEOUT 60 PROCESSORS 1
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_executable(test_grad_shafranov test/test_grad_shafranov.f90)
target_link_libraries(test_grad_shafranov PRIVATE milca)
add_test(NAME grad_shafranov_analytic_and_derivative_oracles
    COMMAND test_grad_shafranov)
add_executable(test_gs_profile_quadrature test/test_gs_profile_quadrature.f90)
target_link_libraries(test_gs_profile_quadrature PRIVATE milca)
add_test(NAME grad_shafranov_profile_cut_quadrature_oracles
    COMMAND test_gs_profile_quadrature)
add_executable(test_gs_profile_domain test/test_gs_profile_domain.f90)
target_link_libraries(test_gs_profile_domain PRIVATE milca)
foreach(domain valid zero negative nan)
    add_test(NAME grad_shafranov_profile_mu0_${domain}
        COMMAND test_gs_profile_domain ${domain})
    add_test(NAME grad_shafranov_p2_profile_mu0_${domain}
        COMMAND test_gs_profile_domain ${domain} 2)
endforeach()
# Production sparse factorizations use project-owned FortSparse CPU factors.
# The opt-in fixed-source GS prototype requests its native FP64 SPD CUDA path.
option(MILCA_ENABLE_CUDA_GS_SOLVE "Build experimental host-staged CUDA GS solve" OFF)
if(MILCA_ENABLE_CUDA_GS_SOLVE)
    if(NOT CMAKE_CUDA_ARCHITECTURES)
        message(FATAL_ERROR "CUDA GS prototype requires explicit CMAKE_CUDA_ARCHITECTURES")
    endif()
    enable_language(CUDA)
    set(FORTSPARSE_ENABLE_NATIVE_CUDA ON CACHE BOOL "" FORCE)
endif()
set(MILCA_FORTSPARSE_REVISION "7ee1611bc8f69edd829425fa1778fef6390a4172")
set(FORTSPARSE_ENABLE_SUPERLU OFF CACHE BOOL "" FORCE)
set(FORTSPARSE_ENABLE_UMFPACK_IPC OFF CACHE BOOL "" FORCE)
set(FORTSPARSE_ENABLE_MUMPS OFF CACHE BOOL "" FORCE)
set(FORTSPARSE_BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(FORTSPARSE_INSTALL_HELPER OFF CACHE BOOL "" FORCE)
if(NOT TARGET fortsparse)
    FetchContent_Declare(fortsparse
        GIT_REPOSITORY https://github.com/lazy-fortran/fortsparse.git
        GIT_TAG ${MILCA_FORTSPARSE_REVISION}
        GIT_SHALLOW FALSE)
    FetchContent_MakeAvailable(fortsparse)
endif()
get_target_property(_milca_sparse_definitions fortsparse COMPILE_DEFINITIONS)
foreach(_external FORTSPARSE_HAVE_SUPERLU FORTSPARSE_HAVE_MUMPS)
    if(_external IN_LIST _milca_sparse_definitions)
        message(FATAL_ERROR "MILCA native-only build received an external "
            "sparse backend: ${_external}")
    endif()
endforeach()
if(MILCA_ENABLE_OPENMP)
    target_link_libraries(fortsparse PRIVATE OpenMP::OpenMP_Fortran)
endif()
add_library(milca_sparse_direct
    ${fortfem_SOURCE_DIR}/src/topology/tree_cotree_gauge.f90
    ${fortfem_SOURCE_DIR}/src/solvers/fortfem_sparse_direct.f90
    ${fortfem_SOURCE_DIR}/src/solvers/constrained_newton.f90
    ${fortfem_SOURCE_DIR}/src/solvers/parameter_continuation.f90)
# FortFEM's spline THB and projections solve with the fortsparse PCG.
target_link_libraries(milca_spatial PUBLIC fortsparse)
target_link_libraries(milca_sparse_direct PUBLIC milca_spatial fortsparse)
target_link_libraries(milca_fem2d PUBLIC milca_sparse_direct)
# The local-theta NTV kernel factors its (theta, l) system with FortSparse.
target_link_libraries(milca_continuum PUBLIC fortsparse)
target_sources(milca_fem2d PRIVATE src/fem2d/gs_direct.f90)
message(STATUS "MILCA sparse direct backend: native FortSparse CPU")
target_sources(milca_equilibrium PRIVATE src/equilibrium/gs_coils.f90 src/equilibrium/gs_coupling.f90
    src/equilibrium/gs_free_boundary.f90 src/equilibrium/gs_coil_inverse.f90
    src/equilibrium/gs_free_current.f90 src/equilibrium/gs_spline.f90
    src/equilibrium/gs_spline_current.f90
    src/equilibrium/eulerian_vacuum.f90
    src/generated/milca_eulerian_clebsch_leaves.f90
    src/equilibrium/eulerian_clebsch.f90
    src/equilibrium/gauge_moments.f90
    src/generated/milca_flux_map_leaves.f90 src/equilibrium/flux_map.f90
    src/equilibrium/flux_map_3d.f90 src/equilibrium/flux_map_force.f90)
target_sources(milca_equilibrium PRIVATE src/equilibrium/equilibrium_harness.f90)
add_executable(test_equilibrium_harness test/test_equilibrium_harness.f90)
target_link_libraries(test_equilibrium_harness PRIVATE milca)
add_test(NAME equilibrium_d8_registry_contract COMMAND test_equilibrium_harness)
target_sources(milca_mhd PRIVATE src/generated/milca_ideal_map_leaves.f90
    src/generated/milca_spline_fourier_leaves.f90 src/generated/milca_hot_pressure_leaves.f90
    src/mhd/hot_pressure.f90 src/mhd/spline_fourier_map.f90
    src/mhd/spline_fourier_surfaces.f90 src/mhd/spline_fourier_sensitivity.f90
    src/mhd/spline_fourier_edge.f90
    src/mhd/spline_fourier_flux_map.f90 src/generated/milca_sf_vacuum_leaves.f90
    src/mhd/spline_fourier_free_boundary.f90 src/mhd/spline_fourier_trust.f90
    src/mhd/spline_fourier_relaxed.f90
    src/mhd/flux_surface_boundary.f90
    src/generated/milca_mrx_beltrami_leaves.f90 src/mhd/mrx_beltrami.f90 src/mhd/mrx_equilibrium.f90
    src/mhd/mrx_coils.f90 src/mhd/mrx_exterior.f90 src/mhd/mrx_island.f90
    src/generated/milca_toroidal_profile_leaves.f90
    src/generated/milca_winslow_seed_leaves.f90 src/mhd/winslow_seed.f90 src/mhd/toroidal_profile.f90
    src/mhd/spline_fourier_start.f90
    src/mhd/spline_fourier_smooth.f90
    src/mhd/nested_solver.f90
    src/mhd/refinement_band.f90
    src/mhd/nested_error.f90
    src/mhd/flux_map_error.f90
    src/mhd/nested_current.f90
    src/mhd/nested_operation.f90
    src/mhd/map_spectrum.f90
    src/generated/milca_bootstrap_leaves.f90
    src/mhd/bootstrap_current.f90 src/edge/core_closure.f90
    src/mhd/current_diffusion.f90
    src/generated/milca_profile_transport_leaves.f90
    src/mhd/profile_geometry.f90 src/mhd/profile_transport.f90 src/mhd/itg_lines.f90
    src/mhd/profile_evolution.f90 src/mhd/profile_limit.f90
    src/generated/milca_current_quench_leaves.f90
    src/mhd/runaway_rates.f90
    src/mhd/runaway_kinetics.f90
    src/mhd/current_quench.f90
    src/generated/milca_vertical_stability_leaves.f90
    src/mhd/vertical_stability.f90
    src/mhd/vertical_transform.f90
    src/mhd/nested_seed_input.f90)
set_source_files_properties(src/generated/milca_ideal_map_leaves.f90
    src/generated/milca_mrx_beltrami_leaves.f90
    src/generated/milca_profile_transport_leaves.f90
    src/generated/milca_current_quench_leaves.f90
    src/generated/milca_vertical_stability_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
# Spline-Fourier map (docs/spline-fourier-map.md) against GVEC sub-steps.
add_executable(test_spline_fourier_map test/test_spline_fourier_map.f90)
target_link_libraries(test_spline_fourier_map PRIVATE milca)
add_test(NAME spline_fourier_map_derivatives COMMAND test_spline_fourier_map)
set_tests_properties(spline_fourier_map_derivatives PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_map_derivatives fast CLASSES mhd
    TARGETS test_spline_fourier_map)
# Jumps of iota and pressure (docs/current-sheet-equilibrium.md) against the screw pinch.
add_library(milca_pinch_test STATIC test/support/pinch_with_jump.f90
    test/support/pinch_with_shell.f90)
add_executable(test_spline_fourier_interface test/test_spline_fourier_interface.f90)
target_link_libraries(test_spline_fourier_interface PRIVATE milca milca_pinch_test)
add_test(NAME spline_fourier_interface COMMAND test_spline_fourier_interface)
set_tests_properties(spline_fourier_interface PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_interface fast CLASSES mhd
    TARGETS test_spline_fourier_interface)
# Resonant perturbation of a pinch with a jump of iota against its linear equations.
add_executable(test_spline_fourier_shielding test/test_spline_fourier_shielding.f90)
target_link_libraries(test_spline_fourier_shielding PRIVATE milca milca_pinch_test)
add_test(NAME spline_fourier_shielding COMMAND test_spline_fourier_shielding)
set_tests_properties(spline_fourier_shielding PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_shielding fast CLASSES mhd
    TARGETS test_spline_fourier_shielding)
# Relaxed region around a resonance (docs/current-sheet-equilibrium.md#relaxed-region).
add_executable(test_spline_fourier_relaxed test/test_spline_fourier_relaxed.f90)
target_link_libraries(test_spline_fourier_relaxed PRIVATE milca milca_pinch_test)
add_test(NAME spline_fourier_relaxed COMMAND test_spline_fourier_relaxed)
set_tests_properties(spline_fourier_relaxed PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_relaxed fast CLASSES mhd
    TARGETS test_spline_fourier_relaxed)
# Error bands of coarse equilibria against far finer ones (docs/spline-fourier-map.md#error-bands).
add_executable(test_nested_error test/test_nested_error.f90)
target_link_libraries(test_nested_error PRIVATE milca)
add_test(NAME nested_error COMMAND test_nested_error)
set_tests_properties(nested_error PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(nested_error fast CLASSES mhd TARGETS test_nested_error)
# Sections normal to a closed curve against cylindrical coordinates
# (docs/spline-fourier-map.md#sections-normal-to-a-curve).
add_executable(test_spline_fourier_curve test/test_spline_fourier_curve.f90)
target_link_libraries(test_spline_fourier_curve PRIVATE milca)
add_test(NAME spline_fourier_curve COMMAND test_spline_fourier_curve)
set_tests_properties(spline_fourier_curve PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_curve fast CLASSES mhd
    TARGETS test_spline_fourier_curve)
# Harmonic start map of sections star-shaped about no point
# (docs/spline-fourier-map.md#derivation): a synthetic crescent and the public
# ARIES-CS-like deck n3are (simsopt tests/test_files) pass the fold check.
add_executable(test_spline_fourier_start test/test_spline_fourier_start.f90)
target_link_libraries(test_spline_fourier_start PRIVATE milca milca_importers)
add_test(NAME spline_fourier_start COMMAND test_spline_fourier_start
    ${CMAKE_SOURCE_DIR}/test/data/spline-fourier-start/input.n3are_R7.75B5.7_lowres)
set_tests_properties(spline_fourier_start PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_start fast CLASSES mhd
    TARGETS test_spline_fourier_start)
# A known saddle (docs/spline-fourier-map.md#unstable-decks): the minimiser
# reports no minimum, the smooth solve returns the axisymmetric
# equilibrium with the inertia of the dense reduced Hessian.
add_executable(test_spline_fourier_saddle test/test_spline_fourier_saddle.f90)
target_link_libraries(test_spline_fourier_saddle PRIVATE milca)
add_test(NAME spline_fourier_saddle COMMAND test_spline_fourier_saddle)
set_tests_properties(spline_fourier_saddle PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_saddle fast CLASSES mhd
    TARGETS test_spline_fourier_saddle)
# Relaxed region of the MRxMHD lane (docs/equilibrium-mrxmhd.md, gate M1).
add_executable(test_mrx_beltrami test/test_mrx_beltrami.f90)
target_link_libraries(test_mrx_beltrami PRIVATE milca)
add_test(NAME mrx_beltrami_exact_field COMMAND test_mrx_beltrami)
set_tests_properties(mrx_beltrami_exact_field PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(mrx_beltrami_exact_field fast CLASSES mhd TARGETS test_mrx_beltrami)
add_executable(test_mrx_equilibrium test/test_mrx_equilibrium.f90)
target_link_libraries(test_mrx_equilibrium PRIVATE milca)
add_test(NAME mrx_equilibrium_two_regions COMMAND test_mrx_equilibrium)
set_tests_properties(mrx_equilibrium_two_regions PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(mrx_equilibrium_two_regions fast CLASSES mhd TARGETS test_mrx_equilibrium)

add_executable(test_mrx_stability test/test_mrx_stability.f90)
target_link_libraries(test_mrx_stability PRIVATE milca)
add_test(NAME mrx_stability COMMAND test_mrx_stability)
milca_test_labels(mrx_stability fast CLASSES mhd TARGETS test_mrx_stability)

add_executable(test_mrx_traced_start test/test_mrx_traced_start.f90)
target_link_libraries(test_mrx_traced_start PRIVATE milca)
add_test(NAME mrx_traced_start COMMAND test_mrx_traced_start)
milca_test_labels(mrx_traced_start fast CLASSES mhd TARGETS test_mrx_traced_start)
add_executable(test_mrx_island test/test_mrx_island.f90)
target_link_libraries(test_mrx_island PRIVATE milca)
add_test(NAME mrx_island_width COMMAND test_mrx_island)
milca_test_labels(mrx_island_width fast CLASSES mhd TARGETS test_mrx_island)
# Boundary and coils of the precise QA case, downloaded from simsopt and
# converted by benchmarks/nn1_qa/qa_data.py.
find_package(Python3 COMPONENTS Interpreter REQUIRED)
set(qa_public ${CMAKE_CURRENT_BINARY_DIR}/configurations)
set(qa_dir ${CMAKE_CURRENT_BINARY_DIR}/nn1_qa)
file(MAKE_DIRECTORY ${qa_dir})
add_test(NAME nn1_qa_fetch COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/configurations/fetch.py --dest ${qa_public} precise-qa)
add_test(NAME nn1_qa_data COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nn1_qa/qa_data.py
    ${qa_public}/precise-qa/input.LandremanPaul2021_QA
    ${qa_public}/precise-qa/biot_savart_opt.json ${qa_dir})
set_tests_properties(nn1_qa_fetch PROPERTIES FIXTURES_SETUP nn1_qa_public)
set_tests_properties(nn1_qa_data PROPERTIES
    FIXTURES_REQUIRED nn1_qa_public FIXTURES_SETUP nn1_qa_data)
milca_test_labels(nn1_qa_fetch fast CLASSES mhd)
milca_test_labels(nn1_qa_data fast CLASSES mhd)
add_executable(test_mrx_free_boundary test/test_mrx_free_boundary.f90)
target_link_libraries(test_mrx_free_boundary PRIVATE milca)
add_test(NAME mrx_free_boundary_qa_vacuum
    COMMAND test_mrx_free_boundary ${qa_dir})
set_tests_properties(mrx_free_boundary_qa_vacuum PROPERTIES
    FIXTURES_REQUIRED nn1_qa_data
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(mrx_free_boundary_qa_vacuum slow CLASSES mhd TARGETS test_mrx_free_boundary)
add_test(NAME mrx_free_boundary_qa_x2
    COMMAND test_mrx_free_boundary ${qa_dir} x2)
set_tests_properties(mrx_free_boundary_qa_x2 PROPERTIES
    FIXTURES_REQUIRED nn1_qa_data
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=8" PROCESSORS 8)
milca_test_labels(mrx_free_boundary_qa_x2 slow CLASSES mhd TARGETS test_mrx_free_boundary)
# X2 exterior of the plasma boundary (docs/equilibrium-mrxmhd.md (10)-(13)).
add_executable(test_mrx_exterior test/test_mrx_exterior.f90)
target_link_libraries(test_mrx_exterior PRIVATE milca)
add_test(NAME mrx_exterior_exact_field COMMAND test_mrx_exterior)
set_tests_properties(mrx_exterior_exact_field PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(mrx_exterior_exact_field fast CLASSES mhd TARGETS test_mrx_exterior)
add_test(NAME mrx_beltrami_qa_biot_savart
    COMMAND test_mrx_beltrami ${qa_dir})
set_tests_properties(mrx_beltrami_qa_biot_savart PROPERTIES
    FIXTURES_REQUIRED nn1_qa_data
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(mrx_beltrami_qa_biot_savart slow CLASSES mhd TARGETS test_mrx_beltrami)
# The direct flux map on the spline-Fourier basis (docs/flux-map.md,
# "Spline-Fourier basis").
add_executable(test_spline_fourier_flux_map test/test_spline_fourier_flux_map.f90)
target_link_libraries(test_spline_fourier_flux_map PRIVATE milca)
add_test(NAME spline_fourier_flux_map COMMAND test_spline_fourier_flux_map)
set_tests_properties(spline_fourier_flux_map PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_flux_map fast CLASSES mhd
    TARGETS test_spline_fourier_flux_map)
# Free boundary of the spline-Fourier map (docs/spline-fourier-map.md).
add_executable(test_spline_fourier_free_boundary test/test_spline_fourier_free_boundary.f90)
target_link_libraries(test_spline_fourier_free_boundary PRIVATE milca)
add_test(NAME spline_fourier_free_boundary_exterior COMMAND test_spline_fourier_free_boundary)
add_executable(test_sf_direct_field test/test_sf_direct_field.f90)
target_link_libraries(test_sf_direct_field PRIVATE milca)
add_test(NAME sf_direct_field_derivatives COMMAND test_sf_direct_field)
milca_test_labels(sf_direct_field_derivatives fast CLASSES mhd TARGETS test_sf_direct_field)
add_executable(test_flux_surface_boundary test/test_flux_surface_boundary.f90)
target_link_libraries(test_flux_surface_boundary PRIVATE milca)
add_test(NAME flux_surface_boundary_exact_field COMMAND test_flux_surface_boundary)
set_tests_properties(spline_fourier_free_boundary_exterior PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(spline_fourier_free_boundary_exterior fast CLASSES mhd
    TARGETS test_spline_fourier_free_boundary)
milca_test_labels(flux_surface_boundary_exact_field fast CLASSES mhd
    TARGETS test_flux_surface_boundary)
add_executable(test_spline_fourier_gvec test/test_spline_fourier_gvec.f90)
target_link_libraries(test_spline_fourier_gvec PRIVATE milca)
foreach(case tokamak rotating_ellipse qa)
    add_test(NAME spline_fourier_gvec_${case} COMMAND test_spline_fourier_gvec
        ${CMAKE_SOURCE_DIR}/test/data/gvec-match/${case})
    set_tests_properties(spline_fourier_gvec_${case} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(spline_fourier_gvec_${case} fast CLASSES mhd
        TARGETS test_spline_fourier_gvec)
endforeach()
# N4: 3D free boundary of the map lane (Gamma_c shell, per-n exterior).
target_sources(milca_mhd PRIVATE src/mhd/inertia_newton.f90)
set_source_files_properties(
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
target_sources(milca_equilibrium PRIVATE
    src/generated/milca_nested_oracle_leaves.f90 src/equilibrium/nested_oracles.f90)
set_source_files_properties(src/generated/milca_nested_oracle_leaves.f90 PROPERTIES
    COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
if(MILCA_ENABLE_OPENMP)
    add_executable(benchmark_nested_oracles test/benchmark_nested_oracles.f90)
    target_link_libraries(benchmark_nested_oracles PRIVATE milca OpenMP::OpenMP_Fortran)
    add_test(NAME equilibrium_nested_oracle_batch COMMAND benchmark_nested_oracles 1024)
    set_tests_properties(equilibrium_nested_oracle_batch PROPERTIES PROCESSORS 8)
endif()
add_executable(benchmark_exterior EXCLUDE_FROM_ALL benchmarks/exterior-solvers/exterior.f90)
target_link_libraries(benchmark_exterior PRIVATE milca_mhd milca_io)
add_executable(benchmark_nested_reference EXCLUDE_FROM_ALL benchmarks/nested/compare.f90)
target_link_libraries(benchmark_nested_reference PRIVATE milca_equilibrium)
add_executable(test_nested_boundary_input test/test_nested_boundary_input.f90)
target_link_libraries(test_nested_boundary_input PRIVATE milca)
foreach(family 1 2)
    if(family EQUAL 1)
        set(nested_config issan-integer)
    else()
        set(nested_config issan-sheared)
    endif()
    add_test(NAME equilibrium_nested_boundary_input_${family} COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:nested_oracle_export>
        -DCHECK=$<TARGET_FILE:test_nested_boundary_input> -DFAMILY=${family}
        -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-oracles/${nested_config}.nml
        -DWORK=${CMAKE_BINARY_DIR}/nested-export-${family}
        -P ${CMAKE_SOURCE_DIR}/test/check_nested_oracle_export.cmake)
    set_tests_properties(equilibrium_nested_boundary_input_${family} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
endforeach()
add_executable(test_nested_oracles test/test_nested_oracles.f90)
target_link_libraries(test_nested_oracles PRIVATE milca)
add_test(NAME equilibrium_nested_exact_oracles COMMAND test_nested_oracles)
set_tests_properties(equilibrium_nested_exact_oracles PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4" PROCESSORS 4)
add_executable(test_nested_seed_input test/test_nested_seed_input.f90)
target_link_libraries(test_nested_seed_input PRIVATE milca)
add_executable(test_toroidal_profile_hermite test/test_toroidal_profile_hermite.f90)
target_link_libraries(test_toroidal_profile_hermite PRIVATE milca)
# Exact three-dimensional equilibria with pressure, the last one without
# stellarator symmetry.
add_executable(test_spline_fourier_exact test/test_spline_fourier_exact.f90)
target_link_libraries(test_spline_fourier_exact PRIVATE milca)
foreach(case landreman sheared issan)
    add_test(NAME spline_fourier_exact_${case} COMMAND test_spline_fourier_exact ${case})
    set_tests_properties(spline_fourier_exact_${case} PROPERTIES PROCESSORS 4 TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(spline_fourier_exact_${case} fast CLASSES mhd TARGETS test_spline_fourier_exact)
endforeach()
add_executable(test_spline_fourier_adiabatic test/test_spline_fourier_adiabatic.f90)
target_link_libraries(test_spline_fourier_adiabatic PRIVATE milca)
add_test(NAME spline_fourier_adiabatic COMMAND test_spline_fourier_adiabatic)
set_tests_properties(spline_fourier_adiabatic PROPERTIES PROCESSORS 4 TIMEOUT 120
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(spline_fourier_adiabatic fast CLASSES mhd TARGETS test_spline_fourier_adiabatic)
add_test(NAME toroidal_profile_hermite COMMAND test_toroidal_profile_hermite)
add_test(NAME nested_seed_input COMMAND test_nested_seed_input)
set_tests_properties(nested_seed_input PROPERTIES PROCESSORS 4 TIMEOUT 120
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# gs_coupling and gs_free_boundary threads come from the project-wide MILCA_ENABLE_OPENMP option.
add_executable(test_gs_coils test/test_gs_coils.f90)
target_link_libraries(test_gs_coils PRIVATE milca)
add_test(NAME gs_coils_independent_oracles COMMAND test_gs_coils)
add_executable(test_gs_freegs test/test_gs_freegs.f90)
target_link_libraries(test_gs_freegs PRIVATE milca_equilibrium)
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/benchmarks/freegs/reference.dat")
    add_test(NAME gs_free_boundary_freegs_public_parity
        COMMAND test_gs_freegs ${MILCA_DATA_DIR}/benchmarks/freegs
            ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/freegs/coils.dat)
    set_tests_properties(gs_free_boundary_freegs_public_parity PROPERTIES
        TIMEOUT 60 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endif()
add_library(milca_gs_coupling_test STATIC test/support/gs_coupling_fixture.f90)
target_link_libraries(milca_gs_coupling_test PUBLIC milca)
foreach(coupling_test vacuum fixed_current structure)
    add_executable(test_gs_coupling_${coupling_test} test/test_gs_coupling_${coupling_test}.f90)
    target_link_libraries(test_gs_coupling_${coupling_test} PRIVATE milca_gs_coupling_test)
endforeach()
add_test(NAME gs_coupling_t1_vacuum_coil_flux COMMAND test_gs_coupling_vacuum)
set_tests_properties(gs_coupling_t1_vacuum_coil_flux PROPERTIES TIMEOUT 900)
add_test(NAME gs_coupling_t2_fixed_current_cubature COMMAND test_gs_coupling_fixed_current)
set_tests_properties(gs_coupling_t2_fixed_current_cubature PROPERTIES TIMEOUT 900)
add_test(NAME gs_coupling_structure_symmetry_energy COMMAND test_gs_coupling_structure)
set_tests_properties(gs_coupling_structure_symmetry_energy PROPERTIES TIMEOUT 900)
add_executable(test_gs_steklov_cache test/test_gs_steklov_cache.f90)
target_link_libraries(test_gs_steklov_cache PRIVATE milca)
add_test(NAME gs_steklov_cache_relabelled_curve COMMAND test_gs_steklov_cache)
add_executable(test_gs_fb_interface test/test_gs_fb_interface.f90)
target_link_libraries(test_gs_fb_interface PRIVATE milca)
add_test(NAME gs_free_boundary_interface_flow_quadrature COMMAND test_gs_fb_interface)
add_library(milca_gs_fb_test STATIC test/support/gs_fb_fixture.f90)
target_link_libraries(milca_gs_fb_test PUBLIC milca_gs_coupling_test)
add_executable(test_gs_fb_jacobian test/test_gs_fb_jacobian.f90)
target_link_libraries(test_gs_fb_jacobian PRIVATE milca_gs_fb_test)
add_test(NAME gs_free_boundary_t7_jacobian_finite_differences COMMAND test_gs_fb_jacobian)
add_test(NAME gs_free_boundary_t7_native_lu COMMAND test_gs_fb_jacobian)
set_tests_properties(gs_free_boundary_t7_native_lu PROPERTIES
    TIMEOUT 600 PROCESSORS 2
    ENVIRONMENT "MILCA_FB_SOLVER=lu;OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
set_tests_properties(gs_free_boundary_t7_jacobian_finite_differences PROPERTIES TIMEOUT 900)
add_executable(test_gs_fb_law_tangent test/test_gs_fb_law_tangent.f90)
target_link_libraries(test_gs_fb_law_tangent PRIVATE milca_gs_fb_test)
add_test(NAME gs_free_boundary_law_tangent_finite_differences COMMAND test_gs_fb_law_tangent)
add_executable(test_gs_free_current test/test_gs_free_current.f90)
target_link_libraries(test_gs_free_current PRIVATE milca)
add_test(NAME gs_free_current_contour_integrals COMMAND test_gs_free_current)
add_executable(test_gs_spline test/test_gs_spline.f90)
target_link_libraries(test_gs_spline PRIVATE milca)
add_test(NAME gs_spline_solovev_rate COMMAND test_gs_spline)
add_executable(test_gs_spline_free test/test_gs_spline_free.f90)
target_link_libraries(test_gs_spline_free PRIVATE milca)
add_test(NAME gs_spline_free_boundary_coupling COMMAND test_gs_spline_free)
add_executable(test_vacuum_torus_3d test/test_vacuum_torus_3d.f90)
target_link_libraries(test_vacuum_torus_3d PRIVATE milca)
add_test(NAME vacuum_torus_3d_gate_g1 COMMAND test_vacuum_torus_3d)
add_library(milca_eulerian_test STATIC test/eulerian_solovev_fields.f90
    test/support/solovev_doublet.f90 test/support/landreman_sections.f90
    test/support/spline_geometry.f90 test/support/flux_map_sections.f90
    test/support/flux_map_vmec.f90)
target_link_libraries(milca_eulerian_test PUBLIC milca milca_importers)
add_executable(test_eulerian_solovev_labels test/test_eulerian_solovev_labels.f90)
target_link_libraries(test_eulerian_solovev_labels PRIVATE milca_eulerian_test)
add_test(NAME eulerian_solovev_labels_gate_g2a COMMAND test_eulerian_solovev_labels)
add_test(NAME eulerian_solovev_nonlinear_labels_gate_g2a
    COMMAND test_eulerian_solovev_labels nonlinear)
add_executable(test_eulerian_clebsch_fit test/test_eulerian_clebsch_fit.f90)
target_link_libraries(test_eulerian_clebsch_fit PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_fit_gate_e0 COMMAND test_eulerian_clebsch_fit)
add_test(NAME eulerian_clebsch_fit_nonlinear_gate_e0
    COMMAND test_eulerian_clebsch_fit nonlinear)
add_executable(test_eulerian_clebsch_newton test/test_eulerian_clebsch_newton.f90)
target_link_libraries(test_eulerian_clebsch_newton PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_newton_gate_e1 COMMAND test_eulerian_clebsch_newton)
# gate F1 (docs/flux-map.md): Cartesian flux map, axisymmetric
add_executable(test_gauge_moments test/test_gauge_moments.f90)
target_link_libraries(test_gauge_moments PRIVATE milca_equilibrium)
add_test(NAME gauge_moments_rigid_motions COMMAND test_gauge_moments)
add_executable(test_flux_map_axisym test/test_flux_map_axisym.f90)
target_link_libraries(test_flux_map_axisym PRIVATE milca_eulerian_test)
add_test(NAME flux_map_axisym_gate_f1 COMMAND test_flux_map_axisym)
add_executable(test_flux_map_3d test/test_flux_map_3d.f90)
target_link_libraries(test_flux_map_3d PRIVATE milca_eulerian_test)
add_test(NAME flux_map_3d_gate_f2a COMMAND test_flux_map_3d solovev)
add_test(NAME flux_map_3d_axisymmetric_gate_f2a COMMAND test_flux_map_3d solovev 3 1)
add_test(NAME flux_map_3d_gate_f2b COMMAND test_flux_map_3d landreman)
add_executable(test_flux_map_force test/test_flux_map_force.f90)
target_link_libraries(test_flux_map_force PRIVATE milca_eulerian_test)
add_test(NAME flux_map_force_balance COMMAND test_flux_map_force)
add_executable(test_flux_map_qa test/test_flux_map_qa.f90)
target_link_libraries(test_flux_map_qa PRIVATE milca_eulerian_test milca_importers)
add_test(NAME flux_map_benchmark_wall_toroidal_interpolation COMMAND test_flux_map_qa
    "${CMAKE_SOURCE_DIR}/benchmarks/flux-map-standard/li383/input.li383-iota" unused wall)
set_tests_properties(flux_map_benchmark_wall_toroidal_interpolation PROPERTIES TIMEOUT 20)
add_test(NAME flux_map_benchmark_integer_deck_field COMMAND ${CMAKE_COMMAND}
    -DDECKGEN=$<TARGET_FILE:test_spline_fourier_exact> -DFLUX_MAP=$<TARGET_FILE:test_flux_map_qa>
    -DWORK=${CMAKE_BINARY_DIR}/flux-map-integer-deck
    -P ${CMAKE_SOURCE_DIR}/test/check_flux_map_integer_deck.cmake)
set_tests_properties(flux_map_benchmark_integer_deck_field PROPERTIES TIMEOUT 60 LABELS fast
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
add_executable(test_label_angle_forms test/test_label_angle_forms.f90)
target_link_libraries(test_label_angle_forms PRIVATE milca_eulerian_test)
add_executable(test_label_ale_doublet_clebsch test/test_label_ale_doublet_clebsch.f90)
target_link_libraries(test_label_ale_doublet_clebsch PRIVATE milca_eulerian_test)
add_test(NAME label_ale_doublet_clebsch_gate_e2 COMMAND test_label_ale_doublet_clebsch)
add_executable(test_eulerian_clebsch_3d test/test_eulerian_clebsch_3d.f90)
target_link_libraries(test_eulerian_clebsch_3d PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_3d_gate_e3 COMMAND test_eulerian_clebsch_3d)
add_executable(test_label_e5_unaligned test/test_label_e5_unaligned.f90)
target_link_libraries(test_label_e5_unaligned PRIVATE milca_eulerian_test)
add_test(NAME label_e5_unaligned_gate_e5u COMMAND test_label_e5_unaligned)
add_executable(test_eulerian_clebsch_doublet_fit test/test_eulerian_clebsch_doublet_fit.f90)
target_link_libraries(test_eulerian_clebsch_doublet_fit PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_doublet_fit_gate_e2a COMMAND test_eulerian_clebsch_doublet_fit)
add_test(NAME eulerian_clebsch_doublet_fit_circular_gate_e2a
    COMMAND test_eulerian_clebsch_doublet_fit circular)
add_executable(test_eulerian_clebsch_doublet_aligned test/test_eulerian_clebsch_doublet_aligned.f90)
target_link_libraries(test_eulerian_clebsch_doublet_aligned PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_doublet_aligned_gate_e2b COMMAND test_eulerian_clebsch_doublet_aligned)
add_executable(test_eulerian_clebsch_landreman test/test_eulerian_clebsch_landreman.f90)
target_link_libraries(test_eulerian_clebsch_landreman PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_landreman_gate_e4a COMMAND test_eulerian_clebsch_landreman)
add_executable(test_eulerian_clebsch_landreman_newton test/test_eulerian_clebsch_landreman_newton.f90)
target_link_libraries(test_eulerian_clebsch_landreman_newton PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_landreman_newton_gate_e4 COMMAND test_eulerian_clebsch_landreman_newton)
add_executable(test_eulerian_clebsch_free_boundary test/test_eulerian_clebsch_free_boundary.f90)
target_link_libraries(test_eulerian_clebsch_free_boundary PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_free_boundary_gate_e6a COMMAND test_eulerian_clebsch_free_boundary)
add_executable(test_eulerian_clebsch_free_boundary_3d test/test_eulerian_clebsch_free_boundary_3d.f90)
target_link_libraries(test_eulerian_clebsch_free_boundary_3d PRIVATE milca_eulerian_test)
add_test(NAME eulerian_clebsch_free_boundary_3d_gate_e6b COMMAND test_eulerian_clebsch_free_boundary_3d)
add_test(NAME eulerian_clebsch_free_boundary_3d_exterior
    COMMAND test_eulerian_clebsch_free_boundary_3d 3 7 4 0.01 no exterior)
add_executable(test_gs_fb_manufactured test/test_gs_fb_manufactured.f90)
target_link_libraries(test_gs_fb_manufactured PRIVATE milca_gs_fb_test)
add_library(milca_gs_ci_test STATIC test/support/gs_ci_fixture.f90)
target_link_libraries(milca_gs_ci_test PUBLIC milca_gs_fb_test)
add_executable(test_gs_coil_inverse test/test_gs_coil_inverse.f90)
target_link_libraries(test_gs_coil_inverse PRIVATE milca_gs_ci_test)
add_test(NAME gs_coil_inverse_t6_twin COMMAND test_gs_coil_inverse)
set_tests_properties(gs_coil_inverse_t6_twin PROPERTIES TIMEOUT 1800)
add_executable(test_gs_fb_refit test/test_gs_fb_refit.f90)
target_link_libraries(test_gs_fb_refit PRIVATE milca_gs_fb_test)
add_test(NAME gs_free_boundary_p8_refit_loop COMMAND test_gs_fb_refit)
set_tests_properties(gs_free_boundary_p8_refit_loop PROPERTIES TIMEOUT 1800)
add_executable(test_gs_fb_greens test/test_gs_fb_greens.f90)
target_link_libraries(test_gs_fb_greens PRIVATE milca_gs_fb_test)
if(OpenMP_Fortran_FOUND)
    target_compile_options(test_gs_fb_greens PRIVATE ${OpenMP_Fortran_FLAGS})
endif()
add_test(NAME gs_free_boundary_t4_green_function_cross_check COMMAND test_gs_fb_greens)
set_tests_properties(gs_free_boundary_t4_green_function_cross_check PROPERTIES TIMEOUT 1800)
add_test(NAME gs_free_boundary_t3_manufactured_newton COMMAND test_gs_fb_manufactured)
foreach(start reference rp rm zp zm el)
    add_test(NAME equilibrium_d8_psi_offset_${start}
        COMMAND test_gs_fb_manufactured offset ${start})
    set_tests_properties(equilibrium_d8_psi_offset_${start} PROPERTIES
        TIMEOUT 600 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
set_tests_properties(gs_free_boundary_t3_manufactured_newton PROPERTIES TIMEOUT 1800)
add_executable(test_gs_coupled_majorant test/test_gs_coupled_majorant.f90)
target_link_libraries(test_gs_coupled_majorant PRIVATE milca_gs_fb_test)
add_test(NAME gs_free_boundary_p10_coupled_majorant COMMAND test_gs_coupled_majorant)
set_tests_properties(gs_free_boundary_p10_coupled_majorant PROPERTIES TIMEOUT 1800)
add_test(NAME gs_free_boundary_equilibrated_quick
    COMMAND test_gs_coupled_majorant quick)
set_tests_properties(gs_free_boundary_equilibrated_quick PROPERTIES TIMEOUT 60
    PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_bem_residual test/test_gs_bem_residual.f90)
target_link_libraries(test_gs_bem_residual PRIVATE milca_equilibrium)
add_test(NAME gs_bem_single_layer_reference_residual COMMAND test_gs_bem_residual)
set_tests_properties(gs_bem_single_layer_reference_residual PROPERTIES TIMEOUT 30
    PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_fb_large_aspect test/test_gs_fb_large_aspect.f90)
target_link_libraries(test_gs_fb_large_aspect PRIVATE milca)
add_test(NAME gs_free_boundary_t5_large_aspect_shafranov COMMAND test_gs_fb_large_aspect)
set_tests_properties(gs_free_boundary_t5_large_aspect_shafranov PROPERTIES TIMEOUT 1800)
target_sources(milca_fem2d PRIVATE src/fem2d/curved_triangle.f90)
target_sources(milca_equilibrium PRIVATE src/equilibrium/gs_majorant.f90 src/equilibrium/gs_profile_law.f90 src/equilibrium/gs_nonlinear.f90
    src/equilibrium/gs_equilibrated.f90 src/generated/milca_gs_error_leaves.f90)
target_sources(milca_equilibrium PRIVATE src/equilibrium/gs_quadrature_budget.f90)
set_source_files_properties(
    src/equilibrium/gs_quadrature_budget.f90
    src/equilibrium/gs_error_control.f90
    src/generated/milca_gs_error_leaves.f90
    src/generated/milca_grad_shafranov_leaves.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_verified_rt0_products.f90
    ${fortfem_SOURCE_DIR}/src/estimators/verified_rt0_majorant.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_verified_bernstein_products.f90
    ${fortfem_SOURCE_DIR}/src/estimators/verified_bernstein_majorant.f90
    PROPERTIES COMPILE_OPTIONS "-fno-fast-math;-ffp-contract=off")
add_executable(test_gs_checked_majorant test/test_gs_checked_majorant.f90)
target_link_libraries(test_gs_checked_majorant PRIVATE milca_equilibrium)
add_test(NAME grad_shafranov_checked_bdm_majorant COMMAND test_gs_checked_majorant)
set_tests_properties(grad_shafranov_checked_bdm_majorant PROPERTIES
    TIMEOUT 30 PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2")
add_executable(test_gs_checked_source_remainder test/test_gs_checked_source_remainder.f90)
target_link_libraries(test_gs_checked_source_remainder PRIVATE milca_equilibrium)
target_compile_options(test_gs_checked_source_remainder PRIVATE
    -fno-fast-math -ffp-contract=off)
add_test(NAME grad_shafranov_checked_source_remainder
    COMMAND test_gs_checked_source_remainder)
set_tests_properties(grad_shafranov_checked_source_remainder PROPERTIES
    TIMEOUT 30 PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_test(NAME grad_shafranov_checked_source_study
    COMMAND test_gs_checked_source_remainder study)
set_tests_properties(grad_shafranov_checked_source_study PROPERTIES
    TIMEOUT 300 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
set_property(SOURCE src/generated/milca_gs_error_leaves.f90 APPEND PROPERTY
    COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_gs_error_leaves test/test_gs_error_leaves.f90)
target_link_libraries(test_gs_error_leaves PRIVATE milca_equilibrium)
add_test(NAME grad_shafranov_error_leaf_oracles COMMAND test_gs_error_leaves)
set_tests_properties(grad_shafranov_error_leaf_oracles PROPERTIES TIMEOUT 20)
target_sources(milca_equilibrium PRIVATE src/equilibrium/gs_error_control.f90)
add_executable(test_gs_error_control test/test_gs_error_control.f90)
target_link_libraries(test_gs_error_control PRIVATE milca)
add_test(NAME gs_fixed_stability_and_linear_goal COMMAND test_gs_error_control)
add_executable(test_gs_verified_stability test/test_gs_verified_stability.f90)
target_link_libraries(test_gs_verified_stability PRIVATE milca_equilibrium)
add_test(NAME gs_verified_nonlinear_coercivity COMMAND test_gs_verified_stability)
set_tests_properties(gs_verified_nonlinear_coercivity PROPERTIES
    TIMEOUT 30 PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
set_tests_properties(gs_fixed_stability_and_linear_goal PROPERTIES
    TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_equilibrated_majorant test/test_gs_equilibrated_majorant.f90)
target_link_libraries(test_gs_equilibrated_majorant PRIVATE milca)
add_test(NAME grad_shafranov_equilibrated_flux_majorant
    COMMAND test_gs_equilibrated_majorant)
set_tests_properties(grad_shafranov_equilibrated_flux_majorant PROPERTIES
    TIMEOUT 600 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gs_p2 test/test_gs_p2.f90)
target_link_libraries(test_gs_p2 PRIVATE milca)
add_test(NAME grad_shafranov_p2_physical_oracles COMMAND test_gs_p2)
add_executable(test_gs_p2_gauge test/test_gs_p2_gauge.f90)
target_link_libraries(test_gs_p2_gauge PRIVATE milca)
add_test(NAME grad_shafranov_p2_gauge_oracles COMMAND test_gs_p2_gauge)
add_executable(test_gs_p2_refinement test/test_gs_p2_refinement.f90)
target_link_libraries(test_gs_p2_refinement PRIVATE milca)
add_test(NAME grad_shafranov_p2_polynomial_refinement COMMAND test_gs_p2_refinement)
set_tests_properties(grad_shafranov_p2_polynomial_refinement PROPERTIES
    FIXTURES_SETUP gs_p2_solovev_export)
add_executable(test_boozer_file test/test_boozer_file.f90)
target_link_libraries(test_boozer_file PRIVATE milca)
# NEO-2 (e932b64c) on libneo's public tok02 file at s = 0.50781: iota,
# diota/ds, <|grad s|> [1/cm] and <B^2> = avbhat2*bmod0^2 [T^2].
add_test(NAME equilibrium_boozer_file_geometry COMMAND test_boozer_file
    ${libneo_SOURCE_DIR}/python/tests/circ.bc 0.50781 0.76312999999999
    -0.5561487528261847 0.031219209564037516 3.9494899)
milca_test_labels(equilibrium_boozer_file_geometry fast CLASSES equilibrium
    TARGETS test_boozer_file)
# Shear-Alfven continuum on Boozer surfaces (docs/alfven.md).
target_sources(milca_equilibrium PRIVATE src/generated/milca_alfven_continuum_leaves.f90
    src/mhd/alfven_continuum.f90 src/mhd/alfven_global.f90)
add_executable(test_alfven_continuum test/test_alfven_continuum.f90)
target_link_libraries(test_alfven_continuum PRIVATE milca)
add_test(NAME alfven_continuum_cylinder COMMAND test_alfven_continuum)
milca_test_labels(alfven_continuum_cylinder fast CLASSES mhd TARGETS test_alfven_continuum)
add_executable(test_alfven_global test/test_alfven_global.f90)
target_link_libraries(test_alfven_global PRIVATE milca)
# Shift-invert against the dense pencil on libneo's public tok02 file (circ.bc).
add_test(NAME alfven_global_modes COMMAND test_alfven_global
    ${libneo_SOURCE_DIR}/python/tests/circ.bc)
milca_test_labels(alfven_global_modes fast CLASSES mhd TARGETS test_alfven_global)
add_executable(gk_tube_eik app/gk_tube_eik.f90)
target_link_libraries(gk_tube_eik PRIVATE milca)
add_executable(gk_tube_turb app/gk_tube_turb.f90)
target_link_libraries(gk_tube_turb PRIVATE milca)
add_executable(gk_tube_plasma app/gk_tube_plasma.f90)
target_link_libraries(gk_tube_plasma PRIVATE milca)
add_library(island_heat_case STATIC app/island_heat_case.f90)
target_link_libraries(island_heat_case PUBLIC milca)
add_executable(island_heat app/island_heat.f90)
target_link_libraries(island_heat PRIVATE island_heat_case)
add_executable(island_pressure app/island_pressure.f90)
target_link_libraries(island_pressure PRIVATE island_heat_case)
add_executable(alfven_global app/alfven_global.f90)
target_link_libraries(alfven_global PRIVATE milca)
add_executable(alfven_continuum app/alfven_continuum.f90)
target_link_libraries(alfven_continuum PRIVATE milca)
# Orbit spectrum and resonant torque of thin orbits (docs/alfven.md, stage A2).
target_sources(milca_equilibrium PRIVATE src/generated/milca_orbit_spectrum_leaves.f90
    src/mhd/orbit_spectrum.f90 src/mhd/fow_drive.f90 src/mhd/alfven_mc.f90 src/mhd/orbit_wells.f90
    src/mhd/wells_ripple.f90 src/mhd/wells_gamma_c.f90 src/mhd/wells_kinetic.f90)
add_executable(test_orbit_spectrum test/test_orbit_spectrum.f90)
target_link_libraries(test_orbit_spectrum PRIVATE milca)
add_test(NAME orbit_spectrum_limits COMMAND test_orbit_spectrum)
milca_test_labels(orbit_spectrum_limits fast CLASSES mhd TARGETS test_orbit_spectrum)
add_executable(test_orbit_wells test/test_orbit_wells.f90)
target_link_libraries(test_orbit_wells PRIVATE milca)
add_test(NAME orbit_wells_invariants COMMAND test_orbit_wells)
milca_test_labels(orbit_wells_invariants fast CLASSES mhd TARGETS test_orbit_wells)
add_executable(test_wells_ripple test/test_wells_ripple.f90)
target_link_libraries(test_wells_ripple PRIVATE milca)
add_test(NAME wells_ripple_limits COMMAND test_wells_ripple)
milca_test_labels(wells_ripple_limits fast CLASSES mhd TARGETS test_wells_ripple)
add_executable(test_wells_kinetic test/test_wells_kinetic.f90)
target_link_libraries(test_wells_kinetic PRIVATE milca)
add_test(NAME wells_kinetic_limits COMMAND test_wells_kinetic)
milca_test_labels(wells_kinetic_limits fast CLASSES mhd TARGETS test_wells_kinetic)
add_test(NAME wells_kinetic_resonance COMMAND test_wells_kinetic resonance)
set_tests_properties(wells_kinetic_resonance PROPERTIES TIMEOUT 300 PROCESSORS 4)
milca_test_labels(wells_kinetic_resonance fast CLASSES mhd TARGETS test_wells_kinetic)
add_executable(wells_eps_eff app/wells_eps_eff.f90)
target_link_libraries(wells_eps_eff PRIVATE milca)
add_executable(test_fow_drive test/test_fow_drive.f90)
target_link_libraries(test_fow_drive PRIVATE milca)
add_test(NAME fow_drive_thin_limit COMMAND test_fow_drive)
milca_test_labels(fow_drive_thin_limit fast CLASSES mhd TARGETS test_fow_drive)
add_executable(test_alfven_mc test/test_alfven_mc.f90)
target_link_libraries(test_alfven_mc PRIVATE milca)
add_test(NAME alfven_mc_a3 COMMAND test_alfven_mc)
set_tests_properties(alfven_mc_a3 PROPERTIES PROCESSORS 4 TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(alfven_mc_a3 slow CLASSES mhd TARGETS test_alfven_mc)
add_executable(orbit_spectrum app/orbit_spectrum.f90)
target_link_libraries(orbit_spectrum PRIVATE milca)
add_executable(tae_drive app/tae_drive.f90)
target_link_libraries(tae_drive PRIVATE milca)
add_executable(test_gs_coarea test/test_gs_coarea.f90)
target_link_libraries(test_gs_coarea PRIVATE milca)
add_test(NAME grad_shafranov_p2_native_coarea_oracles COMMAND test_gs_coarea)
add_executable(test_gs_inverse_cache_reuse test/test_gs_inverse_cache_reuse.f90)
target_link_libraries(test_gs_inverse_cache_reuse PRIVATE milca)
add_test(NAME grad_shafranov_inverse_cache_reuse_oracles COMMAND test_gs_inverse_cache_reuse)
add_executable(test_gs_inverse_rhs_batch test/test_gs_inverse_rhs_batch.f90)
target_link_libraries(test_gs_inverse_rhs_batch PRIVATE milca)
add_test(NAME grad_shafranov_inverse_rhs_batch_oracles COMMAND test_gs_inverse_rhs_batch)
add_executable(test_gs_inverse_boundary_response test/test_gs_inverse_boundary_response.f90)
target_link_libraries(test_gs_inverse_boundary_response PRIVATE milca)
add_test(NAME grad_shafranov_inverse_boundary_response_oracles
    COMMAND test_gs_inverse_boundary_response)
add_executable(test_gs_inverse_cache_equation test/test_gs_inverse_cache_equation.f90)
target_link_libraries(test_gs_inverse_cache_equation PRIVATE milca)
add_test(NAME grad_shafranov_inverse_cache_equation_oracle COMMAND test_gs_inverse_cache_equation)
add_executable(test_gs_inverse_source_cut test/test_gs_inverse_source_cut.f90)
target_link_libraries(test_gs_inverse_source_cut PRIVATE milca)
add_test(NAME grad_shafranov_inverse_source_cut_oracles COMMAND test_gs_inverse_source_cut)
add_executable(test_gs_inverse_mean test/test_gs_inverse_mean.f90)
target_link_libraries(test_gs_inverse_mean PRIVATE milca)
add_test(NAME grad_shafranov_profile_mean_gauge_oracles COMMAND test_gs_inverse_mean)
add_executable(test_gs_inverse test/test_gs_inverse.f90)
target_link_libraries(test_gs_inverse PRIVATE milca)
add_executable(test_gs_prescribed_q test/test_gs_prescribed_q.f90)
target_link_libraries(test_gs_prescribed_q PRIVATE milca)
add_test(NAME grad_shafranov_prescribed_q_p3_convergence COMMAND test_gs_prescribed_q)
set_tests_properties(grad_shafranov_prescribed_q_p3_convergence PROPERTIES
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_prescribed_q_variable_p test/test_gs_prescribed_q_variable_p.f90)
target_link_libraries(test_gs_prescribed_q_variable_p PRIVATE milca)
add_test(NAME grad_shafranov_prescribed_q_variable_p COMMAND test_gs_prescribed_q_variable_p)
set_tests_properties(grad_shafranov_prescribed_q_variable_p PROPERTIES
    TIMEOUT 900 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_prescribed_q_intervals test/test_gs_prescribed_q_intervals.f90)
target_link_libraries(test_gs_prescribed_q_intervals PRIVATE milca)
add_test(NAME grad_shafranov_prescribed_q_jacobian_richardson
         COMMAND test_gs_prescribed_q_intervals jacobian)
add_test(NAME grad_shafranov_prescribed_q_exact_vs_secant
         COMMAND test_gs_prescribed_q_intervals secant)
add_test(NAME grad_shafranov_prescribed_q_knots64_uniform
         COMMAND test_gs_prescribed_q_intervals mms 64 0 8)
add_test(NAME grad_shafranov_prescribed_q_knots64_graded
         COMMAND test_gs_prescribed_q_intervals mms 64 1 8)
set_tests_properties(grad_shafranov_prescribed_q_jacobian_richardson
    grad_shafranov_prescribed_q_exact_vs_secant PROPERTIES
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
set_tests_properties(grad_shafranov_prescribed_q_knots64_uniform
    grad_shafranov_prescribed_q_knots64_graded PROPERTIES
    TIMEOUT 3600 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_prescribed_q_pedestal test/test_gs_prescribed_q_pedestal.f90)
target_link_libraries(test_gs_prescribed_q_pedestal PRIVATE milca)
add_test(NAME grad_shafranov_prescribed_q_pedestal COMMAND test_gs_prescribed_q_pedestal)
set_tests_properties(grad_shafranov_prescribed_q_pedestal PROPERTIES
    TIMEOUT 1800 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_prescribed_q_edge_mode test/test_gs_prescribed_q_edge_mode.f90)
target_link_libraries(test_gs_prescribed_q_edge_mode PRIVATE milca)
add_test(NAME grad_shafranov_prescribed_q_edge_mode
         COMMAND test_gs_prescribed_q_edge_mode)
set_tests_properties(grad_shafranov_prescribed_q_edge_mode PROPERTIES
    TIMEOUT 900 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_prescribed_q_circle test/test_gs_prescribed_q_circle.f90)
target_link_libraries(test_gs_prescribed_q_circle PRIVATE milca)
add_test(NAME grad_shafranov_prescribed_q_e1 COMMAND test_gs_prescribed_q_circle 1)
add_test(NAME grad_shafranov_prescribed_q_e2 COMMAND test_gs_prescribed_q_circle 2)
set_tests_properties(grad_shafranov_prescribed_q_e1 grad_shafranov_prescribed_q_e2
    PROPERTIES TIMEOUT 900 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME grad_shafranov_phase1_inverse_app COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:gs_phase1> -DDECK=$<TARGET_FILE:test_gs_prescribed_q_circle>
    -DWORK=${CMAKE_BINARY_DIR}/phase1_inverse_app
    -P ${CMAKE_SOURCE_DIR}/test/gs_phase1_inverse.cmake)
add_test(NAME grad_shafranov_phase1_edge_readback_app COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:gs_phase1> -DWORK=${CMAKE_BINARY_DIR}/phase1_edge_readback_app
    -P ${CMAKE_SOURCE_DIR}/test/gs_phase1_edge_readback.cmake)
add_test(NAME grad_shafranov_phase1_inverse_pressure_law_app COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:gs_phase1> -DDECK=$<TARGET_FILE:test_gs_prescribed_q_circle>
    -DWORK=${CMAKE_BINARY_DIR}/phase1_inverse_pressure_law_app
    -P ${CMAKE_SOURCE_DIR}/test/gs_phase1_inverse_pressure_law.cmake)
add_test(NAME grad_shafranov_constant_q_inverse_unit COMMAND test_gs_inverse)
add_test(NAME grad_shafranov_constant_q_inverse_refinement COMMAND test_gs_inverse fine)
set_tests_properties(grad_shafranov_constant_q_inverse_unit grad_shafranov_constant_q_inverse_refinement PROPERTIES TIMEOUT 120)
set_tests_properties(grad_shafranov_p2_physical_oracles PROPERTIES
    FIXTURES_SETUP gs_native_mesh_export)
add_executable(grad_shafranov_demo app/grad_shafranov_demo.f90)
target_link_libraries(grad_shafranov_demo PRIVATE milca milca_io fortplot)
add_test(NAME grad_shafranov_inverse_app_contract COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:grad_shafranov_demo> -DWORK=${CMAKE_BINARY_DIR}/gs_inverse_app_check
    -P ${CMAKE_SOURCE_DIR}/test/check_gs_inverse_app.cmake)
set_tests_properties(grad_shafranov_inverse_app_contract PROPERTIES
    TIMEOUT 300 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_p1_weak_current test/test_gs_p1_weak_current.f90)
target_link_libraries(test_gs_p1_weak_current PRIVATE milca)
add_test(NAME grad_shafranov_p1_weak_current COMMAND test_gs_p1_weak_current)
foreach(mutation omit-jump omit-cylindrical wrong-current-sign)
    add_test(NAME grad_shafranov_p1_rejects_${mutation}
        COMMAND test_gs_p1_weak_current ${mutation})
    set_tests_properties(grad_shafranov_p1_rejects_${mutation} PROPERTIES WILL_FAIL TRUE)
endforeach()
add_executable(gold_hoyle_demo app/gold_hoyle_demo.f90)
add_executable(gs_reference_error app/gs_reference_error.f90)
target_link_libraries(gs_reference_error PRIVATE milca_gs_reference_test)
configure_file(test/fixtures/gs_reference_rejection.in
    ${CMAKE_BINARY_DIR}/gs_reference_rejection.in COPYONLY)
add_test(NAME grad_shafranov_p1_reference_accepts_mesh_v1
    COMMAND gs_reference_error p1_native_oracle_mesh.dat gs_reference_rejection.in)
add_test(NAME grad_shafranov_p1_reference_rejects_mesh_v2
    COMMAND ${CMAKE_COMMAND} -DGS_REFERENCE_ERROR=$<TARGET_FILE:gs_reference_error>
        -DMESH=${CMAKE_BINARY_DIR}/p2_native_oracle_mesh.dat
        -DPARAMETERS=${CMAKE_BINARY_DIR}/gs_reference_rejection.in
        -P ${CMAKE_CURRENT_SOURCE_DIR}/test/check_gs_p2_rejection.cmake)
set_tests_properties(grad_shafranov_p1_reference_accepts_mesh_v1
    grad_shafranov_p1_reference_rejects_mesh_v2 PROPERTIES
    FIXTURES_REQUIRED gs_native_mesh_export)
add_executable(test_gs_reference_error test/test_gs_reference_error.f90)
target_link_libraries(test_gs_reference_error PRIVATE milca_gs_reference_test)
add_test(NAME grad_shafranov_reference_cell_enclosures COMMAND test_gs_reference_error)
add_executable(test_gs_p2_reference_error test/test_gs_p2_reference_error.f90)
target_link_libraries(test_gs_p2_reference_error PRIVATE milca_gs_reference_test)
add_test(NAME grad_shafranov_p2_reference_cell_enclosures COMMAND test_gs_p2_reference_error)
configure_file(test/fixtures/gs_p2_reference.in
    ${CMAKE_BINARY_DIR}/gs_p2_reference.in COPYONLY)
add_test(NAME grad_shafranov_p2_reference_rejects_curved_metadata
    COMMAND ${CMAKE_COMMAND} -DGS_REFERENCE_ERROR=$<TARGET_FILE:gs_reference_error>
        -DMESH=${CMAKE_BINARY_DIR}/p2_curved_metadata_mesh.dat
        -DPARAMETERS=${CMAKE_BINARY_DIR}/gs_p2_reference.in
        -P ${CMAKE_CURRENT_SOURCE_DIR}/test/check_gs_p2_geometry_rejection.cmake)
set_tests_properties(grad_shafranov_p2_reference_rejects_curved_metadata PROPERTIES
    FIXTURES_REQUIRED gs_p2_solovev_export)

target_link_libraries(gold_hoyle_demo PRIVATE milca milca_io)
foreach(layer IN LISTS MILCA_LAYER_LIBRARIES)
    target_compile_options(${layer} PRIVATE "$<$<Fortran_COMPILER_ID:GNU>:-Wall;-Wextra;-frecursive>")
endforeach()
add_executable(milca_demo app/milca_demo.f90)
find_package(OpenMP COMPONENTS Fortran)
if(OpenMP_Fortran_FOUND)
    # Inverse Jacobian columns and other independent loops use OpenMP.
    target_link_libraries(milca_core PUBLIC OpenMP::OpenMP_Fortran)
endif()
target_link_libraries(milca_demo PRIVATE milca fortplot)
add_executable(steady_laboratory_demo app/steady_laboratory_demo.f90)
target_link_libraries(steady_laboratory_demo PRIVATE milca fortplot)
add_executable(transport_demo app/transport_demo.f90)
target_link_libraries(transport_demo PRIVATE milca fortplot)
add_executable(streaming_comparison_demo app/streaming_comparison_demo.f90)
target_link_libraries(streaming_comparison_demo PRIVATE milca fortplot)
foreach(example streaming_moments debye_sphere slab_oscillation shielding_dynamics interaction)
    add_executable(${example}_demo app/${example}_demo.f90)
    target_link_libraries(${example}_demo PRIVATE milca fortplot)
endforeach()
add_executable(microscopic_cloud_demo app/microscopic_cloud_demo.f90)
target_link_libraries(microscopic_cloud_demo PRIVATE milca fortplot)
foreach(example quantum_reference classical_pair coulomb_encounter jellium_cell)
    add_executable(${example}_demo app/${example}_demo.f90)
    target_link_libraries(${example}_demo PRIVATE milca fortplot)
endforeach()
# Programs of the documentation site (ford.md, fo_doc_examples). Each writes
# its figures to the working directory; the test keeps them from rotting.
foreach(example solovev spline_fourier)
    add_executable(doc_${example} examples/doc/${example}.f90)
    target_link_libraries(doc_${example} PRIVATE milca fortplot)
    add_test(NAME doc_${example} COMMAND doc_${example}
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/doc-media)
endforeach()
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/doc-media)
# Presentation-only palette and number formatting for the gallery demos.
add_library(milca_demo_style app/demo_style.f90)
target_compile_options(milca_demo_style PRIVATE -Wall -Wextra)
foreach(application milca_demo steady_laboratory_demo transport_demo
        streaming_comparison_demo streaming_moments_demo debye_sphere_demo
        slab_oscillation_demo shielding_dynamics_demo interaction_demo
        microscopic_cloud_demo classical_pair_demo)
    target_link_libraries(${application} PRIVATE milca_demo_style)
endforeach()
add_executable(test_demo_style test/test_demo_style.f90)
target_link_libraries(test_demo_style PRIVATE milca_demo_style)
add_test(NAME demo_style_numbers COMMAND test_demo_style)
add_executable(formal_krook_certificate app/formal_krook_certificate.f90)
target_link_libraries(formal_krook_certificate PRIVATE milca)
add_executable(test_laboratory test/test_laboratory.f90)
target_link_libraries(test_laboratory PRIVATE milca)
add_test(NAME characteristic_and_steady_oracles COMMAND test_laboratory)
add_executable(test_poisson test/test_poisson.f90)
target_link_libraries(test_poisson PRIVATE milca)
add_test(NAME poisson_and_coupled_steady_oracles COMMAND test_poisson)
add_executable(test_fp test/test_fp.f90)
target_link_libraries(test_fp PRIVATE milca)
add_test(NAME bounded_fp_steady_oracles COMMAND test_fp)
add_executable(test_rosenbluth_reference test/test_rosenbluth_reference.f90)
target_link_libraries(test_rosenbluth_reference PRIVATE milca)
foreach(check maxwellian l1_brute invariants slow_limit)
    add_test(NAME rosenbluth_${check}_oracle COMMAND test_rosenbluth_reference ${check})
endforeach()
# Homogeneous FP relaxation (B04): the same executable, one check per name.
add_executable(test_ntv_axisymmetric test/test_ntv_axisymmetric.f90)
target_link_libraries(test_ntv_axisymmetric PRIVATE milca)
foreach(check onsager momentum local collisionless)
    add_test(NAME ntv_axisymmetric_${check} COMMAND test_ntv_axisymmetric ${check})
    milca_test_labels(ntv_axisymmetric_${check} fast CLASSES continuum
        TARGETS test_ntv_axisymmetric)
endforeach()
add_executable(test_ntv_surface test/test_ntv_surface.f90)
target_link_libraries(test_ntv_surface PRIVATE milca)
foreach(check axisymmetric quasisymmetric monoenergetic onsager ambipolar iterative real
        exact electric electric_tangent electric_onsager full_electric)
    add_test(NAME ntv_surface_${check} COMMAND test_ntv_surface ${check})
    milca_test_labels(ntv_surface_${check} fast CLASSES continuum
        TARGETS test_ntv_surface)
endforeach()
add_executable(test_surface_phi1 test/test_surface_phi1.f90)
target_link_libraries(test_surface_phi1 PRIVATE milca)
add_test(NAME surface_phi1_closure COMMAND test_surface_phi1 closure)
add_test(NAME surface_phi1_axisymmetric COMMAND test_surface_phi1 axisymmetric)
add_test(NAME surface_phi1_continuity COMMAND test_surface_phi1 continuity)
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/data/surface_phi1_sfincs.txt")
    add_test(NAME surface_phi1_sfincs COMMAND test_surface_phi1 sfincs
        ${MILCA_DATA_DIR}/test/data/surface_phi1_sfincs.txt)
endif()
foreach(check closure axisymmetric)
    milca_test_labels(surface_phi1_${check} fast CLASSES continuum
        TARGETS test_surface_phi1)
endforeach()
add_executable(test_dk_surface_prescribed test/test_dk_surface_prescribed.f90)
target_link_libraries(test_dk_surface_prescribed PRIVATE milca)
foreach(check consistency ps_flow charge_states)
    add_test(NAME dk_surface_prescribed_${check} COMMAND test_dk_surface_prescribed ${check})
    milca_test_labels(dk_surface_prescribed_${check} fast CLASSES continuum
        TARGETS test_dk_surface_prescribed)
endforeach()
foreach(check coupled_fine consistency_fine)
    add_test(NAME dk_surface_prescribed_${check} COMMAND test_dk_surface_prescribed ${check})
    milca_test_labels(dk_surface_prescribed_${check} slow CLASSES continuum
        TARGETS test_dk_surface_prescribed)
endforeach()
foreach(check continuity sfincs)
    milca_test_labels(surface_phi1_${check} slow CLASSES continuum
        TARGETS test_surface_phi1)
endforeach()
add_executable(test_surface_fluxes test/test_surface_fluxes.f90)
target_link_libraries(test_surface_fluxes PRIVATE milca)
foreach(check equilibrium ad)
    add_test(NAME surface_fluxes_${check} COMMAND test_surface_fluxes ${check})
endforeach()
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/data/surface_fluxes_sfincs.txt")
    add_test(NAME surface_fluxes_sfincs COMMAND test_surface_fluxes sfincs
        ${MILCA_DATA_DIR}/test/data/surface_fluxes_sfincs.txt)
endif()
foreach(check sfincs equilibrium ad)
    milca_test_labels(surface_fluxes_${check} fast CLASSES continuum
        TARGETS test_surface_fluxes)
endforeach()
add_executable(boozer_orbit_scan app/boozer_orbit_scan.f90)
target_link_libraries(boozer_orbit_scan PRIVATE milca)
add_executable(test_boozer_orbit test/test_boozer_orbit.f90)
target_link_libraries(test_boozer_orbit PRIVATE milca)
foreach(check deeply_trapped thin_bounce finite_bounce invariants pitch_map shear potential pitch_bracket
        relativistic)
    add_test(NAME boozer_orbit_${check} COMMAND test_boozer_orbit ${check})
    milca_test_labels(boozer_orbit_${check} fast CLASSES equilibrium
        TARGETS test_boozer_orbit)
endforeach()
add_executable(test_dk_ntv test/test_dk_ntv.f90)
target_link_libraries(test_dk_ntv PRIVATE milca)
add_test(NAME dk_ntv_jvp COMMAND test_dk_ntv jvp)
milca_test_labels(dk_ntv_jvp fast CLASSES continuum TARGETS test_dk_ntv)
add_test(NAME dk_ntv_assembly COMMAND test_dk_ntv assembly)
milca_test_labels(dk_ntv_assembly fast CLASSES continuum TARGETS test_dk_ntv)
add_test(NAME dk_ntv_tangents COMMAND test_dk_ntv tangents)
milca_test_labels(dk_ntv_tangents fast CLASSES continuum TARGETS test_dk_ntv)
add_test(NAME dk_ntv_rotation_limit COMMAND test_dk_ntv rotation_limit)
milca_test_labels(dk_ntv_rotation_limit fast CLASSES continuum TARGETS test_dk_ntv)
add_test(NAME dk_ntv_one_over_nu_limit COMMAND test_dk_ntv one_over_nu_limit)
milca_test_labels(dk_ntv_one_over_nu_limit fast CLASSES continuum TARGETS test_dk_ntv)
foreach(check ql_dpar ql_f10 ql_oracle ql_collisionless f10_provider reuse)
    add_test(NAME dk_ntv_${check} COMMAND test_dk_ntv ${check})
    milca_test_labels(dk_ntv_${check} fast CLASSES continuum TARGETS test_dk_ntv)
endforeach()
add_test(NAME dk_ntv_line COMMAND test_dk_ntv line)
milca_test_labels(dk_ntv_line fast CLASSES continuum TARGETS test_dk_ntv)
add_executable(test_edge_wall_losses test/test_edge_wall_losses.f90)
target_link_libraries(test_edge_wall_losses PRIVATE milca_continuum)
add_test(NAME edge_wall_losses COMMAND test_edge_wall_losses)
set_tests_properties(edge_wall_losses PROPERTIES PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
# Drift kinetics along a field line between walls (docs/edge-line-kinetics.md).
# Orbits and fluid particles against the mesh around an X point (docs/wall-loads.md).
add_executable(test_edge_orbit_diffusion test/test_edge_orbit_diffusion.f90)
target_link_libraries(test_edge_orbit_diffusion PRIVATE milca_continuum)
foreach(check fluid orbits)
    add_test(NAME edge_orbit_diffusion_${check} COMMAND test_edge_orbit_diffusion ${check})
    set_tests_properties(edge_orbit_diffusion_${check} PROPERTIES PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4")
endforeach()
add_executable(test_edge_line_kinetic test/test_edge_line_kinetic.f90)
target_link_libraries(test_edge_line_kinetic PRIVATE milca_continuum)
foreach(check conduction streaming mirror limit cone losses mesh)
    add_test(NAME edge_line_kinetic_${check} COMMAND test_edge_line_kinetic ${check})
    set_tests_properties(edge_line_kinetic_${check} PROPERTIES PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=2")
endforeach()
add_executable(test_ion_line test/test_ion_line.f90)
target_link_libraries(test_ion_line PRIVATE milca_continuum)
foreach(check cold_source mirror particles trapped relaxation ltx_low ltx_high ltx_low_landau
        ltx_low_nonlinear)
    add_test(NAME ion_line_${check} COMMAND test_ion_line ${check})
endforeach()
add_executable(test_edge_divertor test/test_edge_divertor.f90)
target_link_libraries(test_edge_divertor PRIVATE milca_continuum)
foreach(check solovev q95 torus gc mesh obj balance)
    add_test(NAME edge_divertor_${check} COMMAND test_edge_divertor ${check})
    set_tests_properties(edge_divertor_${check} PROPERTIES PROCESSORS 8
        ENVIRONMENT "OMP_NUM_THREADS=8")
endforeach()
# Test particles from the axis to the wall (docs/wall-loads.md).
add_executable(test_plasma_mc test/test_plasma_mc.f90)
target_link_libraries(test_plasma_mc PRIVATE milca_ideal_vmec)
foreach(check invariants contours logarithm slowing ledger rays core states penetration molecules beam release impact parallel sphere bounce banana plateau
        collisional carbon hot_carbon)
    add_test(NAME plasma_mc_${check} COMMAND test_plasma_mc ${check})
    set_tests_properties(plasma_mc_${check} PROPERTIES TIMEOUT 900 PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=2")
endforeach()
# Alpha particles against SIMPLE, benchmarks/alpha-loss/README.md.
add_executable(benchmark_alpha_loss EXCLUDE_FROM_ALL benchmarks/alpha-loss/alpha_loss.f90)
target_link_libraries(benchmark_alpha_loss PRIVATE milca_core)
# Collisions and orbits against drift kinetics, benchmarks/radial-diffusion/README.md.
add_executable(benchmark_radial_diffusion EXCLUDE_FROM_ALL
    benchmarks/radial-diffusion/radial_diffusion.f90)
target_link_libraries(benchmark_radial_diffusion PRIVATE milca_continuum)
add_executable(test_wall_erosion test/test_wall_erosion.f90)
target_link_libraries(test_wall_erosion PRIVATE milca_core)
foreach(check prompt sheath samples exchange fluid)
    add_test(NAME wall_erosion_${check} COMMAND test_wall_erosion ${check})
    set_tests_properties(wall_erosion_${check} PROPERTIES TIMEOUT 300 PROCESSORS 4
        SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=4")
endforeach()
add_executable(test_edge_divertor_shapes test/test_edge_divertor_shapes.f90)
target_link_libraries(test_edge_divertor_shapes PRIVATE milca)
foreach(check loop snowflake split xdivertor superx)
    add_test(NAME edge_divertor_shapes_${check} COMMAND test_edge_divertor_shapes ${check})
endforeach()
add_executable(test_edge_divertor_gs test/test_edge_divertor_gs.f90)
target_link_libraries(test_edge_divertor_gs PRIVATE milca)
add_test(NAME edge_divertor_geqdsk COMMAND test_edge_divertor_gs geqdsk)
add_executable(test_edge_wall_torus test/test_edge_wall_torus.f90)
target_link_libraries(test_edge_wall_torus PRIVATE milca_continuum)
foreach(check invariants balance logarithm slab_limit trapped b1_spline b1_energy flow_kick
        core_resolution)
    add_test(NAME edge_wall_torus_${check} COMMAND test_edge_wall_torus ${check})
    set_tests_properties(edge_wall_torus_${check} PROPERTIES PROCESSORS 8
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_dk_collop test/test_dk_collop.f90)
target_link_libraries(test_dk_collop PRIVATE milca)
foreach(check maxwellian_null rates jvp zero_jvp fp_moments conservation self_adjoint conservation_pair
        exchange_pair weighted_blocks)
    add_test(NAME dk_collop_${check} COMMAND test_dk_collop ${check})
    milca_test_labels(dk_collop_${check} fast CLASSES continuum TARGETS test_dk_collop)
endforeach()
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/data/neo2_collop_devcase2.txt")
    add_test(NAME dk_collop_neo2_matrix COMMAND test_dk_collop neo2_matrix
        ${MILCA_DATA_DIR}/test/data/neo2_collop_devcase2.txt)
endif()
milca_test_labels(dk_collop_neo2_matrix fast CLASSES continuum TARGETS test_dk_collop)
add_executable(test_dk_moment test/test_dk_moment.f90)
target_link_libraries(test_dk_moment PRIVATE milca)
foreach(check friction symmetry onsager electric kinetic scaled)
    add_test(NAME dk_moment_${check} COMMAND test_dk_moment ${check})
    milca_test_labels(dk_moment_${check} fast CLASSES continuum TARGETS test_dk_moment)
endforeach()
add_executable(test_dk_moment_gradient test/test_dk_moment_gradient.f90)
target_link_libraries(test_dk_moment_gradient PRIVATE milca)
foreach(check fluxes symmetric current operator operator_current kinetic)
    add_test(NAME dk_moment_gradient_${check} COMMAND test_dk_moment_gradient ${check})
    milca_test_labels(dk_moment_gradient_${check} fast CLASSES continuum TARGETS test_dk_moment_gradient)
endforeach()
add_executable(test_profile_fast_ions test/test_profile_fast_ions.f90)
target_link_libraries(test_profile_fast_ions PRIVATE milca_ideal_vmec)
add_test(NAME profile_fast_ions COMMAND test_profile_fast_ions)
milca_test_labels(profile_fast_ions fast CLASSES mhd TARGETS test_profile_fast_ions)
add_executable(test_profile_turbulence test/test_profile_turbulence.f90)
target_link_libraries(test_profile_turbulence PRIVATE milca_ideal_vmec)
add_test(NAME profile_turbulence COMMAND test_profile_turbulence)
milca_test_labels(profile_turbulence slow CLASSES mhd TARGETS test_profile_turbulence)
set_tests_properties(profile_turbulence PROPERTIES TIMEOUT 10800 PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8")
add_executable(test_impurity_transport test/test_impurity_transport.f90)
target_link_libraries(test_impurity_transport PRIVATE milca_ideal_vmec)
foreach(check zero_flux operators convection confinement)
    add_test(NAME impurity_transport_${check} COMMAND test_impurity_transport ${check})
    milca_test_labels(impurity_transport_${check} fast CLASSES mhd TARGETS test_impurity_transport)
endforeach()
add_test(NAME impurity_transport_turbulence COMMAND test_impurity_transport turbulence)
milca_test_labels(impurity_transport_turbulence slow CLASSES mhd TARGETS test_impurity_transport)
set_tests_properties(impurity_transport_turbulence PROPERTIES PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8")
add_executable(test_dk_ripple test/test_dk_ripple.f90)
target_link_libraries(test_dk_ripple PRIVATE milca)
foreach(check differences field_line)
    add_test(NAME dk_ripple_${check} COMMAND test_dk_ripple ${check})
    milca_test_labels(dk_ripple_${check} fast CLASSES continuum TARGETS test_dk_ripple)
endforeach()
add_executable(test_dk_mono test/test_dk_mono.f90)
target_link_libraries(test_dk_mono PRIVATE milca)
add_executable(test_dk_ambipolar test/test_dk_ambipolar.f90)
target_link_libraries(test_dk_ambipolar PRIVATE milca_ntv_geometry)
foreach(check cubic pair convolution slope)
    add_test(NAME dk_ambipolar_${check} COMMAND test_dk_ambipolar ${check})
    milca_test_labels(dk_ambipolar_${check} fast CLASSES continuum TARGETS test_dk_ambipolar)
endforeach()
# ICNTS W7-X standard surface: w7x-sc1.bc of the SFINCS repository rewritten
# with one mode table by benchmarks/ambipolar-w7x/uniform_bc.py.
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/data/w7x-sc1-uniform.bc")
    add_test(NAME dk_ambipolar_icnts COMMAND test_dk_ambipolar icnts
        ${MILCA_DATA_DIR}/test/data/w7x-sc1-uniform.bc)
endif()
milca_test_labels(dk_ambipolar_icnts slow CLASSES continuum TARGETS test_dk_ambipolar)
add_executable(test_dk_mono_exb test/test_dk_mono_exb.f90)
target_link_libraries(test_dk_mono_exb PRIVATE milca)
foreach(check manufactured structure tangent reciprocity rational local_characteristic full_action)
    add_test(NAME dk_mono_exb_${check} COMMAND test_dk_mono_exb ${check})
    milca_test_labels(dk_mono_exb_${check} fast CLASSES continuum TARGETS test_dk_mono_exb)
endforeach()
# Synthetic finite-electric-field reference with matched Lorentz collisions.
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/data/sfincs_mono_exb.txt")
    add_test(NAME dk_mono_exb_sfincs COMMAND test_dk_mono_exb sfincs
        ${MILCA_DATA_DIR}/test/data/sfincs_mono_exb.txt)
endif()
milca_test_labels(dk_mono_exb_sfincs fast CLASSES continuum TARGETS test_dk_mono_exb)
add_executable(test_dk_island test/test_dk_island.f90)
target_link_libraries(test_dk_island PRIVATE milca)
foreach(check frozen wide narrow mirror rotation drift)
    add_test(NAME dk_island_${check} COMMAND test_dk_island ${check})
    set_tests_properties(dk_island_${check} PROPERTIES PROCESSORS 5 ENVIRONMENT "OMP_NUM_THREADS=5")
    milca_test_labels(dk_island_${check} fast CLASSES continuum TARGETS test_dk_island)
endforeach()
foreach(check collisionless banana pfirsch_schlueter plateau onsager jvp estimate
        factor_api coupling quasisymmetric_3d monkes)
    add_test(NAME dk_mono_${check} COMMAND test_dk_mono ${check})
    milca_test_labels(dk_mono_${check} fast CLASSES continuum TARGETS test_dk_mono)
endforeach()
# Against NEO-2-PAR in Lorentz mode on libneo's public tok02 file (circ.bc).
add_test(NAME dk_mono_neo2_tok02 COMMAND test_dk_mono neo2_tok02
    ${libneo_SOURCE_DIR}/python/tests/circ.bc)
milca_test_labels(dk_mono_neo2_tok02 fast CLASSES continuum equilibrium
    TARGETS test_dk_mono)
add_executable(test_dk_hp test/test_dk_hp.f90)
target_link_libraries(test_dk_hp PRIVATE milca)
foreach(check reference onsager collisionless banana pfirsch_schlueter estimate
        ntv_reference ntv_superbanana_plateau ntv_one_over_nu ntv_rotation
        terms_recombine line_moments transfer energy_lorentz)
    add_test(NAME dk_hp_${check} COMMAND test_dk_hp ${check})
    milca_test_labels(dk_hp_${check} fast CLASSES continuum TARGETS test_dk_hp)
endforeach()
# Minutes each: nine speed nodes of fine meshes and the Legendre reference;
# energy_full and collision_identities with two species.
foreach(check energy_density energy_test_particle energy_two_mesh energy_iterations
        energy_iterations_full energy_full energy_full_l_field collision_identities)
    add_test(NAME dk_hp_${check} COMMAND test_dk_hp ${check})
    milca_test_labels(dk_hp_${check} slow CLASSES continuum TARGETS test_dk_hp)
    set_tests_properties(dk_hp_${check} PROPERTIES PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_dk_pitch test/test_dk_pitch.f90)
target_link_libraries(test_dk_pitch PRIVATE milca)
add_test(NAME dk_pitch_lorentz_operator COMMAND test_dk_pitch)
milca_test_labels(dk_pitch_lorentz_operator fast CLASSES continuum TARGETS test_dk_pitch)
add_executable(test_fp_relaxation test/test_fp_relaxation.f90)
target_link_libraries(test_fp_relaxation PRIVATE milca)
foreach(check maxwellian mass slow_rate convergence_v convergence_dt)
    add_test(NAME fp_relaxation_${check} COMMAND test_fp_relaxation ${check})
    milca_test_labels(fp_relaxation_${check} fast CLASSES continuum
        TARGETS test_fp_relaxation)
endforeach()
# First-order thermal-force moments (B05-B07): the same executable, one check per name.
add_executable(test_screening_moments test/test_screening_moments.f90)
target_link_libraries(test_screening_moments PRIVATE milca)
foreach(check maxwellian zero_density rate0 strong_field flr_ratio convergence_v
        oracle_rosenbluth oracle_poisson temperature_derivative transient steady_transient)
    add_test(NAME screening_moments_${check} COMMAND test_screening_moments ${check})
    milca_test_labels(screening_moments_${check} fast CLASSES continuum
        TARGETS test_screening_moments)
endforeach()
add_executable(test_transport test/test_transport.f90)
target_link_libraries(test_transport PRIVATE milca)
add_test(NAME general_transport_and_tangent_oracles COMMAND test_transport)
add_executable(test_transport_sampling test/test_transport_sampling.f90)
target_link_libraries(test_transport_sampling PRIVATE milca)
add_test(NAME cached_transport_band_oracles COMMAND test_transport_sampling)
add_executable(test_transport_linear_bands test/test_transport_linear_bands.f90)
target_link_libraries(test_transport_linear_bands PRIVATE milca)
add_test(NAME continuous_linear_band_oracles COMMAND test_transport_linear_bands)
add_executable(test_streaming_comparison test/test_streaming_comparison.f90)
target_link_libraries(test_streaming_comparison PRIVATE milca)
add_test(NAME streaming_representation_oracles COMMAND test_streaming_comparison)
add_executable(test_streaming_particle_density test/test_streaming_particle_density.f90)
target_link_libraries(test_streaming_particle_density PRIVATE milca)
add_test(NAME streaming_particle_density_oracles COMMAND test_streaming_particle_density)
foreach(example streaming_moments debye_sphere slab_oscillation shielding_dynamics interaction)
    add_executable(test_${example} test/test_${example}.f90)
    target_link_libraries(test_${example} PRIVATE milca)
    add_test(NAME ${example}_oracles COMMAND test_${example})
endforeach()
add_executable(test_nbody test/test_nbody.f90)
target_link_libraries(test_nbody PRIVATE milca)
add_test(NAME nbody_coulomb_species_oracles COMMAND test_nbody)
add_executable(test_pme test/test_pme.f90)
target_link_libraries(test_pme PRIVATE milca)
add_test(NAME pme_direct_ewald_oracles COMMAND test_pme)
add_executable(test_ocp test/test_ocp.f90)
target_link_libraries(test_ocp PRIVATE milca)
add_test(NAME ocp_vlasov_debye_oracles COMMAND test_ocp)
add_executable(test_gk_slab test/test_gk_slab.f90)
target_link_libraries(test_gk_slab PRIVATE milca)
add_test(NAME gk_slab_itg COMMAND test_gk_slab)
milca_test_labels(gk_slab_itg fast CLASSES continuum TARGETS test_gk_slab)
add_executable(test_gk_slab_pic test/test_gk_slab_pic.f90)
target_link_libraries(test_gk_slab_pic PRIVATE milca)
add_test(NAME gk_slab_pic_itg COMMAND test_gk_slab_pic)
set_tests_properties(gk_slab_pic_itg PROPERTIES PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8")
milca_test_labels(gk_slab_pic_itg fast CLASSES continuum TARGETS test_gk_slab_pic)
add_executable(test_gk_slab_pic_energy test/test_gk_slab_pic_energy.f90)
target_link_libraries(test_gk_slab_pic_energy PRIVATE milca)
add_test(NAME gk_slab_pic_energy COMMAND test_gk_slab_pic_energy)
milca_test_labels(gk_slab_pic_energy fast CLASSES continuum TARGETS test_gk_slab_pic_energy)
# Reported as skipped (exit 77) unless FortNum is built with FORTNUM_METAL=ON
# on a Mac with a Metal device.
add_executable(test_gk_slab_pic_metal test/test_gk_slab_pic_metal.f90)
target_link_libraries(test_gk_slab_pic_metal PRIVATE milca)
add_test(NAME gk_slab_pic_metal COMMAND test_gk_slab_pic_metal)
set_tests_properties(gk_slab_pic_metal PROPERTIES PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8"
    SKIP_RETURN_CODE 77)
milca_test_labels(gk_slab_pic_metal fast CLASSES continuum TARGETS test_gk_slab_pic_metal)
add_executable(test_gk_dougherty test/test_gk_dougherty.f90)
target_link_libraries(test_gk_dougherty PRIVATE milca)
add_test(NAME gk_dougherty COMMAND test_gk_dougherty)
milca_test_labels(gk_dougherty fast CLASSES continuum TARGETS test_gk_dougherty)
add_executable(test_gk_dougherty_fv test/test_gk_dougherty_fv.f90)
target_link_libraries(test_gk_dougherty_fv PRIVATE milca)
add_test(NAME gk_dougherty_fv COMMAND test_gk_dougherty_fv)
milca_test_labels(gk_dougherty_fv fast CLASSES continuum TARGETS test_gk_dougherty_fv)
set_tests_properties(gk_dougherty_fv PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_tube test/test_gk_tube.f90)
target_link_libraries(test_gk_tube PRIVATE milca)
add_test(NAME gk_tube_slab COMMAND test_gk_tube)
milca_test_labels(gk_tube_slab fast CLASSES continuum TARGETS test_gk_tube)
add_executable(test_gk_tube_linked test/test_gk_tube_linked.f90)
target_link_libraries(test_gk_tube_linked PRIVATE milca)
add_test(NAME gk_tube_linked COMMAND test_gk_tube_linked ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_linked fast CLASSES continuum TARGETS test_gk_tube_linked)
add_test(NAME gk_tube_linked_collisional COMMAND test_gk_tube_linked ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out 0.05)
milca_test_labels(gk_tube_linked_collisional fast CLASSES continuum TARGETS test_gk_tube_linked)
add_test(NAME gk_tube_linked_rkc COMMAND test_gk_tube_linked ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out 0.05 3)
milca_test_labels(gk_tube_linked_rkc fast CLASSES continuum TARGETS test_gk_tube_linked)
add_executable(test_gk_tube_split test/test_gk_tube_split.f90)
target_link_libraries(test_gk_tube_split PRIVATE milca)
add_test(NAME gk_tube_split COMMAND test_gk_tube_split ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_split fast CLASSES continuum TARGETS test_gk_tube_split)
set_tests_properties(gk_tube_split PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_tube_eigen test/test_gk_tube_eigen.f90)
target_link_libraries(test_gk_tube_eigen PRIVATE milca)
add_test(NAME gk_tube_eigen COMMAND test_gk_tube_eigen ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_eigen fast CLASSES continuum TARGETS test_gk_tube_eigen)
set_tests_properties(gk_tube_eigen PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_line_gradient test/test_gk_line_gradient.f90)
target_link_libraries(test_gk_line_gradient PRIVATE milca)
add_test(NAME gk_line_gradient COMMAND test_gk_line_gradient
    ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_line_gradient fast CLASSES continuum TARGETS test_gk_line_gradient)
add_executable(test_gk_line test/test_gk_line.f90)
target_link_libraries(test_gk_line PRIVATE milca)
add_test(NAME gk_line COMMAND test_gk_line ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out
    ${CMAKE_SOURCE_DIR}/test/data/gk-w7x/line.txt)
milca_test_labels(gk_line fast CLASSES continuum TARGETS test_gk_line)
set_tests_properties(gk_line PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_turbulent_flux test/test_gk_turbulent_flux.f90)
target_link_libraries(test_gk_turbulent_flux PRIVATE milca)
add_test(NAME gk_turbulent_flux COMMAND test_gk_turbulent_flux
    ${CMAKE_SOURCE_DIR}/test/data/gk_stellarator_tube.csv)
milca_test_labels(gk_turbulent_flux slow CLASSES continuum TARGETS test_gk_turbulent_flux)
set_tests_properties(gk_turbulent_flux PROPERTIES PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8")
add_executable(test_gk_miller test/test_gk_miller.f90)
target_link_libraries(test_gk_miller PRIVATE milca)
add_test(NAME gk_miller COMMAND test_gk_miller ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_miller fast CLASSES continuum TARGETS test_gk_miller)
set_tests_properties(gk_miller PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_tube_moments test/test_gk_tube_moments.f90)
target_link_libraries(test_gk_tube_moments PRIVATE milca)
add_test(NAME gk_tube_moments COMMAND test_gk_tube_moments ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_moments fast CLASSES continuum TARGETS test_gk_tube_moments)
set_tests_properties(gk_tube_moments PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_tube_exb test/test_gk_tube_exb.f90)
target_link_libraries(test_gk_tube_exb PRIVATE milca)
add_test(NAME gk_tube_exb COMMAND test_gk_tube_exb ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_exb fast CLASSES continuum TARGETS test_gk_tube_exb)
add_executable(test_gk_tube_rate test/test_gk_tube_rate.f90)
target_link_libraries(test_gk_tube_rate PRIVATE milca)
add_test(NAME gk_tube_rate COMMAND test_gk_tube_rate ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_rate fast CLASSES continuum TARGETS test_gk_tube_rate)
add_executable(test_gk_tube_species test/test_gk_tube_species.f90)
target_link_libraries(test_gk_tube_species PRIVATE milca)
add_test(NAME gk_tube_species COMMAND test_gk_tube_species ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_species slow CLASSES continuum TARGETS test_gk_tube_species)
set_tests_properties(gk_tube_species PROPERTIES PROCESSORS 16 ENVIRONMENT "OMP_NUM_THREADS=16")
add_executable(test_gk_tube_gx test/test_gk_tube_gx.f90)
target_link_libraries(test_gk_tube_gx PRIVATE milca)
add_test(NAME gk_tube_gx COMMAND test_gk_tube_gx ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc24.eik.out ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/gx_tiny_box.csv)
milca_test_labels(gk_tube_gx fast CLASSES continuum TARGETS test_gk_tube_gx)
set_tests_properties(gk_tube_gx PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_test(NAME gk_tube_restart COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_gk_tube_restart.sh
    $<TARGET_FILE:gk_tube_turb> ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc24.eik.out cpu WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
milca_test_labels(gk_tube_restart fast CLASSES continuum TARGETS gk_tube_turb)
set_tests_properties(gk_tube_restart PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_test(NAME gk_tube_restart_single COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_gk_tube_restart.sh
    $<TARGET_FILE:gk_tube_turb> ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc24.eik.out cpu single WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
milca_test_labels(gk_tube_restart_single fast CLASSES continuum TARGETS gk_tube_turb)
set_tests_properties(gk_tube_restart_single PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_tube_single test/test_gk_tube_single.f90)
target_link_libraries(test_gk_tube_single PRIVATE milca)
add_test(NAME gk_tube_single COMMAND test_gk_tube_single ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc24.eik.out)
milca_test_labels(gk_tube_single fast CLASSES continuum TARGETS test_gk_tube_single)
set_tests_properties(gk_tube_single PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_tube_square test/test_gk_tube_square.f90)
target_link_libraries(test_gk_tube_square PRIVATE milca)
add_test(NAME gk_tube_square COMMAND test_gk_tube_square ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc24.eik.out)
milca_test_labels(gk_tube_square fast CLASSES continuum TARGETS test_gk_tube_square)
add_executable(test_gk_tube_gradient test/test_gk_tube_gradient.f90)
target_link_libraries(test_gk_tube_gradient PRIVATE milca)
add_test(NAME gk_tube_gradient COMMAND test_gk_tube_gradient ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_gradient fast CLASSES continuum TARGETS test_gk_tube_gradient)
set_tests_properties(gk_tube_gradient PROPERTIES PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_gk_tube_residual test/test_gk_tube_residual.f90)
target_link_libraries(test_gk_tube_residual PRIVATE milca)
add_executable(test_gk_tube_growth test/test_gk_tube_growth.f90)
target_link_libraries(test_gk_tube_growth PRIVATE milca)
add_test(NAME gk_tube_residual COMMAND test_gk_tube_residual ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_residual slow CLASSES continuum TARGETS test_gk_tube_residual)
set_tests_properties(gk_tube_residual PROPERTIES PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8")
add_test(NAME gk_tube_growth COMMAND test_gk_tube_growth ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_growth slow CLASSES continuum TARGETS test_gk_tube_growth)
# One thread takes one chain of linked modes, of which there are few here.
set_tests_properties(gk_tube_growth PROPERTIES PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8")
add_executable(test_fourier_batch test/test_fourier_batch.f90)
target_link_libraries(test_fourier_batch PRIVATE milca)
add_test(NAME fourier_batch COMMAND test_fourier_batch)
milca_test_labels(fourier_batch fast CLASSES core TARGETS test_fourier_batch)
add_executable(test_gk_tube_chain test/test_gk_tube_chain.f90)
target_link_libraries(test_gk_tube_chain PRIVATE milca)
add_test(NAME gk_tube_chain COMMAND test_gk_tube_chain ${CMAKE_SOURCE_DIR}/test/data/gk-cbc/cbc32.eik.out)
milca_test_labels(gk_tube_chain fast CLASSES continuum TARGETS test_gk_tube_chain)
add_executable(test_gk_kaw test/test_gk_kaw.f90)
target_link_libraries(test_gk_kaw PRIVATE milca)
add_test(NAME gk_slab_kaw COMMAND test_gk_kaw)
set_tests_properties(gk_slab_kaw PROPERTIES TIMEOUT 3600)
milca_test_labels(gk_slab_kaw slow CLASSES continuum TARGETS test_gk_kaw)
add_executable(test_cloud test/test_cloud.f90)
target_link_libraries(test_cloud PRIVATE milca)
add_test(NAME microscopic_cloud_oracles COMMAND test_cloud)
foreach(quantum_family fermi_gas quantum_fock quantum_evolution quantum_correlations
        quantum_reference_gallery classical_pair jellium_cell)
    add_executable(test_${quantum_family} test/test_${quantum_family}.f90)
    target_link_libraries(test_${quantum_family} PRIVATE milca)
    add_test(NAME ${quantum_family}_oracles COMMAND test_${quantum_family})
endforeach()
add_executable(pb11_power_balance app/pb11_power_balance.f90)
target_link_libraries(pb11_power_balance PRIVATE milca)
add_executable(pb11_synchrotron app/pb11_synchrotron.f90)
target_link_libraries(pb11_synchrotron PRIVATE milca)
add_executable(pp_fusion_export app/pp_fusion_export.f90)
add_dependencies(pp_fusion_export milca_build_info)
target_include_directories(pp_fusion_export PRIVATE ${CMAKE_BINARY_DIR}/result_include)
target_link_libraries(pp_fusion_export PRIVATE milca milca_io)

add_test(NAME pp_fusion_export_contract
    COMMAND ${CMAKE_COMMAND} -DPROGRAM=$<TARGET_FILE:pp_fusion_export>
        -DWORK=${CMAKE_BINARY_DIR}/pp-fusion-export-test
        -P ${CMAKE_SOURCE_DIR}/test/check_pp_fusion_export.cmake)
set_tests_properties(pp_fusion_export_contract PROPERTIES PROCESSORS 4)

add_executable(nested_oracle_export app/nested_oracle_export.f90)
target_link_libraries(nested_oracle_export PRIVATE milca milca_io)
add_executable(nested_equilibrium app/nested_equilibrium.f90)
target_link_libraries(nested_equilibrium PRIVATE milca milca_io milca_ideal_vmec)
add_executable(test_nested_equilibrium_app test/test_nested_equilibrium_app.f90)
target_link_libraries(test_nested_equilibrium_app PRIVATE milca_io)
# PARVMEC (ns 101, mpol 8) on the same inputs: raxis, wb and, for iota, the
# exact volume 2 pi^2 R a^2; GVEC gives raxis 3.03683 m for the iota case.
# bean: VMEC++ at ns 401 and mpol 12 (wb 9.044949 at ns 201). axis-current-free:
# VMEC++ at ns 401 and mpol 10, whose axis moves by 0.5 mm from ns 201.
# wrong-sign-start: the same deck started from iota = +0.3; fold-between-planes:
# the triangle-Fourier map (4.982840, 1676.8216 with map_ntor = 5) agrees within
# 5e-5, its truncation.
foreach(case IN ITEMS "circular-tokamak|3.0366;0.0750949;59.2176264"
        "circular-tokamak-hermite|3.0366;0.0750949;59.2176264"
        "circular-tokamak-current|3.04266;0.0755050"
        "circular-tokamak-current-hermite|3.04266;0.0755050"
        "doubled-boundary|failure" "axis-current-free|3.0205173;0.0746466963;59.2176264"
        "wrong-sign-start|3.02142;0.0746517" "vanishing-current|failure;iota"
        "vanishing-current-ladder|failure;iota"
        "bean|3.5461236;9.0449385;109.6183096"
        "fold-between-planes|4.983085;1676.7808")
    string(REPLACE "|" ";" parts "${case}")
    list(GET parts 0 name)
    list(SUBLIST parts 1 -1 expected)
    string(REPLACE ";" " " expected "${expected}")
    add_test(NAME equilibrium_nested_${name} COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:nested_equilibrium>
        -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
        -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/${name}.nml
        -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-${name}
        "-DEXPECTED=${expected}"
        -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
    set_tests_properties(equilibrium_nested_${name} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
endforeach()
# Figure-eight with sections normal to a curve against GVEC 1.5.1
# (benchmarks/figure-eight): axis along the normal, wb and volume.
add_test(NAME equilibrium_nested_figure-eight COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/figure-eight.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-figure-eight
    "-DEXPECTED=0.002978 0.00074264258 0.68845607"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_figure-eight PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# Jump of iota and pressure against ramps of width 0.02 in s without an interface.
add_test(NAME equilibrium_nested_sheet-tokamak COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/sheet-tokamak.nml
    -DREFERENCE=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/ramp-tokamak.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-sheet-tokamak
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_sheet-tokamak PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# Spline-Fourier map on the elliptic tokamak against PARVMEC (ns 201): raxis,
# wb and the exact volume 2 pi^2 R a b.
add_test(NAME equilibrium_nested_spline-fourier-tokamak COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/spline-fourier-tokamak.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-spline-fourier-tokamak
    "-DEXPECTED=1.0174112 0.191045287 2.6647932"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_spline-fourier-tokamak PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# Prescribed current on the spline-Fourier map: the circular tokamak of
# circular-tokamak-current against the triangle-Fourier result (raxis, wb) and
# the exact volume 2 pi^2 R a^2.
add_test(NAME equilibrium_nested_spline-fourier-tokamak-current COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/spline-fourier-tokamak-current.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-spline-fourier-tokamak-current
    "-DEXPECTED=3.04266 0.0755050 59.217626"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_spline-fourier-tokamak-current PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# Prescribed current by the Legendre transform in iota (free_solver = 'trust'
# at the default current_method, one trust-region solve of W_I) against the
# iota loop (current_method = 'iota_loop') on the same deck:
# raxis, wb, volume and edge iota to 1e-2 of the tolerances of
# test_nested_equilibrium_app (edge iota to 1e-5, the loop's
# current_tolerance), fixed and free boundary.
add_test(NAME equilibrium_nested_spline-fourier-current-legendre COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/spline-fourier-tokamak-current.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-spline-fourier-current-legendre
    -DSCALE=1e-2
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_current_legendre.cmake)
set_tests_properties(equilibrium_nested_spline-fourier-current-legendre PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# Free boundary at the defaults (Nystrom exterior, pressure balance, prescribed
# current) on the synthetic coil field of test_mgrid_field. EXPECTED: raxis, wb,
# volume and edge iota of the removed map on triangles (commit c2649e45,
# boundary_nodes 24, iota_nodes 6, with vacuum = 'shell' and, for the
# asymmetric case, 'bem'). symmetric: also from a start raised by 0.02 m without
# up-down symmetry. asymmetric: field 4 lifts the plasma.
foreach(case "symmetric|map_mpol = 6, radial_elements = 8;zbc(0,0) = 0.02, zbc(0,1) = 0.04, map_mpol = 6, radial_elements = 8|0.936792552 0.0157638570 1.02741505 0.136209303"
        "asymmetric|zbc(0,1) = 0.001, extcur(4) = 0.0005, map_mpol = 6, radial_elements = 8|0.9362085 0.0157638471 1.0261103 0.1361097")
    string(REGEX MATCH "^([^|]*)[|]([^|]*)[|]([^|]*)$" found "${case}")
    set(name equilibrium_nested_free-boundary-${CMAKE_MATCH_1})
    add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:nested_equilibrium>
        -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
        -DMGRID=$<TARGET_FILE:test_mgrid_field>
        -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/free-boundary-tokamak.nml
        -DWORK=${CMAKE_BINARY_DIR}/${name}
        "-DSETTINGS=${CMAKE_MATCH_2}" "-DEXPECTED=${CMAKE_MATCH_3}"
        -P ${CMAKE_SOURCE_DIR}/test/check_nested_free_boundary.cmake)
    set_tests_properties(${name} PROPERTIES
        TIMEOUT 600 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    milca_test_labels(${name} fast CLASSES mhd
        TARGETS nested_equilibrium test_nested_equilibrium_app test_mgrid_field)
endforeach()
# A pressure step of -300 Pa on a surface with a sheet current in free boundary. The expected values
# are those of a ramp of width 0.02 in s without the surface and with 60 elements.
set(name equilibrium_nested_free-boundary-sheet)
add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DMGRID=$<TARGET_FILE:test_mgrid_field>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/free-boundary-tokamak.nml
    -DWORK=${CMAKE_BINARY_DIR}/${name}
    "-DSETTINGS=free_solver = 'trust', free_start = 'deck', free_angle = 'slice', vacuum_nystrom_grid = 24, 48, map_mpol = 4, radial_elements = 6, pressure(1) = -300.0, sheet_s = 0.5, sheet_pressure = -300.0"
    "-DEXPECTED=0.9387556 0.0157639908 -1 0.1364313"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_free_boundary.cmake)
set_tests_properties(${name} PROPERTIES
    TIMEOUT 600 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(${name} slow CLASSES mhd
    TARGETS nested_equilibrium test_nested_equilibrium_app test_mgrid_field)
# Manufactured vacuum free boundary: the rotating ellipse is a flux surface of
# the coil field by construction, and the free boundary must return it, with
# Newton and with the trust region in the frozen angle.
add_executable(test_manufactured_ellipse test/test_manufactured_ellipse.f90)
target_link_libraries(test_manufactured_ellipse PRIVATE milca milca_io)
add_test(NAME equilibrium_nested_free-boundary-manufactured-ellipse COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DGEN=$<TARGET_FILE:test_manufactured_ellipse>
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-free-boundary-manufactured-ellipse
    "-DSETTINGS=map_mpol = 6, map_ntor = 4, radial_elements = 8, tolerance = 1e-10, free_closure = 'pressure',;map_mpol = 6, map_ntor = 4, radial_elements = 8, tolerance = 1e-10, free_closure = 'pressure', free_solver = 'trust', free_start = 'deck',"
    -DTOL=1e-6
    -P ${CMAKE_SOURCE_DIR}/test/check_manufactured_ellipse.cmake)
set_tests_properties(equilibrium_nested_free-boundary-manufactured-ellipse PROPERTIES
    TIMEOUT 900 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(equilibrium_nested_free-boundary-manufactured-ellipse slow CLASSES mhd
    TARGETS nested_equilibrium test_manufactured_ellipse)
# The energy trust region from the deck boundary shifted by 0.15 m, past the
# shell of the vacuum term fixed at the start: the vacuum term follows the
# boundary (rebase at accepted steps) and the far start ends at the
# equilibrium of the deck start.
add_test(NAME equilibrium_nested_free-boundary-far-start COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DMGRID=$<TARGET_FILE:test_mgrid_field>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/free-boundary-tokamak.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-free-boundary-far-start
    "-DSETTINGS=free_angle = 'slice', map_mpol = 4, radial_elements = 6, vacuum_nystrom_grid = 24, 48, error_band = .false.,"
    "-DFROM=rbc(0,0) = 0.945" "-DTO=rbc(0,0) = 1.095" -DSCALE=0.1
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_far_start.cmake)
set_tests_properties(equilibrium_nested_free-boundary-far-start PROPERTIES
    TIMEOUT 900 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(equilibrium_nested_free-boundary-far-start slow CLASSES mhd
    TARGETS nested_equilibrium test_nested_equilibrium_app test_mgrid_field)
# Crescent section star-shaped about no point: the start map folds about
# every axis and starts from the harmonic map of the section. raxis and wb of
# the same deck at 16 elements, 49 angles and map_mpol 10, and the exact volume.
add_test(NAME equilibrium_nested_spline-fourier-crescent COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/spline-fourier-crescent.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-spline-fourier-crescent
    "-DEXPECTED=2.99115 0.1375545 27.153301"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_spline-fourier-crescent PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# The same with an axis given: its start folds, so the harmonic map starts.
add_test(NAME equilibrium_nested_spline-fourier-crescent-axis COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/spline-fourier-crescent.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-spline-fourier-crescent-axis
    "-DSETTINGS=raxis_cc(0) = 2.4,"
    "-DEXPECTED=2.99115 0.1375545 27.153301"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_spline-fourier-crescent-axis PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# A known saddle: the minimiser stops with "no minimum, 2 negative
# directions", and smooth_start gives the axisymmetric equilibrium
# (raxis and wb of the same deck with map_ntor = 0, and the exact volume).
add_test(NAME equilibrium_nested_spline-fourier-saddle COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/spline-fourier-saddle.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-spline-fourier-saddle
    "-DEXPECTED=failure 'no minimum, 2 negative directions'"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
add_test(NAME equilibrium_nested_spline-fourier-saddle-smooth COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/spline-fourier-saddle.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-spline-fourier-saddle-smooth
    "-DSETTINGS=smooth_start = 4, 0,"
    "-DEXPECTED=1.01367869 0.324945488 1.77652879"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
foreach(name saddle saddle-smooth)
    set_tests_properties(equilibrium_nested_spline-fourier-${name} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
endforeach()
# W7-X standard configuration: the start map folds about the section
# centroid, so the deck's axis starts it. Against VMEC++ (ns 201, mpol 12,
# ntor 8) on the same deck: raxis, wb and the volume.
add_test(NAME equilibrium_nested_spline-fourier-w7x-standard COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/spline-fourier-w7x-standard.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-spline-fourier-w7x-standard
    "-DEXPECTED=5.5616262 2.8243733 28.596985"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_spline-fourier-w7x-standard PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# Spline-Fourier inverse map in GVEC's lambda space on public decks at GVEC's
# resolution (test/data/gvec-match/public, case.txt: elements degree mpol ntor
# W_GVEC): W to 1e-10 relative and the axis to 5e-5 m. Both solvers stop on
# the flat relabelling valley of this energy (docs/spline-fourier-map.md),
# measured 3e-11 in W and 2e-5 m on the axis.
add_executable(test_spline_fourier_gvec_app test/test_spline_fourier_gvec_app.f90)
target_link_libraries(test_spline_fourier_gvec_app PRIVATE milca_io)
foreach(case analytic_gs_elliptok tokamak_gvecrun qa_lowres li383_lowres w7x qh_reactor_lowres
        label_qa)
    set(dir ${CMAKE_SOURCE_DIR}/test/data/gvec-match/public/${case})
    file(STRINGS ${dir}/case.txt spec)
    separate_arguments(spec UNIX_COMMAND "${spec}")
    list(SUBLIST spec 0 4 resolution)
    string(REPLACE ";" " " resolution "${resolution}")
    list(GET spec 4 wgvec)
    set(axis "")
    if(EXISTS ${dir}/gvec_axis.txt)
        set(axis ${dir}/gvec_axis.txt)
    endif()
    add_test(NAME equilibrium_nested_sf-inverse-vs-gvec-${case} COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:nested_equilibrium> -DIMPORT=$<TARGET_FILE:milca_import>
        -DCHECK=$<TARGET_FILE:test_spline_fourier_gvec_app> -DDECK=${dir}/input.${case}
        "-DRESOLUTION=${resolution}" -DKEYS=${dir}/milca.keys -DWGVEC=${wgvec} -DTOLW=1e-10
        -DAXIS=${axis} -DTOLAXIS=5e-5 -DWORK=${CMAKE_BINARY_DIR}/nested-sf-inverse-vs-gvec-${case}
        -P ${CMAKE_SOURCE_DIR}/test/check_spline_fourier_gvec_app.cmake)
    set_tests_properties(equilibrium_nested_sf-inverse-vs-gvec-${case} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4 TIMEOUT 300)
endforeach()
# Direct flux map on the same decks: W to 1e-9 of GVEC's (measured 3e-10 on
# QA, the direct map above, as both are upper bounds) and the axis (zero of u)
# to 5e-5 m. The direct map takes a prescribed iota only, so the app must
# refuse prescribe_current (REJECT).
# BAND: axis of the inverse map with 18 elements, 10 and 8 harmonics, and the
# distance of the surfaces to the direct map with 12 elements, 8 and 7.
foreach(case qa_lowres)
    set(dir ${CMAKE_SOURCE_DIR}/test/data/gvec-match/public/${case})
    file(STRINGS ${dir}/case.txt spec)
    separate_arguments(spec UNIX_COMMAND "${spec}")
    list(SUBLIST spec 0 4 resolution)
    string(REPLACE ";" " " resolution "${resolution}")
    list(GET spec 4 wgvec)
    add_test(NAME equilibrium_nested_sf-direct-vs-gvec-${case} COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:nested_equilibrium> -DIMPORT=$<TARGET_FILE:milca_import>
        -DCHECK=$<TARGET_FILE:test_spline_fourier_gvec_app> -DDECK=${dir}/input.${case}
        "-DRESOLUTION=${resolution}" -DKEYS=${dir}/milca.keys "-DEXTRA=direction = 'direct',"
        "-DREJECT=prescribe_current = .true.,"
        -DWGVEC=${wgvec} -DTOLW=1e-9 -DAXIS=${dir}/gvec_axis.txt -DTOLAXIS=5e-5 "-DBAND=1.0038049\\;1.4e-5"
        -DWORK=${CMAKE_BINARY_DIR}/nested-sf-direct-vs-gvec-${case}
        -P ${CMAKE_SOURCE_DIR}/test/check_spline_fourier_gvec_app.cmake)
    set_tests_properties(equilibrium_nested_sf-direct-vs-gvec-${case} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4 TIMEOUT 300)
endforeach()
# A run in a working directory without output/ still writes its result.
add_test(NAME equilibrium_nested_fresh-directory COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/doubled-boundary.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-fresh-directory
    -DFRESH=ON "-DEXPECTED=failure"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_fresh-directory PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
# VMEC2000 (NTOR 6) on input.nfp2_QI of the VMEX examples at zero net current:
# raxis, wb, volume and edge iota; the interior toroidal modes are chosen by
# nested_equilibrium's own truncation estimate.
add_test(NAME equilibrium_nested_qi-nfp2-current-free COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:nested_equilibrium>
    -DCHECK=$<TARGET_FILE:test_nested_equilibrium_app>
    -DCONFIG=${CMAKE_SOURCE_DIR}/examples/nested-equilibrium/qi-nfp2-current-free.nml
    -DWORK=${CMAKE_BINARY_DIR}/nested-equilibrium-qi-nfp2-current-free
    "-DEXPECTED=0.9846071 2.276210e-3 0.2904458 -0.4417404"
    -P ${CMAKE_SOURCE_DIR}/test/check_nested_equilibrium.cmake)
set_tests_properties(equilibrium_nested_qi-nfp2-current-free PROPERTIES
    TIMEOUT 1800 PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_executable(pp_fusion_eft_export app/pp_fusion_eft_export.f90)
add_dependencies(pp_fusion_eft_export milca_build_info)
target_include_directories(pp_fusion_eft_export PRIVATE ${CMAKE_BINARY_DIR}/result_include)
target_link_libraries(pp_fusion_eft_export PRIVATE milca milca_io)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/pp_fusion_eft_export_contract)
add_test(NAME pp_fusion_eft_export_contract
    COMMAND ${CMAKE_COMMAND} -DPROGRAM=$<TARGET_FILE:pp_fusion_eft_export>
        -DWORK=${CMAKE_BINARY_DIR}/pp_fusion_eft_export_contract
        -P ${CMAKE_SOURCE_DIR}/test/check_pp_fusion_eft_export.cmake)
set_tests_properties(pp_fusion_eft_export_contract PROPERTIES PROCESSORS 4)

add_executable(test_pp_fusion_eft test/test_pp_fusion_eft.f90)
target_link_libraries(test_pp_fusion_eft PRIVATE milca)
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/reference/pp_fusion_eft.dat")
    add_test(NAME pp_fusion_eft_oracles COMMAND test_pp_fusion_eft
        ${MILCA_DATA_DIR}/test/reference/pp_fusion_eft.dat)
    set_tests_properties(pp_fusion_eft_oracles PROPERTIES PROCESSORS 4)
endif()

add_executable(test_pp_fusion test/test_pp_fusion.f90)
target_link_libraries(test_pp_fusion PRIVATE milca)
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/reference/pp_fusion_ode.dat")
    add_test(NAME pp_fusion_oracles COMMAND test_pp_fusion
        ${MILCA_DATA_DIR}/test/reference/pp_fusion_ode.dat)
    set_tests_properties(pp_fusion_oracles PROPERTIES PROCESSORS 4)
endif()

add_executable(test_coulomb_encounter test/test_coulomb_encounter.f90)
target_link_libraries(test_coulomb_encounter PRIVATE milca)
add_test(NAME coulomb_encounter_oracles COMMAND test_coulomb_encounter)
add_executable(test_quantum_cutoff test/test_quantum_cutoff.f90)
target_link_libraries(test_quantum_cutoff PRIVATE milca)
add_test(NAME quantum_cutoff_oracles COMMAND test_quantum_cutoff)
find_program(MILCA_LAKE lake)
option(MILCA_CHECK_LEAN "Check continuous Lean theorems and computed certificate" OFF)
if(MILCA_CHECK_LEAN)
    if(NOT MILCA_LAKE)
        message(FATAL_ERROR "Lean/Lake is required; see proof/README.md for setup")
    endif()
    add_test(NAME lean_continuous_certificates
        COMMAND bash ${CMAKE_SOURCE_DIR}/proof/check.sh
            $<TARGET_FILE:formal_krook_certificate>)
    set_tests_properties(lean_continuous_certificates PROPERTIES
        TIMEOUT 300 PROCESSORS 2)
endif()
set(MILCA_FORTSYM_BUILD "" CACHE PATH "Optional FortSym build tree for regeneration")
set(MILCA_FORTSYM_REVISION "cd4f7bb47e69a794da926ac9f03930efa9e49581")
if(MILCA_FORTSYM_BUILD)
    file(STRINGS "${MILCA_FORTSYM_BUILD}/CMakeCache.txt" fortsym_source
        REGEX "^CMAKE_HOME_DIRECTORY:INTERNAL=")
    string(REPLACE "CMAKE_HOME_DIRECTORY:INTERNAL=" "" fortsym_source
        "${fortsym_source}")
    execute_process(COMMAND git -C "${fortsym_source}" rev-parse HEAD
        OUTPUT_VARIABLE fortsym_revision OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE fortsym_revision_status)
    if(NOT fortsym_revision_status EQUAL 0 OR
            NOT fortsym_revision STREQUAL MILCA_FORTSYM_REVISION)
        message(FATAL_ERROR "Regeneration requires FortSym ${MILCA_FORTSYM_REVISION}")
    endif()
    configure_file(gen/milca_fortsym_revision.inc.in
        ${CMAKE_BINARY_DIR}/gen_include/milca_fortsym_revision.inc @ONLY)
    add_library(milca_gen_support STATIC gen/milca_gen_support.f90
        gen/milca_gen_reactions.f90
        gen/milca_symbolic_physics.f90 gen/milca_symbolic_ideal.f90
        gen/milca_nn2_symbolic.f90)
    # FortSym's batch layout is a FortGen type.
    target_include_directories(milca_gen_support PUBLIC
        ${MILCA_FORTSYM_BUILD}/include ${MILCA_FORTSYM_BUILD}/_deps/fortgen-build/include
        ${CMAKE_BINARY_DIR}/gen_include)
    target_link_libraries(milca_gen_support PUBLIC
        ${MILCA_FORTSYM_BUILD}/lib/libfortsym${CMAKE_SHARED_LIBRARY_SUFFIX}
        ${MILCA_FORTSYM_BUILD}/lib/libfortgen${CMAKE_SHARED_LIBRARY_SUFFIX})
    add_executable(test_gs_p1_current_identities test/test_gs_p1_current_identities.f90)
    target_link_libraries(test_gs_p1_current_identities PRIVATE milca_gen_support)
    add_test(NAME grad_shafranov_p1_exact_current_antiderivatives
        COMMAND test_gs_p1_current_identities)
    add_executable(gen_vrmhd_island gen/gen_vrmhd_island.f90)
    target_link_libraries(gen_vrmhd_island PRIVATE milca_gen_support)
    add_test(NAME vrmhd_island_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vrmhd_island>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/test/support/vrmhd_island_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vrmhd-island-regeneration
        -DGENERATED_DIR=test/support -DLEAF=vrmhd_island_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(vrmhd_island_regeneration PROPERTIES LABELS rm-b5)
    add_executable(gen_vrmhd_mms gen/gen_vrmhd_mms.f90)
    target_link_libraries(gen_vrmhd_mms PRIVATE milca_gen_support)
    add_test(NAME vrmhd_mms_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vrmhd_mms>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/test/support/vrmhd_mms_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vrmhd-mms-regeneration
        -DGENERATED_DIR=test/support -DLEAF=vrmhd_mms_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(vrmhd_mms_regeneration PROPERTIES LABELS rm2)
    add_executable(gen_vrmhd_mms_fourier gen/gen_vrmhd_mms_fourier.f90)
    target_link_libraries(gen_vrmhd_mms_fourier PRIVATE milca_gen_support)
    add_test(NAME vrmhd_mms_fourier_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vrmhd_mms_fourier>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/test/support/vrmhd_mms_fourier_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vrmhd-mms-fourier-regeneration
        -DGENERATED_DIR=test/support -DLEAF=vrmhd_mms_fourier_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(vrmhd_mms_fourier_regeneration PROPERTIES LABELS rm3)
    add_test(NAME vrmhd_mms_nonlinear_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vrmhd_mms_fourier>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/test/support/vrmhd_mms_nonlinear_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vrmhd-mms-nonlinear-regeneration
        -DGENERATED_DIR=test/support -DLEAF=vrmhd_mms_nonlinear_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(vrmhd_mms_nonlinear_regeneration PROPERTIES LABELS rm3b)
    add_executable(gen_vrmhd_cylinder gen/gen_vrmhd_cylinder.f90)
    target_link_libraries(gen_vrmhd_cylinder PRIVATE milca_gen_support)
    add_test(NAME vrmhd_cylinder_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vrmhd_cylinder>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_vrmhd_cylinder_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vrmhd-cylinder-regeneration
        -DLEAF=milca_vrmhd_cylinder_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(vrmhd_cylinder_regeneration PROPERTIES LABELS rm2)
    add_executable(gen_vrmhd_gs gen/gen_vrmhd_gs.f90)
    target_link_libraries(gen_vrmhd_gs PRIVATE milca_gen_support)
    add_test(NAME vrmhd_gs_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vrmhd_gs>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_vrmhd_gs_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vrmhd-gs-regeneration
        -DLEAF=milca_vrmhd_gs_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(vrmhd_gs_regeneration PROPERTIES LABELS rm2)
    add_executable(gen_vrmhd_section gen/gen_vrmhd_section.f90)
    target_link_libraries(gen_vrmhd_section PRIVATE milca_gen_support)
    add_test(NAME vrmhd_section_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vrmhd_section>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_vrmhd_section_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vrmhd-section-regeneration
        -DLEAF=milca_vrmhd_section_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    set_tests_properties(vrmhd_section_regeneration PROPERTIES LABELS rm2)
    add_executable(gen_gs_symmetry gen/gen_gs_symmetry.f90)
    target_link_libraries(gen_gs_symmetry PRIVATE milca_gen_support)
    add_test(NAME grad_shafranov_rm0_symbolic
        COMMAND ${CMAKE_COMMAND}
            -DGENERATOR=$<TARGET_FILE:gen_gs_symmetry>
            -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_gs_symmetry_leaves.f90
            -DWORK=${CMAKE_BINARY_DIR}/rm0_regeneration
            -DLEAF=milca_gs_symmetry_leaves.f90
            -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(test_gs_symbolic test/test_gs_symbolic.f90)
    target_link_libraries(test_gs_symbolic PRIVATE milca_gen_support)
    add_test(NAME grad_shafranov_symbolic_identities COMMAND test_gs_symbolic)
    add_executable(test_gs_periodic_cylinder_symbolic
        test/test_gs_periodic_cylinder_symbolic.f90)
    target_link_libraries(test_gs_periodic_cylinder_symbolic PRIVATE milca_gen_support)
    add_test(NAME grad_shafranov_periodic_cylinder_exact_identities
        COMMAND test_gs_periodic_cylinder_symbolic)
    add_executable(test_gs_variational_identities test/test_gs_variational_identities.f90)
    target_link_libraries(test_gs_variational_identities PRIVATE milca_gen_support)
    add_executable(test_gs_forward_majorant_identities
        test/test_gs_forward_majorant_identities.f90)
    target_link_libraries(test_gs_forward_majorant_identities PRIVATE milca_gen_support)
    add_executable(test_gs_coupled_majorant_identities
        test/test_gs_coupled_majorant_identities.f90)
    target_link_libraries(test_gs_coupled_majorant_identities PRIVATE milca_gen_support)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/gs_coupled_majorant_evidence)
    add_test(NAME grad_shafranov_coupled_majorant_exact_identities
        COMMAND test_gs_coupled_majorant_identities)
    set_tests_properties(grad_shafranov_coupled_majorant_exact_identities PROPERTIES
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/gs_coupled_majorant_evidence)
    set(gs_majorant_check_dir ${CMAKE_BINARY_DIR}/gs_forward_majorant_evidence)
    file(MAKE_DIRECTORY ${gs_majorant_check_dir}/native)
    add_test(NAME grad_shafranov_forward_majorant_exact_identities
        COMMAND test_gs_forward_majorant_identities)
    set_tests_properties(grad_shafranov_forward_majorant_exact_identities PROPERTIES
        WORKING_DIRECTORY ${gs_majorant_check_dir}/native)
    foreach(premise jump boundary quadrature)
        file(MAKE_DIRECTORY ${gs_majorant_check_dir}/${premise})
        add_test(NAME grad_shafranov_forward_majorant_rejects_${premise}_omission
            COMMAND test_gs_forward_majorant_identities ${premise})
        set_tests_properties(
            grad_shafranov_forward_majorant_rejects_${premise}_omission PROPERTIES
            WILL_FAIL TRUE WORKING_DIRECTORY ${gs_majorant_check_dir}/${premise})
    endforeach()
    set(gs_leaf_source ${CMAKE_CURRENT_SOURCE_DIR}/src/generated/milca_grad_shafranov_leaves.f90)
    set(gs_check_dir ${CMAKE_BINARY_DIR}/gs_variational_evidence)
    file(MAKE_DIRECTORY ${gs_check_dir}/native ${gs_check_dir}/wrong_field
        ${gs_check_dir}/wrong_weight)
    add_test(NAME grad_shafranov_variational_exact_identities
        COMMAND test_gs_variational_identities ${gs_leaf_source})
    set_tests_properties(grad_shafranov_variational_exact_identities PROPERTIES
        WORKING_DIRECTORY ${gs_check_dir}/native)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${gs_leaf_source})
    file(READ ${gs_leaf_source} gs_leaf_text)
    string(REPLACE "    b_r = -" "    b_r = "
        gs_wrong_field "${gs_leaf_text}")
    if(gs_wrong_field STREQUAL gs_leaf_text)
        message(FATAL_ERROR "GS field mutation no longer matches the generated leaf")
    endif()
    file(WRITE ${gs_check_dir}/wrong_field.f90 "${gs_wrong_field}")
    add_test(NAME grad_shafranov_rejects_wrong_field_orientation
        COMMAND test_gs_variational_identities ${gs_check_dir}/wrong_field.f90)
    set_tests_properties(grad_shafranov_rejects_wrong_field_orientation PROPERTIES
        WILL_FAIL TRUE WORKING_DIRECTORY ${gs_check_dir}/wrong_field)
    string(REPLACE "source = ffprime/r + mu0*pprime*r"
        "source = ffprime/r + mu0*pprime/r" gs_wrong_weight "${gs_leaf_text}")
    if(gs_wrong_weight STREQUAL gs_leaf_text)
        message(FATAL_ERROR "GS weight mutation no longer matches the generated leaf")
    endif()
    file(WRITE ${gs_check_dir}/wrong_weight.f90 "${gs_wrong_weight}")
    add_test(NAME grad_shafranov_rejects_wrong_weak_source_weight
        COMMAND test_gs_variational_identities ${gs_check_dir}/wrong_weight.f90)
    set_tests_properties(grad_shafranov_rejects_wrong_weak_source_weight PROPERTIES
        WILL_FAIL TRUE WORKING_DIRECTORY ${gs_check_dir}/wrong_weight)
    foreach(generator vrmhd_leaves gs_error grad_shafranov ideal_map ideal_xi
            ideal_response_error equilibrium_core curve_chart toroidal_profile
            spline_fourier_map hot_pressure ec_waves mrx_beltrami nonnested reduced_mhd islands metriplectic
            sf_vacuum nested_oracles winslow_seed eulerian_clebsch flux_map
            response_strip_jets
            response_fluid
            alfven_continuum orbit_spectrum gs_coarea gs_free_figures gs_inverse boozer_file boozer_orbit dk_pitch dk_island dk_mono dk_ambipolar dk_hp dk_ntv dk_collop ntv_boozer
            gs_reference_error laboratory poisson fp fp_relaxation transport toroidal_momentum
            streaming streaming_moments
            debye_sphere slab_oscillation shielding_dynamics interaction cloud homma
            fermi_gas quantum_fock quantum_evolution quantum_correlations
            quantum_reference_gallery classical_pair coulomb species coulomb_encounter
            pp_fusion pp_fusion_eft
            jellium_cell ocp island_seed thermal_screening rm_oracles profile_transport
            current_quench plasma_closures bootstrap neutral_beam wall_heat ion_cyclotron vertical_stability neoclassical_mc beam_fusion gk_line)
        add_executable(gen_${generator} gen/gen_${generator}.f90)
        target_link_libraries(gen_${generator} PRIVATE milca_gen_support)
    endforeach()
    add_test(NAME profile_transport_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_profile_transport>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_profile_transport_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/profile-transport-regeneration
        -DLEAF=milca_profile_transport_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(profile_transport_leaf_regeneration fast CLASSES mhd
        TARGETS gen_profile_transport)
    add_test(NAME gs_free_figures_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_gs_free_figures>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_gs_free_figures_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/gs-free-figures-regeneration
        -DLEAF=milca_gs_free_figures_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(gs_free_figures_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_gs_free_figures)
    add_test(NAME current_quench_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_current_quench>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_current_quench_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/current-quench-regeneration
        -DLEAF=milca_current_quench_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(current_quench_leaf_regeneration fast CLASSES mhd
        TARGETS gen_current_quench)
    add_test(NAME vertical_stability_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vertical_stability>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_vertical_stability_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vertical-stability-regeneration
        -DLEAF=milca_vertical_stability_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(vertical_stability_leaf_regeneration fast CLASSES mhd
        TARGETS gen_vertical_stability)
    add_test(NAME plasma_closures_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_plasma_closures>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_plasma_closure_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/plasma-closures-regeneration
        -DLEAF=milca_plasma_closure_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(plasma_closures_leaf_regeneration fast CLASSES mhd
        TARGETS gen_plasma_closures)
    add_test(NAME bootstrap_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_bootstrap>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_bootstrap_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/bootstrap-regeneration
        -DLEAF=milca_bootstrap_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(bootstrap_leaf_regeneration fast CLASSES mhd
        TARGETS gen_bootstrap)
    add_test(NAME sf_vacuum_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_sf_vacuum>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_sf_vacuum_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/sf-vacuum-regeneration
        -DLEAF=milca_sf_vacuum_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(sf_vacuum_leaf_regeneration fast CLASSES mhd
        TARGETS gen_sf_vacuum)
    add_test(NAME eulerian_clebsch_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_eulerian_clebsch>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_eulerian_clebsch_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/eulerian-clebsch-regeneration
        -DLEAF=milca_eulerian_clebsch_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(eulerian_clebsch_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_eulerian_clebsch)
    add_test(NAME flux_map_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_flux_map>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_flux_map_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/flux-map-regeneration
        -DLEAF=milca_flux_map_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(flux_map_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_flux_map)
    add_test(NAME dk_pitch_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_dk_pitch>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_dk_pitch_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/dk-pitch-regeneration
        -DLEAF=milca_dk_pitch_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(dk_pitch_leaf_regeneration fast CLASSES continuum
        TARGETS gen_dk_pitch)
    add_test(NAME dk_island_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_dk_island>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_dk_island_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/dk-island-regeneration
        -DLEAF=milca_dk_island_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(dk_island_leaf_regeneration fast CLASSES continuum
        TARGETS gen_dk_island)
    add_test(NAME dk_mono_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_dk_mono>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_dk_mono_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/dk-mono-regeneration
        -DLEAF=milca_dk_mono_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(dk_mono_leaf_regeneration fast CLASSES continuum
        TARGETS gen_dk_mono)
    add_test(NAME dk_ambipolar_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_dk_ambipolar>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_dk_ambipolar_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/dk-ambipolar-regeneration
        -DLEAF=milca_dk_ambipolar_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(dk_ambipolar_leaf_regeneration fast CLASSES continuum
        TARGETS gen_dk_ambipolar)
    add_test(NAME dk_hp_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_dk_hp>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_dk_hp_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/dk-hp-regeneration
        -DLEAF=milca_dk_hp_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(dk_hp_leaf_regeneration fast CLASSES continuum
        TARGETS gen_dk_hp)
    add_test(NAME neoclassical_mc_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_neoclassical_mc>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_neoclassical_mc_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/neoclassical-mc-regeneration
        -DLEAF=milca_neoclassical_mc_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(neoclassical_mc_leaf_regeneration fast CLASSES continuum
        TARGETS gen_neoclassical_mc)
    add_test(NAME beam_fusion_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_beam_fusion>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_beam_fusion_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/beam-fusion-regeneration
        -DLEAF=milca_beam_fusion_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(beam_fusion_leaf_regeneration fast CLASSES empirical
        TARGETS gen_beam_fusion)
    add_test(NAME gk_line_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_gk_line>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_gk_line_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/gk-line-regeneration
        -DLEAF=milca_gk_line_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(gk_line_leaf_regeneration fast CLASSES continuum
        TARGETS gen_gk_line)
    add_test(NAME boozer_orbit_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_boozer_orbit>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_boozer_orbit_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/boozer-orbit-regeneration
        -DLEAF=milca_boozer_orbit_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(boozer_orbit_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_boozer_orbit)
    add_test(NAME boozer_orbit_cuda_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_boozer_orbit>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_boozer_orbit_leaves.cuh
        -DWORK=${CMAKE_BINARY_DIR}/boozer-orbit-cuda-regeneration
        -DLEAF=milca_boozer_orbit_leaves.cuh
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(boozer_orbit_cuda_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_boozer_orbit)
    add_test(NAME boozer_midpoint_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_boozer_orbit>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_boozer_midpoint_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/boozer-midpoint-regeneration
        -DLEAF=milca_boozer_midpoint_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(boozer_midpoint_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_boozer_orbit)
    add_test(NAME boozer_midpoint_cuda_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_boozer_orbit>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_boozer_midpoint_leaves.cuh
        -DWORK=${CMAKE_BINARY_DIR}/boozer-midpoint-cuda-regeneration
        -DLEAF=milca_boozer_midpoint_leaves.cuh
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(boozer_midpoint_cuda_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_boozer_orbit)
    add_test(NAME ntv_boozer_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ntv_boozer>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ntv_boozer_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ntv-boozer-regeneration
        -DLEAF=milca_ntv_boozer_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(ntv_boozer_leaf_regeneration fast CLASSES apps
        TARGETS gen_ntv_boozer)
    add_test(NAME toroidal_momentum_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_toroidal_momentum>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_toroidal_momentum_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/toroidal-momentum-regeneration
        -DLEAF=milca_toroidal_momentum_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(toroidal_momentum_leaf_regeneration fast CLASSES continuum
        TARGETS gen_toroidal_momentum)
    add_test(NAME dk_ntv_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_dk_ntv>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_dk_ntv_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/dk-ntv-regeneration
        -DLEAF=milca_dk_ntv_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(dk_ntv_leaf_regeneration fast CLASSES continuum
        TARGETS gen_dk_ntv)
    add_test(NAME dk_collop_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_dk_collop>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_dk_collop_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/dk-collop-regeneration
        -DLEAF=milca_dk_collop_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(dk_collop_leaf_regeneration fast CLASSES continuum
        TARGETS gen_dk_collop)
    add_test(NAME alfven_continuum_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_alfven_continuum>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_alfven_continuum_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/alfven-continuum-regeneration
        -DLEAF=milca_alfven_continuum_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(alfven_continuum_leaf_regeneration fast CLASSES mhd
        TARGETS gen_alfven_continuum)
    add_test(NAME orbit_spectrum_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_orbit_spectrum>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_orbit_spectrum_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/orbit-spectrum-regeneration
        -DLEAF=milca_orbit_spectrum_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(orbit_spectrum_leaf_regeneration fast CLASSES mhd
        TARGETS gen_orbit_spectrum)
    add_test(NAME boozer_file_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_boozer_file>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_boozer_file_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/boozer-file-regeneration
        -DLEAF=milca_boozer_file_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(boozer_file_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_boozer_file)
    add_test(NAME rm_oracle_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_rm_oracles>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_rm_oracle_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/rm-oracle-regeneration
        -P ${CMAKE_SOURCE_DIR}/test/check_rm_oracle_regeneration.cmake)
    set_tests_properties(rm_oracle_regeneration PROPERTIES LABELS rm-oracle)
    add_test(NAME vrmhd_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_vrmhd_leaves>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_vrmhd_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/vrmhd-leaf-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_vrmhd_regeneration.cmake)
    set_tests_properties(vrmhd_leaf_regeneration PROPERTIES LABELS rm1)
    add_test(NAME island_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_islands>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_island_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/island-leaf-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_island_regeneration.cmake)
    milca_test_labels(island_leaf_regeneration fast CLASSES equilibrium
        TARGETS gen_islands)
    add_test(NAME ideal_xi_exact_identity_and_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ideal_xi>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ideal_xi_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ideal-xi-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_xi_regeneration.cmake)
    add_test(NAME nonnested_exact_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_nonnested>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_nonnested_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/nonnested-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_nonnested_regeneration.cmake)
    milca_test_labels(nonnested_exact_regeneration fast CLASSES mhd TARGETS gen_nonnested)
    add_test(NAME reduced_mhd_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_reduced_mhd>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_reduced_mhd_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/reduced-mhd-regeneration
        -DLEAF=milca_reduced_mhd_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(reduced_mhd_leaf_regeneration fast CLASSES mhd
        TARGETS gen_reduced_mhd)
    add_test(NAME metriplectic_identities_and_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_metriplectic>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_metriplectic_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/metriplectic-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_metriplectic_regeneration.cmake)
    milca_test_labels(metriplectic_identities_and_regeneration fast CLASSES mhd
        TARGETS gen_metriplectic)
    add_test(NAME island_seed_exact_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_island_seed>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_island_seed_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/island-seed-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_island_seed_regeneration.cmake)
    milca_test_labels(island_seed_exact_regeneration fast CLASSES mhd
        TARGETS gen_island_seed)
    add_test(NAME equilibrium_nested_oracle_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_nested_oracles>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_nested_oracle_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/nested-oracle-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_nested_oracle_regeneration.cmake)
    add_test(NAME homma_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_homma>
        -DLEAF=milca_homma_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_homma_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/homma-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_test(NAME fp_relaxation_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_fp_relaxation>
        -DLEAF=milca_fp_relaxation_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_fp_relaxation_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/fp-relaxation-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_test(NAME thermal_screening_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_thermal_screening>
        -DLEAF=milca_thermal_screening_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_thermal_screening_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/thermal-screening-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(thermal_screening_leaves_regeneration fast CLASSES continuum
        TARGETS gen_thermal_screening)
    add_test(NAME spline_fourier_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_spline_fourier_map>
        -DLEAF=milca_spline_fourier_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_spline_fourier_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/spline-fourier-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_test(NAME hot_pressure_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_hot_pressure>
        -DLEAF=milca_hot_pressure_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_hot_pressure_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/hot-pressure-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_test(NAME mrx_beltrami_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_mrx_beltrami>
        -DLEAF=milca_mrx_beltrami_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_mrx_beltrami_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/mrx-beltrami-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(mrx_beltrami_leaves_regeneration fast CLASSES mhd
        TARGETS gen_mrx_beltrami)
    add_test(NAME ideal_map_leaves_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_ideal_map>
        -DLEAF=milca_ideal_map_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_ideal_map_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ideal-map-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_test(NAME winslow_seed_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_winslow_seed>
        -DLEAF=milca_winslow_seed_leaves.f90
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_winslow_seed_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/winslow-seed-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_test(NAME toroidal_profile_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_toroidal_profile>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_toroidal_profile_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/ideal-seed-3d-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_toroidal_profile_regeneration.cmake)
    add_executable(check_response_strip_current gen/check_response_strip_current.f90)
    target_link_libraries(check_response_strip_current PRIVATE milca_gen_support)
    add_test(NAME response_strip_current_exact_identities
        COMMAND check_response_strip_current)
    add_executable(check_homma_derivations gen/check_homma_derivations.f90)
    target_link_libraries(check_homma_derivations PRIVATE milca_gen_support)
    add_test(NAME check_homma_derivations COMMAND check_homma_derivations)
    add_executable(check_resonant_boundary gen/check_resonant_boundary.f90)
    target_link_libraries(check_resonant_boundary PRIVATE milca_gen_support)
    add_test(NAME resonant_boundary_exact_identities COMMAND check_resonant_boundary)
    add_test(NAME equilibrium_curve_chart_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_curve_chart>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_curve_chart_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/curve-chart-regeneration
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_curve_chart_regeneration.cmake)
endif()
# Explicit performance audit; not part of the ordinary correctness gate.
add_executable(benchmark_streaming app/benchmark_streaming.f90)
target_link_libraries(benchmark_streaming PRIVATE milca)
add_executable(benchmark_streaming_comparison app/benchmark_streaming_comparison.f90)
target_link_libraries(benchmark_streaming_comparison PRIVATE milca)
add_executable(homma_reference app/homma_reference.f90)
add_executable(benchmark_fp app/benchmark_fp.f90)
target_link_libraries(benchmark_fp PRIVATE milca)
add_executable(fp_relaxation app/fp_relaxation.f90)
target_link_libraries(fp_relaxation PRIVATE milca milca_io)
add_executable(screening_moments app/screening_moments.f90)
target_link_libraries(screening_moments PRIVATE milca milca_io)
add_executable(benchmark_transport app/benchmark_transport.f90)
target_link_libraries(benchmark_transport PRIVATE milca)
add_executable(benchmark_slab_oscillation app/benchmark_slab_oscillation.f90)
target_link_libraries(benchmark_slab_oscillation PRIVATE milca)

add_executable(benchmark_fermi_gas app/benchmark_fermi_gas.f90)
target_link_libraries(benchmark_fermi_gas PRIVATE milca)
add_executable(benchmark_quantum_cutoff app/benchmark_quantum_cutoff.f90)
target_link_libraries(benchmark_quantum_cutoff PRIVATE milca)
add_executable(benchmark_ocp app/benchmark_ocp.f90)
target_link_libraries(benchmark_ocp PRIVATE milca)
# The periodic OCP demos run independent ensemble members on OpenMP threads;
# the library is reentrant (no module state) and compiled with automatic
# locals (-frecursive) so that concurrent calls do not share scratch.
foreach(example ocp_oscillation ocp_shielding)
    add_executable(${example}_demo app/${example}_demo.f90)
    target_link_libraries(${example}_demo PRIVATE milca fortplot)
    if(OpenMP_Fortran_FOUND)
        target_link_libraries(${example}_demo PRIVATE OpenMP::OpenMP_Fortran)
    endif()
endforeach()

# P1g: tree-level QED, Feynman-rule amplitudes against generated closed forms
# (docs/qed-radiation.md).
if(MILCA_FORTSYM_BUILD)
    add_executable(gen_radiation_reaction gen/gen_radiation_reaction.f90)
    target_link_libraries(gen_radiation_reaction PRIVATE milca_gen_support)
    add_test(NAME radiation_reaction_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_radiation_reaction>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_radiation_reaction_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/radiation-reaction-regeneration
        -DLEAF=milca_radiation_reaction_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_fusion_reactivity gen/gen_fusion_reactivity.f90)
    target_link_libraries(gen_fusion_reactivity PRIVATE milca_gen_support)
    add_test(NAME fusion_reactivity_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_fusion_reactivity>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_fusion_reactivity_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/fusion-reactivity-regeneration
        -DLEAF=milca_fusion_reactivity_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_edge_background gen/gen_edge_background.f90)
    target_link_libraries(gen_edge_background PRIVATE milca_gen_support)
    add_test(NAME edge_background_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_edge_background>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_edge_background_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/edge-background-regeneration
        -DLEAF=milca_edge_background_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_edge_transport gen/gen_edge_transport.f90)
    target_link_libraries(gen_edge_transport PRIVATE milca_gen_support)
    add_test(NAME edge_transport_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_edge_transport>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_edge_transport_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/edge-transport-regeneration
        -DLEAF=milca_edge_transport_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_divertor_detachment gen/gen_divertor_detachment.f90)
    target_link_libraries(gen_divertor_detachment PRIVATE milca_gen_support)
    add_test(NAME divertor_detachment_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_divertor_detachment>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_divertor_detachment_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/divertor-detachment-regeneration
        -DLEAF=milca_divertor_detachment_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_operating_map gen/gen_operating_map.f90)
    target_link_libraries(gen_operating_map PRIVATE milca_gen_support)
    add_test(NAME operating_map_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_operating_map>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_operating_map_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/operating-map-regeneration
        -DLEAF=milca_operating_map_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_edge_torus_orbit gen/gen_edge_torus_orbit.f90)
    target_link_libraries(gen_edge_torus_orbit PRIVATE milca_gen_support)
    add_test(NAME edge_torus_orbit_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_edge_torus_orbit>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_edge_torus_orbit_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/edge-torus-orbit-regeneration
        -DLEAF=milca_edge_torus_orbit_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_gk_tube gen/gen_gk_tube.f90)
    target_link_libraries(gen_gk_tube PRIVATE milca_gen_support)
    foreach(language f90 cuh)
        add_test(NAME gk_tube_leaf_regeneration_${language} COMMAND ${CMAKE_COMMAND}
            -DGENERATOR=$<TARGET_FILE:gen_gk_tube>
            -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_gk_tube_leaves.${language}
            -DWORK=${CMAKE_BINARY_DIR}/gk-tube-regeneration-${language}
            -DLEAF=milca_gk_tube_leaves.${language}
            -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
        milca_test_labels(gk_tube_leaf_regeneration_${language} fast CLASSES continuum TARGETS gen_gk_tube)
    endforeach()
    add_test(NAME gk_tube_batch_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_gk_tube>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_gk_tube_batch.f90
        -DWORK=${CMAKE_BINARY_DIR}/gk-tube-regeneration-batch
        -DLEAF=milca_gk_tube_batch.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    milca_test_labels(gk_tube_batch_regeneration fast CLASSES continuum TARGETS gen_gk_tube)
    add_executable(gen_edge_divertor gen/gen_edge_divertor.f90)
    target_link_libraries(gen_edge_divertor PRIVATE milca_gen_support)
    add_test(NAME edge_divertor_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_edge_divertor>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_edge_divertor_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/edge-divertor-regeneration
        -DLEAF=milca_edge_divertor_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_edge_loop gen/gen_edge_loop.f90)
    target_link_libraries(gen_edge_loop PRIVATE milca_gen_support)
    add_test(NAME edge_loop_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_edge_loop>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_edge_loop_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/edge-loop-regeneration
        -DLEAF=milca_edge_loop_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_landau_ring gen/gen_landau_ring.f90)
    target_link_libraries(gen_landau_ring PRIVATE milca_gen_support)
    add_test(NAME landau_ring_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_landau_ring>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_landau_ring_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/landau-ring-regeneration
        -DLEAF=milca_landau_ring_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_pellet gen/gen_pellet.f90)
    target_link_libraries(gen_pellet PRIVATE milca_gen_support)
    add_test(NAME pellet_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_pellet>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_pellet_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/pellet-regeneration
        -DLEAF=milca_pellet_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_neutron_load gen/gen_neutron_load.f90)
    target_link_libraries(gen_neutron_load PRIVATE milca_gen_support)
    add_test(NAME neutron_load_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_neutron_load>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_neutron_load_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/neutron-load-regeneration
        -DLEAF=milca_neutron_load_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_magnets gen/gen_magnets.f90)
    target_link_libraries(gen_magnets PRIVATE milca_gen_support)
    add_test(NAME magnet_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_magnets>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_magnet_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/magnets-regeneration
        -DLEAF=milca_magnet_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_plant gen/gen_plant.f90)
    target_link_libraries(gen_plant PRIVATE milca_gen_support)
    add_test(NAME plant_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_plant>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_plant_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/plant-regeneration
        -DLEAF=milca_plant_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_edge_atomic gen/gen_edge_atomic.f90)
    target_link_libraries(gen_edge_atomic PRIVATE milca_gen_support)
    add_test(NAME edge_atomic_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_edge_atomic>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_edge_atomic_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/edge-atomic-regeneration
        -DLEAF=milca_edge_atomic_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_edge_impurity gen/gen_edge_impurity.f90)
    target_link_libraries(gen_edge_impurity PRIVATE milca_gen_support)
    add_test(NAME edge_impurity_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_edge_impurity>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_edge_impurity_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/edge-impurity-regeneration
        -DLEAF=milca_edge_impurity_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_test(NAME edge_impurity_cuda_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_edge_impurity>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_edge_impurity_leaves.cuh
        -DWORK=${CMAKE_BINARY_DIR}/edge-impurity-cuda-regeneration
        -DLEAF=milca_edge_impurity_leaves.cuh
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_beliaev_budker gen/gen_beliaev_budker.f90)
    target_link_libraries(gen_beliaev_budker PRIVATE milca_gen_support)
    add_test(NAME beliaev_budker_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_beliaev_budker>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_beliaev_budker_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/beliaev-budker-regeneration
        -DLEAF=milca_beliaev_budker_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
    add_executable(gen_qed gen/gen_qed.f90)
    target_link_libraries(gen_qed PRIVATE milca_gen_support)
    add_test(NAME qed_leaf_regeneration COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:gen_qed>
        -DEXPECTED=${CMAKE_SOURCE_DIR}/src/generated/milca_qed_leaves.f90
        -DWORK=${CMAKE_BINARY_DIR}/qed-regeneration
        -DLEAF=milca_qed_leaves.f90
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_leaf_regeneration.cmake)
endif()
target_sources(milca_quantum PRIVATE src/generated/milca_radiation_reaction_leaves.f90)
set_source_files_properties(src/generated/milca_radiation_reaction_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
# Reactions of the fuel (docs/fuel-mixture.md), below the 0-D and the profile balance that use them
target_sources(milca_core PRIVATE src/generated/milca_fusion_reactivity_leaves.f90
    src/core/fusion_channels.f90 src/core/coulomb_logarithm.f90 src/core/beam_fusion.f90
    src/generated/milca_beam_fusion_leaves.f90
    src/quantum/fusion_reactivity.f90)
set_source_files_properties(src/generated/milca_fusion_reactivity_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_fusion_reactivity test/test_fusion_reactivity.f90)
target_link_libraries(test_fusion_reactivity PRIVATE milca)
add_test(NAME fusion_reactivity COMMAND test_fusion_reactivity)
add_executable(test_fusion_beam_target test/test_fusion_beam_target.f90)
target_link_libraries(test_fusion_beam_target PRIVATE milca)
add_test(NAME fusion_beam_target COMMAND test_fusion_beam_target)
target_sources(milca_quantum PRIVATE src/generated/milca_qed_leaves.f90
    src/quantum/qed_tree.f90 src/quantum/qed_bremsstrahlung.f90 src/quantum/qed_thermal.f90
    src/quantum/pair_equilibrium.f90 src/quantum/strong_field.f90
    src/quantum/hydrogenic_recombination.f90 src/quantum/cyclotron_emission.f90
    src/quantum/synchrotron_transport.f90
    src/quantum/thermal_compton.f90 src/quantum/fuzzy_dark_matter.f90)
set_source_files_properties(src/generated/milca_qed_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
set_source_files_properties(src/generated/milca_beliaev_budker_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_beliaev_budker test/test_beliaev_budker.f90)
target_link_libraries(test_beliaev_budker PRIVATE milca)
add_test(NAME beliaev_budker_coefficients COMMAND test_beliaev_budker)
add_executable(test_ou_susceptibility test/test_ou_susceptibility.f90)
target_link_libraries(test_ou_susceptibility PRIVATE milca)
add_test(NAME ou_susceptibility COMMAND test_ou_susceptibility)
add_executable(test_kinetic_layer_window test/test_kinetic_layer_window.f90)
target_link_libraries(test_kinetic_layer_window PRIVATE milca)
add_test(NAME kinetic_layer_window COMMAND test_kinetic_layer_window)
add_executable(test_kinetic_layer_cylinder test/test_kinetic_layer_cylinder.f90)
target_link_libraries(test_kinetic_layer_cylinder PRIVATE milca)
add_test(NAME kinetic_layer_cylinder COMMAND test_kinetic_layer_cylinder)
add_executable(test_kinetic_layer_delta test/test_kinetic_layer_delta.f90)
target_link_libraries(test_kinetic_layer_delta PRIVATE milca milca_mhd)
add_test(NAME kinetic_layer_delta COMMAND test_kinetic_layer_delta)
add_executable(test_kinetic_layer_torque test/test_kinetic_layer_torque.f90)
target_link_libraries(test_kinetic_layer_torque PRIVATE milca)
add_test(NAME kinetic_layer_torque COMMAND test_kinetic_layer_torque)
add_executable(test_kinetic_layer_match test/test_kinetic_layer_match.f90)
target_link_libraries(test_kinetic_layer_match PRIVATE milca)
add_test(NAME kinetic_layer_match COMMAND test_kinetic_layer_match)
add_executable(test_toroidal_momentum test/test_toroidal_momentum.f90)
target_link_libraries(test_toroidal_momentum PRIVATE milca_continuum)
set_source_files_properties(src/generated/milca_toroidal_momentum_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_test(NAME toroidal_momentum_shell_balance COMMAND test_toroidal_momentum)
milca_test_labels(toroidal_momentum_shell_balance fast CLASSES continuum
    TARGETS test_toroidal_momentum)
add_executable(test_jeans test/test_jeans.f90)
target_link_libraries(test_jeans PRIVATE milca)
add_test(NAME jeans_instability COMMAND test_jeans)
add_executable(test_qed_tree test/test_qed_tree.f90)
target_link_libraries(test_qed_tree PRIVATE milca)
add_test(NAME qed_tree_level COMMAND test_qed_tree)
add_executable(test_qed_bremsstrahlung test/test_qed_bremsstrahlung.f90)
target_link_libraries(test_qed_bremsstrahlung PRIVATE milca)
add_test(NAME qed_bremsstrahlung COMMAND test_qed_bremsstrahlung)
add_executable(test_qed_bremsstrahlung_rates test/test_qed_bremsstrahlung_rates.f90)
target_link_libraries(test_qed_bremsstrahlung_rates PRIVATE milca)
add_test(NAME qed_bremsstrahlung_rates COMMAND test_qed_bremsstrahlung_rates)
add_executable(test_radiation_reaction test/test_radiation_reaction.f90)
target_link_libraries(test_radiation_reaction PRIVATE milca)
add_test(NAME radiation_reaction COMMAND test_radiation_reaction)
add_executable(test_qed_thermal test/test_qed_thermal.f90)
target_link_libraries(test_qed_thermal PRIVATE milca)
add_test(NAME qed_thermal COMMAND test_qed_thermal)
add_executable(test_pair_equilibrium test/test_pair_equilibrium.f90)
target_link_libraries(test_pair_equilibrium PRIVATE milca)
add_test(NAME pair_equilibrium COMMAND test_pair_equilibrium)
add_executable(test_qed_elwert test/test_qed_elwert.f90)
target_link_libraries(test_qed_elwert PRIVATE milca)
add_test(NAME qed_elwert COMMAND test_qed_elwert)
add_executable(test_strong_field test/test_strong_field.f90)
target_link_libraries(test_strong_field PRIVATE milca)
add_test(NAME strong_field_emission COMMAND test_strong_field)
add_executable(test_positronium_formation test/test_positronium_formation.f90)
target_link_libraries(test_positronium_formation PRIVATE milca)
add_test(NAME positronium_formation COMMAND test_positronium_formation)
add_executable(test_cyclotron_emission test/test_cyclotron_emission.f90)
target_link_libraries(test_cyclotron_emission PRIVATE milca)
add_test(NAME cyclotron_emission COMMAND test_cyclotron_emission)
add_executable(test_synchrotron_transport test/test_synchrotron_transport.f90)
target_link_libraries(test_synchrotron_transport PRIVATE milca)
add_test(NAME synchrotron_transport COMMAND test_synchrotron_transport)
add_executable(test_thermal_compton test/test_thermal_compton.f90)
target_link_libraries(test_thermal_compton PRIVATE milca)
add_test(NAME thermal_compton COMMAND test_thermal_compton)
add_executable(test_plummer test/test_plummer.f90)
target_link_libraries(test_plummer PRIVATE milca)
add_test(NAME plummer_equilibrium COMMAND test_plummer)
add_executable(test_fuzzy_soliton test/test_fuzzy_soliton.f90)
target_link_libraries(test_fuzzy_soliton PRIVATE milca)
add_test(NAME fuzzy_dark_matter_soliton COMMAND test_fuzzy_soliton)
# QUMOND: two axisymmetric P1 Poisson solves on FortSparse factors.
target_sources(milca_continuum PRIVATE src/continuum/qumond.f90)
add_executable(test_qumond test/test_qumond.f90)
target_link_libraries(test_qumond PRIVATE milca)
add_test(NAME qumond_limits COMMAND test_qumond)
add_executable(test_qed_ee_power test/test_qed_ee_power.f90)
target_link_libraries(test_qed_ee_power PRIVATE milca)
add_test(NAME qed_ee_power COMMAND test_qed_ee_power)

# Campaign Q3/Q8: finite-N ideal fermion ensembles and relativistic Fermi EOS.
if(MILCA_FORTSYM_BUILD)
    foreach(generator relativistic_fermi fermion_ensemble)
        add_executable(gen_${generator} gen/gen_${generator}.f90)
        target_link_libraries(gen_${generator} PRIVATE milca_gen_support)
    endforeach()
endif()
target_sources(milca_quantum PRIVATE src/generated/milca_relativistic_fermi_leaves.f90)
set_source_files_properties(src/generated/milca_relativistic_fermi_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_relativistic_fermi_gas test/test_relativistic_fermi_gas.f90)
target_link_libraries(test_relativistic_fermi_gas PRIVATE milca)
add_test(NAME relativistic_fermi_gas_oracles COMMAND test_relativistic_fermi_gas)
add_executable(test_fermi_gas_cold test/test_fermi_gas_cold.f90)
target_link_libraries(test_fermi_gas_cold PRIVATE milca)
add_test(NAME fermi_gas_cold_sommerfeld COMMAND test_fermi_gas_cold)
target_sources(milca_quantum PRIVATE src/generated/milca_fermion_ensemble_leaves.f90
    src/quantum/fermion_ensemble.f90)
set_source_files_properties(src/generated/milca_fermion_ensemble_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_fermion_ensemble test/test_fermion_ensemble.f90)
target_link_libraries(test_fermion_ensemble PRIVATE milca)
add_test(NAME fermion_ensemble_oracles COMMAND test_fermion_ensemble)
add_executable(fermion_ensemble_demo app/fermion_ensemble_demo.f90)
target_link_libraries(fermion_ensemble_demo PRIVATE milca fortplot)
add_executable(relativistic_fermi_demo app/relativistic_fermi_demo.f90)
target_link_libraries(relativistic_fermi_demo PRIVATE milca fortplot)

# Campaign F5: namelist configuration in, NetCDF-4/HDF5 result with embedded
# literal/resolved configuration and provenance out (src/apps/result_io.f90).
# Physics stays in milca; only milca_io and applications see FortIO.
set(milca_build_info_inc ${CMAKE_BINARY_DIR}/result_include/milca_build_info.inc)
string(TOUPPER "${CMAKE_BUILD_TYPE}" milca_build_type_upper)
add_custom_target(milca_build_info
    COMMAND ${CMAKE_COMMAND} -DMILCA_SOURCE_DIR=${CMAKE_SOURCE_DIR}
        -DMILCA_INFO_OUTPUT=${milca_build_info_inc}
        -DMILCA_BUILD_TYPE=${CMAKE_BUILD_TYPE}
        "-DMILCA_BUILD_FLAGS=${CMAKE_Fortran_FLAGS} ${CMAKE_Fortran_FLAGS_${milca_build_type_upper}}"
        "-DMILCA_BUILD_COMPILER=${CMAKE_Fortran_COMPILER_ID} ${CMAKE_Fortran_COMPILER_VERSION}"
        -DMILCA_FORTSYM_REVISION=${MILCA_FORTSYM_REVISION}
        -DMILCA_FORTNUM_REVISION=${MILCA_FORTNUM_REVISION}
        -DMILCA_FORTOPT_REVISION=${MILCA_FORTOPT_REVISION}
        -DMILCA_FORTPLOT_REVISION=${MILCA_FORTPLOT_REVISION}
        -DMILCA_FORTIO_REVISION=${MILCA_FORTIO_REVISION}
        -DMILCA_FORTFEM_REVISION=${MILCA_FORTFEM_REVISION}
        -DMILCA_FORTSPARSE_REVISION=${MILCA_FORTSPARSE_REVISION}
        -DMILCA_LIBNEO_REVISION=${MILCA_LIBNEO_REVISION}
        -P ${CMAKE_SOURCE_DIR}/cmake/milca_build_info.cmake
    BYPRODUCTS ${milca_build_info_inc} VERBATIM)
add_library(milca_io src/apps/result_io.f90 src/apps/periodic_pair_config.f90
    src/apps/animation_export.f90 src/apps/mgrid_file.f90 src/apps/edge_impurity_file.f90)
add_dependencies(milca_io milca_build_info)
# NTV field lines from Boozer files: composes the equilibrium reader with the
# continuum kernel, so it lives in the application layer.
add_library(milca_ntv_geometry src/apps/ntv_boozer_line.f90 src/apps/ntv_orbit_geometry.f90
    src/apps/ntv_hp_line.f90
    src/generated/milca_ntv_boozer_leaves.f90 src/apps/ntv_device.f90
    src/apps/dk_surface_device.f90 src/continuum/neoclassical_mc.f90
    src/generated/milca_neoclassical_mc_leaves.f90)
target_link_libraries(milca_ntv_geometry PUBLIC milca)
if(MILCA_ENABLE_OPENMP)
    target_link_libraries(milca_ntv_geometry PUBLIC OpenMP::OpenMP_Fortran)
endif()
add_executable(dk_surface_profile app/dk_surface_profile.f90)
target_link_libraries(dk_surface_profile PRIVATE milca_ntv_geometry)
add_executable(dk_surface_impurity app/dk_surface_impurity.f90)
target_link_libraries(dk_surface_impurity PRIVATE milca_ntv_geometry)
add_executable(dk_ambipolar_profile app/dk_ambipolar_profile.f90)
target_link_libraries(dk_ambipolar_profile PRIVATE milca_ntv_geometry)
add_executable(dk_energy_table app/dk_energy_table.f90)
target_link_libraries(dk_energy_table PRIVATE milca_ntv_geometry)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/dk-programs)
add_test(NAME dk_programs COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_dk_programs.sh
    $<TARGET_FILE:dk_ambipolar_profile> $<TARGET_FILE:dk_energy_table>
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/dk-programs)
set_tests_properties(dk_programs PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(dk_programs fast CLASSES continuum TARGETS dk_ambipolar_profile dk_energy_table)
add_executable(neoclassical_mc app/neoclassical_mc.f90)
target_link_libraries(neoclassical_mc PRIVATE milca_ntv_geometry)
add_executable(test_neoclassical_mc test/test_neoclassical_mc.f90)
target_link_libraries(test_neoclassical_mc PRIVATE milca_ntv_geometry)
foreach(check local global source energy errors logarithm)
    add_test(NAME neoclassical_mc_${check} COMMAND test_neoclassical_mc ${check})
    set_tests_properties(neoclassical_mc_${check} PROPERTIES PROCESSORS 4
        ENVIRONMENT OMP_NUM_THREADS=4)
endforeach()
milca_test_labels(neoclassical_mc_local fast CLASSES continuum TARGETS test_neoclassical_mc)
milca_test_labels(neoclassical_mc_errors fast CLASSES continuum TARGETS test_neoclassical_mc)
milca_test_labels(neoclassical_mc_logarithm fast CLASSES continuum TARGETS test_neoclassical_mc)
milca_test_labels(neoclassical_mc_energy fast CLASSES continuum TARGETS test_neoclassical_mc)
milca_test_labels(neoclassical_mc_source slow CLASSES continuum TARGETS test_neoclassical_mc)
milca_test_labels(neoclassical_mc_global slow CLASSES continuum TARGETS test_neoclassical_mc)
add_executable(test_dk_surface_device test/test_dk_surface_device.f90)
target_link_libraries(test_dk_surface_device PRIVATE milca_ntv_geometry)
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/data/dk_surface_helical_sfincs.txt")
    add_test(NAME dk_surface_device_sfincs COMMAND test_dk_surface_device sfincs
        ${MILCA_DATA_DIR}/test/data/dk_surface_helical_sfincs.txt)
endif()
milca_test_labels(dk_surface_device_sfincs slow CLASSES apps TARGETS test_dk_surface_device)
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/data/dk_surface_helical_ephi1_sfincs.txt")
    add_test(NAME dk_surface_device_sfincs_phi1 COMMAND test_dk_surface_device sfincs_phi1
        ${MILCA_DATA_DIR}/test/data/dk_surface_helical_ephi1_sfincs.txt)
endif()
milca_test_labels(dk_surface_device_sfincs_phi1 slow CLASSES apps
    TARGETS test_dk_surface_device)
foreach(check geometry helical)
    add_test(NAME dk_surface_device_${check} COMMAND test_dk_surface_device ${check})
    milca_test_labels(dk_surface_device_${check} fast CLASSES apps
        TARGETS test_dk_surface_device)
endforeach()
add_executable(ntv_profile app/ntv_profile.f90)
target_link_libraries(ntv_profile PRIVATE milca_ntv_geometry)
add_executable(kl_cylinder app/kl_cylinder.f90)
target_link_libraries(kl_cylinder PRIVATE milca)
add_executable(kl_profiles app/kl_profiles.f90)
target_link_libraries(kl_profiles PRIVATE milca)
add_executable(kl_torque_balance app/kl_torque_balance.f90)
target_link_libraries(kl_torque_balance PRIVATE milca)
add_executable(kl_layer_match app/kl_layer_match.f90)
target_link_libraries(kl_layer_match PRIVATE milca)
add_executable(ntv_axisymmetric_profile app/ntv_axisymmetric_profile.f90)
target_link_libraries(ntv_axisymmetric_profile PRIVATE milca_ntv_geometry)
add_executable(ntv_indicator_profile app/ntv_indicator_profile.f90)
target_link_libraries(ntv_indicator_profile PRIVATE milca_ntv_geometry)
add_executable(test_ntv_orbit_geometry test/test_ntv_orbit_geometry.f90)
target_link_libraries(test_ntv_orbit_geometry PRIVATE milca_ntv_geometry)
add_test(NAME ntv_orbit_geometry_thin COMMAND test_ntv_orbit_geometry)
milca_test_labels(ntv_orbit_geometry_thin fast CLASSES apps TARGETS test_ntv_orbit_geometry)
add_test(NAME ntv_orbit_geometry_thin_negative COMMAND test_ntv_orbit_geometry thin_negative)
milca_test_labels(ntv_orbit_geometry_thin_negative fast CLASSES apps
    TARGETS test_ntv_orbit_geometry)
add_test(NAME ntv_orbit_geometry_liouville COMMAND test_ntv_orbit_geometry liouville)
milca_test_labels(ntv_orbit_geometry_liouville fast CLASSES apps TARGETS test_ntv_orbit_geometry)
# The energy-coupled kernel on orbit geometries: a geometry and mesh per
# speed node, seconds to minutes each.
foreach(check energy_lorentz energy_manufactured energy_floor energy_width energy_mixed
        energy_conservation energy_electrons)
    add_test(NAME ntv_orbit_geometry_${check} COMMAND test_ntv_orbit_geometry ${check})
    milca_test_labels(ntv_orbit_geometry_${check} slow CLASSES apps
        TARGETS test_ntv_orbit_geometry)
endforeach()
add_executable(test_ntv_device test/test_ntv_device.f90)
target_link_libraries(test_ntv_device PRIVATE milca_ntv_geometry)
# One case per check: run together they took 13 minutes.
foreach(check lorentz_limit preconditioned_sweep energy_coupled offset_rotation
        failed_surface force_balance indicators hp_thin_matches_legendre
        orbit_width_thin orbit_width_lost orbit_width_deposit_thin
        orbit_width_deposit_narrow)
    add_test(NAME ntv_device_${check} COMMAND test_ntv_device ${check})
    milca_test_labels(ntv_device_${check} fast CLASSES apps TARGETS test_ntv_device)
endforeach()
foreach(check hp_adaptive orbit_width_deposit_adaptive)
    add_test(NAME ntv_device_${check} COMMAND test_ntv_device ${check})
    milca_test_labels(ntv_device_${check} slow CLASSES apps TARGETS test_ntv_device)
    set_tests_properties(ntv_device_${check} PROPERTIES PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_test(NAME ntv_device_chart_invariance COMMAND test_ntv_device chart_invariance)
milca_test_labels(ntv_device_chart_invariance fast CLASSES apps TARGETS test_ntv_device)
add_test(NAME ntv_device_orbit_width_coupled COMMAND test_ntv_device orbit_width_coupled)
add_test(NAME ntv_device_orbit_width_edge_node COMMAND test_ntv_device orbit_width_edge_node)
add_test(NAME ntv_device_orbit_width_slow_node COMMAND test_ntv_device orbit_width_slow_node)
milca_test_labels(ntv_device_orbit_width_slow_node slow CLASSES apps TARGETS test_ntv_device)
milca_test_labels(ntv_device_orbit_width_edge_node slow CLASSES apps TARGETS test_ntv_device)
milca_test_labels(ntv_device_orbit_width_coupled slow CLASSES apps TARGETS test_ntv_device)
add_executable(test_ntv_boozer_line test/test_ntv_boozer_line.f90)
target_link_libraries(test_ntv_boozer_line PRIVATE milca_ntv_geometry)
add_test(NAME ntv_boozer_line COMMAND test_ntv_boozer_line)
milca_test_labels(ntv_boozer_line fast CLASSES apps TARGETS test_ntv_boozer_line)
target_include_directories(milca_io PRIVATE ${CMAKE_BINARY_DIR}/result_include)
target_link_libraries(milca_io PUBLIC milca fortio::fortio)
target_compile_options(milca_io PRIVATE -Wall -Wextra)
# Foreign equilibrium inputs (GVEC, DESC, SPECTRE, VMEC) to nested_equilibrium's
# namelist (docs/equilibrium-import.md).
add_library(milca_importers src/import/import_text.f90 src/import/equilibrium_import.f90
    src/import/import_vmec.f90 src/import/import_gvec.f90 src/import/import_desc_spectre.f90
    src/import/import_any.f90 src/import/vmec_state.f90)
target_link_libraries(milca_importers PUBLIC fortnum fortio::fortio)
target_compile_options(milca_importers PRIVATE -Wall -Wextra)
add_executable(milca_import app/milca_import.f90)
target_link_libraries(milca_import PRIVATE milca_importers)
# Multi-region relaxed equilibrium from a SPECTRE input (docs/equilibrium-mrxmhd.md).
add_executable(milca_mrxmhd app/milca_mrxmhd.f90)
target_link_libraries(milca_mrxmhd PRIVATE milca milca_importers)
add_test(NAME mrx_error_band COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:milca_mrxmhd>
    -DDIR=${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/mrxmhd -DWORK=${CMAKE_CURRENT_BINARY_DIR}/mrx_error_band
    -DREFERENCE=3098642 -P ${CMAKE_CURRENT_SOURCE_DIR}/test/check_mrx_band.cmake)
set_tests_properties(mrx_error_band PROPERTIES TIMEOUT 900 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
milca_test_labels(mrx_error_band slow CLASSES mhd TARGETS milca_mrxmhd)
add_executable(test_equilibrium_import test/test_equilibrium_import.f90)
target_link_libraries(test_equilibrium_import PRIVATE milca_importers)
add_test(NAME equilibrium_import COMMAND test_equilibrium_import
    ${CMAKE_BINARY_DIR}/equilibrium-import-test)
milca_test_labels(equilibrium_import fast CLASSES apps TARGETS test_equilibrium_import)
# Every application reads --config FILE and writes output/<name>.nc.
foreach(application milca_demo steady_laboratory_demo transport_demo
        streaming_comparison_demo streaming_moments_demo debye_sphere_demo
        slab_oscillation_demo shielding_dynamics_demo interaction_demo
        microscopic_cloud_demo quantum_reference_demo classical_pair_demo
        fermion_ensemble_demo relativistic_fermi_demo formal_krook_certificate
        benchmark_streaming benchmark_streaming_comparison benchmark_fp
        benchmark_transport benchmark_slab_oscillation benchmark_fermi_gas
        benchmark_quantum_cutoff jellium_cell_demo coulomb_encounter_demo fp_relaxation
        benchmark_ocp ocp_oscillation_demo ocp_shielding_demo homma_reference
        screening_moments)
    target_link_libraries(${application} PRIVATE milca_io)
endforeach()
# Detachment from the balance along one field line (docs/divertor-detachment.md).
add_executable(divertor_detachment app/divertor_detachment.f90)
target_link_libraries(divertor_detachment PRIVATE milca_core)
foreach(case asdex_upgrade island_divertor)
    add_test(NAME divertor_detachment_${case} COMMAND divertor_detachment
        ${CMAKE_SOURCE_DIR}/examples/divertor-detachment/${case}.nml)
    milca_test_labels(divertor_detachment_${case} fast CLASSES core apps
        TARGETS divertor_detachment)
endforeach()
# Heat flux by hand from Ampere's law and the width of Eich (2013), concentration of the version
# of 2026-12-27 that agrees with github.com/cfs-energy/extended-lengyel.
set_tests_properties(divertor_detachment_asdex_upgrade PROPERTIES PASS_REGULAR_EXPRESSION
    "flux +4\\.48[0-9]E.08.*concentration +8\\.(09|10)[0-9]+E-02")
# The balance has no momentum loss, so an island divertor gets no model range.
set_tests_properties(divertor_detachment_island_divertor PROPERTIES PASS_REGULAR_EXPRESSION
    "OUTSIDE VALIDITY" FAIL_REGULAR_EXPRESSION "model range")
# B1 edge background writer (docs/edge-background.md).
add_executable(edge_background app/edge_background.f90)
target_link_libraries(edge_background PRIVATE milca_core milca_io)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-background-app)
add_test(NAME edge_background_app COMMAND edge_background
    --config ${CMAKE_SOURCE_DIR}/test/edge_background_torus.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-background-app)
set_tests_properties(edge_background_app PROPERTIES FIXTURES_SETUP edge_background_file)
add_executable(test_edge_background_file test/test_edge_background_file.f90)
target_link_libraries(test_edge_background_file PRIVATE milca_io)
add_test(NAME edge_background_file COMMAND test_edge_background_file
    ${CMAKE_BINARY_DIR}/edge-background-app/output/edge_background.nc)
set_tests_properties(edge_background_file PROPERTIES FIXTURES_REQUIRED edge_background_file)
# Trace impurities on B1 slab files at two resolutions (docs/edge-impurities.md).
foreach(nodes 33 129)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-background-slab-${nodes})
    add_test(NAME edge_background_slab_${nodes}_app COMMAND edge_background
        --config ${CMAKE_SOURCE_DIR}/test/edge_background_slab_${nodes}.nml
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-background-slab-${nodes})
    set_tests_properties(edge_background_slab_${nodes}_app PROPERTIES
        FIXTURES_SETUP edge_background_slab)
endforeach()
add_executable(test_edge_impurity_file test/test_edge_impurity_file.f90)
target_link_libraries(test_edge_impurity_file PRIVATE milca_core milca_io)
add_test(NAME edge_impurity_file COMMAND test_edge_impurity_file
    ${CMAKE_BINARY_DIR}/edge-background-slab-33/output/edge_background.nc
    ${CMAKE_BINARY_DIR}/edge-background-slab-129/output/edge_background.nc)
set_tests_properties(edge_impurity_file PROPERTIES FIXTURES_REQUIRED edge_background_slab
    PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
# Trace-impurity application on the 33-node slab file, run twice: the
# repeat test compares the two results.
add_executable(edge_impurity app/edge_impurity.f90)
target_link_libraries(edge_impurity PRIVATE milca_core milca_mhd milca_io)
foreach(run 1 2)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-impurity-app-${run})
    add_test(NAME edge_impurity_app_${run} COMMAND edge_impurity
        --config ${CMAKE_SOURCE_DIR}/test/edge_impurity_slab.nml
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-impurity-app-${run})
    set_tests_properties(edge_impurity_app_${run} PROPERTIES FIXTURES_REQUIRED edge_background_slab
        FIXTURES_SETUP edge_impurity_app PROCESSORS 8
        ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_edge_impurity_app test/test_edge_impurity_app.f90)
target_link_libraries(test_edge_impurity_app PRIVATE milca_mhd milca_io)
add_test(NAME edge_impurity_repeat COMMAND test_edge_impurity_app
    ${CMAKE_BINARY_DIR}/edge-impurity-app-1/output/edge_impurity.nc
    ${CMAKE_BINARY_DIR}/edge-impurity-app-2/output/edge_impurity.nc
    ${CMAKE_BINARY_DIR}/edge-background-slab-33/output/edge_background.nc)
set_tests_properties(edge_impurity_repeat PROPERTIES FIXTURES_REQUIRED edge_impurity_app)
# The same run with its rate coefficients read as tables (flat, equal to
# the constants) through the atomic-data interface.
file(COPY ${CMAKE_SOURCE_DIR}/test/data/edge_impurity_rates DESTINATION ${CMAKE_BINARY_DIR})
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-impurity-app-rates)
add_test(NAME edge_impurity_app_rates COMMAND edge_impurity
    --config ${CMAKE_SOURCE_DIR}/test/edge_impurity_slab_rates.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-impurity-app-rates)
set_tests_properties(edge_impurity_app_rates PROPERTIES FIXTURES_REQUIRED edge_background_slab
    FIXTURES_SETUP edge_impurity_app_rates PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_executable(test_edge_impurity_app_rates test/test_edge_impurity_app_rates.f90)
target_link_libraries(test_edge_impurity_app_rates PRIVATE milca_io)
add_test(NAME edge_impurity_rates COMMAND test_edge_impurity_app_rates
    ${CMAKE_BINARY_DIR}/edge-impurity-app-1/output/edge_impurity.nc
    ${CMAKE_BINARY_DIR}/edge-impurity-app-rates/output/edge_impurity.nc)
set_tests_properties(edge_impurity_rates PROPERTIES
    FIXTURES_REQUIRED "edge_impurity_app;edge_impurity_app_rates")
# The same run with its rate coefficients read from synthetic iso-nuclear
# ADF11 files (scd, acd) of the same data directory.
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-impurity-app-adf11)
add_test(NAME edge_impurity_app_adf11 COMMAND edge_impurity
    --config ${CMAKE_SOURCE_DIR}/test/edge_impurity_slab_adf11.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-impurity-app-adf11)
set_tests_properties(edge_impurity_app_adf11 PROPERTIES FIXTURES_REQUIRED edge_background_slab
    FIXTURES_SETUP edge_impurity_app_adf11 PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_test(NAME edge_impurity_rates_adf11 COMMAND test_edge_impurity_app_rates
    ${CMAKE_BINARY_DIR}/edge-impurity-app-1/output/edge_impurity.nc
    ${CMAKE_BINARY_DIR}/edge-impurity-app-adf11/output/edge_impurity.nc adf11)
set_tests_properties(edge_impurity_rates_adf11 PROPERTIES
    FIXTURES_REQUIRED "edge_impurity_app;edge_impurity_app_adf11")
# A supercritical self-sputtering run reports that no steady state exists
# and writes no result.
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-impurity-app-runaway)
add_test(NAME edge_impurity_app_runaway COMMAND edge_impurity
    --config ${CMAKE_SOURCE_DIR}/test/edge_impurity_slab_runaway.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-impurity-app-runaway)
set_tests_properties(edge_impurity_app_runaway PROPERTIES FIXTURES_REQUIRED edge_background_slab
    PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1"
    PASS_REGULAR_EXPRESSION "edge_impurity: no steady state")
# Thermal wall-load benchmark runner (docs/edge-wall-loads.md).
add_executable(edge_transport app/edge_transport.f90)
target_link_libraries(edge_transport PRIVATE milca_continuum milca_mhd milca_io)
add_test(NAME edge_transport_sn_app COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_edge_transport.sh
    $<TARGET_FILE:edge_transport> ${CMAKE_SOURCE_DIR}/test/edge_transport_sn.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(edge_transport_sn_app PROPERTIES PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4")
add_test(NAME edge_transport_restart_app COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_edge_restart.sh
    $<TARGET_FILE:edge_transport> ${CMAKE_SOURCE_DIR}/test/edge_transport_sn.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
add_test(NAME edge_transport_atoms_app COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_edge_atoms.sh
    $<TARGET_FILE:edge_transport> ${CMAKE_SOURCE_DIR}/test/edge_transport_sn.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
add_test(NAME edge_transport_domain_app COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_edge_domain.sh
    $<TARGET_FILE:edge_transport> ${CMAKE_SOURCE_DIR}/test/edge_transport_sn.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
add_executable(make_edge_cells test/make_edge_cells.f90)
target_link_libraries(make_edge_cells PRIVATE edge_cells_grid milca_mhd)
add_test(NAME edge_transport_cells_app COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_edge_cells.sh
    $<TARGET_FILE:edge_transport> ${CMAKE_SOURCE_DIR}/test/edge_transport_sn.nml
    $<TARGET_FILE:make_edge_cells>
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(edge_transport_cells_app PROPERTIES PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4")
set_tests_properties(edge_transport_domain_app PROPERTIES PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4")
set_tests_properties(edge_transport_atoms_app PROPERTIES PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4")
set_tests_properties(edge_transport_restart_app PROPERTIES PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(edge_divertor app/edge_divertor.f90)
target_link_libraries(edge_divertor PRIVATE milca_continuum milca_quantum milca_io)
add_test(NAME edge_divertor_sn_app COMMAND edge_divertor
    --config ${CMAKE_SOURCE_DIR}/test/edge_divertor_sn_small.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(edge_divertor_sn_app PROPERTIES PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8")
add_test(NAME edge_divertor_loads_app COMMAND sh ${CMAKE_SOURCE_DIR}/test/check_edge_loads.sh
    $<TARGET_FILE:edge_divertor> ${CMAKE_SOURCE_DIR}/test/edge_divertor_loads.nml
    ${CMAKE_SOURCE_DIR}/test/data/edge_impurity_rates
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(edge_divertor_loads_app PROPERTIES PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8")
add_test(NAME edge_divertor_sf_app COMMAND edge_divertor
    --config ${CMAKE_SOURCE_DIR}/test/edge_divertor_sf_small.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(edge_divertor_sf_app PROPERTIES PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8")
# Alternative divertors on free-boundary equilibria (docs/edge-divertor.md):
# gs_free single null, then X-divertor and Super-X continued from it;
# second-null and leg checks; wall loads with 2000 markers and share checks.
set(gs_div_work ${CMAKE_BINARY_DIR}/edge_divertor_gs)
foreach(case sn xd sx)
    add_test(NAME edge_divertor_gs_equilibrium_${case} COMMAND ${CMAKE_COMMAND}
        -DMODE=equilibrium -DCASE=${case} -DGS_FREE=$<TARGET_FILE:gs_free>
        -DSRC=${CMAKE_SOURCE_DIR} -DWORK=${gs_div_work}
        -P ${CMAKE_SOURCE_DIR}/test/edge_divertor_gs.cmake)
    set_tests_properties(edge_divertor_gs_equilibrium_${case} PROPERTIES
        LABELS "edge;slow" PROCESSORS 8 TIMEOUT 3600 ENVIRONMENT "OMP_NUM_THREADS=8")
endforeach()
set_tests_properties(edge_divertor_gs_equilibrium_sn PROPERTIES FIXTURES_SETUP gs_div_sn)
set_tests_properties(edge_divertor_gs_equilibrium_xd edge_divertor_gs_equilibrium_sx PROPERTIES FIXTURES_REQUIRED gs_div_sn
    FIXTURES_SETUP gs_div_shapes)
add_test(NAME edge_divertor_gs_xdivertor COMMAND test_edge_divertor_gs xdivertor
    ${gs_div_work}/xd/mesh.dat 0.002)
add_test(NAME edge_divertor_gs_superx COMMAND test_edge_divertor_gs superx
    ${gs_div_work}/sx/mesh.dat)
add_test(NAME edge_divertor_gs_loads COMMAND ${CMAKE_COMMAND} -DMODE=loads
    -DEDGE=$<TARGET_FILE:edge_divertor> -DSRC=${CMAKE_SOURCE_DIR} -DWORK=${gs_div_work}
    -DMARKERS=2000 "-DGRID=136, 4, 221" "-DFIELD=159, 4, 283"
    -P ${CMAKE_SOURCE_DIR}/test/edge_divertor_gs.cmake)
set_tests_properties(edge_divertor_gs_xdivertor
    edge_divertor_gs_superx edge_divertor_gs_loads PROPERTIES
    FIXTURES_REQUIRED "gs_div_sn;gs_div_shapes" LABELS "edge;slow" PROCESSORS 8
    TIMEOUT 3600 ENVIRONMENT "OMP_NUM_THREADS=8")
# 12000 core seconds, above an hour on the four cores of a nightly runner
set_tests_properties(edge_divertor_gs_loads PROPERTIES TIMEOUT 7200)
add_test(NAME edge_divertor_w7x_app COMMAND bash -c "\"$1\" --or-skip && exec \"$2\" --config \"$3\""
    _ ${CMAKE_SOURCE_DIR}/tools/fetch_coil_data.sh $<TARGET_FILE:edge_divertor>
    ${CMAKE_SOURCE_DIR}/test/edge_divertor_w7x_small.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(edge_divertor_w7x_app PROPERTIES PROCESSORS 8 SKIP_RETURN_CODE 77
    ENVIRONMENT "OMP_NUM_THREADS=8;MILCA_COIL_DATA_DIR=${MILCA_COIL_DATA_DIR}")
add_test(NAME edge_divertor_star_lite_app COMMAND bash -c
    "\"$1\" --or-skip && exec \"$2\" --config \"$3\""
    _ ${CMAKE_SOURCE_DIR}/tools/fetch_coil_data.sh $<TARGET_FILE:edge_divertor>
    ${CMAKE_SOURCE_DIR}/test/edge_divertor_star_lite_small.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(edge_divertor_star_lite_app PROPERTIES PROCESSORS 8 SKIP_RETURN_CODE 77
    ENVIRONMENT "OMP_NUM_THREADS=8;MILCA_COIL_DATA_DIR=${MILCA_COIL_DATA_DIR}")
add_executable(edge_wall_losses app/edge_wall_losses.f90)
target_link_libraries(edge_wall_losses PRIVATE milca_continuum milca_io)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-wall-losses-app)
add_test(NAME edge_wall_losses_app COMMAND edge_wall_losses
    --config ${CMAKE_SOURCE_DIR}/test/edge_wall_losses_slab.nml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-wall-losses-app)
foreach(case torus torus_prompt torus_b1)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/edge-wall-losses-${case})
    add_test(NAME edge_wall_losses_${case}_app COMMAND edge_wall_losses
        --config ${CMAKE_SOURCE_DIR}/test/edge_wall_losses_${case}.nml
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/edge-wall-losses-${case})
endforeach()
add_executable(test_result_io test/test_result_io.f90)
target_link_libraries(test_result_io PRIVATE milca_io)
add_test(NAME result_io_contract
    COMMAND ${CMAKE_COMMAND} -DPROBE=$<TARGET_FILE:test_result_io>
        -DCLASSICAL=$<TARGET_FILE:classical_pair_demo>
        -DQUANTUM=$<TARGET_FILE:quantum_reference_demo>
        -DWORK=${CMAKE_CURRENT_BINARY_DIR}/result_io_check
        -DFORTIO_PIN=${MILCA_FORTIO_REVISION}
        -DFORTSPARSE_PIN=${MILCA_FORTSPARSE_REVISION}
        -DLIBNEO_PIN=${MILCA_LIBNEO_REVISION}
        -P ${CMAKE_SOURCE_DIR}/test/result_io_check.cmake)
add_executable(test_animation_export test/test_animation_export.f90)
target_link_libraries(test_animation_export PRIVATE milca_io)
add_test(NAME animation_export_contract COMMAND test_animation_export
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# Q7: static screening hierarchy and 1X1V Wigner-Poisson (appended block).
add_library(milca_fft
    ${fortnum_SOURCE_DIR}/src/fft/fortnum_fft8_kernel.f90
    ${fortnum_SOURCE_DIR}/src/fft/fortnum_fft.f90)
target_link_libraries(milca_fft PUBLIC milca_ode)
target_sources(milca_quantum PRIVATE
    src/generated/milca_screening_leaves.f90 src/quantum/screening_hierarchy.f90)
# Wigner-Poisson is a phase-space continuum solver sharing the streaming leaves.
target_sources(milca_continuum PRIVATE
    src/generated/milca_wigner_leaves.f90 src/continuum/wigner_dispersion.f90
    src/continuum/wigner_poisson.f90)
set_source_files_properties(src/generated/milca_screening_leaves.f90
    src/generated/milca_wigner_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
target_link_libraries(milca_core PUBLIC milca_fft)
foreach(q7 screening wigner)
    add_executable(${q7}_demo app/${q7}_demo.f90)
    target_link_libraries(${q7}_demo PRIVATE milca milca_io fortplot)
    add_executable(test_${q7} test/test_${q7}.f90)
    target_link_libraries(test_${q7} PRIVATE milca)
    add_test(NAME ${q7}_q7_oracles COMMAND test_${q7})
    if(MILCA_FORTSYM_BUILD)
        add_executable(gen_${q7} gen/gen_${q7}.f90)
        target_link_libraries(gen_${q7} PRIVATE milca_gen_support)
    endif()
endforeach()
# Q5: Hartree/HF/Mermin/TDHF mean-field models of the Q4 jellium cell (appended).
if(MILCA_FORTSYM_BUILD)
    add_executable(gen_mean_field_cell gen/gen_mean_field_cell.f90)
    target_link_libraries(gen_mean_field_cell PRIVATE milca_gen_support)
endif()
target_sources(milca_quantum PRIVATE src/generated/milca_mean_field_cell_leaves.f90
    src/quantum/mean_field_cell.f90)
set_source_files_properties(src/generated/milca_mean_field_cell_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_mean_field_cell test/test_mean_field_cell.f90)
target_link_libraries(test_mean_field_cell PRIVATE milca)
add_test(NAME mean_field_cell_oracles COMMAND test_mean_field_cell)
add_executable(mean_field_cell_demo app/mean_field_cell_demo.f90)
target_link_libraries(mean_field_cell_demo PRIVATE milca milca_io fortplot)
# QG6: quantum binary-collision kernel and hybrid classical/quantum encounters
# (appended block).
if(MILCA_FORTSYM_BUILD)
    add_executable(gen_quantum_collision gen/gen_quantum_collision.f90)
    target_link_libraries(gen_quantum_collision PRIVATE milca_gen_support)
endif()
target_sources(milca_pairs PRIVATE src/generated/milca_quantum_collision_leaves.f90
    src/pairs/quantum_collision_kernel.f90)
set_source_files_properties(src/generated/milca_quantum_collision_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
target_sources(milca_quantum PRIVATE src/quantum/hybrid_encounter.f90)
add_executable(test_quantum_collision test/test_quantum_collision.f90)
target_link_libraries(test_quantum_collision PRIVATE milca)
add_test(NAME quantum_collision_qg6_oracles COMMAND test_quantum_collision)
add_executable(test_hybrid_encounter test/test_hybrid_encounter.f90)
target_link_libraries(test_hybrid_encounter PRIVATE milca)
add_test(NAME hybrid_encounter_qg6_oracles COMMAND test_hybrid_encounter)
add_executable(hybrid_encounter_demo app/hybrid_encounter_demo.f90)
target_link_libraries(hybrid_encounter_demo PRIVATE milca milca_io fortplot)

# Campaign Q2: Gaussian/coherent-sum packet models measured against the Q1
# partial-wave reference (src/quantum/packet_models.f90, docs/packet-models.md).
if(MILCA_FORTSYM_BUILD)
    add_executable(gen_packet_models gen/gen_packet_models.f90)
    target_link_libraries(gen_packet_models PRIVATE milca_gen_support)
endif()
target_sources(milca_quantum PRIVATE src/generated/milca_packet_models_leaves.f90
    src/quantum/gaussian_pair.f90 src/quantum/packet_models.f90)
set_source_files_properties(src/generated/milca_packet_models_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_packet_models test/test_packet_models.f90)
target_link_libraries(test_packet_models PRIVATE milca)
add_test(NAME packet_models_oracles COMMAND test_packet_models)
add_executable(packet_models_demo app/packet_models_demo.f90)
target_link_libraries(packet_models_demo PRIVATE milca fortplot milca_io)

# Campaign H1b: quantum vs classical finite-N pair/three-body correlations
# (docs/quantum-classical-correlations.md).
if(MILCA_FORTSYM_BUILD)
    add_executable(gen_quantum_classical gen/gen_quantum_classical.f90)
    target_link_libraries(gen_quantum_classical PRIVATE milca_gen_support)
endif()
target_sources(milca_pairs PRIVATE src/generated/milca_quantum_classical_leaves.f90
    src/pairs/pair_law.f90)
target_sources(milca_classical PRIVATE src/classical/classical_cell.f90
    src/classical/self_gravity.f90)
target_sources(milca_quantum PRIVATE src/quantum/quantum_pair_cell.f90
    src/quantum/quantum_classical_map.f90)
set_source_files_properties(src/generated/milca_quantum_classical_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_quantum_classical test/test_quantum_classical.f90)
target_link_libraries(test_quantum_classical PRIVATE milca)
add_test(NAME quantum_classical_h1b_oracles COMMAND test_quantum_classical)
add_executable(correlation_map_quantum_demo app/correlation_map_quantum_demo.f90)
target_link_libraries(correlation_map_quantum_demo PRIVATE milca milca_io
    milca_demo_style fortplot)
# Campaign H1a: classical OCP correlation-hierarchy map (Metropolis MC with
# incremental Ewald, g3/cumulant estimators, YBG closures, HNC; appended).
if(MILCA_FORTSYM_BUILD)
    add_executable(gen_correlation_hierarchy gen/gen_correlation_hierarchy.f90)
    target_link_libraries(gen_correlation_hierarchy PRIVATE milca_gen_support)
endif()
target_sources(milca_core PRIVATE src/core/series_statistics.f90 src/core/mean_derivative.f90)
add_executable(mean_derivative app/mean_derivative.f90)
target_link_libraries(mean_derivative PRIVATE milca)
add_executable(test_mean_derivative test/test_mean_derivative.f90)
target_link_libraries(test_mean_derivative PRIVATE milca)
add_test(NAME mean_derivative COMMAND test_mean_derivative)
milca_test_labels(mean_derivative fast CLASSES continuum TARGETS test_mean_derivative mean_derivative)
target_sources(milca_classical PRIVATE src/generated/milca_correlation_hierarchy_leaves.f90
    src/classical/ocp_monte_carlo.f90 src/classical/correlation_hierarchy.f90 src/classical/ocp_hnc.f90)
set_source_files_properties(src/generated/milca_correlation_hierarchy_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_correlation_hierarchy test/test_correlation_hierarchy.f90)
target_link_libraries(test_correlation_hierarchy PRIVATE milca)
add_test(NAME correlation_hierarchy_h1a_oracles COMMAND test_correlation_hierarchy)
add_executable(correlation_map_classical_demo app/correlation_map_types.f90
    app/correlation_map_md.f90 app/correlation_map_plots.f90
    app/correlation_map_classical_demo.f90)
target_link_libraries(correlation_map_classical_demo PRIVATE milca milca_io fortplot
    milca_demo_style)
if(OpenMP_Fortran_FOUND)
    target_link_libraries(correlation_map_classical_demo PRIVATE OpenMP::OpenMP_Fortran)
endif()

# Error-control surveys are explicit performance runs, never timing tests.
add_library(error_benchmark_support app/error_benchmark_support.f90)
foreach(survey continuum quantum microscopic modes)
    add_executable(benchmark_error_${survey} app/benchmark_error_${survey}.f90)
    target_link_libraries(benchmark_error_${survey} PRIVATE milca error_benchmark_support)
endforeach()
add_executable(test_error_modes test/test_error_modes.f90)
target_link_libraries(test_error_modes PRIVATE milca)
add_test(NAME error_modes_oracles COMMAND test_error_modes)
foreach(fixture verified_matvec sampled_norm)
    add_executable(test_error_${fixture} ${fortnum_SOURCE_DIR}/test/test_${fixture}.f90)
    target_link_libraries(test_error_${fixture} PRIVATE milca_ode)
    add_test(NAME error_${fixture}_oracles COMMAND test_error_${fixture})
endforeach()

add_executable(test_curved_triangle test/test_curved_triangle.f90)
target_link_libraries(test_curved_triangle PRIVATE milca)
add_test(NAME grad_shafranov_curved_geometry COMMAND test_curved_triangle)
add_executable(test_gs_curved_convergence test/test_gs_curved_convergence.f90)
target_link_libraries(test_gs_curved_convergence PRIVATE milca)
add_test(NAME grad_shafranov_curved_convergence COMMAND test_gs_curved_convergence)
add_test(NAME grad_shafranov_p3_curved_convergence COMMAND test_gs_curved_convergence 3)
add_executable(test_gs_p3 test/test_gs_p3.f90)
add_executable(test_gs_nonlinear test/test_gs_nonlinear.f90)
add_executable(test_gs_profile_newton test/test_gs_profile_newton.f90)
target_link_libraries(test_gs_profile_newton PRIVATE milca)
add_test(NAME grad_shafranov_cubic_profile_oracles COMMAND test_gs_profile_newton)
add_test(NAME grad_shafranov_profile_quadrature_work COMMAND test_gs_profile_newton work)
set_tests_properties(grad_shafranov_cubic_profile_oracles
    grad_shafranov_profile_quadrature_work PROPERTIES
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
target_link_libraries(test_gs_nonlinear PRIVATE milca)
add_test(NAME grad_shafranov_p2_nonlinear_convergence COMMAND test_gs_nonlinear 2)
add_test(NAME grad_shafranov_p3_nonlinear_convergence COMMAND test_gs_nonlinear 3)
add_test(NAME grad_shafranov_p3_spline_knot_convergence COMMAND test_gs_nonlinear 3 knots)
add_test(NAME grad_shafranov_p3_pedestal_seed_convergence COMMAND test_gs_nonlinear 3 pedestal)
set_tests_properties(grad_shafranov_p2_nonlinear_convergence
    grad_shafranov_p3_nonlinear_convergence
    grad_shafranov_p3_spline_knot_convergence
    grad_shafranov_p3_pedestal_seed_convergence PROPERTIES
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
target_link_libraries(test_gs_p3 PRIVATE milca)
add_test(NAME grad_shafranov_p3_physical_oracles COMMAND test_gs_p3)
add_executable(test_gs_threads test/test_gs_threads.f90)
target_link_libraries(test_gs_threads PRIVATE milca)
if(OpenMP_Fortran_FOUND)
    target_compile_options(test_gs_threads PRIVATE ${OpenMP_Fortran_FLAGS})
endif()
add_test(NAME grad_shafranov_p3_thread_invariance COMMAND test_gs_threads)
set_tests_properties(grad_shafranov_p3_thread_invariance PROPERTIES
    TIMEOUT 600 ENVIRONMENT "OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_native_adapter test/test_gs_native_adapter.f90)
target_link_libraries(test_gs_native_adapter PRIVATE milca_fem2d)
add_test(NAME gs_native_adapter_contract COMMAND test_gs_native_adapter)
set_tests_properties(gs_native_adapter_contract PROPERTIES
    TIMEOUT 5 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_direct test/test_gs_direct.f90)
target_link_libraries(test_gs_direct PRIVATE milca)
add_test(NAME grad_shafranov_csr_direct_newton_oracles COMMAND test_gs_direct)
set_tests_properties(grad_shafranov_csr_direct_newton_oracles PROPERTIES
    TIMEOUT 600 ENVIRONMENT "OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_device_selection test/test_gs_device_selection.f90)
target_link_libraries(test_gs_device_selection PRIVATE milca_equilibrium)
add_test(NAME grad_shafranov_device_selection_contract
    COMMAND test_gs_device_selection)
set_tests_properties(grad_shafranov_device_selection_contract PROPERTIES
    TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Affine-profile Picard fixed point through the public GS route: the CPU
# route always runs; the CUDA guard below adds the CPU/GPU pair.
add_executable(test_gs_cuda_picard test/test_gs_cuda_picard.f90)
target_link_libraries(test_gs_cuda_picard PRIVATE milca_equilibrium)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(test_gs_cuda_picard PRIVATE -fno-fast-math -ffp-contract=off)
endif()
add_test(NAME grad_shafranov_affine_picard_cpu COMMAND test_gs_cuda_picard cpu)
set_tests_properties(grad_shafranov_affine_picard_cpu PROPERTIES TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;OMP_WAIT_POLICY=passive")
if(MILCA_ENABLE_CUDA_GS_SOLVE)
    add_executable(test_gs_cuda_fixed_source test/test_gs_cuda_fixed_source.f90)
    target_link_libraries(test_gs_cuda_fixed_source PRIVATE milca_nn_solovev_test)
    add_executable(test_gs_cuda_public_solve test/test_gs_cuda_public_solve.f90)
    target_link_libraries(test_gs_cuda_public_solve PRIVATE milca_nn_solovev_test)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(test_gs_cuda_fixed_source PRIVATE
            -fno-fast-math -ffp-contract=off)
        target_compile_options(test_gs_cuda_public_solve PRIVATE
            -fno-fast-math -ffp-contract=off)
    endif()
    add_test(NAME grad_shafranov_cuda_fixed_source_a3
        COMMAND test_gs_cuda_fixed_source a3 16 0)
    add_test(NAME grad_shafranov_cuda_affine_strict_audit
        COMMAND test_gs_cuda_fixed_source affine 16 0)
    add_test(NAME grad_shafranov_cuda_public_fixed_source
        COMMAND test_gs_cuda_public_solve)
    add_test(NAME grad_shafranov_cuda_affine_picard
        COMMAND test_gs_cuda_picard pair)
    set_tests_properties(grad_shafranov_cuda_fixed_source_a3
        grad_shafranov_cuda_affine_strict_audit
        grad_shafranov_cuda_public_fixed_source
        grad_shafranov_cuda_affine_picard PROPERTIES
        TIMEOUT 120 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endif()
add_executable(test_gs_solver_work test/test_gs_solver_work.f90)
target_link_libraries(test_gs_solver_work PRIVATE milca)
add_test(NAME grad_shafranov_shaped_solver_work COMMAND test_gs_solver_work)
add_executable(test_gs_axis_refinement test/test_gs_axis_refinement.f90)
target_link_libraries(test_gs_axis_refinement PRIVATE milca)
add_test(NAME grad_shafranov_axis_refinement COMMAND test_gs_axis_refinement)
add_executable(test_gs_profile_law_readback test/test_gs_synthetic_law_readback.f90)
target_link_libraries(test_gs_profile_law_readback PRIVATE milca)
add_test(NAME grad_shafranov_profile_law_readback
    COMMAND test_gs_profile_law_readback)
set_tests_properties(grad_shafranov_curved_convergence
    grad_shafranov_p3_curved_convergence grad_shafranov_axis_refinement
    grad_shafranov_shaped_solver_work PROPERTIES
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
target_sources(milca_equilibrium PRIVATE src/equilibrium/gs_readback.f90
    src/equilibrium/gs_axis_recovery.f90 src/equilibrium/gs_critical_fit.f90
    src/equilibrium/gs_field_readback.f90
    src/equilibrium/gs_ampere_loop.f90)
add_executable(test_gs_curved_readback test/test_gs_curved_readback.f90)
target_link_libraries(test_gs_curved_readback PRIVATE milca)
add_test(NAME grad_shafranov_curved_readback COMMAND test_gs_curved_readback)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/p3_readback_test)
add_test(NAME grad_shafranov_p3_curved_readback COMMAND test_gs_curved_readback 3)
set_tests_properties(grad_shafranov_p3_curved_readback PROPERTIES
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/p3_readback_test
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
set_tests_properties(grad_shafranov_curved_readback PROPERTIES
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_gs_ampere_loop test/test_gs_ampere_loop.f90)
target_link_libraries(test_gs_ampere_loop PRIVATE milca)
foreach(degree 2 3)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/ampere_p${degree}_test)
    add_test(NAME grad_shafranov_p${degree}_ampere_loop
        COMMAND test_gs_ampere_loop ${degree})
    set_tests_properties(grad_shafranov_p${degree}_ampere_loop PROPERTIES
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/ampere_p${degree}_test
        TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_gs_weak_ampere_loop test/test_gs_weak_ampere_loop.f90)
target_link_libraries(test_gs_weak_ampere_loop PRIVATE milca)
foreach(degree 2 3)
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/weak_ampere_p${degree}_test)
    add_test(NAME grad_shafranov_p${degree}_weak_ampere_loop
        COMMAND test_gs_weak_ampere_loop ${degree})
    set_tests_properties(grad_shafranov_p${degree}_weak_ampere_loop PROPERTIES
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/weak_ampere_p${degree}_test
        TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(gs_spline_free app/gs_spline_free.f90)
target_link_libraries(gs_spline_free PRIVATE milca)
add_executable(gs_spline_fixed app/gs_spline_fixed.f90)
target_link_libraries(gs_spline_fixed PRIVATE milca)
add_executable(gs_phase1 app/gs_phase1.f90)
target_link_libraries(gs_phase1 PRIVATE milca_io fortplot)
add_executable(gs_load_bench app/gs_load_bench.f90)
target_link_libraries(gs_load_bench PRIVATE milca)
add_executable(gs_free app/gs_free.f90)
target_link_libraries(gs_free PRIVATE milca_io fortplot)
# NL-3a on the gs_free fixture (N = 0): reproduce the 2D free boundary and
# return from +-15 mm R/Z and +2 % elongation offset starts.
# One registered test per start case (see milca_test_labels.cmake).
add_test(NAME gs_free_app_contract COMMAND ${CMAKE_COMMAND}
    -DAPP=$<TARGET_FILE:gs_free> -DFIXTURES=${CMAKE_SOURCE_DIR}/test/fixtures/gs_free
    -DWORK=${CMAKE_BINARY_DIR}/gs_free_app
    -P ${CMAKE_SOURCE_DIR}/test/gs_free_app.cmake)
set_tests_properties(gs_free_app_contract PROPERTIES TIMEOUT 900
    ENVIRONMENT "OMP_NUM_THREADS=4")
if(MILCA_DATA_DIR AND EXISTS "${MILCA_DATA_DIR}/test/fixtures/gs_free_xpoint/seed.dat")
    add_test(NAME gs_free_xpoint_refit COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:gs_free> -DFIXTURES=${CMAKE_SOURCE_DIR}/test/fixtures/gs_free_xpoint
        -DSEED=${MILCA_DATA_DIR}/test/fixtures/gs_free_xpoint/seed.dat
        -DWORK=${CMAKE_BINARY_DIR}/gs_free_xpoint
        -P ${CMAKE_SOURCE_DIR}/test/gs_free_xpoint.cmake)
    set_tests_properties(gs_free_xpoint_refit PROPERTIES TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
# The comparison producer is optional; the native solver needs no Python.

add_executable(test_gs_readback_order test/test_gs_readback_order.f90)
target_link_libraries(test_gs_readback_order PRIVATE milca)
add_test(NAME grad_shafranov_p2_readback_order COMMAND test_gs_readback_order 2)
add_test(NAME grad_shafranov_p3_readback_order COMMAND test_gs_readback_order 3)

add_executable(test_gs_readback_free test/test_gs_readback_free.f90)
target_link_libraries(test_gs_readback_free PRIVATE milca)
add_test(NAME grad_shafranov_p2_readback_free COMMAND test_gs_readback_free 2)
add_test(NAME grad_shafranov_p3_readback_free COMMAND test_gs_readback_free 3)
set_tests_properties(grad_shafranov_p2_readback_free
    grad_shafranov_p3_readback_free PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
    TIMEOUT 300)

add_executable(test_gs_readback_work test/test_gs_readback_work.f90)
target_link_libraries(test_gs_readback_work PRIVATE milca)
add_test(NAME grad_shafranov_readback_work COMMAND test_gs_readback_work)
set_tests_properties(grad_shafranov_p2_readback_order
    grad_shafranov_p3_readback_order grad_shafranov_readback_work PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
    TIMEOUT 300)
add_test(NAME grad_shafranov_stream_readback
    COMMAND ${CMAKE_COMMAND} -DBINARY=$<TARGET_FILE:gs_phase1>
    -DWORK=${CMAKE_BINARY_DIR}/gs_stream_test
    -P ${CMAKE_SOURCE_DIR}/test/gs_phase1_stream.cmake)
set_tests_properties(grad_shafranov_stream_readback PROPERTIES TIMEOUT 30)

add_test(NAME grad_shafranov_production_estimator
    COMMAND ${CMAKE_COMMAND} -DBINARY=$<TARGET_FILE:gs_phase1>
    -DWORK=${CMAKE_BINARY_DIR}/gs_estimator_test
    -P ${CMAKE_SOURCE_DIR}/test/gs_phase1_estimator.cmake)
set_tests_properties(grad_shafranov_production_estimator PROPERTIES
    TIMEOUT 30 PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")

# Common equilibrium core (docs/equilibrium-core.md): state, chart, adapters.
target_sources(milca_mhd PRIVATE src/mhd/ideal_xi.F90
    src/generated/milca_ideal_xi_leaves.f90)
# Generated derivatives retain the primal ABI for constant partials.
set_source_files_properties(src/generated/milca_ideal_xi_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_ideal_xi test/test_ideal_xi.f90)
target_link_libraries(test_ideal_xi PRIVATE milca_mhd)
add_test(NAME ideal_xi_hessian_and_analytic_limits COMMAND test_ideal_xi)
set_tests_properties(ideal_xi_hessian_and_analytic_limits PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=2" PROCESSORS 2)
target_sources(milca_equilibrium PRIVATE src/equilibrium/equilibrium_state.f90 src/equilibrium/gs_equilibrium.f90
    src/equilibrium/equilibrium_residual.f90 src/equilibrium/equilibrium_readback.f90
    src/equilibrium/equilibrium_certificate.f90 src/equilibrium/gs_certificate.f90
    src/equilibrium/equilibrium_boundary.f90 src/equilibrium/equilibrium_geometry.f90)
set_source_files_properties(src/generated/milca_equilibrium_core_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_equilibrium_boundary test/test_equilibrium_boundary.f90)
target_link_libraries(test_equilibrium_boundary PRIVATE milca)
add_test(NAME equilibrium_core_d6_exterior_per_n
    COMMAND test_equilibrium_boundary exterior)
set_tests_properties(equilibrium_core_d6_exterior_per_n PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=4" PROCESSORS 4 TIMEOUT 600)
add_test(NAME equilibrium_core_d6_coil_interface
    COMMAND test_equilibrium_boundary coils)
add_executable(test_equilibrium_geometry test/test_equilibrium_geometry.f90)
target_link_libraries(test_equilibrium_geometry PRIVATE milca)
foreach(mode solovev circle drift state)
    add_test(NAME equilibrium_core_d7_geometry_${mode}
        COMMAND test_equilibrium_geometry ${mode})
    set_tests_properties(equilibrium_core_d7_geometry_${mode} PROPERTIES
        TIMEOUT 300 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_equilibrium_core test/test_equilibrium_core.f90)
target_link_libraries(test_equilibrium_core PRIVATE milca)
add_test(NAME equilibrium_core_chart_jet COMMAND test_equilibrium_core chart)
add_executable(test_curve_chart test/test_curve_chart.f90)
set_source_files_properties(test/test_curve_chart.f90 PROPERTIES Fortran_PREPROCESS ON)
target_link_libraries(test_curve_chart PRIVATE milca_equilibrium)
foreach(mode circle jets tube periodic invalid)
    add_test(NAME equilibrium_curve_chart_${mode} COMMAND test_curve_chart ${mode})
endforeach()
foreach(k 2 3)
    add_test(NAME equilibrium_core_d7_readback_p${k}
        COMMAND test_equilibrium_core readback ${k})
    add_test(NAME equilibrium_core_d3_solovev_p${k}
        COMMAND test_equilibrium_core residual ${k})
    set_tests_properties(equilibrium_core_d3_solovev_p${k} PROPERTIES TIMEOUT 300
        PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_test(NAME equilibrium_core_d3_upper_bound_p2
    COMMAND test_equilibrium_core residual_bound)
set_tests_properties(equilibrium_core_d3_upper_bound_p2 PROPERTIES TIMEOUT 60
    PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Synthetic Solov'ev inputs exercise the cubic-profile Newton, P3, direct
# factor, current constraint, readback and majorant path on a coarse mesh.
if(MILCA_DATA_DIR AND EXISTS
        "${MILCA_DATA_DIR}/test/fixtures/gs_synthetic/reference_summary.dat")
    add_test(NAME gs_mini_case_regression COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:gs_phase1> -DCHECK=$<TARGET_FILE:test_equilibrium_core>
        -DFIXTURES=${CMAKE_SOURCE_DIR}/test/fixtures/gs_synthetic
        -DREFERENCES=${MILCA_DATA_DIR}/test/fixtures/gs_synthetic
        -DWORK=${CMAKE_BINARY_DIR}/gs_mini_case
        -P ${CMAKE_SOURCE_DIR}/test/gs_mini_case.cmake)
    set_tests_properties(gs_mini_case_regression PROPERTIES TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
endif()

# K-C1/L3: 3D polyline coils, per-n Fourier projection, vacuum b_mn (L3).
target_sources(milca_equilibrium PRIVATE src/equilibrium/coils_3d.f90
    src/equilibrium/coil_jet_field.f90)
target_sources(milca_equilibrium PRIVATE src/equilibrium/makegrid_circuits.f90
    src/equilibrium/coil_fourier.f90 src/equilibrium/edge_coil_field.f90
    src/equilibrium/edge_gs_field.f90 src/equilibrium/edge_case.f90)
target_link_libraries(milca_equilibrium PUBLIC milca_libneo_coils)
target_sources(milca_mhd PRIVATE src/mhd/vacuum_surfaces.f90)
add_executable(test_coils_3d test/test_coils_3d.f90)
target_link_libraries(test_coils_3d PRIVATE milca)
add_test(NAME coils_3d_biot_savart_fourier_oracles COMMAND test_coils_3d)
set_tests_properties(coils_3d_biot_savart_fourier_oracles PROPERTIES TIMEOUT 120)
# Coil fields of the divertor geometry layer (docs/edge-divertor.md).
add_executable(test_edge_coils test/test_edge_coils.f90)
target_link_libraries(test_edge_coils PRIVATE milca)
set(MILCA_COIL_DATA_DIR "$ENV{HOME}/.cache/milca/coil-data" CACHE PATH
    "Cache of the open coil files fetched by tools/fetch_coil_data.sh")
foreach(check loop wire)
    add_test(NAME edge_coils_${check} COMMAND test_edge_coils ${check})
endforeach()
# Coil-file checks fetch the pinned files first and skip (77) when offline.
foreach(check symmetry grid w7x_iota)
    add_test(NAME edge_coils_${check} COMMAND bash -c
        "\"$1\" --or-skip && exec \"$2\" ${check} \"$3\"" _
        ${CMAKE_SOURCE_DIR}/tools/fetch_coil_data.sh $<TARGET_FILE:test_edge_coils>
        ${MILCA_COIL_DATA_DIR}/simsopt)
    set_tests_properties(edge_coils_${check} PROPERTIES PROCESSORS 8 SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=8;MILCA_COIL_DATA_DIR=${MILCA_COIL_DATA_DIR}")
endforeach()
foreach(check star_lite star_lite_grid)
    add_test(NAME edge_coils_${check} COMMAND bash -c
        "\"$1\" --or-skip && exec \"$2\" ${check} \"$3\"" _
        ${CMAKE_SOURCE_DIR}/tools/fetch_coil_data.sh $<TARGET_FILE:test_edge_coils>
        ${MILCA_COIL_DATA_DIR}/star-lite)
    set_tests_properties(edge_coils_${check} PROPERTIES PROCESSORS 8 SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=8;MILCA_COIL_DATA_DIR=${MILCA_COIL_DATA_DIR}")
endforeach()
add_executable(test_vacuum_surfaces test/test_vacuum_surfaces.f90)
target_link_libraries(test_vacuum_surfaces PRIVATE milca)
add_test(NAME vacuum_surfaces_sfl_harmonics_oracles COMMAND test_vacuum_surfaces)
set_tests_properties(vacuum_surfaces_sfl_harmonics_oracles PROPERTIES TIMEOUT 300)
add_executable(coil_modes app/coil_modes.f90)
target_link_libraries(coil_modes PRIVATE milca)
add_executable(gs_vacuum_3d app/gs_vacuum_3d.f90)
target_link_libraries(gs_vacuum_3d PRIVATE milca)
add_library(milca_coil_box STATIC app/coil_box_geometry.f90 app/coil_box_setup.f90)
target_link_libraries(milca_coil_box PUBLIC milca)
add_executable(coil_box_vacuum app/coil_box_vacuum.f90)
target_link_libraries(coil_box_vacuum PRIVATE milca_coil_box)
add_executable(coil_box_equilibrium app/coil_box_equilibrium.f90)
target_link_libraries(coil_box_equilibrium PRIVATE milca_coil_box milca_ideal_vmec)
# Coil-driven vacuum in a mapped box against direct Biot-Savart (synthetic).
add_test(NAME coil_box_vacuum_synthetic COMMAND coil_box_vacuum case.nml
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/test/data/coil_box)
set_tests_properties(coil_box_vacuum_synthetic PROPERTIES TIMEOUT 600 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME coil_box_equilibrium_synthetic COMMAND coil_box_equilibrium plasma.nml
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/test/data/coil_box)
set_tests_properties(coil_box_equilibrium_synthetic PROPERTIES TIMEOUT 900 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# A failed source step is retried with half the increment.
add_test(NAME coil_box_equilibrium_halving COMMAND coil_box_equilibrium plasma_halving.nml
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/test/data/coil_box)
set_tests_properties(coil_box_equilibrium_halving PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# A failed first source step is retried from zero with half the source.
add_test(NAME coil_box_equilibrium_first_halving COMMAND coil_box_equilibrium
    plasma_first_halving.nml WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/test/data/coil_box)
set_tests_properties(coil_box_equilibrium_first_halving PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Without heating the box lines must follow closed-form Biot-Savart.
add_test(NAME coil_box_equilibrium_vacuum_split COMMAND coil_box_equilibrium vacuum_split.nml
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/test/data/coil_box)
set_tests_properties(coil_box_equilibrium_vacuum_split PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Growth rates of the box in SI units: current diffusion at 28.76 1/s, viscous decay at 180.7 1/s.
add_test(NAME coil_box_equilibrium_diffusion COMMAND coil_box_equilibrium diffusion.nml
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/test/data/coil_box)
set_tests_properties(coil_box_equilibrium_diffusion PROPERTIES TIMEOUT 300 PROCESSORS 4
    PASS_REGULAR_EXPRESSION "growth  -2\\.8[78]"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME coil_box_equilibrium_viscosity COMMAND coil_box_equilibrium viscosity.nml
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/test/data/coil_box)
set_tests_properties(coil_box_equilibrium_viscosity PROPERTIES TIMEOUT 300 PROCESSORS 4
    PASS_REGULAR_EXPRESSION "growth  -1\\.8[01]"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME coil_box_equilibrium_band COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:coil_box_equilibrium>
    -DDIR=${CMAKE_CURRENT_SOURCE_DIR}/test/data/coil_box -DWORK=${CMAKE_CURRENT_BINARY_DIR}/coil_box_band
    -DREFERENCE=6344 -P ${CMAKE_CURRENT_SOURCE_DIR}/test/check_coil_box_band.cmake)
set_tests_properties(coil_box_equilibrium_band PROPERTIES TIMEOUT 600 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")

# L4 (first stage): per-n FEEC complex, toroidal-mode BEM and their magnetic
# coupling from FortFEM; flux-aligned meshes and the per-n Ampere operator
# with the exact exterior.
add_library(milca_feec_n
    ${fortfem_SOURCE_DIR}/src/operators/direct_fourier_transform.f90
    ${fortfem_SOURCE_DIR}/src/boundary/boundary_types.f90
    ${fortfem_SOURCE_DIR}/src/mesh/triangle_io.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/bowyer_watson.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/constrained_delaunay.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/mesh_refinement.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/triangulation_fortran.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/triangulator.f90
    ${fortfem_SOURCE_DIR}/src/mesh/mesh_2d.f90
    ${fortfem_SOURCE_DIR}/src/geometry/meridian_curved_mesh.f90
    ${fortfem_SOURCE_DIR}/src/elements/polynomial_candidate_jets.f90
    ${fortfem_SOURCE_DIR}/src/elements/triangle_lagrange_arbitrary_order.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_triangle_feec_tables.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_triangle_second_gradient.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_triangle_bernstein_jets.f90
    ${fortfem_SOURCE_DIR}/src/elements/triangle_bernstein_jets.f90
    ${fortfem_SOURCE_DIR}/src/elements/triangle_nedelec_arbitrary_order.f90
    ${fortfem_SOURCE_DIR}/src/elements/triangle_rt_arbitrary_order.f90
    ${fortfem_SOURCE_DIR}/src/elements/triangle_nedelec_second_kind.f90
    ${fortfem_SOURCE_DIR}/src/elements/triangle_bdm_arbitrary_order.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_affine_map_products.f90
    ${fortfem_SOURCE_DIR}/src/geometry/triangle_affine_map.f90
    ${fortfem_SOURCE_DIR}/src/interpolation/triangle_vector_interpolation.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_triangle_piola_products.f90
    ${fortfem_SOURCE_DIR}/src/elements/triangle_piola_maps.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_mapped_oscillation_products.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_equilibrated_flux_products.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_verified_rt0_products.f90
    ${fortfem_SOURCE_DIR}/src/estimators/equilibrated_flux_topology.f90
    ${fortfem_SOURCE_DIR}/src/estimators/equilibrated_flux_2d.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_meridian_hcurl_equilibration_products.f90
    ${fortfem_SOURCE_DIR}/src/estimators/equilibrated_hcurl_meridian_n.f90
    ${fortfem_SOURCE_DIR}/src/estimators/verified_rt0_majorant.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_verified_bernstein_products.f90
    ${fortfem_SOURCE_DIR}/src/estimators/verified_bernstein_majorant.f90
    ${fortfem_SOURCE_DIR}/src/elements/triangle_feec_operators.f90
    ${fortfem_SOURCE_DIR}/src/assembly/assembly_meridian_feec_n.f90
    ${fortfem_SOURCE_DIR}/src/solvers/hcurl_auxiliary_space.f90
    ${fortfem_SOURCE_DIR}/src/assembly/meridian_hcurl_auxiliary.f90
    ${fortfem_SOURCE_DIR}/src/assembly/assembly_meridian_fourier_scalar.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_meridian_fourier_equilibration_products.f90
    ${fortfem_SOURCE_DIR}/src/assembly/assembly_meridian_fourier_equilibration.f90
    ${fortfem_SOURCE_DIR}/src/assembly/assembly_meridian_fourier_curl.f90
    ${fortfem_SOURCE_DIR}/src/assembly/assembly_meridian_fourier_apply.f90
    ${fortfem_SOURCE_DIR}/src/bem/toroidal_mode_kernel.f90
    ${fortfem_SOURCE_DIR}/src/bem/toroidal_mode_boundary_operators_2d.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_toroidal_mode_nystrom_products.f90
    ${fortfem_SOURCE_DIR}/src/bem/toroidal_mode_nystrom.f90
    ${fortfem_SOURCE_DIR}/src/bem/meridian_magnetic_coupling.f90)
target_link_libraries(milca_feec_n PUBLIC
    milca_spatial milca_fft milca_sparse_direct fortsparse fortnum_lapack77)
if(MILCA_ENABLE_OPENMP)
    target_link_libraries(milca_feec_n PUBLIC OpenMP::OpenMP_Fortran)
endif()
target_sources(milca_mhd PRIVATE src/mhd/mhd_mesh.f90 src/mhd/mhd_ampere_n.f90
    src/generated/milca_ideal_response_error_leaves.f90
    src/mhd/mhd_response_n.f90 src/mhd/mhd_ideal_n.f90 src/mhd/mhd_closure_n.f90
    src/mhd/mhd_layer_n.f90)
target_link_libraries(milca_fem2d PUBLIC milca_feec_n)
target_sources(milca_mhd PRIVATE src/mhd/mhd_perturbation_n.f90)
target_sources(milca_mhd PRIVATE src/mhd/jorek_vacuum_response.f90 src/mhd/thin_wall.f90
    src/mhd/coil_circuits.f90)
add_executable(test_thin_wall test/test_thin_wall.f90)
target_link_libraries(test_thin_wall PRIVATE milca)
add_test(NAME thin_wall COMMAND test_thin_wall)
add_executable(benchmark_turbulent_flux EXCLUDE_FROM_ALL
    benchmarks/turbulent-flux/turbulent_flux_runs.f90)
target_link_libraries(benchmark_turbulent_flux PRIVATE milca_ideal_vmec)
add_executable(benchmark_line_modes EXCLUDE_FROM_ALL benchmarks/turbulent-flux/line_modes.f90)
target_link_libraries(benchmark_line_modes PRIVATE milca)
add_executable(benchmark_fast_ions EXCLUDE_FROM_ALL benchmarks/fast-ions/fast_ion_cases.f90)
target_link_libraries(benchmark_fast_ions PRIVATE milca)
add_executable(benchmark_measured_impurities EXCLUDE_FROM_ALL
    benchmarks/impurity-transport/measured_impurities.f90)
target_link_libraries(benchmark_measured_impurities PRIVATE milca_ideal_vmec)
add_executable(benchmark_thin_wall EXCLUDE_FROM_ALL benchmarks/thin-wall/milca.f90)
target_link_libraries(benchmark_thin_wall PRIVATE milca)
set_tests_properties(thin_wall PROPERTIES TIMEOUT 120
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_jorek_vacuum_response test/test_jorek_vacuum_response.f90)
target_link_libraries(test_jorek_vacuum_response PRIVATE milca)
add_executable(jorek_vacuum app/jorek_vacuum.f90)
target_link_libraries(jorek_vacuum PRIVATE milca)
add_executable(jorek_tearing_dprime app/jorek_tearing_dprime.f90)
target_link_libraries(jorek_tearing_dprime PRIVATE milca_mhd)
foreach(case file_roundtrip toroidal_oracle ideal_wall boundary_orientation)
    add_test(NAME jorek_vacuum_${case} COMMAND test_jorek_vacuum_response ${case})
    set_tests_properties(jorek_vacuum_${case} PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_mhd_perturbation test/test_mhd_perturbation.f90)
target_link_libraries(test_mhd_perturbation PRIVATE milca)
add_test(NAME mhd_perturbation_l7_xi_lagrangian_charts COMMAND test_mhd_perturbation)
set_tests_properties(mhd_perturbation_l7_xi_lagrangian_charts PROPERTIES TIMEOUT 300)
add_executable(test_mhd_ampere_error test/test_mhd_ampere_error.f90)
target_link_libraries(test_mhd_ampere_error PRIVATE milca)
add_test(NAME mhd_ampere_n_error_status COMMAND test_mhd_ampere_error)
set_tests_properties(mhd_ampere_n_error_status PROPERTIES TIMEOUT 30
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_mhd_ampere_sheet_error test/test_mhd_ampere_sheet_error.f90)
target_link_libraries(test_mhd_ampere_sheet_error PRIVATE milca)
add_test(NAME mhd_ampere_n_sheet_coupled_equilibrated
    COMMAND test_mhd_ampere_sheet_error)
set_tests_properties(mhd_ampere_n_sheet_coupled_equilibrated PROPERTIES TIMEOUT 60
    PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
add_executable(test_meridian_edge_remainder
    ${fortfem_SOURCE_DIR}/test/test_meridian_edge_remainder.f90)
target_link_libraries(test_meridian_edge_remainder PRIVATE milca)
add_test(NAME mhd_ampere_n_sheet_interpolation_remainder
    COMMAND test_meridian_edge_remainder)
set_tests_properties(mhd_ampere_n_sheet_interpolation_remainder PROPERTIES TIMEOUT 30
    PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_mhd_ampere_n test/test_mhd_ampere_n.f90)
target_link_libraries(test_mhd_ampere_n PRIVATE milca)
add_test(NAME mhd_ampere_n_exterior_manufactured COMMAND test_mhd_ampere_n)
set_tests_properties(mhd_ampere_n_exterior_manufactured PROPERTIES TIMEOUT 600
    ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_mhd_shielding test/test_mhd_shielding.f90)
target_link_libraries(test_mhd_shielding PRIVATE milca)
add_test(NAME mhd_shielding_cylinder_limit_reciprocity COMMAND test_mhd_shielding)
set_tests_properties(mhd_shielding_cylinder_limit_reciprocity PROPERTIES TIMEOUT 600
    ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(gs_response_3d app/gs_response_3d.f90)
target_link_libraries(gs_response_3d PRIVATE milca milca_continuum)
if(milca_shield_torus_eqdsk)
    add_test(NAME gs_response_3d_ampere_indicator_contract COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:gs_response_3d> -DWORK=${CMAKE_BINARY_DIR}/gs_response_3d_check
        -DEQDSK=${milca_shield_torus_eqdsk}
        -P ${CMAKE_SOURCE_DIR}/test/check_gs_response_3d_app.cmake)
    set_tests_properties(gs_response_3d_ampere_indicator_contract PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
    add_test(NAME gs_response_3d_kinetic_closure COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:gs_response_3d> -DWORK=${CMAKE_BINARY_DIR}/gs_response_3d_kinetic
        -DEQDSK=${milca_shield_torus_eqdsk}
        -P ${CMAKE_SOURCE_DIR}/test/check_gs_response_3d_kinetic.cmake)
    set_tests_properties(gs_response_3d_kinetic_closure PROPERTIES TIMEOUT 240
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
    add_test(NAME gs_response_3d_reconnected_closure COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:gs_response_3d> -DWORK=${CMAKE_BINARY_DIR}/gs_response_3d_reconnected
        -DEQDSK=${milca_shield_torus_eqdsk}
        -P ${CMAKE_SOURCE_DIR}/test/check_gs_response_3d_reconnected.cmake)
    set_tests_properties(gs_response_3d_reconnected_closure PROPERTIES TIMEOUT 240
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endif()
add_executable(test_mhd_ideal_n test/test_mhd_ideal_n.f90)
target_link_libraries(test_mhd_ideal_n PRIVATE milca)
add_test(NAME mhd_ideal_n_mde_force_free_identity COMMAND test_mhd_ideal_n)
add_test(NAME mhd_ideal_n_final_state_error COMMAND test_mhd_ideal_n error)
set_tests_properties(mhd_ideal_n_final_state_error PROPERTIES TIMEOUT 60
    ENVIRONMENT "OPENBLAS_NUM_THREADS=1")
if(milca_shield_torus_eqdsk)
    add_test(NAME gs_response_3d_ideal_error_contract COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:gs_response_3d>
        -DWORK=${CMAKE_BINARY_DIR}/gs_response_3d_ideal_check
        -DEQDSK=${milca_shield_torus_eqdsk}
        -P ${CMAKE_SOURCE_DIR}/test/check_gs_response_3d_ideal_error.cmake)
    # ~45 s serial (complex Ampere LU) on a 2026 workstation, ~60 s on sCluster.
    set_tests_properties(gs_response_3d_ideal_error_contract PROPERTIES TIMEOUT 240
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endif()
set_tests_properties(mhd_ideal_n_mde_force_free_identity PROPERTIES TIMEOUT 900
    ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_mhd_shield_torus test/test_mhd_shield_torus.f90)
target_link_libraries(test_mhd_shield_torus PRIVATE milca)
if(milca_shield_torus_eqdsk)
    add_test(NAME mhd_shield_torus_nrad_convergence COMMAND test_mhd_shield_torus
        ${milca_shield_torus_eqdsk})
    set_tests_properties(mhd_shield_torus_nrad_convergence PROPERTIES TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
add_executable(test_flux_mesh_coarse_wall test/test_flux_mesh_coarse_wall.f90)
target_link_libraries(test_flux_mesh_coarse_wall PRIVATE milca)
add_test(NAME flux_mesh_coarse_wall COMMAND test_flux_mesh_coarse_wall)
add_executable(test_flux_mesh_axis test/test_flux_mesh_axis.f90)
target_link_libraries(test_flux_mesh_axis PRIVATE milca)
add_test(NAME flux_mesh_axis_interpolation_order COMMAND test_flux_mesh_axis)
set_tests_properties(flux_mesh_axis_interpolation_order PROPERTIES TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_executable(test_mhd_closure test/test_mhd_closure.f90)
target_link_libraries(test_mhd_closure PRIVATE milca)
add_test(NAME response_layer_all_rational_setup COMMAND test_mhd_closure setup)
set_tests_properties(response_layer_all_rational_setup PROPERTIES TIMEOUT 30
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
if(milca_shield_torus_eqdsk)
    add_test(NAME gs_response_3d_frobenius_all_rational COMMAND ${CMAKE_COMMAND}
        -DAPP=$<TARGET_FILE:gs_response_3d>
        -DWORK=${CMAKE_BINARY_DIR}/gs_response_3d_frobenius_check
        -DEQDSK=${milca_shield_torus_eqdsk}
        -P ${CMAKE_SOURCE_DIR}/test/check_response_all_rational.cmake)
    set_tests_properties(gs_response_3d_frobenius_all_rational PROPERTIES TIMEOUT 180
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endif()
add_test(NAME mhd_closure_tearing_delta_prime COMMAND test_mhd_closure)
set_tests_properties(mhd_closure_tearing_delta_prime PROPERTIES TIMEOUT 1800
    ENVIRONMENT "OMP_NUM_THREADS=4")
# R-B2 increment 1: strip coupled to the FEEC torus (response-unified.md, R-B2).
# Gated at nrad 64 (smallest passing nrad of the (b) ladder), strip half-width
# xd 0.01 plus an (a)-only run at xd 0.02. Physical strip current is checked
# at both widths; interface-sheet sum and its width order remain diagnostics
# with their existing gates (GMRES tolerance 1e-7).
add_test(NAME response_strip_torus_coupling COMMAND test_mhd_closure strip)
set_tests_properties(response_strip_torus_coupling PROPERTIES TIMEOUT 1800
    ENVIRONMENT "OMP_NUM_THREADS=4")
# R-B1: resolved resistive layer strip, periodic cylinder (response-unified.md (B)).
target_sources(milca_mhd PRIVATE src/mhd/response_strip.f90)
target_sources(milca_mhd PRIVATE src/generated/milca_response_fluid_leaves.f90
    src/mhd/response_fluid.f90 src/mhd/response_toroidal_strip.f90)
add_executable(test_response_toroidal_strip test/test_response_toroidal_strip.f90)
target_link_libraries(test_response_toroidal_strip PRIVATE milca)
add_executable(test_response_interfaces test/test_response_synthetic_interfaces.f90)
target_link_libraries(test_response_interfaces PRIVATE milca)
add_test(NAME response_toroidal_strip_two_ring_traces
    COMMAND test_response_interfaces traces)
add_test(NAME response_cut_total_pressure_balance
    COMMAND test_response_interfaces cut)
add_test(NAME response_toroidal_strip_edge_merged_domains
    COMMAND test_response_interfaces domains)
set_tests_properties(response_toroidal_strip_two_ring_traces
    response_cut_total_pressure_balance response_toroidal_strip_edge_merged_domains
    PROPERTIES TIMEOUT 120 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;OMP_WAIT_POLICY=PASSIVE")
add_test(NAME response_toroidal_strip_pressure_action
    COMMAND test_response_toroidal_strip action)
add_test(NAME response_toroidal_strip_pressure_solve
    COMMAND test_response_toroidal_strip solve)
add_test(NAME response_toroidal_strip_radial_convergence
    COMMAND test_response_toroidal_strip convergence)
set_tests_properties(response_toroidal_strip_pressure_action
    response_toroidal_strip_pressure_solve response_toroidal_strip_radial_convergence
    PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;OMP_WAIT_POLICY=PASSIVE")
add_executable(test_response_fluid test/test_response_fluid.f90)
target_link_libraries(test_response_fluid PRIVATE milca)
add_test(NAME response_fluid_full_pressure_oracles COMMAND test_response_fluid)
set_tests_properties(response_fluid_full_pressure_oracles PROPERTIES
    TIMEOUT 120 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OMP_WAIT_POLICY=PASSIVE")
add_executable(test_response_strip test/test_response_strip.f90)
target_link_libraries(test_response_strip PRIVATE milca)
add_test(NAME response_strip_cylinder_layer COMMAND test_response_strip)
add_library(milca_rm_oracles STATIC src/generated/milca_rm_oracle_leaves.f90
    test/support/rm_mhd_oracles.f90)
target_link_libraries(milca_rm_oracles PUBLIC fortnum)
add_library(milca_spectrum_support STATIC test/support/vrmhd_structural_spectrum.f90
    test/support/vrmhd_spectrum_support.f90)
target_link_libraries(milca_spectrum_support PUBLIC milca_mhd milca_rm_oracles)
add_executable(test_vrmhd_spectra test/test_vrmhd_spectra.f90)
target_link_libraries(test_vrmhd_spectra PRIVATE milca_spectrum_support)
add_executable(test_vrmhd_spectral_folding test/test_vrmhd_spectral_folding.f90)
target_link_libraries(test_vrmhd_spectral_folding PRIVATE milca_spectrum_support)
add_test(NAME vrmhd_spectral_folding COMMAND test_vrmhd_spectral_folding)
set_tests_properties(vrmhd_spectral_folding PROPERTIES LABELS rm2)
foreach(mode spurious ambiguous)
    add_test(NAME vrmhd_resolved_power_rejects_${mode}
        COMMAND test_vrmhd_spectral_folding ${mode})
    set_tests_properties(vrmhd_resolved_power_rejects_${mode}
        PROPERTIES LABELS rm2 WILL_FAIL TRUE)
endforeach()
add_executable(test_vrmhd_fourier test/test_vrmhd_fourier.f90)
target_link_libraries(test_vrmhd_fourier PRIVATE milca_spectrum_support)
add_test(NAME vrmhd_fourier_content COMMAND test_vrmhd_fourier)
set_tests_properties(vrmhd_fourier_content PROPERTIES LABELS rm2)
add_test(NAME vrmhd_section_spectra COMMAND test_vrmhd_spectra)
set_tests_properties(vrmhd_section_spectra PROPERTIES LABELS rm2 PROCESSORS 8
    TIMEOUT 1800 ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_test(NAME vrmhd_section_spectra_fine COMMAND test_vrmhd_spectra fine)
set_tests_properties(vrmhd_section_spectra_fine PROPERTIES PROCESSORS 8
    TIMEOUT 7200 ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_executable(vrmhd_pairing_study test/vrmhd_pairing_study.f90)
target_link_libraries(vrmhd_pairing_study PRIVATE milca_spectrum_support)
add_test(NAME vrmhd_pairing_measurement COMMAND vrmhd_pairing_study smoke)
set_tests_properties(vrmhd_pairing_measurement PROPERTIES PROCESSORS 8 TIMEOUT 180
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_executable(test_rm_oracles test/test_rm_oracles.f90)
target_link_libraries(test_rm_oracles PRIVATE milca_rm_oracles milca_mhd)
foreach(case waves rates outer newcomb convergence saturation table bussac
        shafranov torus_closed)
    add_test(NAME rm_oracle_${case} COMMAND test_rm_oracles ${case})
    set_tests_properties(rm_oracle_${case} PROPERTIES TIMEOUT 60
        LABELS rm-oracle ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_vrmhd_torus test/test_vrmhd_torus.f90)
target_link_libraries(test_vrmhd_torus PRIVATE milca_rm_oracles milca_mhd)
add_test(NAME vrmhd_torus_shafranov COMMAND test_vrmhd_torus shafranov)
set_tests_properties(vrmhd_torus_shafranov PROPERTIES LABELS rm-b8 PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_test(NAME vrmhd_torus_lift COMMAND test_vrmhd_torus lift degree=2)
set_tests_properties(vrmhd_torus_lift PROPERTIES LABELS rm-b11 PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
set_tests_properties(response_strip_cylinder_layer PROPERTIES TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_executable(response_strip_ladder app/response_strip_ladder.f90)
target_link_libraries(response_strip_ladder PRIVATE milca)
add_test(NAME mhd_resistive_layer_rotation COMMAND test_mhd_closure resistive)
set_tests_properties(mhd_resistive_layer_rotation PROPERTIES TIMEOUT 1800
    ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_mhd_newcomb test/test_mhd_newcomb.f90)
target_link_libraries(test_mhd_newcomb PRIVATE milca)
add_test(NAME mhd_newcomb_screw_pinch_limit COMMAND test_mhd_newcomb)
set_tests_properties(mhd_newcomb_screw_pinch_limit PROPERTIES TIMEOUT 900
    ENVIRONMENT "OMP_NUM_THREADS=4")

# NN1: closed free-B states and the vacuum / axisymmetric-pressure restrictions.
target_sources(milca_mhd PRIVATE src/generated/milca_nonnested_leaves.f90
    src/mhd/equilibrium_nonnested.f90 src/mhd/nonnested_residual.f90
    src/mhd/nonnested_gradient.f90)
set_source_files_properties(src/generated/milca_nonnested_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")

add_library(milca_nn_solovev_test STATIC test/support/nn_solovev_fixture.f90)
target_link_libraries(milca_nn_solovev_test PUBLIC milca)
add_executable(test_nonnested_solovev test/test_nonnested_solovev.f90)
target_link_libraries(test_nonnested_solovev PRIVATE milca_nn_solovev_test)
foreach(k 2 3)
    add_test(NAME nonnested_n0_solovev_p${k} COMMAND test_nonnested_solovev ${k})
    set_tests_properties(nonnested_n0_solovev_p${k} PROPERTIES TIMEOUT 600
        ENVIRONMENT "OMP_NUM_THREADS=4")
endforeach()
add_executable(test_nonnested_ballooning test/test_nonnested_ballooning.f90)
target_link_libraries(test_nonnested_ballooning PRIVATE milca_nn_solovev_test)
add_test(NAME nonnested_ballooning_solovev COMMAND test_nonnested_ballooning)
set_tests_properties(nonnested_ballooning_solovev PROPERTIES TIMEOUT 60
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
# Equilibrated energy bound of the N = 0 restriction against the Solov'ev flux.
target_sources(milca_mhd PRIVATE src/mhd/nonnested_error.f90)
add_executable(test_nonnested_error test/test_nonnested_error.f90)
target_link_libraries(test_nonnested_error PRIVATE milca_nn_solovev_test)
add_test(NAME nonnested_n0_equilibrated_solovev COMMAND test_nonnested_error)
set_tests_properties(nonnested_n0_equilibrated_solovev PROPERTIES TIMEOUT 60
    PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2")
add_executable(test_nonnested_fourier_error
    ${fortfem_SOURCE_DIR}/test/test_meridian_fourier_equilibration_slow.f90)
target_link_libraries(test_nonnested_fourier_error PRIVATE milca_feec_n)
add_test(NAME nonnested_transport_fourier_equilibrated
    COMMAND test_nonnested_fourier_error)
set_tests_properties(nonnested_transport_fourier_equilibrated PROPERTIES
    TIMEOUT 60 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")

add_executable(test_nonnested_transport_error test/test_nonnested_transport_error.f90)
target_link_libraries(test_nonnested_transport_error PRIVATE milca)
add_test(NAME nonnested_transport_equilibrated_n0
    COMMAND test_nonnested_transport_error)
set_tests_properties(nonnested_transport_equilibrated_n0 PROPERTIES TIMEOUT 60
    PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2")

add_executable(test_nonnested_anisotropy test/test_nonnested_anisotropy.f90)
target_link_libraries(test_nonnested_anisotropy PRIVATE milca)
add_test(NAME nonnested_transport_anisotropy_pollution
    COMMAND test_nonnested_anisotropy pollution)
add_test(NAME nonnested_transport_anisotropy_correction
    COMMAND test_nonnested_anisotropy correction)
set_tests_properties(nonnested_transport_anisotropy_pollution
    nonnested_transport_anisotropy_correction PROPERTIES TIMEOUT 60
    PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")

target_sources(milca_mhd PRIVATE src/mhd/island_diagnostics.f90
    src/mhd/island_sensitivity.f90)
target_sources(milca_equilibrium PRIVATE src/generated/milca_island_leaves.f90
    src/equilibrium/coil_quadrature_field.f90)
add_executable(test_island_diagnostics test/test_island_diagnostics.f90)
add_executable(test_island_driven test/support/island_outer_reference.f90
    test/test_island_driven.f90)
target_link_libraries(test_island_driven PRIVATE milca_mhd)
add_test(NAME island_driven_outer_reference COMMAND test_island_driven outer)
add_test(NAME island_driven_stable_outer_reference
    COMMAND test_island_driven stable_outer)
add_test(NAME island_zero_beta_ohmic COMMAND test_island_driven base 3 4 1)
set_tests_properties(island_zero_beta_ohmic PROPERTIES TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(island_ballooning app/island_ballooning.f90)
target_link_libraries(island_ballooning PRIVATE milca_mhd)
# The NN2 driven and stable gates (test_island_driven driven|stable 3 8 1)
# are open studies, not registered: docs/island-driven-cylinder.md.
target_link_libraries(test_island_diagnostics PRIVATE milca_mhd)
add_test(NAME island_diagnostics_pendulum COMMAND test_island_diagnostics)
set_tests_properties(island_diagnostics_pendulum PROPERTIES TIMEOUT 60 PROCESSORS 2
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")

add_library(milca_nn_vacuum_test STATIC test/support/nn_vacuum_fixture.f90
    test/support/island_a_fixture.f90)
add_executable(test_island_vacuum_oracle test/test_island_vacuum_oracle.f90)
target_link_libraries(test_island_vacuum_oracle PRIVATE milca_nn_vacuum_test)
add_test(NAME island_coil_quadrature COMMAND test_island_vacuum_oracle quadrature)
add_executable(test_island_direct_coil_split test/test_island_direct_coil_split.f90)
target_link_libraries(test_island_direct_coil_split PRIVATE milca_nn_vacuum_test)
add_test(NAME island_direct_coil_split COMMAND test_island_direct_coil_split)
set_tests_properties(island_direct_coil_split PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME island_vacuum_seed_p3 COMMAND test_island_vacuum_oracle seed 3 16)
set_tests_properties(island_vacuum_seed_p3 PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME island_coarse_feec_map COMMAND test_island_vacuum_oracle coarse 3 8)
add_test(NAME island_coarse_feec_map_p2 COMMAND test_island_vacuum_oracle coarse 2 16)
foreach(degree 2 3)
    add_test(NAME island_vacuum_width_phase_p${degree}
        COMMAND test_island_vacuum_oracle ladder ${degree} 4 3)
    set_tests_properties(island_vacuum_width_phase_p${degree} PROPERTIES TIMEOUT 7200
        PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
set_tests_properties(island_coarse_feec_map island_coarse_feec_map_p2 PROPERTIES TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
target_link_libraries(milca_nn_vacuum_test PUBLIC milca)
add_executable(test_island_orbit_derivative test/test_island_orbit_derivative.f90)
target_link_libraries(test_island_orbit_derivative PRIVATE milca_nn_vacuum_test)
foreach(case pendulum coil scan)
    add_test(NAME island_orbit_derivative_${case}
        COMMAND test_island_orbit_derivative ${case})
    set_tests_properties(island_orbit_derivative_${case} PROPERTIES TIMEOUT 120)
endforeach()

add_executable(nn1_spec_case test/nn1_spec_case.f90)
target_link_libraries(nn1_spec_case PRIVATE milca)
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_FOUND AND MILCA_DATA_DIR
        AND EXISTS "${MILCA_DATA_DIR}/test/data/nn1_spec/grid_smoke.txt")
    add_test(NAME nn1_spec_case_smoke
        COMMAND ${CMAKE_COMMAND}
            -DEXE=$<TARGET_FILE:nn1_spec_case>
            -DDATA=${CMAKE_SOURCE_DIR}/test/data/nn1_spec
            -DGRID=${MILCA_DATA_DIR}/test/data/nn1_spec/grid_smoke.txt
            -DCHECK=${CMAKE_SOURCE_DIR}/test/check_nn1_spec_case.py
            -DPY=${Python3_EXECUTABLE} -DOUT=${CMAKE_CURRENT_BINARY_DIR}/nn1_spec_smoke
            -P ${CMAKE_SOURCE_DIR}/test/run_nn1_spec_case.cmake)
    set_tests_properties(nn1_spec_case_smoke PROPERTIES TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
if(Python3_FOUND)
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
        RESULT_VARIABLE milca_numpy_status OUTPUT_QUIET ERROR_QUIET)
    if(milca_numpy_status EQUAL 0)
        add_test(NAME free_boundary_reference_inputs
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/test/check_free_boundary_reference_inputs.py
                ${CMAKE_SOURCE_DIR}/benchmarks/free-boundary-reference/reference.py
                ${CMAKE_CURRENT_BINARY_DIR}/free_boundary_reference_inputs)
        milca_test_labels(free_boundary_reference_inputs fast CLASSES mhd)
    endif()
endif()
# Published-data extraction tool: runs where its Python dependencies exist.
if(Python3_FOUND)
    execute_process(COMMAND ${Python3_EXECUTABLE} -c
            "import numpy, scipy, PIL, pypdfium2, pdfplumber, matplotlib, pytest"
        RESULT_VARIABLE milca_figure_data_status OUTPUT_QUIET ERROR_QUIET)
    if(milca_figure_data_status EQUAL 0)
        add_test(NAME figure_data_tool
            COMMAND ${Python3_EXECUTABLE} -m pytest -q -p no:cacheprovider tests
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/tools/figure_data)
        set_tests_properties(figure_data_tool PROPERTIES TIMEOUT 120
            ENVIRONMENT "MPLBACKEND=Agg;PYTHONDONTWRITEBYTECODE=1")
    endif()
endif()

add_executable(test_nonnested_vacuum test/test_nonnested_vacuum.f90)
target_link_libraries(test_nonnested_vacuum PRIVATE milca_nn_vacuum_test)
# NN1 per-mode solve ladder: Cholesky versus Hiptmair-Xu CG (benchmarks/nn1_hx).
add_executable(nn1_hx_ladder benchmarks/nn1_hx/nn1_hx_ladder.f90)
target_link_libraries(nn1_hx_ladder PRIVATE milca_nn_vacuum_test)
add_executable(test_nonnested_hx test/test_nonnested_hx.f90)
target_link_libraries(test_nonnested_hx PRIVATE milca_nn_vacuum_test)
add_test(NAME nonnested_hx_vacuum_p2 COMMAND test_nonnested_hx 2 4 8)
add_test(NAME nonnested_hx_vacuum_p3 COMMAND test_nonnested_hx 3 4 8)
set_tests_properties(nonnested_hx_vacuum_p2 nonnested_hx_vacuum_p3 PROPERTIES
    TIMEOUT 120 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME nonnested_vacuum_helical_coil_island COMMAND test_nonnested_vacuum)
add_executable(test_nonnested_vacuum_mode_residual
    test/test_nonnested_vacuum_mode_residual.f90)
target_link_libraries(test_nonnested_vacuum_mode_residual PRIVATE milca_nn_vacuum_test)
add_test(NAME nonnested_vacuum_mode_residual_p3
    COMMAND test_nonnested_vacuum_mode_residual)
add_test(NAME nonnested_vacuum_mode_residual_p3_nr32
    COMMAND test_nonnested_vacuum_mode_residual 32)
set_tests_properties(nonnested_vacuum_mode_residual_p3 PROPERTIES
    TIMEOUT 600 ENVIRONMENT "OMP_NUM_THREADS=4")
set_tests_properties(nonnested_vacuum_mode_residual_p3_nr32 PROPERTIES
    TIMEOUT 600 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
set_tests_properties(nonnested_vacuum_helical_coil_island PROPERTIES TIMEOUT 900
    ENVIRONMENT "OMP_NUM_THREADS=4")

add_executable(test_nonnested_leaves test/test_nonnested_leaves.f90)
target_link_libraries(test_nonnested_leaves PRIVATE milca)
add_test(NAME nonnested_symbolic_derivatives_and_d3_identity
    COMMAND test_nonnested_leaves)

# NN2 (first increment): anisotropic pressure transport for a given B.
target_sources(milca_mhd PRIVATE src/mhd/nonnested_transport.f90)
add_executable(test_nonnested_transport test/test_nonnested_transport.f90)
target_link_libraries(test_nonnested_transport PRIVATE milca)
add_test(NAME nonnested_transport_manufactured_3d
    COMMAND test_nonnested_transport manufactured)
set_tests_properties(nonnested_transport_manufactured_3d PROPERTIES TIMEOUT 900
    ENVIRONMENT "OMP_NUM_THREADS=4")
foreach(k 2 3 4)
    add_test(NAME nonnested_transport_sovinec_chi_ratio_p${k}
        COMMAND test_nonnested_transport sovinec ${k})
    set_tests_properties(nonnested_transport_sovinec_chi_ratio_p${k} PROPERTIES
        TIMEOUT 900 ENVIRONMENT "OMP_NUM_THREADS=4")
endforeach()

# NN2 oracle: Hudson & Breslau (2008) anisotropic heat transport in a chaotic
# field (docs/equilibrium-nonnested-nn2.md).
add_executable(test_nonnested_hudson_breslau test/test_nonnested_hudson_breslau.f90)
target_link_libraries(test_nonnested_hudson_breslau PRIVATE milca)
add_test(NAME nonnested_hudson_breslau_integrable_exact_p3
    COMMAND test_nonnested_hudson_breslau integrable 3)
set_tests_properties(nonnested_hudson_breslau_integrable_exact_p3 PROPERTIES
    TIMEOUT 900 ENVIRONMENT "OMP_NUM_THREADS=4")
add_test(NAME nonnested_hudson_breslau_chaos_responds_p3
    COMMAND test_nonnested_hudson_breslau chaos 3 7 48 3)
set_tests_properties(nonnested_hudson_breslau_chaos_responds_p3 PROPERTIES
    TIMEOUT 900 ENVIRONMENT "OMP_NUM_THREADS=4")

# NN2 (second increment): axisymmetric coupled transport / Ampere / Ohm Newton.
target_sources(milca_mhd PRIVATE src/mhd/nonnested_profile.f90
    src/mhd/island_closure.f90
    src/mhd/nonnested_coupled.f90
    src/mhd/island_case.f90 src/mhd/island_report.f90
    src/mhd/island_provider.f90 src/mhd/frozen_current.f90)
# Reduced MHD as the declared reduction of NN2: docs/reduced-mhd-nn2.md.
target_sources(milca_mhd PRIVATE src/generated/milca_reduced_mhd_leaves.f90
    src/mhd/reduced_mhd.f90 src/mhd/reduced_mhd_gradient.f90
    src/mhd/reduced_mhd_evolution.f90)
add_executable(test_reduced_mhd test/test_reduced_mhd.f90)
target_link_libraries(test_reduced_mhd PRIVATE island_heat_case)
add_test(NAME reduced_mhd_leaf COMMAND test_reduced_mhd leaf)
foreach(k 2 3)
    add_test(NAME reduced_mhd_jacobian_p${k} COMMAND test_reduced_mhd jacobian ${k})
endforeach()
set_tests_properties(reduced_mhd_leaf reduced_mhd_jacobian_p2 reduced_mhd_jacobian_p3
    PROPERTIES TIMEOUT 120 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_test(NAME reduced_mhd_manufactured_p2 COMMAND test_reduced_mhd mms 2 3)
add_test(NAME reduced_mhd_manufactured_p3 COMMAND test_reduced_mhd mms 3 4)
add_test(NAME reduced_mhd_mapped COMMAND test_reduced_mhd mapped)
add_test(NAME reduced_mhd_low_beta_limit COMMAND test_reduced_mhd limit)
add_test(NAME reduced_mhd_pressure_advection COMMAND test_reduced_mhd advection)
add_test(NAME reduced_mhd_tearing_growth COMMAND test_reduced_mhd tearing)
add_test(NAME reduced_mhd_tearing_flow COMMAND test_reduced_mhd flow)
add_test(NAME reduced_mhd_tearing_neoclassical COMMAND test_reduced_mhd neoclassical)
add_test(NAME reduced_mhd_island_state_fold COMMAND test_reduced_mhd fold)
add_test(NAME reduced_mhd_growth_gradient COMMAND test_reduced_mhd gradient)
add_test(NAME reduced_mhd_evolution COMMAND test_reduced_mhd evolution)
add_test(NAME reduced_mhd_bootstrap COMMAND test_reduced_mhd bootstrap)
set_tests_properties(reduced_mhd_pressure_advection reduced_mhd_tearing_growth reduced_mhd_tearing_flow
    reduced_mhd_tearing_neoclassical reduced_mhd_growth_gradient reduced_mhd_evolution reduced_mhd_bootstrap PROPERTIES TIMEOUT 300)
set_tests_properties(reduced_mhd_manufactured_p2 reduced_mhd_manufactured_p3
    reduced_mhd_low_beta_limit
    PROPERTIES TIMEOUT 600 PROCESSORS 8 ENVIRONMENT "OMP_NUM_THREADS=8")
add_executable(test_frozen_current test/test_frozen_current.f90)
target_link_libraries(test_frozen_current PRIVATE milca_mhd)
add_test(NAME frozen_current_ring_p3 COMMAND test_frozen_current ring 3 8)
add_test(NAME frozen_current_helical_p2 COMMAND test_frozen_current helical 2)
add_test(NAME frozen_current_helical_p3 COMMAND test_frozen_current helical 3)
add_test(NAME frozen_current_exterior_p3
    COMMAND test_frozen_current exterior 3 4 4 1.5e-3)
add_test(NAME frozen_current_exterior_refined_p3
    COMMAND test_frozen_current exterior 3 8 6 2e-4)
add_test(NAME frozen_current_source_p3 COMMAND test_frozen_current source 3 4 1e-6)
set_tests_properties(frozen_current_ring_p3 frozen_current_helical_p2
    frozen_current_helical_p3 frozen_current_exterior_p3
    frozen_current_exterior_refined_p3 frozen_current_source_p3 PROPERTIES
    TIMEOUT 1800 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_island_closure test/test_island_closure.f90)
target_link_libraries(test_island_closure PRIVATE milca_nn_solovev_test)
foreach(case declaration drive report)
    add_test(NAME island_closure_${case} COMMAND test_island_closure ${case})
    set_tests_properties(island_closure_${case} PROPERTIES TIMEOUT 180
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
endforeach()
# The FortFEM BEM sources are compiled into milca_feec_n with the FB3D consumer below.
target_sources(milca_mhd PRIVATE src/mhd/nonnested_exterior.f90)
add_executable(test_nonnested_exterior_operators
    test/test_nonnested_exterior_operators.f90)
target_link_libraries(test_nonnested_exterior_operators PRIVATE milca_nn_solovev_test)
add_executable(test_nonnested_exterior_mapped test/test_nonnested_exterior_mapped.f90)
target_link_libraries(test_nonnested_exterior_mapped PRIVATE milca_nn_solovev_test)
add_test(NAME nonnested_exterior_mapped_period COMMAND test_nonnested_exterior_mapped)
set_tests_properties(nonnested_exterior_mapped_period PROPERTIES TIMEOUT 600 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_nonnested_exterior_nystrom test/test_nonnested_exterior_nystrom.f90)
target_link_libraries(test_nonnested_exterior_nystrom PRIVATE milca_nn_solovev_test)
add_test(NAME nonnested_exterior_nystrom COMMAND test_nonnested_exterior_nystrom)
set_tests_properties(nonnested_exterior_nystrom PROPERTIES TIMEOUT 900 PROCESSORS 8
    ENVIRONMENT "OMP_NUM_THREADS=8;OPENBLAS_NUM_THREADS=1")
add_test(NAME nonnested_exterior_frozen_sphere_oracle
    COMMAND test_nonnested_exterior_operators)
set_tests_properties(nonnested_exterior_frozen_sphere_oracle PROPERTIES
    TIMEOUT 180 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_nonnested_exterior test/test_nonnested_exterior.f90)
target_link_libraries(test_nonnested_exterior PRIVATE milca)
add_test(NAME nonnested_exterior_3d_vacuum_pilot COMMAND test_nonnested_exterior)
set_tests_properties(nonnested_exterior_3d_vacuum_pilot PROPERTIES TIMEOUT 600
    PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_nonnested_actions test/test_nonnested_actions.f90)
target_link_libraries(test_nonnested_actions PRIVATE milca_nn_solovev_test)
foreach(k 2 3)
    foreach(case fixed floating voltage exterior period mapped background mapped_exterior)
        add_test(NAME nonnested_actions_${case}_p${k}
            COMMAND test_nonnested_actions ${case} ${k})
        set_tests_properties(nonnested_actions_${case}_p${k} PROPERTIES
            TIMEOUT 180 PROCESSORS 4
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    endforeach()
endforeach()
add_test(NAME nonnested_actions_invalid COMMAND test_nonnested_actions invalid 2)
set_tests_properties(nonnested_actions_invalid PROPERTIES TIMEOUT 180 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_nonnested_profile test/test_nonnested_profile.f90)
target_link_libraries(test_nonnested_profile PRIVATE milca_nn_solovev_test)
foreach(k 2 3)
    foreach(case manufactured nested reproduce reproduce3d sampling)
        add_test(NAME nonnested_fitted_${case}_p${k}
            COMMAND test_nonnested_profile ${case} ${k})
        set_tests_properties(nonnested_fitted_${case}_p${k} PROPERTIES
            TIMEOUT 600 PROCESSORS 4
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    endforeach()
endforeach()
add_executable(test_island_fitted test/test_island_fitted.f90)
target_link_libraries(test_island_fitted PRIVATE milca_nn_solovev_test)
foreach(case readiness heat current exterior)
    add_test(NAME island_fitted_${case} COMMAND test_island_fitted ${case})
    set_tests_properties(island_fitted_${case} PROPERTIES TIMEOUT 180 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
add_library(milca_g6_comparison_test STATIC
    test/support/g6_sampled_force.f90 test/support/g6_external_comparison.f90)
target_compile_options(milca_g6_comparison_test PRIVATE
    -fno-fast-math -ffp-contract=off)
add_executable(test_g6_sampled_force test/test_g6_sampled_force.f90)
target_link_libraries(test_g6_sampled_force PRIVATE milca_g6_comparison_test)
add_test(NAME nonnested_g6_external_sampled_force COMMAND test_g6_sampled_force)
set_tests_properties(nonnested_g6_external_sampled_force PROPERTIES
    TIMEOUT 30 PROCESSORS 1 ENVIRONMENT "OMP_NUM_THREADS=1")
add_executable(test_g6_external_comparison test/test_g6_external_comparison.f90)
target_link_libraries(test_g6_external_comparison PRIVATE milca_g6_comparison_test)
add_test(NAME nonnested_g6_external_comparison_contract
    COMMAND test_g6_external_comparison)
set_tests_properties(nonnested_g6_external_comparison_contract PROPERTIES
    TIMEOUT 30 PROCESSORS 1 ENVIRONMENT "OMP_NUM_THREADS=1")
add_executable(test_nonnested_coupled test/test_nonnested_coupled.f90
    test/support/g6_solovev_oracle.f90)
target_link_libraries(test_nonnested_coupled PRIVATE milca_nn_solovev_test
    milca_g6_comparison_test)
foreach(k 2 3)
    add_test(NAME nonnested_coupled_solovev_p${k}
        COMMAND test_nonnested_coupled solovev ${k} 1e6)
    add_test(NAME nonnested_coupled_offset_return_p${k}
        COMMAND test_nonnested_coupled offset ${k} 1e6)
    add_test(NAME nonnested_coupled_fourier_reduction_p${k}
        COMMAND test_nonnested_coupled reduction ${k} 1e6)
    set_tests_properties(nonnested_coupled_solovev_p${k}
        nonnested_coupled_offset_return_p${k}
        nonnested_coupled_fourier_reduction_p${k} PROPERTIES
        TIMEOUT 900 ENVIRONMENT "OMP_NUM_THREADS=4")
endforeach()
add_executable(test_nonnested_island test/test_nonnested_island.f90)
target_link_libraries(test_nonnested_island PRIVATE milca_nn_vacuum_test)
add_test(NAME island_coarse_nn2_map COMMAND test_nonnested_island map 3 8 1 1e6)
set_tests_properties(island_coarse_nn2_map PROPERTIES TIMEOUT 600 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME nonnested_island_flattening_p3
    COMMAND test_nonnested_island ratio 3 8 1)
add_test(NAME nonnested_island_d3_ladder_p2
    COMMAND test_nonnested_island ladder 2 4 1 1e4 3)
set_tests_properties(nonnested_island_flattening_p3 nonnested_island_d3_ladder_p2
    PROPERTIES TIMEOUT 1800 ENVIRONMENT "OMP_NUM_THREADS=4")
# Closure A+D provider: implicit JVP/VJP and nested limit (island case).
add_executable(test_island_provider test/test_island_provider.f90)
target_link_libraries(test_island_provider PRIVATE milca_nn_vacuum_test)
# Study driver (flattening scan, Poincare data); run by scripts, not CTest.
add_executable(study_island_closure_a test/study_island_closure_a.f90)
target_link_libraries(study_island_closure_a PRIVATE milca_nn_vacuum_test)
foreach(case tangent nested vacuum data)
    add_test(NAME island_provider_${case}_p2 COMMAND test_island_provider ${case} 2 4)
    set_tests_properties(island_provider_${case}_p2 PROPERTIES TIMEOUT 900
        PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
# Landreman family 1 (exact 3D, uniform iota) through the coupled solve.
add_executable(test_nonnested_landreman test/test_nonnested_landreman.f90)
target_link_libraries(test_nonnested_landreman PRIVATE milca)
add_test(NAME nonnested_coupled_landreman_family1_p2
    COMMAND test_nonnested_landreman 2 1 3 2)
# The same state with field period 2: block n is mode 2 n, modes 0 and 2.
add_test(NAME nonnested_coupled_landreman_period2_p2
    COMMAND test_nonnested_landreman 2 1 3 1 1 4 2)
# The exact state on a rotating ellipse (mapped domain): errors against the
# untruncated state at the mapped points, so N = 4 resolves the rotation.
add_test(NAME nonnested_coupled_landreman_mapped_p2
    COMMAND test_nonnested_landreman 2 1 3 4 1 4 2 1)
set_tests_properties(nonnested_coupled_landreman_mapped_p2 PROPERTIES
    TIMEOUT 3600 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
set_tests_properties(nonnested_coupled_landreman_family1_p2
    nonnested_coupled_landreman_period2_p2
    PROPERTIES TIMEOUT 1800 ENVIRONMENT "OMP_NUM_THREADS=4")

# G0: retain the published P3 high-ratio closed-line oracle and its gates.
# Its nr = 16 level peaks at 26 GB, above a 16 GB hosted runner, so the
# nightly run skips the large-memory label and runs the P2 case, 10.5 GB.
# Both run at ratio 1e4, where the converged states have the order of the
# elements. At 1e6 closed lines pollute them
# (docs/equilibrium-nonnested-nn2.md, "Closed-line pollution").
add_test(NAME nonnested_coupled_closed_line_p3
    COMMAND test_nonnested_landreman 3 1e4 2 4 1 8)
add_test(NAME nonnested_coupled_closed_line_p2
    COMMAND test_nonnested_landreman 2 1e4 3 4)
set_tests_properties(nonnested_coupled_closed_line_p3 PROPERTIES
    LABELS "slow;large-memory")
set_tests_properties(nonnested_coupled_closed_line_p2 PROPERTIES LABELS slow)
set_tests_properties(nonnested_coupled_closed_line_p3
    nonnested_coupled_closed_line_p2 PROPERTIES
    TIMEOUT 3600 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
# NN1 on a phi-dependent (mapped) domain: docs/nn1-mapped-3d.md.
target_sources(milca_mhd PRIVATE src/mhd/nonnested_mapped.f90
    src/mhd/nonnested_beltrami.f90
    src/mhd/nonnested_relax.f90 src/mhd/nonnested_force.f90
    src/generated/milca_metriplectic_leaves.f90)
set_source_files_properties(src/generated/milca_metriplectic_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_nonnested_beltrami_vs_spec test/test_nonnested_beltrami_vs_spec.f90)
target_link_libraries(test_nonnested_beltrami_vs_spec PRIVATE milca)
set(MILCA_BELTRAMI_SPEC_SAMPLES "" CACHE PATH "Optional native SPEC sample directory")
if(MILCA_BELTRAMI_SPEC_SAMPLES)
    foreach(case axis helical)
        if(case STREQUAL "axis")
            set(helical_amplitude 0)
            set(modes 0)
        else()
            set(helical_amplitude 0.1)
            set(modes 2)
        endif()
        foreach(rings 2 4 8)
            add_test(NAME nonnested_beltrami_vs_spec_${case}_${rings}
                COMMAND test_nonnested_beltrami_vs_spec
                ${MILCA_BELTRAMI_SPEC_SAMPLES}/${case}.samples
                ${helical_amplitude} ${rings} 2 ${modes}
                ${MILCA_BELTRAMI_SPEC_SAMPLES}/candidate_${case}_${rings}_${modes}.dat)
            set_tests_properties(nonnested_beltrami_vs_spec_${case}_${rings}
                PROPERTIES TIMEOUT 900 PROCESSORS 4
                ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
        endforeach()
    endforeach()
    foreach(modes 4 6)
        add_test(NAME nonnested_beltrami_vs_spec_modes_${modes}
            COMMAND test_nonnested_beltrami_vs_spec
            ${MILCA_BELTRAMI_SPEC_SAMPLES}/helical.samples 0.1 4 2 ${modes}
            ${MILCA_BELTRAMI_SPEC_SAMPLES}/candidate_helical_4_${modes}.dat)
        set_tests_properties(nonnested_beltrami_vs_spec_modes_${modes} PROPERTIES
            TIMEOUT 900 PROCESSORS 4
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    endforeach()
endif()
add_executable(test_nonnested_beltrami_pairing
    ${fortfem_SOURCE_DIR}/test/check.f90
    ${fortfem_SOURCE_DIR}/test/meridian_test_meshes.f90
    ${fortfem_SOURCE_DIR}/test/test_meridian_fourier_curl.f90)
target_link_libraries(test_nonnested_beltrami_pairing PRIVATE milca_feec_n)
add_test(NAME nonnested_beltrami_pairing COMMAND test_nonnested_beltrami_pairing)
set_tests_properties(nonnested_beltrami_pairing PROPERTIES
    TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_executable(test_nonnested_beltrami test/test_nonnested_beltrami.f90)
target_link_libraries(test_nonnested_beltrami PRIVATE milca)
add_test(NAME nonnested_beltrami_resonance
    COMMAND test_nonnested_beltrami resonance 2)
set_tests_properties(nonnested_beltrami_resonance PROPERTIES
    TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
add_test(NAME nonnested_beltrami_constraints
    COMMAND test_nonnested_beltrami constraints 2)
set_tests_properties(nonnested_beltrami_constraints PROPERTIES
    TIMEOUT 60 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
foreach(k 2 3)
    foreach(case manufactured lundquist vacuum)
        add_test(NAME nonnested_beltrami_${case}_p${k}
            COMMAND test_nonnested_beltrami ${case} ${k})
        set_tests_properties(nonnested_beltrami_${case}_p${k} PROPERTIES
            TIMEOUT 600 PROCESSORS 4
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
    endforeach()
endforeach()

add_executable(test_nonnested_relax test/test_nonnested_relax.f90)
target_link_libraries(test_nonnested_relax PRIVATE milca_nn_vacuum_test)
foreach(case taylor ideal)
    add_test(NAME nonnested_relax_${case} COMMAND test_nonnested_relax ${case})
    set_tests_properties(nonnested_relax_${case} PROPERTIES
        TIMEOUT 300 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()
# Harmonic deflation, potential-velocity and Leray force, residual floor:
# docs/nonnested-force.md.
add_executable(test_nonnested_force test/test_nonnested_force.f90)
target_link_libraries(test_nonnested_force PRIVATE milca_nn_solovev_test
    milca_nn_vacuum_test)
foreach(case hodge solovev beltrami shell sheet)
    add_test(NAME nonnested_force_${case} COMMAND test_nonnested_force ${case})
    set_tests_properties(nonnested_force_${case} PROPERTIES
        TIMEOUT 600 PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endforeach()
add_test(NAME nonnested_relax_vacuum_island COMMAND test_nonnested_relax island)
set_tests_properties(nonnested_relax_vacuum_island PROPERTIES
    TIMEOUT 1800 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")

# Energy-criterion island seeding (docs/island-seed.md).
target_sources(milca_mhd PRIVATE src/generated/milca_island_seed_leaves.f90
    src/mhd/island_seed.f90)
set_source_files_properties(src/generated/milca_island_seed_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_island_seed test/test_island_seed.f90)
target_link_libraries(test_island_seed PRIVATE milca)
foreach(case seed none ladder leaves)
    add_test(NAME island_seed_${case} COMMAND test_island_seed ${case})
endforeach()
set_tests_properties(island_seed_seed island_seed_ladder PROPERTIES
    TIMEOUT 300 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
set_tests_properties(island_seed_none island_seed_leaves PROPERTIES
    TIMEOUT 300 PROCESSORS 1
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")

# Pellet fuelling (docs/pellet-fuelling.md).
target_sources(milca_mhd PRIVATE src/generated/milca_pellet_leaves.f90
    src/mhd/pellet.f90)
set_source_files_properties(src/generated/milca_pellet_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
# Neutron load of the wall (docs/neutron-load.md).
target_sources(milca_mhd PRIVATE src/generated/milca_neutron_load_leaves.f90
    src/mhd/neutron_load.f90)
set_source_files_properties(src/generated/milca_neutron_load_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")

add_executable(test_nonnested_mapped test/test_nonnested_mapped.f90)
target_link_libraries(test_nonnested_mapped PRIVATE milca)
add_test(NAME nonnested_mapped_identity_regression
    COMMAND test_nonnested_mapped identity)
add_test(NAME nonnested_mapped_ellipse_h_ladder
    COMMAND test_nonnested_mapped hladder 10 4 8 16)
add_test(NAME nonnested_mapped_ellipse_mode_ladder
    COMMAND test_nonnested_mapped modes 2 1 3)
add_test(NAME nonnested_mapped_zero_forcing_residual
    COMMAND test_nonnested_mapped zero_forcing)
add_test(NAME nonnested_mapped_period
    COMMAND test_nonnested_mapped period)
add_test(NAME nonnested_mapped_derivatives
    COMMAND test_nonnested_mapped gradient)
set_tests_properties(nonnested_mapped_identity_regression
    nonnested_mapped_ellipse_h_ladder nonnested_mapped_ellipse_mode_ladder
    nonnested_mapped_zero_forcing_residual nonnested_mapped_period nonnested_mapped_derivatives
    PROPERTIES TIMEOUT 900 PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
foreach(mapped_case point_oracles cartesian_identity cartesian_quadrature cartesian_vacuum)
    add_test(NAME nonnested_mapped_${mapped_case}
        COMMAND test_nonnested_mapped ${mapped_case})
    set_tests_properties(nonnested_mapped_${mapped_case} PROPERTIES
        PROCESSORS 4 TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")
endforeach()

# Precise-QA vacuum benchmark of mapped NN1: docs/nn1-qa-benchmark.md.
add_executable(test_nonnested_qa test/test_nonnested_qa.f90)
target_link_libraries(test_nonnested_qa PRIVATE milca)
add_test(NAME nonnested_qa_oracle_check
    COMMAND test_nonnested_qa ${qa_dir} check)
set_tests_properties(nonnested_qa_oracle_check
    PROPERTIES FIXTURES_REQUIRED nn1_qa_data TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=4")

# Electromagnetic wave at a plasma edge: 1D Yee/Mur fields coupled to
# relativistic Boris macroparticles (docs/em-slab-reflection.md; appended).
if(MILCA_FORTSYM_BUILD)
    add_executable(gen_em_slab gen/gen_em_slab.f90)
    target_link_libraries(gen_em_slab PRIVATE milca_gen_support)
endif()
target_sources(milca_continuum PRIVATE src/generated/milca_em_slab_leaves.f90
    src/continuum/em_slab.f90)
set_source_files_properties(src/generated/milca_em_slab_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_em_slab test/test_em_slab.f90)
target_link_libraries(test_em_slab PRIVATE milca)
foreach(em_case oracles vacuum reflection transmission refinement)
    add_test(NAME em_slab_${em_case} COMMAND test_em_slab ${em_case})
    set_tests_properties(em_slab_${em_case} PROPERTIES
        TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=4")
endforeach()
add_executable(em_slab_demo app/em_slab_demo.f90)
target_link_libraries(em_slab_demo PRIVATE milca milca_io)

# R-B2 jets: independent of outer coupling and cut-boundary orchestration.
target_sources(milca_mhd PRIVATE src/generated/milca_response_strip_jets_leaves.f90
    src/mhd/response_strip_jets.f90)
set_source_files_properties(src/generated/milca_response_strip_jets_leaves.f90
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-Wno-unused-dummy-argument>")
add_executable(test_response_strip_jets test/test_response_strip_jets.f90)
target_link_libraries(test_response_strip_jets PRIVATE milca)
add_test(NAME response_strip_equilibrium_jets COMMAND test_response_strip_jets)
set_tests_properties(response_strip_equilibrium_jets PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_WAIT_POLICY=passive"
    PROCESSORS 2 TIMEOUT 60)
set(MILCA_STRIP_EQDSK_TEST "" CACHE FILEPATH
    "Optional imported equilibrium for independent strip-jet difference checks")
if(MILCA_STRIP_EQDSK_TEST)
    add_test(NAME response_strip_devcase_jets
        COMMAND test_response_strip_jets ${MILCA_STRIP_EQDSK_TEST})
    set_tests_properties(response_strip_devcase_jets PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1" TIMEOUT 60)
endif()
target_sources(milca_mhd PRIVATE src/mhd/response_strip_preconditioner.f90)
add_executable(test_response_strip_preconditioner
    test/test_response_strip_preconditioner.f90)
target_link_libraries(test_response_strip_preconditioner PRIVATE milca)
if(MILCA_STRIP_EQDSK_TEST)
    add_executable(test_response_strip_devcase_preconditioner
        test/test_response_strip_devcase_preconditioner.f90)
    target_link_libraries(test_response_strip_devcase_preconditioner PRIVATE milca)
    add_test(NAME response_strip_devcase_preconditioner
        COMMAND test_response_strip_devcase_preconditioner ${MILCA_STRIP_EQDSK_TEST})
    set_tests_properties(response_strip_devcase_preconditioner PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_WAIT_POLICY=passive"
        PROCESSORS 2 TIMEOUT 180)
endif()
foreach(check oracles negative limits scaling)
    add_test(NAME response_strip_preconditioner_${check}
        COMMAND test_response_strip_preconditioner ${check})
    set_tests_properties(response_strip_preconditioner_${check} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_WAIT_POLICY=passive"
    PROCESSORS 2 TIMEOUT 180)
endforeach()

include(cmake/response_calibration.cmake)

# Narrow umbrella links to the used layers, label tests, add the per-class
# milca_check_<class> targets and the layering test (cmake/milca_layers.cmake).
add_executable(test_gs_symmetry test/test_gs_symmetry.f90)
target_link_libraries(test_gs_symmetry PRIVATE milca_equilibrium)
foreach(gate rotation translation screw manufactured limit derivatives guards)
    add_test(NAME grad_shafranov_rm0_${gate} COMMAND test_gs_symmetry ${gate})
endforeach()

include(cmake/milca_cpu_precision.cmake)


option(MILCA_BUILD_CUDA_PRECISION_BENCHMARK
    "Build experimental CUDA equilibrium precision benchmark" OFF)
if(MILCA_BUILD_CUDA_PRECISION_BENCHMARK)
    add_subdirectory(benchmarks/equilibrium-gpu)
endif()
include(cmake/milca_s0.cmake)
include(cmake/milca_ideal_stability.cmake)
include(cmake/milca_ec_waves.cmake)
include(cmake/milca_neutral_beam.cmake)
include(cmake/milca_bundle.cmake)
include(cmake/milca_ion_cyclotron.cmake)
include(cmake/milca_gk_gpu.cmake)
include(cmake/milca_gk_single.cmake)
include(cmake/milca_mhd_batches.cmake)
include(cmake/milca_e21.cmake)
include(cmake/milca_operations.cmake)
include(cmake/milca_separatrix.cmake)
include(cmake/milca_current_sheet.cmake)
include(cmake/milca_drift_turbulence.cmake)
include(cmake/milca_empirical.cmake)
include(cmake/milca_dk_gpu.cmake)
include(cmake/milca_engineering.cmake)
target_sources(milca_feec_n PRIVATE
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_parametric_bem_products.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_bem_high_order_products.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_exterior_harmonic_products.f90
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_harmonic_field_products.f90
    ${fortfem_SOURCE_DIR}/src/bem/parametric_laplace_bem_3d.f90
    ${fortfem_SOURCE_DIR}/src/bem/parametric_bem_high_order.f90
    ${fortfem_SOURCE_DIR}/src/bem/bem_circulant.f90
    ${fortfem_SOURCE_DIR}/src/bem/exterior_harmonic_fields.f90)
# mgrid coil-group fields of the free boundary (synthetic files).
target_sources(milca_mhd PRIVATE src/mhd/mgrid_basis.f90)
add_executable(test_mgrid_field test/test_mgrid_field.f90)
target_link_libraries(test_mgrid_field PRIVATE milca milca_io)
add_test(NAME mgrid_field COMMAND test_mgrid_field
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
milca_test_labels(mgrid_field fast CLASSES mhd TARGETS test_mgrid_field)
include(cmake/milca_libneo.cmake)
set(MILCA_TIAGO_SOURCE_DIR "" CACHE PATH "TIAGO source for the optional island inference benchmark")
if(MILCA_TIAGO_SOURCE_DIR)
    include(benchmarks/tiago-provider/CMakeLists.txt)
endif()
milca_layers_finalize()

# Test resource declaration. Every registered test gets an explicit OpenMP
# thread count, a matching PROCESSORS reservation, and OMP_WAIT_POLICY=passive.
# Without this, concurrently running tests each start one spinning OpenMP thread
# per core, oversubscribe the machine under `ctest -j`, and starve each other
# until a wall-clock limit trips. A test keeps the thread count it declared via
# ENVIRONMENT (or PROCESSORS); the rest get MILCA_TEST_DEFAULT_THREADS.
set(MILCA_TEST_DEFAULT_THREADS 2 CACHE STRING
    "OpenMP threads (and ctest PROCESSORS) for tests that do not declare their own")
get_directory_property(_milca_all_tests TESTS)
foreach(_t IN LISTS _milca_all_tests)
    get_test_property(${_t} ENVIRONMENT _env)
    get_test_property(${_t} PROCESSORS _procs)
    if(NOT _env)
        set(_env "")
    endif()
    set(_threads "")
    foreach(_item IN LISTS _env)
        if(_item MATCHES "^OMP_NUM_THREADS=([0-9]+)$")
            set(_threads "${CMAKE_MATCH_1}")
        endif()
    endforeach()
    if(NOT _threads)
        if(_procs)
            set(_threads "${_procs}")
        else()
            set(_threads "${MILCA_TEST_DEFAULT_THREADS}")
        endif()
        list(APPEND _env "OMP_NUM_THREADS=${_threads}")
    endif()
    if(NOT "${_env}" MATCHES "(^|;)OPENBLAS_NUM_THREADS=")
        list(APPEND _env "OPENBLAS_NUM_THREADS=1")
    endif()
    if(NOT "${_env}" MATCHES "(^|;)OMP_WAIT_POLICY=")
        list(APPEND _env "OMP_WAIT_POLICY=passive")
    endif()
    set_tests_properties(${_t} PROPERTIES ENVIRONMENT "${_env}" PROCESSORS "${_threads}")
endforeach()

include(cmake/milca_estimator_benchmark.cmake)

include(cmake/milca_stack_targets.cmake)
milca_stack_targets()

# The exact mesh predicates are error-free transformations: a contracted FMA
# or a reassociated sum breaks them and the Delaunay hull merge never
# terminates. The level geometry of triangles decides its crossings by
# cancellation (constant-q GS fails in fast arithmetic). These sources compute
# in strict IEEE arithmetic.
set_source_files_properties(${MILCA_TRIANGLE_SOURCES}
    ${fortfem_SOURCE_DIR}/src/generated/fortfem_triangle_level_geometry.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/robust_predicates.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/geometric_predicates.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/point_location.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/bowyer_watson.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/constrained_delaunay.f90
    ${fortfem_SOURCE_DIR}/src/triangulation/mesh_refinement.f90
    PROPERTIES COMPILE_OPTIONS "-fno-fast-math;-ffp-contract=off")
# Certified bounds rest on IEEE rounding: every source that uses an interval,
# ball, validated or certificate module of FortNum, or sets the rounding mode,
# computes in strict arithmetic (found by scanning, so new ones are covered).
file(GLOB_RECURSE milca_scanned_sources CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.f90)
set(milca_strict_sources)
foreach(source IN LISTS milca_scanned_sources)
    file(STRINGS ${source} milca_verified_use LIMIT_COUNT 1 REGEX
        "fortnum_(interval|ball|verified|validated|ode_residual_certificate|bernstein|idual|cdual|taylor_series|sampled_norm|cfft_rigorous|fseries)|ieee_set_rounding_mode")
    if(milca_verified_use)
        list(APPEND milca_strict_sources ${source})
    endif()
endforeach()
# Near-threshold Coulomb levels (E ~ -3e-4 at n = 40) amplify the roundoff of
# the radial DVR Hamiltonian: in fast arithmetic they reach only 2e-10 at any
# order, 1e-10 is required.
list(APPEND milca_strict_sources ${CMAKE_CURRENT_SOURCE_DIR}/src/quantum/coulomb_kepler.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pairs/radial_dvr.f90)
# The test oracles are references: they compute in strict arithmetic too,
# while the product code under test keeps the fast flags.
file(GLOB_RECURSE milca_test_sources CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/test/*.f90)
set_property(SOURCE ${milca_strict_sources} ${milca_test_sources} APPEND PROPERTY COMPILE_OPTIONS
    -fno-fast-math -ffp-contract=off)

# Must follow the last add_executable: wraps test commands of all targets.
include(cmake/milca_test_output_cap.cmake)

# The time limits belong to the release build. Without optimisation and with
# -fcheck=all the tests take about five times longer, twice that on a busy runner.
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    get_property(milca_all_tests DIRECTORY PROPERTY TESTS)
    foreach(test IN LISTS milca_all_tests)
        get_test_property(${test} TIMEOUT limit)
        if(limit)
            math(EXPR limit "10*${limit}")
            set_tests_properties(${test} PROPERTIES TIMEOUT ${limit})
        endif()
    endforeach()
endif()
