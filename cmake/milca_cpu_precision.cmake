# Opt-in CPU precision experiment. Production residuals/estimators are untouched.
option(MILCA_BUILD_CPU_PRECISION_BENCHMARK "Build experimental CPU precision benchmark" OFF)
if(NOT MILCA_BUILD_CPU_PRECISION_BENCHMARK)
    return()
endif()
if(NOT DEFINED MILCA_CPU_PRECISION_ROOT)
    set(MILCA_CPU_PRECISION_ROOT ${CMAKE_CURRENT_SOURCE_DIR})
endif()
add_executable(benchmark_cpu_precision
    ${MILCA_CPU_PRECISION_ROOT}/app/benchmark_cpu_precision.f90
    ${MILCA_CPU_PRECISION_ROOT}/src/generated/milca_gs_cpu_precision.f90
    ${MILCA_CPU_PRECISION_ROOT}/src/generated/milca_map_cpu_precision.f90)
# The numerical experiment uses published runtime APIs only.
if(NOT TARGET fortgen_runtime)
    include(FetchContent)
    set(FORTGEN_BUILD_TESTING OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(milca_cpu_fortgen
        GIT_REPOSITORY https://github.com/lazy-fortran/fortgen.git
        GIT_TAG e00f1f1c739ce6118904a15751e75c7001c57853)
    FetchContent_MakeAvailable(milca_cpu_fortgen)
endif()
target_link_libraries(benchmark_cpu_precision PRIVATE
    OpenMP::OpenMP_Fortran fortgen_runtime)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    # Keep the large Hessian leaf inside its SIMD loop. Default inlining
    # heuristics otherwise leave this loop scalar (see benchmark recipe).
    target_compile_options(benchmark_cpu_precision PRIVATE
        -finline-limit=100000)
endif()
# Native behavioral checks are explicit because this benchmark is opt-in.
foreach(kernel gs map)
    add_test(NAME cpu_precision_${kernel}_comparison
        COMMAND benchmark_cpu_precision ${kernel} 4096 2)
    set_tests_properties(cpu_precision_${kernel}_comparison PROPERTIES
        PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE;OPENBLAS_NUM_THREADS=1")
endforeach()
if(NOT TARGET milca_mhd)
    set_tests_properties(cpu_precision_gs_comparison cpu_precision_map_comparison
        PROPERTIES LABELS "mhd;performance")
    return()
endif()
# The precision modules belong to the pinned fortnum and fortsparse targets.
add_library(milca_cpu_precision_framework INTERFACE)
target_link_libraries(milca_cpu_precision_framework INTERFACE
    fortsparse fortnum fortgen_runtime OpenMP::OpenMP_Fortran)
add_executable(benchmark_cpu_solve app/benchmark_cpu_solve.f90)
target_link_libraries(benchmark_cpu_solve PRIVATE
    milca_equilibrium milca_cpu_precision_framework)
add_test(NAME cpu_precision_gs_ir COMMAND benchmark_cpu_solve 24 2)
set_tests_properties(cpu_precision_gs_ir PROPERTIES PROCESSORS 2
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
