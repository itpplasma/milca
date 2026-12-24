# Operations with value, JVP and VJP behind fortad's C contract (fortad.op.v1),
# called from JAX, PyTorch and Warp through the Python package fortad.
target_sources(milca_equilibrium PRIVATE src/equilibrium/operation_contract.f90
    src/equilibrium/gs_solovev_operation.f90 src/equilibrium/gs_free_operation.f90
    src/equilibrium/gs_free_figures.f90 src/generated/milca_gs_free_figures_leaves.f90)
add_executable(test_gs_solovev_operation test/test_gs_solovev_operation.f90)
target_link_libraries(test_gs_solovev_operation PRIVATE milca_gs_cf_test)
add_test(NAME equilibrium_gs_solovev_operation COMMAND test_gs_solovev_operation)
set_tests_properties(equilibrium_gs_solovev_operation PROPERTIES TIMEOUT 60
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(equilibrium_gs_solovev_operation fast CLASSES equilibrium
    TARGETS test_gs_solovev_operation)
add_executable(test_gs_free_operation test/test_gs_free_operation.f90)
target_link_libraries(test_gs_free_operation PRIVATE milca_gs_cf_test)
foreach(group derivatives events references threads convergence)
    set(arguments ${group})
    # The diverted fixture uses the FreeGS coil table of the source tree.
    if(group STREQUAL "derivatives" OR group STREQUAL "events")
        list(APPEND arguments ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/freegs/coils.dat)
    endif()
    # The FreeGS 0.8.2 amplitude solve through the operation, with the
    # reference data of benchmarks/freegs/generate_reference.py.
    if(group STREQUAL "references" AND MILCA_DATA_DIR
            AND EXISTS "${MILCA_DATA_DIR}/benchmarks/freegs/reference.dat")
        list(APPEND arguments ${MILCA_DATA_DIR}/benchmarks/freegs
            ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/freegs/coils.dat)
    endif()
    add_test(NAME equilibrium_gs_free_operation_${group}
        COMMAND test_gs_free_operation ${arguments})
    set_tests_properties(equilibrium_gs_free_operation_${group} PROPERTIES
        TIMEOUT 3600 ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1"
        PROCESSORS 4)
endforeach()
milca_test_labels(equilibrium_gs_free_operation_threads fast CLASSES equilibrium
    TARGETS test_gs_free_operation)
foreach(group derivatives events references convergence)
    milca_test_labels(equilibrium_gs_free_operation_${group} slow CLASSES equilibrium
        TARGETS test_gs_free_operation)
endforeach()
add_executable(test_nested_operation test/test_nested_operation.f90)
target_link_libraries(test_nested_operation PRIVATE milca)
foreach(drive iota current)
    add_test(NAME nested_operation_${drive} COMMAND test_nested_operation ${drive})
    set_tests_properties(nested_operation_${drive} PROPERTIES TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
    milca_test_labels(nested_operation_${drive} fast CLASSES mhd
        TARGETS test_nested_operation)
endforeach()

if(MILCA_OPERATIONS_TREE)
    # All objects of the layers with operations, so that every entry point is exported.
    add_library(milca_operations SHARED $<TARGET_OBJECTS:milca_equilibrium>
        $<TARGET_OBJECTS:milca_mhd>)
    target_link_libraries(milca_operations PRIVATE milca_mhd milca_equilibrium)
    # Export the operation entry points only.
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_link_options(milca_operations PRIVATE
            -Wl,--version-script=${CMAKE_SOURCE_DIR}/cmake/milca_operations.map)
        set_property(TARGET milca_operations APPEND PROPERTY LINK_DEPENDS
            ${CMAKE_SOURCE_DIR}/cmake/milca_operations.map)
    endif()
elseif(MILCA_BUILD_OPERATIONS)
    # Configure this project again with position-independent code and build
    # only the operations library there, from the same dependency sources.
    include(ExternalProject)
    set(milca_operations_args
        -DMILCA_OPERATIONS_TREE=ON -DMILCA_BUILD_EXTRAS=OFF -DBUILD_TESTING=OFF)
    foreach(variable CMAKE_BUILD_TYPE CMAKE_Fortran_COMPILER CMAKE_C_COMPILER
            CMAKE_CXX_COMPILER CMAKE_Fortran_FLAGS CMAKE_C_FLAGS CMAKE_PREFIX_PATH
            CMAKE_PROJECT_TOP_LEVEL_INCLUDES BLA_VENDOR MILCA_FAST
            MILCA_ENABLE_OPENMP FORTSPARSE_AMD_INCLUDE_DIR FORTSPARSE_AMD_LIBRARY
            FORTSPARSE_METIS_INCLUDE_DIR FORTSPARSE_METIS_LIBRARY)
        if(DEFINED ${variable} AND NOT "${${variable}}" STREQUAL "")
            list(APPEND milca_operations_args "-D${variable}=${${variable}}")
        endif()
    endforeach()
    foreach(dependency fortplot fortio fortnum fortopt libneo fortfem fortsparse
            milca_cpu_fortgen milca_precision_fortnum milca_precision_fortsparse)
        string(TOUPPER ${dependency} upper)
        if(DEFINED ${dependency}_SOURCE_DIR)
            list(APPEND milca_operations_args
                "-DFETCHCONTENT_SOURCE_DIR_${upper}=${${dependency}_SOURCE_DIR}")
        endif()
    endforeach()
    set(MILCA_OPERATIONS_LIBRARY ${CMAKE_BINARY_DIR}/operations-pic/${CMAKE_SHARED_LIBRARY_PREFIX}milca_operations${CMAKE_SHARED_LIBRARY_SUFFIX})
    ExternalProject_Add(milca_operations
        SOURCE_DIR ${CMAKE_SOURCE_DIR}
        BINARY_DIR ${CMAKE_BINARY_DIR}/operations-pic
        CMAKE_ARGS ${milca_operations_args}
        BUILD_COMMAND ${CMAKE_COMMAND} --build <BINARY_DIR> --target milca_operations
        BUILD_ALWAYS ON
        BUILD_BYPRODUCTS ${MILCA_OPERATIONS_LIBRARY}
        INSTALL_COMMAND ""
        USES_TERMINAL_BUILD ON)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
        # The library loads into any process: no heap trampolines, which GCC
        # removes only with optimization, and no executable stack.
        add_test(NAME equilibrium_operations_library_loadable
            COMMAND ${CMAKE_COMMAND} -DFILES=${MILCA_OPERATIONS_LIBRARY}
                -DNM=${CMAKE_NM} -DREADELF=${CMAKE_READELF}
                -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_operations_library.cmake)
        milca_test_labels(equilibrium_operations_library_loadable fast
            CLASSES equilibrium TARGETS milca_operations)
    endif()
    if(Python3_FOUND)
        # Exit code 77: fortad, NumPy, JAX, PyTorch or Warp is missing.
        add_test(NAME equilibrium_gs_solovev_operation_python
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/test/check_gs_solovev_operation.py
                ${MILCA_OPERATIONS_LIBRARY})
        set_tests_properties(equilibrium_gs_solovev_operation_python PROPERTIES
            TIMEOUT 120 SKIP_RETURN_CODE 77
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
        milca_test_labels(equilibrium_gs_solovev_operation_python fast
            CLASSES equilibrium TARGETS milca_operations)
        add_test(NAME nested_operation_python
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/test/check_nested_operation.py
                ${MILCA_OPERATIONS_LIBRARY})
        set_tests_properties(nested_operation_python PROPERTIES
            TIMEOUT 120 SKIP_RETURN_CODE 77
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
        milca_test_labels(nested_operation_python fast
            CLASSES mhd TARGETS milca_operations)
        add_test(NAME equilibrium_gs_free_operation_python
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/test/check_gs_free_operation.py
                ${MILCA_OPERATIONS_LIBRARY})
        set_tests_properties(equilibrium_gs_free_operation_python PROPERTIES
            TIMEOUT 1200 SKIP_RETURN_CODE 77
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
        milca_test_labels(equilibrium_gs_free_operation_python slow
            CLASSES equilibrium TARGETS milca_operations)
    endif()
endif()

# No MILCA library of the equilibrium layer and below needs GCC's heap
# trampoline runtime (#725).
if(NOT MILCA_OPERATIONS_TREE AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
        AND NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
    add_test(NAME equilibrium_libraries_without_trampolines
        COMMAND ${CMAKE_COMMAND}
            "-DFILES=$<TARGET_FILE:milca_fem2d>|$<TARGET_FILE:milca_field>|$<TARGET_FILE:milca_equilibrium>"
            -DNM=${CMAKE_NM} -DREADELF=${CMAKE_READELF}
            -P ${CMAKE_SOURCE_DIR}/cmake/milca_check_operations_library.cmake)
    milca_test_labels(equilibrium_libraries_without_trampolines fast
        CLASSES equilibrium TARGETS milca_fem2d milca_field milca_equilibrium)
endif()
