# Operations with value, JVP and VJP behind fortad's C contract (fortad.op.v1),
# called from JAX, PyTorch and Warp through the Python package fortad.
target_sources(milca_equilibrium PRIVATE src/equilibrium/gs_solovev_operation.f90)
add_executable(test_gs_solovev_operation test/test_gs_solovev_operation.f90)
target_link_libraries(test_gs_solovev_operation PRIVATE milca_gs_cf_test)
add_test(NAME equilibrium_gs_solovev_operation COMMAND test_gs_solovev_operation)
set_tests_properties(equilibrium_gs_solovev_operation PROPERTIES TIMEOUT 60
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
milca_test_labels(equilibrium_gs_solovev_operation fast CLASSES equilibrium
    TARGETS test_gs_solovev_operation)

if(MILCA_BUILD_OPERATIONS)
    # All equilibrium objects, so that every entry point is exported.
    add_library(milca_operations SHARED $<TARGET_OBJECTS:milca_equilibrium>)
    target_link_libraries(milca_operations PRIVATE milca_equilibrium)
    if(Python3_FOUND)
        # Exit code 77: fortad, NumPy, JAX, PyTorch or Warp is missing.
        add_test(NAME equilibrium_gs_solovev_operation_python
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/test/check_gs_solovev_operation.py
                $<TARGET_FILE:milca_operations>)
        set_tests_properties(equilibrium_gs_solovev_operation_python PROPERTIES
            TIMEOUT 120 SKIP_RETURN_CODE 77
            ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1" PROCESSORS 4)
        milca_test_labels(equilibrium_gs_solovev_operation_python fast
            CLASSES equilibrium TARGETS milca_operations)
    endif()
endif()
