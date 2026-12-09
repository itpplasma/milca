# Manufactured vacuum free boundary (test_manufactured_ellipse): a coil field
# for which the rotating ellipse S_e is a flux surface. Each entry of SETTINGS
# (namelist settings separated by ";") is one nested_equilibrium solve, whose
# exported boundary must lie within TOL (m) of S_e.
file(MAKE_DIRECTORY "${WORK}")
execute_process(COMMAND "${GEN}" mgrid "${WORK}"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
message(STATUS "${output}")
if(NOT status EQUAL 0)
    message(FATAL_ERROR "manufactured mgrid failed: ${output}${errors}")
endif()
file(READ "${WORK}/input.nml" deck)
set(index 0)
foreach(setting ${SETTINGS})
    math(EXPR index "${index} + 1")
    set(run "${WORK}/run-${index}")
    file(REMOVE_RECURSE "${run}")
    file(MAKE_DIRECTORY "${run}")
    string(REPLACE "&nested_input" "&nested_input\n  ${setting}" text "${deck}")
    file(WRITE "${run}/input.nml" "${text}")
    file(CREATE_LINK "${WORK}/mgrid.nc" "${run}/mgrid.nc" COPY_ON_ERROR)
    set(ENV{MILCA_NESTED_EXPORT} "${run}/export")
    execute_process(COMMAND "${APP}" --config input.nml WORKING_DIRECTORY "${run}"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "nested_equilibrium failed (${setting}): ${output}${errors}")
    endif()
    execute_process(COMMAND "${GEN}" check "${run}/export/surface_s1.00.txt" "${TOL}"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
    message(STATUS "${setting}: ${output}")
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "${setting}: ${output}${errors}")
    endif()
endforeach()
