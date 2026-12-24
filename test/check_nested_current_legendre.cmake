# Prescribed current on the spline-Fourier map, the deck CONFIG with SETTINGS
# (namelist entries ending in a comma) placed before prescribe_current, solved
# with free_solver = 'trust' by the iota loop (nested_match_current, selected by
# current_method = 'iota_loop') and at the default current_method by
# trust-region solves of the Legendre transform W_I. The results must agree
# to SCALE times the tolerances of CHECK, with the loop's result as
# reference, the first solve must run the iota loop and the second none.
# MGRID: the synthetic tokamak mgrid of a free-boundary deck. Prints the wall
# time of both solves.
file(READ "${CONFIG}" deck)
if(DEFINED MGRID)
    file(MAKE_DIRECTORY "${WORK}")
    execute_process(COMMAND "${MGRID}" tokamak "${WORK}/mgrid_tokamak.nc"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "synthetic mgrid failed: ${output}${errors}")
    endif()
endif()
set(times "")
foreach(solver loop trust)
    set(extra "${SETTINGS} free_solver = 'trust',")
    if(solver STREQUAL "loop")
        set(extra "${extra} current_method = 'iota_loop',")
    endif()
    file(MAKE_DIRECTORY "${WORK}/${solver}/output")
    string(REPLACE "prescribe_current" "${extra} prescribe_current" text "${deck}")
    file(WRITE "${WORK}/${solver}/input.nml" "${text}")
    if(DEFINED MGRID)
        file(CREATE_LINK "${WORK}/mgrid_tokamak.nc" "${WORK}/${solver}/mgrid_tokamak.nc"
            COPY_ON_ERROR)
    endif()
    string(TIMESTAMP start "%s%f")
    execute_process(COMMAND "${APP}" --config input.nml WORKING_DIRECTORY "${WORK}/${solver}"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
    string(TIMESTAMP stop "%s%f")
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "nested_equilibrium (${solver}) failed: ${output}${errors}")
    endif()
    if(solver STREQUAL "trust" AND output MATCHES "current iteration")
        message(FATAL_ERROR "the trust-region solve of W_I ran the iota loop: ${output}")
    endif()
    if(solver STREQUAL "loop" AND NOT output MATCHES "current iteration")
        message(FATAL_ERROR "current_method = 'iota_loop' ran no iota loop: ${output}")
    endif()
    math(EXPR ms "(${stop} - ${start})/1000")
    string(APPEND times " ${solver} ${ms} ms")
endforeach()
execute_process(COMMAND "${CHECK}" "${WORK}/trust/output/nested_equilibrium.nc"
    "${WORK}/loop/output/nested_equilibrium.nc" ${SCALE}
    RESULT_VARIABLE status OUTPUT_VARIABLE check_output ERROR_VARIABLE errors)
execute_process(COMMAND "${CHECK}" "${WORK}/loop/output/nested_equilibrium.nc"
    "${WORK}/loop/output/nested_equilibrium.nc"
    OUTPUT_VARIABLE loop_output ERROR_VARIABLE loop_errors)
message(STATUS "iota loop ${loop_output}trust, W_I ${check_output}wall time:${times}")
if(NOT status EQUAL 0)
    message(FATAL_ERROR "result check failed: ${check_output}${errors}")
endif()
