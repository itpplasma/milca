# Free boundary of the spline-Fourier map by the energy trust region
# (free_solver = 'trust', free_start = 'deck') on the synthetic tokamak mgrid
# (MGRID), from the deck CONFIG with SETTINGS (namelist entries ending in a
# comma) and from the same deck with FROM replaced by TO, a start so far off
# that the boundary leaves the shell of the vacuum term fixed at the start.
# The far start must rebase the vacuum term at accepted steps and end at the
# equilibrium of the deck start, to SCALE times the tolerances of CHECK.
# SETTINGS choose the slice angle: the frozen one keeps the angle of the start,
# in which four poloidal modes cannot hold the solution of a distant start.
# Prints the wall time of both solves.
file(MAKE_DIRECTORY "${WORK}")
execute_process(COMMAND "${MGRID}" tokamak "${WORK}/mgrid_tokamak.nc"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "synthetic mgrid failed: ${output}${errors}")
endif()
file(READ "${CONFIG}" deck)
string(FIND "${deck}" "${FROM}" at)
if(at LESS 0)
    message(FATAL_ERROR "${FROM} is not in ${CONFIG}")
endif()
set(times "")
foreach(start near far)
    string(REPLACE "extcur(1)" "${SETTINGS} free_solver = 'trust', free_start = 'deck', extcur(1)"
        text "${deck}")
    if(start STREQUAL "far")
        string(REPLACE "${FROM}" "${TO}" text "${text}")
    endif()
    file(MAKE_DIRECTORY "${WORK}/${start}/output")
    file(WRITE "${WORK}/${start}/input.nml" "${text}")
    file(CREATE_LINK "${WORK}/mgrid_tokamak.nc" "${WORK}/${start}/mgrid_tokamak.nc" COPY_ON_ERROR)
    set(ENV{MILCA_SF_VERBOSE} 1)
    string(TIMESTAMP t0 "%s%f")
    execute_process(COMMAND "${APP}" --config input.nml WORKING_DIRECTORY "${WORK}/${start}"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
    string(TIMESTAMP t1 "%s%f")
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "nested_equilibrium (${start}) failed: ${output}${errors}")
    endif()
    if(NOT output MATCHES "spline_fourier free boundary: status 0,")
        message(FATAL_ERROR "the ${start} start did not converge: ${output}")
    endif()
    if(start STREQUAL "far" AND NOT output MATCHES "boundary term rebased")
        message(FATAL_ERROR "the far start never rebased the vacuum term: ${output}")
    endif()
    math(EXPR ms "(${t1} - ${t0})/1000")
    string(APPEND times " ${start} ${ms} ms")
endforeach()
execute_process(COMMAND "${CHECK}" "${WORK}/far/output/nested_equilibrium.nc"
    "${WORK}/near/output/nested_equilibrium.nc" ${SCALE}
    RESULT_VARIABLE status OUTPUT_VARIABLE check_output ERROR_VARIABLE errors)
message(STATUS "far against deck start: ${check_output}wall time:${times}")
if(NOT status EQUAL 0)
    message(FATAL_ERROR "result check failed: ${check_output}${errors}")
endif()
