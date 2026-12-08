# The generated integer Landreman deck must describe the analytic field:
# the direct flux map's coarse stage on it reproduces B within twice its observed error.
file(MAKE_DIRECTORY "${WORK}")
execute_process(COMMAND "${DECKGEN}" deck "${WORK}/input.integer"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "deck generation failed: ${output}${errors}")
endif()
execute_process(COMMAND ${CMAKE_COMMAND} -E env MILCA_FM3_EXACT=landreman-integer
    "${FLUX_MAP}" "${WORK}/input.integer" "${WORK}/out" 2:2:9 WORKING_DIRECTORY "${WORK}"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "flux map failed: ${output}${errors}")
endif()
string(REGEX MATCH "volume relative L2 error of B +([-+.0-9Ee]+)" found "${output}")
if(NOT found)
    message(FATAL_ERROR "no field error reported: ${output}")
endif()
set(error "${CMAKE_MATCH_1}")
message(STATUS "volume relative L2 error of B ${error}")
if(NOT error LESS 7e-2)
    message(FATAL_ERROR "field error ${error} exceeds 7e-2")
endif()
