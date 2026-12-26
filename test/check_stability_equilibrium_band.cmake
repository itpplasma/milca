# The band of a growth rate from a finer equilibrium: mhd_stability with a coarse and a
# finer equilibrium must end on the rate of a direct run on the finer one with the
# harmonics it chose.
file(MAKE_DIRECTORY "${WORK}/output")
file(READ "${DECK}" deck)
function(run out)
    execute_process(COMMAND ${ARGN} WORKING_DIRECTORY "${WORK}"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE output)
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "${ARGN} failed: ${output}")
    endif()
    set(${out} "${output}" PARENT_SCOPE)
endfunction()
foreach(size "4;3" "6;5" "8;6")
    list(GET size 0 mpol)
    list(GET size 1 ntor)
    string(REGEX REPLACE "map_mpol = 10, map_ntor = 8, radial_elements = 8"
        "map_mpol = ${mpol}, map_ntor = ${ntor}, radial_elements = ${mpol}" level "${deck}")
    string(REPLACE "wout_precise_qa_milca" "wout_${mpol}" level "${level}")
    file(WRITE "${WORK}/${mpol}.nml" "${level}")
    run(output ${EQUILIBRIUM} --config ${mpol}.nml)
endforeach()
set(settings "mass_density = 3.34e-7, cells = 4, bns = 41, bnz = 48, nzeta = 12, ntheta = 48")
file(WRITE "${WORK}/band.nml" "&stability equilibrium = 'wout_4.nc',
    equilibrium_fine = 'wout_6.nc', accuracy = 1, rows = -5,11,13, ${settings} /\n")
file(WRITE "${WORK}/direct.nml" "&stability equilibrium = 'wout_6.nc',
    rows = -5,9,15, -3,4,11, -7,13,20, ${settings} /\n")
run(band ${STABILITY} band.nml)
run(direct ${STABILITY} direct.nml)
set(number "([0-9]).([0-9]+)E.05")
if(NOT direct MATCHES "growth rate +${number} 1/s")
    message(FATAL_ERROR "no growth rate: ${direct}")
endif()
set(expected ${CMAKE_MATCH_1}${CMAKE_MATCH_2})
if(NOT band MATCHES "finer equilibrium: growth rate +${number} 1/s")
    message(FATAL_ERROR "no rate of the finer equilibrium: ${band}")
endif()
math(EXPR error "${CMAKE_MATCH_1}${CMAKE_MATCH_2} - ${expected}")
# The coarse equilibrium is 137 of these units (1e-4 of 1e5 1/s) lower.
if(error GREATER 5 OR error LESS -5)
    message(FATAL_ERROR "direct run ${direct}, with band ${band}")
endif()
# Without equilibrium_fine the band follows from the neighbour that nested_equilibrium wrote. With m <= 4
# there is no band, and the rate must not count as accurate. With m <= 8 the rate is that of m <= 10
# (1.3242e5 1/s, 26 December 2026) and the band is far below its last digit but one.
foreach(mpol 4 8)
    file(WRITE "${WORK}/automatic.nml" "&stability equilibrium = 'wout_${mpol}.nc', accuracy = 1, rows = -5,11,13, ${settings} /\n")
    run(automatic_${mpol} ${STABILITY} automatic.nml)
endforeach()
if(NOT automatic_4 MATCHES "too coarse for an error band" OR NOT automatic_4 MATCHES "accuracy not reached")
    message(FATAL_ERROR "the unresolved equilibrium goes unnoticed: ${automatic_4}")
endif()
if(NOT automatic_8 MATCHES "another resolution: growth rate +1.32[0-9]+E.05 1/s, error band +[0-9.]+E.0[0-2] 1/s")
    message(FATAL_ERROR "no error band below 1e3 1/s: ${automatic_8}")
endif()
if(NOT automatic_8 MATCHES "family n = +1: growth rate +1.324[0-9]E.05 ")
    message(FATAL_ERROR "wrong growth rate: ${automatic_8}")
endif()
# A table around n = -5 converges to 1.585e5 1/s and misses the faster modes at n = -9 to -13. Their own table
# gives a lower bound of the rate, which the refined run must reach.
file(WRITE "${WORK}/refined.nml" "&stability equilibrium = 'wout_6.nc',
    accuracy = 0.1, gam = 0, rows = -5,11,13, ${settings} /\n")
file(WRITE "${WORK}/bound.nml" "&stability equilibrium = 'wout_6.nc',
    gam = 0, rows = -9,18,25, -11,22,30, -13,27,35, ${settings} /\n")
run(refined ${STABILITY} refined.nml)
run(bound ${STABILITY} bound.nml)
if(NOT bound MATCHES "growth rate +${number} 1/s")
    message(FATAL_ERROR "no growth rate: ${bound}")
endif()
set(expected ${CMAKE_MATCH_1}${CMAKE_MATCH_2})
if(NOT refined MATCHES "family n = +1: growth rate +${number} ")
    message(FATAL_ERROR "no refined growth rate: ${refined}")
endif()
if("${CMAKE_MATCH_1}${CMAKE_MATCH_2}" LESS "${expected}")
    message(FATAL_ERROR "missed the faster mode of ${bound} in ${refined}")
endif()
