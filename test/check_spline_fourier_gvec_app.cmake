# Import DECK, solve it with spline_fourier at RESOLUTION "elements degree
# mpol ntor" from an angle of GVEC's lambda space, and check W and the axis against GVEC
# (test_spline_fourier_gvec_app). KEYS: extra namelist keys (optional file),
# EXTRA: further keys (optional string, e.g. direction = 'direct',).
# REJECT: keys (optional string) that the app must refuse with an error stop
# naming the first key. BAND: axis radius and distance of the flux surfaces
# (m) that the error bands have to hold (optional list).
file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${WORK}/output")
execute_process(COMMAND "${IMPORT}" --format vmec "${DECK}" base.nml
    WORKING_DIRECTORY "${WORK}" RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "milca_import failed: ${out}${err}")
endif()
# The band is tested elsewhere and costs several solves here.
if(NOT WORK MATCHES "qa_lowres")
    set(EXTRA "error_band = .false., ${EXTRA}")
endif()
separate_arguments(res UNIX_COMMAND "${RESOLUTION}")
list(GET res 0 elements)
list(GET res 1 degree)
list(GET res 2 mpol)
list(GET res 3 ntor)
set(extra "")
if(KEYS AND EXISTS "${KEYS}")
    file(READ "${KEYS}" extra)
    string(STRIP "${extra}" extra)
endif()
file(READ "${WORK}/base.nml" nml)
string(REPLACE "&nested_input" "&nested_input
  radial_elements = ${elements}, degree = ${degree},
  map_mpol = ${mpol}, map_ntor = ${ntor}, angle_elements = ${elements}, tolerance = 1e-10,
  max_iterations = 400, ${extra} ${EXTRA}" nml "${nml}")
file(WRITE "${WORK}/case.nml" "${nml}")
if(REJECT)
    string(REPLACE "max_iterations = 400," "max_iterations = 400, ${REJECT}" rejected "${nml}")
    file(WRITE "${WORK}/rejected.nml" "${rejected}")
    execute_process(COMMAND "${APP}" --config rejected.nml WORKING_DIRECTORY "${WORK}"
        RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
    string(REGEX MATCH "^[a-z_]+" key "${REJECT}")
    if(status EQUAL 0 OR NOT "${out}${err}" MATCHES "nested_equilibrium: .*${key}")
        message(FATAL_ERROR "nested_equilibrium accepted ${REJECT}: ${out}${err}")
    endif()
endif()
set(ENV{MILCA_NESTED_EXPORT} "${WORK}/out")
execute_process(COMMAND "${APP}" --config case.nml WORKING_DIRECTORY "${WORK}"
    RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "nested_equilibrium failed: ${out}${err}")
endif()
set(args "${WORK}/output/nested_equilibrium.nc" "${WGVEC}" "${TOLW}")
if(AXIS)
    list(APPEND args "${WORK}/out/axis.txt" "${AXIS}" "${TOLAXIS}" ${BAND})
endif()
execute_process(COMMAND "${CHECK}" ${args} RESULT_VARIABLE status OUTPUT_VARIABLE out
    ERROR_VARIABLE err)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "GVEC comparison failed: ${out}${err}")
endif()
message(STATUS "${out}")
