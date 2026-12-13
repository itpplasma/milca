# Free-boundary alternative divertors (docs/edge-divertor.md, Free-boundary
# equilibria). MODE=equilibrium CASE=sn|xd|sx: gs_free with the coil-current
# inverse in WORK/CASE, the single null from a filament seed, the shapes
# continued from it. MODE=loads: edge_divertor on the three equilibria with
# MARKERS markers and the physical-plausibility checks of the shares.
find_program(NCDUMP ncdump REQUIRED)
set(inputs "${SRC}/test/edge_divertor_gs")

function(nc_value file name result)
    execute_process(COMMAND "${NCDUMP}" -v ${name} "${file}"
        OUTPUT_VARIABLE data RESULT_VARIABLE rc)
    string(REGEX MATCH "[\n ]${name} = ([^;]+);" match "${data}")
    if(NOT rc EQUAL 0 OR NOT match)
        message(FATAL_ERROR "missing result variable ${name} in ${file}")
    endif()
    string(REGEX REPLACE "[ \n]+" "" values "${CMAKE_MATCH_1}")
    set(${result} "${values}" PARENT_SCOPE)
endfunction()

if(MODE STREQUAL "equilibrium")
    set(dir "${WORK}/${CASE}")
    file(REMOVE_RECURSE "${dir}")
    file(MAKE_DIRECTORY "${dir}")
    foreach(name boundary.dat coils.txt profile.dat ${CASE}.cons)
        file(COPY "${inputs}/${name}" DESTINATION "${dir}")
    endforeach()
    set(common "boundary_file = 'boundary.dat', boundary_nodes = 128, degree = 3,
 coil_file = 'coils.txt', profile_file = 'profile.dat', plasma_ellipse = 1.65, 0.45, 0.75,
 chain_nodes = 64, lcfs_mode = 'xpoint', axis_guess = 1.68, 0.0, xpoint_guess = 1.458, -0.987,
 search_radius = 0.25, fit = 'bounded', constraints_file = '${CASE}.cons', lambda = 10,
 max_refits = 6, refit_tolerance = 0.05, fit_step_tolerance = 1e-4, error_estimate = .false.")
    if(CASE STREQUAL "sn")
        # start currents of a filament-plasma least-squares fit to sn.cons
        set(start "currents = 379937, -675827, -370855, 501314, 473930, -95923.4, -83433.4,
 -407857, -517848, 688784, -224298, 602780, 667162, 336249, -26256.7, -227638, -363107,
 seed_current = 1.45e6")
    else()
        nc_value("${WORK}/sn/output/gs_free.nc" circuit_currents currents)
        set(start "currents = ${currents}, seed_mesh_file = '../sn/mesh.dat',
 continuation_steps = 6")
    endif()
    file(WRITE "${dir}/input.nml" "&gs_free\n ${common},\n ${start}\n/\n")
    execute_process(COMMAND "${GS_FREE}" --config input.nml WORKING_DIRECTORY "${dir}"
        RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "gs_free ${CASE} failed: ${out}${err}")
    endif()
    string(REGEX MATCHALL "inverse step [^\n]*" passes "${out}")
    string(REPLACE ";" "\n" passes "${passes}")
    message(STATUS "${passes}")
    nc_value("${dir}/output/gs_free.nc" refit_converged converged)
    if(NOT converged EQUAL 1)
        message(FATAL_ERROR "${CASE}: the plasma-boundary chain did not converge")
    endif()
elseif(MODE STREQUAL "loads")
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    foreach(case X01 X05 X06)
        string(TOLOWER "${case}" lower)
        file(READ "${inputs}/${lower}.nml" text)
        string(REGEX REPLACE "markers = [0-9]+" "markers = ${MARKERS}" text "${text}")
        string(REGEX REPLACE "grid_nodes = [0-9, ]+\n" "grid_nodes = ${GRID}\n" text "${text}")
        string(REGEX REPLACE "field_nodes = [0-9, ]+\n" "field_nodes = ${FIELD}\n" text "${text}")
        file(WRITE "${WORK}/${lower}.nml" "${text}")
        execute_process(COMMAND "${EDGE}" --config ${lower}.nml WORKING_DIRECTORY "${WORK}"
            RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
        if(NOT status EQUAL 0)
            message(FATAL_ERROR "edge_divertor ${case}-GS failed: ${out}${err}")
        endif()
    endforeach()
    execute_process(COMMAND "${Python3_EXECUTABLE}" -I "${SRC}/test/edge_divertor_gs_shares.py"
        "${WORK}/output" RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
    message(STATUS "${out}")
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "share checks failed: ${out}${err}")
    endif()
else()
    message(FATAL_ERROR "MODE is equilibrium or loads")
endif()
