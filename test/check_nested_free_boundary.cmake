# Free-boundary nested_equilibrium on a synthetic mgrid (test_mgrid_field
# tokamak): the solve with coupling_margin 0.6 must converge, and the
# solve with coupling_margin 0.3 must give the same equilibrium within the
# tolerances of test_nested_equilibrium_app (axis 1.5 mm, wb 2e-5, volume
# 1e-4, edge iota 1e-3). The exterior Steklov-Poincare coupling is exact,
# so the equilibrium does not depend on where Gamma_c lies.
# With VACUA (for example "bem;shell") the solves run at the first margin
# with each vacuum instead, and must give the same equilibrium. SETTINGS
# (namelist settings separated by ";") runs one solve per entry instead, for
# example two discretisations of the same deck. With EXPECTED ("raxis wb
# volume iota_edge") every solve must give these values. TRIANGLE solves on the
# triangle-Fourier map, which Gamma_c and vacuum belong to. The first
# solve exports its surfaces (MILCA_NESTED_EXPORT), and the exported s = 1
# surface must enclose the solved volume.
file(MAKE_DIRECTORY "${WORK}")
execute_process(COMMAND "${MGRID}" tokamak "${WORK}/mgrid_tokamak.nc"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "synthetic mgrid failed: ${output}${errors}")
endif()
file(READ "${CONFIG}" deck)
set(values "${EXPECTED}")
if(DEFINED SETTINGS)
    set(cases ${SETTINGS})
elseif(DEFINED VACUA)
    set(cases ${VACUA})
else()
    set(cases 0.6 0.3)
endif()
set(index 0)
foreach(case ${cases})
    math(EXPR index "${index} + 1")
    if(DEFINED SETTINGS)
        set(margin "setting-${index}")
        set(setting "${case}")
    elseif(DEFINED VACUA)
        set(margin "0.6-${case}")
        set(setting "coupling_margin = 0.6, vacuum = '${case}'")
    else()
        set(margin ${case})
        set(setting "coupling_margin = ${case}")
    endif()
    if(TRIANGLE)
        string(APPEND setting ", discretisation = 'triangle', boundary_nodes = 24, iota_nodes = 6")
    endif()
    file(MAKE_DIRECTORY "${WORK}/margin-${margin}/output")
    string(REPLACE "extcur(1)" "${setting}, extcur(1)" text "${deck}")
    file(WRITE "${WORK}/margin-${margin}/input.nml" "${text}")
    file(CREATE_LINK "${WORK}/mgrid_tokamak.nc" "${WORK}/margin-${margin}/mgrid_tokamak.nc"
        COPY_ON_ERROR)
    if(values STREQUAL "")
        file(REMOVE_RECURSE "${WORK}/margin-${margin}/export")
        set(ENV{MILCA_NESTED_EXPORT} "${WORK}/margin-${margin}/export")
    else()
        unset(ENV{MILCA_NESTED_EXPORT})
    endif()
    execute_process(COMMAND "${APP}" --config input.nml
        WORKING_DIRECTORY "${WORK}/margin-${margin}"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "nested_equilibrium failed: ${output}${errors}")
    endif()
    if(values STREQUAL "")
        # first solve: its raxis, wb, volume and edge iota become the reference
        execute_process(COMMAND "${CHECK}"
            "${WORK}/margin-${margin}/output/nested_equilibrium.nc" 0 1 1 0
            OUTPUT_VARIABLE check_output ERROR_VARIABLE errors)
        string(REGEX MATCH "iota edge: +([^ ]+) +([^ ]+) +([^ ]+) +([^ \n]+)" found
            "${check_output}")
        set(values "${CMAKE_MATCH_2} ${CMAKE_MATCH_3} ${CMAKE_MATCH_1} ${CMAKE_MATCH_4}")
        if(NOT found OR errors MATCHES "not converged")
            message(FATAL_ERROR "no converged result: ${check_output}${errors}")
        endif()
        message(STATUS "margin ${margin}: raxis, wb, volume, iota edge ${values}")
        execute_process(COMMAND "${CHECK}"
            "${WORK}/margin-${margin}/output/nested_equilibrium.nc" boundary
            "${WORK}/margin-${margin}/export/surface_s1.00.txt"
            RESULT_VARIABLE status OUTPUT_VARIABLE check_output ERROR_VARIABLE errors)
        if(NOT status EQUAL 0)
            message(FATAL_ERROR "exported boundary check failed: ${check_output}${errors}")
        endif()
        message(STATUS "${check_output}")
    else()
        separate_arguments(expected UNIX_COMMAND "${values}")
        execute_process(COMMAND "${CHECK}"
            "${WORK}/margin-${margin}/output/nested_equilibrium.nc" ${expected}
            RESULT_VARIABLE status OUTPUT_VARIABLE check_output ERROR_VARIABLE errors)
        if(NOT status EQUAL 0)
            message(FATAL_ERROR "result check failed: ${check_output}${errors}")
        endif()
        message(STATUS "${check_output}")
    endif()
endforeach()
