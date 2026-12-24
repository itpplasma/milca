# Free-boundary nested_equilibrium on the synthetic tokamak mgrid (test_mgrid_field
# tokamak), the deck CONFIG once per entry of SETTINGS (namelist settings
# separated by ";"). Every solve must give EXPECTED ("raxis wb volume
# iota_edge") within the tolerances of test_nested_equilibrium_app, and its
# exported s = 1 surface (MILCA_NESTED_EXPORT) must enclose the solved volume.
file(MAKE_DIRECTORY "${WORK}")
execute_process(COMMAND "${MGRID}" tokamak "${WORK}/mgrid_tokamak.nc"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "synthetic mgrid failed: ${output}${errors}")
endif()
file(READ "${CONFIG}" deck)
set(index 0)
foreach(setting ${SETTINGS})
    math(EXPR index "${index} + 1")
    set(dir "${WORK}/setting-${index}")
    file(REMOVE_RECURSE "${dir}")
    file(MAKE_DIRECTORY "${dir}/output")
    string(REPLACE "extcur(1)" "${setting}, extcur(1)" text "${deck}")
    file(WRITE "${dir}/input.nml" "${text}")
    file(CREATE_LINK "${WORK}/mgrid_tokamak.nc" "${dir}/mgrid_tokamak.nc" COPY_ON_ERROR)
    set(ENV{MILCA_NESTED_EXPORT} "${dir}/export")
    execute_process(COMMAND "${APP}" --config input.nml WORKING_DIRECTORY "${dir}"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "nested_equilibrium failed: ${output}${errors}")
    endif()
    foreach(check "${EXPECTED}" "boundary ${dir}/export/surface_s1.00.txt")
        separate_arguments(check UNIX_COMMAND "${check}")
        execute_process(COMMAND "${CHECK}" "${dir}/output/nested_equilibrium.nc" ${check}
            RESULT_VARIABLE status OUTPUT_VARIABLE check_output ERROR_VARIABLE errors)
        if(NOT status EQUAL 0)
            message(FATAL_ERROR "result check failed: ${check_output}${errors}")
        endif()
        message(STATUS "${check_output}")
    endforeach()
endforeach()
