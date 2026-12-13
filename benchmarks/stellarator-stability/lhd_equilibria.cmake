# VMEC++ equilibria of the LHD case for the stellarator_lhd_* tests: the
# vacuum field and profile II at beta0 = 3.86 %.
foreach(beta 0 3.86)
    execute_process(COMMAND ${PYTHON} ${SCRIPT} ${VMECPP} II ${beta} ${WORK}
        RESULT_VARIABLE result OUTPUT_VARIABLE out ERROR_VARIABLE err)
    if(NOT result EQUAL 0)
        message(FATAL_ERROR "lhd_vmecpp.py ${beta}: ${out}${err}")
    endif()
    message(STATUS "${out}")
endforeach()
