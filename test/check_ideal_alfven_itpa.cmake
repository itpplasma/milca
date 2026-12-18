# ITPA-EP TAE of Koenies et al., Nucl. Fusion 58, 126027 (2018) in full ideal
# MHD (ideal_alfven_vmec on the VMEC++ state of the data directory), run by
# CTest with -P. Inputs: APP (ideal_alfven_vmec), DATA (benchmarks/alfven/itpa
# of the data directory), WORK.
# 1. The m = 10, 11 TAE lies at the 4.01e5 rad/s (63.82 kHz) of CAS3D, the
#    published full-MHD code, within 0.25 % (CAS3D's last digit).
# 2. The exported potential carries the energy of the eigenvector:
#    int rho |grad_perp phi|^2/(2 B^2) dV against (1/2) rho omega^2 int |xi|^2 dV
#    within 1 %, the share of the parallel and compressional displacement.
file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${WORK}")
file(WRITE "${WORK}/tae.in" "${DATA}/wout_itpa201.nc
10.0 3.345243858603886e-8 1.6666666666666667
120 3
-6 5 16
64 1
63.5 24
0
${DATA}/itpa201.bc
63.86 0.0025 0.9975 400 5 16 6
${WORK}/tae.tab
")
execute_process(COMMAND "${APP}" tae.in WORKING_DIRECTORY "${WORK}"
    RESULT_VARIABLE code OUTPUT_VARIABLE out ERROR_VARIABLE err)
message(STATUS "${out}")
if(NOT code EQUAL 0)
    message(FATAL_ERROR "ideal_alfven_vmec failed:\n${out}${err}")
endif()
string(REGEX MATCH "exported mode +([-0-9.E+]+)" m "${out}")
set(f_khz "${CMAKE_MATCH_1}")
string(REGEX MATCH "ratio +([-0-9.E+]+)" m "${out}")
set(ratio "${CMAKE_MATCH_1}")
if(f_khz STREQUAL "" OR ratio STREQUAL "")
    message(FATAL_ERROR "output lacks the exported mode or its energy ratio")
endif()
if(f_khz LESS 63.6615 OR f_khz GREATER 63.9807)
    message(FATAL_ERROR "TAE at ${f_khz} kHz, CAS3D 63.82 kHz")
endif()
if(ratio LESS 0.99 OR ratio GREATER 1.01)
    message(FATAL_ERROR "energy of the potential over that of the eigenvector ${ratio}")
endif()
