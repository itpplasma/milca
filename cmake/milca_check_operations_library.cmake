# LIBRARY must not need GCC's heap trampoline runtime
# (__gcc_nested_func_ptr_*, libgcc_s from GCC 14 on) or an executable stack,
# so that it loads next to an older libgcc_s already in the process.
execute_process(COMMAND "${NM}" -D --undefined-only "${LIBRARY}"
    OUTPUT_VARIABLE undefined RESULT_VARIABLE result)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "${NM} cannot read ${LIBRARY}")
endif()
string(REGEX MATCHALL "__gcc_nested_func_ptr_[a-z]+" trampolines "${undefined}")
if(trampolines)
    list(REMOVE_DUPLICATES trampolines)
    message(FATAL_ERROR "${LIBRARY} needs heap trampolines: ${trampolines}")
endif()
execute_process(COMMAND "${READELF}" -lW "${LIBRARY}"
    OUTPUT_VARIABLE headers RESULT_VARIABLE result)
string(REGEX MATCH "GNU_STACK[^\n]*" stack "${headers}")
if(NOT result EQUAL 0 OR NOT stack)
    message(FATAL_ERROR "${LIBRARY} has no GNU_STACK header")
endif()
if(stack MATCHES "RWE")
    message(FATAL_ERROR "${LIBRARY} needs an executable stack: ${stack}")
endif()
message(STATUS "${LIBRARY}: no heap trampolines, non-executable stack")
