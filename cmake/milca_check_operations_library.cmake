# The '|'-separated FILES must not need GCC's heap trampoline runtime
# (__gcc_nested_func_ptr_*, libgcc_s from GCC 14 on): an internal procedure
# passed as an argument creates one, and a library that needs it does not load
# next to an older libgcc_s already in the process. Shared libraries and
# executables must also not need an executable stack.
string(REPLACE "|" ";" files "${FILES}")
foreach(file IN LISTS files)
    if(file MATCHES "\\.a$")
        execute_process(COMMAND "${NM}" -A --undefined-only "${file}"
            OUTPUT_VARIABLE undefined RESULT_VARIABLE result)
    else()
        execute_process(COMMAND "${NM}" -D --undefined-only "${file}"
            OUTPUT_VARIABLE undefined RESULT_VARIABLE result)
    endif()
    if(NOT result EQUAL 0)
        message(FATAL_ERROR "${NM} cannot read ${file}")
    endif()
    string(REGEX MATCHALL "[^\n]*__gcc_nested_func_ptr_[a-z]+" trampolines
        "${undefined}")
    if(trampolines)
        list(REMOVE_DUPLICATES trampolines)
        string(REPLACE ";" "\n" trampolines "${trampolines}")
        message(FATAL_ERROR "${file} needs heap trampolines:\n${trampolines}")
    endif()
    if(NOT file MATCHES "\\.a$")
        execute_process(COMMAND "${READELF}" -lW "${file}"
            OUTPUT_VARIABLE headers RESULT_VARIABLE result)
        string(REGEX MATCH "GNU_STACK[^\n]*" stack "${headers}")
        if(NOT result EQUAL 0 OR NOT stack)
            message(FATAL_ERROR "${file} has no GNU_STACK header")
        endif()
        if(stack MATCHES "RWE")
            message(FATAL_ERROR "${file} needs an executable stack: ${stack}")
        endif()
    endif()
    message(STATUS "${file}: no heap trampolines")
endforeach()
