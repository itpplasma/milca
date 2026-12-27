set(page ${WORK}/quantity-page-${PAGE}.md)
execute_process(COMMAND ${PROGRAM} ${PAGE} ${SOURCE}/knowledge OUTPUT_FILE ${page}
    RESULT_VARIABLE result ERROR_VARIABLE errors)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "plasma_tables ${PAGE}: ${errors}")
endif()
execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files ${page}
    ${SOURCE}/doc/user/quantities/${PAGE}.md RESULT_VARIABLE result)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "doc/user/quantities/${PAGE}.md is not up to date: write it with plasma_tables ${PAGE}")
endif()
