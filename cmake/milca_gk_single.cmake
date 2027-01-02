# The step of the flux tube in single precision on the processor: the sources of the right-hand side once more, with
# real32 and module names of their own. Each formula has one source.
foreach(source core/fourier_batch generated/milca_gk_tube_leaves generated/milca_gk_tube_batch
        continuum/gk_dougherty continuum/gk_tube_step)
    set(from ${CMAKE_CURRENT_SOURCE_DIR}/src/${source}.f90)
    get_filename_component(name ${source} NAME)
    set(to ${CMAKE_CURRENT_BINARY_DIR}/single/${name}_single.f90)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${from})
    file(READ ${from} text)
    string(REPLACE "real64" "real32" text "${text}")
    string(REGEX REPLACE "(milca_fourier_batch|milca_gk_tube_leaves|milca_gk_dougherty|milca_gk_tube_step)" "\\1_single" text "${text}")
    string(REGEX REPLACE "(gk_tube_[a-z]+_batch)_mod" "\\1_single_mod" text "${text}")
    file(CONFIGURE OUTPUT ${to} CONTENT "${text}" @ONLY)
    target_sources(milca_continuum PRIVATE ${to})
endforeach()
target_sources(milca_continuum PRIVATE src/continuum/gk_tube_single.f90)
