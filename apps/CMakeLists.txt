# Tools
if(WALBERLA_BUILD_TOOLS)
    add_subdirectory (tools)
endif()

# Tutorials
if(WALBERLA_BUILD_TUTORIALS)
    add_subdirectory (tutorials)
endif()

# Examples
if(WALBERLA_BUILD_EXAMPLES)
    add_subdirectory (examples)
endif()

# Documentation
if(WALBERLA_BUILD_DOC)
    walberla_add_doxygen_inputs(
        ${CMAKE_CURRENT_SOURCE_DIR}/examples
        ${CMAKE_CURRENT_SOURCE_DIR}/tutorials
    )
endif()
