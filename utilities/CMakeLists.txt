waLBerla_link_files_to_builddir( clang-tidy )

if(WALBERLA_BUILD_DOC)
    walberla_add_doxygen_inputs(
        ${CMAKE_CURRENT_SOURCE_DIR}/clang-tidy
        ${CMAKE_CURRENT_SOURCE_DIR}/workflows
    )
endif()
