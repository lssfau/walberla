#######################################################################################################################
# Documentation - Always Build
#######################################################################################################################

if(WALBERLA_BUILD_DOC)
    walberla_add_doxygen_inputs(
        ${CMAKE_CURRENT_SOURCE_DIR}/docs
        ${CMAKE_CURRENT_SOURCE_DIR}/include/walberla
    )
endif()

#######################################################################################################################
#   Skip if not enabled
#######################################################################################################################

if(NOT WALBERLA_BUILD_WITH_OPENMESH)
    return()
endif()

###################################################################################################
#
# Module mesh (surface meshes via OpenMesh)
#
###################################################################################################

add_library( walberla_mesh )
add_library( walberla::mesh ALIAS walberla_mesh )
set_target_properties( walberla_mesh PROPERTIES EXPORT_NAME mesh )

target_link_libraries( walberla_mesh PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_mesh PUBLIC walberla::walberla OpenMeshCore OpenMeshTools )


###################################################################################################
# Source Tree
###################################################################################################

target_sources(
    walberla_mesh
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
)

add_subdirectory( include/walberla/mesh )
add_subdirectory( src )


###################################################################################################
# Coverage
###################################################################################################

if(WALBERLA_BUILD_WITH_GCOV)
    walberla_cover_directories( include/walberla/mesh src )
endif()

###################################################################################################
# Testsuite
###################################################################################################

if( WALBERLA_BUILD_TESTS )
    add_subdirectory( tests )
endif()

###################################################################################################
# Installation
###################################################################################################

install(
    TARGETS walberla_mesh
    EXPORT walberla-targets
    FILE_SET HEADERS
)
