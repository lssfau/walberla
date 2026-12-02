
###################################################################################################
#
# Module rigid particle dynamics (RPD)
#
###################################################################################################

add_library( walberla_mesa_pd )
add_library( walberla::mesa_pd ALIAS walberla_mesa_pd )
set_target_properties( walberla_mesa_pd PROPERTIES EXPORT_NAME mesa_pd )

target_link_libraries( walberla_mesa_pd PRIVATE walberla::compiler_flags walberla::coverage )
target_link_libraries( walberla_mesa_pd PUBLIC walberla::walberla )

if(OPENMESH_CORE_FOUND)
    set( WALBERLA_MESAPD_CONVEX_POLYHEDRON_AVAILABLE ON CACHE INTERNAL "")
    target_link_libraries( walberla_mesa_pd PUBLIC walberla::mesh )
    message( DEBUG "MESA-PD: ConvexPolyhedron shape is available (OpenMesh dependency satisfied)" )
else()
    set( WALBERLA_MESAPD_CONVEX_POLYHEDRON_AVAILABLE OFF CACHE INTERNAL "")
    message( DEBUG "MESA-PD: ConvexPolyhedron shape is unavailable (OpenMesh not found)" )
endif()

############################################################################################################################
#
# Source Tree
#
############################################################################################################################

target_sources(
    walberla_mesa_pd
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS "include"
)

add_subdirectory(include/mesa_pd)
add_subdirectory(src)

###################################################################################################
# Testsuite
###################################################################################################

if( WALBERLA_BUILD_TESTS )
    add_subdirectory( tests )
endif()


############################################################################################################################
#
# Coverage
#
############################################################################################################################

walberla_cover_directories( include/mesa_pd src )

############################################################################################################################
#
# Documentation
#
############################################################################################################################

if(WALBERLA_BUILD_DOC)
    walberla_add_doxygen_inputs(
        ${CMAKE_CURRENT_SOURCE_DIR}/docs
        ${CMAKE_CURRENT_SOURCE_DIR}/include/mesa_pd
    )
endif()

############################################################################################################################
#
# Installation
#
############################################################################################################################

install(
    TARGETS walberla_mesa_pd
    EXPORT walberla-targets
    FILE_SET HEADERS
)
