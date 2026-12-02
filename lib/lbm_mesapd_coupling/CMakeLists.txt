
###################################################################################################
#
# Module walberla::lbm - mesapd - coupling
#
###################################################################################################

add_library( walberla_lbm_mesapd_coupling )
add_library( walberla::lbm_mesapd_coupling ALIAS walberla_lbm_mesapd_coupling )
set_target_properties( walberla_lbm_mesapd_coupling PROPERTIES EXPORT_NAME lbm_mesapd_coupling )

target_link_libraries( walberla_lbm_mesapd_coupling PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_lbm_mesapd_coupling PUBLIC walberla::walberla walberla::lbm walberla::mesa_pd )
if( ${WALBERLA_BUILD_WITH_GPU_SUPPORT} )
      target_link_libraries( walberla_lbm_mesapd_coupling PUBLIC walberla::gpu )
endif()

# Maximum number of particles that may overlap with a cell. For fully resolved particles, 2 should normally be
# sufficient (for a sufficiently high stiffness in the DEM).
set(MAX_PARTICLES_PER_CELL 2)
add_custom_target(MAX_PARTICLES_PER_CELL) # Make it a target such that the code generation runs again if changed
target_compile_definitions( walberla_lbm_mesapd_coupling PUBLIC MAX_PARTICLES_PER_CELL=${MAX_PARTICLES_PER_CELL} )

###################################################################################################
# Source Tree
###################################################################################################

target_sources(
    walberla_lbm_mesapd_coupling
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
)

add_subdirectory( include/walberla/lbm_mesapd_coupling )
add_subdirectory( src )
if( WALBERLA_BUILD_WITH_CODEGEN )
    add_subdirectory( codegen )
endif()

###################################################################################################
# Testsuite
###################################################################################################

if( WALBERLA_BUILD_TESTS )
    add_subdirectory( tests )
endif()

############################################################################################################################
#
# Documentation
#
############################################################################################################################

if(WALBERLA_BUILD_DOC)
    walberla_add_doxygen_inputs(
        ${CMAKE_CURRENT_SOURCE_DIR}/include/walberla
    )
endif()

############################################################################################################################
#
# Installation
#
############################################################################################################################

install(
    TARGETS walberla_lbm_mesapd_coupling
    EXPORT walberla-targets
    FILE_SET HEADERS
)
