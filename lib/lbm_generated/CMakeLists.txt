add_library( walberla_lbm_generated )
add_library( walberla::lbm_generated ALIAS walberla_lbm_generated )
set_target_properties( walberla_lbm_generated PROPERTIES EXPORT_NAME lbm_generated )

target_link_libraries( walberla_lbm_generated PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_lbm_generated PUBLIC walberla::walberla walberla::lbm )
if( ${WALBERLA_BUILD_WITH_GPU_SUPPORT} )
    target_link_libraries( walberla_lbm_generated PUBLIC walberla::gpu )
endif()

###################################################################################################
# Source Tree
###################################################################################################

target_sources(
    walberla_lbm_generated
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
)

add_subdirectory( include/walberla/lbm_generated )
add_subdirectory( src )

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
    TARGETS walberla_lbm_generated
    EXPORT walberla-targets
    FILE_SET HEADERS
)
