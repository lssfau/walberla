###################################################################################################
#
# Module lbm
#
###################################################################################################

add_library( walberla_lbm )
add_library( walberla::lbm ALIAS walberla_lbm )
target_link_libraries( walberla_lbm PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_lbm PUBLIC walberla::walberla )

###################################################################################################
# Source Tree
###################################################################################################

target_sources(
    walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
)

add_subdirectory( include/walberla/lbm )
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
