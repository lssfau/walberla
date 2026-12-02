###################################################################################################
#
# Module walberla::pde
#
###################################################################################################

add_library( walberla_pde )
add_library( walberla::pde ALIAS walberla_pde )
set_target_properties( walberla_pde PROPERTIES EXPORT_NAME pde )

target_link_libraries( walberla_pde PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_pde PUBLIC walberla::walberla )

###################################################################################################
# Source Tree
###################################################################################################

target_sources(
    walberla_pde
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
)

add_subdirectory( include/walberla/pde )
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
    TARGETS walberla_pde
    EXPORT walberla-targets
    FILE_SET HEADERS
)
