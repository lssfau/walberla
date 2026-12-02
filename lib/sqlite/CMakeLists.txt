###################################################################################################
#
# Module sqlite
#
###################################################################################################

add_subdirectory( extern/sqlite3 )

add_library( walberla_sqlite )
add_library( walberla::sqlite ALIAS walberla_sqlite )
set_target_properties( walberla_sqlite PROPERTIES EXPORT_NAME sqlite )

target_link_libraries( walberla_sqlite PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_sqlite PUBLIC walberla::walberla PRIVATE walberla_extern_sqlite3 )

###################################################################################################
# Source Tree
###################################################################################################

target_sources( walberla_sqlite
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
    FILES
    include/walberla/sqlite/SQLite.h
)

target_sources( walberla_sqlite
    PRIVATE
    src/SQLite.cpp
)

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
    TARGETS walberla_sqlite
    EXPORT walberla-targets
    FILE_SET HEADERS
)
