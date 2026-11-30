###################################################################################################
#
# Module executiontree
#
###################################################################################################

add_library( walberla_executiontree )
add_library( walberla::executiontree ALIAS walberla_executiontree )
target_link_libraries( walberla_executiontree PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_executiontree PUBLIC walberla::walberla )

if(NOT WALBERLA_SUPPRESS_DEPRECATIONS)
    set_target_properties(
        walberla_executiontree
        PROPERTIES
        DEPRECATION "The walberla::executiontree module is deprecated and will be removed in waLBerla 7.6. To disable this warning set WALBERLA_SUPPRESS_DEPRECATIONS=1"
    )
endif()

target_sources( walberla_executiontree
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
    FILES
    include/walberla/executiontree/ExecutionTreeSweep.h
    include/walberla/executiontree/ExecutionTree.h
    include/walberla/executiontree/ExecutionTree.impl.h
)

target_sources( walberla_executiontree
    PRIVATE
    src/ExecutionTree.cpp
)

if( $CACHE{WALBERLA_BUILD_TESTS} AND WALBERLA_TEST_DEPRECATED_MODULES )
    add_subdirectory( tests )
endif()
            
###################################################################################################
