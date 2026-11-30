###################################################################################################
#
# Module gather ( all-to-one walberla::communication    for output )
#
###################################################################################################

add_library( walberla_gather )
add_library( walberla::gather ALIAS walberla_gather )
target_link_libraries( walberla_gather PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_gather PUBLIC walberla::walberla )

if(NOT WALBERLA_SUPPRESS_DEPRECATIONS)
    set_target_properties(
        walberla_gather
        PROPERTIES
        DEPRECATION "The walberla::gather module is deprecated and will be removed in waLBerla 7.6. To disable this warning set WALBERLA_SUPPRESS_DEPRECATIONS=1"
    )
endif()

target_sources( walberla_gather
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
    FILES
    include/walberla/gather/CellGatherPackInfo.h
    include/walberla/gather/CellGatherPackInfo.impl.h
    include/walberla/gather/GnuPlotGraphWriter.h
    include/walberla/gather/CurveGatherPackInfo.h
    include/walberla/gather/CurveGatherPackInfo.impl.h
    include/walberla/gather/FileGatherScheme.h
    include/walberla/gather/MPIGatherScheme.h
    include/walberla/gather/CommonSchemeFunctions.h
    include/walberla/gather/DataProcessor.h
    include/walberla/gather/GatherPackInfo.h
)

target_sources( walberla_gather
    PRIVATE
    src/FileGatherScheme.cpp
    src/MPIGatherScheme.cpp
)

if( $CACHE{WALBERLA_BUILD_TESTS} AND WALBERLA_TEST_DEPRECATED_MODULES )
    add_subdirectory( tests )
endif()

###################################################################################################
