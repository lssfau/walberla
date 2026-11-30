
###################################################################################################
#
# Module phasefield
#
###################################################################################################

add_library( walberla_simd INTERFACE )
add_library( walberla::simd ALIAS walberla_simd )
target_link_libraries( walberla_simd INTERFACE walberla::walberla )

if(NOT WALBERLA_SUPPRESS_DEPRECATIONS)
    set_target_properties(
        walberla_simd
        PROPERTIES
        DEPRECATION "The walberla::simd module is deprecated and will be removed in waLBerla 7.6. To disable this warning set WALBERLA_SUPPRESS_DEPRECATIONS=1"
    )
endif()

target_sources( walberla_simd
    INTERFACE
    FILE_SET HEADERS
    BASE_DIRS include
    FILES
    include/walberla/simd/AVX.h
    include/walberla/simd/SSE4.h
    include/walberla/simd/Scalar.h
    include/walberla/simd/AlignedAllocator.h
    include/walberla/simd/StreamOutput.h
    include/walberla/simd/SIMD.h
    include/walberla/simd/AVX2.h
    include/walberla/simd/SSE2.h
)

if( $CACHE{WALBERLA_BUILD_TESTS} AND WALBERLA_TEST_DEPRECATED_MODULES )
    add_subdirectory( tests )
endif()
