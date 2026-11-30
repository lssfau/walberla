
if(NOT WALBERLA_BUILD_WITH_FFTW)
    return()
endif()

if(WALBERLA_BUILD_WITH_MPI)
    find_package (PFFT)
    find_package (FFTW3)
    set (FFT_REQUIRED_LIBRARIES pfft fftw3_mpi fftw3)
    if(PFFT_FOUND AND FFTW3_MPI_FOUND)
        set (
            WALBERLA_BUILD_WITH_FFT
            TRUE
            CACHE INTERNAL "Build with FFT"
        )
        include_directories (SYSTEM ${PFFT_INCLUDE_DIR} ${FFTW3_MPI_INCLUDE_DIR})
    endif()
else()
    find_package (FFTW3)
    set (FFT_REQUIRED_LIBRARIES fftw3)
    if(FFTW3_FOUND)
        set (
            WALBERLA_BUILD_WITH_FFT
            TRUE
            CACHE INTERNAL "Build with FFT"
        )
        include_directories (SYSTEM ${FFTW3_INCLUDE_DIR})
    endif()
endif()

if (NOT WALBERLA_BUILD_WITH_FFT)
    message(WARNING "FFTW library not found - skipping FFT module")
    return()
endif()

add_library( walberla_fft )
add_library( walberla::fft ALIAS walberla_fft )
target_link_libraries( walberla_fft PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_fft PUBLIC walberla::walberla )

if(NOT WALBERLA_SUPPRESS_DEPRECATIONS)
    set_target_properties(
        walberla_fft
        PROPERTIES
        DEPRECATION "The walberla::fft module is deprecated and will be removed in waLBerla 7.6. To disable this warning set WALBERLA_SUPPRESS_DEPRECATIONS=1"
    )
endif()
            

if ( PFFT_FOUND AND FFTW3_MPI_FOUND )
    target_link_libraries( walberla_fft PUBLIC ${PFFT_LIBRARIES} ${FFTW3_LIBRARIES} ${FFTW3_MPI_LIBRARIES} )
elseif ( FFTW3_FOUND )
    target_link_libraries( walberla_fft PUBLIC ${FFTW3_LIBRARIES} )
endif ()

target_sources( walberla_fft PUBLIC FILE_SET HEADERS BASE_DIRS include FILES include/walberla/fft/Fft.h )
target_sources( walberla_fft PRIVATE src/Fft.cpp )


if( $CACHE{WALBERLA_BUILD_TESTS} AND WALBERLA_TEST_DEPRECATED_MODULES )
    add_subdirectory( tests )
endif()
