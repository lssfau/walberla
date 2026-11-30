#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

#######################################################################################################################
# Documentation - Always Build
#######################################################################################################################

if(WALBERLA_BUILD_DOC)
    walberla_add_doxygen_inputs( docs include/walberla )
endif()

#######################################################################################################################
#   Skip if not enabled
#######################################################################################################################

if(NOT WALBERLA_ENABLE_V8CORE)
    return()
endif()

#######################################################################################################################
#   V8 Core Library Target
#######################################################################################################################

add_library (walberla_v8 INTERFACE)
add_library (walberla::v8 ALIAS walberla_v8)

target_link_libraries (
    walberla_v8
    INTERFACE walberla::walberla
)

#######################################################################################################################
#   GPU Dependencies
#######################################################################################################################

if(WALBERLA_BUILD_WITH_CUDA OR WALBERLA_BUILD_WITH_HIP)
    target_link_libraries (walberla_v8 INTERFACE walberla::gpu)
endif()

if(WALBERLA_BUILD_WITH_CUDA)

    #   Enable extended lambdas for consuming CUDA TUs 
    target_compile_options (walberla_v8 INTERFACE $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>)

elseif(WALBERLA_BUILD_WITH_HIP)

    #   Fetch and link core against HIP C++ standard libraries
    FetchContent_Declare (
        libhipcxx
        GIT_REPOSITORY https://github.com/ROCm/libhipcxx.git
        GIT_TAG release/2.7.x
        SYSTEM
        FIND_PACKAGE_ARGS CONFIG
    )

    FetchContent_MakeAvailable (libhipcxx)

    target_link_libraries (walberla_v8 INTERFACE libhipcxx::libhipcxx)

    #   Suppress custom `#warning` messages in hip/std runtime headers which would otherwise cause compilation to fail
    #   See https://clang.llvm.org/docs/WarningSuppressionMappings.html
    # target_compile_options (
    #     walberla_v8
    #     INTERFACE $<$<COMPILE_LANGUAGE:HIP>:--warning-suppression-mappings=${walberla_SOURCE_DIR}/cmake/hip-warning-suppression.txt>
    # )

endif()

#######################################################################################################################
#
# Set the compilation language of source files to the current waLBerla GPU language,
# and modifies the compilation options of the given source files to accomodate the portable waLBerla runtime library.
#
#######################################################################################################################

function(walberla_set_gpu_language FILES)
    if($CACHE{WALBERLA_BUILD_WITH_CUDA})
        set_source_files_properties (${FILES} PROPERTIES LANGUAGE CUDA)
    elseif($CACHE{WALBERLA_BUILD_WITH_HIP})
        set_source_files_properties (${FILES} PROPERTIES LANGUAGE HIP)
    endif()
endfunction()

#######################################################################################################################
# Source Tree
#######################################################################################################################

target_sources(
    walberla_v8
    INTERFACE
    FILE_SET HEADERS
    BASE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_subdirectory( include/walberla )

#######################################################################################################################
# Coverage
#######################################################################################################################

walberla_cover_directories( include/walberla/v8 )

#######################################################################################################################
# Testsuite
#######################################################################################################################

if( $CACHE{WALBERLA_BUILD_TESTS})
    add_subdirectory( tests )
endif()
