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
set_target_properties( walberla_v8 PROPERTIES EXPORT_NAME v8 )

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

    target_link_libraries (walberla_v8 INTERFACE libhipcxx::libhipcxx)

endif()

include (cmake/v8functions.cmake)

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


############################################################################################################################
#
# Installation
#
############################################################################################################################

install(
    TARGETS walberla_v8
    EXPORT walberla-targets
    FILE_SET HEADERS
)
