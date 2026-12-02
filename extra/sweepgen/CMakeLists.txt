#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

###################################################################################################
#
# SweepGen Metaprogramming System
#
###################################################################################################

set( WALBERLA_SWEEPGEN_ROOT ${CMAKE_CURRENT_SOURCE_DIR} )

###################################################################################################
# SweepGen User Manual - Always Build
###################################################################################################

if(WALBERLA_BUILD_DOC)
    execute_process (
        COMMAND nox --version
        RESULT_VARIABLE _noxResult
        OUTPUT_QUIET ERROR_QUIET
    )
    if(${_noxResult})
        message (STATUS "Could not find nox - will not build SweepGen user manual")
    else()
        add_custom_target (
            walberla_sweepgen_manual
            COMMAND nox -f ${CMAKE_CURRENT_SOURCE_DIR}/noxfile.py -s user_manual -- --fail-on-warnings
            COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different ${CMAKE_CURRENT_SOURCE_DIR}/user_manual/_build/html
                    ${walberla_BINARY_DIR}/doc/html/sweepgen
        )
        add_dependencies (walberla_doc walberla_sweepgen_manual)
    endif()
endif()

###################################################################################################
#   Skip if not enabled
###################################################################################################

if(NOT WALBERLA_ENABLE_SWEEPGEN)
    return()
endif()

###################################################################################################

if(NOT WALBERLA_ENABLE_V8CORE)
    message (FATAL_ERROR "To use SweepGen, the v8 core library must be enabled. Set WALBERLA_ENABLE_V8CORE to ON.")
endif()

list (APPEND CMAKE_MODULE_PATH ${WALBERLA_SWEEPGEN_ROOT}/cmake )

###################################################################################################
# Codegen Logic
###################################################################################################

include (SweepGen)

###################################################################################################
# SweepGen Runtime Library
###################################################################################################

add_library (walberla_sweepgen INTERFACE)
add_library (walberla::sweepgen ALIAS walberla_sweepgen)
set_target_properties( walberla_sweepgen PROPERTIES EXPORT_NAME sweepgen )

target_link_libraries (
    walberla_sweepgen
    INTERFACE walberla::v8 walberla::walberla
)

if(WALBERLA_BUILD_WITH_GPU)
    target_link_libraries (walberla_sweepgen INTERFACE walberla_gpu)
endif()

target_sources(
    walberla_sweepgen
    INTERFACE
    FILE_SET HEADERS
    BASE_DIRS include
)

add_subdirectory( include/walberla/sweepgen )

###################################################################################################
# Coverage
###################################################################################################

walberla_cover_directories( include/walberla/sweepgen )

###################################################################################################
# Testsuite
###################################################################################################

if( $CACHE{WALBERLA_BUILD_TESTS})
    add_subdirectory( tests )
endif()


###################################################################################################
# Installation
###################################################################################################

install(
    TARGETS walberla_sweepgen
    EXPORT walberla-targets
    FILE_SET HEADERS
)
