#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

############################################################################################################################
#
# The Python Coupling Module
#
############################################################################################################################

############################################################################################################################
#   Skip if not enabled
############################################################################################################################

if(NOT WALBERLA_BUILD_WITH_PYTHON)
    return()
endif()

############################################################################################################################
# Discover pybind11
############################################################################################################################

set (PYBIND11_FINDPYTHON ON) # Force FindPython mode

# An installed pybind11 (e.g. from spack) in version 2.13 or newer is preferred.
# Only if find_package fails, pybind11 is cloned from GitHub; a clone needs a fixed tag, hence v2.13.6.
# Local sources (at least v2.13) can be provided via FETCHCONTENT_SOURCE_DIR_PYBIND11.
FetchContent_Declare (
    pybind11
    GIT_REPOSITORY https://github.com/pybind/pybind11.git
    GIT_TAG v2.13.6
    SYSTEM
    FIND_PACKAGE_ARGS 2.13 CONFIG
)

FetchContent_MakeAvailable (pybind11)

if(pybind11_SOURCE_DIR)
    message (STATUS "Using pybind11 sources from: ${pybind11_SOURCE_DIR}")
else()
    message (STATUS "Using installed pybind11 from: ${pybind11_DIR}")
endif()

############################################################################################################################
# Library Target
############################################################################################################################

add_library( walberla_python_coupling )
add_library( walberla::python_coupling ALIAS walberla_python_coupling )

target_link_libraries( walberla_python_coupling PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_python_coupling PUBLIC pybind11::embed walberla::walberla )

if ( WALBERLA_BUILD_WITH_GPU_SUPPORT )
    target_link_libraries( walberla_python_coupling PUBLIC walberla::gpu )
endif ()

############################################################################################################################
# Source Tree
############################################################################################################################

target_sources(
    walberla_python_coupling
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS "include"
)

add_subdirectory(include/walberla/python_coupling)
add_subdirectory(src)

############################################################################################################################
# Extension Module
############################################################################################################################

add_subdirectory( extension_module )

############################################################################################################################
# Testsuite
############################################################################################################################

if( $CACHE{WALBERLA_BUILD_TESTS} )
    add_subdirectory( tests )
endif()
