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
# Library Target
############################################################################################################################

add_library( walberla_python_coupling )
add_library( walberla::python_coupling ALIAS walberla_python_coupling )
set_target_properties( walberla_python_coupling PROPERTIES EXPORT_NAME python_coupling )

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

############################################################################################################################
# Installation
############################################################################################################################

install(
    TARGETS walberla_python_coupling
    EXPORT walberla-targets
    FILE_SET HEADERS
)
