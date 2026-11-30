#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

############################################################################################################################
#
# waLBerla Python Extension Module
#
############################################################################################################################

list(APPEND PYTHON_MODULE_DEPENDENCIES walberla::walberla walberla::python_coupling )
if ( WALBERLA_BUILD_WITH_GPU_SUPPORT )
    list(APPEND PYTHON_MODULE_DEPENDENCIES walberla::gpu)    
endif()

if( APPLE )
    set ( pythonModuleLinkage "-Wl,-force_load" ${PYTHON_MODULE_DEPENDENCIES})
else()
    set ( pythonModuleLinkage "-Wl,-whole-archive" ${PYTHON_MODULE_DEPENDENCIES}  "-Wl,-no-whole-archive" )
endif()

add_library( walberla_cpp SHARED PythonModule.cpp )

target_link_libraries( walberla_cpp PRIVATE ${pythonModuleLinkage} )

set_target_properties(
        walberla_cpp PROPERTIES PREFIX "${PYTHON_MODULE_PREFIX}"
        SUFFIX "${PYTHON_MODULE_EXTENSION}"
)
set_target_properties( walberla_cpp PROPERTIES MACOSX_RPATH TRUE )

set(pythonModuleFilename "${PYTHON_MODULE_PREFIX}walberla_cpp${PYTHON_MODULE_EXTENSION}")

set(pythonModuleOutputPath ${CMAKE_CURRENT_BINARY_DIR}/waLBerla )

configure_file( pyproject.toml ${pythonModuleOutputPath}/pyproject.toml )
add_custom_target( pythonModule ALL
                    COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different
                            "${CMAKE_CURRENT_SOURCE_DIR}/src"
                            "${pythonModuleOutputPath}/src"
                    COMMAND ${CMAKE_COMMAND} -E copy_if_different
                            "${CMAKE_CURRENT_BINARY_DIR}/${pythonModuleFilename}"
                            "${pythonModuleOutputPath}/src/waLBerla/${pythonModuleFilename}"
                    DEPENDS walberla_cpp)

add_custom_target( pythonModuleInstall ${Python_EXECUTABLE} -m pip install ${pythonModuleOutputPath} DEPENDS pythonModule )

############################################################################################################################
# Testsuite
############################################################################################################################

if( $CACHE{WALBERLA_BUILD_TESTS} )
    add_subdirectory( tests )
endif()

############################################################################################################################
# Documentation
############################################################################################################################

if(WALBERLA_BUILD_DOC)
    add_custom_target (
        docPython
        sphinx-build
        -b
        html
        "${CMAKE_CURRENT_SOURCE_DIR}/docs"
        "${walberla_BINARY_DIR}/doc/html/python_module"
        COMMENT "Building HTML documentation for Python extension with Sphinx"
    )

    add_dependencies (walberla_doc docPython)
endif()
