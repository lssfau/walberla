#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

#   Dependencies that are pulled via FetchContent

if( WALBERLA_USE_FETCHCONTENT )
    include( FetchContent )

    if(WALBERLA_BUILD_WITH_PYTHON)
        find_package(Python REQUIRED COMPONENTS Interpreter Development)
        FetchContent_Declare (
            pybind11
            GIT_REPOSITORY https://github.com/pybind/pybind11.git
            GIT_TAG v2.13.6
            EXCLUDE_FROM_ALL SYSTEM
            FIND_PACKAGE_ARGS 2.13 CONFIG
        )
        FetchContent_MakeAvailable(pybind11)
    endif()

    if(WALBERLA_BUILD_WITH_OPENMESH)
        FetchContent_Declare (
            OpenMesh
            GIT_REPOSITORY https://gitlab.vci.rwth-aachen.de:9000/OpenMesh/OpenMesh.git
            GIT_TAG OpenMesh-11.0
            EXCLUDE_FROM_ALL SYSTEM
            FIND_PACKAGE_ARGS CONFIG
        )

        #   Suppress warnings in OpenMesh sources
        
        set ( _devwarnings_prev ${CMAKE_SUPPRESS_DEVELOPER_WARNINGS} )
        set ( CMAKE_SUPPRESS_DEVELOPER_WARNINGS 1 CACHE INTERNAL "Suppress dev warnings" )
        FetchContent_MakeAvailable (OpenMesh)
        set ( CMAKE_SUPPRESS_DEVELOPER_WARNINGS ${_devwarnings_prev} CACHE INTERNAL "Suppress dev warnings" )
        unset (_devwarnings_prev)

        if(openmesh_SOURCE_DIR)
            get_property (
                openmesh_core_targets
                DIRECTORY "${openmesh_SOURCE_DIR}/src/OpenMesh/Core"
                PROPERTY BUILDSYSTEM_TARGETS
            )

            get_property (
                openmesh_tools_targets
                DIRECTORY "${openmesh_SOURCE_DIR}/src/OpenMesh/Tools"
                PROPERTY BUILDSYSTEM_TARGETS
            )

            foreach(target IN LISTS openmesh_tools_targets openmesh_core_targets)
                target_compile_options (${target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:--no-warnings>)
            endforeach()
        endif()
    endif()

    if(WALBERLA_ENABLE_V8CORE AND WALBERLA_BUILD_WITH_HIP)
        FetchContent_Declare (
            libhipcxx
            GIT_REPOSITORY https://github.com/ROCm/libhipcxx.git
            GIT_TAG release/2.7.x
            SYSTEM
            FIND_PACKAGE_ARGS CONFIG
        )
        FetchContent_MakeAvailable (libhipcxx)
    endif()
endif()