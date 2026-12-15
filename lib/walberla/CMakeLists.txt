#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

############################################################################################################################
#
#  The Legacy waLBerla Core Library
#
############################################################################################################################

add_library (walberla_walberla)
add_library (walberla::walberla ALIAS walberla_walberla)
target_link_libraries (
    walberla_walberla
    PRIVATE walberla::compiler_flags walberla::coverage
)
# walberla::walberla uses C++20 features in its public headers, so consumers need to compile with C++20 as well
# The CXX_STANDARD property is not enough, as it compiles the libraries but does not propagate to consumers of walberla::walberla
target_compile_features (walberla_walberla PUBLIC cxx_std_20)
set_target_properties (walberla_walberla PROPERTIES EXPORT_NAME walberla)

############################################################################################################################
#
#   Legacy Alias Libraries
#
############################################################################################################################

list (
    APPEND
    _legacy_modules
    core
    blockforest
    boundary
    communication
    domain_decomposition
    field
    geometry
    postprocessing
    stencil
    timeloop
    vtk
)

foreach(_module ${_legacy_modules})
    add_library (walberla_${_module} INTERFACE)
    add_library (walberla::${_module} ALIAS walberla_${_module})
    target_link_libraries (walberla_${_module} INTERFACE walberla_walberla)

    if(NOT WALBERLA_SUPPRESS_DEPRECATIONS)
        set_target_properties (
            walberla_${_module}
            PROPERTIES
                DEPRECATION
                "The walberla::${_module} module is deprecated and will be removed in waLBerla 7.6. Link against walberla::walberla instead. To disable this warning set WALBERLA_SUPPRESS_DEPRECATIONS=1"
        )
    endif()
endforeach()

############################################################################################################################
#
# Dependencies
#
############################################################################################################################

# The compile flags are linked PRIVATE (walberla::compiler_flags, see top of this file) to not interfere with
# waLBerla's consumers. What consumers need as well is PUBLIC:
# - the definitions that change the ABI of the standard library (walberla::abi_definitions, e.g. its debug mode),
# - the link flags of walberla::compiler_flags (e.g. the sanitizer runtime that sanitized waLBerla code needs).
target_link_libraries (
    walberla_walberla
    PUBLIC walberla::abi_definitions
)
# Reads the link options of walberla_compiler_flags and sets them PUBLIC on walberla_walberla,
# so the list is defined only once (in cmake/CompilerOptions.cmake).
target_link_options (walberla_walberla PUBLIC "$<TARGET_PROPERTY:walberla_compiler_flags,INTERFACE_LINK_OPTIONS>")

# Backtrace

set (WALBERLA_BUILD_WITH_BACKTRACE ${Backtrace_FOUND})
if(Backtrace_FOUND)
    # Not Backtrace::Backtrace: its include folder (the SDK on macOS) comes before the libc++ headers and breaks them
    target_link_libraries (walberla_walberla PUBLIC ${Backtrace_LIBRARIES})
endif()

# MPI

if(WALBERLA_BUILD_WITH_MPI)
    target_link_libraries (walberla_walberla PUBLIC MPI::MPI_CXX)
endif()

# Threads (std::thread needs -pthread on Linux)

if(Threads_FOUND)
    target_link_libraries (walberla_walberla PUBLIC Threads::Threads)
endif()

# OpenMP

if(OpenMP_CXX_FOUND)
    target_link_libraries (walberla_walberla PUBLIC OpenMP::OpenMP_CXX)
endif()

# CUDA

if(WALBERLA_BUILD_WITH_CUDA)
    target_link_libraries (walberla_walberla PUBLIC CUDA::cudart)
    # CUDA code that includes waLBerla headers calls constexpr host functions on the device
    target_compile_options (walberla_walberla PUBLIC "$<$<COMPILE_LANG_AND_ID:CUDA,NVIDIA>:--expt-relaxed-constexpr>")
endif(WALBERLA_BUILD_WITH_CUDA)

# HIP

if(WALBERLA_BUILD_WITH_HIP)
    target_link_libraries (walberla_walberla PUBLIC hip::host)
endif(WALBERLA_BUILD_WITH_HIP)

# Half precision

if(WALBERLA_BUILD_WITH_HALF_PRECISION_SUPPORT)
    try_compile (
        WALBERLA_SUPPORT_HALF_PRECISION "${CMAKE_CURRENT_BINARY_DIR}"
        "${CMAKE_CURRENT_SOURCE_DIR}/cmake/TestFloat16.cpp" CXX_STANDARD 23
        OUTPUT_VARIABLE TRY_COMPILE_OUTPUT
    )
    if(NOT WALBERLA_SUPPORT_HALF_PRECISION)
        message (
            FATAL_ERROR
                "Compiler: ${CMAKE_CXX_COMPILER} Version: ${CMAKE_CXX_COMPILER_VERSION} does not support half precision"
        )
    endif()
    # _Float16 is a floating-point type only since C++23 (P1467R9); consumers need it too
    target_compile_features (walberla_walberla PUBLIC cxx_std_23)
endif()

# likwid

if(WALBERLA_BUILD_WITH_LIKWID_MARKERS)
    target_link_libraries (walberla_walberla PUBLIC likwid::likwid)
endif()

#   (Par)Metis

if(WALBERLA_BUILD_WITH_PARMETIS)
    if(NOT WALBERLA_BUILD_WITH_MPI)
        message (FATAL_ERROR "Cannot build with ParMETIS when MPI is disabled.")
    endif()
    set (
        WALBERLA_BUILD_WITH_METIS
        TRUE
        CACHE BOOL "" FORCE
    )
endif()

if(WALBERLA_BUILD_WITH_METIS)
    # This is a private package and belong to the waLBerla target not the project dependencies
    find_package (Metis REQUIRED)
    target_include_directories (walberla_walberla PRIVATE ${METIS_INCLUDE_DIRS})
    target_link_libraries (walberla_walberla PRIVATE ${METIS_LIBRARIES})
endif()

if(WALBERLA_BUILD_WITH_PARMETIS)
    # This is a private package and belong to the waLBerla target not the project dependencies
    find_package (Parmetis REQUIRED)
    target_include_directories (walberla_walberla PRIVATE ${PARMETIS_INCLUDE_DIR})
    target_link_libraries (walberla_walberla PRIVATE ${PARMETIS_LIBRARY})
endif()

# lodepng

add_subdirectory (extern/lodepng)
target_link_libraries (
    walberla_walberla
    PUBLIC walberla_extern_lodepng
)

############################################################################################################################
#
# Source Tree
#
############################################################################################################################

target_sources (
    walberla_walberla
    PUBLIC
        FILE_SET
        "generated_headers"
        TYPE
        HEADERS
        BASE_DIRS
        ${CMAKE_CURRENT_BINARY_DIR}/include
        FILES
        ${CMAKE_CURRENT_BINARY_DIR}/include/waLBerlaDefinitions.h
)

include (cmake/buildinfo.cmake)
include (cmake/logging.cmake)
include (cmake/blockforest.cmake)
include (cmake/field.cmake)

target_sources (walberla_walberla PUBLIC FILE_SET HEADERS BASE_DIRS "include")

add_subdirectory (include/walberla)
add_subdirectory (src)

############################################################################################################################
#
# Coverage
#
############################################################################################################################

walberla_cover_directories (include/walberla src)

############################################################################################################################
#
# Testsuite
#
############################################################################################################################

if($CACHE{WALBERLA_BUILD_TESTS})
    add_subdirectory (tests)
endif()

############################################################################################################################
#
# Documentation
#
############################################################################################################################

if(WALBERLA_BUILD_DOC)
    walberla_add_doxygen_inputs (docs include/walberla)
endif()

############################################################################################################################
#
# Installation
#
############################################################################################################################

install (
    TARGETS walberla_walberla
    EXPORT walberla-targets
    FILE_SET HEADERS FILE_SET generated_headers
)
