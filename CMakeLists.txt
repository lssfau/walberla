############################################################################################################################
##
## waLBerla's main cmake file
##
## Contents:
##   - definition of build options
##   - compiler variables ( c++ standard, warnings etc. )
##   - Subdirectory cmake lists are called
##       -> src/   this folder contains all modules, each module (that contains c or cpp files) is linked to a
##                 static library
##       -> tests/ Same subdirectories as src/ folder. Contains tests for each module
##
############################################################################################################################

############################################################################################################################
##
## Project name, version, Custom CMake functions
##
############################################################################################################################

cmake_minimum_required (VERSION 4.2)

project (walberla)

set (CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${walberla_SOURCE_DIR}/cmake ${walberla_SOURCE_DIR}/cmake/compileroptions)

include (waLBerlaFunctions)

set_version (7 4)

# Minimum Python version for the Python coupling and the code generation
set (WALBERLA_PYTHON_MIN_VERSION 3.12)

# Minimum versions of the parallelization and GPU dependencies (major.minor, as tested in the CI images).
# MPI refer to the implemented standard / specification version, not to a library release.
set (WALBERLA_MPI_MIN_VERSION 3.1)
set (WALBERLA_CUDA_MIN_VERSION 12.8)
set (WALBERLA_HIP_MIN_VERSION 6.1)

# Minimum versions of the tested C++ compilers. waLBerla is not tested with other compilers.
set (WALBERLA_GNU_MIN_VERSION 13)
set (WALBERLA_CLANG_MIN_VERSION 19)
set (WALBERLA_INTELLLVM_MIN_VERSION 2024)

# Enable CTest
enable_testing ()
include (CTest)

include (FetchContent)

############################################################################################################################

############################################################################################################################
##
## Definition of build options
##
############################################################################################################################

# Build options
# cmake-format: off
option ( WALBERLA_DOUBLE_ACCURACY           "Floating point accuracy, defaults to double"     ON )

option ( WALBERLA_BUILD_TESTS               "Build Testcases"                                 ON )
option ( WALBERLA_BUILD_BENCHMARKS          "Build Benchmarks"                                ON )
option ( WALBERLA_BUILD_TOOLS               "Build Tools"                                     ON )
option ( WALBERLA_BUILD_TUTORIALS           "Build Tutorials"                                 ON )
option ( WALBERLA_BUILD_EXAMPLES            "Build Example Apps"                              ON )
option ( WALBERLA_BUILD_SHOWCASES           "Build Showcases"                                 ON )
option ( WALBERLA_BUILD_DOC                 "Build Documentation"                             ON )
option ( WALBERLA_BUILD_LEGACY_LBM          "Build legacy LBM modules"                        ON )

option ( WALBERLA_BUILD_WITH_MPI            "Build with MPI"                                  ON )
option ( WALBERLA_BUILD_WITH_METIS          "Build with metis graph partitioner"             OFF )
option ( WALBERLA_BUILD_WITH_PARMETIS       "Build with ParMetis graph partitioner"          OFF )
option ( WALBERLA_BUILD_WITH_FFTW           "Build with FFTW Fourier Transform library"      OFF )
option ( WALBERLA_BUILD_WITH_OPENMESH       "Build with OpenMesh library for geometry"       OFF )

option ( WALBERLA_BUILD_WITH_GPROF          "Enables gprof"                                      )
option ( WALBERLA_BUILD_WITH_GCOV           "Enables gcov"                                       )
option ( WALBERLA_BUILD_WITH_LTO            "Enable link time optimizations"                     )
option ( WALBERLA_BUILD_WITH_OPENMP         "Enable OpenMP support"                              )
option ( WALBERLA_BUILD_WITH_PYTHON         "Support for embedding Python"                       )
option ( WALBERLA_BUILD_WITH_CODEGEN        "Enable pystencils code generation"              OFF )

option ( WALBERLA_BUILD_WITH_LIKWID_MARKERS "Compile in markers for likwid-perfctr"              )

option ( WALBERLA_BUILD_WITH_CUDA           "Enable CUDA support"                                )
option ( WALBERLA_BUILD_WITH_HIP            "Enable ROCm HIP support"                            )

option ( WALBERLA_BUILD_WITH_FASTMATH       "Fast math"                                          )

option ( WALBERLA_SIMD_FORCE_SCALAR         "Do not use SIMD operations even when available" OFF )

option ( WALBERLA_BUFFER_DEBUG              "Type checking for BufferSystem ( slow )"        OFF )

OPTION( WALBERLA_DEACTIVATE_MATH_PARSER "Deactivates the function parser of core/math"       OFF )
mark_as_advanced( WALBERLA_DEACTIVATE_MATH_PARSER )

# v8 Core Library Features

option ( WALBERLA_ENABLE_V8CORE             "Enable the experimental v8 core library"        OFF )
option ( WALBERLA_ENABLE_SWEEPGEN           "Enable the SweepGen metaprogramming system"     OFF )

# Deprecations
option ( WALBERLA_SUPPRESS_DEPRECATIONS     "Suppress warnings for deprecated modules"       OFF )
option ( WALBERLA_TEST_DEPRECATED_MODULES   "Build tests for deprecated modules"             OFF )

# Profile guided optimization
option ( WALBERLA_PROFILE_GENERATE          "Generates Profile for Optimization"                 )
option ( WALBERLA_PROFILE_USE               "Uses Profile to optimize"                           )

# Compiler Optimization
option ( WALBERLA_OPTIMIZE_FOR_LOCALHOST    "Enable compiler optimizations specific to localhost" )

option ( WALBERLA_LOG_SKIPPED               "Log skipped cmake targets"                      ON  )
option ( WALBERLA_BUILD_WITH_HALF_PRECISION_SUPPORT "Experimental half precision support"    OFF )
mark_as_advanced( WALBERLA_BUILD_WITH_HALF_PRECISION_SUPPORT )
# cmake-format: on

# Installation Directory
set (
    CMAKE_INSTALL_PREFIX
    /usr/local/waLBerla
    CACHE STRING "The default installation directory."
)

# Default build type
if(NOT CMAKE_BUILD_TYPE)
    set (
        CMAKE_BUILD_TYPE
        Release
        CACHE STRING "Build Types: Debug Release DebugOptimized RelWithDebInfo MinSizeRel." FORCE
    )
endif()
set_property (
    CACHE CMAKE_BUILD_TYPE
    PROPERTY
        STRINGS
        Debug
        Release
        DebugOptimized
        RelWithDebInfo
        MinSizeRel
)
set (CMAKE_TRY_COMPILE_CONFIGURATION ${CMAKE_BUILD_TYPE})

# cmake-format: off
# Debugging options                                      )
option ( WALBERLA_STL_BOUNDS_CHECKS  "Use debug capabilites of libstd++: iterator and bounds checks" )

# Warning options
option ( WARNING_DISABLE    "Disables additional compiler warnings"          OFF )
option ( WARNING_PEDANTIC   "Enables pedantic compiler warnings"             ON  )
option ( WARNING_ERROR      "Convert warnings to errors compiler warnings"   OFF )
option ( WARNING_DEPRECATED "Show warning when deprecated features are used" ON  )

# Sanitizer options
option ( WALBERLA_SANITIZE_ADDRESS    "Enables address sanitizer in gcc and clang"            )
option ( WALBERLA_SANITIZE_UNDEFINED  "Enables undefined behavior sanitizer in gcc and clang" )
# cmake-format: on

############################################################################################################################

set (CMAKE_CXX_STANDARD 20)
set (CMAKE_CXX_STANDARD_REQUIRED ON)
set (CMAKE_CXX_EXTENSIONS OFF)

############################################################################################################################
##
## Compiler
##
############################################################################################################################

# Compiler checks, compiler detection, and waLBerla's internal compiler flags as the INTERFACE target
# walberla::compiler_flags
include (CompilerOptions)
include (walberla_coverage)

############################################################################################################################

############################################################################################################################
##
## DebugOptimized Build Configuration for fast execution of tests with enabled asserts
##
############################################################################################################################

# cmake-format: off
set( CMAKE_C_FLAGS_DEBUGOPTIMIZED             "${CMAKE_C_FLAGS_DEBUG} -O3"       )
set( CMAKE_CXX_FLAGS_DEBUGOPTIMIZED           "${CMAKE_CXX_FLAGS_DEBUG} -O3"     )
set( CMAKE_EXE_LINKER_FLAGS_DEBUGOPTIMIZED    ${CMAKE_EXE_LINKER_FLAGS_DEBUG}    )
set( CMAKE_SHARED_LINKER_FLAGS_DEBUGOPTIMIZED ${CMAKE_SHARED_LINKER_FLAGS_DEBUG} )
set( CMAKE_MODULE_LINKER_FLAGS_DEBUGOPTIMIZED ${CMAKE_MODULE_LINKER_FLAGS_DEBUG} )
# cmake-format: on

set_property (GLOBAL PROPERTY DEBUG_CONFIGURATIONS Debug DebugOptimized)

set (
    CMAKE_C_FLAGS_DEBUGOPTIMIZED
    ${CMAKE_C_FLAGS_DEBUGOPTIMIZED}
    CACHE STRING "Flags used by the compiler during DebugOptimized builds"
)
set (
    CMAKE_CXX_FLAGS_DEBUGOPTIMIZED
    ${CMAKE_CXX_FLAGS_DEBUGOPTIMIZED}
    CACHE STRING "Flags used by the compiler during DebugOptimized builds"
)
set (
    CMAKE_EXE_LINKER_FLAGS_DEBUGOPTIMIZED
    ${CMAKE_EXE_LINKER_FLAGS_DEBUGOPTIMIZED}
    CACHE STRING "Flags used by the linker for executables during DebugOptimized builds"
)
set (
    CMAKE_SHARED_LINKER_FLAGS_DEBUGOPTIMIZED
    ${CMAKE_SHARED_LINKER_FLAGS_DEBUGOPTIMIZED}
    CACHE STRING "Flags used by the linker for shared libraries during DebugOptimized builds"
)
set (
    CMAKE_MODULE_LINKER_FLAGS_DEBUGOPTIMIZED
    ${CMAKE_MODULE_LINKER_FLAGS_DEBUGOPTIMIZED}
    CACHE STRING "Flags used by the linker for loadable modules during DebugOptimized builds"
)

mark_as_advanced (
    CMAKE_C_FLAGS_DEBUGOPTIMIZED
    CMAKE_CXX_FLAGS_DEBUGOPTIMIZED
    CMAKE_EXE_LINKER_FLAGS_DEBUGOPTIMIZED
    CMAKE_SHARED_LINKER_FLAGS_DEBUGOPTIMIZED
    CMAKE_MODULE_LINKER_FLAGS_DEBUGOPTIMIZED
)

# This variable is only set for multi-config IDE generators like VC
if(CMAKE_CONFIGURATION_TYPES)
    list (APPEND CMAKE_CONFIGURATION_TYPES DebugOptimized)
    list (REMOVE_DUPLICATES CMAKE_CONFIGURATION_TYPES)
    set (
        CMAKE_CONFIGURATION_TYPES
        "${CMAKE_CONFIGURATION_TYPES}"
        CACHE STRING "Semicolon separated list of supported types
                      [Debug|Release|MinSizeRel|RelWithDebInfo|ReleaseNoOutfiles|DebugOptimized]" FORCE
    )
endif()
############################################################################################################################

############################################################################################################################
##
## Compiler Setup
##
############################################################################################################################

# Xcode generator disables -isystem flag, even though current versions of Xcode support it
if(CMAKE_GENERATOR STREQUAL "Xcode")
    set (CMAKE_INCLUDE_SYSTEM_FLAG_C "-isystem ")
    set (CMAKE_INCLUDE_SYSTEM_FLAG_CXX "-isystem ")
endif()

############################################################################################################################

############################################################################################################################
##
## Python
##
#############################################################################################################################

if(WALBERLA_BUILD_WITH_CODEGEN OR WALBERLA_BUILD_WITH_PYTHON)
    set (Python_FIND_FRAMEWORK LAST)
    find_package (Python ${WALBERLA_PYTHON_MIN_VERSION} COMPONENTS Interpreter Development)
endif()

############################################################################################################################

############################################################################################################################
##
## Python Libraries
##
#############################################################################################################################
if(WALBERLA_BUILD_WITH_PYTHON)
    # a python module is a shared library - so everything has to be compiled to position independent code
    # otherwise linking the static libs into the shared lib will result in errors
    set (CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()

############################################################################################################################
##
## PThread is required in Linux environments by std::thread
##
############################################################################################################################

# walberla_walberla links the imported target Threads::Threads (lib/walberla/CMakeLists.txt).
set (THREADS_PREFER_PTHREAD_FLAG TRUE)
find_package (Threads)

############################################################################################################################
##
## MPI
##
############################################################################################################################

# walberla_walberla links the imported target MPI::MPI_CXX (lib/walberla/CMakeLists.txt).
if(WALBERLA_BUILD_WITH_MPI)
    find_package (MPI ${WALBERLA_MPI_MIN_VERSION} REQUIRED)
endif()

# MPIEXEC_PREFLAGS overrides
if(NOT DEFINED CACHE{WALBERLA_MPIEXEC_PREFLAGS})
    set (_INIT_WALBERLA_MPIEXEC_PREFLAGS "")
    # OpenMPI 3.0 and higher checks the number of processes against the number of CPUs
    execute_process (
        COMMAND ${MPIEXEC} --version
        RESULT_VARIABLE mpi_version_result
        OUTPUT_VARIABLE mpi_version_output
    )
    if(mpi_version_result EQUAL 0 AND mpi_version_output MATCHES "\\(Open(RTE| MPI)\\) ([3-9]\\.|1[0-9])")
        list (APPEND _INIT_WALBERLA_MPIEXEC_PREFLAGS "-oversubscribe")
    endif()
    set (
        WALBERLA_MPIEXEC_PREFLAGS
        "${_INIT_WALBERLA_MPIEXEC_PREFLAGS}"
        CACHE STRING ""
    )
endif()
############################################################################################################################

############################################################################################################################
##
## OpenMP
##
############################################################################################################################

option (WALBERLA_THREAD_SAFE_LOGGING "Enables/Disables thread-safe logging" ON)

if(WALBERLA_BUILD_WITH_OPENMP AND NOT OpenMP_FOUND)
    if(
        APPLE
        AND EXISTS /opt/local/lib/libomp
        AND EXISTS /opt/local/include/libomp
    ) # find libomp from MacPorts
        set (CMAKE_FRAMEWORK_PATH /opt/local/lib/libomp)
        set (CMAKE_INCLUDE_PATH /opt/local/include/libomp)
    endif()
    find_package (OpenMP REQUIRED)
endif()
############################################################################################################################

############################################################################################################################
##
## CUDA
##
############################################################################################################################
if(WALBERLA_BUILD_WITH_CUDA)
    if(WALBERLA_BUILD_WITH_HIP)
        message (FATAL_ERROR "For GPU support either use CUDA or HIP. Both simultaneously is not supported.")
    endif()

    enable_language (CUDA)
    find_package (CUDAToolkit ${WALBERLA_CUDA_MIN_VERSION} REQUIRED)

    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set (CMAKE_CUDA_ARCHITECTURES OFF)
        message (
            WARNING "CMAKE_CUDA_ARCHITECTURES was not set. It is automatically set to: ${CMAKE_CUDA_ARCHITECTURES}"
        )
    endif()
endif()

# Can be used in CMake files containing generated files where the file suffix is dependent on the target
if(WALBERLA_BUILD_WITH_CUDA)
    set (CODEGEN_FILE_SUFFIX "cu")
else()
    set (CODEGEN_FILE_SUFFIX "cpp")
endif()

############################################################################################################################

############################################################################################################################
##
## ROCm HIP
##
############################################################################################################################
if(WALBERLA_BUILD_WITH_HIP)
    if(WALBERLA_BUILD_WITH_CUDA)
        message (FATAL_ERROR "For GPU support either use CUDA or HIP. Both simultaneously is not supported.")
    endif()

    enable_language (HIP)
    find_package (hip REQUIRED)
endif()

if(WALBERLA_BUILD_WITH_HIP)
    set (CODEGEN_FILE_SUFFIX "hip")
endif()
############################################################################################################################

if(WALBERLA_BUILD_WITH_HIP OR WALBERLA_BUILD_WITH_CUDA)
    set (
        WALBERLA_BUILD_WITH_GPU_SUPPORT
        TRUE
        CACHE BOOL ""
    )
else()
    set (
        WALBERLA_BUILD_WITH_GPU_SUPPORT
        FALSE
        CACHE BOOL ""
    )
endif()
mark_as_advanced (WALBERLA_BUILD_WITH_GPU_SUPPORT)

############################################################################################################################
##
##  Likwid Marker API
##
############################################################################################################################

if(WALBERLA_BUILD_WITH_LIKWID_MARKERS AND NOT LIKWID_FOUND)
    find_library (LIKWID_LIB likwid HINTS $ENV{LIKWID_LIBDIR} $ENV{LIKWID_ROOT}/lib)
    find_path (LIKWID_INCLUDE_DIR likwid.h HINTS $ENV{LIKWID_INCDIR} $ENV{LIKWID_ROOT}/include)

    if(LIKWID_INCLUDE_DIR)
        set (LIKWID_FOUND 1)
        include_directories (${LIKWID_INCLUDE_DIR})
        add_definitions ("-DLIKWID_PERFMON")
    else()
        message (WARNING "likwid marker library not found. Set environment variable LIKWID_ROOT")
        set (
            WALBERLA_BUILD_WITH_LIKWID_MARKERS
            OFF
            CACHE BOOL "Compile in markers for likwid-perfctr" FORCE
        )
    endif()
endif()

############################################################################################################################
##
##  Link time optimizations
##
############################################################################################################################
if(WALBERLA_BUILD_WITH_LTO)
    include (CheckIPOSupported)
    check_ipo_supported (RESULT LTO_SUPPORTED LANGUAGES CXX)
    if(LTO_SUPPORTED)
        set (CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
    else()
        message (WARNING "Link-time optimization is not supported with this compiler")
    endif()
endif()

############################################################################################################################
##
##  Warnings as errors
##
############################################################################################################################

# Treat warnings as errors
if(WARNING_ERROR)
    set (CMAKE_COMPILE_WARNING_AS_ERROR ON)
endif()

############################################################################################################################
#
# Documentation Generation - Part One
#
############################################################################################################################

if(WALBERLA_BUILD_DOC)
    add_subdirectory( doc )
endif()

############################################################################################################################
#
# Libraries and Modules
#
############################################################################################################################

if(WALBERLA_BUILD_WITH_CODEGEN)
    #   Used by test suites of following modules - must come early
    add_subdirectory(extra/legacy_codegen)
endif()

add_subdirectory( lib/walberla )
add_subdirectory( lib/walberla_gpu )

# MESA-PD
add_subdirectory (lib/mesa_pd)

# PDE
add_subdirectory (lib/pde)

# SQLite
add_subdirectory (lib/sqlite)

# Legacy LBM modules
if(WALBERLA_BUILD_LEGACY_LBM)
    add_subdirectory (lib/lbm)
    add_subdirectory (lib/lbm_generated)
    add_subdirectory (lib/lbm_mesapd_coupling)
endif()

# Extra modules
add_subdirectory (extra/mesh)
add_subdirectory (extra/python_coupling)
add_subdirectory( extra/v8 )
add_subdirectory( extra/sweepgen )

#   Deprecated Modules
add_subdirectory (extra/executiontree)
add_subdirectory (extra/fft)
add_subdirectory (extra/gather)
add_subdirectory (extra/simd)


############################################################################################################################
##
## Testsuite and Applications
##
#############################################################################################################################

add_subdirectory (apps)

############################################################################################################################

############################################################################################################################
##
## clang-tidy
##
############################################################################################################################

walberla_link_files_to_builddir (.clang-tidy)
add_subdirectory (utilities)

############################################################################################################################
#
# Documentation Generation - Part Two
#
# By this point all modules have registered their Doxygen inputs and the Doxygen target can be defined
#
############################################################################################################################

if(WALBERLA_BUILD_DOC)
    walberla_prepare_doxygen_target()
endif()

if(WALBERLA_BUILD_WITH_GCOV)
    walberla_add_coverage_report_target()
endif()