cmake_minimum_required( VERSION 4.2 )
project( walberla-test-installation LANGUAGES CXX )

set( CMAKE_CXX_STANDARD 20 )
set( CMAKE_CXX_STANDARD_REQUIRED TRUE )

find_package( walberla REQUIRED COMPONENTS codegen sweepgen )

include( CTest )

list(
    APPEND
    _found_vars
    walberla_FOUND
    walberla_codegen_FOUND
    walberla_v8_FOUND
    walberla_sweepgen_FOUND
)

foreach(_var ${_found_vars})
    if(NOT ${${_var}})
        message(FATAL_ERROR "Expected variable ${_var} to be true")
    endif()
endforeach()


#   Check exported variables
list(
    APPEND
    _expected_vars
    WALBERLA_BUILD_WITH_MPI
    WALBERLA_BUILD_WITH_OPENMP
    WALBERLA_BUILD_WITH_CUDA
    WALBERLA_BUILD_WITH_HIP
    WALBERLA_BUILD_WITH_GPU_SUPPORT
    WALBERLA_BUILD_WITH_PYTHON
    WALBERLA_BUILD_WITH_CODEGEN
    WALBERLA_BUILD_WITH_METIS
    WALBERLA_BUILD_WITH_PARMETIS
    WALBERLA_BUILD_WITH_OPENMESH
    WALBERLA_BUILD_WITH_LIKWID_MARKERS
    WALBERLA_OPTIMIZE_FOR_LOCALHOST
    WALBERLA_DOUBLE_ACCURACY
    WALBERLA_ENABLE_V8CORE
    WALBERLA_ENABLE_SWEEPGEN
)

foreach(_var _expected_vars)
    if(NOT DEFINED ${_var})
        message(FATAL_ERROR "Expected CMake variable ${_var} was not defined")
    endif()
endforeach()

if(WALBERLA_BUILD_WITH_GPU_SUPPORT AND NOT walberla_gpu_FOUND)
    message(FATAL_ERROR "Expected variable walberla_gpu_FOUND to be true")
endif()

#   Check walberla library targets

list(
    APPEND
    _modules 
    walberla::walberla
    walberla::lbm
    walberla::lbm_generated
    walberla::mesa_pd
    walberla::lbm_mesapd_coupling
    walberla::pde
    walberla::sqlite
    walberla::sweepgen
    walberla::v8
)

if(WALBERLA_BUILD_WITH_GPU_SUPPORT)
    list(APPEND _modules walberla::gpu)
endif()

if(WALBERLA_BUILD_WITH_PYTHON)
    list(APPEND _modules walberla::python_coupling)
endif()

if(WALBERLA_BUILD_WITH_OPENMESH)
    list(APPEND _modules walberla::mesh)
endif()

foreach( _module ${_modules} )
    if(NOT TARGET ${_module})
        message(FATAL_ERROR "Expected module ${_module} to be included, but it wasn't.")
    endif()
endforeach()

#   Build example apps

add_subdirectory( examples )
