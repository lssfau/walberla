#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

# Minimum Python version for the Python coupling and the code generation
set (WALBERLA_PYTHON_MIN_VERSION 3.12)

# Minimum versions of the parallelization and GPU dependencies (major.minor, as tested in the CI images).
# MPI refer to the implemented standard / specification version, not to a library release.
set (WALBERLA_MPI_MIN_VERSION 3.1)
set (WALBERLA_CUDA_MIN_VERSION 12.8)
set (WALBERLA_HIP_MIN_VERSION 6.1)

#   Backtrace
find_package (Backtrace REQUIRED)

#   Threads
set (THREADS_PREFER_PTHREAD_FLAG TRUE)
find_package (Threads REQUIRED)

#   MPI
if(WALBERLA_BUILD_WITH_MPI)
    find_package (MPI ${WALBERLA_MPI_MIN_VERSION} REQUIRED)
endif()

#   OpenMP
if(WALBERLA_BUILD_WITH_OPENMP)
    find_package (OpenMP REQUIRED)
endif()

#   CUDA
if(WALBERLA_BUILD_WITH_CUDA)
    enable_language (CUDA)
    find_package (CUDAToolkit ${WALBERLA_CUDA_MIN_VERSION} REQUIRED)
endif()

#   HIP
if(WALBERLA_BUILD_WITH_HIP)
    enable_language (HIP)
    # The version-checker in the hip cmake module checks for minor versions. 
    # Adding the min-version here will cause waLBerla to fail to configure with HIP 7.X and 10.X
    find_package (hip REQUIRED)
endif()

#   Python
if(WALBERLA_BUILD_WITH_CODEGEN)
    set (Python_FIND_FRAMEWORK LAST)
    find_package (Python ${WALBERLA_PYTHON_MIN_VERSION} REQUIRED COMPONENTS Interpreter)
endif()

#  Likwid
if(WALBERLA_BUILD_WITH_LIKWID_MARKERS)
    find_package (likwid REQUIRED COMPONENTS marker)
endif()

if(NOT WALBERLA_USE_FETCHCONTENT)  # Otherwise see `walberla_fetchcontent_deps.cmake`

    #   pybind11
    if(WALBERLA_BUILD_WITH_PYTHON)
        set (Python_FIND_FRAMEWORK LAST)
        find_package(Python REQUIRED COMPONENTS Interpreter Development)
        find_package(pybind11 2.13 REQUIRED CONFIG)
    endif()

    #   OpenMesh
    if(WALBERLA_BUILD_WITH_OPENMESH)
        find_package( OpenMesh REQUIRED CONFIG )
    endif()

    #   libhipcxx for V8
    if(WALBERLA_ENABLE_V8CORE AND WALBERLA_BUILD_WITH_HIP)
        find_package( libhipcxx REQUIRED )
    endif()

endif()