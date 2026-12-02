#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Michael Zikeli <michael.zikeli@fau.de>

############################################################################################################################
#
#  waLBerla's compiler flags: the INTERFACE target walberla::compiler_flags
#
#  The target holds the warning, optimization and instrumentation flags for the code of waLBerla.
#  The library targets of waLBerla link it PRIVATE. Tests get it through waLBerla_add_test_executable(), and every app
#  links it itself:
#
#      target_link_libraries( <target> PRIVATE walberla::compiler_flags )
#
#  As a result, the compile options do not get to projects that use waLBerla. The link options do get to these projects:
#  walberla::walberla gives them PUBLIC (lib/walberla/CMakeLists.txt). For example, a program that links sanitized
#  waLBerla code needs the runtime of the sanitizer.
#
#  Every flag is one generator expression that names the compiler and the build option that the flag depends on.
#  The flags are in groups by purpose. In each group, the order of the compilers is GCC, Clang, icpx.
#
############################################################################################################################

if(MSVC OR WIN32)
    message (FATAL_ERROR "Support for MSVC has been removed with waLBerla version 7.2")
endif()

# Compiler versions: waLBerla is tested with GCC, Clang and icpx (IntelLLVM).
# Other compilers may work, but they are not tested.

set (WALBERLA_GNU_MIN_VERSION 13)
set (WALBERLA_CLANG_MIN_VERSION 19)
set (WALBERLA_INTELLLVM_MIN_VERSION 2024)

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set (_walberla_cxx_min_version ${WALBERLA_GNU_MIN_VERSION})
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    set (_walberla_cxx_min_version ${WALBERLA_CLANG_MIN_VERSION})
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    set (_walberla_cxx_min_version ${WALBERLA_INTELLLVM_MIN_VERSION})
else()
    set (_walberla_cxx_min_version "")
    message (NOTICE "waLBerla is not tested with ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
endif()
if(_walberla_cxx_min_version AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS _walberla_cxx_min_version)
    message (
        FATAL_ERROR
            "waLBerla needs ${CMAKE_CXX_COMPILER_ID} ${_walberla_cxx_min_version} or newer, "
            "but the compiler is ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
    )
endif()
unset (_walberla_cxx_min_version)

# Compiler detection for the preprocessor (waLBerlaDefinitions.h): WALBERLA_CXX_COMPILER_IS_GNU guards code for GCC,
# WALBERLA_CXX_COMPILER_IS_CLANG guards code for Clang and the compilers based on it (icpx, hipcc).
set (WALBERLA_CXX_COMPILER_IS_GNU OFF)
set (WALBERLA_CXX_COMPILER_IS_CLANG OFF)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set (WALBERLA_CXX_COMPILER_IS_GNU ON)
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Clang" OR CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    set (WALBERLA_CXX_COMPILER_IS_CLANG ON)
endif()

add_library (walberla_compiler_flags INTERFACE)
add_library (walberla::compiler_flags ALIAS walberla_compiler_flags)
set_target_properties( walberla_compiler_flags PROPERTIES EXPORT_NAME compiler_flags )

# Definitions that change the ABI of the C++ standard library.
# Every library whose API uses STL types links it PUBLIC (walberla_walberla, lodepng).
add_library (walberla_abi_definitions INTERFACE)
add_library (walberla::abi_definitions ALIAS walberla_abi_definitions)
target_compile_definitions (
    walberla_abi_definitions INTERFACE "$<$<BOOL:${WALBERLA_STL_BOUNDS_CHECKS}>:_GLIBCXX_DEBUG;_LIBCPP_DEBUG=1>"
)

install( TARGETS walberla_compiler_flags walberla_abi_definitions EXPORT walberla-targets )

# SVE vector length of the host (Arm, for example A64FX), if the kernel gives one
set (_sve_flag "")
if(EXISTS "/proc/sys/abi/sve_default_vector_length")
    file (READ "/proc/sys/abi/sve_default_vector_length" _sve_bytes)
    string (STRIP "${_sve_bytes}" _sve_bytes)
    math (EXPR _sve_bits "${_sve_bytes} * 8")
    set (_sve_flag "-msve-vector-bits=${_sve_bits}")
endif()

# cmake-format: off

############################################################################################################################
#  Compile options
############################################################################################################################

target_compile_options (
    walberla_compiler_flags
    INTERFACE
        # ---- Warnings: enable ----
        # GCC: common warnings, implicit narrowing conversions, shadowed variables
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<NOT:$<BOOL:${WARNING_DISABLE}>>>:-Wall;-Wconversion;-Wshadow>"
        # GCC: warnings for == and != between floating-point values, and the extra warning set
        "$<$<COMPILE_LANG_AND_ID:CXX,GNU>:-Wfloat-equal;-Wextra>"
        # GCC: warnings for all code that the ISO C++ standard forbids
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WARNING_PEDANTIC}>>:-pedantic>"
        # Clang: common warnings, implicit conversions, shadowed variables
        "$<$<COMPILE_LANG_AND_ID:CXX,Clang>:-Wall;-Wconversion;-Wshadow>"

        # ---- Warnings: disable ----
        # The disable flags come after the enable flags, because Clang applies warning flags in their order.
        # GCC: no warnings for deprecated declarations
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<NOT:$<BOOL:${WARNING_DEPRECATED}>>>:-Wno-deprecated-declarations>"
        # GCC 12+: We do not know yet if this warning is a GCC bug or a real problem.
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<VERSION_GREATER_EQUAL:$<CXX_COMPILER_VERSION>,12.0>>:-Wno-maybe-uninitialized>"
        # Clang: no warnings for deprecated declarations
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,Clang>,$<NOT:$<BOOL:${WARNING_DEPRECATED}>>>:-Wno-deprecated-declarations>"
        # In GCC 12-14 + DebugOptimized mode there's a spurious bounds checking error at UniformBufferedScheme:292
        "$<$<AND:$<CONFIG:DebugOptimized>,$<COMPILE_LANG_AND_ID:CXX,GNU>,$<VERSION_GREATER_EQUAL:$<CXX_COMPILER_VERSION>,12.0>,$<VERSION_LESS:$<CXX_COMPILER_VERSION>,15.0>>:-Wno-array-bounds>"

        # ---- Architecture ----
        # GCC: optimize for the CPU of the build machine
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_OPTIMIZE_FOR_LOCALHOST}>>:-march=native>"
        # Clang: optimize for the CPU of the build machine. Clang does not support this flag on arm64.
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_OPTIMIZE_FOR_LOCALHOST}>,$<NOT:$<STREQUAL:${CMAKE_HOST_SYSTEM_PROCESSOR},arm64>>>:-march=native>"
        # icpx: optimize for the CPU of the build machine
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,IntelLLVM>,$<BOOL:${WALBERLA_OPTIMIZE_FOR_LOCALHOST}>>:-march=native>"
        # GCC: set the SVE vector length to the vector length of the host
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${_sve_flag}>>:${_sve_flag}>"
        # Clang: set the SVE vector length to the vector length of the host
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_OPTIMIZE_FOR_LOCALHOST}>,$<BOOL:${_sve_flag}>>:${_sve_flag}>"

        # ---- Floating point ----
        # GCC: permit math optimizations that do not obey strict IEEE 754 semantics
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_BUILD_WITH_FASTMATH}>>:-ffast-math>"
        # Clang: permit math optimizations that do not obey strict IEEE 754 semantics
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_BUILD_WITH_FASTMATH}>>:-ffast-math>"
        # icpx: use IEEE-conforming floating-point semantics instead of the fast default of icpx
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,IntelLLVM>,$<NOT:$<BOOL:${WALBERLA_BUILD_WITH_FASTMATH}>>>:-fp-model=precise>"

        # ---- Instrumentation ----
        # GCC: instrument the code for profile-guided optimization
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_PROFILE_GENERATE}>>:-fprofile-generate>"
        # GCC: optimize with a recorded profile
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_PROFILE_USE}>>:-fprofile-use>"
        # GCC: profiling code for gprof
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_BUILD_WITH_GPROF}>>:-pg>"
        # Clang: profiling code for gprof
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_BUILD_WITH_GPROF}>>:-pg>"
        # GCC: AddressSanitizer, which finds memory errors
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_SANITIZE_ADDRESS}>>:-fsanitize=address>"
        # Clang: AddressSanitizer, which finds memory errors
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_SANITIZE_ADDRESS}>>:-fsanitize=address>"
        # GCC: UndefinedBehaviorSanitizer
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_SANITIZE_UNDEFINED}>>:-fsanitize=undefined>"
        # Clang: UndefinedBehaviorSanitizer
        "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_SANITIZE_UNDEFINED}>>:-fsanitize=undefined>"
)

############################################################################################################################
#  Link options
############################################################################################################################

target_link_options (
    walberla_compiler_flags
    INTERFACE
        # ---- Floating point ----
        # GCC: link crtfastmath.o, which sets denormals to zero at program start
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_BUILD_WITH_FASTMATH}>>:-ffast-math>"
        # Clang: link crtfastmath.o, which sets denormals to zero at program start
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_BUILD_WITH_FASTMATH}>>:-ffast-math>"
        # icpx: keep IEEE-conforming floating-point semantics at link time
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,IntelLLVM>,$<NOT:$<BOOL:${WALBERLA_BUILD_WITH_FASTMATH}>>>:-fp-model=precise>"

        # ---- Instrumentation ----
        # GCC: runtime of the instrumentation for profile-guided optimization
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_PROFILE_GENERATE}>>:-fprofile-generate>"
        # GCC: runtime of gprof
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_BUILD_WITH_GPROF}>>:-pg>"
        # Clang: runtime of gprof
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_BUILD_WITH_GPROF}>>:-pg>"
        # GCC: runtime of AddressSanitizer
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_SANITIZE_ADDRESS}>>:-fsanitize=address>"
        # Clang: runtime of AddressSanitizer
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_SANITIZE_ADDRESS}>>:-fsanitize=address>"
        # GCC: runtime of UndefinedBehaviorSanitizer
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_SANITIZE_UNDEFINED}>>:-fsanitize=undefined>"
        # Clang: runtime of UndefinedBehaviorSanitizer
        "$<$<AND:$<LINK_LANG_AND_ID:CXX,Clang>,$<BOOL:${WALBERLA_SANITIZE_UNDEFINED}>>:-fsanitize=undefined>"
)

# cmake-format: on

unset (_sve_flag)
