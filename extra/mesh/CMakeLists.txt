#######################################################################################################################
# Documentation - Always Build
#######################################################################################################################

if(WALBERLA_BUILD_DOC)
    walberla_add_doxygen_inputs(
        ${CMAKE_CURRENT_SOURCE_DIR}/docs
        ${CMAKE_CURRENT_SOURCE_DIR}/include/walberla
    )
endif()

#######################################################################################################################
#   Skip if not enabled
#######################################################################################################################

if(NOT WALBERLA_BUILD_WITH_OPENMESH)
    return()
endif()

###################################################################################################
#
# OpenMesh
#
###################################################################################################

# Deprecated alias for the built-in FetchContent override FETCHCONTENT_SOURCE_DIR_OPENMESH
if(DEFINED WALBERLA_OPENMESH_SOURCE_DIR)
    message (
        DEPRECATION "WALBERLA_OPENMESH_SOURCE_DIR is deprecated, use FETCHCONTENT_SOURCE_DIR_OPENMESH instead."
    )
    set (FETCHCONTENT_SOURCE_DIR_OPENMESH ${WALBERLA_OPENMESH_SOURCE_DIR})
endif()

# An installed OpenMesh is preferred; it is only cloned from GitLab if find_package fails.
# OpenMesh installs a plain target export without a version file, hence no version is requested here.
FetchContent_Declare (
    OpenMesh
    GIT_REPOSITORY https://gitlab.vci.rwth-aachen.de:9000/OpenMesh/OpenMesh.git
    GIT_TAG OpenMesh-11.0
    EXCLUDE_FROM_ALL SYSTEM
    FIND_PACKAGE_ARGS CONFIG
)

set (
    CMAKE_SUPPRESS_DEVELOPER_WARNINGS
    1
    CACHE INTERNAL "Suppress dev warnings"
)
FetchContent_MakeAvailable (OpenMesh)
set (
    CMAKE_SUPPRESS_DEVELOPER_WARNINGS
    0
    CACHE INTERNAL "Suppress dev warnings"
)

if(NOT openmesh_SOURCE_DIR)
    # The installed package does not define the variables the OpenMesh source build exports to its parent scope
    message (STATUS "Using installed OpenMesh from: ${OpenMesh_DIR}")
    set (OPENMESH_FOUND TRUE)
    set (OPENMESH_LIBRARIES OpenMeshCore OpenMeshTools)
else()
    message (STATUS "Using OpenMesh sources from: ${openmesh_SOURCE_DIR}")

    get_property (
        openmesh_core_targets
        DIRECTORY "${openmesh_SOURCE_DIR}/src/OpenMesh/Core"
        PROPERTY BUILDSYSTEM_TARGETS
    )

    message (STATUS "OpenMesh Core targets: ${openmesh_core_targets}")

    get_property (
        openmesh_tools_targets
        DIRECTORY "${openmesh_SOURCE_DIR}/src/OpenMesh/Tools"
        PROPERTY BUILDSYSTEM_TARGETS
    )

    message (STATUS "OpenMesh Tools targets: ${openmesh_tools_targets}")

    foreach(target IN LISTS openmesh_tools_targets openmesh_core_targets)
        target_compile_options (${target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:--no-warnings>)
    endforeach()
endif()

###################################################################################################
#
# Module mesh (surface meshes via OpenMesh)
#
###################################################################################################

add_library( walberla_mesh )
add_library( walberla::mesh ALIAS walberla_mesh )
target_link_libraries( walberla_mesh PRIVATE walberla::compiler_flags )
target_link_libraries( walberla_mesh PUBLIC walberla::walberla ${OPENMESH_LIBRARIES} )


###################################################################################################
# Source Tree
###################################################################################################

target_sources(
    walberla_mesh
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
)

add_subdirectory( include/walberla/mesh )
add_subdirectory( src )


###################################################################################################
# Coverage
###################################################################################################

if(WALBERLA_BUILD_WITH_GCOV)
    walberla_cover_directories( include/walberla/mesh src )
endif()

###################################################################################################
# Testsuite
###################################################################################################

if( WALBERLA_BUILD_TESTS )
    add_subdirectory( tests )
endif()
