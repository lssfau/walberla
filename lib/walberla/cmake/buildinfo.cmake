include (GetGitRevisionDescription)
get_git_head_revision (GIT_REFSPEC WALBERLA_GIT_SHA1)

string (TOUPPER ${CMAKE_BUILD_TYPE} CMAKE_BUILD_TYPE_UPPER)

set (WALBERLA_BUILD_TYPE ${CMAKE_BUILD_TYPE})
# Compiler flags: CMake's flags for the build type and CMAKE_CXX_FLAGS, plus the compile options of
# walberla::compiler_flags. The latter are generator expressions; file(GENERATE) below evaluates them.
set (
    WALBERLA_COMPILER_FLAGS
    "${CMAKE_CXX_FLAGS_${CMAKE_BUILD_TYPE_UPPER}} $<JOIN:$<LIST:FILTER,$<TARGET_PROPERTY:walberla_compiler_flags,INTERFACE_COMPILE_OPTIONS>,EXCLUDE,^$>, > ${CMAKE_CXX_FLAGS}"
)
string (REPLACE "\"" "\\\"" WALBERLA_COMPILER_FLAGS "${WALBERLA_COMPILER_FLAGS}")
site_name (WALBERLA_BUILD_MACHINE)

# Generate build info files
configure_file (cmake/waLBerlaDefinitions.in.h include/waLBerlaDefinitions.h)
target_sources(
    walberla_walberla
    PUBLIC
    FILE_SET "generated_headers"
    FILES ${CMAKE_CURRENT_BINARY_DIR}/include/waLBerlaDefinitions.h
)

configure_file (cmake/waLBerlaBuildInfo.in.cpp src/waLBerlaBuildInfo.genex.cpp)
file (
    GENERATE
    OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/src/waLBerlaBuildInfo.cpp
    INPUT ${CMAKE_CURRENT_BINARY_DIR}/src/waLBerlaBuildInfo.genex.cpp
    TARGET walberla_walberla
    CONDITION $<COMPILE_LANGUAGE:CXX>
)
target_sources( walberla_walberla PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/src/waLBerlaBuildInfo.cpp)
