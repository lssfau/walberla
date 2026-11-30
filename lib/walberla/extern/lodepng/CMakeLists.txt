add_library (lodepng EXCLUDE_FROM_ALL lodepng.cpp lodepng.h)

set_target_properties (lodepng PROPERTIES CXX_CLANG_TIDY "")
target_include_directories (
    lodepng SYSTEM
    PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}"
)
target_compile_options (
    lodepng
    PRIVATE -w
)
# lodepng's C++ API uses std::vector, so it needs the same ABI-relevant definitions as waLBerla
target_link_libraries (
    lodepng
    PUBLIC walberla::abi_definitions
)
