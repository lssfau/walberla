add_library (walberla_extern_lodepng EXCLUDE_FROM_ALL)
target_sources(walberla_extern_lodepng PRIVATE lodepng.cpp)
target_sources(walberla_extern_lodepng PUBLIC FILE_SET HEADERS BASE_DIRS include FILES include/walberla/extern/lodepng.h)
target_include_directories(walberla_extern_lodepng PRIVATE include/walberla/extern)

set_target_properties (walberla_extern_lodepng PROPERTIES CXX_CLANG_TIDY "")
target_compile_options ( walberla_extern_lodepng PRIVATE -w )
# lodepng's C++ API uses std::vector, so it needs the same ABI-relevant definitions as waLBerla
target_link_libraries ( walberla_extern_lodepng PUBLIC walberla::abi_definitions )

install(
    TARGETS walberla_extern_lodepng
    EXPORT walberla-targets
    FILE_SET HEADERS
)
