add_executable ( PovrayFileCompressor main.cpp )
target_link_libraries ( PovrayFileCompressor PRIVATE walberla::walberla walberla::compiler_flags )