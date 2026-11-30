waLBerla_link_files_to_builddir( *.cfg )

add_executable( HeatConduction HeatConduction.cpp )
target_link_libraries ( HeatConduction PRIVATE walberla::walberla walberla::mesa_pd walberla::sqlite
        walberla::compiler_flags )
