waLBerla_link_files_to_builddir( "*.ipynb" )

add_executable ( IntegratorAccuracy IntegratorAccuracy.cpp )
target_link_libraries ( IntegratorAccuracy PRIVATE walberla::walberla walberla::mesa_pd walberla::compiler_flags )
