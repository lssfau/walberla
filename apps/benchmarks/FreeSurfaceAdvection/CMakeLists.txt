waLBerla_link_files_to_builddir( *.prm )

add_executable ( DeformationField DeformationField.cpp )
target_link_libraries ( DeformationField PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( SingleVortex SingleVortex.cpp )
target_link_libraries ( SingleVortex PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( ZalesakDisk ZalesakDisk.cpp )
target_link_libraries ( ZalesakDisk PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )