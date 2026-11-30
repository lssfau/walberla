
waLBerla_link_files_to_builddir( "*.dat" )
waLBerla_link_files_to_builddir( "*.py" )


add_executable ( FieldCommunication FieldCommunication.cpp )
target_link_libraries ( FieldCommunication PRIVATE walberla::walberla walberla::sqlite walberla::python_coupling
        walberla::compiler_flags )
