
waLBerla_link_files_to_builddir( "*.dat" )


add_executable ( NonUniformGridBenchmark NonUniformGrid.cpp )
target_link_libraries ( NonUniformGridBenchmark PRIVATE walberla::walberla walberla::lbm walberla::sqlite
        walberla::compiler_flags )