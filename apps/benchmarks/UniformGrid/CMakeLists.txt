
waLBerla_link_files_to_builddir( "*.dat" )


add_executable ( UniformGridBenchmark UniformGrid.cpp )
target_link_libraries ( UniformGridBenchmark PRIVATE walberla::walberla walberla::lbm walberla::sqlite
        walberla::compiler_flags )