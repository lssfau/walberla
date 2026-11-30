waLBerla_link_files_to_builddir( "*.prm" )
waLBerla_link_files_to_builddir( "*.py" )
waLBerla_link_files_to_builddir( "simulation_setup" )

waLBerla_generate_target_from_python(NAME NonUniformGridCPUGenerated
        FILE NonUniformGridCPU.py
        OUT_FILES NonUniformGridCPUStorageSpecification.h NonUniformGridCPUStorageSpecification.cpp
        NonUniformGridCPUSweepCollection.h NonUniformGridCPUSweepCollection.cpp
        NoSlip.h NoSlip.cpp
        UBB.h UBB.cpp
        NonUniformGridCPUBoundaryCollection.h
        NonUniformGridCPUInfoHeader.h)

add_executable( NonUniformGridCPU NonUniformGridCPU.cpp LdcSetup.h GridGeneration.h )
target_link_libraries ( NonUniformGridCPU PRIVATE walberla::walberla walberla::lbm_generated walberla::python_coupling
        NonUniformGridCPUGenerated walberla::compiler_flags )
