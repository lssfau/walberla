waLBerla_link_files_to_builddir( "*.prm" )
waLBerla_link_files_to_builddir( "*.py" )
waLBerla_link_files_to_builddir( "simulation_setup" )

waLBerla_generate_target_from_python(NAME NonUniformGridGPUGenerated
        FILE NonUniformGridGPU.py
        OUT_FILES NonUniformGridGPUStorageSpecification.h NonUniformGridGPUStorageSpecification.${WALBERLA_CODEGEN_FILE_SUFFIX}
        NonUniformGridGPUSweepCollection.h NonUniformGridGPUSweepCollection.${WALBERLA_CODEGEN_FILE_SUFFIX}
        NoSlip.h NoSlip.${WALBERLA_CODEGEN_FILE_SUFFIX}
        UBB.h UBB.${WALBERLA_CODEGEN_FILE_SUFFIX}
        NonUniformGridGPUBoundaryCollection.h
        NonUniformGridGPUInfoHeader.h)

add_executable( NonUniformGridGPU NonUniformGridGPU.cpp LdcSetup.h GridGeneration.h )
target_link_libraries ( NonUniformGridGPU PRIVATE walberla::walberla walberla::gpu walberla::lbm_generated
        walberla::python_coupling NonUniformGridGPUGenerated walberla::compiler_flags )