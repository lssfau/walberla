if(NOT WALBERLA_DOUBLE_ACCURACY)
        return()
endif()

waLBerla_link_files_to_builddir( *.py )
waLBerla_link_files_to_builddir( *.prm )
waLBerla_link_files_to_builddir( *.png )
waLBerla_link_files_to_builddir( *.obj )
waLBerla_link_files_to_builddir( *.stl )
waLBerla_link_files_to_builddir( *.mtl )

waLBerla_generate_target_from_python(NAME FlowAroundSphereCodeGen
        FILE FlowAroundSphere.py
        OUT_FILES FlowAroundSphereSweepCollection.h FlowAroundSphereSweepCollection.${WALBERLA_CODEGEN_FILE_SUFFIX}
        FlowAroundSphereStorageSpecification.h FlowAroundSphereStorageSpecification.${WALBERLA_CODEGEN_FILE_SUFFIX}
        FreeSlip.h FreeSlip.${WALBERLA_CODEGEN_FILE_SUFFIX}
        NoSlip.h NoSlip.${WALBERLA_CODEGEN_FILE_SUFFIX}
        Obstacle.h Obstacle.${WALBERLA_CODEGEN_FILE_SUFFIX}
        UBB.h UBB.${WALBERLA_CODEGEN_FILE_SUFFIX}
        Outflow.h Outflow.${WALBERLA_CODEGEN_FILE_SUFFIX}
        FixedDensity.h FixedDensity.${WALBERLA_CODEGEN_FILE_SUFFIX}
        FlowAroundSphereBoundaryCollection.h
        FlowAroundSphereInfoHeader.h
        FlowAroundSphereStaticDefines.h)

if (WALBERLA_BUILD_WITH_CUDA OR WALBERLA_BUILD_WITH_HIP)
    add_executable ( FlowAroundSphere FlowAroundSphere.cpp Sphere.cpp Evaluation.cpp GridGeneration.h Types.h )
    target_link_libraries ( FlowAroundSphere PRIVATE walberla::walberla walberla::gpu walberla::lbm_generated
            FlowAroundSphereCodeGen walberla::compiler_flags )
else()
    add_executable ( FlowAroundSphere FlowAroundSphere.cpp Sphere.cpp Evaluation.cpp GridGeneration.h Types.h )
    target_link_libraries ( FlowAroundSphere PRIVATE walberla::walberla walberla::lbm_generated FlowAroundSphereCodeGen
            walberla::compiler_flags )

endif(WALBERLA_BUILD_WITH_CUDA OR WALBERLA_BUILD_WITH_HIP)
