waLBerla_link_files_to_builddir( *.py )

foreach(collision_setup cumulant-allOne cumulant cumulant-L1p000 cumulant-L0p100 cumulant-L0p010 cumulant-L0p001 smagorinsky qr)
    set(config ${collision_setup})

    walberla_generate_target_from_python(
        NAME KHI_CodeGeneration_${config}
        FILE KHI.py
        CODEGEN_CFG ${config}
        OUT_FILES
            KHIStorageSpecification.h KHIStorageSpecification.${WALBERLA_CODEGEN_FILE_SUFFIX}
            KHISweepCollection.h KHISweepCollection.${WALBERLA_CODEGEN_FILE_SUFFIX}
            KHIBoundaryCollection.h
            KHI_AdvectionDiffusionStorageSpecification.h KHI_AdvectionDiffusionStorageSpecification.${WALBERLA_CODEGEN_FILE_SUFFIX}
            KHI_AdvectionDiffusionSweepCollection.h KHI_AdvectionDiffusionSweepCollection.${WALBERLA_CODEGEN_FILE_SUFFIX}
            KHI_AdvectionDiffusionBoundaryCollection.h
            FreeSlip_BC.h FreeSlip_BC.${WALBERLA_CODEGEN_FILE_SUFFIX}
            Neumann_BC.h Neumann_BC.${WALBERLA_CODEGEN_FILE_SUFFIX}
            InfoHeader.h
    )

    set( KHI_DEPENDENCIES walberla::walberla walberla::lbm walberla::lbm_generated
            walberla::python_coupling KHI_CodeGeneration_${config} )

    if(WALBERLA_BUILD_WITH_GPU_SUPPORT)
        list(APPEND KHI_DEPENDENCIES walberla::gpu)
    endif()

    add_executable ( KHI_${config} KHI.cpp )
    target_link_libraries ( KHI_${config} PRIVATE ${KHI_DEPENDENCIES} walberla::compiler_flags )
endforeach()
