
if(WALBERLA_BUILD_WITH_GPU_SUPPORT AND (CMAKE_CUDA_ARCHITECTURES GREATER_EQUAL 60 OR WALBERLA_BUILD_WITH_HIP))

    if(WALBERLA_BUILD_WITH_HIP)
        set_source_files_properties(
            PSMWrapperKernels.cu
            ParticleAndVolumeFractionMappingKernels.cu
            PROPERTIES
            LANGUAGE HIP
        )
    endif()

    target_sources( walberla_lbm_mesapd_coupling
        PRIVATE
        PSMWrapperKernels.cu
        ParticleAndVolumeFractionMappingKernels.cu
    )
endif()
