
target_sources( walberla_lbm_mesapd_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    PSMSweepCollection.h
    PSMWrapperSweepsCPU.h
    ParticleAndVolumeFractionMappingSweepsCPU.h
)

if(WALBERLA_BUILD_WITH_GPU_SUPPORT AND (CMAKE_CUDA_ARCHITECTURES GREATER_EQUAL 60 OR WALBERLA_BUILD_WITH_HIP))
    target_sources( walberla_lbm_mesapd_coupling
        PUBLIC
        FILE_SET HEADERS
        FILES
        PSMUtilityGPU.h
        PSMWrapperKernels.h
        PSMWrapperSweepsGPU.h
        ParticleAndVolumeFractionMappingKernels.h
        ParticleAndVolumeFractionMappingSweepsGPU.h
    )
endif()
