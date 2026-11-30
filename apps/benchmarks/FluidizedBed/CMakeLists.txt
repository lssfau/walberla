waLBerla_link_files_to_builddir("*.prm")

if (
        WALBERLA_BUILD_WITH_GPU_SUPPORT
        AND WALBERLA_BUILD_WITH_CODEGEN
        AND ( CMAKE_CUDA_ARCHITECTURES GREATER_EQUAL 60 OR WALBERLA_BUILD_WITH_HIP )
)

    add_executable ( FluidizedBed_PSM_GPU FluidizedBedGPU.cpp )
    target_link_libraries ( FluidizedBed_PSM_GPU PRIVATE walberla::walberla walberla::gpu walberla::lbm
            walberla::lbm_generated walberla::lbm_mesapd_coupling walberla::mesa_pd PSMCodegenPython_srt_sc1
            walberla::compiler_flags )
endif ()
