waLBerla_link_files_to_builddir("*.prm")

if ( WALBERLA_BUILD_WITH_CODEGEN )
    if (
            NOT WALBERLA_BUILD_WITH_GPU_SUPPORT
            OR (
                WALBERLA_BUILD_WITH_GPU_SUPPORT
                AND ( CMAKE_CUDA_ARCHITECTURES GREATER_EQUAL 60 OR WALBERLA_BUILD_WITH_HIP )
            )
    )
        add_executable ( Percolation Percolation.cpp )
        target_link_libraries ( Percolation PRIVATE walberla::walberla walberla::lbm walberla::lbm_generated
                walberla::lbm_mesapd_coupling walberla::mesa_pd walberla::sqlite PSMCodegenPython_trt-smagorinsky_sc1
                walberla::compiler_flags )
        if ( WALBERLA_BUILD_WITH_GPU_SUPPORT )
            target_link_libraries ( Percolation PRIVATE walberla::gpu )
        endif ()
        target_compile_definitions ( Percolation PRIVATE Weighting=2 )
    endif ()
endif ()
