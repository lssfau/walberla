add_executable ( FluidParticleWorkloadEvaluation FluidParticleWorkloadEvaluation.cpp )
target_link_libraries ( FluidParticleWorkloadEvaluation PRIVATE walberla::walberla walberla::lbm
        walberla::lbm_mesapd_coupling walberla::mesa_pd walberla::compiler_flags )

add_executable( FluidParticleWorkloadDistribution FluidParticleWorkloadDistribution.cpp )
target_link_libraries ( FluidParticleWorkloadDistribution PRIVATE walberla::walberla walberla::lbm
        walberla::lbm_mesapd_coupling walberla::mesa_pd walberla::compiler_flags )
