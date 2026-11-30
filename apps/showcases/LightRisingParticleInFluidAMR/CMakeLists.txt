add_executable ( LightRisingParticleInFluidAMR LightRisingParticleInFluidAMR.cpp )
target_link_libraries ( LightRisingParticleInFluidAMR PRIVATE walberla::walberla walberla::mesa_pd walberla::lbm
        walberla::lbm_mesapd_coupling walberla::compiler_flags )
