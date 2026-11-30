waLBerla_link_files_to_builddir( "*.prm" )

add_executable ( FluidizedBedMEM FluidizedBedMEM.cpp )
target_link_libraries ( FluidizedBedMEM PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
        walberla::mesa_pd walberla::compiler_flags )

add_executable ( FluidizedBedPSM FluidizedBedPSM.cpp )
target_link_libraries ( FluidizedBedPSM PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
        walberla::mesa_pd walberla::compiler_flags )
