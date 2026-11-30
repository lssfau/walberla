add_subdirectory(setups)

add_executable ( SettlingSpheres SettlingSpheres.cpp )
target_link_libraries ( SettlingSpheres PRIVATE walberla::walberla walberla::lbm_mesapd_coupling walberla::mesa_pd
        walberla::compiler_flags )
