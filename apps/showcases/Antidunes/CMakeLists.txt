waLBerla_link_files_to_builddir ( *.prm )

if ( WALBERLA_BUILD_WITH_CODEGEN )
   walberla_generate_target_from_python ( NAME AntidunesLatticeModelGeneration
         FILE AntidunesLatticeModelGeneration.py
         OUT_FILES AntidunesLatticeModel.cpp AntidunesLatticeModel.h )

   add_executable ( Antidunes Antidunes.cpp PIDController.cpp )
   target_link_libraries ( Antidunes PRIVATE walberla::walberla walberla::lbm walberla::mesa_pd
           walberla::lbm_mesapd_coupling AntidunesLatticeModelGeneration walberla::compiler_flags )
endif ()

add_executable ( BedGeneration BedGeneration.cpp )
target_link_libraries ( BedGeneration PRIVATE walberla::walberla walberla::mesa_pd walberla::compiler_flags )
