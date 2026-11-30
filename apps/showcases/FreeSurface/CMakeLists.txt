waLBerla_link_files_to_builddir( *.prm )

add_executable ( BubblyPoiseuille BubblyPoiseuille.cpp )
target_link_libraries ( BubblyPoiseuille PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( CapillaryWave CapillaryWave.cpp )
target_link_libraries ( CapillaryWave PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( DamBreakCylindrical DamBreakCylindrical.cpp )
target_link_libraries ( DamBreakCylindrical PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( DamBreakRectangular DamBreakRectangular.cpp )
target_link_libraries ( DamBreakRectangular PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( DropImpact DropImpact.cpp )
target_link_libraries ( DropImpact PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( DropWetting DropWetting.cpp )
target_link_libraries ( DropWetting PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( GravityWave GravityWave.cpp )
target_link_libraries ( GravityWave PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

if ( WALBERLA_BUILD_WITH_CODEGEN )
   walberla_generate_target_from_python( NAME GravityWaveLatticeModelGeneration
         FILE GravityWaveLatticeModelGeneration.py
         OUT_FILES GravityWaveLatticeModel.cpp GravityWaveLatticeModel.h )

   add_executable ( GravityWaveCodegen GravityWaveCodegen.cpp )
   target_link_libraries ( GravityWaveCodegen PRIVATE walberla::walberla walberla::lbm GravityWaveLatticeModelGeneration
           walberla::compiler_flags )
endif ()

add_executable ( MovingDrop MovingDrop.cpp )
target_link_libraries ( MovingDrop PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( RisingBubble RisingBubble.cpp )
target_link_libraries ( RisingBubble PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( TaylorBubble TaylorBubble.cpp )
target_link_libraries ( TaylorBubble PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )