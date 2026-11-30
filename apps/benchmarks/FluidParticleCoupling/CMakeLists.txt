waLBerla_link_files_to_builddir( "*.dat" )

if( WALBERLA_BUILD_WITH_CODEGEN )

    waLBerla_generate_target_from_python(NAME FluidParticleCouplingGeneratedLBM FILE GeneratedLBM.py
            OUT_FILES GeneratedLBM.cpp GeneratedLBM.h
            )

    waLBerla_generate_target_from_python(NAME FluidParticleCouplingGeneratedLBMWithForce FILE GeneratedLBMWithForce.py
            OUT_FILES GeneratedLBMWithForce.cpp GeneratedLBMWithForce.h
            )

    add_executable ( SphereWallCollision SphereWallCollision.cpp )
    target_link_libraries ( SphereWallCollision PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
            walberla::mesa_pd FluidParticleCouplingGeneratedLBM walberla::compiler_flags )

    add_executable ( SettlingSphereInBox SettlingSphereInBox.cpp )
    target_link_libraries ( SettlingSphereInBox PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
            walberla::mesa_pd FluidParticleCouplingGeneratedLBM walberla::compiler_flags )

    add_executable ( SphereMovingWithPrescribedVelocity SphereMovingWithPrescribedVelocity.cpp )
    target_link_libraries ( SphereMovingWithPrescribedVelocity PRIVATE walberla::walberla walberla::lbm
            walberla::mesa_pd walberla::lbm_mesapd_coupling FluidParticleCouplingGeneratedLBM walberla::compiler_flags )

    add_executable ( LubricationForceEvaluation LubricationForceEvaluation.cpp )
    target_link_libraries ( LubricationForceEvaluation PRIVATE walberla::walberla walberla::lbm
            walberla::lbm_mesapd_coupling walberla::mesa_pd FluidParticleCouplingGeneratedLBM walberla::compiler_flags )

    add_executable( DragForceSphere DragForceSphere.cpp )
    target_link_libraries ( DragForceSphere PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
            walberla::mesa_pd FluidParticleCouplingGeneratedLBMWithForce walberla::compiler_flags )

    add_executable ( ForcesOnSphereNearPlane ForcesOnSphereNearPlane.cpp )
    target_link_libraries ( ForcesOnSphereNearPlane PRIVATE walberla::walberla walberla::lbm
            walberla::lbm_mesapd_coupling walberla::mesa_pd FluidParticleCouplingGeneratedLBM walberla::compiler_flags )

    add_executable ( ObliqueWetCollision ObliqueWetCollision.cpp )
    target_link_libraries ( ObliqueWetCollision PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
            walberla::mesa_pd FluidParticleCouplingGeneratedLBM walberla::compiler_flags )

    add_executable( MotionSettlingSphere MotionSettlingSphere.cpp )
    target_link_libraries ( MotionSettlingSphere PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
            walberla::mesa_pd FluidParticleCouplingGeneratedLBM walberla::compiler_flags )

else()

add_executable ( SphereWallCollision SphereWallCollision.cpp )
target_link_libraries ( SphereWallCollision PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
        walberla::mesa_pd walberla::compiler_flags )

add_executable ( SettlingSphereInBox SettlingSphereInBox.cpp )
target_link_libraries ( SettlingSphereInBox PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
        walberla::mesa_pd walberla::compiler_flags )

add_executable ( SphereMovingWithPrescribedVelocity SphereMovingWithPrescribedVelocity.cpp )
target_link_libraries ( SphereMovingWithPrescribedVelocity PRIVATE walberla::walberla walberla::lbm walberla::mesa_pd
        walberla::lbm_mesapd_coupling walberla::compiler_flags )

add_executable ( LubricationForceEvaluation LubricationForceEvaluation.cpp )
target_link_libraries ( LubricationForceEvaluation PRIVATE walberla::walberla walberla::lbm
        walberla::lbm_mesapd_coupling walberla::mesa_pd walberla::compiler_flags )

add_executable ( DragForceSphere DragForceSphere.cpp )
target_link_libraries ( DragForceSphere PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
        walberla::mesa_pd walberla::compiler_flags )

add_executable ( ForcesOnSphereNearPlane ForcesOnSphereNearPlane.cpp )
target_link_libraries ( ForcesOnSphereNearPlane PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
        walberla::mesa_pd walberla::compiler_flags )

add_executable ( ObliqueWetCollision ObliqueWetCollision.cpp )
target_link_libraries ( ObliqueWetCollision PRIVATE walberla::walberla walberla::lbm walberla::lbm_mesapd_coupling
        walberla::mesa_pd walberla::compiler_flags )

endif()

add_executable ( ObliqueDryCollision ObliqueDryCollision.cpp )
target_link_libraries ( ObliqueDryCollision PRIVATE walberla::walberla walberla::mesa_pd walberla::compiler_flags )
