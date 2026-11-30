###################################################################################################
#
# Tests for LBM_MESAPD_COUPLING functionality
#
###################################################################################################

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_Mapping mapping/ParticleMapping.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_Mapping PRIVATE walberla::walberla walberla::mesa_pd walberla::lbm
        walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_Mapping PROCESSES 3)

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_MEM_MovingMapping momentum_exchange_method/MovingParticleMappingMEM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_MEM_MovingMapping PRIVATE walberla::walberla walberla::mesa_pd walberla::lbm
        walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_MovingMapping PROCESSES 3)

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_MEM_DragForceSphere momentum_exchange_method/DragForceSphereMEM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_MEM_DragForceSphere PRIVATE walberla::walberla walberla::mesa_pd
        walberla::lbm walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_DragForceSphere COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_DragForceSphere> --funcTest PROCESSES 2)

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs momentum_exchange_method/ForceBetweenTwoStationaryObjectsMEM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs PRIVATE walberla::walberla walberla::mesa_pd
        walberla::lbm walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjsSS1 COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs> PROCESSES 1)
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjsSS2 COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs> --useSBB PROCESSES 1)
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjsSS3 COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs> --useCompressible PROCESSES 1)
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjsSS4 COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs> --systemVelocity 0.1 PROCESSES 1)
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjsSW1 COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs> --useSphereWallSetup PROCESSES 1)
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjsSW2 COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs> --useSphereWallSetup --useSBB PROCESSES 1)
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjsSW3 COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs> --useSphereWallSetup --useCompressible PROCESSES 1)
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjsSW4 COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_ForceTwoStatObjs> --useSphereWallSetup --systemVelocity 0.1 PROCESSES 1)

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_MEM_SettlingSphere momentum_exchange_method/SettlingSphereMEM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_MEM_SettlingSphere PRIVATE walberla::walberla walberla::mesa_pd
        walberla::lbm walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_SettlingSphere COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_MEM_SettlingSphere> --funcTest PROCESSES 4 )

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_MEM_PdfReconstruction momentum_exchange_method/PdfReconstructionMEM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_MEM_PdfReconstruction PRIVATE walberla::walberla walberla::mesa_pd
        walberla::lbm walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_PdfReconstruction PROCESSES 3 )

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_MEM_UpdateParticleMapping momentum_exchange_method/UpdateParticleMappingMEM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_MEM_UpdateParticleMapping PRIVATE walberla::walberla walberla::mesa_pd
        walberla::lbm walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_MEM_UpdateParticleMapping PROCESSES 1)

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_UTIL_LubricationCorrection utility/LubricationCorrection.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_UTIL_LubricationCorrection PRIVATE walberla::mesa_pd
        walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_UTIL_LubricationCorrection PROCESSES 1 )

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_UTIL_VirtualMass utility/VirtualMass.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_UTIL_VirtualMass PRIVATE walberla::mesa_pd walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_UTIL_VirtualMass PROCESSES 1 )

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_UTIL_InspectionProbe utility/InspectionProbe.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_UTIL_InspectionProbe PRIVATE walberla::walberla walberla::mesa_pd
        walberla::lbm walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_UTIL_InspectionProbe PROCESSES 1 )

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks utility/HydrodynamicForceOnMultipleBlocks.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks PRIVATE walberla::mesa_pd
        walberla::lbm_mesapd_coupling )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks_EulerAvg COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks> PROCESSES 4 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks_VVAvg COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks> --useVV PROCESSES 4 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks_EulerNoAvg COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks> --noForceAveraging PROCESSES 4 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks_VVNoAvg COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_UTIL_HydForceMultBlocks> --noForceAveraging --useVV PROCESSES 4 )

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_PSM_ParticleAndVolumeFractionMapping partially_saturated_cells_method/ParticleAndVolumeFractionMappingPSM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_PSM_ParticleAndVolumeFractionMapping PRIVATE walberla::walberla
        walberla::lbm_mesapd_coupling walberla::mesa_pd )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_ParticleAndVolumeFractionMapping COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_ParticleAndVolumeFractionMapping> PROCESSES 27 )

if( $CACHE{WALBERLA_BUILD_WITH_GPU_SUPPORT} )
    waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_PSM_ParticleAndVolumeFractionMapping_CPU_GPU partially_saturated_cells_method/codegen/ParticleAndVolumeFractionMapping.cpp )
    target_link_libraries ( LBM_MESAPD_COUPLING_PSM_ParticleAndVolumeFractionMapping_CPU_GPU PRIVATE walberla::walberla
            walberla::gpu walberla::lbm_mesapd_coupling walberla::mesa_pd )
    waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_ParticleAndVolumeFractionMapping_CPU_GPU COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_ParticleAndVolumeFractionMapping_CPU_GPU> PROCESSES 27 )
endif()

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_PSM_DragForceSphere partially_saturated_cells_method/DragForceSpherePSM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_PSM_DragForceSphere PRIVATE walberla::walberla walberla::lbm
        walberla::lbm_mesapd_coupling walberla::mesa_pd )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_DragForceSphereFuncTest COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_DragForceSphere> --funcTest PROCESSES 8 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_DragForceSphere COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_DragForceSphere> PROCESSES 8 LABELS longrun CONFIGURATIONS Release RelWithDbgInfo)

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_PSM_SettlingSphere partially_saturated_cells_method/SettlingSpherePSM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_PSM_SettlingSphere PRIVATE walberla::walberla walberla::lbm
        walberla::lbm_mesapd_coupling walberla::mesa_pd )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_SettlingSphereFuncTest COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_SettlingSphere> --funcTest PROCESSES 4 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_SettlingSphere COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_SettlingSphere> --resolution 70 PROCESSES 4 LABELS longrun CONFIGURATIONS Release RelWithDbgInfo )

waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_PSM_TorqueSphere partially_saturated_cells_method/TorqueSpherePSM.cpp )
target_link_libraries ( LBM_MESAPD_COUPLING_PSM_TorqueSphere PRIVATE walberla::walberla walberla::lbm
        walberla::lbm_mesapd_coupling walberla::mesa_pd )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC1W1FuncTest     COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --funcTest --SC1W1   PROCESSES 1 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC1W1SingleTest   COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --SC1W1              PROCESSES 1 LABELS longrun     CONFIGURATIONS Release RelWithDbgInfo )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC1W1ParallelTest COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --SC1W1              PROCESSES 8 LABELS verylongrun CONFIGURATIONS Release RelWithDbgInfo )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC2W1FuncTest     COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --funcTest --SC2W1   PROCESSES 1 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC2W1SingleTest   COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --SC2W1              PROCESSES 1 LABELS longrun     CONFIGURATIONS Release RelWithDbgInfo )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC3W1FuncTest     COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --funcTest --SC3W1   PROCESSES 1 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC3W1SingleTest   COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --SC3W1              PROCESSES 1 LABELS longrun     CONFIGURATIONS Release RelWithDbgInfo )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC1W2FuncTest     COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --funcTest --SC1W2   PROCESSES 1 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC1W2SingleTest   COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --SC1W2              PROCESSES 1 LABELS longrun     CONFIGURATIONS Release RelWithDbgInfo )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC2W2FuncTest     COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --funcTest --SC2W2   PROCESSES 1 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC2W2SingleTest   COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --SC2W2              PROCESSES 1 LABELS longrun     CONFIGURATIONS Release RelWithDbgInfo )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC3W2FuncTest     COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --funcTest --SC3W2   PROCESSES 1 )
waLBerla_execute_test( NAME LBM_MESAPD_COUPLING_PSM_TorqueSphereSC3W2SingleTest   COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere> --SC3W2              PROCESSES 1 LABELS longrun     CONFIGURATIONS Release RelWithDbgInfo )

if (WALBERLA_BUILD_WITH_CODEGEN AND WALBERLA_DOUBLE_ACCURACY)
    if (WALBERLA_BUILD_WITH_GPU_SUPPORT AND (CMAKE_CUDA_ARCHITECTURES GREATER_EQUAL 60 OR WALBERLA_BUILD_WITH_HIP))
        waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_PSM_DragForceSphere_CPU_GPU partially_saturated_cells_method/codegen/DragForceSpherePSM.cpp )
        target_link_libraries ( LBM_MESAPD_COUPLING_PSM_DragForceSphere_CPU_GPU PRIVATE walberla::walberla walberla::gpu
                walberla::lbm_generated walberla::lbm_mesapd_coupling walberla::mesa_pd PSMCodegenPython_srt_sc1_force )
        waLBerla_execute_test(NAME LBM_MESAPD_COUPLING_PSM_DragForceSphere_CPU_GPU_FuncTest COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_DragForceSphere_CPU_GPU> --funcTest PROCESSES 1)
        waLBerla_execute_test(NAME LBM_MESAPD_COUPLING_PSM_DragForceSphere_CPU_GPU COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_DragForceSphere_CPU_GPU> PROCESSES 8 LABELS verylongrun CONFIGURATIONS Release RelWithDbgInfo)

        foreach (collision_setup srt trt-smagorinsky)
            foreach (solid_collision 1 2 3)
                foreach (weighting 1 2)
                    set(config ${collision_setup}_sc${solid_collision}_w${weighting})
                    waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_PSM_TorqueSphere_CPU_GPU_${config} partially_saturated_cells_method/codegen/TorqueSpherePSM.cpp )
                    target_link_libraries ( LBM_MESAPD_COUPLING_PSM_TorqueSphere_CPU_GPU_${config} PRIVATE
                            walberla::walberla walberla::gpu walberla::lbm_generated walberla::lbm_mesapd_coupling
                            walberla::mesa_pd PSMCodegenPython_${collision_setup}_sc${solid_collision} )
                    target_compile_definitions(LBM_MESAPD_COUPLING_PSM_TorqueSphere_CPU_GPU_${config} PRIVATE SC=${solid_collision})
                    target_compile_definitions(LBM_MESAPD_COUPLING_PSM_TorqueSphere_CPU_GPU_${config} PRIVATE Weighting=${weighting})
                    waLBerla_execute_test(NAME LBM_MESAPD_COUPLING_PSM_TorqueSphere_CPU_GPU_${config}_FuncTest COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere_CPU_GPU_${config}> --funcTest PROCESSES 1)
                    waLBerla_execute_test(NAME LBM_MESAPD_COUPLING_PSM_TorqueSphere_CPU_GPU_${config} COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_TorqueSphere_CPU_GPU_${config}> PROCESSES 8 LABELS verylongrun CONFIGURATIONS Release RelWithDbgInfo)
                endforeach ()
            endforeach ()
        endforeach ()

        waLBerla_add_test_executable ( LBM_MESAPD_COUPLING_PSM_SettlingSphere_CPU_GPU partially_saturated_cells_method/codegen/SettlingSpherePSM.cpp )
        target_link_libraries ( LBM_MESAPD_COUPLING_PSM_SettlingSphere_CPU_GPU PRIVATE walberla::walberla walberla::gpu
                walberla::lbm walberla::lbm_generated walberla::lbm_mesapd_coupling walberla::mesa_pd
                PSMCodegenPython_trt-smagorinsky_sc2 )
        waLBerla_execute_test(NAME LBM_MESAPD_COUPLING_PSM_SettlingSphere_CPU_GPU_FuncTest COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_SettlingSphere_CPU_GPU> --funcTest PROCESSES 1)
        waLBerla_execute_test(NAME LBM_MESAPD_COUPLING_PSM_SettlingSphere_CPU_GPU COMMAND $<TARGET_FILE:LBM_MESAPD_COUPLING_PSM_SettlingSphere_CPU_GPU> PROCESSES 8 LABELS verylongrun CONFIGURATIONS Release RelWithDbgInfo)
    endif ()
endif ()

# Collect all lbm_mesapd_coupling test executables defined above in a dedicated target
get_directory_property( LBM_MESAPD_COUPLING_TEST_TARGETS BUILDSYSTEM_TARGETS )
add_custom_target( lbm_mesapd_coupling-testsuite )
add_dependencies( lbm_mesapd_coupling-testsuite ${LBM_MESAPD_COUPLING_TEST_TARGETS} )
