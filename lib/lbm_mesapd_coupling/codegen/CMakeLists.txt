if(WALBERLA_DOUBLE_ACCURACY)
    foreach(collision_setup
            srt
            trt
            mrt
            cumulant
            srt-smagorinsky
            trt-smagorinsky
    )
        foreach(solid_collision 1 2 3)
            foreach(force 0 1)
                set (config ${collision_setup}_sc${solid_collision})
                if(force EQUAL 1)
                    set (config "${config}_force")
                endif()
                waLBerla_generate_target_from_python (
                    NAME PSMCodegenPython_${config}
                    FILE PSMCodegen.py
                    CODEGEN_CFG ${config}_${MAX_PARTICLES_PER_CELL}
                    OUT_FILES PSMSweep.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              PSMSweep.h
                              PSM_MacroSetter.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              PSM_MacroSetter.h
                              PSM_MacroGetter.h
                              PSM_MacroGetter.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBM_MacroSetter.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBM_MacroSetter.h
                              LBMSweepCollection.h
                              LBMSweepCollection.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBMStorageSpecification.h
                              LBMStorageSpecification.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBMBoundaryCollection.h
                              LBM_UBB.h
                              LBM_UBB.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBM_FreeSlip.h
                              LBM_FreeSlip.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBM_NoSlip.h
                              LBM_NoSlip.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBM_FixedDensity.h
                              LBM_FixedDensity.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBM_FixedDensity_2.h
                              LBM_FixedDensity_2.${WALBERLA_CODEGEN_FILE_SUFFIX}
                              LBM_InfoHeader.h
                )
                add_dependencies (PSMCodegenPython_${config} MAX_PARTICLES_PER_CELL)
            endforeach()
        endforeach()
    endforeach()
endif()
