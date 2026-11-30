if(WALBERLA_ENABLE_SWEEPGEN AND WALBERLA_DOUBLE_ACCURACY)
    #   FIXME examples are currently broken in single-precision builds
    add_subdirectory (DoubleShearLayer)
    if(WALBERLA_BUILD_LEGACY_LBM)
        add_subdirectory (FlowAroundSphere)
    endif()
    add_subdirectory (ParallelPlates)
endif()

if(WALBERLA_BUILD_WITH_CODEGEN)
    add_subdirectory (MeshRefinementExample)
    add_subdirectory (AdaptiveMeshRefinementExample)
endif()

add_subdirectory (TimingPool)
