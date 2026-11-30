
target_sources( walberla_lbm_mesapd_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    PSMSweep.h
    PSMUtility.h
    ParticleAndVolumeFractionMapping.h
)

add_subdirectory( codegen )
