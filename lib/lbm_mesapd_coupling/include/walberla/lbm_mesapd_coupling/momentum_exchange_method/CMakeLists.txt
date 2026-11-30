
target_sources( walberla_lbm_mesapd_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    MovingParticleMapping.h
)

add_subdirectory( boundary )
add_subdirectory( reconstruction )
