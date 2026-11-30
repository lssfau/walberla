
target_sources( walberla_lbm_mesapd_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    BlockInfo.h
    InfoCollection.h
)

add_subdirectory( level_determination )
add_subdirectory( weight_assignment )
