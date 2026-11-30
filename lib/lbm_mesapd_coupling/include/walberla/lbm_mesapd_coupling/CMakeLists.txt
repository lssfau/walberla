
target_sources( walberla_lbm_mesapd_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    DataTypes.h
    DataTypesCodegen.h
)

add_subdirectory( amr )
add_subdirectory( mapping )
add_subdirectory( momentum_exchange_method )
add_subdirectory( overlapping )
add_subdirectory( partially_saturated_cells_method )
add_subdirectory( utility )
