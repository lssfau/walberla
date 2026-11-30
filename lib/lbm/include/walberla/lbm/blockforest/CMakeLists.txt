
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    PostProcessing.h
    all.h
)

add_subdirectory( communication )
