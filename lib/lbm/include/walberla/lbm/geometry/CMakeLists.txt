
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    IntersectionRatio.h
    IntersectionRatio.impl.h
    all.h
)

add_subdirectory( initializer )
