
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    BlockInfo.h
    Cartesian.h
    DynamicCurve.h
    DynamicDiffusive.h
    DynamicParMetis.h
    InfoCollection.h
    NoPhantomData.h
    PODPhantomData.h
    StaticCurve.h
    StaticParMetis.h
    all.h
)

add_subdirectory(level_determination)
add_subdirectory(weight_assignment)
