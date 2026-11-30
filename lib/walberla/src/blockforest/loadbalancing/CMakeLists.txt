
target_sources( walberla_walberla
    PRIVATE
    Cartesian.cpp
    DynamicParMetis.cpp
    StaticCurve.cpp
    StaticParMetis.cpp
)

add_subdirectory(level_determination)
