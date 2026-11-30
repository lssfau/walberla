
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    Boundary.h
    BoundaryHandling.h
    BoundaryHandlingCollection.h
    BoundaryUID.h
    ShiftedPeriodicity.h
    all.h
)

add_subdirectory(communication)
