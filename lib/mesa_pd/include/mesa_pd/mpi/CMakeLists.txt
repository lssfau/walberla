
target_sources( walberla_mesa_pd
    PUBLIC
    FILE_SET HEADERS
    FILES
    BroadcastProperty.h
    ClearGhostOwnerSync.h
    ClearNextNeighborSync.h
    ContactFilter.h
    ReduceContactHistory.h
    ReduceProperty.h
    RemoveAndNotify.h
    ShapePackUnpack.h
    SyncGhostOwners.h
    SyncNextNeighbors.h
    SyncNextNeighborsBlockForest.h
    SyncNextNeighborsNoGhosts.h
)

    add_subdirectory(notifications)
