
target_sources( walberla_mesa_pd
    PUBLIC
    FILE_SET HEADERS
    FILES
    ContactAccessor.h
    ContactHistory.h
    ContactStorage.h
    DataTypes.h
    Flags.h
    HashGrids.h
    IAccessor.h
    IContactAccessor.h
    LinkedCells.h
    ParticleAccessor.h
    ParticleAccessorWithBaseShape.h
    ParticleAccessorWithShape.h
    ParticleStorage.h
    STLOverloads.h
    ShapeStorage.h
    SparseLinkedCells.h
)

    add_subdirectory(shape)
