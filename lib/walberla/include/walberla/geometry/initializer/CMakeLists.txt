
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    BoundaryFromBody.h
    BoundaryFromBody.impl.h
    BoundaryFromCellInterval.h
    BoundaryFromCellInterval.impl.h
    BoundaryFromDomainBorder.h
    BoundaryFromDomainBorder.impl.h
    BoundaryFromImage.h
    BoundaryFromImage.impl.h
    BoundaryFromVoxelFile.h
    BoundaryFromVoxelFile.impl.h
    BoundarySetter.h
    BoundarySetterFlagFieldSpecialization.h
    InitializationManager.h
    Initializer.h
    OverlapFieldFromBody.h
    ScalarFieldFromBody.h
    ScalarFieldFromBody.impl.h
    ScalarFieldFromCellInterval.h
    ScalarFieldFromCellInterval.impl.h
    ScalarFieldFromGrayScaleImage.h
    all.h
)

