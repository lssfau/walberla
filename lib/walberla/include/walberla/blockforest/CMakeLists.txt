
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    AABBRefinementSelection.h
    Block.h
    BlockDataHandling.h
    BlockForest.h
    BlockForestEvaluation.h
    BlockForestFile.h
    BlockID.h
    BlockNeighborhoodConstruction.h
    BlockNeighborhoodSection.h
    BlockReconstruction.h
    GlobalLoadBalancing.h
    HilbertCurveConstruction.h
    Initialization.h
    OutputColor.h
    PhantomBlock.h
    PhantomBlockForest.h
    SetupBlock.h
    SetupBlockForest.h
    StructuredBlockForest.h
    Types.h
    Utility.h
    all.h
)

add_subdirectory(communication)
add_subdirectory(loadbalancing)
