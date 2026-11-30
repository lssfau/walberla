
target_sources( walberla_walberla
    PRIVATE
    Block.cpp
    BlockDataHandling.cpp
    BlockForest.cpp
    BlockForestEvaluation.cpp
    BlockID.cpp
    BlockNeighborhoodConstruction.cpp
    BlockReconstruction.cpp
    Initialization.cpp
    OutputColor.cpp
    PhantomBlock.cpp
    PhantomBlockForest.cpp
    SetupBlock.cpp
    SetupBlockForest.cpp
    StructuredBlockForest.cpp
)

add_subdirectory(loadbalancing)
