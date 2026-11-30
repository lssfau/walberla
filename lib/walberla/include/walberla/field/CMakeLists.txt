
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    AccuracyEvaluation.h
    AccuracyEvaluationLinePlot.h
    AddToStorage.h
    CellCounter.h
    EvaluationFilter.h
    Field.h
    Field.impl.h
    FieldClone.h
    FileIO.h
    FileIO.impl.h
    FlagField.h
    FlagField.impl.h
    FlagFunctions.h
    FlagUID.h
    Gather.h
    GhostLayerField.h
    GhostLayerField.impl.h
    GhostRegions.h
    Layout.h
    MassEvaluation.h
    Printers.h
    Printers.impl.h
    StabilityChecker.h
    SwapableCompare.h
    SymmetryCheck.h
    VolumetricFlowRateEvaluation.h
    all.h
)

add_subdirectory(adaptors)
add_subdirectory(allocation)
add_subdirectory(blockforest)
add_subdirectory(communication)
add_subdirectory(distributors)
add_subdirectory(interpolators)
add_subdirectory(iterators)
add_subdirectory(refinement)
add_subdirectory(vtk)
