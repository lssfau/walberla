
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    ActiveCellSweep.h
    CellwiseSweep.h
    FlagFieldSweepBase.h
    SplitPureSweep.h
    SplitSweep.h
    StreamPull.h
    Streaming.h
    SweepBase.h
    SweepWrappers.h
    all.h
)

add_subdirectory( cell_operations )
