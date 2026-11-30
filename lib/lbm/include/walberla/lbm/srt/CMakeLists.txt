
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    AdvectionDiffusionSweep.impl.h
    CellwiseSweep.impl.h
    SplitPureSweep.impl.h
    SplitSweep.impl.h
)

add_subdirectory( cell_operations )
