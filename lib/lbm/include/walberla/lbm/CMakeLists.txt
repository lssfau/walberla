
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    BlockForestEvaluation.h
    IntelCompilerOptimization.h
    MassEvaluation.h
    PerformanceEvaluation.h
    PerformanceLogger.h
    all.h
)

add_subdirectory( blockforest )
add_subdirectory( boundary )
add_subdirectory( communication )
add_subdirectory( cumulant )
add_subdirectory( evaluations )
add_subdirectory( field )
add_subdirectory( free_surface )
add_subdirectory( geometry )
add_subdirectory( lattice_model )
add_subdirectory( mrt )
add_subdirectory( refinement )
add_subdirectory( srt )
add_subdirectory( sweeps )
add_subdirectory( trt )
add_subdirectory( vtk )
