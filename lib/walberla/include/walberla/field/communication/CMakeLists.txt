
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    MPIDatatypes.h
    MPIDatatypes.impl.h
    PackInfo.h
    ReducePackInfo.h
    StencilRestrictedMPIDatatypeInfo.h
    StencilRestrictedPackInfo.h
    UniformMPIDatatypeInfo.h
    UniformPullReductionPackInfo.h
    all.h
)

