
target_sources( walberla_lbm_generated
    PUBLIC
    FILE_SET HEADERS
    FILES
    D3Q19BoundaryCollection.h
    D3Q27BoundaryCollection.h
    FixedDensityD3Q19.h
    FixedDensityD3Q27.h
    FreeSlipD3Q19.h
    FreeSlipD3Q27.h
    NoSlipD3Q19.h
    NoSlipD3Q27.h
    OutflowD3Q19.h
    OutflowD3Q27.h
    UBBD3Q19.h
    UBBD3Q27.h
)
