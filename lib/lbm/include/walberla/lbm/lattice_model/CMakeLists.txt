
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    CollisionModel.h
    D2Q9.h
    D3Q15.h
    D3Q19.h
    D3Q27.h
    EquilibriumDistribution.h
    ForceModel.h
    LatticeModelBase.h
    NeighborsStencil.h
    SmagorinskyLES.h
    all.h
)
