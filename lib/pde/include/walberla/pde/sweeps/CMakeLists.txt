target_sources( walberla_pde
    PUBLIC
    FILE_SET HEADERS
    FILES
    Jacobi.h
    JacobiFixedStencil.h
    Multigrid.h
    Multigrid.impl.h
    RBGS.h
    RBGSFixedStencil.h
    SOR.h
    SORFixedStencil.h
    StencilFieldSweepBase.h
    StencilSweepBase.h
    SweepBase.h
    all.h
)
