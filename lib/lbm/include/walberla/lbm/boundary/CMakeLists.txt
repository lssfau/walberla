
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    Curved.h
    DiffusionDirichlet.h
    DynamicUBB.h
    FreeDiffusion.h
    FreeSlip.h
    NoDiffusion.h
    NoSlip.h
    Outlet.h
    ParserUBB.h
    Pressure.h
    SimpleDiffusionDirichlet.h
    SimplePAB.h
    SimplePressure.h
    SimpleUBB.h
    SimpleVelocityBoundary.h
    UBB.h
    VelocityBoundary.h
    all.h
)

add_subdirectory( factories )
