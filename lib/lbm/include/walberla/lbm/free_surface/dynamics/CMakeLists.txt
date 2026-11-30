
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    CellConversionSweep.h
    ConversionFlagsResetSweep.h
    ExcessMassDistributionModel.h
    ExcessMassDistributionSweep.h
    ExcessMassDistributionSweep.impl.h
    ForceDensitySweep.h
    PdfReconstructionModel.h
    PdfRefillingModel.h
    PdfRefillingSweep.h
    PdfRefillingSweep.impl.h
    StreamReconstructAdvectSweep.h
    SurfaceDynamicsHandler.h
)

add_subdirectory( functionality )
