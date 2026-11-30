
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    BoundarySetup.h
    CurlBasedLevelDetermination.h
    EqualLevelBorderStreamCorrection.h
    LinearExplosion.h
    PdfFieldPackInfo.h
    PdfFieldSyncPackInfo.h
    RefinementFunctorWrapper.h
    TimeStep.h
    TimeStepPdfPackInfo.h
    TimeTracker.h
    VorticityBasedLevelDetermination.h
    all.h
)
