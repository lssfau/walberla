
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    Adaptors.h
    AddToStorage.h
    Density.h
    DensityAndMomentumDensity.h
    DensityAndVelocity.h
    DensityVelocityCallback.h
    Equilibrium.h
    MacroscopicValueCalculation.h
    MomentumDensity.h
    PdfField.h
    PressureTensor.h
    QCriterion.h
    QCriterionFieldWriter.h
    ShearRate.h
    VelocityFieldWriter.h
    Vorticity.h
    all.h
)

add_subdirectory( initializer )
